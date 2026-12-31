#include "ff++.hpp"
#include <memory>

// Utility functions for building distributed dof data
namespace {
template<class Mesh>
DataFENodeDF numberingOf(const Mesh& Th, const GTypeOfFE<Mesh>& tfe, int nbequibe, int* equibe) {
    return Th.BuildDFNumbering(tfe.ndfonVertex, tfe.ndfonEdge, tfe.ndfonFace, tfe.ndfonVolume, nbequibe, equibe);
}

// Numerotation des DDL locaux. Periodique : les paires de faces utiles sont completes sur CoverMesh, pas toujours
// sur LocalMesh. On numerote donc le cover, puis on ramene cette numerotation sur les elements locaux.
template<class Mesh>
DataFENodeDF localNumbering(const DistributedMesh<Mesh>& D, const GTypeOfFE<Mesh>& tfe, int nbequibe, int* equibe) {
    if (nbequibe == 0) return numberingOf(*D.LocalMesh, tfe, 0, (int*)nullptr);
    const DataFENodeDF C = numberingOf(*D.CoverMesh, tfe, nbequibe, equibe);
    const int nn = C.MaxNbNodePerElement, nt = D.LocalMesh->nt;
    const int* firstDf = C.FirstDfOfNodeData;      // null si tous les noeuds ont le meme nombre de DDL
    KN<int> c2l(C.NbOfNodes, -1);                  // noeud du cover -> noeud local
    int* nodes = new int[nn*nt];
    std::vector<int> first(1, 0);
    int nb = 0;
    for (int k = 0; k < nt; ++k)
        for (int i = 0; i < nn; ++i) {
            const int c = C.NodesOfElement[nn*D.localToCoverElement[k] + i];
            if (c2l[c] < 0) {
                c2l[c] = nb++;
                first.push_back(first.back() + (firstDf ? firstDf[c+1] - firstDf[c] : C.MaxNbDFPerNode));
            }
            nodes[nn*k + i] = c2l[c];
        }
    int* localFirst = nullptr;
    if (firstDf) {
        localFirst = new int[nb+1];
        std::copy(first.begin(), first.end(), localFirst);
    }
    int ndfon[4] = {C.ndfon[0], C.ndfon[1], C.ndfon[2], C.ndfon[3]};
    return DataFENodeDF(ndfon, nt, nb, first[nb], nodes, localFirst, nn, C.MaxNbDFPerElement);
}

template<class Mesh>
KN<long> buildInterfaceDofList(const DistributedMesh<Mesh>& D, int j, const GFESpace<Mesh>&Vhi){
    KN<int> n2oS;
    Mesh* S = buildInterfaceSubmesh(D, j, n2oS);
    if (!S) return KN<long>(0);

    const int me = D.rank;
    const int nb = D.neighborRanks[j];

    KN<int> coverToLocal(D.CoverMesh->nt, -1);
    for (int kl = 0; kl < D.localToCoverElement.n; ++kl){
        coverToLocal[D.localToCoverElement[kl]] = kl;
    }

    KN<long> out;
    {
        GFESpace<Mesh> Vs(*S, *Vhi.TFE[0]);
        KN<int> byI(Vs.NbOfDF, 0), byJ(Vs.NbOfDF, 0);
        for (int kS = 0; kS < Vs.NbOfElements; ++kS){
            const int p = D.coverPartition[n2oS[kS]];
            GFElement<Mesh> KS(&Vs, kS);
            for (int df = 0; df < KS.NbDoF(); ++df){
                const int d = KS(df);
                if (p == me) byI[d] = 1;
                else if (p == nb) byJ[d] = 1;
            }
        }
        KN<int> n2oLocal(Vs.NbOfElements);
        for (int kS = 0; kS < Vs.NbOfElements; ++kS){
            n2oLocal[kS] = coverToLocal[n2oS[kS]];
        }
        KN<long> mapS2L = restrictDOFPartial(Vs, Vhi, n2oLocal);

        int n = 0;
        for (int d = 0; d < Vs.NbOfDF; ++d) if (byI[d] && byJ[d]) ++n;
        out.resize(n);
        int c = 0;
        for (int d = 0; d < Vs.NbOfDF; ++d){
            if (byI[d] && byJ[d]) { ffassert(mapS2L[d] >= 0); out[c++] = mapS2L[d]; }
        }
    }
    S->destroy();
    return out;
}

template<class Mesh>
KN<KN<long>> buildDofIntersection(const DistributedMesh<Mesh>& D, const GFESpace<Mesh>& Vhi){
    const int nN = D.neighborRanks.n;
    KN<KN<long>> dofI(1 + nN);
    dofI[0].resize(nN);

    for (int j = 0; j< nN; ++j) dofI[0][j] = D.neighborRanks[j];

    for (int j = 0; j < nN; ++j){
        if (D.overlap == 0) {
            dofI[1+j] = buildInterfaceDofList(D, j, Vhi);
            continue;
        }
        KN<int> n2o;
        Mesh* WhMesh = buildIntersectionSubmesh(D, j, n2o);
        {
            GFESpace<Mesh> Wh(*WhMesh, *Vhi.TFE[0]);
            dofI[1+j] = restrictDOF(Wh, Vhi, n2o);
        }
        WhMesh->destroy();
    }
    return dofI;
}
// Dmesh periodique : deux rangs peuvent partager un DDL par des faces opposees du domaine. Les listes suivent l'ordre
// de premier passage sur les elements communs du cover, identique sur les deux rangs.
template<class Mesh>
KN<KN<long>> buildDofIntersectionPeriodic(const DistributedMesh<Mesh>& D, const GFESpace<Mesh>& Vhi, const KN<int>& equibe){
    const int nN = D.neighborRanks.n, me = D.rank;
    KN<KN<long>> dofI(1 + nN);
    dofI[0].resize(nN);
    for (int j = 0; j < nN; ++j) dofI[0][j] = D.neighborRanks[j];

    std::unique_ptr<GFESpace<Mesh>> Vc;            // overlap 0 : espace sur le cover
    std::vector<long> cover2local;
    if (D.overlap == 0) {
        Vc.reset(new GFESpace<Mesh>(*D.CoverMesh, *Vhi.TFE[0], equibe.n/2, (int*)equibe));
        cover2local.assign(Vc->NbOfDF, -1);
        for (int k = 0; k < Vhi.NbOfElements; ++k) {
            GFElement<Mesh> K(&Vhi, k), KC(Vc.get(), D.localToCoverElement[k]);
            for (int df = 0; df < K.NbDoF(); ++df) cover2local[KC(df)] = K(df);
        }
    }

    for (int j = 0; j < nN; ++j) {
        const int nb = D.neighborRanks[j];
        std::vector<long> L;
        if (D.overlap > 0) {                       // DDL des elements locaux que le voisin garde aussi
            const KN<int> kept = keptElements(*D.CoverMesh, D.coverPartition, (long)D.overlap, nb, D.coverVertexClass);
            std::vector<char> seen(Vhi.NbOfDF, 0);
            for (int k = 0; k < Vhi.NbOfElements; ++k) {
                if (!kept[D.localToCoverElement[k]]) continue;
                GFElement<Mesh> K(&Vhi, k);
                for (int df = 0; df < K.NbDoF(); ++df)
                    if (!seen[K(df)]) { seen[K(df)] = 1; L.push_back(K(df)); }
            }
        }
        else {                                     // DDL touches par un element de chacun des deux rangs
            std::vector<char> by(Vc->NbOfDF, 0);
            for (int pass = 0; pass < 2; ++pass)
                for (int k = 0; k < Vc->NbOfElements; ++k) {
                    const int p = D.coverPartition[k];
                    if (p != me && p != nb) continue;
                    GFElement<Mesh> K(Vc.get(), k);
                    for (int df = 0; df < K.NbDoF(); ++df) {
                        const int d = K(df);
                        if (pass == 0) by[d] |= (p == me) ? 1 : 2;
                        else if (by[d] == 3) { by[d] = 0; ffassert(cover2local[d] >= 0); L.push_back(cover2local[d]); }
                    }
                }
        }
        dofI[1+j].resize((long)L.size());
        for (long p = 0; p < (long)L.size(); ++p) dofI[1+j][p] = L[p];
    }
    return dofI;
}

static KN<KN<long>> purgeEmptyIntersections(const KN<KN<long>>& raw) {
    const int nN = raw.n - 1;
    int nK = 0;
    for (int j = 0; j < nN; ++j) if (raw[1+j].n > 0) ++nK;
    KN<KN<long>> dofI(1+nK);
    dofI[0].resize(nK);
    int k = 0;
    for (int j = 0; j < nN; ++j){
        if (raw[1+j].n > 0) { 
            dofI[0][k] = raw[0][j];
            dofI[1+k] = raw[1+j];
            ++k;
        }
    }
    return dofI;
}

template<class Mesh>
KN<long> buildLoc2globDof(const DistributedMesh<Mesh>& D, const GFESpace<Mesh>& Vhi, const KN<int>& couples){
    ffassert(D.TrueGlobalMesh && D.localToGlobalElement.n == D.LocalMesh->nt);
    KN<int> eq(D.globalPairs.n);
    int m = 0;
    for (int i = 0; i < D.globalPairs.n; i += 2) {
        const int c = D.pairCouple(*D.TrueGlobalMesh, D.globalPairs, i);
        if (c >= 0 && couples[c]) { eq[m++] = D.globalPairs[i]; eq[m++] = D.globalPairs[i+1]; }
    }
    GFESpace<Mesh> Vhglob(*D.TrueGlobalMesh, *Vhi.TFE[0], m/2, (int*)eq);
    return restrictDOF(Vhi, Vhglob, D.localToGlobalElement);
}
}

// buildDistributedDofData() needed for the constructor
template<class Mesh>
void DGFESpace<Mesh>::buildDistributedDofData(){
    const DistributedMesh<Mesh>& D = DTh();
    const bool collective = (checkDfespace != 0) && (D.size > 1);

    KN<KN<long>> raw = D.periodic() ? buildDofIntersectionPeriodic(D, *this, equibeCover) : buildDofIntersection(D, *this);

    if (D.overlap == 0){
        Ddof.resize(this->NbOfDF);
        Ddof = 1.0;
        for (int j = 0; j < raw.n -1; ++j){
            for (long p = 0; p < raw[1+j].n; ++p) Ddof[raw[1+j][p]] += 1.0;
        }
        for (int d = 0; d < this->NbOfDF; ++d) Ddof[d] = 1.0 / Ddof[d];
    }
    else {
        Ddof = interpolatePoU(D, *this);
    }

    if (collective){ 
        const int bad = checkIntersectionSymmetry(D.comm, raw);
        if (bad >= 0){
            cerr << "fespace distribute: ddl intersection asymmetric on the rank" << raw[0][bad] << " (local " << raw[1+bad].n << ")" << endl;
        }
        if (agreeOnStatus(bad >= 0 ? 1 : 0, D.comm)){
            distributedError(D.comm, "fespace distribute: incoherent intersection map");
        }
    }
    dofIntersectionDof = purgeEmptyIntersections(raw);

    pouResidual = (D.size <= 1) ? 0.0 : -1.0;
    if (collective){
        pouResidual = checkPartitionOfUnity(D.comm, dofIntersectionDof, Ddof, this->NbOfDF);
        if (pouResidual > 1.0e-8) {
            if (D.rank == 0){
                cout << "[fespace distribute] Problem with the partition of unity: max|sum -1| = " << pouResidual << endl;
            }
        }
    }
}

template<class Mesh>
void DGFESpace<Mesh>::ensureLoc2glob() const {
    if (loc2globBuilt) return;
    const DistributedMesh<Mesh>& D = DTh();
    if (!D.TrueGlobalMesh){
        distributedError(D.comm, "Udh.loc2glob : unavailable: no global mesh in scatter mode or distribute(..., keepGlobal=false)");
    }
    loc2globDof = buildLoc2globDof(D, *this, couples);
    loc2globBuilt = true;
}

template<class Mesh>
void DGFESpace<Mesh>::ensureNumbering() const {
    if (numberingBuilt) return;
    const DistributedMesh<Mesh>& D = DTh();
    numberingDof = distributedDofNumbering(D.comm, dofIntersectionDof, Ddof, this->NbOfDF, globalNdof);
    numberingBuilt = true;
}

template<class Mesh>
const SharedDofSync& DGFESpace<Mesh>::sharedDofs() const {
    if (!syncBuilt) {
        buildSharedDofSync(DTh().comm, dofIntersectionDof, Ddof, sync);
        syncBuilt = true;
    }
    return sync;
}

// constructor & destructor
template<class Mesh>
DGFESpace<Mesh>::DGFESpace(const DistributedMesh<Mesh>& D, const GTypeOfFE<Mesh>& tfe, int nbequibe, int* equibe)
    : GFESpace<Mesh>(*D.LocalMesh, tfe, localNumbering(D, tfe, nbequibe, equibe)), dmesh(D) {
    if (D.periodic()) {
        equibeCover.resize(2*nbequibe);
        for (int i = 0; i < 2*nbequibe; ++i) equibeCover[i] = equibe[i];
        KN<int> mine(D.perLabels.n/2, 0);          // un rang loin du bord n'a aucune paire : accord collectif
        for (int i = 0; i < equibeCover.n; i += 2) mine[D.pairCouple(*D.CoverMesh, equibeCover, i)] = 1;
        couples.resize(mine.n);
        for (int c = 0; c < mine.n; ++c) couples[c] = agreeOnStatus(mine[c], D.comm);
    }
    buildDistributedDofData();
}

template<class Mesh>
DGFESpace<Mesh>::~DGFESpace() {
    if (exchangeHandle) g_distributedBackend->destroyExchangeHandle(exchangeHandle);
}

// dist() and factory functions to make the connection to lgfem.hpp
template<class Mesh>
const DGFESpace<Mesh>& dist(const GFESpace<Mesh>& Vh) {
    return static_cast<const DGFESpace<Mesh>&>(Vh);
}

template<class Mesh>
GFESpace<Mesh>* newDistributedFESpace(const DistributedMesh<Mesh>& DTh, const GTypeOfFE<Mesh>& tfe, int nbequibe, int* equibe) {
    return new DGFESpace<Mesh>(DTh, tfe, nbequibe, equibe);
}

// Instanciations
template class DGFESpace<Mesh3>;
template const DGFESpace<Mesh3>& dist(const GFESpace<Mesh3>& Vh);
template GFESpace<Mesh3>* newDistributedFESpace(const DistributedMesh<Mesh3>& DTh, const GTypeOfFE<Mesh3>& tfe, int nbequibe, int* equibe);

template class DGFESpace<MeshS>;
template const DGFESpace<MeshS>& dist(const GFESpace<MeshS>& Vh);
template GFESpace<MeshS>* newDistributedFESpace(const DistributedMesh<MeshS>& DTh, const GTypeOfFE<MeshS>& tfe, int nbequibe, int* equibe);

template class DGFESpace<MeshL>;
template const DGFESpace<MeshL>& dist(const GFESpace<MeshL>& Vh);
template GFESpace<MeshL>* newDistributedFESpace(const DistributedMesh<MeshL>& DTh, const GTypeOfFE<MeshL>& tfe, int nbequibe, int* equibe);

