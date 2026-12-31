#include "ff++.hpp"
#include "AFunction_ext.hpp"
#include "compositeFESpace.hpp"
#include <cstdint>
#ifdef PARALLELE
#include <mpi.h>
static inline MPI_Comm ffComm(pcommworld c) { return c ? *(MPI_Comm*)c : MPI_COMM_WORLD; }
#endif

static const int TAG_XFER_HDR = 3000;
static const int TAG_XFER_BODY = 3001;
static const int TAG_XFER_DOF = 3002;
static const int TAG_XFER_OCC = 3003;

static const double COVER_EMPTY_TOL = 1e-12;
static const double COVER_ONE_TOL = 1e-9;
static double transferTolN = 0.0;
static double transferTolT = 0.0;
static const int OCC_G = 32; // cellules par axe de la carte d'occupation
static long transferUncovered = 1; // DDL destintation hors de la source : 0 zero, 1 zero et avertissement, 2 erreur collective, 3 prolongement

template<class Mesh>
double localMaxEdgeLength(const Mesh& Th) {
    double hmax = 0;
    for (int k = 0; k < Th.nt; ++k) {
        for (int i = 0; i < Mesh::Element::nv; ++i) {
            for (int j = i+1; j < Mesh::Element::nv; ++j) {
                hmax = std::max(hmax, (Th[k][i] - Th[k][j]).norme());
            }
        }
    }
    return hmax;
}

struct BBox { double pmin[3], pmax[3]; bool empty;};

template<class Mesh>
static BBox rawBoxOf(const Mesh& Th) {
    typename Mesh::Rd pmin, pmax;
    Th.BoundingBox(pmin, pmax);
    BBox b = {};
    b.empty = (Th.nt == 0);
    for (int d=0; d<3; ++d){
        b.pmin[d] = (d < Mesh::Rd::d) ? pmin[d] : 0.0;
        b.pmax[d] = (d<Mesh::Rd::d) ? pmax[d] : 0.0;
    }
    return b;
}

static void inflate(BBox& b, double h) {
    if (b.empty) return;
    for (int d=0; d<3; ++d) {
        b.pmin[d] -= h;
        b.pmax[d] += h;
    }
}

static bool bboxOverlap(const BBox& a, const BBox& b) {
    if (a.empty || b.empty) return false;
    for (int d = 0; d < 3; ++d) {
        if (a.pmax[d] < b.pmin[d] || b.pmax[d] < a.pmin[d]) return false;
    }
    return true;
}

template<class Rd>
static bool pointInBox(const BBox& b, const Rd& p) {
    if (b.empty) return false;
    for (int d = 0; d<Rd::d; ++d) {
        if (p[d] < b.pmin[d] || p[d] > b.pmax[d]) return false;
    }
    return true;
}

static bool boxContains(const BBox& outer, const BBox& inner) {
    if (outer.empty) return false;
    if (inner.empty) return true;
    
    for (int d = 0; d < 3; ++d) {
        if (inner.pmin[d] < outer.pmin[d] || inner.pmax[d] > outer.pmax[d]) return false;
    }
    return true;
}

template<class E>
static void elementBox(const E& K, double lo[3], double hi[3]) {
    for (int d = 0; d < 3; ++d) { lo[d] = 1e300; hi[d] = -1e300; }
    for (int i = 0; i < E::nv; ++i)
        for (int d = 0; d < 3; ++d) {
            const double c = (d < E::Rd::d) ? K[i][d] : 0.0;
            lo[d] = std::min(lo[d], c); hi[d] = std::max(hi[d], c);
        }
}

// Carte d'occupation d'un rang destination : OCC_G^3 bits dans SA boite (allDst[r]).
// Construite a l'identique par l'emetteur et le destinataire (meme boite, meme formule).
struct OccGrid {
    double org[3] = {0,0,0}, top[3] = {0,0,0}, inv[3] = {0,0,0};
    int    n[3]   = {1,1,1};
    std::vector<uint64_t> bits;

    void init(const BBox& frame, int G) {
        for (int d = 0; d < 3; ++d) {
            org[d] = frame.pmin[d]; top[d] = frame.pmax[d];
            const double ext = top[d] - org[d];
            if (!frame.empty && ext > 0) { n[d] = G; inv[d] = G / ext; }
            else                         { n[d] = 1; inv[d] = 0.0; }
        }
        bits.assign(((size_t)n[0]*n[1]*n[2] + 63) / 64, 0);
    }
    // plage de cellules couverte par [lo,hi] ; false si la boite ne rencontre pas le repere
    bool range(const double lo[3], const double hi[3], int a[3], int b[3]) const {
        for (int d = 0; d < 3; ++d) {
            if (hi[d] < org[d] || lo[d] > top[d]) return false;
            // marge d'arrondi de 1e-9 cellule des deux cotes : marquage et test l'appliquent tous deux
            a[d] = (int)std::floor((lo[d] - org[d]) * inv[d] - 1e-9);
            b[d] = (int)std::floor((hi[d] - org[d]) * inv[d] + 1e-9);
            a[d] = std::max(a[d], 0); b[d] = std::min(b[d], n[d] - 1);
            if (b[d] < a[d]) b[d] = a[d];
        }
        return true;
    }
    size_t cell(int x, int y, int z) const { return (size_t)x + n[0]*((size_t)y + n[1]*(size_t)z); }
    void mark(const double lo[3], const double hi[3]) {
        int a[3], b[3];
        if (!range(lo, hi, a, b)) return;
        for (int z = a[2]; z <= b[2]; ++z) for (int y = a[1]; y <= b[1]; ++y) for (int x = a[0]; x <= b[0]; ++x) {
            const size_t c = cell(x, y, z); bits[c >> 6] |= (uint64_t)1 << (c & 63);
        }
    }
    bool touches(const double lo[3], const double hi[3]) const {
        int a[3], b[3];
        if (!range(lo, hi, a, b)) return false;
        for (int z = a[2]; z <= b[2]; ++z) for (int y = a[1]; y <= b[1]; ++y) for (int x = a[0]; x <= b[0]; ++x) {
            const size_t c = cell(x, y, z); if (bits[c >> 6] >> (c & 63) & 1) return true;
        }
        return false;
    }
};

struct CoverStats {
    long nRows = 0;
    long nEmpty = 0;
    long nPartial = 0;
    double vmin = 1.0;
};

static CoverStats coverageOf(const KN<double>& cover) {
    CoverStats s; s.nRows = cover.n;
    if (cover.n == 0) return s;
    s.vmin = cover[0];
    for (int i = 0; i < cover.n; ++i) {
        const double c = cover[i];
        s.vmin = std::min(s.vmin, c);
        if (std::abs(c) <= COVER_EMPTY_TOL) s.nEmpty++;
        else if (std::abs(c-1.0) > COVER_ONE_TOL) s.nPartial++;
    }
    return s;
}

static bool coversAll(const CoverStats& s) { return s.nEmpty == 0 && s.nPartial == 0; }

static KN<double> rowSums(const MatriceMorse<double>* M, int nrow) {
    KN<double> r(nrow, 0.0);
    for (size_t k = 0; k < M->nnz; ++k) r[M->i[k]] += M->aij[k];
    return r;
}

static double segmentDist2(const R3& A, const R3& B, const R3& x) {
    const R3 AB(A, B), AP(A, x);
    const double ab2 = (AB, AB), t = ab2 > 0 ? std::min(1.0, std::max(0.0, (AP, AB)/ab2)) : 0.0;
    return R3(A + t*AB, x).norme2();
}

// Localisation in simplex of dimension dHat
template<int dHat> struct LocateByDim;

template<> struct LocateByDim<3> {
    template<class E>
    static bool refCoords(const E& K, const R3& x, R3& xhat, double epsT, double, double& dist2) {
        const R3 &A = K[0], &B = K[1], &C = K[2], &D = K[3];
        const double detK = 6.0*K.mesure();
        double l[4];
        l[1] = det(A, x, C, D) / detK;
        l[2] = det(A, B, x, D) / detK;
        l[3] = det(A, B, C, x) / detK;
        l[0] = 1.0 - l[1] - l[2] - l[3];
        dist2 = 0.0;
        for (int i = 0; i < 4; ++i) if (l[i] < -epsT) return false;
        xhat = R3(l[1], l[2], l[3]);
        return true;
    }
};

template<> struct LocateByDim<2> {
    template<class E>
    static bool refCoords(const E& K, const R3& x, R2& xhat, double epsT, double epsN, double& dist2) {
        const R3 &A = K[0], &B = K[1], &C = K[2];
        const R3 AB(A, B), AC(A, C), AP(A, x);
        const R3 N = AB^AC;
        const double N2 = (N, N);
        if (!(N2>0)) return false; // triangle dégénéré
        const double pn = (AP, N);
        if (pn*pn > epsN*epsN*N2) return false;
        dist2 = pn*pn/N2;
        double l[3];
        l[1] = det(AP, AC, N) / N2;
        l[2] = det(AB, AP, N) / N2;
        l[0] = 1.0 - l[1] - l[2];
        for (int i = 0; i < 3; ++i) if (l[i] < -epsT) return false;
        if (l[0] < 0 || l[1] < 0 || l[2] < 0)       // a cote du triangle : le point le plus proche est sur un bord
            dist2 = std::min(segmentDist2(A, B, x), std::min(segmentDist2(B, C, x), segmentDist2(C, A, x)));
        xhat = R2(l[1], l[2]);
        return true;
    }
};

template<> struct LocateByDim<1> {          // EdgeL dans R^3
    template<class E>
    static bool refCoords(const E& K, const R3& x, R1& xhat,
                          double epsT, double epsN, double& dist2) {
        const R3 &A = K[0], &B = K[1];
        const R3 AB(A, B), AP(A, x);
        const double ab2 = (AB, AB);
        if (!(ab2 > 0)) return false; //segment dégénéré
        const double l1  = (AP, AB) / ab2;
        if (l1 < -epsT || l1 > 1.0 + epsT) return false;
        const R3 Pj = A + l1*AB;
        dist2 = R3(Pj, x).norme2();                   // distance a la DROITE
        if (dist2 > epsN*epsN) return false;
        if (l1 < 0.0 || l1 > 1.0) dist2 = segmentDist2(A, B, x);
        xhat = R1(l1);
        return true;
    }
};

template<class Mesh>
struct ElementLocator {
    typedef typename Mesh::Element Element;
    typedef typename Mesh::Rd Rd;
    typedef typename Element::RdHat RdHat;
    static bool refCoords(const Element& K, const Rd& x, RdHat& xhat, double epsT, double epsN, double& dist2)
    { return LocateByDim<RdHat::d>::refCoords(K, x, xhat, epsT, epsN, dist2); }
};

template<class Mesh>
struct FragLocator {
    double org[3], invh[3];
    int    nc[3];
    double epsT = 0.0;
    double epsN = 0.0;
    double hCell = 0.0;
    std::vector<int> cellStart;         // nCells+1, CSR
    std::vector<int> fragOf, elemOf;
    const std::vector<Mesh*>* frags = nullptr;

    void cellRange(const typename Mesh::Element& K, int* a, int* b) const {
        double lo[3], hi[3];
        for (int d = 0; d < 3; ++d) { lo[d] = 1e300; hi[d] = -1e300; }
        for (int i = 0; i < Mesh::Element::nv; ++i)
            for (int d = 0; d < 3; ++d) {
                const double c = K[i][d];
                lo[d] = std::min(lo[d], c); hi[d] = std::max(hi[d], c);
            }
        for (int d = 0; d < 3; ++d) { lo[d] -= epsN; hi[d] += epsN; }
        for (int d = 0; d < 3; ++d) {
            a[d] = (int)((lo[d] - org[d]) * invh[d]);
            b[d] = (int)((hi[d] - org[d]) * invh[d]);
            if (a[d] < 0) a[d] = 0;
            if (b[d] > nc[d]-1) b[d] = nc[d]-1;
            if (b[d] < a[d]) b[d] = a[d];
        }
    }


    void build(const std::vector<Mesh*>& F, double epsNRequested = 0.0, double epsTRequested = 0.0, double epsNFracOfH = 0.0);
    bool locate(const typename Mesh::Rd& x, int& j, int& k,
                typename Mesh::Element::RdHat& xhat, double* d2out = nullptr) const;
};

template<class Mesh>
void FragLocator<Mesh>::build(const std::vector<Mesh*>& F, double epsNRequested, double epsTRequested, double epsNFracOfH) {
    frags = &F;
    cellStart.clear(); fragOf.clear(); elemOf.clear();

    // 1. bbox de l'union + comptage
    double lo[3] = { 1e300, 1e300, 1e300 }, hi[3] = { -1e300, -1e300, -1e300 };
    long Ntot = 0;
    for (size_t j = 0; j < F.size(); ++j) {
        if (!F[j]) continue;
        Ntot += F[j]->nt;
        for (int iv = 0; iv < F[j]->nv; ++iv)
            for (int d = 0; d < 3; ++d) {
                const double c = (*F[j])(iv)[d];
                lo[d] = std::min(lo[d], c); hi[d] = std::max(hi[d], c);
            }
    }
    if (Ntot == 0) { nc[0]=nc[1]=nc[2]=0; cellStart.assign(1,0); return; }

    double ext[3]; int nActive = 0; double prodExt = 1.0, L2 = 0.0;
    for (int d = 0; d < 3; ++d) {
        ext[d] = std::max(0.0, hi[d] - lo[d]);
        L2 += ext[d]*ext[d];
        if (ext[d] > 0) { ++nActive; prodExt *= ext[d]; }
    }
    epsN = std::max(epsNRequested, 1e-12*std::sqrt(L2));
    epsT = std::max(epsTRequested, 1e-10);

    double mesTot = 0.0;
    for (size_t j = 0; j < F.size(); ++j) {
        if (!F[j]) continue;
        for (int k = 0; k < F[j]->nt; ++k) mesTot += std::abs((*F[j])[k].mesure());
    }

    const int dH = Mesh::Element::RdHat::d;
    double h = (mesTot > 0) ? std::pow(mesTot/(double)Ntot, 1.0/dH) : 0.0;

    const double nCellsMax = 4.0*(double)Ntot;
    if (nActive > 0) {
        const double hMin = std::pow(prodExt/nCellsMax, 1.0/nActive);
        if (!(h > hMin)) h = hMin;
    }
    if (!(h>0)) h = 1.0;
    hCell = h;
    if (epsNFracOfH > 0) epsN = std::max(epsN, epsNFracOfH*h);

    for (int d = 0; d < 3; ++d) {
        org[d] = lo[d];
        if (ext[d] > 0) {
            const double t = ext[d]/h + 1.0;
            nc[d]   = (t > 1e7) ? 10000000 : std::max(1, (int)t);
            invh[d] = nc[d]/ext[d];
        } else { nc[d] = 1; invh[d] = 0.0; }      // cf. 2.5
    }
    const long nCells = (long)nc[0]*nc[1]*nc[2];

    // 3. deux passes CSR ; l'ordre (j croissant, k croissant) fait le determinisme
    cellStart.assign(nCells + 1, 0);
    for (int pass = 0; pass < 2; ++pass) {
        for (size_t j = 0; j < F.size(); ++j) {
            if (!F[j]) continue;
            for (int k = 0; k < F[j]->nt; ++k) {
                int a[3], b[3];
                cellRange((*F[j])[k], a, b);          // bbox de l'element -> plage de cellules
                for (int z = a[2]; z <= b[2]; ++z)
                for (int y = a[1]; y <= b[1]; ++y)
                for (int x = a[0]; x <= b[0]; ++x) {
                    const long c = (long)x + nc[0]*((long)y + nc[1]*(long)z);
                    if (pass == 0) cellStart[c+1]++;
                    else { const int q = cellStart[c]++; fragOf[q] = (int)j; elemOf[q] = k; }
                }
            }
        }
        if (pass == 0) {
            for (long c = 0; c < nCells; ++c) cellStart[c+1] += cellStart[c];
            fragOf.resize(cellStart[nCells]); elemOf.resize(cellStart[nCells]);
        }
    }
    // la passe 2 a decale cellStart : le remettre en place
    for (long c = nCells; c > 0; --c) cellStart[c] = cellStart[c-1];
    cellStart[0] = 0;

    if (verbosity > 5) {
        const long nCellsTot = (long)nc[0]*nc[1]*nc[2];
        long nOcc = 0, mx = 0;
        for (long c = 0; c < nCellsTot; ++c) {
            const long e = cellStart[c+1] - cellStart[c];
            if (e > 0) { ++nOcc; mx = std::max(mx, e); }
        }
        cout << " -- FragLocator: dHat " << dH << " nt " << Ntot << " h " << hCell
            << " nc " << nc[0] << "x" << nc[1] << "x" << nc[2]
            << " cellules " << nCellsTot << " occupees " << nOcc
            << " balayage moyen " << (double)fragOf.size()/std::max(1L,nOcc)
            << " max " << mx << " epsN " << epsN << endl;
    }


}

template<class Mesh>
bool FragLocator<Mesh>::locate(const typename Mesh::Rd& x, int& j, int& k,
                               typename Mesh::Element::RdHat& xhat, double* d2out) const
{
    typedef typename Mesh::Element::RdHat RdHat;
    if (cellStart.size() <= 1) return false;
    int c[3];
    for (int d = 0; d < 3; ++d) {
        c[d] = (invh[d] > 0) ? (int)((x[d] - org[d]) * invh[d]) : 0;
        if (c[d] < 0) c[d] = 0;
        else if (c[d] >= nc[d]) c[d] = nc[d] - 1;
    }
    const long cc = (long)c[0] + nc[0]*((long)c[1] + nc[1]*(long)c[2]);

    int    jb = -1, kb = -1;
    double d2b = 1e300;                 // sentinelle : un NaN ne peut jamais gagner
    RdHat  xb;
    for (int q = cellStart[cc]; q < cellStart[cc+1]; ++q) {
        const int jj = fragOf[q], kk = elemOf[q];
        RdHat  xh;
        double d2;
        if (!ElementLocator<Mesh>::refCoords((*(*frags)[jj])[kk], x, xh, epsT, epsN, d2))
            continue;
        if (d2 < d2b) { jb = jj; kb = kk; d2b = d2; xb = xh; }
        if (d2 <= 0.0) break;           // optimal : aucun candidat ne peut faire mieux
    }
    if (jb < 0) return false;
    j = jb; k = kb; xhat = xb;
    if (d2out) *d2out = d2b;
    return true;
}


template<class Mesh>
static bool allDstVerticesInside(const GFESpace<Mesh>& dstVh, const FragLocator<Mesh>& L) {
    typename Mesh::Element::RdHat xh;
    int j = -1, k = -1;
    const Mesh& Th = dstVh.Th;
    for (int iv = 0; iv < Th.nv; ++iv){
        if (!L.locate(Th(iv), j, k , xh)) return false;
    }
    return true;
}

template<class Mesh1, class Mesh2>
void computeOverlapRankPairs(pcommworld comm, const DistributedMesh<Mesh1>& Dsrc, const DistributedMesh<Mesh2>& Ddst, KN<int>& sendToRanks, KN<int>& recvFromRanks, std::vector<BBox>& allSrc, std::vector<BBox>& allDst) {
    if (!sameComm(Dsrc.comm, Ddst.comm))
        distributedError(Dsrc.comm, "transfer between distributed meshes on different communicators "
                  "(they must have the same ranks in the same order)");
    const int nproc = commSize(comm);
    std::vector<BBox> both(2*nproc);
    const double h = std::max(localMaxEdgeLength(*Dsrc.LocalMesh), localMaxEdgeLength(*Ddst.LocalMesh));
    BBox mySrc = rawBoxOf(*Dsrc.LocalMesh); inflate(mySrc, h);
    BBox myDst = rawBoxOf(*Ddst.LocalMesh); inflate(myDst, h);
    BBox packed[2] = {mySrc, myDst};
    #ifdef PARALLELE
        MPI_Comm cw = ffComm(comm);
        MPI_Allgather(packed, 2*sizeof(BBox), MPI_BYTE, both.data(), 2*sizeof(BBox), MPI_BYTE, cw);
    #else
        both[0] = packed[0]; both[1] = packed[1];
    #endif

    allSrc.assign(nproc, BBox()); allDst.assign(nproc, BBox());
    for (int r = 0; r < nproc; ++r) {
        allSrc[r] = both[2*r]; allDst[r] = both[2*r+1];
    }

    std::vector<int> snd, rcv;
    for (int r = 0; r < nproc; ++r) {
        if (bboxOverlap(mySrc, allDst[r])) snd.push_back(r);
        if (bboxOverlap(allSrc[r], myDst)) rcv.push_back(r);
    }
    sendToRanks = KN<int>(snd.size());
    for (int i=0; i<(int)snd.size(); ++i) sendToRanks[i] = snd[i];
    recvFromRanks = KN<int>(rcv.size());
    for (int i=0; i<(int)rcv.size(); ++i) recvFromRanks[i] = rcv[i];
}

// Je suis destination : je construis MA carte et l'envoie a chaque rang qui m'enverra
// un fragment (recvFromRanks). Je suis source : je recois la carte de chaque rang a qui
// j'enverrai un fragment (sendToRanks). Les listes sont symetriques (test A).
template<class Mesh2>
static void exchangeOccupancy(pcommworld comm, const DistributedMesh<Mesh2>& Ddst,
                              const KN<int>& sendToRanks, const KN<int>& recvFromRanks,
                              const std::vector<BBox>& allDst, std::vector<OccGrid>& occOut)
{
    const int me = commRank(comm);
    OccGrid mine; mine.init(allDst[me], OCC_G);
    const Mesh2& Th = *Ddst.LocalMesh;
    for (int k = 0; k < Th.nt; ++k) { double lo[3], hi[3]; elementBox(Th[k], lo, hi); mine.mark(lo, hi); }

    occOut.assign(sendToRanks.n, OccGrid());
    for (int i = 0; i < sendToRanks.n; ++i) occOut[i].init(allDst[sendToRanks[i]], OCC_G);
#ifdef PARALLELE
    MPI_Comm cw = ffComm(comm);
    const int nS = sendToRanks.n, nR = recvFromRanks.n;
    std::vector<MPI_Request> rq(nS + nR);
    for (int i = 0; i < nS; ++i)                     // Irecv AVANT Isend
        MPI_Irecv(occOut[i].bits.data(), (int)occOut[i].bits.size(), MPI_UINT64_T,
                  sendToRanks[i], TAG_XFER_OCC, cw, &rq[i]);
    for (int j = 0; j < nR; ++j)
        MPI_Isend(mine.bits.data(), (int)mine.bits.size(), MPI_UINT64_T,
                  recvFromRanks[j], TAG_XFER_OCC, cw, &rq[nS + j]);
    if (!rq.empty()) MPI_Waitall((int)rq.size(), rq.data(), MPI_STATUSES_IGNORE);
#else
    for (int i = 0; i < sendToRanks.n; ++i) occOut[i] = mine;
#endif
}

// Sous-maillage des elements marques, dans l'ordre du parent, par copie directe. truncmesh refait un arbre de
// recherche, un nettoyage et les bords pour recoller des sommets que le parent partage deja. Pas d'elements
// de bord : ni les DDL ni la localisation ne s'en servent.
template<class Mesh>
static Mesh* extractElements(const Mesh& Th, const KN<int>& mask, int nkept) {
  const int nve = Mesh::Element::nv;
  KN<int> num(Th.nv, -1);
  for (int k = 0; k < Th.nt; ++k)
    if (mask[k]) for (int i = 0; i < nve; ++i) num[Th(k, i)] = 0;
  int nv = 0;
  for (int i = 0; i < Th.nv; ++i) if (num[i] == 0) num[i] = nv++;       // ordre conserve : orientations aussi

  Mesh* frag = new Mesh();
  frag->set(nv, nkept, 0);
  for (int i = 0; i < Th.nv; ++i)
    if (num[i] >= 0) { typename Mesh::Vertex& w = frag->vertices[num[i]]; (typename Mesh::Rd&)w = Th(i); w.lab = Th(i).lab; }
  int kt = 0;
  for (int k = 0; k < Th.nt; ++k) {
    if (!mask[k]) continue;
    int iv[nve];
    for (int i = 0; i < nve; ++i) iv[i] = num[Th(k, i)];
    frag->elements[kt++].set(frag->vertices, iv, Th[k].lab);
  }
  ffassert(kt == nkept);
  frag->BuildBound();
  frag->BuildAdj();
  return frag;
}

template<class Mesh>
static Mesh* buildFragmentFor(const Mesh& Loc, const BBox& target, KN<int>& n2o, const KN<int>* usable = nullptr,
                              const OccGrid* occ = nullptr, double epsT = 0.0, double epsN = 0.0) {
  const int nv = Mesh::Element::nv;
  const int dHat = Mesh::Element::RdHat::d;
  KN<int> mask(Loc.nt, 0);
  int nkept = 0;

  for (int k = 0; k < Loc.nt; ++k) {
    if (usable && (*usable)[k] < 0) continue;
    bool keep;
    if (occ) {
      // boite de K gonflee de (dHat+1)*epsT*etendue + epsN : couvre toute la zone
      // ou locate() accepte un point dans K (lambda_i >= -epsT)
      double lo[3], hi[3];
      elementBox(Loc[k], lo, hi);
      for (int d = 0; d < 3; ++d) {
        const double m = (dHat + 1) * epsT * (hi[d] - lo[d]) + epsN;
        lo[d] -= m; hi[d] += m;
      }
      keep = occ->touches(lo, hi);
    } else {
      typename Mesh::Rd g;
      for (int i = 0; i < nv; ++i) g += Loc[k][i];
      g /= nv;
      keep = pointInBox(target, g);
    }
    if (keep) { mask[k] = 1; ++nkept; }
  }
  if (nkept == 0) { n2o = KN<int>(0); return nullptr; }

  Mesh* frag = extractElements(Loc, mask, nkept);
  ffassert(frag && frag->nt > 0);

  //frag->BuildGTree();
  n2o = n2oFromSplit(Loc, *frag, mask);
  return frag;
}

template<class Mesh, class R>
static KN<R> fragmentDofVector(const GFESpace<Mesh>& srcVh, const Mesh& frag, const KN<int>& n2o, FragInj* injOut = nullptr)
{
    ffassert(srcVh.TFE.N() == 1);            // espaces composites hors perimetre
    ffassert(srcVh.NbOfDF < INT_MAX);        // FragInj::src est en int
    GFESpace<Mesh> fragVh(frag, *srcVh.TFE[0]);
    // Les DDL sont recopies par position dans l'element : le fragment doit ranger les sommets de chaque
    // element dans le meme ordre que srcVh, sinon ses aretes et ses faces changent d'orientation (RT, Edge, P3).
    const int nv = Mesh::Element::nv;
    for (int k = 0; k < frag.nt; ++k)
        for (int a = 0; a < nv; ++a) for (int b = a + 1; b < nv; ++b)
            ffassert((frag(k, a) < frag(k, b)) == (srcVh.Th(n2o[k], a) < srcVh.Th(n2o[k], b)));
    KN<long> inj = restrictDOFPartial(fragVh, srcVh, n2o);
    const int nd = fragVh.NbOfDF;

    long nHoles = 0;
    for (int d = 0; d < nd; ++d) if (inj[d] < 0) ++nHoles;

    if (injOut) {
        injOut->nd = nd;
        injOut->src.resize(nd);
        for (int d = 0; d < nd; ++d) injOut->src[d] = (int)inj[d];   // -1 conserve
    }

    // Par construction (fragments = elements usable), nHoles == 0 : on n'envoie
    // alors AUCUN masque, le recepteur prend un poids 1. Le masque 0/1 n'est
    // construit que dans le cas degenere ou des DDL n'ont pas d'image.
    if (nHoles == 0) return KN<R>();
    KN<R> sub(nd);
    for (int d = 0; d < nd; ++d) sub[d] = (inj[d] < 0) ? R() : R(1.0);
    return sub;
}

#ifdef PARALLELE
template<class Mesh, class R, class OnFragment>
static void exchangeFragments(pcommworld comm,
                              const KN<int>& sendToRanks, const KN<int>& recvFromRanks,
                              const std::vector<Mesh*>& fragOut,      
                              const std::vector<KN<R> >& subOut,   
                              OnFragment&& onArrive, std::vector<Mesh*>* keepFrags = nullptr, std::vector<KN<R>>* keepDof = nullptr) // onArrive(int j, Mesh&, const KN<R>&)
{
    MPI_Comm cw = ffComm(comm);
    const int nS = sendToRanks.n, nR = recvFromRanks.n;
    ffassert(!keepFrags || keepDof);

    if (keepFrags) {
        keepFrags->assign(nR, nullptr);
        keepDof->assign(nR, KN<R>());
    }

    std::vector<long long> hdrIn(2*nR, 0), hdrOut(2*nS, 0);
    std::vector<Serialize*> ser(nS, nullptr);

    std::vector<MPI_Request> rqH(nR + nS);
    for (int j = 0; j < nR; ++j)
        MPI_Irecv(&hdrIn[2*j], 2, MPI_LONG_LONG, recvFromRanks[j], TAG_XFER_HDR, cw, &rqH[j]);

    for (int i = 0; i < nS; ++i) {
        if (fragOut[i]) {
            ser[i] = new Serialize(fragOut[i]->serialize());   // copie refcountee, pas cher
            hdrOut[2*i]   = (long long)ser[i]->size();
            hdrOut[2*i+1] = (long long)subOut[i].n;
            ffassert(hdrOut[2*i] < (long long)INT_MAX);        // un seul Isend, count en int
            ffassert(hdrOut[2*i+1] * (long long)sizeof(R) < (long long)INT_MAX);
        }
        MPI_Isend(&hdrOut[2*i], 2, MPI_LONG_LONG, sendToRanks[i], TAG_XFER_HDR, cw, &rqH[nR+i]);
    }
    MPI_Waitall(nR + nS, rqH.data(), MPI_STATUSES_IGNORE);

    std::vector<Serialize*> bufIn(nR, nullptr);
    std::vector<KN<R> >     dofIn(nR);          // construits par defaut : unset,
                                                // donc resize() alloue bien
    std::vector<int>        remaining(nR, 0);

    std::vector<MPI_Request> rqR;   rqR.reserve(2*nR);
    std::vector<int>         owner; owner.reserve(2*nR);
    std::vector<MPI_Request> rqS;   rqS.reserve(2*nS);

    // Tous les Irecv AVANT les Isend 
    for (int j = 0; j < nR; ++j) {
        if (hdrIn[2*j] == 0) continue;
        bufIn[j] = new Serialize((size_t)hdrIn[2*j], Fem2D::GenericMesh_magicmesh);
        dofIn[j].resize((long)hdrIn[2*j+1]);
        remaining[j] = 2;
        rqR.resize(rqR.size() + 2);
        owner.push_back(j);
        owner.push_back(j);
        MPI_Irecv((char*)*bufIn[j], (int)hdrIn[2*j], MPI_BYTE,
                  recvFromRanks[j], TAG_XFER_BODY, cw, &rqR[rqR.size()-2]);
        MPI_Irecv((R*)dofIn[j], (int)(hdrIn[2*j+1]*sizeof(R)), MPI_BYTE,
                  recvFromRanks[j], TAG_XFER_DOF, cw, &rqR[rqR.size()-1]);
    }
    for (int i = 0; i < nS; ++i) {
        if (!ser[i]) continue;
        rqS.resize(rqS.size() + 2);
        MPI_Isend((char*)*ser[i], (int)hdrOut[2*i], MPI_BYTE,
                  sendToRanks[i], TAG_XFER_BODY, cw, &rqS[rqS.size()-2]);
        MPI_Isend((R*)subOut[i], (int)(subOut[i].n*sizeof(R)), MPI_BYTE,
                  sendToRanks[i], TAG_XFER_DOF, cw, &rqS[rqS.size()-1]);
    }

    auto cleanup = [&]() {
        if (!rqR.empty()) MPI_Waitall((int)rqR.size(), rqR.data(), MPI_STATUSES_IGNORE);
        if(!rqS.empty()) MPI_Waitall((int)rqS.size(), rqS.data(), MPI_STATUSES_IGNORE);
        for (int i = 0; i < nS; ++i) { delete ser[i]; ser[i] = nullptr; }
        for (int j = 0; j < nR; ++j) { delete bufIn[j]; bufIn[j] = nullptr; }
    };

    // --- boucle d'arrivee : on interpole pendant que le reste arrive --------
    try {
       size_t done = 0;
        while (done < rqR.size()) {
            int t = MPI_UNDEFINED;
            MPI_Waitany((int)rqR.size(), rqR.data(), &t, MPI_STATUS_IGNORE);
            if (t == MPI_UNDEFINED) break;          // plus aucune requete active
            ++done;
            const int j = owner[t];
            if (--remaining[j] > 0) continue;       // l'autre moitie n'est pas arrivee

            Mesh* frag = new Mesh(*bufIn[j]);
            if (!keepFrags) frag->BuildGTree();
            delete bufIn[j];
            bufIn[j] = nullptr;

            if (!keepFrags) onArrive(j, *frag, dofIn[j]);

            if (keepFrags) {
                (*keepFrags)[j] = frag;
                (*keepDof)[j].resize(dofIn[j].n);
                (*keepDof)[j] = dofIn[j];
            }
            else { frag->destroy(); dofIn[j].resize(0); }
        }
    }
    catch(...) {
        cleanup();
        throw;
    }
    cleanup();
}
#else
template<class Mesh, class R, class OnFragment>
static void exchangeFragments(pcommworld,
                              const KN<int>& sendToRanks, const KN<int>& recvFromRanks,
                              const std::vector<Mesh*>& fragOut,
                              const std::vector<KN<R> >& subOut,
                              OnFragment&& onArrive, std::vector<Mesh*>* keepFrags = nullptr, std::vector<KN<R>>* keepDof = nullptr)
{
    ffassert(!keepFrags || keepDof);
    if (keepFrags) {
        keepFrags->assign(recvFromRanks.n, nullptr);
        keepDof->assign(recvFromRanks.n, KN<R>());
    }
    if (recvFromRanks.n && sendToRanks.n && fragOut[0]) {
        Serialize s = fragOut[0]->serialize();
        Mesh* frag = new Mesh(s);
        if (!keepFrags) frag->BuildGTree();
        if (!keepFrags) onArrive(0, *frag, subOut[0]);
        ffassert(!keepFrags || keepDof);
        if (keepFrags) {
            (*keepFrags)[0] = frag;
            (*keepDof)[0] = subOut[0];
        }
        else {
            frag->destroy();
        }
    }
}
#endif

#ifdef PARALLELE
template<class R>
static void exchangeDofOnly(pcommworld comm,
                            const KN<int>& sendToRanks, const KN<int>& recvFromRanks,
                            const std::vector<KN<R> >& subOut,
                            const std::vector<int>& ndSend,
                            const std::vector<int>& colOffset,
                            KN<R>& xcat)
{
    MPI_Comm cw = ffComm(comm);
    const int nS = sendToRanks.n, nR = recvFromRanks.n;
    ffassert((int)ndSend.size() == nS && (int)colOffset.size() == nR+1);
    xcat.resize(colOffset[nR]);

    std::vector<MPI_Request> rq;
    rq.reserve(nR + nS);                       // AUCUNE reallocation ensuite

    for (int j = 0; j < nR; ++j) {             // tous les Irecv AVANT les Isend
        const int nd = colOffset[j+1] - colOffset[j];
        if (nd == 0) continue;
        rq.resize(rq.size() + 1);
        MPI_Irecv((R*)xcat + colOffset[j], (int)(nd*sizeof(R)), MPI_BYTE,
                  recvFromRanks[j], TAG_XFER_DOF, cw, &rq[rq.size()-1]);
    }
    for (int i = 0; i < nS; ++i) {
        if (ndSend[i] == 0) continue;
        ffassert(subOut[i].n >= ndSend[i]);
        rq.resize(rq.size() + 1);
        MPI_Isend((R*)subOut[i], (int)(ndSend[i]*(long)sizeof(R)), MPI_BYTE,
                  sendToRanks[i], TAG_XFER_DOF, cw, &rq[rq.size()-1]);
    }
    if (!rq.empty()) MPI_Waitall((int)rq.size(), rq.data(), MPI_STATUSES_IGNORE);
}
#else
template<class R>
static void exchangeDofOnly(pcommworld, const KN<int>&, const KN<int>& recvFromRanks,
                            const std::vector<KN<R> >& subOut,
                            const std::vector<int>& ndSend,
                            const std::vector<int>& colOffset,
                            KN<R>& xcat)
{
    xcat.resize(colOffset.back());
    if (recvFromRanks.n && !subOut.empty() && ndSend[0] > 0 && colOffset[1] > 0)
        for (int c = 0; c < colOffset[1]; ++c) xcat[c] = subOut[0][c];
}
#endif

struct OccOptions { double epsT = 0.0, epsN = 0.0; };   // marges du filtre : au moins les tolerances finales du plan

// Marges du filtre d'occupation. Volume : les tolerances, deja finales. Surface, courbe : elles ne sont mesurees
// qu'une fois les fragments recus ; on prend l'arete la plus longue des deux maillages, bien plus grande que
// l'ecart entre deux maillages d'une meme surface (h^2/R). Collectif.
template<class Mesh>
static OccOptions occupancyMargins(const DistributedMesh<Mesh>& Dsrc, const DistributedMesh<Mesh>& Ddst, double tolN, double tolT) {
    OccOptions oo; oo.epsT = tolT; oo.epsN = tolN;
    if ((int)Mesh::Element::RdHat::d == (int)Mesh::Rd::d) return oo;
    double h = std::max(localMaxEdgeLength(*Dsrc.LocalMesh), localMaxEdgeLength(*Ddst.LocalMesh));
#ifdef PARALLELE
    const double loc = h;
    MPI_Allreduce(&loc, &h, 1, MPI_DOUBLE, MPI_MAX, ffComm(Dsrc.comm));
#endif
    oo.epsN = std::max(tolN, h);
    return oo;
}

template<class Mesh1, class Mesh2, class OnFragment>
static void collectFragments(const DistributedMesh<Mesh1>& Dsrc,
                             const GFESpace<Mesh1>& srcVh,
                             const DistributedMesh<Mesh2>& Ddst,
                             KN<int>& sendToRanks, KN<int>& recvFromRanks,
                             OnFragment&& onArrive, KN<long>* sentCounts = nullptr, KN<long>* recvCounts = nullptr, std::vector<FragInj>* injOut = nullptr, std::vector<Mesh1*>* keepFrags = nullptr, std::vector<KN<double>>* keepDof = nullptr, const OccOptions* occOpt = nullptr)
{
    std::vector<BBox> allSrc, allDst;
    computeOverlapRankPairs(Dsrc.comm, Dsrc, Ddst, sendToRanks, recvFromRanks, allSrc, allDst);
    std::vector<OccGrid> occ;
    double occEpsT = 0.0, occEpsN = 0.0;
    if (occOpt) {
        exchangeOccupancy(Dsrc.comm, Ddst, sendToRanks, recvFromRanks, allDst, occ);
        // diagonale du domaine source global : majore celle des fragments recus,
        // donc 1e-12*L majore le plancher epsN de FragLocator::build
        double lo[3] = {1e300,1e300,1e300}, hi[3] = {-1e300,-1e300,-1e300};
        for (size_t r = 0; r < allSrc.size(); ++r) if (!allSrc[r].empty)
            for (int d = 0; d < 3; ++d) { lo[d] = std::min(lo[d], allSrc[r].pmin[d]); hi[d] = std::max(hi[d], allSrc[r].pmax[d]); }
        double L2 = 0.0; for (int d = 0; d < 3; ++d) if (hi[d] > lo[d]) L2 += (hi[d]-lo[d])*(hi[d]-lo[d]);
        occEpsT = std::max(occOpt->epsT, 1e-10);
        occEpsN = std::max(occOpt->epsN, 1e-12*std::sqrt(L2));
    }
    if (injOut) injOut->resize(sendToRanks.n);
    if (recvCounts) { recvCounts->resize(recvFromRanks.n); *recvCounts = 0L; }
    const Mesh1* srcGeom = Dsrc.CoverMesh ? Dsrc.CoverMesh : Dsrc.LocalMesh;
    KN<int> cover2local(srcGeom->nt, -1);
    if (Dsrc.CoverMesh){
        ffassert(Dsrc.localToCoverElement.n <= srcGeom->nt);
        for (int k = 0; k < Dsrc.localToCoverElement.n; ++k){
            ffassert(Dsrc.localToCoverElement[k] >= 0 && Dsrc.localToCoverElement[k] < srcGeom->nt);
            cover2local[Dsrc.localToCoverElement[k]] = k;
        }
    }
    else{
        for (int k = 0; k < srcGeom->nt; ++k) cover2local[k] = k;
    }

    KN<int> usable(cover2local);                 // copie : cover2local reste requis plus bas
    const bool haveOwn = (Dsrc.CoverMesh && Dsrc.coverPartition.n == srcGeom->nt);
    if (haveOwn) {
        const int me = Dsrc.rank;
        for (int k = 0; k < srcGeom->nt; ++k)
            if (Dsrc.coverPartition[k] != me) usable[k] = -1;
    }

    if (sentCounts) sentCounts->resize(sendToRanks.n);

    std::vector<Mesh1*> fragOut(sendToRanks.n, nullptr);
    std::vector<KN<double> > subOut(sendToRanks.n);
    for (int i = 0; i < sendToRanks.n; ++i) {
        KN<int> n2oCover;
        fragOut[i] = buildFragmentFor(*srcGeom, allDst[sendToRanks[i]], n2oCover, &usable,
                                      occOpt ? &occ[i] : nullptr, occEpsT, occEpsN);
        if (sentCounts) (*sentCounts)[i] = fragOut[i] ? fragOut[i]->nt : 0;
        if (fragOut[i]) {
            KN<int> n2oLocal(n2oCover.n);
            for (int kc = 0; kc < n2oCover.n; ++kc){
                n2oLocal[kc] = cover2local[n2oCover[kc]];
            }
            subOut[i] = fragmentDofVector<Mesh1, double>(srcVh, *fragOut[i], n2oLocal, injOut ? &(*injOut)[i] : nullptr);
        }
    }

    exchangeFragments(Dsrc.comm, sendToRanks, recvFromRanks, fragOut, subOut, onArrive, keepFrags, keepDof);

    for (int i = 0; i < sendToRanks.n; ++i)
        if (fragOut[i]) fragOut[i]->destroy();
}

// data[4 + c] = composante source qui alimente la composante destination c ; negatif : composante nulle
static KN<int> dataInterpolate(int N) {
    KN<int> data(4 + N);
    data[0] = 0;
    data[1] = op_id;
    data[2] = (transferUncovered == 3) ? 0 : 1; // inside: 0 = prolonger hors de la source
    data[3] = 0;
    for (int c = 0; c < N; ++c) data[4 + c] = c; 
    return data;
}

// Choix des composantes (U2Vc) ; au-dela de U2Vc, la composante c vient de la composante c. Faux si hors bornes.
static bool setComponents(KN<int>& data, const KN_<long>* U2Vc, int Nsrc) {
    bool ok = true;
    for (int c = 0; c < data.n - 4; ++c) {
        if (U2Vc && c < U2Vc->N()) data[4 + c] = (*U2Vc)[c] < 0 ? -1 : (int)(*U2Vc)[c];
        if (data[4 + c] >= Nsrc) ok = false;
    }
    return ok;
}

struct SearchMethodGuard {
    long saved;
    SearchMethodGuard() : saved(searchMethod) { searchMethod = 0; }
    ~SearchMethodGuard() { searchMethod = saved; }
};

template<class R>
static void applyOp(const TransferOp& A, const KN_<R>& x, KN<R>& y) {
    const int nb = (int)A.rowId.size();
    for (int s = 0; s < nb; ++s) {
        R acc = R();
        for (int q = A.start[s]; q < A.start[s+1]; ++q) acc += A.val[q] * x[A.col[q]];
        y[A.rowId[s]] += acc;
    }
}

// ---------------------------------------------------------------------------
// Prolongement hors de la source (transferUncovered = 3, ou inside = false) : un point que
// personne ne contient prend la valeur du point de la source le plus proche, comme en sequentiel.
// Chaque rang cherche dans ses elements POSSEDES ; le minimum sur les rangs est le point le plus
// proche du domaine entier, donc sur le vrai bord : inutile de reconnaitre les interfaces.
// ---------------------------------------------------------------------------

// Points non localises, et termes de la matrice d'interpolation qui en dependent.
struct MissingPoints {
    struct Term { int row, pt, comp; double coef; };   // ligne destination, point, composante source
    std::vector<R3>   x;
    std::vector<Term> terms;
};

// Point du segment (n = 2) ou du triangle (n = 3) Q le plus proche de x :
// coordonnees barycentriques l, retourne la distance au carre.
static double nearestOnSimplex(int n, const R3* Q, const R3& x, double* l) {
    const R3 AB(Q[0], Q[1]), AX(Q[0], x);
    if (n == 2) {
        const double ab2 = (AB, AB);
        l[1] = ab2 > 0 ? std::min(1.0, std::max(0.0, (AX, AB) / ab2)) : 0.0;
        l[0] = 1.0 - l[1];
        return R3(x, l[0]*Q[0] + l[1]*Q[1]).norme2();
    }
    const R3 AC(Q[0], Q[2]), N = AB^AC;
    const double N2 = (N, N);
    if (N2 > 0) {
        l[1] = det(AX, AC, N) / N2;
        l[2] = det(AB, AX, N) / N2;
        l[0] = 1.0 - l[1] - l[2];
        if (l[0] >= 0 && l[1] >= 0 && l[2] >= 0)
            return R3(x, l[0]*Q[0] + l[1]*Q[1] + l[2]*Q[2]).norme2();
    }
    double best = 1e300;                     // projection hors du triangle : meilleure des 3 aretes
    for (int e = 0; e < 3; ++e) {
        const int a = (e + 1) % 3, b = (e + 2) % 3;
        const R3 E[2] = { Q[a], Q[b] };
        double m[2];
        const double d2 = nearestOnSimplex(2, E, x, m);
        if (d2 < best) { best = d2; l[e] = 0.0; l[a] = m[0]; l[b] = m[1]; }
    }
    return best;
}

static double boxDist2(const double* lo, const double* hi, const R3& x) {
    double s = 0.0;
    for (int d = 0; d < 3; ++d) { const double t = std::max(0.0, std::max(lo[d] - x[d], x[d] - hi[d])); s += t*t; }
    return s;
}

// Candidat au plus proche. A distance egale (P0, P1dc...), le barycentre de l'element departage :
// le choix ne depend ni du nombre de rangs ni de la partition.
struct NearestHit {
    double d2 = 1e300, g[3] = {1e300, 1e300, 1e300};
    bool operator<(const NearestHit& o) const {
        if (d2 != o.d2) return d2 < o.d2;
        return std::lexicographical_compare(g, g + 3, o.g, o.g + 3);
    }
};

// Recherche du plus proche dans les elements possedes : arbre de boites sur les faces du bord
// en volume, sur les elements eux-memes pour MeshS et MeshL.
template<class Mesh>
struct NearestSource {
    typedef typename Mesh::Element Element;
    static const bool volume = ((int)Element::RdHat::d == (int)Mesh::Rd::d);
    struct Item { int k, iv[3]; R3 c; };
    struct Node { double lo[3], hi[3]; int first, n, right; };       // n > 0 : feuille
    const Mesh& Th;
    const int nq;                            // sommets d'une face (volume) ou d'un element
    std::vector<Item> item;
    std::vector<Node> node;
    BBox box;

    NearestSource(const Mesh& T, const DistributedMesh<Mesh>& D)
        : Th(T), nq(volume ? (int)Element::nva : (int)Element::nv) {
        const bool haveOwn = (D.CoverMesh && D.coverPartition.n == D.CoverMesh->nt && D.localToCoverElement.n == Th.nt);
        for (int k = 0; k < Th.nt; ++k) {
            if (haveOwn && D.coverPartition[D.localToCoverElement[k]] != D.rank) continue;
            for (int f = 0; f < (volume ? (int)Element::nea : 1); ++f) {
                if (volume) { int ff = f; const int kk = Th.ElementAdj(k, ff); if (kk >= 0 && kk != k) continue; }
                Item t; t.k = k;
                for (int i = 0; i < nq; ++i) { t.iv[i] = volume ? Element::nvadj[f][i] : i; t.c += (R3)Th[k][t.iv[i]]; }
                t.c /= nq;
                item.push_back(t);
            }
        }
        if (!item.empty()) { node.reserve(item.size()); split(0, (int)item.size()); }
        box = BBox(); box.empty = item.empty();
        if (!box.empty) for (int d = 0; d < 3; ++d) { box.pmin[d] = node[0].lo[d]; box.pmax[d] = node[0].hi[d]; }
    }

    int split(int a, int b) {
        const int me = (int)node.size();
        node.push_back(Node());
        Node N; N.first = a; N.n = b - a; N.right = -1;
        double cl[3], ch[3];
        for (int d = 0; d < 3; ++d) { N.lo[d] = cl[d] = 1e300; N.hi[d] = ch[d] = -1e300; }
        for (int q = a; q < b; ++q)
            for (int d = 0; d < 3; ++d) {
                cl[d] = std::min(cl[d], item[q].c[d]); ch[d] = std::max(ch[d], item[q].c[d]);
                for (int i = 0; i < nq; ++i) {
                    const double s = Th[item[q].k][item[q].iv[i]][d];
                    N.lo[d] = std::min(N.lo[d], s); N.hi[d] = std::max(N.hi[d], s);
                }
            }
        if (b - a > 4) {
            int ax = 0;
            for (int d = 1; d < 3; ++d) if (ch[d] - cl[d] > ch[ax] - cl[ax]) ax = d;
            const int m = (a + b) / 2;
            std::nth_element(item.begin() + a, item.begin() + m, item.begin() + b,
                             [ax](const Item& p, const Item& q) { return p.c[ax] < q.c[ax]; });
            N.n = 0;
            split(a, m);                     // fils gauche : noeud me+1
            N.right = split(m, b);
        }
        node[me] = N;
        return me;
    }

    // Plus proche de x : element k, coordonnees barycentriques lam dans k.
    NearestHit find(const R3& x, int& k, double* lam) const {
        NearestHit best;
        k = -1;
        if (node.empty()) return best;
        std::vector<int> st(1, 0);
        while (!st.empty()) {
            const int in = st.back(); st.pop_back();
            const Node& N = node[in];
            if (boxDist2(N.lo, N.hi, x) * (1.0 - 1e-12) > best.d2) continue;   // garder les ex aequo
            if (N.n == 0) {
                const Node &L = node[in + 1], &R = node[N.right];
                const bool leftFirst = boxDist2(L.lo, L.hi, x) <= boxDist2(R.lo, R.hi, x);
                st.push_back(leftFirst ? N.right : in + 1);
                st.push_back(leftFirst ? in + 1 : N.right);
                continue;
            }
            for (int q = N.first; q < N.first + N.n; ++q) {
                const Item& t = item[q];
                const Element& K = Th[t.k];
                R3 Q[3]; double l[3];
                for (int i = 0; i < nq; ++i) Q[i] = K[t.iv[i]];
                NearestHit h;
                h.d2 = nearestOnSimplex(nq, Q, x, l);
                if (h.d2 > best.d2) continue;
                R3 G; for (int i = 0; i < Element::nv; ++i) G += (R3)K[i];
                for (int d = 0; d < 3; ++d) h.g[d] = G[d];
                if (!(h < best)) continue;
                best = h; k = t.k;
                for (int i = 0; i < Element::nv; ++i) lam[i] = 0.0;
                for (int i = 0; i < nq; ++i) lam[t.iv[i]] = l[i];
            }
        }
        return best;
    }
};

// in[r] = ce que le rang r m'envoie. T : type simple, copie octet a octet.
template<class T>
static void exchangeLists(pcommworld comm, const std::vector<std::vector<T> >& out, std::vector<std::vector<T> >& in) {
    const int np = (int)out.size();
    in.assign(np, std::vector<T>());
#ifdef PARALLELE
    MPI_Comm cw = ffComm(comm);
    std::vector<int> ns(np), nr(np), ds(np + 1, 0), dr(np + 1, 0);
    for (int r = 0; r < np; ++r) {
        ffassert(out[r].size() * sizeof(T) < (size_t)INT_MAX);
        ns[r] = (int)(out[r].size() * sizeof(T));
    }
    MPI_Alltoall(ns.data(), 1, MPI_INT, nr.data(), 1, MPI_INT, cw);
    long ts = 0, tr = 0;
    for (int r = 0; r < np; ++r) { ts += ns[r]; tr += nr[r]; ffassert(ts < INT_MAX && tr < INT_MAX); ds[r+1] = (int)ts; dr[r+1] = (int)tr; }
    std::vector<T> bs(ts / sizeof(T)), br(tr / sizeof(T));
    for (int r = 0; r < np; ++r) std::copy(out[r].begin(), out[r].end(), bs.begin() + ds[r] / sizeof(T));
    MPI_Alltoallv(bs.data(), ns.data(), ds.data(), MPI_BYTE, br.data(), nr.data(), dr.data(), MPI_BYTE, cw);
    for (int r = 0; r < np; ++r) in[r].assign(br.begin() + dr[r] / sizeof(T), br.begin() + dr[r+1] / sizeof(T));
#else
    in = out;
#endif
}

// Complete P->op avec les points non localises. Collectif. Retourne la plus grande distance.
// Les DDL source necessaires s'ajoutent aux listes d'envoi du plan : l'application du plan et
// l'assemblage de la matrice n'ont rien a savoir du prolongement.
template<class Mesh>
static double extrapolatePlan(TransferPlan<Mesh>* P, const GFESpace<Mesh>& srcVh, const MissingPoints& miss, int op) {
    typedef typename Mesh::Element Element;
    typedef typename Element::RdHat RdHat;
    typedef typename GFESpace<Mesh>::FElement FElement;
    struct Query { double x[3]; };

    const int np = commSize(P->comm), me = commRank(P->comm);
    const NearestSource<Mesh> S(srcVh.Th, *P->Dsrc);
    const int nx = (int)miss.x.size();

    // 1. a quels rangs demander : ceux dont la boite peut contenir mieux que la borne garantie
    std::vector<BBox> box(np, S.box);
#ifdef PARALLELE
    MPI_Allgather(&S.box, sizeof(BBox), MPI_BYTE, box.data(), sizeof(BBox), MPI_BYTE, ffComm(P->comm));
#endif
    std::vector<std::vector<Query> > ask(np), asked;
    std::vector<std::vector<int> >   askPt(np);
    for (int p = 0; p < nx; ++p) {
        const R3& x = miss.x[p];
        double bound = 1e300;                // le coin le plus eloigne d'une boite non vide majore la distance
        for (int r = 0; r < np; ++r) if (!box[r].empty) {
            double s = 0.0;
            for (int d = 0; d < 3; ++d) { const double t = std::max(std::abs(x[d] - box[r].pmin[d]), std::abs(x[d] - box[r].pmax[d])); s += t*t; }
            bound = std::min(bound, s);
        }
        const Query q = { { x.x, x.y, x.z } };
        for (int r = 0; r < np; ++r)
            if (!box[r].empty && boxDist2(box[r].pmin, box[r].pmax, x) * (1.0 - 1e-12) <= bound) { ask[r].push_back(q); askPt[r].push_back(p); }
    }
    exchangeLists(P->comm, ask, asked);

    // 2. chaque rang interroge repond son meilleur candidat ; le demandeur choisit
    struct Found { int k; double lam[4]; };
    std::vector<std::vector<NearestHit> > ans(np), got;
    std::vector<std::vector<Found> >      mine(np);
    for (int r = 0; r < np; ++r)
        for (const Query& q : asked[r]) {
            Found f = {};
            ans[r].push_back(S.find(R3(q.x[0], q.x[1], q.x[2]), f.k, f.lam));
            mine[r].push_back(f);
        }
    exchangeLists(P->comm, ans, got);

    std::vector<NearestHit> best(nx);
    std::vector<int> winner(nx, -1);
    for (int r = 0; r < np; ++r)             // rangs croissants : a egalite stricte, le plus petit gagne
        for (size_t q = 0; q < got[r].size(); ++q) {
            const int p = askPt[r][q];
            if (got[r][q] < best[p]) { best[p] = got[r][q]; winner[p] = r; }
        }
    std::vector<std::vector<int> > pick(np), picked, pickPt(np);
    for (int r = 0; r < np; ++r)
        for (size_t q = 0; q < askPt[r].size(); ++q)
            if (winner[askPt[r][q]] == r) { pick[r].push_back((int)q); pickPt[r].push_back(askPt[r][q]); }
    exchangeLists(P->comm, pick, picked);

    // 3. le gagnant envoie, par point : fonctions de base au point projete et rang de leurs DDL
    //    dans la liste extra[r] des DDL source que je devrai desormais fournir au rang r
    const GTypeOfFE<Mesh>* tfe = srcVh.TFE[0];
    const int nb = tfe->NbDoF, N = tfe->N;
    std::vector<std::vector<int> >    extra(np), idx(np), idxIn;
    std::vector<std::vector<double> > phi(np), phiIn;
    std::vector<int> nExtra(np, 0), nExtraIn(np, 0);
    KNMK<double> fb(nb, N, last_operatortype);
    for (int r = 0; r < np; ++r) {
        std::map<int, int> pos;
        for (int q : picked[r]) {
            const Found& f = mine[r][q];
            const Element& K = srcVh.Th[f.k];
            const FElement KV = srcVh[f.k];
            RdHat Ph;
            for (int d = 0; d < RdHat::d; ++d) Ph[d] = f.lam[d + 1];
            fb = 0.0;
            tfe->FB((What_d)(1 << op), srcVh.Th, K, Ph, fb);
            for (int i = 0; i < nb; ++i) {
                const std::pair<std::map<int, int>::iterator, bool> in = pos.insert(std::make_pair(KV(i), (int)extra[r].size()));
                if (in.second) extra[r].push_back(KV(i));
                idx[r].push_back(in.first->second);
                for (int c = 0; c < N; ++c) phi[r].push_back(fb(i, c, op));
            }
        }
        nExtra[r] = (int)extra[r].size();
    }
    exchangeLists(P->comm, idx, idxIn);
    exchangeLists(P->comm, phi, phiIn);
#ifdef PARALLELE
    MPI_Alltoall(nExtra.data(), 1, MPI_INT, nExtraIn.data(), 1, MPI_INT, ffComm(P->comm));
#else
    nExtraIn = nExtra;
#endif

    // 4. listes d'echange. Un seul rang (XFER_SINGLE_RANK) : les colonnes sont les DDL source
    //    locaux, rien a echanger.
    std::vector<int> firstCol(np, 0);        // colonne du premier DDL supplementaire recu de r
    const bool single = (P->path == XFER_SINGLE_RANK);
    if (!single) {
        std::vector<int> to((int*)P->sendToRanks, (int*)P->sendToRanks + P->sendToRanks.n);
        std::vector<int> from((int*)P->recvFromRanks, (int*)P->recvFromRanks + P->recvFromRanks.n);
        for (int r = 0; r < np; ++r) {
            if (nExtra[r] > 0) {
                size_t i = std::find(to.begin(), to.end(), r) - to.begin();
                if (i == to.size()) { to.push_back(r); P->inj.push_back(FragInj()); }
                FragInj& J = P->inj[i];
                KN<int> src(J.nd + nExtra[r]);
                for (int d = 0; d < J.nd; ++d) src[d] = J.src[d];
                for (int d = 0; d < nExtra[r]; ++d) src[J.nd + d] = extra[r][d];
                J.nd = (int)src.n; J.src.resize(src.n); J.src = src;
            }
            if (nExtraIn[r] > 0 && std::find(from.begin(), from.end(), r) == from.end()) { from.push_back(r); P->ndFrag.push_back(0); }
        }
        const std::vector<int> old(P->colOffset);
        const int nR = (int)from.size(), nOld = (int)old.size() - 1;
        std::vector<int> shift(nR, 0);
        P->colOffset.assign(nR + 1, 0);
        long tot = 0;
        for (int j = 0; j < nR; ++j) {
            const int r = from[j];
            shift[j] = (int)tot - (j < nOld ? old[j] : 0);
            firstCol[r] = (int)tot + P->ndFrag[j];
            P->ndFrag[j] += nExtraIn[r];
            tot += P->ndFrag[j]; ffassert(tot < INT_MAX);
            P->colOffset[j + 1] = (int)tot;
        }
        for (int& c : P->op.col)             // fragment j : old[j] <= c < old[j+1]
            c += shift[std::upper_bound(old.begin(), old.end(), c) - old.begin() - 1];
        P->op.ncol = (int)tot;
        P->sendToRanks.resize((long)to.size());
        for (int i = 0; i < (int)to.size(); ++i) P->sendToRanks[i] = to[i];
        P->recvFromRanks.resize((long)from.size());
        for (int j = 0; j < (int)from.size(); ++j) P->recvFromRanks[j] = from[j];
    }

    // 5. lignes supplementaires de l'operateur
    std::vector<int> slot(nx, -1);
    for (int r = 0; r < np; ++r) for (size_t s = 0; s < pickPt[r].size(); ++s) slot[pickPt[r][s]] = (int)s;
    for (const MissingPoints::Term& t : miss.terms) {
        const int r = winner[t.pt], s = slot[t.pt];
        ffassert(r >= 0 && s >= 0);
        const size_t before = P->op.col.size();
        double sum = 0.0;
        for (int i = 0; i < nb; ++i) {
            const double c = t.coef * phiIn[r][((size_t)s * nb + i) * N + t.comp];
            if (std::abs(c) <= 1e-13) continue;
            const int id = idxIn[r][(size_t)s * nb + i];
            P->op.col.push_back(single ? extra[me][id] : firstCol[r] + id);
            P->op.val.push_back(c);
            sum += c;
        }
        if (P->op.col.size() > before) { P->op.rowId.push_back(t.row); P->op.start.push_back((int)P->op.col.size()); }
        if (std::abs(P->cover[t.row]) > COVER_EMPTY_TOL) P->cover[t.row] += sum;    // DDL a plusieurs points
    }
    ffassert(P->op.col.size() < (size_t)INT_MAX);

    double dmax = 0.0;
    for (int p = 0; p < nx; ++p) dmax = std::max(dmax, std::sqrt(best[p].d2));
#ifdef PARALLELE
    double loc = dmax;
    MPI_Allreduce(&loc, &dmax, 1, MPI_DOUBLE, MPI_MAX, ffComm(P->comm));
#endif
    return dmax;
}

// DDL destination non couverts : comptes sur tous les rangs (recouvrement compris), signales a CHAQUE plan.
// Prolonges si extrapolate ; sinon, avec transferUncovered = 2, detruit P et leve une erreur collective.
template<class Mesh>
static void reportCoverage(TransferPlan<Mesh>* P, const char* where, bool extrapolate, const GFESpace<Mesh>& srcVh, const MissingPoints& miss, int op) {
    const CoverStats s = coverageOf(P->cover);
    pcommworld comm = P->Dsrc->comm;
    long loc[3] = { s.nEmpty, s.nPartial, s.nRows };
    long glo[3] = { loc[0], loc[1], loc[2] };
    #ifdef PARALLELE
    MPI_Allreduce(loc, glo, 3, MPI_LONG, MPI_SUM, ffComm(comm));
    #endif
    const bool root = (commRank(comm) == 0);
    if (glo[1] > 0 && verbosity > 0 && root)
        cout << " -- " << where << ": " << glo[1] << " destination dof(s) only partially covered" << endl;
    if (extrapolate) {
        long nx = (long)miss.x.size(), gx = nx;
        #ifdef PARALLELE
        MPI_Allreduce(&nx, &gx, 1, MPI_LONG, MPI_SUM, ffComm(comm));
        #endif
        if (gx == 0) return;
        const double dmax = extrapolatePlan(P, srcVh, miss, op);
        if (verbosity > 0 && root)
            cout << " -- " << where << ": " << glo[0] << " destination dof(s) of " << glo[2]
                 << " outside the source mesh, extended from its nearest point (max distance " << dmax << ")" << endl;
        return;
    }
    if (glo[0] == 0) return;

    if (agreeOnStatus(transferUncovered == 2 ? 1 : 0, comm)) {
        std::string msg = std::string(where) + ": " + std::to_string(glo[0]) + " destination dof(s) of "
                        + std::to_string(glo[2]) + " are outside the source mesh (transferUncovered = 2)";
        P->destroy();
        distributedError(comm, msg.c_str());
    }
    if (transferUncovered != 0 && root) {
        static bool first = true;
        cerr << "Warning: " << where << ": " << glo[0] << " destination dof(s) of " << glo[2]
             << " are outside the source mesh and set to zero." << endl;
        if (first) cerr << "  (transferUncovered = 0: no warning, = 2: error, = 3: extend from the nearest point; transferCoverage(plan, c[]) locates them)" << endl;
        first = false;
    }
}

// cover[i] : diviseur de la ligne i, 0 si le DDL destination i n'est pas couvert.
//  - DDL ponctuels (Lagrange) : somme des coefficients, qui vaut 1 aux arrondis pres ;
//  - flux ou circulations (RT, Edge) : cette somme n'a pas de sens. 1 si tous les points d'integration du DDL
//    sont dans la source, 0 sinon : une integrale incomplete serait une valeur fausse.
template<class Mesh>
static void buildFragmentOperators(const GFESpace<Mesh>& dstVh, const GFESpace<Mesh>& srcVh,
                                   const std::vector<Mesh*>& frags,
                                   const std::vector<KN<double> >& dofIn,
                                   const int* data,
                                   TransferOp& A, std::vector<int>& ndFrag, std::vector<int>& colOffset,
                                   KN<double>& cover, double epsNRequested = 0.0, double epsTRequested = 0.0, MissingPoints* miss = nullptr, const FragLocator<Mesh>* preBuilt = nullptr)
{
    typedef typename Mesh::Element          Element;
    typedef typename Element::RdHat         RdHat;
    typedef typename GFESpace<Mesh>::FElement FElement;

    const int nR = (int)frags.size();
    A = TransferOp();
    A.nrow = dstVh.NbOfDF;
    ndFrag.assign(nR, 0);
    const bool pointwise = !isVectorFE(srcVh) && !isVectorFE(dstVh);
    cover.resize(dstVh.NbOfDF); cover = pointwise ? 0.0 : 1.0;

    ffassert(srcVh.TFE.N() == 1 && dstVh.TFE.N() == 1);
    const GTypeOfFE<Mesh>* tfeSrc = srcVh.TFE[0];

    FragLocator<Mesh> Lown;
    if (!preBuilt) Lown.build(frags, epsNRequested, epsTRequested);
    const FragLocator<Mesh>& L = preBuilt ? *preBuilt : Lown;

    std::vector<GFESpace<Mesh>*> fragVh(nR, nullptr);
    std::vector<char> owned(nR, 0);
    for (int j = 0; j < nR; ++j)
        if (frags[j]) {
            if (frags[j] == &srcVh.Th) {
                fragVh[j] = const_cast<GFESpace<Mesh>*>(&srcVh);
                owned[j]  = 0;
            } else {
                fragVh[j] = new GFESpace<Mesh>(*frags[j], *tfeSrc);
                owned[j]  = 1;
            }
            ndFrag[j] = fragVh[j]->NbOfDF;
        }

        colOffset.assign(nR + 1, 0);
    long totCol = 0;
    for (int j = 0; j < nR; ++j) { totCol += ndFrag[j]; ffassert(totCol < INT_MAX); colOffset[j+1] = (int)totCol; }
    A.ncol = colOffset[nR];

    // poids par fragment pour cover : masque 0/1, chi (np=1), ou nullptr = poids 1
    std::vector<const double*> wFrag(nR, nullptr);
    for (int j = 0; j < nR; ++j)
        if (dofIn[j].n > 0) { ffassert(dofIn[j].n >= (long)ndFrag[j]); wFrag[j] = &dofIn[j][0]; }
    
    struct Stage { int ldf; int col; double v; }; // ldf = DDL local de l'élément destination
    std::vector< Stage > stage, sorted;
    std::vector<int> cnt, fillAt;

    // parametres d'interpolation
    int op = data[1];
    const int* iU2V = data + 4;
    op = (op == 3) ? op_dz : op;
    const What_d whatd = (What_d)(1 << op);
    const double eps = 1.0e-13;

    const int nbdfVK = tfeSrc->NbDoF;
    const int NVh    = tfeSrc->N;
    const int sfb1   = NVh * last_operatortype * nbdfVK;

    // Estimation : une ligne recoit au plus les DDL scalaires de sa composante.
    // Exacte pour [Pk]^N ; sous-estimee pour [P2,P2,P1] (le vector grandit, resultat juste).
    // Les pages reservees jamais ecrites ne sont pas residentes (RSS).
    const long est = (long)dstVh.NbOfDF * std::max(1, nbdfVK / std::max(1, NVh));
    A.col.reserve(est); A.val.reserve(est);
    A.rowId.reserve(dstVh.NbOfDF); A.start.reserve(dstVh.NbOfDF + 1);
    A.start.push_back(0);

    InterpolationMatrix<RdHat> ipmat(dstVh);
    const int nbp = ipmat.np;

    KN<double> kv(sfb1 * nbp);
    double* v = kv;
    std::vector<int>   jf(nbp, -1), kf(nbp, -1);
    std::vector<char>  found(nbp, 0);
    std::vector<char>  need(nbp, 0);         // point utile : au moins un DDL pas encore traite
    std::vector<RdHat> xh(nbp);
    std::vector<int>   ptMiss(nbp, -1);      // numero dans miss->x du point non localise

    KN<bool> fait(dstVh.NbOfDF); fait = false;

    for (int it = 0; it < dstVh.Th.nt; ++it) {
        FElement KU = dstVh[it];

        // si tous les DDL de l'element sont deja traites, aucune localisation
        bool todo = false;
        for (int df = 0; df < KU.NbDoF(); ++df) if (!fait[KU(df)]) { todo = true; break; }
        if (!todo) continue;

        ipmat.set(KU);
        const Element& TU = dstVh.Th[it];

        // un point dont tous les DDL ont ete traites par un element precedent n'est pas relocalise
        std::fill(need.begin(), need.end(), 0);
        for (int i = 0; i < ipmat.ncoef; ++i)
            if (!fait[KU(ipmat.dofe[i])] && iU2V[ipmat.comp[i]] >= 0) need[ipmat.p[i]] = 1;

        for (int p = 0; p < nbp; ++p) {
            found[p] = 0;
            if (!need[p]) continue;
            int j = -1, k = -1;
            found[p] = L.locate(TU(ipmat.P[p]), j, k, xh[p]) ? 1 : 0;
            jf[p] = j; kf[p] = k; ptMiss[p] = -1;
            if (found[p]) {
                KNMK_<double> fb(v + p*sfb1, nbdfVK, NVh, last_operatortype);
                tfeSrc->FB(whatd, *frags[j], (*frags[j])[k], xh[p], fb);
            }
        }

        for (int i = 0; i < ipmat.ncoef; ++i) {
            const int dfu = KU(ipmat.dofe[i]);
            if (fait[dfu]) continue;
            const int p = ipmat.p[i];
            const int jU = ipmat.comp[i];
            const int jV = iU2V[jU];
            ffassert(jV < NVh);
            if (jV < 0) { if (pointwise) cover[dfu] = 1.0; continue; }   // composante nulle demandee : pas un trou
            const double aipj = ipmat.coef[i];
            if (!found[p]) {                         // hors de la source (inside)
                if (!pointwise && aipj != 0.0) cover[dfu] = 0.0;
                if (miss) {
                    if (ptMiss[p] < 0) { ptMiss[p] = (int)miss->x.size(); miss->x.push_back(TU(ipmat.P[p])); }
                    miss->terms.push_back({dfu, ptMiss[p], jV, aipj});
                }
                continue;
            }
            const int j = jf[p], k = kf[p];
            FElement KV = (*fragVh[j])[k];
            KNMK_<double> fb(v + p*sfb1, nbdfVK, NVh, last_operatortype);
            KN_<double> fbj(fb('.', jV, op));
            const double tol = eps / std::abs(aipj);     // fbj * aipj est sans dimension, pas fbj (RT : 1/h^2)
            double sum = cover[dfu];
            for (int idfv = 0; idfv < nbdfVK; ++idfv)
                if (std::abs(fbj[idfv]) > tol) {
                    const double c = fbj[idfv] * aipj;
                    stage.push_back({ipmat.dofe[i], colOffset[j] + KV(idfv), c});
                    sum += c * (wFrag[j] ? wFrag[j][KV(idfv)] : 1.0);
                }
            if (pointwise) cover[dfu] = sum;
        }

        // vidage du tampon : tri par comptage STABLE sur le DDL local, puis
        // une ligne CSR par DDL local touche (l'ordre interne de la ligne est conserve)
        if (!stage.empty()) {
            const int nl = KU.NbDoF();
            cnt.assign(nl + 1, 0);
            for (const Stage& e : stage) cnt[e.ldf + 1]++;
            for (int l = 0; l < nl; ++l) cnt[l + 1] += cnt[l];
            fillAt.assign(cnt.begin(), cnt.end() - 1);
            sorted.resize(stage.size());
            for (const Stage& e : stage) sorted[fillAt[e.ldf]++] = e;
            for (int l = 0; l < nl; ++l) {
                if (cnt[l + 1] == cnt[l]) continue;
                if (!pointwise && !miss && cover[KU(l)] == 0.0) continue;    // integrale incomplete : 0
                A.rowId.push_back(KU(l));
                for (int q = cnt[l]; q < cnt[l + 1]; ++q) {
                    A.col.push_back(sorted[q].col);
                    A.val.push_back(sorted[q].v);
                }
                A.start.push_back((int)A.col.size());
            }
            stage.clear();
        }
        // marquage INCONDITIONNEL de tous les DDL de l'element : cf.
        // lgmat.cpp:967-971. Ne marquer que les DDL resolus resoudrait
        // davantage de lignes et ferait bouger les comptes de couverture.
        for (int df = 0; df < KU.NbDoF(); ++df) fait[KU(df)] = true;
    }
    ffassert(A.col.size() < (size_t)INT_MAX); // start est en int
    for (int j = 0; j < nR; ++j) if (owned[j]) delete fragVh[j];
}

template<class Mesh>
static bool detectTolerances(const GFESpace<Mesh>& dstVh, const std::vector<Mesh*>& frags,
                             pcommworld comm, double& tolN, double& tolT)
{
    // En volume, un point est dans un tetraedre ou n'y est pas : LocateByDim<3> rend toujours dist2 = 0
    if ((int)Mesh::Element::RdHat::d == (int)Mesh::Rd::d) return true;
    double dMax = 0.0, rel = 0.0, hRef = 0.0;
    long   nOK = 0;
    {
        FragLocator<Mesh> L;
        L.build(frags, 0.0, 0.0, 0.25);      // epsN = h/4, epsT au plancher
        hRef = L.hCell;
        if (hRef > 0) {
            const Mesh& Th = dstVh.Th;
            typename Mesh::Element::RdHat xh;
            int j = -1, k = -1;
            for (int iv = 0; iv < Th.nv; ++iv) {
                double d2 = 0.0;
                if (L.locate(Th(iv), j, k, xh, &d2)) { ++nOK; dMax = std::max(dMax, std::sqrt(d2)); }
            }
            rel = dMax/hRef;
        }
    }

    double loc[3] = { dMax, rel, hRef }, glo[3] = { loc[0], loc[1], loc[2] };
    long   lc = nOK, gc = nOK;
    #ifdef PARALLELE
    if (commSize(comm) > 1) {
        MPI_Comm cw = ffComm(comm);
        MPI_Allreduce(loc, glo, 3, MPI_DOUBLE, MPI_MAX, cw);
        MPI_Allreduce(&lc, &gc, 1, MPI_LONG, MPI_SUM, cw);
    }
    #endif
    hRef = glo[2];                            // hRef GLOBAL : la decision doit etre
    if (!(hRef > 0)) return false;    

    if (gc == 0) {                            // aucun echantillon : indecidable
        if (verbosity > 0 && commRank(comm) == 0)
            cerr << "Warning: transferPlan: tolerances non mesurables (aucun point"
                    " destination interieur a la source) ; tolN/tolT inchangees." << endl;
        return false;
    }
    const double dg = glo[0]; rel = glo[1];
    if (dg <= 1e-10*hRef) return true;        // conforme : les planchers de build() suffisent

    tolN = std::max(tolN, std::pow(2.0, std::ceil(std::log2(4.0*dg))));
    tolT = std::max(tolT, std::pow(2.0, std::ceil(std::log2(32.0*rel*rel))));
    if (verbosity > 0 && commRank(comm) == 0)
        cout << " -- transferPlan: ecart geometrique " << dg << " (h " << hRef
             << ", relatif " << rel << ", " << gc << " echantillons)"
             << " -> tolN " << tolN << " tolT " << tolT << endl;
    return true;
}

static void morseToTransferOp(const MatriceMorse<double>& M, TransferOp& A) {
    ffassert(M.fortran == 0 && M.half == 0);
    const int n = M.n; const long nz = (long)M.nnz;
    ffassert(nz < INT_MAX);
    std::vector<int> cnt(n + 1, 0);
    for (long k = 0; k < nz; ++k) cnt[M.i[k] + 1]++;
    for (int r = 0; r < n; ++r) cnt[r + 1] += cnt[r];
    std::vector<int> at(cnt.begin(), cnt.end() - 1);
    A = TransferOp(); A.nrow = n; A.ncol = M.m;
    A.col.resize(nz); A.val.resize(nz);
    for (long k = 0; k < nz; ++k) { const int q = at[M.i[k]]++; A.col[q] = M.j[k]; A.val[q] = M.aij[k]; }
    A.start.push_back(0);
    for (int r = 0; r < n; ++r)
        if (cnt[r + 1] > cnt[r]) { A.rowId.push_back(r); A.start.push_back(cnt[r + 1]); }
}

template<class Mesh>
static void checkTransferSpaces(const GFESpace<Mesh>& srcVh, const GFESpace<Mesh>& dstVh, pcommworld comm, const char* where, bool sameN = true)
{
    std::string msg;
    if (sameN && srcVh.N != dstVh.N)
        msg = ": the source and destination FE spaces must have the same number of components, or give U2Vc";
    else if (srcVh.TFE.N() != 1 || dstVh.TFE.N() != 1)
        msg = ": FE spaces with several finite element types are not supported";
    if (!msg.empty()) distributedError(comm, (std::string(where) + msg).c_str());
}

template<class Mesh>
static TransferPlan<Mesh>* buildTransferPlan(const DistributedMesh<Mesh>& Dsrc, const GFESpace<Mesh>& srcVh, const DistributedMesh<Mesh>& Ddst, const GFESpace<Mesh>& dstVh, const KN<int>* dataIn = nullptr, const char* where = "transferPlan")
{
    checkTransferSpaces(srcVh, dstVh, Dsrc.comm, where, dataIn == nullptr);   // dataIn : composantes deja verifiees
    TransferPlan<Mesh>* P = new TransferPlan<Mesh>();
    P->Dsrc = &Dsrc; Dsrc.increment();
    P->Ddst = &Ddst; Ddst.increment();
    P->nSrcDof = srcVh.NbOfDF;
    P->nDstDof = dstVh.NbOfDF;
    P->comm = Dsrc.comm;

    KN<int> data = dataIn ? *dataIn : dataInterpolate(dstVh.N);

    if (&Dsrc == &Ddst && &srcVh.Th == &dstVh.Th) {
        MatriceMorse<double>* A = buildInterpolationMatrixT(dstVh, srcVh, (int*)data);
        morseToTransferOp(*A, P->op);
        delete A;
        P->ndFrag.assign(1, srcVh.NbOfDF);
        P->colOffset = {0, srcVh.NbOfDF};
        P->path = XFER_LOCAL;
        return P;
    }
    
    const bool extrapolate = agreeOnStatus(data[2] == 0 ? 1 : 0, Dsrc.comm);
    MissingPoints miss;

    SearchMethodGuard sg;
    double tolN = std::max(0.0, transferTolN);
    double tolT = std::max(0.0, transferTolT);
    #ifdef PARALLELE
    if (commSize(Dsrc.comm) > 1) {
        MPI_Comm cw = ffComm(Dsrc.comm);
        double t[2] = {tolN, tolT}, g[2];
        MPI_Allreduce(&t, g, 2, MPI_DOUBLE, MPI_MAX, cw);
        tolN = g[0];
        tolT = g[1];
    }
    #endif

    const bool autoTol = !extrapolate && tolN <= 0.0 && tolT <= 0.0;
    if (autoTol) {
        std::vector<Mesh*> oneT(1, const_cast<Mesh*>(&srcVh.Th));
        detectTolerances(dstVh, oneT, Dsrc.comm, tolN, tolT);
    }

    const int nproc = commSize(Dsrc.comm);
    if (nproc == 1) {
        // np = 1: PoU = 1, empty mask yields weight of 1
        std::vector<Mesh*> one1(1, const_cast<Mesh*>(&srcVh.Th));
        std::vector<KN<double>> mask1(1);
        buildFragmentOperators(dstVh, srcVh, one1, mask1, data, P->op, P->ndFrag, P->colOffset, P->cover, tolN, tolT,
                        extrapolate ? &miss : nullptr);
        P->path = XFER_SINGLE_RANK;
        reportCoverage(P, where, extrapolate, srcVh, miss, data[1]);
        return P;        
    }

    const BBox bs = rawBoxOf(srcVh.Th), bd = rawBoxOf(dstVh.Th);
    std::vector<Mesh*>       one(1, const_cast<Mesh*>(&srcVh.Th));
    std::vector<KN<double> > mask(1);
    FragLocator<Mesh>        Lv;
    bool haveLv  = false;
    int  localCand = 0;

    const bool codim = ((int)Mesh::Element::RdHat::d < (int)Mesh::Rd::d);
    if (boxContains(bs, bd)) {
        Lv.build(one, tolN, tolT); haveLv = true;
        bool cand;
        if (!codim && dstVh.TFE[0]->ndfonVertex == 0) cand = true;   // volume, aucun DDL sommet
        else cand = allDstVerticesInside(dstVh, Lv);
        localCand = cand ? 1 : 0;
    }


    int globalCand = localCand;
    #ifdef PARALLELE
    {
        MPI_Comm cw = ffComm(Dsrc.comm);
        MPI_Allreduce(&localCand, &globalCand, 1, MPI_INT, MPI_MIN, cw);
    }
    #endif

    TransferOp opTry;
    std::vector<int>     ndTry, offTry;
    KN<double>           coverTry;
    int globalOK = 0;
    if (globalCand) {
        mask[0].resize(srcVh.NbOfDF); mask[0] = 1.0;
        buildFragmentOperators(dstVh, srcVh, one, mask, data,
                               opTry, ndTry, offTry, coverTry,
                               tolN, tolT, nullptr, haveLv ? &Lv : nullptr);
        const int localOK = coversAll(coverageOf(coverTry)) ? 1 : 0;
        globalOK = localOK;
        #ifdef PARALLELE
        {
            MPI_Comm cw = ffComm(Dsrc.comm);
            MPI_Allreduce(&localOK, &globalOK, 1, MPI_INT, MPI_MIN, cw);
        }
        #endif
    }


    if (globalOK) {
        P->op = std::move(opTry);
        P->ndFrag = ndTry;
        P->colOffset = offTry;
        P->path = XFER_LOCAL;
        P->chi.resize(0);
        P->cover.resize(0);
        return P;
    }
    opTry = TransferOp();

    std::vector<Mesh*>        keepFrags;
    std::vector<KN<double> >  keepDof;

    const OccOptions oo = occupancyMargins(Dsrc, Ddst, tolN, tolT);
    auto collect = [&](const OccOptions* occ) {
        collectFragments(Dsrc, srcVh, Ddst, P->sendToRanks, P->recvFromRanks,
                         [](int, const Mesh&, const KN<double>&) {},
                         nullptr, nullptr, &P->inj, &keepFrags, &keepDof, occ);
    };
    collect(&oo);

    if (autoTol) {
        detectTolerances(dstVh, keepFrags, Dsrc.comm, tolN, tolT);
        // locate() accepte un point jusqu'a tolN + (dHat+1)*tolT*h de l'element. Au-dela de la marge (surface
        // courbe tres grossiere), le filtre a pu ecarter un element utile : on recommence sans lui.
        if (codim && tolN + (Mesh::Element::RdHat::d + 1) * tolT * oo.epsN > oo.epsN) {
            for (Mesh* f : keepFrags) if (f) f->destroy();
            collect(nullptr);
        }
    }
    try {
        buildFragmentOperators(dstVh, srcVh, keepFrags, keepDof, data,
                               P->op, P->ndFrag, P->colOffset, P->cover,
                               tolN, tolT, extrapolate ? &miss : nullptr);
    }
    catch (...) {
        for (size_t j = 0; j < keepFrags.size(); ++j)
            if (keepFrags[j]) keepFrags[j]->destroy();
        throw;
    }
    for (size_t j = 0; j < keepFrags.size(); ++j)
        if (keepFrags[j]) keepFrags[j]->destroy();

    if (P->op.col.capacity() > P->op.col.size() + P->op.col.size()/10) {
        std::vector<int>(P->op.col).swap(P->op.col);
        std::vector<double>(P->op.val).swap(P->op.val);
    }
    ffassert((int)P->colOffset.size() == P->recvFromRanks.n+1);
    ffassert((int)P->ndFrag.size() == P->recvFromRanks.n);

    P->path = XFER_GENERAL;
    reportCoverage(P, where, extrapolate, srcVh, miss, data[1]);
    return P;
}

template<class Mesh, class R>
static void applyTransferPlan(const TransferPlan<Mesh>& P, const KN<R>& srcU, KN<R>& dstU)
{
    ffassert(srcU.n == P.nSrcDof && dstU.n == P.nDstDof);
    dstU = R();

    if (P.path == XFER_LOCAL) {                     // ni chi ni renormalisation
        applyOp(P.op, srcU, dstU);
        return;
    }

    if (P.path == XFER_SINGLE_RANK) {
        applyOp(P.op, srcU, dstU); 
    } else {
        std::vector<KN<R> > subOut(P.sendToRanks.n);
        std::vector<int> ndSend(P.sendToRanks.n, 0);
        ffassert((int)P.inj.size() == P.sendToRanks.n);
        for (int i = 0; i < P.sendToRanks.n; ++i) {
            const FragInj& J = P.inj[i];
            ndSend[i] = J.nd;
            subOut[i].resize(J.nd);
            for (int d = 0; d < J.nd; ++d) {
                const int s = J.src[d];
                subOut[i][d] = (s >= 0) ? srcU[s] : R();
            }
        }
        KN<R> xcat;
        exchangeDofOnly(P.comm, P.sendToRanks, P.recvFromRanks, subOut, ndSend, P.colOffset, xcat);
        applyOp(P.op, xcat, dstU);
    }

    for (int i = 0; i < dstU.n; ++i)
        if (std::abs(P.cover[i]) > COVER_EMPTY_TOL) dstU[i] /= P.cover[i];
}

template<class Mesh, class T>
static void exchangeRawOnPlan(const TransferPlan<Mesh>& P, const KN<T>& srcValues, T fillHoles, KN<T>& xcat) {
    ffassert(srcValues.n == P.nSrcDof);
    ffassert(P.path == XFER_GENERAL);

    std::vector<KN<T>> subOut(P.sendToRanks.n);
    std::vector<int> ndSend(P.sendToRanks.n,0);
    ffassert((int)P.inj.size() == P.sendToRanks.n);
    for (int i = 0; i < P.sendToRanks.n; ++i) {
        const FragInj& J = P.inj[i];
        ndSend[i] = J.nd;
        subOut[i].resize(J.nd);
        for (int d = 0; d < J.nd; ++d) {
            const int s = J.src[d];
            subOut[i][d] = (s >= 0) ? srcValues[s] : fillHoles;
        }
    }
    exchangeDofOnly(P.comm, P.sendToRanks, P.recvFromRanks, subOut, ndSend, P.colOffset, xcat);
}

namespace {
    struct XTrip {int i; long g; double v; };
    inline bool xtripLess(const XTrip& a, const XTrip& b) {
        return a.i != b.i ? a.i < b.i : a.g < b.g;
    }
}

template<class Mesh>
static MatriceMorse<double>* assembleTransferMatrix(const TransferPlan<Mesh>& P, const KN<long>& srcNumbering, KN<long>& colGlobal) {
    ffassert(srcNumbering.n == P.nSrcDof);
    const bool weighted = (P.path != XFER_LOCAL);

    std::vector<XTrip> T;
    KN<long> globCat;
    if (P.path == XFER_GENERAL) exchangeRawOnPlan(P, srcNumbering, -1L, globCat);
    const TransferOp& Op = P.op;
    T.reserve(Op.col.size());
    for (size_t s = 0; s < Op.rowId.size(); ++s)
        for (int q = Op.start[s]; q < Op.start[s+1]; ++q) {
            const int c = Op.col[q];
            long g; double w;
            if (P.path == XFER_GENERAL) { g = globCat[c]; w = 1.0; if (g < 0) continue; }   // trou : poids nul
            else { g = srcNumbering[c]; w = 1.0; }
            XTrip t; t.i = Op.rowId[s]; t.g = g; t.v = Op.val[q] * w;
            T.push_back(t);
        }

    std::sort(T.begin(), T.end(), xtripLess);

    size_t nw = 0;
    for (size_t r = 0; r < T.size(); ) { // avancement par s en fin de corps
        size_t s = r; double acc = 0.0;
        while (s < T.size() && T[s].i == T[r].i && T[s].g == T[r].g) { acc += T[s].v; ++s; }
        T[nw].i = T[r].i; T[nw].g = T[r].g; T[nw].v = acc; ++nw;
        r = s;
    }
    T.resize(nw);

    if (weighted) {
        size_t keep = 0;
        for (size_t k = 0; k < T.size(); ++k) {
            const double cv = P.cover[T[k].i];
            if (std::abs(cv) > COVER_EMPTY_TOL) T[k].v /= cv;     // cv = 0 : ligne prolongee, deja normalisee
        }
    }

    std::map<long, int> pos;
    for (int d = 0; d < P.nSrcDof; ++d) pos[srcNumbering[d]] = d;

    std::vector<long> extra;
    for (size_t k = 0; k < T.size(); ++k) {
        if (pos.find(T[k].g) == pos.end()) {
            pos[T[k].g] = P.nSrcDof + (int)extra.size();
            extra.push_back(T[k].g);
        }
    }

    const long m = (long)P.nSrcDof + (long)extra.size();
    colGlobal.resize(m);
    for (int d = 0; d < P.nSrcDof; ++d)          colGlobal[d] = srcNumbering[d];
    for (size_t e = 0; e < extra.size(); ++e)    colGlobal[(long)P.nSrcDof + (long)e] = extra[e];

    MatriceMorse<double>* A = new MatriceMorse<double>(P.nDstDof, (int)m, 0, 0);
    for (size_t k = 0; k < T.size(); ++k)
        (*A)(T[k].i, pos[T[k].g]) += T[k].v;
    return A;
}


template<class Mesh, class R>
static int interpolateDistributed(const DistributedMesh<Mesh>& Dsrc,
                                   const GFESpace<Mesh>& srcVh, const KN<R>& srcU,
                                   const DistributedMesh<Mesh>& Ddst,
                                    const GFESpace<Mesh>& dstVh, KN<R>& dstU, const KN<int>* data = nullptr)
{
    TransferPlan<Mesh>* P = buildTransferPlan(Dsrc, srcVh, Ddst, dstVh, data, "interpolateD");
    applyTransferPlan(*P, srcU, dstU);
    const int path = P->path;
    P->destroy();
    return path;
}


template<class Mesh>
long transferFragmentCounts(const DistributedMesh<Mesh>** const & Dsrc,
                            const DistributedMesh<Mesh>** const & Ddst,
                            KN<long>* const & nEnvoyes, KN<long>* const & nRecus)
{
    throwassert(Dsrc && *Dsrc && Ddst && *Ddst && nEnvoyes && nRecus);
    const DistributedMesh<Mesh>& A = **Dsrc;
    const DistributedMesh<Mesh>& B = **Ddst;

    GFESpace<Mesh> srcVh(*A.LocalMesh, DataFE<Mesh>::P1);

    KN<int> snd, rcv;
    const OccOptions oo = occupancyMargins(A, B, std::max(0.0, transferTolN), std::max(0.0, transferTolT));
    collectFragments(A, srcVh, B, snd, rcv, [&](int j, const Mesh& frag, const KN<double>&) { (*nRecus)[j] = frag.nt; },
                     nEnvoyes, nRecus, nullptr, static_cast<std::vector<Mesh*>*>(nullptr), nullptr,
                     &oo);
    return 0L;
}


template<class Mesh>
long overlapRankPairs(const DistributedMesh<Mesh>** const & Dsrc, const DistributedMesh<Mesh>** const & Ddst, KN<long>* const & sendToRanks, KN<long>* const & recvFromRanks) {
    throwassert(Dsrc && *Dsrc && Ddst && *Ddst);
    KN<int> snd, rcv;
    std::vector<BBox> a, b;
    computeOverlapRankPairs((**Dsrc).comm, **Dsrc, **Ddst, snd, rcv, a, b);
    sendToRanks->resize(snd.n);
    for (int i = 0; i < snd.n; ++i) (*sendToRanks)[i] = snd[i]; 
    recvFromRanks->resize(rcv.n);
    for (int i = 0; i < rcv.n; ++i) (*recvFromRanks)[i] = rcv[i];
    return 0L;
}

template<class Mesh>
long transferP1(const DistributedMesh<Mesh>** const & Dsrc, KN<double>* const & uSrc,
                const DistributedMesh<Mesh>** const & Ddst, KN<double>* const & uDst)
{
    throwassert(Dsrc && *Dsrc && Ddst && *Ddst && uSrc && uDst);
    GFESpace<Mesh> srcVh(*(**Dsrc).LocalMesh, DataFE<Mesh>::P1);
    GFESpace<Mesh> dstVh(*(**Ddst).LocalMesh, DataFE<Mesh>::P1);
    ffassert(uSrc->n == srcVh.NbOfDF);
    uDst->resize(dstVh.NbOfDF);            // resize, pas operator= : cf. le bug du jalon 2
    int xfer = interpolateDistributed(**Dsrc, srcVh, *uSrc, **Ddst, dstVh, *uDst);
    return (long)xfer;
}

template<class Mesh, class R>
static int interpolateFE(const GFESpace<Mesh>& srcVh, const KN<R>& uSrc, const GFESpace<Mesh>& dstVh, KN<R>& uDst,
                         const KN<int>* data = nullptr){
    const DistributedMesh<Mesh>& Ds = dist(srcVh).DTh();
    const DistributedMesh<Mesh>& Dd = dist(dstVh).DTh();
    if (!sameComm(Ds.comm, Dd.comm))
        distributedError(Ds.comm, "transfer between distributed meshes on different communicators "
                  "(they must have the same ranks in the same order)");
    ffassert(uSrc.n == srcVh.NbOfDF && uDst.n == dstVh.NbOfDF);
    const int path = interpolateDistributed(Ds, srcVh, uSrc, Dd, dstVh, uDst, data);
    syncSharedDof(Dd.comm, dist(dstVh).sharedDofs(), uDst);
    return path;
}

template<class Mesh, class R>
long interpolateD(v_dfes<Mesh>** const & ppSrc, KN<R>* const & uSrc,
                  v_dfes<Mesh>** const & ppDst, KN<R>* const & uDst)
{
    throwassert(ppSrc && *ppSrc && ppDst && *ppDst && uSrc && uDst);
    v_dfes<Mesh>* pSrc = *ppSrc;
    v_dfes<Mesh>* pDst = *ppDst;
    const GFESpace<Mesh>* Vs = *pSrc; const GFESpace<Mesh>* Vd = *pDst;
    throwassert(Vs && Vd);

    int xfer = interpolateFE(*Vs, *uSrc, *Vd, *uDst);
    return (long)xfer;
}

template<class Mesh>
const TransferPlan<Mesh>* makeTransferPlanU2V(v_dfes<Mesh>** const& ppSrc, v_dfes<Mesh>** const& ppDst,
                                              KN<long>* const& U2Vc)
{
    throwassert(ppSrc && *ppSrc && ppDst && *ppDst);
    v_dfes<Mesh>* pSrc = *ppSrc;
    v_dfes<Mesh>* pDst = *ppDst;
    const GFESpace<Mesh>* Vs = *pSrc;      // operator FESpace*
    const GFESpace<Mesh>* Vd = *pDst;
    throwassert(Vs && Vd);
    const DistributedMesh<Mesh>& Ds = dist(*Vs).DTh();
    const DistributedMesh<Mesh>& Dd = dist(*Vd).DTh();

    if (!sameComm(Ds.comm, Dd.comm))
        distributedError(Ds.comm, "transfer between distributed meshes on different communicators "
                  "(they must have the same ranks in the same order)");
    KN<int> data = dataInterpolate(Vd->N);
    if (U2Vc && agreeOnStatus(setComponents(data, U2Vc, Vs->N) ? 0 : 1, Ds.comm))
        distributedError(Ds.comm, "transferPlan(Udh, Vdh, U2Vc): component out of range");
    TransferPlan<Mesh>* P = buildTransferPlan(Ds, *Vs, Dd, *Vd, U2Vc ? &data : nullptr);
    P->sync = dist(*Vd).sharedDofs();
    return P;
}

template<class Mesh>
const TransferPlan<Mesh>* makeTransferPlan(v_dfes<Mesh>** const& ppSrc, v_dfes<Mesh>** const& ppDst) {
    return makeTransferPlanU2V<Mesh>(ppSrc, ppDst, nullptr);
}

// comme E_F_F0F0_Add2RC, a trois arguments
template<class R, class A0, class A1, class A2>
class E_F_F0F0F0_Add2RC : public E_F0 {
public:
    typedef R (*func)(const A0&, const A1&, const A2&);
    func f;
    Expression a0, a1, a2;
    E_F_F0F0F0_Add2RC(func ff, Expression x0, Expression x1, Expression x2) : f(ff), a0(x0), a1(x1), a2(x2) {}
    AnyType operator()(Stack s) const {
        return SetAny<R>(Add2StackOfPtr2FreeRC(s, f(GetAny<A0>((*a0)(s)), GetAny<A1>((*a1)(s)), GetAny<A2>((*a2)(s)))));
    }
};

template<class Mesh, class R>
long interpolateDPlan(const TransferPlan<Mesh>** const& ppP,
                      KN<R>* const& uSrc, KN<R>* const& uDst)
{
    throwassert(ppP && *ppP && uSrc && uDst);
    const TransferPlan<Mesh>& P = **ppP;
    int bad = (uSrc->n != P.nSrcDof || uDst->n != P.nDstDof) ? 1 : 0;
    if (agreeOnStatus(bad, P.comm)) {
        distributedError(P.comm, "interpolateD(plan, u[], v[]) : outdated plan — "
                  "the FE spaces have changed size since transferPlan()");
    }
    applyTransferPlan(P, *uSrc, *uDst);
    syncSharedDof(P.comm, P.sync, *uDst);
    return (long)P.path;
}

template<class Mesh>
long probeRawTransfer(const TransferPlan<Mesh>** const& ppP,
                      KN<long>* const& srcNumbering,
                      KN<long>* const& out)
{
    throwassert(ppP && *ppP && srcNumbering && out);
    const TransferPlan<Mesh>& P = **ppP;
    out->resize(5); *out = 0L; (*out)[3] = LONG_MAX; (*out)[4] = -1L;
    if (P.path != XFER_GENERAL) return (long)P.path;

    KN<long> globCat;
    exchangeRawOnPlan(P, *srcNumbering, -1L, globCat);
    for (long c = 0; c < globCat.n; ++c) {
        const long g = globCat[c];
        (*out)[0]++;
        if (g < 0) { (*out)[1]++; continue; }
        (*out)[3] = std::min((*out)[3], g);
        (*out)[4] = std::max((*out)[4], g);
    }
    return (long)P.path;
}

// covered[i] = 1 si le DDL destination local i est couvert par la source, 0 s'il est mis a zero ou prolongé.
// Collectif. Retourne le nombre de DDL non couverts, somme sur les rangs (recouvrement compris).
template<class Mesh>
long transferCoverage(const TransferPlan<Mesh>** const& ppP, KN<double>* const& covered) {
    throwassert(ppP && *ppP && covered);
    const TransferPlan<Mesh>& P = **ppP;
    const bool all = (P.path == XFER_LOCAL);    // ce chemin ne stocke pas cover : tout est couvert
    if (covered->n != P.nDstDof) covered->resize(P.nDstDof);
    long loc = 0;
    for (int i = 0; i < P.nDstDof; ++i) {
        const bool in = all || std::abs(P.cover[i]) > COVER_EMPTY_TOL;
        (*covered)[i] = in ? 1.0 : 0.0;
        if (!in) ++loc;
    }
    long glo = loc;
    #ifdef PARALLELE
    MPI_Allreduce(&loc, &glo, 1, MPI_LONG, MPI_SUM, ffComm(P.comm));
    #endif
    return glo;
}

template<class Mesh>
long transferCoverageStats(const TransferPlan<Mesh>** const& ppP, KN<double>* const& out) {
    throwassert(ppP && *ppP && out);
    const TransferPlan<Mesh>& P = **ppP;
    out->resize(4);
    if (P.path == XFER_LOCAL) {
        (*out)[0] = 0; (*out)[1] = 0; (*out)[2] = 1.0; (*out)[3] = P.nDstDof;
        return (long)P.path;
    }
    const CoverStats s = coverageOf(P.cover);
    (*out)[0] = (double)s.nEmpty;
    (*out)[1] = (double)s.nPartial;
    (*out)[2] = s.vmin;
    (*out)[3] = (double)s.nRows;
    return (long)P.path;
}

template<class Mesh>
long interpolateMat(const TransferPlan<Mesh>** const & ppP, KN<long>* const& srcNumbering, Matrice_Creuse<double>* const& out, KN<double>* const& colNumbering) {
    throwassert(ppP && *ppP && srcNumbering && out && colNumbering);
    const TransferPlan<Mesh>& P = **ppP;
    int bad = (srcNumbering->n != P.nSrcDof) ? 1 : 0;
    if (agreeOnStatus(bad, P.comm)) {
        distributedError(P.comm, "dbgInterpolateMat(plan, srcNumbering[], A, colNumbering[]) : outdated plan — the source FE space has changed size since transferPlan()");
    }
    KN<long> colGlobal;
    MatriceMorse<double>* A = assembleTransferMatrix(P, *srcNumbering, colGlobal);
    out->A.master(A);

    colNumbering->resize(colGlobal.n);
    for (long k = 0; k <colGlobal.n; ++k) (*colNumbering)[k] = (double)colGlobal[k];
    return (long)P.path;
}

// Matrice locale de l'interpolation srcVh -> dstVh (lignes : DDL locaux de dstVh ;
// colonnes : DDL locaux de srcVh puis DDL distants), et numeros globaux des colonnes.
// srcNumbering : numerotation globale PETSc des DDL locaux de srcVh (le _num d'une Mat(srcVh)).
// Collectif sur le communicateur des Dmesh. Retourne le chemin (XFER_*).
template<class Mesh>
int buildInterpolationMatrixD(const GFESpace<Mesh>& dstVh, const GFESpace<Mesh>& srcVh,
                              const KN<long>& srcNumbering, const KN<int>& data,
                              MatriceMorse<double>*& M, KN<long>& colGlobal)
{
  const DistributedMesh<Mesh>& Ds = dist(srcVh).DTh();
  const DistributedMesh<Mesh>& Dd = dist(dstVh).DTh();
  if (!sameComm(Ds.comm, Dd.comm))
    distributedError(Ds.comm, "interpolate: distributed meshes on different communicators "
                              "(they must have the same ranks in the same order)");
  int bad = (srcNumbering.n != srcVh.NbOfDF) ? 1 : 0;
  if (agreeOnStatus(bad, Ds.comm))
    distributedError(Ds.comm, "interpolate: the source numbering does not have the local size of the source FE space");
  TransferPlan<Mesh>* P = buildTransferPlan(Ds, srcVh, Dd, dstVh, &data, "interpolate");
  try { M = assembleTransferMatrix(*P, srcNumbering, colGlobal); }
  catch (...) { P->destroy(); throw; }
  const int path = P->path;
  P->destroy();
  return path;
}

template int buildInterpolationMatrixD<Mesh3>(const GFESpace<Mesh3>&, const GFESpace<Mesh3>&, const KN<long>&, const KN<int>&, MatriceMorse<double>*&, KN<long>&);
template int buildInterpolationMatrixD<MeshS>(const GFESpace<MeshS>&, const GFESpace<MeshS>&, const KN<long>&, const KN<int>&, MatriceMorse<double>*&, KN<long>&);
template int buildInterpolationMatrixD<MeshL>(const GFESpace<MeshL>&, const GFESpace<MeshL>&, const KN<long>&, const KN<int>&, MatriceMorse<double>*&, KN<long>&);

template<class Mesh>
static bool sameDistributedSpace(const v_dfes<Mesh>* a, const GFESpace<Mesh>& Va, const v_dfes<Mesh>* b, const GFESpace<Mesh>& Vb) {
    if (&Va==&Vb) return true;
    return (&dist(Va).DTh() == &dist(Vb).DTh() && a->nbcperiodic == 0 && b->nbcperiodic == 0
            && Va.TFE.N() == 1 && Vb.TFE.N() == 1 && Va.TFE[0] == Vb.TFE[0]);
}

// Valeurs de la fonction source et espace sur lequel elles vivent ; 0 partout si jamais affectee.
template<class Mesh, class R>
static const KN<R>& sourceValues(FEbase<R, v_dfes<Mesh>>* src, const GFESpace<Mesh>*& Vh, pcommworld comm) {
    KN<R>* xs = src->x();
    if (!xs) {
        const GFESpace<Mesh>* V = src->newVh();
        *src = xs = new KN<R>(V->NbOfDF);
        *xs = R();
    }
    Vh = (src->Vh) ? &*src->Vh : &*src->newVh();
    if (agreeOnStatus((xs->N() != Vh->NbOfDF) ? 1 : 0, comm))
        distributedError(comm, "u = v: inconsistent source FE function (values do not match its own fespace)");
    return *xs;
}

template<class Mesh, class R>
static void assignFEDistributed(FEbase<R, v_dfes<Mesh>>* dst, FEbase<R, v_dfes<Mesh>>* src){
    if (dst == src) {
        GFESpace<Mesh>* cur = **src->pVh; // current space rebuilt if Dmesh has changed
        if (!src->x( ) || (GFESpace<Mesh>*)src->Vh == cur) return; // already up to date or nothing to transfer
    }

    v_dfes<Mesh>* pS = *src->pVh; v_dfes<Mesh>* pD = *dst->pVh;
    ffassert(pS && pD);
    GFESpace<Mesh>* fS = *pS;
    ffassert(fS);
    pcommworld comm = dist(*fS).DTh().comm;

    if (pS->N != pD->N) distributedError(comm, "u = v: incompatible number of components");

    const GFESpace<Mesh>* pVhS = nullptr;
    const KN<R>* xs = &sourceValues<Mesh, R>(src, pVhS, comm);
    const GFESpace<Mesh>& VhS = *pVhS;
    const GFESpace<Mesh>& VhD = *dst->newVh();
    if (sameDistributedSpace(pS, VhS, pD, VhD)) {
        *dst = new KN<R>(*xs);
        return;
    }

    KN<R>* y = new KN<R>(VhD.NbOfDF);
    try { interpolateFE(VhS, *xs, VhD, *y); }
    catch (...) { delete y; throw; }
    *dst = y;
    return;
}

// [b0, b1, ...] = [f0, f1, ...] : la composante c de dst vient de la composante comp[c] de f[c].
// Un transfert par fonction source distincte, qui laisse a zero les composantes des autres.
template<class Mesh, class R>
static void assignComponents(FEbase<R, v_dfes<Mesh>>* dst, const std::vector<FEbase<R, v_dfes<Mesh>>*>& f, const std::vector<int>& comp) {
    const GFESpace<Mesh>& VhD = *dst->newVh();
    pcommworld comm = dist(VhD).DTh().comm;
    const int N = VhD.N;
    if ((int)f.size() != N) distributedError(comm, "u = v: incompatible number of components");

    KN<R>* y = new KN<R>(VhD.NbOfDF);
    *y = R();
    try {
        KN<R> part(VhD.NbOfDF);
        for (int c = 0; c < N; ++c) {
            if (std::find(f.begin(), f.begin() + c, f[c]) != f.begin() + c) continue;     // fonction deja transferee
            KN<int> data = dataInterpolate(N);
            for (int i = 0; i < N; ++i) data[4 + i] = (f[i] == f[c]) ? comp[i] : -1;
            const GFESpace<Mesh>* VhS = nullptr;
            const KN<R>& xs = sourceValues<Mesh, R>(f[c], VhS, comm);
            interpolateFE(*VhS, xs, VhD, part, &data);
            *y += part;
        }
    }
    catch (...) { delete y; throw; }
    *dst = y;
}

template<class Mesh, class R>
static std::pair<FEbase<R, v_dfes<Mesh>>*, int>
setFEDistributed(const std::pair<FEbase<R, v_dfes<Mesh>>*, int>& dst, const std::pair<FEbase<R, v_dfes<Mesh>>*, int>& src) {
    if ((*dst.first->pVh)->N != 1) {
        GFESpace<Mesh>* fS = **src.first->pVh;
        ffassert(fS);
        distributedError(dist(*fS).DTh().comm, "b1 = a1 where b1 is a component of a vector FE function: use [b1,...]=[a1,...]");
    }
    if ((*src.first->pVh)->N == 1) assignFEDistributed<Mesh, R>(dst.first, src.first);
    else assignComponents<Mesh, R>(dst.first, std::vector<FEbase<R, v_dfes<Mesh>>*>(1, src.first), std::vector<int>(1, src.second));
    return dst;
}

template<class Mesh, class R>
static FEbase<R, v_dfes<Mesh>>** initFEDistributed(FEbase<R, v_dfes<Mesh>>** const& p, v_dfes<Mesh>** const& a, const std::pair<FEbase<R, v_dfes<Mesh>>*, int>& src) {
    *p = new FEbase<R, v_dfes<Mesh>>(a);
    setFEDistributed<Mesh, R>(std::make_pair(*p, 0), src);
    return p;
}

template<class Mesh, class R>
class E_assignFEDistributed : public E_F0mps {
    typedef FEbase<R, v_dfes<Mesh>> FE;
    Expression dst, src;
public:
    E_assignFEDistributed(Expression d, Expression s) : dst(d), src(s) {}

    AnyType operator()(Stack s) const { 
        FE* d = *GetAny<FE**>((*dst)(s));
        FE* r = *GetAny<FE**>((*src)(s));
        assignFEDistributed<Mesh, R>(d, r); 
        return Nothing;
    }
    operator aType() const { return atype<void>(); }
};

template<class Mesh, class R>
Expression newAssignFEDistributed(Expression dst, Expression src) {
    return new E_assignFEDistributed<Mesh, R>(dst, src);
}

// [b1, ...] = composantes d'une ou plusieurs fonctions EF distribuees. Toutes sur le Dmesh de la
// destination : formule, evaluee localement. Sinon : transfert.
template<class Mesh, class R>
class E_assignComponentsDistributed : public E_F0mps {
    typedef FEbase<R, v_dfes<Mesh>> FE;
    Expression dst, formula;
    std::vector<Expression> src;
    std::vector<int> comp;
public:
    E_assignComponentsDistributed(Expression d, const std::vector<Expression>& s, const std::vector<int>& c, Expression f)
        : dst(d), formula(f), src(s), comp(c) {}

    AnyType operator()(Stack s) const {
        FE* d = *GetAny<FE**>((*dst)(s));
        const GFESpace<Mesh>* VhD = d->newVh();
        ffassert(VhD);
        std::vector<FE*> f;
        int other = 0;
        for (size_t c = 0; c < src.size(); ++c) {
            f.push_back(*GetAny<FE**>((*src[c])(s)));
            const GFESpace<Mesh>* V = f[c]->Vh ? &*f[c]->Vh : &*f[c]->newVh();
            if (&dist(*V).DTh() != &dist(*VhD).DTh()) other = 1;
        }
        if (agreeOnStatus(other, dist(*VhD).DTh().comm)) assignComponents<Mesh, R>(d, f, comp);
        else (*formula)(s);
        return Nothing;
    }
    operator aType() const { return atype<void>(); }
};

template<class Mesh, class R>
Expression newAssignFEDistributed(Expression dst, const std::vector<Expression>& src, const std::vector<int>& comp, Expression formula) {
    return new E_assignComponentsDistributed<Mesh, R>(dst, src, comp, formula);
}

template Expression newAssignFEDistributed<Mesh3, double >(Expression, Expression);
template Expression newAssignFEDistributed<Mesh3, Complex>(Expression, Expression);
template Expression newAssignFEDistributed<MeshS, double >(Expression, Expression);
template Expression newAssignFEDistributed<MeshS, Complex>(Expression, Expression);
template Expression newAssignFEDistributed<MeshL, double >(Expression, Expression);
template Expression newAssignFEDistributed<MeshL, Complex>(Expression, Expression);
template Expression newAssignFEDistributed<Mesh3, double >(Expression, const std::vector<Expression>&, const std::vector<int>&, Expression);
template Expression newAssignFEDistributed<Mesh3, Complex>(Expression, const std::vector<Expression>&, const std::vector<int>&, Expression);
template Expression newAssignFEDistributed<MeshS, double >(Expression, const std::vector<Expression>&, const std::vector<int>&, Expression);
template Expression newAssignFEDistributed<MeshS, Complex>(Expression, const std::vector<Expression>&, const std::vector<int>&, Expression);
template Expression newAssignFEDistributed<MeshL, double >(Expression, const std::vector<Expression>&, const std::vector<int>&, Expression);
template Expression newAssignFEDistributed<MeshL, Complex>(Expression, const std::vector<Expression>&, const std::vector<int>&, Expression);

template<class Mesh>
basicAC_F0::name_and_type DMatrixInterpolation<Mesh>::name_param[] = {
    {"t", &typeid(bool)},
    {"op", &typeid(long)},
    {"inside", &typeid(bool)},
    {"composante", &typeid(long)},
    {"U2Vc", &typeid(KN_<long>)}
};

template<class Mesh>
KN<int> DMatrixInterpolation<Mesh>::data(Stack stack, int Ndst, int Nsrc, pcommworld comm) const {
    KN<int> d = dataInterpolate(Ndst);
    int bad = 0;
    if (nargs[0] && GetAny<bool>((*nargs[0])(stack))) bad = 1;
    if (nargs[1] && GetAny<long>((*nargs[1])(stack)) != (long)op_id) bad = 2;
    if (nargs[2]) d[2] = GetAny<bool>((*nargs[2])(stack)) ? 1 : 0;
    if (nargs[3]) bad = 3;
    if (nargs[4]) {
        KN_<long> U2Vc = GetAny<KN_<long> >((*nargs[4])(stack));
        if (!setComponents(d, &U2Vc, Nsrc)) bad = 4;
    }
    else if (!setComponents(d, nullptr, Nsrc)) bad = 4;

    static const char* msg[] = { "",
        "interpolate(Vdh, Udh, t = 1) is not supported on distributed fespaces: use P'",
        "interpolate(Vdh, Udh, op = ...) is not supported on distributed fespaces",
        "interpolate(Vdh, Udh, composante = ...) is not supported on distributed fespaces: use U2Vc",
        "interpolate(Vdh, Udh, U2Vc = ...): component out of range (U2Vc[c] = component of Udh for the component c of Vdh, -1 for zero)" };
    bad = agreeOnStatus(bad, comm);
    if (bad) distributedError(comm, msg[bad]);
    return d;
}

template class DMatrixInterpolation<Mesh3>;
template class DMatrixInterpolation<MeshS>;
template class DMatrixInterpolation<MeshL>;

template<class Mesh>
struct OpDInterpolate : public OneOperator {
  OpDInterpolate() : OneOperator(atype<const DMatrixInterpolation<Mesh>*>(),
                                 atype<v_dfes<Mesh>**>(), atype<v_dfes<Mesh>**>()) {}
  E_F0* code(const basicAC_F0& args) const {
    return new DMatrixInterpolation<Mesh>(args, t[0]->CastTo(args[0]), t[1]->CastTo(args[1]));
  }
};

static void registerTransferGlobals() {
        static bool done = false;
        if (done) return;
        done = true;
        Global.New("transferTolN", CPValue<double>(transferTolN));
        Global.New("transferTolT", CPValue<double>(transferTolT));
        Global.New("transferUncovered", CPValue<long>(transferUncovered));
    }

// Interface publique :
//   v = u;                        transfert ponctuel (interpolateD(Udh, u[], Vdh, v[]) sur les tableaux)
//   q = p;  [b1, b2] = [a2, p];   composantes d'une ou plusieurs fonctions vectorielles
//   Dtransfer3 Pl = transferPlan(Udh, Vdh);  puis  interpolateD(Pl, u[], v[]);    transferts repetes
//   Mat P = interpolate(Vdh, Udh);           operateur PETSc (plugin PETSc)
//   transferPlan(Udh, Vdh, U2Vc), interpolate(Vdh, Udh, U2Vc = ...)               choix des composantes
//   transferCoverage(Pl, c[]);               DDL couverts (1) ou hors de la source (0)
//   transferUncovered, transferTolN, transferTolT                                 reglages
// Les fonctions dbg* ne servent qu'aux tests.
template<class Mesh>
void registerTransferInterpolateOps() {
    registerTransferGlobals();
    typedef const DistributedMesh<Mesh>** DMP;
    Global.Add("dbgOverlapRankPairs", "(",
        new OneOperator4_<long, DMP, DMP, KN<long>*, KN<long>*>(overlapRankPairs<Mesh>));
    Global.Add("dbgTransferFragmentCounts", "(",
        new OneOperator4_<long, DMP, DMP, KN<long>*, KN<long>*>(transferFragmentCounts<Mesh>));
    Global.Add("dbgTransferP1", "(",
        new OneOperator4_<long, DMP, KN<double>*, DMP, KN<double>*>(transferP1<Mesh>));
    Global.Add("interpolateD", "(",
        new OneOperator4_<long, v_dfes<Mesh>**, KN<double>*, v_dfes<Mesh>**, KN<double>*>(
            interpolateD<Mesh,double>));
    Global.Add("interpolateD", "(",
        new OneOperator4_<long, v_dfes<Mesh>**, KN<Complex>*, v_dfes<Mesh>**, KN<Complex>*>(
            interpolateD<Mesh,Complex>));

    typedef const TransferPlan<Mesh>*  TP;
    typedef const TransferPlan<Mesh>** TPP;

    TheOperators->Add("<-", new OneOperator2_<TP*, TP*, TP>(&set_copy_incr));
    TheOperators->Add("=",  new OneOperator2 <TP*, TP*, TP>(&set_eqdestroy_incr));

    Global.Add("transferPlan", "(",
        new OneOperator2_<TP, v_dfes<Mesh>**, v_dfes<Mesh>**,
                          E_F_F0F0_Add2RC<TP, v_dfes<Mesh>**, v_dfes<Mesh>**> >(
            makeTransferPlan<Mesh>));

    Global.Add("transferPlan", "(",
        new OneOperator3_<TP, v_dfes<Mesh>**, v_dfes<Mesh>**, KN<long>*,
                          E_F_F0F0F0_Add2RC<TP, v_dfes<Mesh>**, v_dfes<Mesh>**, KN<long>*> >(
            makeTransferPlanU2V<Mesh>));

    Global.Add("interpolateD", "(",
        new OneOperator3_<long, TPP, KN<double>*,  KN<double>* >(interpolateDPlan<Mesh,double>));
    Global.Add("interpolateD", "(",
        new OneOperator3_<long, TPP, KN<Complex>*, KN<Complex>*>(interpolateDPlan<Mesh,Complex>));

    Global.Add("dbgProbeRawTransfer", "(",
        new OneOperator3_<long, TPP, KN<long>*, KN<long>*>(probeRawTransfer<Mesh>));

    Global.Add("transferCoverage", "(",
        new OneOperator2_<long, TPP, KN<double>*>(transferCoverage<Mesh>));

    Global.Add("dbgTransferCoverage", "(",
        new OneOperator2_<long, TPP, KN<double>*>(transferCoverageStats<Mesh>));

    Global.Add("dbgInterpolateMat", "(",
        new OneOperator4_<long, TPP, KN<long>*, Matrice_Creuse<double>*, KN<double>*>(
            interpolateMat<Mesh>));

    Global.Add("interpolate", "(", new OpDInterpolate<Mesh>);

    typedef FEbase<double, v_dfes<Mesh>>* pdfRbase; typedef std::pair<pdfRbase, int> pdfR;
    typedef FEbase<Complex, v_dfes<Mesh>>* pdfCbase; typedef std::pair<pdfCbase, int> pdfC;

    TheOperators->Add("=",
        new OneOperator2_<pdfR, pdfR, pdfR>(setFEDistributed<Mesh, double>),
        new OneOperator2_<pdfC, pdfC, pdfC>(setFEDistributed<Mesh, Complex>));
    TheOperators->Add("<-",
        new OneOperator3_<pdfRbase*, pdfRbase*, v_dfes<Mesh>**, pdfR>(initFEDistributed<Mesh, double>),
        new OneOperator3_<pdfCbase*, pdfCbase*, v_dfes<Mesh>**, pdfC>(initFEDistributed<Mesh, Complex>));
}

template void registerTransferInterpolateOps<Mesh3>();
template void registerTransferInterpolateOps<MeshS>();
template void registerTransferInterpolateOps<MeshL>();
