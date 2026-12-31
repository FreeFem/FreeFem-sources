#pragma once

#include <vector>
#include "RNM.hpp"
#include <string>
#ifndef FF_PCOMMWORLD_TYPEDEF
#define FF_PCOMMWORLD_TYPEDEF
typedef void* pcommworld;
#endif

int commRank(pcommworld c);
int commSize(pcommworld c);
bool commIsNull(pcommworld c);
bool sameComm(pcommworld a, pcommworld b);
pcommworld duplicateComm(pcommworld c);
void releaseComm(pcommworld c);
void distributedError(pcommworld comm, const char* msg);   // ExecError collective sur comm
void localError(const char* msg); // ExecError local sur ce rang seul

enum DistributionMode {DM_SCATTER = 0, DM_REPLICATED = 1 };
enum TransferPath { XFER_GENERAL = 0, XFER_SINGLE_RANK = 1, XFER_LOCAL = 2 };

template <class Mesh>
class DistributedMesh : public RefCounter {
public: 
  Mesh * LocalMesh;
  Mesh* BorderMesh;
  const Mesh* CoverMesh = nullptr; // referent for truncated LocalMesh
  const Mesh* TrueGlobalMesh = nullptr; // true global mesh; null in scatter mode

  int overlap;
  int interfaceLabel;

  KN<int> neighborRanks;
  KN<double> partitionOfUnity;
  KN<int> localToCoverElement; // n2o : LocalMesh -> CoverMesh
  KN<int> localToGlobalElement; // n2o (LocalMesh -> Th)
  KN<int> coverPartition; // parititon restreinte à CoverMesh

  pcommworld comm = nullptr;
  int rank = 0, size = 1;

  // Distributed plot (mode global) : construits au premier plot, LocalMesh ne changeant pas
  mutable bool plotOwnedBuilt = false;
  mutable KN<int> plotOwnedElements;        // elements locaux possedes, dans l'ordre du morceau
  mutable std::vector<char> plotOwnedMesh;  // maillage brut du morceau : nv nt nbe | xyz | vlab | tv | tlab | bv | blab

  // Periodicite : distribute(Th, periodic=...). Tout est vide si le Dmesh n'est pas periodique.
  // Une paire de faces = 2 entiers (be1*8+perm1, be2*8+perm2), format de BuildDFNumbering.
  KN<int> perLabels;         // 2 labels par couple
  KN<int> coverVertexClass;  // classe periodique de chaque sommet de CoverMesh
  KN<int> coverPairs;        // paires de faces de CoverMesh
  KN<int> globalPairs;       // paires de faces de TrueGlobalMesh
  bool periodic() const { return perLabels.n > 0; }
  // couple de labels de la paire (pairs[i], pairs[i+1]) de Th, -1 si aucun
  int pairCouple(const Mesh& Th, const KN<int>& pairs, int i) const {
    const int l1 = Th.be(pairs[i]/8).lab, l2 = Th.be(pairs[i+1]/8).lab;
    for (int c = 0; c < perLabels.n/2; ++c)
      if (perLabels[2*c] == l1 && perLabels[2*c+1] == l2) return c;
    return -1;
  }

  void adoptComm(pcommworld c) {
    ffassert(!comm);
    comm = c; rank = commRank(c); size = commSize(c);
  }
  
  DistributedMesh() : LocalMesh(nullptr), BorderMesh(nullptr), overlap(0), interfaceLabel(-111111),
  neighborRanks(), partitionOfUnity(), coverPartition() {}
//  DistributedMesh(Mesh * locmesh) : LocalMesh(locmesh) {}
  void setReferenceMeshes(const Mesh* cover, const Mesh* global){
    if (cover) cover->increment();
    if (global) global->increment();
    if (CoverMesh) CoverMesh->destroy();
    if (TrueGlobalMesh) TrueGlobalMesh->destroy();
    CoverMesh = cover;
    TrueGlobalMesh = global;
  }
  ~DistributedMesh() {
    if (LocalMesh) LocalMesh->destroy();
    if (BorderMesh) BorderMesh->destroy();
    if (CoverMesh) CoverMesh->destroy();
    if (TrueGlobalMesh) TrueGlobalMesh->destroy();
    releaseComm(comm);
  }

private:
  DistributedMesh(const DistributedMesh &); // pas de construction par copie
   void operator=(const DistributedMesh &);// pas affectation par copy
};

struct FragInj {
    int      nd = 0;   // fragVh.NbOfDF : longueur du vecteur a emettre
    KN<int> src;      // src[d] = DDL source local du DDL d du fragment, -1 si aucun (longueur nd)
};

// Operateur de transfert : CSR en ordre de completion des lignes.
// Bloc s = ligne destination rowId[s], coefficients [start[s], start[s+1]).
// Colonnes = DDL des fragments concatenes (colOffset[j] + c).
struct TransferOp {
    int nrow = 0, ncol = 0;
    std::vector<int>    rowId;   // ligne destination du bloc s
    std::vector<int>    start;   // rowId.size()+1 debuts de bloc
    std::vector<int>    col;     // colonne concatenee
    std::vector<double> val;
};

// Valeur unique des DDL partages : chaque DDL fantome est recu une fois, de son proprietaire.
struct SharedDofSync {
    std::vector<int> nbr;                  // voisins
    std::vector<std::vector<int>> send;    // send[j] : DDL possedes que le voisin j partage
    std::vector<std::vector<int>> recv;    // recv[j] : DDL locaux possedes par le voisin j
};

template<class Mesh>
struct TransferPlan : public RefCounter {
    const DistributedMesh<Mesh>* Dsrc  = nullptr;  
    const DistributedMesh<Mesh>* Ddst  = nullptr;
    int        nSrcDof = 0, nDstDof = 0;
    int        path = XFER_GENERAL;
    pcommworld comm = nullptr;

    // emission 
    KN<int> sendToRanks;
    std::vector<FragInj> inj;

    // reception
    KN<int> recvFromRanks;
    TransferOp       op;
    std::vector<int> ndFrag;      // nb de DDL du fragment j
    std::vector<int> colOffset;   // nR+1 : debut des colonnes du fragment j dans op   

    KN<double> chi;
    KN<double> cover;
    SharedDofSync sync;           // DDL partages de l'espace destination
    TransferPlan() {};
    ~TransferPlan() {
        if (Dsrc) Dsrc->destroy();
        if (Ddst) Ddst->destroy();
    }
private:
    TransferPlan(const TransferPlan&);
    void operator=(const TransferPlan&);
};

struct OwnedComm {
  pcommworld c;
  explicit OwnedComm(pcommworld x) : c(x) {}
  ~OwnedComm() { releaseComm(c); }
  pcommworld release() { pcommworld r = c; c = nullptr; return r; }
private:
  OwnedComm(const OwnedComm&); void operator=(const OwnedComm&);
};

// Helpers géométriques (liens géométrie (msh3.cpp) - FESpace (lgmat.cpp))
template<class Mesh>
KN<int> keptElements(const Mesh& Th, const KN<int>& coverPartition, long sizeoverlaps, int rank, const KN<int>& vertexClass = KN<int>());

// Sous maillage d'intersections
template<class Mesh>
Mesh* buildIntersectionSubmesh(const DistributedMesh<Mesh>& D, int j, KN<int>& n2o);

template<class Mesh>
Mesh* buildInterfaceSubmesh(const DistributedMesh<Mesh>& D, int j, KN<int>& n2o);

Mesh3 *truncmesh(const Mesh3 &Th, const long &kksplit, int *split, bool kk, const int newbelabel, double precis_mesh, long orientation, bool cleanmesh, bool removeduplicate);
MeshS *truncmesh(const MeshS &Th, const long &kksplit, int *split, bool WithMortar, const int newbelabel, double precis_mesh, long orientation, bool cleanmesh, bool removeduplicate);
MeshL *truncmesh(const MeshL &Th, const long &kksplit, int *split, bool WithMortar, const int newbelabel, double precis_mesh, long orientation, bool cleanmesh, bool removeduplicate);

template<class Mesh>
KN<int> n2oFromSplit(const Mesh& parent, const Mesh& sub, const KN<int>& splitMask);

// EF a valeurs vectorielles non decomposable en EF scalaires (RT, Edge), au contraire de [P2, P2, P2]
template<class Mesh>
bool isVectorFE(const GFESpace<Mesh>& Vh) {
    return Vh.TFE[0]->N > 1 && Vh.TFE[0]->nb_sub_fem < Vh.TFE[0]->N;
}

template<class Mesh>
KN<double> interpolatePoU(const DistributedMesh<Mesh>& DTh, const GFESpace<Mesh>& Uh_target);

template<class Mesh>
KN<long> restrictDOFPartial(const GFESpace<Mesh>& Wh, const GFESpace<Mesh>& Vhi, const KN<int>& n2o);

template<class Mesh>
KN<long> restrictDOF(const GFESpace<Mesh>& Wh, const GFESpace<Mesh>& Vhi, const KN<int>& n2o);

template<class Mesh>
void registerTransferInterpolateOps();

template<class Mesh, class R>
Expression newAssignFEDistributed(Expression dst, Expression src);

// composante c de dst = composante comp[c] de src[c] ; formula : la meme affectation, evaluee localement
template<class Mesh, class R>
Expression newAssignFEDistributed(Expression dst, const std::vector<Expression>& src, const std::vector<int>& comp, Expression formula);
// Partition globale
template<class Mesh>
int computeGlobalPartition(const Mesh& Th, KN<int>& part, const std::string& method, pcommworld comm = nullptr, bool broadcast = true, int nWorkers = 0, const KN<int>* vertexClass = nullptr);

int detectDistributionMode(int localNt, pcommworld comm);

int agreeOnStatus(int local, pcommworld comm);
void allgatherDoubles(const KN<double>& mine, KN<double>& all, pcommworld comm); // all[r*n+i] = mine[i] du rang r
// Collective error codes
enum DistributeStatus {
  DIST_OK = 0,
  DIST_PART_SIZE = 1, // partition[] does not have Th.nt values
  DIST_PART_RANGE = 2, // partition[k] outside [0, mpisize[
  DIST_PART_EMPTY = 3, // At least one rank without element
  DIST_NT_TOO_SMALL = 4, // mpisize >= Th.nt
  DIST_PART_FAILED = 5, // partitioner return error
  DIST_METHOD_BAD = 6, // unknown partmethod
  DIST_SCOTCH_NA = 7, // build without scotch
  DIST_PARMETIS_NA = 8, // build without parmetis
  DIST_PARMETIS_SCAT = 9, // parmetis incompatible with scatter mode
  DIST_ARG_METHOD = 10, // partmethod different between ranks
  DIST_ARG_OVERLAP = 11, // overlap differs between ranks
  DIST_ARG_KEEPGLOBAL = 12, // keepGlobal differs between ranks
  DIST_ARG_SCATTER = 13, // scatter does not agree with detected mode
    DIST_ARG_PARTWORKERS = 14, // partworkers differs between ranks
  DIST_ARG_PERIODIC = 15, // periodic labels differ between ranks
  DIST_PERIODIC_FACES = 16 // periodic faces not found or not matching
};
const char* distributeStatusMessage(int status);
// 0 if method known and available in build
int checkPartitionMethod(const std::string& method);
// 0 if part is usable
int checkPartitionUsable(const KN<int>& part, int nt, int nparts, bool allowEmpty = false);

template<class Mesh>
void sendMesh(const Mesh& Th, int dest, pcommworld comm);

template<class Mesh>
Mesh* recvMesh(int src, pcommworld comm);

void sendPartition(const KN<int>& part, int dest, pcommworld comm);

KN<int> recvPartition(int n, int src, pcommworld comm);

KN<long> distributedDofNumbering(pcommworld comm, const KN<KN<long>>& dofI, const KN<double>& Ddof, int nLocDof, long& globalNdof);

double checkPartitionOfUnity(pcommworld comm, const KN<KN<long>>& dofI, const KN<double>& Ddof, int nLocDof);

// Listes d'echange proprietaire -> fantomes. Collectif.
void buildSharedDofSync(pcommworld comm, const KN<KN<long>>& dofI, const KN<double>& Ddof, SharedDofSync& S);
// u[d] = valeur du proprietaire, pour tout DDL partage d. Collectif.
template<class R>
void syncSharedDof(pcommworld comm, const SharedDofSync& S, KN<R>& u);

int checkIntersectionSymmetry(pcommworld comm, const KN<KN<long>>& dofI);

// 0 if user partition equal on all ranks, 1 else
int checkPartitionConsistency(pcommworld comm, const KN<int>& part);

template<class R>
R distributedReduce(pcommworld comm, R local);

// Distributed plot
// Rang dans comm du rang 0 du monde (seul a afficher), -1 s'il n'est pas dans comm. Local.
int plotRoot(pcommworld comm);
// Diffuse v depuis root sur comm. Collectif.
int bcastInt(int v, int root, pcommworld comm);
// Rassemble sur root le tampon de chaque rang : all[r] sur root, vide ailleurs. Collectif.
void gatherPlotBuffers(const std::vector<char>& mine, int root, pcommworld comm,
                       std::vector<std::vector<char>>& all);
