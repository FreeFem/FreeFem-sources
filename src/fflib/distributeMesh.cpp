#include "ff++.hpp"
#include "metis.h"

#ifdef FF_WITH_SCOTCH
#include "PartitionScotch.hpp"
#endif

#ifdef PARALLELE
#include <mpi.h>
#endif

#if defined(PARALLELE) && defined(FF_WITH_PARMETIS)
#include "PartitionParmetis.hpp"
#endif


extern long mpisize, mpirank;
static const size_t CHUNK = size_t(512) << 20;
static const int TAG_SCATTER_HDR = 2000;
static const int TAG_SCATTER_BUF = 2001;
static const int TAG_SCATTER_PART = 2002;
static const int TAG_PLOT_BUF = 2003;
static const int TAG_POU_CHECK = 1003;
static const int TAG_SYM_CHECK = 1004; 
static const int TAG_DOF_POU = 1001;
static const int TAG_DOF_NUM = 1002;
static const int TAG_DOF_OWNER = 1005;
static const int TAG_DOF_SYNC = 1006;

#ifdef PARALLELE
static inline MPI_Comm ffComm(pcommworld c) { return c ? *(MPI_Comm*)c : MPI_COMM_WORLD; }

int commRank(pcommworld c) { int r; MPI_Comm_rank(ffComm(c), &r); return r; }
int commSize(pcommworld c) { int s; MPI_Comm_size(ffComm(c), &s); return s; }
bool commIsNull(pcommworld c) { return c && *(MPI_Comm*)c == MPI_COMM_NULL; }
bool sameComm(pcommworld a, pcommworld b) {
  if (a == b) return true;
  int r;
  MPI_Comm_compare(ffComm(a), ffComm(b), &r);
  return r == MPI_IDENT || r == MPI_CONGRUENT;
}
#else
int commRank(pcommworld) { return 0; }
int commSize(pcommworld) { return 1; }
bool commIsNull(pcommworld) { return false; }
bool sameComm(pcommworld, pcommworld) { return true; }
#endif

#ifdef PARALLELE
// Rang dans comm du rang 0 du monde, -1 s'il n'y est pas (operation locale, sans communication).
int plotRoot(pcommworld c) {
  MPI_Group gw, gc;
  MPI_Comm_group(MPI_COMM_WORLD, &gw);
  MPI_Comm_group(ffComm(c), &gc);
  int zero = 0, r;
  MPI_Group_translate_ranks(gw, 1, &zero, gc, &r);
  MPI_Group_free(&gw); MPI_Group_free(&gc);
  return r == MPI_UNDEFINED ? -1 : r;
}
// Vrai si le rang 0 du monde appartient a comm.
static bool worldRootIn(pcommworld c) { return plotRoot(c) >= 0; }
#else
int plotRoot(pcommworld) { return 0; }
static bool worldRootIn(pcommworld) { return true; }
#endif

// Erreur COLLECTIVE sur comm. Le constructeur d'Error n'affiche le message que sur
// le rang 0 du monde : s'il n'est pas dans comm, le rang 0 de comm l'affiche.
void distributedError(pcommworld comm, const char* msg) {
  if (commRank(comm) == 0 && !worldRootIn(comm))
    cerr << "[rank " << mpirank << "] " << msg << endl;
  ExecError(msg);
}

// Erreur LOCALE (ce rang seul). Les autres rangs ne l'attendent pas.
void localError(const char* msg) {
  if (mpirank != 0) cerr << "[rank " << mpirank << "] " << msg << endl;
  ExecError(msg);
}

#ifdef PARALLELE
pcommworld duplicateComm(pcommworld c) {
  if (commIsNull(c))
    localError("distribute: this rank does not belong to comm (MPI_COMM_NULL);"
              " call distribute inside if (comm) {...}");

  MPI_Comm* d = new MPI_Comm;
  MPI_Comm_dup(ffComm(c), d);
  return d;
}

void releaseComm(pcommworld c) {
  if (!c) return;
  MPI_Comm* p = (MPI_Comm*)c;
  int finalized = 0;
  MPI_Finalized(&finalized);
  if (!finalized && *p != MPI_COMM_NULL) MPI_Comm_free(p);
  delete p;
}
#else
pcommworld duplicateComm(pcommworld) { return nullptr; }
void releaseComm(pcommworld) {}
#endif

template<class Mesh>
int computeGlobalPartition(const Mesh &Th, KN<int> &part, const std::string &method, pcommworld comm, bool broadcast, int nWorkers, const KN<int>* vertexClass){
    const int nbt = Th.nt, nbv = Th.nv;
    const int nve = Mesh::Element::nv;
    const int csize = commSize(comm), crank = commRank(comm);

    // Séquentiel
    if (csize <= 1){
        part = 0;
        return DIST_OK;
    }

    int status = checkPartitionMethod(method);
    if (!status && csize >= nbt) status = DIST_NT_TOO_SMALL;
    if (status) return status;
    
    if (method == "parmetis") {
#if defined(PARALLELE) && defined(FF_WITH_PARMETIS)
      MPI_Comm cwp = ffComm(comm);
      if (ffParmetisPartFaceDual(Th, csize, (int*)part, cwp, nWorkers) != 0)
        status = DIST_PART_FAILED;
      return status;                 // tous les rangs ont part : pas de broadcast
#endif
  }

    if (crank == 0) {
      if (method == "metis") {
        idx_t nt = nbt, nv = nbv;
        KN<idx_t> eptr(nt + 1), elmnts(nve * nt), npart(nv), epart(nt, 0);
        for (idx_t k = 0, i = 0; k < nt; ++k) {
          eptr[k] = i;
          for (idx_t j = 0; j < nve; j++)
            elmnts[i++] = (vertexClass && vertexClass->n) ? (*vertexClass)[Th(k, j)] : Th(k, j);  // periodique : graphe du maillage recolle
          eptr[k + 1] = i;
        }
        idx_t nparts = csize, edgecut, ncommon = 1;
        METIS_PartMeshDual(&nt, &nv, eptr, (idx_t *)elmnts, 0, 0, &ncommon, &nparts, 0, 0,
                          &edgecut, (idx_t *)epart, (idx_t *)npart);
        for (int k = 0; k < nbt; ++k) part[k] = (int)epart[k];
      }
      else {  // "scotch"
#ifdef FF_WITH_SCOTCH
        KN<SCOTCH_Num> epart(nbt);
        SCOTCH_randomReset();
        if (ffScotchPartFaceDual(Th, (SCOTCH_Num)csize, (SCOTCH_Num *)epart) != 0){
          status = DIST_PART_FAILED;
        }
        else {
          for (int k = 0; k < nbt; ++k) part[k] = (int)epart[k];
        }
#endif
      }
    }

  // --- Broadcast depuis le rang 0 (uniquement en build MPI) ---
#ifdef PARALLELE
  if (broadcast){
    MPI_Comm cw = ffComm(comm);
    MPI_Bcast((int*)part, nbt, MPI_INT, 0, cw);
  }
#endif
  return status;
}

const char* distributeStatusMessage(int status) {
  switch (status) {
    case DIST_PART_SIZE: return "distribute: partition[] requires Th.nt values";
    case DIST_PART_RANGE : return "distribute: partition[] has a value outside [0, comm size[";
    case DIST_PART_EMPTY : return "distribute: at least one rank gets no element: use fewer ranks in comm or refine the mesh";
    case DIST_NT_TOO_SMALL : return "distribute: the size of comm must be < Th.nt";
    case DIST_PART_FAILED : return "distribute: partitioning failure";
    case DIST_METHOD_BAD : return "distribute: unknown partmethod (expected \"metis\", \"scotch\" or \"parmetis\")";
    case DIST_SCOTCH_NA : return "distribute: scotch partitioner is not available in this build";
    case DIST_PARMETIS_NA : return "distribute: parmetis partitioner is not available in this build";
    case DIST_PARMETIS_SCAT : return "distribute: parmetis is not compatible with scatter mode";
    case DIST_ARG_METHOD : return "distribute: partmethod differs between ranks";
    case DIST_ARG_OVERLAP : return "distribute: overlap differs between ranks";
    case DIST_ARG_KEEPGLOBAL : return "distribute: keepGlobal differs between ranks";
    case DIST_ARG_SCATTER : return "distribute: scatter argument does not agree with detected mode";
    case DIST_ARG_PARTWORKERS : return "distribute: partworkers argument differs between ranks";
    case DIST_ARG_PERIODIC : return "distribute: periodic labels differ between ranks";
    case DIST_PERIODIC_FACES : return "distribute: periodic= : no boundary face with these labels, or the faces of a couple do not match";
  }
  return "distribute: unknown status";
}

int checkPartitionMethod(const std::string &method) {
  if (method != "metis" && method != "scotch" && method != "parmetis") return DIST_METHOD_BAD;
#ifndef FF_WITH_SCOTCH
  if (method == "scotch") return DIST_SCOTCH_NA;
#endif
#if !defined(PARALLELE) || !defined(FF_WITH_PARMETIS)
  if (method == "parmetis") return DIST_PARMETIS_NA;
#endif
  return DIST_OK;
}

int checkPartitionUsable(const KN<int>& part, int nt, int nparts, bool allowEmpty){
  if (part.n != nt) return DIST_PART_SIZE;
  KN<int> count(nparts, 0);
  for (int k = 0; k < nt; ++k){
    const int p = part[k];
    if (p < 0 || p >= nparts) return DIST_PART_RANGE;
    count[p]++;
  }
  if (!allowEmpty){
    for (int r = 0; r < nparts; ++r) if (count[r] == 0) return DIST_PART_EMPTY;
  }
  return DIST_OK;
}

#ifdef PARALLELE
template<class T, class Vec>
static void exchangeOnIntersections(MPI_Comm cw, const KN<int>& nbr, const KN<KN<long>>& dofI, const Vec& v, MPI_Datatype dt, int tag, std::vector<std::vector<T>>& rcv)
{
  const int nN = nbr.n;
  std::vector<std::vector<T>> snd(nN);
  rcv.assign(nN, std::vector<T>());
  std::vector<MPI_Request> rq(2*nN);
  for (int j = 0; j < nN; ++j){
    const KN<long>& L = dofI[1+j];
    snd[j].resize(L.n);
    rcv[j].resize(L.n);
    for (long p = 0; p < L.n; ++p) snd[j][p] = v[L[p]];
    MPI_Irecv(rcv[j].data(), (int)L.n, dt, nbr[j], tag, cw, &rq[j]);
    MPI_Isend(snd[j].data(), (int)L.n, dt, nbr[j], tag, cw, &rq[nN+j]);
  }
  MPI_Waitall(2*nN, rq.data(), MPI_STATUSES_IGNORE);
}

static double pouResidualLocal(const KN<KN<long>>& dofI, const KN<double>& Ddof, int nLocDof, const std::vector<std::vector<double>>& rcvD){
  std::vector<double> sum(nLocDof);
  const int nN = dofI.n - 1;
  for (int d = 0; d < nLocDof; ++d) sum[d] = Ddof[d];
  for (int j = 0; j < nN; ++j){
    const KN<long>& L = dofI[1+j];
    for (long p = 0; p < L.n; ++p) sum[L[p]] += rcvD[j][p];
  }
  double e = 0.0;
  for (int d = 0; d < nLocDof; ++d) e = std::max(e, fabs(sum[d] - 1.0));
  return e;
}

int detectDistributionMode(int localNt, pcommworld comm)
{
  MPI_Comm cw = ffComm(comm);

  int size;
  MPI_Comm_size(cw, &size);

  int has = (localNt > 0) ? 1 : 0;
  KN<int> hasMesh(size);
  MPI_Allgather(&has, 1, MPI_INT, (int*)hasMesh, 1, MPI_INT, cw);

  int nHas = hasMesh.sum();
  if (nHas == size){
    return DM_REPLICATED;
  }
  else if (nHas == 1 && hasMesh[0] == 1){
    return DM_SCATTER;
  }
  else if (nHas == 0){
    distributedError(comm, "distribute: no rank has a mesh");
  }
  else if (hasMesh[0] == 0){
    distributedError(comm, "distribute: to use scatter mode, the global mesh must be built on rank 0 of comm");
  }
  else{
    distributedError(comm, "distribute: mixed mode not supported: either all ranks have the global mesh, or only rank 0 of comm");
  }
  return DM_REPLICATED;
}

int agreeOnStatus(int local, pcommworld comm){
  MPI_Comm cw = ffComm(comm);
  int global = 0;
  MPI_Allreduce(&local, &global, 1, MPI_INT, MPI_MAX, cw);
  return global;
}

static bool hasAttached(const Mesh3& Th) { return Th.meshS != nullptr; }
static bool hasAttached(const MeshS&) { return false; }
static bool hasAttached(const MeshL&) { return false; }
static void rebuildAttached(Mesh3* Th, bool f) {if (f) Th->BuildMeshS();}
static void rebuildAttached(MeshS*, bool) {}
static void rebuildAttached(MeshL*, bool) {}

template<class Mesh>
void sendMesh(const Mesh& Th, int dest, pcommworld comm){
  MPI_Comm cw = ffComm(comm);
  Serialize buf = Th.serialize();
  long long hdr[2] = { (long long)buf.size(), hasAttached(Th) ? 1LL : 0LL};

  MPI_Send(hdr, 2, MPI_LONG_LONG, dest, TAG_SCATTER_HDR, cw);

  char* raw = (char*)buf;
  size_t total = (size_t)hdr[0], off = 0;
  while (off < total) {
    int n = (int)std::min(CHUNK, total - off);
    MPI_Send(raw+off, n, MPI_BYTE, dest, TAG_SCATTER_BUF, cw);
    off +=n;
  }
}

template<class Mesh>
Mesh* recvMesh(int src, pcommworld comm){
  MPI_Comm cw = ffComm(comm);
  MPI_Status st;
  long long hdr[2];
  MPI_Recv(hdr, 2, MPI_LONG_LONG, src, TAG_SCATTER_HDR, cw, &st);
  ffassert(hdr[0]>0);

  Serialize buf((size_t)hdr[0], Fem2D::GenericMesh_magicmesh);
  char* raw = (char*)buf;
  size_t total = (size_t)hdr[0], off = 0;

  while (off < total){
    int n = (int)std::min(CHUNK, total-off);
    MPI_Recv(raw+off, n, MPI_BYTE, src, TAG_SCATTER_BUF, cw, &st);
    int got;
    MPI_Get_count(&st, MPI_BYTE, &got);
    off +=got;
  }

  Mesh* Th = new Mesh(buf);
  rebuildAttached(Th, hdr[1] != 0);
  return Th;
}

void sendPartition(const KN<int>& part, int dest, pcommworld comm){
  MPI_Comm cw = ffComm(comm);
  MPI_Send((int*)part, part.n, MPI_INT, dest, TAG_SCATTER_PART, cw);
}

KN<int> recvPartition(int n, int src, pcommworld comm){
  MPI_Comm cw = ffComm(comm);
  KN<int> partition(n);
  MPI_Status st;
  MPI_Recv((int*)partition, n, MPI_INT, src, TAG_SCATTER_PART, cw, &st);
  return partition;
}

int bcastInt(int v, int root, pcommworld comm){
  MPI_Bcast(&v, 1, MPI_INT, root, ffComm(comm));
  return v;
}

void allgatherDoubles(const KN<double>& mine, KN<double>& all, pcommworld comm){
  all.resize(mine.n * commSize(comm));
  MPI_Allgather((double*)mine, mine.n, MPI_DOUBLE, (double*)all, mine.n, MPI_DOUBLE, ffComm(comm));
}

void gatherPlotBuffers(const std::vector<char>& mine, int root, pcommworld comm,
                       std::vector<std::vector<char>>& all){
  MPI_Comm cw = ffComm(comm);
  int rank, size;
  MPI_Comm_rank(cw, &rank);
  MPI_Comm_size(cw, &size);
  long long n = (long long)mine.size();
  std::vector<long long> sizes(rank == root ? size : 0);
  MPI_Gather(&n, 1, MPI_LONG_LONG, sizes.data(), 1, MPI_LONG_LONG, root, cw);

  if (rank != root){
    char* raw = const_cast<char*>(mine.data());
    size_t total = mine.size(), off = 0;
    while (off < total){
      int c = (int)std::min(CHUNK, total - off);
      MPI_Send(raw + off, c, MPI_BYTE, root, TAG_PLOT_BUF, cw);
      off += c;
    }
    all.clear();
    return;
  }
  all.assign(size, std::vector<char>());
  all[root] = mine;
  for (int r = 0; r < size; ++r){
    if (r == root) continue;
    all[r].resize((size_t)sizes[r]);
    size_t total = all[r].size(), off = 0;
    while (off < total){
      int c = (int)std::min(CHUNK, total - off);
      MPI_Recv(all[r].data() + off, c, MPI_BYTE, r, TAG_PLOT_BUF, cw, MPI_STATUS_IGNORE);
      off += c;
    }
  }
}
#else
int detectDistributionMode(int, pcommworld){
  return DM_REPLICATED;
}

int agreeOnStatus(int local, pcommworld){
  return local;
}

template<class Mesh>
void sendMesh(const Mesh&, int, pcommworld){
  ExecError("sendMesh is used only in a parallel setting.");
}
template<class Mesh>
Mesh* recvMesh(int, pcommworld){
  ExecError("recvMesh is used only in a parallel setting.");
  return nullptr;
}
void sendPartition(const KN<int>&, int, pcommworld){
  ExecError("sendPartition is only used in a parallel setting");
}
KN<int> recvPartition(int, int, pcommworld){
  ExecError("recvPartition is only used in a parallel setting");
  return KN<int>(0);
}
int bcastInt(int v, int, pcommworld) { return v; }
void allgatherDoubles(const KN<double>& mine, KN<double>& all, pcommworld) { all.resize(mine.n); all = mine; }
void gatherPlotBuffers(const std::vector<char>& mine, int, pcommworld, std::vector<std::vector<char>>& all){
  all.assign(1, mine);
}

#endif

// Garde-fou de l'evaluation d'une fonction EF distribuee
static int g_devalDepth = 0;           // scopes ouverts
static long g_devalFail = 0;           // refus depuis l'ouverture du scope externe
static int g_devalStatus = DEVAL_OK;   // premier refus
static double g_devalP[3] = {0., 0., 0.};

const char* distributedEvalMessage(int status){
  switch (status) {
    case DEVAL_OUTSIDE:
      return "a distributed FE function is evaluated outside its local mesh (other mesh or other Dmesh): transfer it first, e.g. Vdh w = u;";
    case DEVAL_NOPOINT:
      return "a distributed FE expression has no value at an arbitrary point (dx(u)(x,y,z), cout << u, real a = u); only u(x,y,z) is allowed";
    case DEVAL_LOOP:
      return "u(x,y,z) on a distributed FE function is collective: not allowed inside an integral, a varf or a formula; store it first, e.g. real a = u(x0,y0,z0);";
    case DEVAL_FAILED:
      return "u = formula on a distributed fespace: the evaluation failed on another rank";    
    default:
      return "distributed FE function: evaluation refused";
  }
}

void distributedEvalFailure(int status, double x, double y, double z){
  if (g_devalDepth == 0) {
    // ExecError n'est affichee que par le rang 0 (lg.ypp) : le rang fautif parle lui-meme
    cerr << "[rank " << mpirank << "] " << distributedEvalMessage(status)
         << " (point " << x << ", " << y << ", " << z << ")" << endl;
    ExecError(distributedEvalMessage(status));
  }
  if (g_devalFail++ == 0) {
    g_devalStatus = status;
    g_devalP[0] = x; g_devalP[1] = y; g_devalP[2] = z;
  }
}

bool distributedEvalDeferred(){ return g_devalDepth > 0; }

DistributedEvalScope::DistributedEvalScope(bool active) : act(active), nFail0(g_devalFail){
  if (act) ++g_devalDepth;
}

DistributedEvalScope::~DistributedEvalScope(){
  if (act && --g_devalDepth == 0) { g_devalFail = 0; g_devalStatus = DEVAL_OK; }
}

void DistributedEvalScope::check(pcommworld comm){
  if (!act) return;
  int local = (g_devalFail > nFail0) ? g_devalStatus : DEVAL_OK;
  int global = agreeOnStatus(local, comm);   // MPI_MAX
  if (global == DEVAL_OK) return;
  if (local != DEVAL_OK)
    cerr << "[rank " << mpirank << "] " << distributedEvalMessage(local) << " (first point "
         << g_devalP[0] << ", " << g_devalP[1] << ", " << g_devalP[2] << ")" << endl;
  ExecError(distributedEvalMessage(global));
}


static KN<long> trivialNumbering(int nLocDof, long& globalNdof){
  KN<long> num(nLocDof);
  for (int d = 0; d < nLocDof; ++d) num[d] = d;
  globalNdof = nLocDof;
  return num;
}

#ifndef PARALLELE
KN<long> distributedDofNumbering(pcommworld, const KN<KN<long> > &, const KN<double> &, int nLocDof, long &globalNdof)
{
  return trivialNumbering(nLocDof, globalNdof);
}

double checkPartitionOfUnity(pcommworld, const KN<KN<long> >&, const KN<double>&, int){ return 0.0; }

int checkIntersectionSymmetry(pcommworld, const KN<KN<long>>&) { return -1; }

int checkPartitionConsistency(pcommworld, const KN<int> &) { return 0; }
void buildSharedDofSync(pcommworld, const KN<KN<long>>&, const KN<double>&, SharedDofSync&) {}
template<class R> void syncSharedDof(pcommworld, const SharedDofSync&, KN<R>&) {}
template void syncSharedDof<double>(pcommworld, const SharedDofSync&, KN<double>&);
template void syncSharedDof<Complex>(pcommworld, const SharedDofSync&, KN<Complex>&);

template<class R> R distributedReduce(pcommworld, R local) { return local; }
template double distributedReduce<double>(pcommworld, double);
template Complex distributedReduce<Complex>(pcommworld, Complex);

#else
// owned[d] = 1 si ce rang possede le DDL d : plus grand D, puis plus grand rang (regle de HPDDM, donc de PETSc)
static std::vector<char> ownedDofs(MPI_Comm cw, const KN<int>& nbr, const KN<KN<long>>& dofI, const KN<double>& Ddof)
{
  int rank;
  MPI_Comm_rank(cw, &rank);
  std::vector<std::vector<double>> rcvD;
  exchangeOnIntersections<double>(cw, nbr, dofI, Ddof, MPI_DOUBLE, TAG_DOF_POU, rcvD);

  const double EPS = 1.0e-12; // HPDDM_EPS
  std::vector<char> owned(Ddof.n, 1);
  for (int j = 0; j < nbr.n; ++j){
    const KN<long>& L = dofI[1+j];
    for (long p = 0; p < L.n; ++p){
      const long d = L[p];
      const double v = Ddof[d] - rcvD[j][p];
      const bool win = (v > EPS) || (fabs(v) < EPS && rank > nbr[j]);
      if (!win) owned[d] = 0;
    }
  }
  return owned;
}

void buildSharedDofSync(pcommworld comm, const KN<KN<long>>& dofI, const KN<double>& Ddof, SharedDofSync& S)
{
  S = SharedDofSync();
  if (commSize(comm) <= 1) return;

  MPI_Comm cw = ffComm(comm);
  const int nN = dofI.n - 1;
  KN<int> nbr(nN);
  for (int j = 0; j < nN; ++j) nbr[j] = (int)dofI[0][j];

  const std::vector<char> owned = ownedDofs(cw, nbr, dofI, Ddof);
  std::vector<std::vector<char>> his;      // his[j][p] = 1 si le voisin j possede le DDL dofI[1+j][p]
  exchangeOnIntersections<char>(cw, nbr, dofI, owned, MPI_CHAR, TAG_DOF_OWNER, his);

  for (int j = 0; j < nN; ++j){
    const KN<long>& L = dofI[1+j];
    std::vector<int> snd, rcv;
    for (long p = 0; p < L.n; ++p){
      if (owned[L[p]]) snd.push_back((int)L[p]);
      else if (his[j][p]) rcv.push_back((int)L[p]);
    }
    if (snd.empty() && rcv.empty()) continue;
    S.nbr.push_back(nbr[j]);
    S.send.push_back(snd);
    S.recv.push_back(rcv);
  }
}

template<class R>
void syncSharedDof(pcommworld comm, const SharedDofSync& S, KN<R>& u)
{
  const int nN = (int)S.nbr.size();
  if (nN == 0) return;

  MPI_Comm cw = ffComm(comm);
  std::vector<std::vector<R>> snd(nN), rcv(nN);
  std::vector<MPI_Request> rq;
  rq.reserve(2*nN);
  for (int j = 0; j < nN; ++j){
    if (S.recv[j].empty()) continue;
    rcv[j].resize(S.recv[j].size());
    rq.push_back(MPI_REQUEST_NULL);
    MPI_Irecv(rcv[j].data(), (int)(rcv[j].size()*sizeof(R)), MPI_BYTE, S.nbr[j], TAG_DOF_SYNC, cw, &rq.back());
  }
  for (int j = 0; j < nN; ++j){
    if (S.send[j].empty()) continue;
    snd[j].resize(S.send[j].size());
    for (size_t p = 0; p < snd[j].size(); ++p) snd[j][p] = u[S.send[j][p]];
    rq.push_back(MPI_REQUEST_NULL);
    MPI_Isend(snd[j].data(), (int)(snd[j].size()*sizeof(R)), MPI_BYTE, S.nbr[j], TAG_DOF_SYNC, cw, &rq.back());
  }
  MPI_Waitall((int)rq.size(), rq.data(), MPI_STATUSES_IGNORE);
  for (int j = 0; j < nN; ++j)
    for (size_t p = 0; p < rcv[j].size(); ++p) u[S.recv[j][p]] = rcv[j][p];
}
template void syncSharedDof<double>(pcommworld, const SharedDofSync&, KN<double>&);
template void syncSharedDof<Complex>(pcommworld, const SharedDofSync&, KN<Complex>&);

KN<long> distributedDofNumbering(pcommworld comm, const KN<KN<long>>& dofI, const KN<double>& Ddof, int nLocDof, long& globalNdof)
{
  if (commSize(comm) <= 1) return trivialNumbering(nLocDof, globalNdof);

  MPI_Comm cw = ffComm(comm);
  const int nN = dofI.n - 1;
  ffassert(dofI[0].n == nN);
  KN<int> nbr(nN);
  for (int j = 0; j < nN; ++j) nbr[j] = (int)dofI[0][j];
  int rank, size;
  MPI_Comm_rank(cw, &rank);
  MPI_Comm_size(cw, &size);

  const std::vector<char> owned = ownedDofs(cw, nbr, dofI, Ddof);

  long nOwned = 0;
  for (int d = 0; d < nLocDof; ++d) if (owned[d]) ++nOwned;

  std::vector<long> counts(size);
  MPI_Allgather(&nOwned, 1, MPI_LONG, counts.data(), 1, MPI_LONG, cw);

  long start = 0;
  for (int r = 0; r < rank; ++r) start += counts[r];
  globalNdof = 0;
  for (int r = 0; r < size; ++r) globalNdof += counts[r];

  KN<long> num(nLocDof, -1L);
  long c = start;
  for (int d = 0; d < nLocDof; ++d) if (owned[d]) num[d] = c++;

  std::vector<std::vector<long>> rcvN;
  exchangeOnIntersections<long>(cw, nbr, dofI, num, MPI_LONG, TAG_DOF_NUM, rcvN);

  for (int j = 0; j < nN; ++j){
    const KN<long>& L = dofI[1+j];
    for (long p = 0; p < L.n; ++p) {
      const long d = L[p];
      if (num[d] < 0 && rcvN[j][p] >= 0) num[d] = rcvN[j][p];
    }
  }
  if (nLocDof > 0) ffassert(num.min() >= 0);
  return num;
}

double checkPartitionOfUnity(pcommworld comm, const KN<KN<long>>& dofI, const KN<double>& Ddof, int nLocDof){
  if (commSize(comm) <= 1) return 0.0;

  MPI_Comm cw = ffComm(comm);
  const int nN = dofI.n-1;
  ffassert(dofI[0].n == nN);
  ffassert(Ddof.n == nLocDof);
  KN<int> nbr(nN);
  for (int j = 0; j < nN; ++j) nbr[j] = (int)dofI[0][j];

  std::vector<std::vector<double>> rcvD;
  exchangeOnIntersections<double>(cw, nbr, dofI, Ddof, MPI_DOUBLE, TAG_POU_CHECK, rcvD);

  const double e = pouResidualLocal(dofI, Ddof, nLocDof, rcvD);

  double eg = 0.0;
  MPI_Allreduce(&e, &eg, 1, MPI_DOUBLE, MPI_MAX, cw);
  return eg;
}

// Return -1 if all sizes match, else the local index of the faulty neighbour
// Application before purge, to have all Irecv matched
int checkIntersectionSymmetry(pcommworld comm, const KN<KN<long>>& dofI) {
  if (commSize(comm) <= 1) return -1;

  MPI_Comm cw = ffComm(comm);
  const int nN = dofI.n -1;
  ffassert(dofI[0].n == nN);

  std::vector<MPI_Request> rq(2*nN);
  std::vector<long> mine(nN), his(nN);
  for (int j = 0; j < nN; ++j) mine[j] = dofI[1+j].n;
  for (int j = 0; j < nN; ++j){
    const int nb = (int)dofI[0][j];
    MPI_Irecv(&his[j], 1, MPI_LONG, nb, TAG_SYM_CHECK, cw, &rq[j]);
    MPI_Isend(&mine[j], 1, MPI_LONG, nb, TAG_SYM_CHECK, cw, &rq[nN+j]);
  }
  MPI_Waitall(2*nN, rq.data(), MPI_STATUSES_IGNORE);

  for (int j = 0; j < nN; ++j) if (mine[j] != his[j]) return j;
  return -1;
}

int checkPartitionConsistency(pcommworld comm, const KN<int>& part){
  if (commSize(comm) <= 1) return 0;

  MPI_Comm cw = ffComm(comm);
  int rank;
  MPI_Comm_rank(cw, &rank);

  int bad = (agreeOnStatus(part.n, comm) != part.n) ? 1 : 0;
  if (agreeOnStatus(bad, comm)) return 1;

  KN<int> ref(part.n);
  if (rank == 0) ref = part;
  MPI_Bcast((int*)ref, part.n, MPI_INT, 0, cw);
  for (int k = 0; k < part.n; ++k){
    if (ref[k] != part[k]) {bad = 1; break; }
  }

  return agreeOnStatus(bad, comm);
}

template<class R>
R distributedReduce(pcommworld comm, R local) {
  if (commSize(comm) <= 1) return local;

  MPI_Comm cw = ffComm(comm);
  R global;
  MPI_Allreduce(&local, &global, sizeof(R)/sizeof(double), MPI_DOUBLE, MPI_SUM, cw);
  return global;
}
template double distributedReduce<double>(pcommworld, double);
template Complex distributedReduce<Complex>(pcommworld, Complex);

#endif

// Instanciations explicites (miroir de registerDistributedMeshOps<MeshS/Mesh3/MeshL>)
template int computeGlobalPartition<MeshS>(const MeshS&, KN<int>&, const std::string&, pcommworld, bool, int, const KN<int>*);
template int computeGlobalPartition<Mesh3>(const Mesh3&, KN<int>&, const std::string&, pcommworld, bool, int, const KN<int>*);
template int computeGlobalPartition<MeshL>(const MeshL&, KN<int>&, const std::string&, pcommworld, bool, int, const KN<int>*);
template void sendMesh<MeshS>(const MeshS&, int, pcommworld);
template MeshS* recvMesh<MeshS>(int, pcommworld);
template void sendMesh<Mesh3>(const Mesh3&, int, pcommworld);
template Mesh3* recvMesh<Mesh3>(int, pcommworld);
template void sendMesh<MeshL>(const MeshL&, int, pcommworld);
template MeshL* recvMesh<MeshL>(int, pcommworld);