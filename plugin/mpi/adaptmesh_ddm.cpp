// adaptmesh_ddm: parallel 2d adaptmesh (MPI) by domain decomposition
//
// Base: Adaptation::operator() of src/fflib/lgmesh.cpp (adaptmesh, bamg).
//
// Principle:
//   pass 1. the mesh (the same on all the processes) is cut into mpisize
//      subdomains by recursive bisection of the barycentres. Each process
//      computes the metric as adaptmesh on its subdomain extended by
//      20 + nbjacobi layers (same metric as in sequential at its own vertices),
//      normalized with the global min/max of the solutions, then adapts its
//      subdomain with bamg, the interface edges being required;
//      the pieces are gathered (MPI_Allgatherv) and glued by the interface
//      vertices; the metric at the vertices of the input mesh is kept.
//   pass 2. a band of nblayer layers around the interfaces of pass 1
//      is adapted again (bisection rotated by pi/4), with the metric of pass 1
//      interpolated in the input mesh (as bamg with its background mesh).
//   pass 3. the same around the cuts of pass 2, each connected component
//      being given entirely to one process: the whole mesh has been adapted at
//      least once without a frozen edge inside (no star at the crossings).
//   With one process, the result is exactly that of adaptmesh.
//
// Usage (FreeFem++-mpi):
//   load "adaptmesh_ddm"
//   Th = adaptmeshddm(Th, u, [vx,vy], err=0.01, nbpass=3, nblayer=6, comm=mpiCommWorld);
//   All the parameters of adaptmesh (metric=, periodic=, nomeshgeneration=,
//   splitin2, nbvx, ...); with one process, result identical to adaptmesh.
//   periodic= in parallel: periodic boundaries frozen during the passes, then
//   a last pass adapts again a band around them on a single process.
//   splitin2 in parallel: splitting of the global mesh at the end.
//   nbvx: limit of the total number of vertices, shared between the processes
//   according to the number of vertices predicted by the metric.
//
// Distributed mode (as parmmg3d with nodeCommunicators), with owned=:
//   Th = LOCAL mesh with overlap (MatCreate), u defined on Th,
//   owned = P0 array (PartitionCreate); returns the adapted local mesh WITHOUT
//   overlap (interfaces: label -111111), rebalanced between the processes:
//     fespace Ph(Th, P0); Ph part; PartitionCreate(Th, part[], P0);
//     Th = adaptmeshddm(Th, u, err=0.01, owned=part[], comm=mpiCommWorld);
//   or owned = P1 array (the partition of unity A.D of a P1, overlap >= 1): a triangle is owned by the owner of
//   its vertex of smallest coordinates (x, then y):  Vh D; D[] = A.D; Th = adaptmeshddm(Th, u, owned=D[], ...);
//     DmeshReconstruct(Th); MatCreate(Th, A, P1);
//   periodic= in this mode: periodic boundaries frozen during the passes, then a band around them gathered on
//   process 0 and adapted again with the periodicity; this band stays on process 0 (the 2 sides of a periodic
//   boundary in the same local mesh, as macro ThPeriodicity of macro_ddm.idp), the rest is cut between the
//   other processes (freevol_advection2d_ddm_adaptddm_periodic.edp)
//
// Compilation: see build.sh

#include <mpi.h>
#include "ff++.hpp"
#include "AFunction_ext.hpp"
#include "Mesh2.h"
#include "BamgFreeFem.hpp"
#include <vector>
#include <unordered_map>
#include <map>
#include <set>
#include <functional>
#include <climits>
#include <algorithm>

using Fem2D::Mesh;
using Fem2D::MeshPoint;
typedef Mesh const *pmesh;
typedef void *pcommworld;

class AdaptationDDM : public E_F0mps {
 public:
  typedef pmesh Result;

  static basicAC_F0::name_and_type name_param[];
  static const int n_name_param = 32;

  int nbsol;
  Expression nargs[n_name_param];
  Expression getmesh;
  int typesol[1000];
  vector<Expression> sol;
  Expression em11, em22, em12;    // metric=[m11,m12,m22]
  int nbcperiodic;    // periodic=
  Expression *periodic;

  double arg(int i, Stack stack, double a) const { return nargs[i] ? GetAny<double>((*nargs[i])(stack)) : a; }
  long arg(int i, Stack stack, long a) const { return nargs[i] ? GetAny<long>((*nargs[i])(stack)) : a; }
  long *arg(int i, Stack stack, long *a) const { return nargs[i] ? GetAny<long *>((*nargs[i])(stack)) : a; }
  bool arg(int i, Stack stack, bool a) const { return nargs[i] ? GetAny<bool>((*nargs[i])(stack)) : a; }

  AdaptationDDM(const basicAC_F0 &args) : nbsol(args.size() - 1), sol(args.size() - 1) {
    args.SetNameParam(n_name_param, name_param, nargs);
    getmesh = to<pmesh>(args[0]);
    int ksol = 0;
    ffassert(nbsol < (int)(sizeof(typesol) / sizeof(int)));
    for (int i = 1; i < nbsol + 1; i++)
      if (args[i].left() == atype<E_Array>()) {
        const E_Array *a = dynamic_cast<const E_Array *>(args[i].LeftValue());
        ffassert(a);
        ksol += a->size();
      } else
        ksol++;
    sol.resize(ksol);
    ksol = 0;
    for (int i = 1; i < nbsol + 1; i++)
      if (args[i].left() == atype<E_Array>()) {
        const E_Array *a = dynamic_cast<const E_Array *>(args[i].LeftValue());
        ffassert(a);
        int N = a->size();
        typesol[i - 1] = N - 1;
        if (N <= 4) {
          for (int j = 0; j < N; j++) sol[ksol++] = to<double>((*a)[j]);
        } else
          lgerror(" adaptmeshddm : vector with more than 4 components");
      } else {
        typesol[i - 1] = 0;
        sol[ksol++] = to<double>(args[i]);
      }
    // metric= and periodic=: as Adaptation (lgmesh.cpp)
    em11 = em22 = em12 = 0;
    const E_Array *expmetrix = dynamic_cast<const E_Array *>(nargs[24]);
    if (expmetrix) {
      if (expmetrix->nbitem() != 3) ExecError("\nSorry we wait an array with 3 componants in: metrix=[m11,m12,m22]");
      em11 = (*expmetrix)[0];
      em12 = (*expmetrix)[1];
      em22 = (*expmetrix)[2];
      for (int j = 0; j < 3; j++)
        if ((*expmetrix)[j].left() != atype<KN<double> *>())
          CompileError("Sorry the componants in metrix=[m11,m12,m22] must be vectors");
    }
    nbcperiodic = 0;
    periodic = 0;
    GetPeriodic(2, nargs[25], nbcperiodic, periodic);
  }

  static ArrayOfaType typeargs() { return ArrayOfaType(atype<pmesh>(), true); }
  static E_F0 *f(const basicAC_F0 &args) { return new AdaptationDDM(args); }
  AnyType operator()(Stack s) const;
  AnyType Distributed(Stack s) const;    // owned=: distributed mode
  operator aType() const { return atype<pmesh>(); }
};

basicAC_F0::name_and_type AdaptationDDM::name_param[AdaptationDDM::n_name_param] = {
  {"hmin", &typeid(double)},
  {"hmax", &typeid(double)},
  {"err", &typeid(double)},
  {"errg", &typeid(double)},
  {"nbvx", &typeid(long)},    // 4
  {"nbsmooth", &typeid(long)},
  {"nbjacoby", &typeid(long)},
  {"ratio", &typeid(double)},
  {"omega", &typeid(double)},
  {"iso", &typeid(bool)},    // 9
  {"abserror", &typeid(bool)},
  {"cutoff", &typeid(double)},
  {"verbosity", &typeid(long)},
  {"inquire", &typeid(bool)},
  {"splitpbedge", &typeid(bool)},    // 14
  {"maxsubdiv", &typeid(double)},
  {"anisomax", &typeid(double)},
  {"rescaling", &typeid(bool)},
  {"keepbackvertices", &typeid(bool)},
  {"IsMetric", &typeid(bool)},    // 19
  {"power", &typeid(double)},    // 20
  {"thetamax", &typeid(double)},
  {"splitin2", &typeid(bool)},
  {"nomeshgeneration", &typeid(bool)},
  {"metric", &typeid(E_Array)},    // 24
  {"periodic", &typeid(E_Array)},    // 25
  {"requirededges", &typeid(KN_<long>)},    // 26
  {"warning", &typeid(long *)},    // 27
  {"comm", &typeid(pcommworld)},    // 28
  {"nbpass", &typeid(long)},    // 29
  {"nblayer", &typeid(long)},    // 30
  {"owned", &typeid(KN<double> *)}    // 31: distributed mode
};

// Partition of the triangles into np parts by recursive bisection of the
// barycentres, in the frame rotated by the angle theta.
static void RCB(const vector<double> &u, const vector<double> &v, int *idx, int n, int np, int p0,
                vector<int> &part) {
  if (np <= 1) {
    for (int i = 0; i < n; i++) part[idx[i]] = p0;
    return;
  }
  double umin = 1e300, umax = -1e300, vmin = 1e300, vmax = -1e300;
  for (int i = 0; i < n; i++) {
    umin = min(umin, u[idx[i]]), umax = max(umax, u[idx[i]]);
    vmin = min(vmin, v[idx[i]]), vmax = max(vmax, v[idx[i]]);
  }
  const vector<double> &w = (umax - umin >= vmax - vmin) ? u : v;
  int np1 = np / 2;
  int n1 = (int)((long)n * np1 / np);
  std::nth_element(idx, idx + n1, idx + n, [&w](int a, int b) { return w[a] < w[b] || (w[a] == w[b] && a < b); });
  RCB(u, v, idx, n1, np1, p0, part);
  RCB(u, v, idx + n1, n - n1, np - np1, p0 + np1, part);
}

// The triangles outside act (if act is given) have part = -1 (frozen).
static void Partition(const Mesh &Th, int np, double theta, vector<int> &part, const vector<char> *act = 0) {
  int nt = Th.nt;
  vector<double> u(nt), v(nt);
  vector<int> idx;
  double c = cos(theta), s = sin(theta);
  part.assign(nt, -1);
  for (int k = 0; k < nt; k++)
    if (!act || (*act)[k]) {
      R2 G = (Th[k][0] + Th[k][1] + Th[k][2]) / 3.;
      u[k] = c * G.x + s * G.y;
      v[k] = -s * G.x + c * G.y;
      idx.push_back(k);
    }
  RCB(u, v, idx.data(), idx.size(), np, 0, part);
}

// Connected components (through the vertices) of the triangles of act, given
// entirely to the processes, the largest first to the least loaded.
static void PartitionComponents(const Mesh &Th, int np, const vector<char> &act, vector<int> &part) {
  int nt = Th.nt;
  part.assign(nt, -1);
  vector<vector<int> > vt(Th.nv);    // active triangles of each vertex
  for (int k = 0; k < nt; k++)
    if (act[k])
      for (int j = 0; j < 3; j++) vt[Th(k, j)].push_back(k);
  vector<int> comp(nt, -1);
  vector<vector<int> > comps;
  for (int k0 = 0; k0 < nt; k0++)
    if (act[k0] && comp[k0] < 0) {
      int c = comps.size();
      comps.push_back(vector<int>(1, k0));
      comp[k0] = c;
      for (size_t q = 0; q < comps[c].size(); q++) {
        int k = comps[c][q];
        for (int j = 0; j < 3; j++)
          for (int kk : vt[Th(k, j)])
            if (comp[kk] < 0) comp[kk] = c, comps[c].push_back(kk);
      }
    }
  vector<int> order(comps.size());
  for (size_t c = 0; c < comps.size(); c++) order[c] = c;
  std::stable_sort(order.begin(), order.end(),
                   [&comps](int a, int b) { return comps[a].size() > comps[b].size(); });
  vector<long> load(np, 0);
  for (int c : order) {
    int r = std::min_element(load.begin(), load.end()) - load.begin();
    load[r] += comps[c].size();
    for (int k : comps[c]) part[k] = r;
  }
}

// Search of the vertices by coordinates, up to a tolerance (grid).
struct PointHash {
  double tol;
  std::unordered_map<long long, vector<int> > cells;
  vector<R2> pts;
  PointHash(double t) : tol(t) {}
  long long key(long long i, long long j) const { return i * 2147483647LL + j; }
  int find(const R2 &P) const {
    long long i = (long long)floor(P.x / tol), j = (long long)floor(P.y / tol);
    for (long long di = -1; di <= 1; di++)
      for (long long dj = -1; dj <= 1; dj++) {
        auto it = cells.find(key(i + di, j + dj));
        if (it != cells.end())
          for (int k : it->second)
            if (fabs(pts[k].x - P.x) <= tol && fabs(pts[k].y - P.y) <= tol) return k;
      }
    return -1;
  }
  int add(const R2 &P) {
    int k = pts.size();
    pts.push_back(P);
    cells[key((long long)floor(P.x / tol), (long long)floor(P.y / tol))].push_back(k);
    return k;
  }
};

// msh2bamg of src/femlib/BamgFreeFem.cpp (v4.15), plus: the ends of the
// interface edges (label labi) are corners of the geometry. Otherwise bamg
// computes a tangent through the point where the interface meets the boundary of
// the domain and bends the boundary (vertices added off the original boundary).
// With ndfv/ndfe (BuildPeriodic2), the periodic edges are declared
// equivalent as in the periodic variant of msh2bamg.
// Thg, l2g: global mesh and global numbers of the vertices of Th. Where an
// interface meets the boundary of the domain, the tangent of the boundary is the one
// bamg would compute on the global mesh (curved boundaries, thetamax).
static bamg::Triangles *msh2bamgDDM(const Mesh &Th, double cutoffradian, long *reqedgeslab, int nreqedgeslab,
                                    long labi, const Mesh *Thg, const vector<int> *l2g, int nbdfe = 0,
                                    int *ndfv = 0, int *ndfe = 0) {
  using namespace bamg;
  KN<int> equiedges(Th.neb);
  for (int i = 0; i < Th.neb; i++) equiedges[i] = 2 * i;
  if (nbdfe != 0) {
    KN<int> kk(Th.neb), kn(Th.neb);
    kk = 0;
    for (int i = 0; i < Th.neb; i++) {
      int df = ndfe[i];
      kk[df]++;
      if (kk[df] == 1)
        kn[df] = i;
      else {
        int k = kn[df], sens = 0;
        int di0 = ndfv[Th(Th.bedges[i][0])], di1 = ndfv[Th(Th.bedges[i][1])];
        int dk0 = ndfv[Th(Th.bedges[k][0])], dk1 = ndfv[Th(Th.bedges[k][1])];
        if ((di0 == dk0) && (di1 == dk1))
          sens = 0;
        else if ((di1 == dk0) && (di0 == dk1))
          sens = 1;
        else
          ExecError("adaptmeshddm : bug periodic mesh");
        equiedges[i] = 2 * k + sens;
      }
    }
  }
  Triangles *Tn = new Triangles(Th.nv);
  Tn->nbv = Th.nv;
  Tn->nbt = Th.nt;
  Tn->nbe = Th.neb;
  Tn->name = new char[strlen("msh2bamg") + 1];
  strcpy(Tn->name, "msh2bamg");
  throwassert(Tn->triangles);
  Tn->edges = new bamg::Edge[Th.neb];

  Int4 i;
  Metric Mid(1.);
  for (i = 0; i < Th.nv; i++) {
    Tn->vertices[i].r.x = Th(i).x;
    Tn->vertices[i].r.y = Th(i).y;
    Tn->vertices[i].m = Mid;
    Tn->vertices[i].ReferenceNumber = Th(i).lab;
  }
  for (i = 0; i < Th.nt; i++) {
    int i1 = Th(Th[i][0]);
    int i2 = Th(Th[i][1]);
    int i3 = Th(Th[i][2]);
    Tn->triangles[i] = bamg::Triangle(Tn, i1, i2, i3);
    Tn->triangles[i].color = Th[i].lab;
  }
  set<int> labreq;
  for (int i = 0; i < nreqedgeslab; ++i) labreq.insert(reqedgeslab[i]);
  static bamg::GeometricalEdge paszero;    // required edge
  for (i = 0; i < Th.neb; i++) {
    Tn->edges[i].v[0] = Tn->vertices + Th(Th.bedges[i][0]);
    Tn->edges[i].v[1] = Tn->vertices + Th(Th.bedges[i][1]);
    Tn->edges[i].ref = Th.bedges[i].lab;
    Tn->edges[i].on = 0;
    if (labreq.find(Tn->edges[i].ref) != labreq.end()) Tn->edges[i].on = &paszero;
  }
  if (nbdfe != 0)
    Tn->ConsGeometry(cutoffradian, (int *)equiedges);
  else
    Tn->ConsGeometry(cutoffradian);
  Geometry &Gh(Tn->Gh);
  std::set<const GeometricalVertex *> vifc;    // ends of the interface edges
  for (i = 0; i < Gh.nbe; i++)
    if (Gh.edges[i].ref == labi) {
      Gh.edges[i].v[0]->SetCorner(), Gh.edges[i].v[1]->SetCorner();
      vifc.insert(Gh.edges[i].v[0]), vifc.insert(Gh.edges[i].v[1]);
    }
  if (Thg && !vifc.empty()) {
    // global number of a boundary vertex (by its coordinates)
    std::map<std::pair<double, double>, int> num;
    for (i = 0; i < Th.neb; i++)
      for (int j = 0; j < 2; j++) {
        const Fem2D::Vertex &v = Th.bedges[i][j];
        num[std::make_pair(v.x, v.y)] = (*l2g)[Th(v)];
      }
    // global boundary edges of each vertex
    std::map<int, vector<int> > gbe;
    for (int ib = 0; ib < Thg->neb; ib++)
      for (int j = 0; j < 2; j++) gbe[(*Thg)(Thg->bedges[ib][j])].push_back(ib);
    for (i = 0; i < Gh.nbe; i++)
      if (Gh.edges[i].ref != labi)
        for (int jj = 0; jj < 2; jj++) {
          GeometricalVertex *V = Gh.edges[i].v[jj], *W = Gh.edges[i].v[1 - jj];
          if (!vifc.count(V)) continue;
          auto iv = num.find(std::make_pair(V->r.x, V->r.y)), iw = num.find(std::make_pair(W->r.x, W->r.y));
          if (iv == num.end() || iw == num.end()) continue;
          auto ig = gbe.find(iv->second);
          if (ig == gbe.end() || ig->second.size() != 2) continue;    // global corner (order != 2)
          int U = -1;
          for (int ib : ig->second) {
            int a = (*Thg)(Thg->bedges[ib][0]), b = (*Thg)(Thg->bedges[ib][1]);
            int o = a == iv->second ? b : a;
            if (o != iw->second) U = o;
          }
          if (U < 0) continue;
          bamg::R2 PU((*Thg)(U).x, (*Thg)(U).y), PV = V->r, PW = W->r;
          bamg::R2 A = PV - PU, B = PW - PV;
          double c = (A, B) / (Norme2(A) * Norme2(B));
          if (acos(std::max(-1., std::min(1., c))) >= Gh.MaximalAngleOfCorner) continue;    // global corner
          Gh.edges[i].tg[jj] = PW - PU;    // tangent of the global mesh
        }
  }
  Tn->Gh.AfterRead();
  Tn->SetIntCoor();
  Tn->FillHoleInMesh();
  return Tn;
}

// Submesh of the triangles of in (vertices in the global order); the edges
// towards the outside of in have the label labi.
static Mesh *SubMesh(const Mesh &Th, const vector<char> &in, long labi, vector<int> &l2g) {
  vector<int> g2l(Th.nv, -1);
  int nt = 0;
  l2g.clear();
  for (int k = 0; k < Th.nt; k++)
    if (in[k]) {
      nt++;
      for (int j = 0; j < 3; j++) g2l[Th(k, j)] = 1;
    }
  for (int iv = 0; iv < Th.nv; iv++)
    if (g2l[iv] > 0) g2l[iv] = l2g.size(), l2g.push_back(iv);
  vector<int> be, belab;
  for (int i = 0; i < Th.neb; i++) {
    int e, k = Th.BoundaryElement(i, e);
    int ee = e, kk = Th.ElementAdj(k, ee);
    if (kk < 0) kk = k;
    if (in[k] && in[kk])
      be.push_back(g2l[Th(Th.bedges[i][0])]), be.push_back(g2l[Th(Th.bedges[i][1])]), belab.push_back(Th.bedges[i].lab);
  }
  for (int k = 0; k < Th.nt; k++)
    if (in[k])
      for (int e = 0; e < 3; e++) {
        int ee = e, kk = Th.ElementAdj(k, ee);
        if (kk < 0 || kk == k || in[kk]) continue;
        be.push_back(g2l[Th(k, (e + 1) % 3)]), be.push_back(g2l[Th(k, (e + 2) % 3)]), belab.push_back(labi);
      }
  int nv = l2g.size(), nbe = belab.size();
  Fem2D::Vertex *v = new Fem2D::Vertex[nv];
  Fem2D::Triangle *t = new Fem2D::Triangle[nt];
  Fem2D::BoundaryEdge *b = new Fem2D::BoundaryEdge[nbe];
  for (int i = 0; i < nv; i++) v[i].x = Th(l2g[i]).x, v[i].y = Th(l2g[i]).y, v[i].lab = Th(l2g[i]).lab;
  for (int k = 0, kl = 0; k < Th.nt; k++)
    if (in[k]) t[kl++].set(v, g2l[Th(k, 0)], g2l[Th(k, 1)], g2l[Th(k, 2)], Th[k].lab);
  for (int i = 0; i < nbe; i++) b[i].set(v, be[2 * i], be[2 * i + 1], belab[i]);
  return new Mesh(nv, nt, nbe, v, t, b);
}

// Adapted submesh of a process, as arrays.
struct Piece {
  vector<double> xy;    // 2*nv
  vector<int> vlab, iface;    // nv: label, interface vertex (0/1)
  vector<int> tri, tlab;    // 3*nt, nt
  vector<int> bed, blab;    // 2*nbe, nbe (edges to keep)
  vector<int> bidx;    // pass 1: vertices of the input mesh and
  vector<double> bmet;    // their metric (a11, a21, a22)
};

// Error on one process -> error on all (otherwise the others wait).
static void CheckErrors(MPI_Comm comm, int mpisize, int lerr, const string &msg) {
  int gerr = lerr;
  if (mpisize > 1) MPI_Allreduce(&lerr, &gerr, 1, MPI_INT, MPI_MAX, comm);
  if (gerr) {
    if (lerr) cerr << " adaptmeshddm : " << msg << endl;
    ExecError("adaptmeshddm : error in the adaptation of a subdomain");
  }
}

// Gathers arrays of different sizes on all the processes.
template <class T>
static void AllGather(MPI_Comm comm, int mpisize, const vector<T> &loc, vector<T> &all, vector<int> &cnt,
                      vector<int> &dsp, MPI_Datatype type) {
  int n = loc.size();
  cnt.assign(mpisize, n);
  if (mpisize > 1) MPI_Allgather(&n, 1, MPI_INT, cnt.data(), 1, MPI_INT, comm);
  dsp.assign(mpisize + 1, 0);
  for (int r = 0; r < mpisize; r++) dsp[r + 1] = dsp[r] + cnt[r];
  all.resize(dsp[mpisize]);
  if (mpisize > 1)
    MPI_Allgatherv((void *)loc.data(), n, type, all.data(), cnt.data(), dsp.data(), type, comm);
  else
    std::copy(loc.begin(), loc.end(), all.begin());
}

AnyType AdaptationDDM::operator()(Stack stack) const {
  if (nargs[31]) return Distributed(stack);
  using namespace bamg;
  using bamg::Abs;
  using bamg::Max;
  using bamg::Min;

  Real8 err = arg(2, stack, 0.01);
  Real8 errg = arg(3, stack, Min(0.01, err));
  long nbsx = Max(100L, arg(4, stack, 9000L));
  long nbsmooth = arg(5, stack, 3L);
  long nbjacobi = arg(6, stack, 0L);
  const Real8 raison = arg(7, stack, 1.8);
  const Real8 omega = arg(8, stack, 1.0);
  bool iso = arg(9, stack, false);
  bool AbsError = arg(10, stack, true);
  Real8 CutOff = arg(11, stack, 1.0e-6);
  verbosity = arg(12, stack, (long)verbosity);
  bool SplitEdgeWith2Boundary = arg(14, stack, true);
  double maxsubdiv = Max(Min(arg(15, stack, 10.0), 10.0), 0.1);
  double anisomax = Max((double)arg(16, stack, 1.0e6), 1.0);
  bool rescaling = arg(17, stack, true);
  bool KeepBackVertices = arg(18, stack, true);
  int givenmetric = arg(19, stack, false);
  double powerM = arg(20, stack, 1.0);
  double cutoffradian = arg(21, stack, -1.0) * bamg::Pi / 180.;
  bool split = arg(22, stack, false);
  bool nomeshgeneration = arg(23, stack, false);
  long lwarning = 0;
  long *pwarning = arg(27, stack, &lwarning);
  long &warning = *pwarning;
  long nbpass = Max(1L, arg(29, stack, 3L));
  long nblayer = Max(0L, arg(30, stack, 6L));
  // inquire= (13): bamg drawing, no effect without DRAWING, as adaptmesh

  pcommworld pcomm = nargs[28] ? GetAny<pcommworld>((*nargs[28])(stack)) : nullptr;
  int mpiinit = 0;
  MPI_Initialized(&mpiinit);
  MPI_Comm comm = pcomm ? *(MPI_Comm *)pcomm : MPI_COMM_WORLD;
  int mpirank = 0, mpisize = 1;
  if (mpiinit) {
    MPI_Comm_rank(comm, &mpirank);
    MPI_Comm_size(comm, &mpisize);
  }

  KN<long> reqedges0;
  KN<long> reqedges(nargs[26] ? GetAny<KN_<long> >((*nargs[26])(stack)) : (KN_<long>)reqedges0);

  const Mesh *Thh = GetAny<pmesh>((*getmesh)(stack));
  ffassert(Thh);

  // label of the interface edges: largest boundary label + 1
  long labi = 0;
  for (int i = 0; i < Thh->neb; i++) labi = max(labi, (long)Thh->bedges[i].lab);
  for (int i = 0; i < reqedges.N(); i++) labi = max(labi, reqedges[i]);
  labi++;
  KN<long> reqlab(reqedges.N() + 1);
  for (int i = 0; i < reqedges.N(); i++) reqlab[i] = reqedges[i];
  reqlab[reqedges.N()] = labi;

  // splitin2: as adaptmesh (SplitElement of bamg) on one process, unless
  // the mesh has an internal boundary: SplitElement then crashes (adaptmesh
  // too, bamg bug); the global mesh is split at the end, as in parallel
  bool internalbe = false;
  for (int i = 0; i < Thh->neb && !internalbe; i++) {
    int e, k = Thh->BoundaryElement(i, e);
    int ee = e, kk = Thh->ElementAdj(k, ee);
    internalbe = kk >= 0 && kk != k;
  }
  const bool splitbamg = split && mpisize == 1 && !internalbe;

  // metric=[m11,m12,m22]: intersected with the computed metric, then replaced
  // by the final metric at the vertices of the input mesh (as adaptmesh)
  bool mtx = em11 && em22 && em12;
  KN<double> *mm11 = 0, *mm12 = 0, *mm22 = 0;
  if (mtx) {
    mm11 = GetAny<KN<double> *>((*em11)(stack));
    mm22 = GetAny<KN<double> *>((*em22)(stack));
    mm12 = GetAny<KN<double> *>((*em12)(stack));
    if (mm11->N() != Thh->nv || mm22->N() != Thh->nv || mm12->N() != Thh->nv)
      ExecError("The size of3  metrics array must be equal to nb of vertex");
  }
  // periodic=: on one process, as adaptmesh. On several, the periodic
  // boundaries are frozen during the passes, then a last pass
  // adapts again a band around them on a single process, with the periodicity.
  vector<long> plabs;
  for (int i = 0; i < nbcperiodic; i++)
    plabs.push_back(GetAny<long>((*periodic[4 * i])(stack))), plabs.push_back(GetAny<long>((*periodic[4 * i + 2])(stack)));
  const bool perextra = nbcperiodic && mpisize > 1;
  KN<long> reqlabP(reqlab.N() + plabs.size());    // + frozen periodic labels
  for (int i = 0; i < reqlab.N(); i++) reqlabP[i] = reqlab[i];
  for (int i = 0; i < (int)plabs.size(); i++) reqlabP[reqlab.N() + i] = plabs[i];
  // metric of the input mesh to gather (pass 1)
  const bool needmet0 = nbpass > 1 || mtx || nomeshgeneration || perextra;

  // default hmin, hmax: those of adaptmesh on the global mesh
  // (bounding box extended by 5 % on each side, as in bamg)
  Fem2D::R2 Pmin, Pmax;
  Thh->BoundingBox(Pmin, Pmax);
  Real8 extent = 1.1 * Max(Pmax.x - Pmin.x, Pmax.y - Pmin.y);
  Real8 hmax = 0.3 * extent;
  Real8 hmin = 2.0 * extent / MaxICoor;
  hmin = Max(hmin, arg(0, stack, hmin));
  hmax = Min(hmax, arg(1, stack, hmax));
  if (iso) anisomax = 1;

  int ksol = 0;
  for (int i = 0; i < nbsol; i++) ksol += typesol[i] + 1;

  if (verbosity > 2 && mpirank == 0) {
    cout << endl << " \t\t ## adaptmeshddm : nbsol= " << nbsol << ", nbsx = " << nbsx << ", err = " << err;
    cout << ", hmin = " << hmin << ", hmax = " << hmax << endl;
    cout << " \t\t    ratio  = " << raison << ", nbsmooth = " << nbsmooth << ", omega = " << omega
         << ", iso = " << iso << endl;
    cout << " \t\t    AbsError =" << AbsError << ", CutOff = " << CutOff << ", nbjacobi = " << nbjacobi << endl;
    cout << " \t\t    maxsubdiv = " << maxsubdiv << " splitpbedge = " << SplitEdgeWith2Boundary << endl;
    cout << " \t\t    anisomax = " << anisomax << ", rescaling = " << rescaling << ", power = " << powerM
         << ", KeepBackvertices = " << KeepBackVertices << " IsMetric = " << givenmetric << endl;
    cout << " \t\t    mpisize = " << mpisize << ", nbpass = " << nbpass << ", nblayer = " << nblayer
         << ", label interface = " << labi << endl
         << endl;
  }

  MeshPoint *mp(Fem2D::MeshPointStack(stack)), mps = *mp;
  const long verb0 = verbosity;
  const Mesh *cur = Thh;
  long lwarn = 0;
  vector<char> ifacev;    // vertices of cur on the interfaces of the previous pass
  // metric computed in pass 1 at the vertices of the input mesh: the next
  // passes interpolate it (as bamg with its background mesh), instead of
  // computing again a Hessian on an intermediate mesh already finer
  vector<double> gmet0;
  if (nbpass > 1 || perextra) const_cast<Mesh *>(Thh)->MakeQuadTree();
  const int npasses = nbpass + (perextra ? 1 : 0);

  for (int pass = 0; pass < npasses; ++pass) {
    const Mesh &Th(*cur);
    const bool ppass = perextra && pass == nbpass;    // pass of the periodic boundaries
    const KN<long> &rq = (perextra && !ppass) ? reqlabP : reqlab;
    double tm[6];    // timings of the phases (verbosity > 1)
    tm[0] = MPI_Wtime();
    vector<int> part;
    // vertices touching an adapted triangle (to glue the frozen triangles)
    vector<char> vact(Th.nv, 1);
    int nact = Th.nt;
    if (pass == 0)
      Partition(Th, mpisize, 0., part);
    else if (ppass) {
      // band of nblayer layers around the periodic boundaries, on process 0
      vector<char> act(Th.nt, 0);
      vact.assign(Th.nv, 0);
      for (int i = 0; i < Th.neb; i++)
        if (std::find(plabs.begin(), plabs.end(), (long)Th.bedges[i].lab) != plabs.end())
          vact[Th(Th.bedges[i][0])] = vact[Th(Th.bedges[i][1])] = 1;
      for (int l = 0; l <= nblayer; l++) {
        for (int k = 0; k < Th.nt; k++)
          if (vact[Th(k, 0)] || vact[Th(k, 1)] || vact[Th(k, 2)]) act[k] = 1;
        for (int k = 0; k < Th.nt; k++)
          if (act[k]) vact[Th(k, 0)] = vact[Th(k, 1)] = vact[Th(k, 2)] = 1;
      }
      nact = 0;
      part.assign(Th.nt, -1);
      for (int k = 0; k < Th.nt; k++)
        if (act[k]) part[k] = 0, nact++;
      if (nact == 0) break;
    } else {
      // next passes: only a band of nblayer layers of triangles
      // around the previous interfaces is adapted, the rest is frozen
      vector<char> act(Th.nt, 0);
      vact = ifacev;
      for (int l = 0; l <= nblayer; l++) {
        for (int k = 0; k < Th.nt; k++)
          if (vact[Th(k, 0)] || vact[Th(k, 1)] || vact[Th(k, 2)]) act[k] = 1;
        for (int k = 0; k < Th.nt; k++)
          if (act[k]) vact[Th(k, 0)] = vact[Th(k, 1)] = vact[Th(k, 2)] = 1;
      }
      nact = 0;
      for (int k = 0; k < Th.nt; k++) nact += act[k];
      if (nact == 0) {    // no interface (a single process)
        if (perextra) {
          pass = nbpass - 1;    // -> pass of the periodic boundaries
          continue;
        }
        break;
      }
      if (pass == 1)
        Partition(Th, mpisize, bamg::Pi / 4, part, &act);
      else
        PartitionComponents(Th, mpisize, act, part);
    }

    // ---- local submesh. The vertices keep the global order and the boundary
    // edges the order of Th.bedges (bamg depends on the numbering: on one
    // process we get exactly adaptmesh).
    vector<int> g2l(Th.nv, -1), l2g;
    int ntl = 0;
    for (int k = 0; k < Th.nt; k++)
      if (part[k] == mpirank) {
        ntl++;
        for (int j = 0; j < 3; j++) g2l[Th(k, j)] = 1;
      }
    for (int iv = 0; iv < Th.nv; iv++)
      if (g2l[iv] > 0) g2l[iv] = l2g.size(), l2g.push_back(iv);
    // boundary edges of the submesh: boundary of the domain and internal edges of
    // the user, then interfaces (label labi). For an interface edge
    // we keep the original label (-1 if none) and whether this process keeps it.
    typedef std::pair<double, double> XY;
    typedef std::pair<XY, XY> Seg;
    std::map<Seg, std::pair<int, int> > ifaceorig;
    vector<int> be, belab;
    for (int i = 0; i < Th.neb; i++) {
      int e, k = Th.BoundaryElement(i, e);
      int ee = e, kk = Th.ElementAdj(k, ee);
      if (kk < 0) kk = k;
      if (part[k] == mpirank && part[kk] == mpirank)
        be.push_back(g2l[Th(Th.bedges[i][0])]), be.push_back(g2l[Th(Th.bedges[i][1])]),
          belab.push_back(Th.bedges[i].lab);
    }
    for (int k = 0; k < Th.nt; k++)
      if (part[k] == mpirank)
        for (int e = 0; e < 3; e++) {
          int ee = e, kk = Th.ElementAdj(k, ee);
          if (kk < 0 || kk == k || part[kk] == mpirank) continue;
          int i0 = Th(k, (e + 1) % 3), i1 = Th(k, (e + 2) % 3);
          Fem2D::BoundaryEdge *pbe = Th.TheBoundaryEdge(i0, i1);
          XY A(Th(i0).x, Th(i0).y), B(Th(i1).x, Th(i1).y);
          // second: bit 0 = this process keeps the edge, bit 1 = the other side is adapted
          ifaceorig[Seg(min(A, B), max(A, B))] =
            make_pair(pbe ? (int)pbe->lab : -1, (int)(part[kk] < 0 || mpirank < part[kk]) | (part[kk] >= 0 ? 2 : 0));
          be.push_back(g2l[i0]), be.push_back(g2l[i1]), belab.push_back(labi);
        }

    tm[1] = MPI_Wtime();
    // ---- phase 1: bamg conversion and values of the solutions at the vertices
    Mesh *loc = 0, *gloc = 0;
    Triangles *oTh = 0, *gTh = 0;
    double *lessol = 0;
    int nvl = l2g.size();
    // pass 1: the metric is computed on the subdomain extended by nghost
    // layers (gTh, vertices gl2g): the own vertices then have the same
    // neighbourhood as in sequential, hence the same Hessian as adaptmesh; the
    // 20 layers also cover the gradation (SmoothMetric), which goes further
    const int nghost = 20 + nbjacobi;
    vector<int> gl2g;
    // per solution: min, max (of the norm for a vector), |.|max on the
    // own vertices (-> global values) and on the extended domain (s*g)
    vector<double> smin(nbsol, 1e300), smax(nbsol, -1e300), sabs(nbsol, 0.);
    vector<double> sming(nbsol, 1e300), smaxg(nbsol, -1e300), sabsg(nbsol, 0.);
    int lerr = 0;
    string msg;
    if (ntl) try {
        int nbel = belab.size();
        Fem2D::Vertex *vl = new Fem2D::Vertex[nvl];
        Fem2D::Triangle *tl = new Fem2D::Triangle[ntl];
        Fem2D::BoundaryEdge *bl = new Fem2D::BoundaryEdge[nbel];
        for (int i = 0; i < nvl; i++) {
          vl[i].x = Th(l2g[i]).x;
          vl[i].y = Th(l2g[i]).y;
          vl[i].lab = Th(l2g[i]).lab;
        }
        for (int k = 0, kl = 0; k < Th.nt; k++)
          if (part[k] == mpirank) tl[kl++].set(vl, g2l[Th(k, 0)], g2l[Th(k, 1)], g2l[Th(k, 2)], Th[k].lab);
        for (int i = 0; i < nbel; i++) bl[i].set(vl, be[2 * i], be[2 * i + 1], belab[i]);
        if (mpirank) verbosity = 0;    // only process 0 talks
        loc = new Mesh(nvl, ntl, nbel, vl, tl, bl);
        if (nbcperiodic && (mpisize == 1 || ppass)) {    // equivalent periodic edges
          KN<int> ndfv(loc->nv), ndfe(loc->neb);
          for (int i = 0; i < ndfv.N(); ++i) ndfv[i] = i;
          int nbdfv = 0, nbdfe = 0;
          BuildPeriodic2(nbcperiodic, periodic, *loc, stack, nbdfv, ndfv, nbdfe, ndfe);
          *mp = mps;
          oTh = msh2bamgDDM(*loc, cutoffradian, (long *)rq, rq.N(), labi, &Th, &l2g, nbdfe, (int *)ndfv, (int *)ndfe);
        } else
          oTh = msh2bamgDDM(*loc, cutoffradian, (long *)rq, rq.N(), labi, &Th, &l2g);
        oTh->ReMakeTriangleContainingTheVertex();
        ffassert(oTh->nbv == nvl);

        if (pass == 0) {
          vector<char> in(Th.nt, 0), vin(Th.nv, 0);
          for (int k = 0; k < Th.nt; k++) in[k] = part[k] == mpirank;
          for (int l = 0; l < nghost; l++) {
            for (int k = 0; k < Th.nt; k++)
              if (in[k]) vin[Th(k, 0)] = vin[Th(k, 1)] = vin[Th(k, 2)] = 1;
            for (int k = 0; k < Th.nt; k++)
              if (vin[Th(k, 0)] || vin[Th(k, 1)] || vin[Th(k, 2)]) in[k] = 1;
          }
          int ntg = 0;
          for (int k = 0; k < Th.nt; k++) ntg += in[k];
          if (ntg == ntl)    // a single process: no layer added
            gTh = oTh, gl2g = l2g;
          else {
            gloc = SubMesh(Th, in, labi, gl2g);
            gTh = msh2bamgDDM(*gloc, cutoffradian, (long *)rq, rq.N(), labi, &Th, &gl2g);
            gTh->ReMakeTriangleContainingTheVertex();
            ffassert(gTh->nbv == (int)gl2g.size());
          }
          // values of the solutions at the vertices of gTh (numbers of msh2bamg);
          // evaluation on the current global mesh, as adaptmesh
          int nvg = gl2g.size();
          vector<int> gg2l(Th.nv, -1);
          for (int i = 0; i < nvg; i++) gg2l[gl2g[i]] = i;
          lessol = new double[nvg * ksol];
          vector<int> done(nvg, 0);
          for (int k = 0; k < Th.nt; k++)
            if (in[k])
              for (int jt = 0; jt < 3; jt++) {
                int iv = gg2l[Th(k, jt)];
                if (!done[iv]) {
                  done[iv] = 1;
                  mp->setP(&Th, k, jt);
                  double *ss = lessol + ksol * iv;
                  for (int j = 0; j < ksol; j++) *ss++ = GetAny<double>((*sol[j])(stack));
                }
              }
          *mp = mps;
          for (int i = 0, k0 = 0; i < nbsol; k0 += typesol[i] + 1, i++)
            for (int iv = 0; iv < nvg; iv++) {
              double *s = lessol + ksol * iv + k0, v = s[0];
              if (typesol[i]) {
                v = 0;
                for (int j = 0; j <= typesol[i]; j++) v += s[j] * s[j];
                v = sqrt(v);
              }
              sming[i] = Min(sming[i], v), smaxg[i] = Max(smaxg[i], v), sabsg[i] = Max(sabsg[i], Abs(v));
              if (g2l[gl2g[iv]] >= 0)
                smin[i] = Min(smin[i], v), smax[i] = Max(smax[i], v), sabs[i] = Max(sabs[i], Abs(v));
            }
        }
      } catch (std::exception &e) {
        lerr = 1, msg = e.what();
      } catch (...) {
        lerr = 1, msg = "unknown error";
      }
    verbosity = verb0;
    *mp = mps;
    CheckErrors(comm, mpisize, lerr, msg);

    // global min/max of the solutions (normalization of the metric)
    vector<double> gmin(smin), gmax(smax), gabs(sabs);
    if (mpisize > 1 && nbsol) {
      MPI_Allreduce(smin.data(), gmin.data(), nbsol, MPI_DOUBLE, MPI_MIN, comm);
      MPI_Allreduce(smax.data(), gmax.data(), nbsol, MPI_DOUBLE, MPI_MAX, comm);
      MPI_Allreduce(sabs.data(), gabs.data(), nbsol, MPI_DOUBLE, MPI_MAX, comm);
    }

    tm[2] = MPI_Wtime();
    // ---- phase 2: metric, adapted mesh of the subdomain
    Piece mine;
    double lmass = 0;
    if (ntl) try {
        if (mpirank) verbosity = 0;
        Triangles &BTh(*oTh);
        if (pass > 0) {    // metric of pass 1 interpolated in the input mesh
          for (int iv = 0; iv < BTh.nbv; iv++) {
            Fem2D::R2 Pv(BTh[iv].r.x, BTh[iv].r.y), Phat;
            bool outside;
            const Fem2D::Triangle *K = Thh->Find(Pv, Phat, outside);
            int k = Thh->number(K);
            Real8 l[3] = {1 - Phat.x - Phat.y, Phat.x, Phat.y};
            MetricAnIso M[3];
            for (int j = 0; j < 3; j++) {
              const double *m = &gmet0[3 * (*Thh)(k, j)];
              M[j] = MetricAnIso(m[0], m[1], m[2]);
            }
            BTh[iv].m = MetricAnIso(l, M[0], M[1], M[2]);
          }
          BTh.SmoothMetric(raison);    // gradation across the old interfaces
        } else {
          Triangles &GTh(*gTh);    // extended domain
          int nvg = gl2g.size();
          Metric Mhmax(hmax);
          for (int iv = 0; iv < GTh.nbv; iv++) GTh[iv].m = Mhmax;
          if (mtx)
            for (int iv = 0; iv < GTh.nbv; iv++) {
              int g = gl2g[iv];
              GTh[iv].m.IntersectWith(MetricAnIso((*mm11)[g], (*mm12)[g], (*mm22)[g]));
            }
          if (givenmetric) {
            if (ksol == 1) {
              for (int iv = 0; iv < GTh.nbv; iv++) GTh[iv].m.IntersectWith(Metric(lessol[iv]));
            } else if (ksol == 3) {
              for (int iv = 0, k = 0; iv < GTh.nbv; iv++, k += 3) {
                Metric MM(lessol[k], lessol[k + 1], lessol[k + 2]);
                MatVVP2x2 vp(MM);
                vp.Abs();
                GTh[iv].m.IntersectWith(vp);
              }
            } else
              ExecError("adaptmeshddm : IsMetric and ksol != 1 or 3");
          } else {
            // IntersectConsMetric of bamg, one solution at a time.
            // In absolute error with rescaling, bamg divides the Hessian by
            // the local range dl = max - min of the solution on the subdomain:
            // we pass coef = sqrt(err * dg / dl) to get the division by
            // the global range dg, as adaptmesh (the solution is not changed).
            // In relative error, cutoff is relative to the global max.
            for (int i = 0, k0 = 0; i < nbsol; k0 += typesol[i] + 1, i++) {
              int nf = typesol[i] + 1;
              double dl = smaxg[i] - sming[i], dg = gmax[i] - gmin[i];
              double coef = sqrt(err), cut = 0;
              if (AbsError) {
                if (dl <= 1e-10 * Max(sabsg[i], 1e-20)) continue;    // locally constant
                if (rescaling) coef = sqrt(err * dg / dl);
              } else {
                if (sabsg[i] <= 0) continue;
                cut = CutOff * gabs[i] / sabsg[i];
              }
              vector<double> s1(nvg * nf);
              for (int iv = 0; iv < nvg; iv++)
                for (int j = 0; j < nf; j++) s1[iv * nf + j] = lessol[iv * ksol + k0 + j];
              GTh.IntersectConsMetric(s1.data(), 1, typesol + i, hmin, hmax, coef, anisomax, cut, nbjacobi,
                                      rescaling, powerM, 0);
            }
          }
          // all the rest of adaptmesh on the extended domain, then copy
          GTh.IntersectGeomMetric(errg, iso);
          GTh.SmoothMetric(raison);
          GTh.MaxSubDivision(maxsubdiv);
          GTh.BoundAnisotropy(anisomax);
          if (gTh != oTh) {    // metric of the own vertices
            vector<int> gg2l(Th.nv, -1);
            for (int i = 0; i < nvg; i++) gg2l[gl2g[i]] = i;
            for (int iv = 0; iv < BTh.nbv; iv++) BTh[iv].m = GTh[gg2l[l2g[iv]]].m;
          }
          if (needmet0)
            for (int iv = 0; iv < BTh.nbv; iv++) {
              const MetricAnIso &m = BTh[iv].m;
              mine.bidx.push_back(l2g[iv]);
              mine.bmet.push_back(m.a11), mine.bmet.push_back(m.a21), mine.bmet.push_back(m.a22);
            }
        }
        // number of vertices predicted by the metric: integral of sqrt(det M)
        for (int k = 0; k < loc->nt; k++) {
          double d = 0;
          for (int j = 0; j < 3; j++) {
            const MetricAnIso &m = BTh[(*loc)(k, j)].m;
            d += sqrt(Max(m.a11 * m.a22 - m.a21 * m.a21, 0.)) / 3;
          }
          lmass += (*loc)[k].area * d;
        }
      } catch (std::exception &e) {
        lerr = 1, msg = e.what();
      } catch (...) {
        lerr = 1, msg = "unknown error";
      }
    verbosity = verb0;
    CheckErrors(comm, mpisize, lerr, msg);

    // metric of the input mesh (pass 1): metric= on output, next passes
    if (pass == 0 && needmet0) {
      vector<int> abidx, ci0, di0;
      vector<double> abmet;
      AllGather(comm, mpisize, mine.bidx, abidx, ci0, di0, MPI_INT);
      AllGather(comm, mpisize, mine.bmet, abmet, ci0, di0, MPI_DOUBLE);
      gmet0.assign(3 * Thh->nv, 0.);
      vector<char> seen(Thh->nv, 0);
      for (size_t i = 0; i < abidx.size(); i++)
        if (!seen[abidx[i]]) {    // interface vertex: metric of the first process
          seen[abidx[i]] = 1;
          for (int j = 0; j < 3; j++) gmet0[3 * abidx[i] + j] = abmet[3 * i + j];
        }
      if (mtx)
        for (int i = 0; i < Thh->nv; i++)
          (*mm11)[i] = gmet0[3 * i], (*mm12)[i] = gmet0[3 * i + 1], (*mm22)[i] = gmet0[3 * i + 2];
      if (nomeshgeneration) {    // metric only, as adaptmesh
        delete[] lessol;
        if (gTh != oTh) delete gTh;
        delete oTh;
        delete loc;
        delete gloc;
        return SetAny<pmesh>(Thh);
      }
    }

    // nbvx limits the total number of vertices: the budget (nbvx - frozen vertices)
    // is shared in proportion to the number of vertices predicted by the metric, with
    // a floor per process = vertices of the background submesh + 10 (bamg
    // can keep them all, keepbackvertices, and overflows if nbvx is too
    // small); the budget of the processes at the floor is removed from the others
    long nbsxl = nbsx;
    if (mpisize > 1) {
      double lmf[2] = {lmass, ntl ? nvl + 10. : 0.};
      vector<double> amf(2 * mpisize);
      MPI_Allgather(lmf, 2, MPI_DOUBLE, amf.data(), 2, MPI_DOUBLE, comm);
      long nfix = 0;
      for (int iv = 0; iv < Th.nv; iv++) nfix += !vact[iv];
      vector<double> cap(mpisize, 0.);
      vector<char> fixe(mpisize, 0);
      for (int r = 0; r < mpisize; r++) fixe[r] = amf[2 * r + 1] == 0;    // without triangle
      for (bool change = true; change;) {
        change = false;
        double budget = nbsx - nfix, m = 0;
        for (int r = 0; r < mpisize; r++)
          if (fixe[r])
            budget -= amf[2 * r + 1];
          else
            m += amf[2 * r];
        for (int r = 0; r < mpisize; r++)
          if (!fixe[r]) {
            cap[r] = m > 0 ? budget * amf[2 * r] / m : 0;
            if (cap[r] < amf[2 * r + 1]) fixe[r] = 1, change = true;
          }
      }
      nbsxl = fixe[mpirank] ? (long)amf[2 * mpirank + 1] : Max((long)llround(cap[mpirank]), (long)nvl + 10);
    }

    if (ntl) try {
        if (mpirank) verbosity = 0;
        Triangles &BTh(*oTh);
        Triangles *nTh = new Triangles(nbsxl, BTh, KeepBackVertices);    // Adaptation
        if (splitbamg) nTh->SplitElement(1);    // as adaptmesh (otherwise: at the end)
        if (SplitEdgeWith2Boundary) nTh->SplitInternalEdgeWithBorderVertices();
        if (verbosity > 3) nTh->ShowHistogram();
        if (nbsmooth) nTh->SmoothingVertex(nbsmooth, omega);
        if (verbosity > 2 && nbsmooth) nTh->ShowHistogram();
        if (verbosity > 0) nTh->ShowRegulaty();
        lwarn += nTh->warning;
        const Mesh *a = bamg2msh(nTh, true);
        delete nTh;

        // flattening of the adapted submesh
        int nv = a->nv;
        mine.xy.resize(2 * nv);
        mine.vlab.resize(nv);
        mine.iface.assign(nv, 0);
        for (int i = 0; i < nv; i++) {
          mine.xy[2 * i] = (*a)(i).x;
          mine.xy[2 * i + 1] = (*a)(i).y;
          mine.vlab[i] = (*a)(i).lab;
        }
        for (int k = 0; k < a->nt; k++) {
          for (int j = 0; j < 3; j++) mine.tri.push_back((*a)(k, j));
          mine.tlab.push_back((*a)[k].lab);
        }
        int nmiss = 0;
        for (int i = 0; i < a->neb; i++) {
          int i0 = (*a)(a->bedges[i][0]), i1 = (*a)(a->bedges[i][1]), lab = a->bedges[i].lab;
          if (lab == labi) {
            XY A((*a)(i0).x, (*a)(i0).y), B((*a)(i1).x, (*a)(i1).y);
            auto it = ifaceorig.find(Seg(min(A, B), max(A, B)));
            if (it == ifaceorig.end()) {
              nmiss++;
              continue;
            }
            // iface: 1 = interface with the frozen zone, 2 = between two adapted zones
            int f = (it->second.second & 2) ? 2 : 1;
            mine.iface[i0] = max(mine.iface[i0], f), mine.iface[i1] = max(mine.iface[i1], f);
            if (it->second.first < 0 || !(it->second.second & 1)) continue;
            lab = it->second.first;    // internal edge of the user on the interface
          }
          mine.bed.push_back(i0), mine.bed.push_back(i1), mine.blab.push_back(lab);
        }
        delete a;
        if (nmiss) ExecError("adaptmeshddm : an interface edge was modified by bamg");
      } catch (std::exception &e) {
        lerr = 1, msg = e.what();
      } catch (...) {
        lerr = 1, msg = "unknown error";
      }
    verbosity = verb0;
    delete[] lessol;
    if (gTh != oTh) delete gTh;
    delete oTh;
    delete loc;
    delete gloc;
    CheckErrors(comm, mpisize, lerr, msg);

    tm[3] = MPI_Wtime();
    // ---- phase 3: gathering and gluing by the interface vertices
    vector<int> nums(3), anums;
    nums[0] = mine.vlab.size(), nums[1] = mine.tlab.size(), nums[2] = mine.blab.size();
    vector<int> cnt, dsp, ci, di;
    AllGather(comm, mpisize, nums, anums, cnt, dsp, MPI_INT);
    vector<double> axy;
    vector<int> avlab, aiface, atri, atlab, abed, ablab;
    AllGather(comm, mpisize, mine.xy, axy, cnt, dsp, MPI_DOUBLE);
    AllGather(comm, mpisize, mine.vlab, avlab, ci, di, MPI_INT);
    AllGather(comm, mpisize, mine.iface, aiface, ci, di, MPI_INT);
    AllGather(comm, mpisize, mine.tri, atri, ci, di, MPI_INT);
    AllGather(comm, mpisize, mine.tlab, atlab, ci, di, MPI_INT);
    AllGather(comm, mpisize, mine.bed, abed, ci, di, MPI_INT);
    AllGather(comm, mpisize, mine.blab, ablab, ci, di, MPI_INT);

    tm[4] = MPI_Wtime();
    PointHash ph(1e-10 * extent);
    vector<Fem2D::R2> P;
    vector<int> vlab;
    vector<int> num;    // global number of the vertex i of the process r
    int ov = 0, ot = 0, ob = 0;
    vector<int> tri, tlab, bed, blab;
    int nmerge = 0;
    // frozen triangles: taken from cur by each process, without communication
    if (nact < Th.nt) {
      vector<int> fnum(Th.nv, -1);
      for (int k = 0; k < Th.nt; k++)
        if (part[k] < 0) {
          for (int j = 0; j < 3; j++) {
            int iv = Th(k, j);
            if (fnum[iv] < 0) {
              Fem2D::R2 Q(Th(iv).x, Th(iv).y);
              int g = P.size();
              if (vact[iv])
                ph.add(Q);    // vertex on the boundary of the adapted zone
              else
                ph.pts.push_back(Q);
              P.push_back(Q), vlab.push_back(Th(iv).lab);
              fnum[iv] = g;
            }
            tri.push_back(fnum[iv]);
          }
          tlab.push_back(Th[k].lab);
        }
      for (int i = 0; i < Th.neb; i++) {
        int e, k = Th.BoundaryElement(i, e);
        int ee = e, kk = Th.ElementAdj(k, ee);
        if (kk < 0) kk = k;
        if (part[k] < 0 && part[kk] < 0)
          bed.push_back(fnum[Th(Th.bedges[i][0])]), bed.push_back(fnum[Th(Th.bedges[i][1])]),
            blab.push_back(Th.bedges[i].lab);
      }
    }
    vector<char> nifacev;
    for (int r = 0; r < mpisize; r++) {
      int nv = anums[3 * r], nt = anums[3 * r + 1], nbe = anums[3 * r + 2];
      num.resize(nv);
      for (int i = 0; i < nv; i++) {
        Fem2D::R2 Q(axy[2 * (ov + i)], axy[2 * (ov + i) + 1]);
        int lab = avlab[ov + i], g = -1;
        if (aiface[ov + i]) {
          g = ph.find(Q);
          if (g >= 0) {
            nmerge++;
            if (vlab[g] == labi) vlab[g] = lab;
          } else {
            g = ph.add(Q);
            ffassert(g == (int)P.size());
          }
        } else {
          g = P.size();
          ph.pts.push_back(Q);    // keeps the numbering of ph = that of P
        }
        if (g == (int)P.size()) P.push_back(Q), vlab.push_back(lab);
        num[i] = g;
        if (aiface[ov + i] == 2) {    // the next pass adapts again around the cuts
          if ((int)nifacev.size() <= g) nifacev.resize(g + 1, 0);
          nifacev[g] = 1;
        }
      }
      for (int k = 0; k < nt; k++) {
        for (int j = 0; j < 3; j++) tri.push_back(num[atri[3 * (ot + k) + j]]);
        tlab.push_back(atlab[ot + k]);
      }
      for (int i = 0; i < nbe; i++) {
        bed.push_back(num[abed[2 * (ob + i)]]), bed.push_back(num[abed[2 * (ob + i) + 1]]);
        blab.push_back(ablab[ob + i]);
      }
      ov += nv, ot += nt, ob += nbe;
    }
    int nv = P.size(), nt = tlab.size(), nbe = blab.size();
    Fem2D::Vertex *v = new Fem2D::Vertex[nv];
    Fem2D::Triangle *t = new Fem2D::Triangle[nt];
    Fem2D::BoundaryEdge *b = new Fem2D::BoundaryEdge[nbe];
    for (int i = 0; i < nv; i++) {
      v[i].x = P[i].x;
      v[i].y = P[i].y;
      v[i].lab = vlab[i] == labi ? 0 : vlab[i];
    }
    for (int k = 0; k < nt; k++) t[k].set(v, tri[3 * k], tri[3 * k + 1], tri[3 * k + 2], tlab[k]);
    for (int i = 0; i < nbe; i++) b[i].set(v, bed[2 * i], bed[2 * i + 1], blab[i]);
    if (mpirank) verbosity = 0;
    Mesh *g = new Mesh(nv, nt, nbe, v, t, b);
    verbosity = verb0;
    tm[5] = MPI_Wtime();
    nifacev.resize(nv, 0);
    ifacev.swap(nifacev);
    if (verbosity > 1 && mpirank == 0)
      cout << "  -- adaptmeshddm pass " << pass << " : " << nact << " / " << Th.nt << " triangles adapted -> "
           << nt << " triangles, " << nv << " vertices, " << nmerge << " interface vertices merged" << endl
           << "     time: partition " << tm[1] - tm[0] << " s, metric " << tm[2] - tm[1] << " s, mesh "
           << tm[3] - tm[2] << " s, gather " << tm[4] - tm[3] << " s, merge " << tm[5] - tm[4] << " s" << endl;
    if (cur != Thh) delete cur;
    cur = g;
  }

  Mesh *res = const_cast<Mesh *>(cur);
  if (split && !splitbamg) {    // split of each triangle into 4, on the global mesh
    KN<int> s(res->nt);
    s = 2;
    Mesh *r2 = new Mesh(*res, (int *)s, false, 0);
    if (res != Thh) delete res;
    res = r2;
  }
  if (res == Thh) return SetAny<pmesh>(Thh);
  double tr = MPI_Wtime();
  if (mpisize > 1) res->renum();
  res->MakeQuadTree();
  if (verbosity > 1 && mpirank == 0) cout << "     time: renum + quadtree " << MPI_Wtime() - tr << " s" << endl;
  long gwarn = lwarn;
  if (mpisize > 1) MPI_Allreduce(&lwarn, &gwarn, 1, MPI_LONG, MPI_SUM, comm);
  warning = gwarn;
  Add2StackOfPtr2FreeRC(stack, res);
  return SetAny<pmesh>(res);
}

// =====================================================================
// Distributed mode (as parmmg3d with nodeCommunicators): owned= given.
// Input: LOCAL mesh with overlap (MatCreate / DmeshCreate) and
//   owned = P0 array (nonzero = triangle owned by this process, PartitionCreate).
//   or owned = P1 array (1 = vertex owned by this process, A.D of a P1): the triangle owned by the owner of its
//   vertex of smallest coordinates (x, then y), checked: the owned areas cover the domain once.
// Output: adapted local mesh WITHOUT overlap, interface edges with
//   label -111111, to pass to DmeshReconstruct. There is never a global mesh.
//   pass 1: each process remeshes its own triangles (interfaces
//             frozen), metric computed on the whole local mesh (overlap
//             included);
//   pass 2: band around the interfaces, cut by bisection rotated by pi/4,
//             triangles sent to the process which remeshes it (MPI_Alltoallv), the
//             metric is carried with the vertices;
//   pass 3: band around the cuts of pass 2, connected components (even
//             spanning several processes) given entirely to one process.
// =====================================================================

// mesh piece of a process (+ metric at the vertices)
struct DPiece {
  vector<double> xy, met;    // 2 and 3 per vertex
  vector<int> vlab, tri, tlab;
  vector<int> bed, blab;    // edges of the user (boundary of the domain, internal)
  int nv() const { return (int)vlab.size(); }
  int nt() const { return (int)tlab.size(); }
  int addv(double x, double y, int lab, const double *m) {
    xy.push_back(x), xy.push_back(y), vlab.push_back(lab);
    met.push_back(m[0]), met.push_back(m[1]), met.push_back(m[2]);
    return nv() - 1;
  }
};
typedef std::pair<int, int> EKey;
static inline EKey Ek(int a, int b) { return a < b ? EKey(a, b) : EKey(b, a); }
typedef std::pair<double, double> DXY;
typedef std::pair<DXY, DXY> DSeg;
static inline DSeg Sg(double x0, double y0, double x1, double y1) {
  DXY A(x0, y0), B(x1, y1);
  return A < B ? DSeg(A, B) : DSeg(B, A);
}

// FreeFEM Mesh of a piece. Boundary edges: those of the user, except the
// internal edges (label in intlabs) on the boundary of the piece, which get labb (frozen)
// and are recorded in keep to recover their label; the other boundary edges
// get labb.
static Mesh *PieceMesh(const DPiece &P, long labb, const std::set<long> &intlabs, std::map<DSeg, int> *keep) {
  std::map<EKey, int> cnt;
  std::map<EKey, int> first;    // edge -> its first vertex in the counterclockwise order of its triangle
  for (int k = 0; k < P.nt(); k++)
    for (int e = 0; e < 3; e++) {
      int a = P.tri[3 * k + (e + 1) % 3], b = P.tri[3 * k + (e + 2) % 3];
      cnt[Ek(a, b)]++;
      first[Ek(a, b)] = a;
    }
  std::set<EKey> ub;
  vector<int> be, belab;
  for (int i = 0; i < (int)P.blab.size(); i++) {
    int a = P.bed[2 * i], b = P.bed[2 * i + 1];
    EKey k = Ek(a, b);
    if (!ub.insert(k).second) continue;
    // boundary of the piece: the domain on the left (the orientation is lost by Migrate, which stores the edges by
    // sorted vertex numbers; the equivalent periodic edges of bamg need consistent orientations along a side)
    if (cnt[k] == 1 && first[k] != a) std::swap(a, b);
    int lab = P.blab[i];
    if (cnt[k] == 1 && intlabs.count(lab)) {
      if (keep) (*keep)[Sg(P.xy[2 * a], P.xy[2 * a + 1], P.xy[2 * b], P.xy[2 * b + 1])] = lab;
      lab = labb;
    }
    be.push_back(a), be.push_back(b), belab.push_back(lab);
  }
  for (int k = 0; k < P.nt(); k++)
    for (int e = 0; e < 3; e++) {
      int a = P.tri[3 * k + (e + 1) % 3], b = P.tri[3 * k + (e + 2) % 3];
      if (cnt[Ek(a, b)] == 1 && !ub.count(Ek(a, b))) be.push_back(a), be.push_back(b), belab.push_back(labb);
    }
  int nv = P.nv(), nt = P.nt(), nbe = belab.size();
  Fem2D::Vertex *v = new Fem2D::Vertex[nv];
  Fem2D::Triangle *t = new Fem2D::Triangle[nt];
  Fem2D::BoundaryEdge *b = new Fem2D::BoundaryEdge[nbe];
  for (int i = 0; i < nv; i++) v[i].x = P.xy[2 * i], v[i].y = P.xy[2 * i + 1], v[i].lab = P.vlab[i];
  for (int k = 0; k < nt; k++) t[k].set(v, P.tri[3 * k], P.tri[3 * k + 1], P.tri[3 * k + 2], P.tlab[k]);
  for (int i = 0; i < nbe; i++) b[i].set(v, be[2 * i], be[2 * i + 1], belab[i]);
  return new Mesh(nv, nt, nbe, v, t, b);
}

struct GenParams {
  bool kbv, splitpbedge;
  long nbsmooth;
  double omega;
};

// Adapted mesh of a piece: background loc / oTh (same vertex numbers, metric
// already in oTh). Output: piece with the metric interpolated at the new vertices
// in the background; onLabi = vertices on a frozen edge (label labi).
static void GenerateDPiece(Mesh *loc, bamg::Triangles *oTh, long cap, const GenParams &g, long labi,
                           const std::map<DSeg, int> &keep, DPiece &out, vector<char> &onLabi, long &lwarn) {
  using namespace bamg;
  vector<MetricAnIso> m0(oTh->nbv);
  for (int i = 0; i < oTh->nbv; i++) m0[i] = (*oTh)[i].m;
  Triangles *nTh = new Triangles(cap, *oTh, g.kbv);
  if (g.splitpbedge) nTh->SplitInternalEdgeWithBorderVertices();
  if (g.nbsmooth) nTh->SmoothingVertex(g.nbsmooth, g.omega);
  lwarn += nTh->warning;
  const Mesh *a = bamg2msh(nTh, true);
  delete nTh;
  loc->MakeQuadTree();
  out = DPiece();
  for (int i = 0; i < a->nv; i++) {
    Fem2D::R2 P((*a)(i).x, (*a)(i).y), Phat;
    bool outside;
    const Fem2D::Triangle *K = loc->Find(P, Phat, outside);
    int k = loc->number(K);
    Real8 l[3] = {1 - Phat.x - Phat.y, Phat.x, Phat.y};
    MetricAnIso M = MetricAnIso(l, m0[(*loc)(k, 0)], m0[(*loc)(k, 1)], m0[(*loc)(k, 2)]);
    double m[3] = {M.a11, M.a21, M.a22};
    out.addv(P.x, P.y, (*a)(i).lab, m);
  }
  for (int k = 0; k < a->nt; k++) {
    for (int j = 0; j < 3; j++) out.tri.push_back((*a)(k, j));
    out.tlab.push_back((*a)[k].lab);
  }
  onLabi.assign(a->nv, 0);
  for (int i = 0; i < a->neb; i++) {
    int i0 = (*a)(a->bedges[i][0]), i1 = (*a)(a->bedges[i][1]), lab = a->bedges[i].lab;
    if (lab == labi) {
      onLabi[i0] = onLabi[i1] = 1;
      auto it = keep.find(Sg((*a)(i0).x, (*a)(i0).y, (*a)(i1).x, (*a)(i1).y));
      if (it == keep.end()) continue;
      lab = it->second;    // internal edge of the user, frozen
    }
    out.bed.push_back(i0), out.bed.push_back(i1), out.blab.push_back(lab);
  }
  delete a;
  // labels of the vertices: bamg leaves some of them uninitialized (random
  // values, adaptmesh too); here the label of a boundary edge, 0 otherwise
  out.vlab.assign(out.nv(), 0);
  for (int i = 0; i < (int)out.blab.size(); i++)
    for (int j = 0; j < 2; j++)
      if (!out.vlab[out.bed[2 * i + j]]) out.vlab[out.bed[2 * i + j]] = out.blab[i];
}

// Share of nbvx of a process: budget shared in proportion to lmass, floor
// flo (0 = process without triangle), see the global mode.
static long ShareBudget(MPI_Comm comm, int size, int rank, double lmass, double flo, double budget) {
  double lmf[2] = {lmass, flo};
  vector<double> amf(2 * size);
  MPI_Allgather(lmf, 2, MPI_DOUBLE, amf.data(), 2, MPI_DOUBLE, comm);
  vector<double> cap(size, 0.);
  vector<char> fixe(size, 0);
  for (int r = 0; r < size; r++) fixe[r] = amf[2 * r + 1] == 0;
  for (bool change = true; change;) {
    change = false;
    double b = budget, m = 0;
    for (int r = 0; r < size; r++)
      if (fixe[r])
        b -= amf[2 * r + 1];
      else
        m += amf[2 * r];
    for (int r = 0; r < size; r++)
      if (!fixe[r]) {
        cap[r] = m > 0 ? b * amf[2 * r] / m : 0;
        if (cap[r] < amf[2 * r + 1]) fixe[r] = 1, change = true;
      }
  }
  return fixe[rank] ? (long)amf[2 * rank + 1] : std::max((long)llround(cap[rank]), (long)flo);
}

// number of vertices predicted by the metric of a piece (integral of sqrt(det M))
static double PieceMass(const DPiece &P) {
  double s = 0;
  for (int k = 0; k < P.nt(); k++) {
    const double *A = &P.xy[2 * P.tri[3 * k]], *B = &P.xy[2 * P.tri[3 * k + 1]], *C = &P.xy[2 * P.tri[3 * k + 2]];
    double area = 0.5 * fabs((B[0] - A[0]) * (C[1] - A[1]) - (B[1] - A[1]) * (C[0] - A[0])), d = 0;
    for (int j = 0; j < 3; j++) {
      const double *m = &P.met[3 * P.tri[3 * k + j]];
      d += sqrt(std::max(m[0] * m[2] - m[1] * m[1], 0.)) / 3;
    }
    s += area * d;
  }
  return s;
}

// Sends the triangles of P to tgt (>= 0); F = remaining triangles (tgt < 0),
// B = received triangles, glued. seedB = vertices of B on a boundary edge which
// is not against the frozen part (cut between two pieces): seeds of the
// next pass.
static void Migrate(const DPiece &P, const vector<int> &tgt, MPI_Comm comm, int size, double tol, DPiece &F,
                    DPiece &B, std::set<DXY> &seedB) {
  std::map<EKey, std::pair<int, int> > et;    // edge -> 2 triangles
  for (int k = 0; k < P.nt(); k++)
    for (int e = 0; e < 3; e++) {
      auto &p = et.insert(make_pair(Ek(P.tri[3 * k + (e + 1) % 3], P.tri[3 * k + (e + 2) % 3]), make_pair(-1, -1))).first->second;
      (p.first < 0 ? p.first : p.second) = k;
    }
  std::map<EKey, int> ulab;
  for (int i = 0; i < (int)P.blab.size(); i++) ulab[Ek(P.bed[2 * i], P.bed[2 * i + 1])] = P.blab[i];
  // packets: 15 reals and 10 integers per triangle
  vector<vector<double> > sd(size);
  vector<vector<int> > si(size);
  for (int k = 0; k < P.nt(); k++) {
    int t = tgt[k];
    if (t < 0) continue;
    for (int j = 0; j < 3; j++) {
      int v = P.tri[3 * k + j];
      sd[t].push_back(P.xy[2 * v]), sd[t].push_back(P.xy[2 * v + 1]);
      for (int c = 0; c < 3; c++) sd[t].push_back(P.met[3 * v + c]);
      si[t].push_back(P.vlab[v]);
    }
    si[t].push_back(P.tlab[k]);
    for (int e = 0; e < 3; e++) {
      EKey key = Ek(P.tri[3 * k + (e + 1) % 3], P.tri[3 * k + (e + 2) % 3]);
      auto u = ulab.find(key);
      si[t].push_back(u == ulab.end() ? INT_MIN : u->second);
      const auto &p = et[key];
      int nb = p.first == k ? p.second : p.first, flag = 0;
      if (nb >= 0) flag = tgt[nb] < 0 ? 1 : (tgt[nb] != t ? 2 : 3);
      si[t].push_back(flag);
    }
  }
  vector<int> scd(size), sci(size), rcd(size), rci(size), sdd(size + 1, 0), sdi(size + 1, 0), rdd(size + 1, 0),
    rdi(size + 1, 0);
  vector<double> bd;
  vector<int> bi;
  for (int r = 0; r < size; r++) {
    scd[r] = sd[r].size(), sci[r] = si[r].size();
    bd.insert(bd.end(), sd[r].begin(), sd[r].end()), bi.insert(bi.end(), si[r].begin(), si[r].end());
    sdd[r + 1] = sdd[r] + scd[r], sdi[r + 1] = sdi[r] + sci[r];
  }
  MPI_Alltoall(scd.data(), 1, MPI_INT, rcd.data(), 1, MPI_INT, comm);
  MPI_Alltoall(sci.data(), 1, MPI_INT, rci.data(), 1, MPI_INT, comm);
  for (int r = 0; r < size; r++) rdd[r + 1] = rdd[r] + rcd[r], rdi[r + 1] = rdi[r] + rci[r];
  vector<double> rd(rdd[size]);
  vector<int> ri(rdi[size]);
  MPI_Alltoallv(bd.data(), scd.data(), sdd.data(), MPI_DOUBLE, rd.data(), rcd.data(), rdd.data(), MPI_DOUBLE, comm);
  MPI_Alltoallv(bi.data(), sci.data(), sdi.data(), MPI_INT, ri.data(), rci.data(), rdi.data(), MPI_INT, comm);

  // frozen part
  F = DPiece();
  vector<int> fn(P.nv(), -1);
  for (int k = 0; k < P.nt(); k++)
    if (tgt[k] < 0) {
      for (int j = 0; j < 3; j++) {
        int v = P.tri[3 * k + j];
        if (fn[v] < 0) fn[v] = F.addv(P.xy[2 * v], P.xy[2 * v + 1], P.vlab[v], &P.met[3 * v]);
        F.tri.push_back(fn[v]);
      }
      F.tlab.push_back(P.tlab[k]);
    }
  for (int i = 0; i < (int)P.blab.size(); i++) {
    const auto &p = et[Ek(P.bed[2 * i], P.bed[2 * i + 1])];
    bool fz = (p.first >= 0 && tgt[p.first] < 0) || (p.second >= 0 && tgt[p.second] < 0);
    if (fz) F.bed.push_back(fn[P.bed[2 * i]]), F.bed.push_back(fn[P.bed[2 * i + 1]]), F.blab.push_back(P.blab[i]);
  }

  // received piece
  B = DPiece();
  PointHash ph(tol);
  std::map<EKey, std::pair<int, int> > einfo;    // edge -> (user label, flag), counter
  std::map<EKey, int> ecnt;
  int ntr = ri.size() / 10;
  for (int q = 0; q < ntr; q++) {
    const double *d = &rd[15 * q];
    const int *it = &ri[10 * q];
    int vv[3];
    for (int j = 0; j < 3; j++) {
      R2 Q(d[5 * j], d[5 * j + 1]);
      int g = ph.find(Q);
      if (g < 0) {
        g = ph.add(Q);
        B.addv(Q.x, Q.y, it[j], d + 5 * j + 2);
      }
      vv[j] = g;
    }
    for (int j = 0; j < 3; j++) B.tri.push_back(vv[j]);
    B.tlab.push_back(it[3]);
    for (int e = 0; e < 3; e++) {
      EKey key = Ek(vv[(e + 1) % 3], vv[(e + 2) % 3]);
      int lab = it[4 + 2 * e], flag = it[5 + 2 * e];
      if (ecnt[key]++ == 0)
        einfo[key] = make_pair(lab, flag);
      else if (lab != INT_MIN)
        einfo[key].first = lab;
    }
  }
  for (auto &e : ecnt) {
    const auto &inf = einfo[e.first];
    int a = e.first.first, b = e.first.second;
    if (inf.first != INT_MIN) B.bed.push_back(a), B.bed.push_back(b), B.blab.push_back(inf.first);
    if (e.second == 1 && inf.first == INT_MIN && inf.second != 1) {    // cut: seeds
      seedB.insert(DXY(B.xy[2 * a], B.xy[2 * a + 1]));
      seedB.insert(DXY(B.xy[2 * b], B.xy[2 * b + 1]));
    }
  }
}

// Gluing of two pieces of the same process (common vertices by coordinates).
static DPiece MergePieces(const DPiece &A, const DPiece &B, double tol) {
  DPiece P = A;
  PointHash ph(tol);
  for (int i = 0; i < A.nv(); i++) ph.add(R2(A.xy[2 * i], A.xy[2 * i + 1]));
  vector<int> nb(B.nv());
  for (int i = 0; i < B.nv(); i++) {
    R2 Q(B.xy[2 * i], B.xy[2 * i + 1]);
    int g = ph.find(Q);
    if (g < 0) g = ph.add(Q), P.addv(Q.x, Q.y, B.vlab[i], &B.met[3 * i]);
    nb[i] = g;
  }
  for (int k = 0; k < B.nt(); k++) {
    for (int j = 0; j < 3; j++) P.tri.push_back(nb[B.tri[3 * k + j]]);
    P.tlab.push_back(B.tlab[k]);
  }
  std::set<EKey> seen;
  for (int i = 0; i < (int)A.blab.size(); i++) seen.insert(Ek(A.bed[2 * i], A.bed[2 * i + 1]));
  for (int i = 0; i < (int)B.blab.size(); i++) {
    int a = nb[B.bed[2 * i]], b = nb[B.bed[2 * i + 1]];
    if (seen.insert(Ek(a, b)).second) P.bed.push_back(a), P.bed.push_back(b), P.blab.push_back(B.blab[i]);
  }
  return P;
}

// Connected components (through the vertices) of the triangles act, joined between
// processes by the common boundary vertices, given entirely (the largest
// first, to the least loaded process). tgt = -1 outside act.
static void DistributedComponents(const DPiece &P, const vector<char> &act, MPI_Comm comm, int size, int rank,
                                  double tol, vector<int> &tgt) {
  int nt = P.nt();
  vector<vector<int> > vt(P.nv());
  for (int k = 0; k < nt; k++)
    if (act[k])
      for (int j = 0; j < 3; j++) vt[P.tri[3 * k + j]].push_back(k);
  vector<int> comp(nt, -1);
  int nc = 0;
  vector<long> csize;
  for (int k0 = 0; k0 < nt; k0++)
    if (act[k0] && comp[k0] < 0) {
      vector<int> st(1, k0);
      comp[k0] = nc;
      long n = 0;
      while (!st.empty()) {
        int k = st.back();
        st.pop_back();
        n++;
        for (int j = 0; j < 3; j++)
          for (int kk : vt[P.tri[3 * k + j]])
            if (comp[kk] < 0) comp[kk] = nc, st.push_back(kk);
      }
      csize.push_back(n);
      nc++;
    }
  // boundary vertices of the piece touching a component
  std::map<EKey, int> cnt;
  for (int k = 0; k < nt; k++)
    for (int e = 0; e < 3; e++) cnt[Ek(P.tri[3 * k + (e + 1) % 3], P.tri[3 * k + (e + 2) % 3])]++;
  vector<char> bv(P.nv(), 0);
  for (auto &c : cnt)
    if (c.second == 1) bv[c.first.first] = bv[c.first.second] = 1;
  vector<double> pts;
  vector<int> pc;
  for (int v = 0; v < P.nv(); v++)
    if (bv[v] && !vt[v].empty()) pts.push_back(P.xy[2 * v]), pts.push_back(P.xy[2 * v + 1]), pc.push_back(comp[vt[v][0]]);
  vector<int> ncs(size);
  MPI_Allgather(&nc, 1, MPI_INT, ncs.data(), 1, MPI_INT, comm);
  vector<int> off(size + 1, 0);
  for (int r = 0; r < size; r++) off[r + 1] = off[r] + ncs[r];
  for (int &c : pc) c += off[rank];
  vector<double> apts;
  vector<int> apc, cnt1, dsp1, cnt2, dsp2;
  AllGather(comm, size, pts, apts, cnt1, dsp1, MPI_DOUBLE);
  AllGather(comm, size, pc, apc, cnt2, dsp2, MPI_INT);
  vector<long> acs;
  {
    vector<long> lcs(csize), tmp;
    vector<int> c3, d3;
    AllGather(comm, size, lcs, acs, c3, d3, MPI_LONG);
  }
  int NC = off[size];
  vector<int> uf(NC);
  for (int i = 0; i < NC; i++) uf[i] = i;
  std::function<int(int)> root = [&](int i) { return uf[i] == i ? i : uf[i] = root(uf[i]); };
  PointHash ph(tol);
  vector<int> pcomp;
  for (int i = 0; i < (int)apc.size(); i++) {
    R2 Q(apts[2 * i], apts[2 * i + 1]);
    int g = ph.find(Q);
    if (g < 0)
      ph.add(Q), pcomp.push_back(apc[i]);
    else {
      int a = root(pcomp[g]), b = root(apc[i]);
      if (a != b) uf[std::max(a, b)] = std::min(a, b);
    }
  }
  vector<long> rs(NC, 0);
  for (int i = 0; i < NC; i++) rs[root(i)] += acs[i];
  vector<int> order;
  for (int i = 0; i < NC; i++)
    if (root(i) == i) order.push_back(i);
  std::stable_sort(order.begin(), order.end(), [&rs](int a, int b) { return rs[a] > rs[b]; });
  vector<long> load(size, 0);
  vector<int> assign(NC, 0);
  for (int c : order) {
    int r = std::min_element(load.begin(), load.end()) - load.begin();
    load[r] += rs[c];
    assign[c] = r;
  }
  tgt.assign(nt, -1);
  for (int k = 0; k < nt; k++)
    if (act[k]) tgt[k] = assign[root(comp[k] + off[rank])];
}

// Band of nlayer layers of triangles (through the vertices) around the boundary edges of P whose label is in labs
// (the periodic boundaries). The band is the same as on the global mesh: after each layer, the active vertices are
// shared between the processes by their coordinates (AllGather + PointHash). Without this exchange, a triangle
// touching a periodic boundary only by a vertex, on a process which has no periodic edge there, is left out of the
// band: the band is pinched at this vertex, its inner (frozen) boundary meets the periodic boundary on one side
// only, the 2 sides are cut into different curves and the periodic remeshing of bamg crashes (GeomToTriangles1).
static void BandAround(const DPiece &P, const vector<long> &labs, long nlayer, vector<char> &act, MPI_Comm comm,
                       int mpisize, double tol) {
  int nt = P.nt(), nv = P.nv();
  act.assign(nt, 0);
  vector<char> vact(nv, 0);
  auto share = [&]() {    // vact <- vact on all the processes (vertices with the same coordinates)
    if (mpisize <= 1) return;
    vector<double> loc, all;
    vector<int> cnt, dsp;
    for (int i = 0; i < nv; i++)
      if (vact[i]) loc.push_back(P.xy[2 * i]), loc.push_back(P.xy[2 * i + 1]);
    AllGather(comm, mpisize, loc, all, cnt, dsp, MPI_DOUBLE);
    PointHash ph(tol);
    for (size_t k = 0; k + 1 < all.size(); k += 2) ph.add(R2(all[k], all[k + 1]));
    for (int i = 0; i < nv; i++)
      if (!vact[i] && ph.find(R2(P.xy[2 * i], P.xy[2 * i + 1])) >= 0) vact[i] = 1;
  };
  for (int i = 0; i < (int)P.blab.size(); i++)
    if (std::find(labs.begin(), labs.end(), (long)P.blab[i]) != labs.end()) vact[P.bed[2 * i]] = vact[P.bed[2 * i + 1]] = 1;
  share();
  for (int l = 0; l <= nlayer; l++) {
    for (int k = 0; k < nt; k++)
      if (vact[P.tri[3 * k]] || vact[P.tri[3 * k + 1]] || vact[P.tri[3 * k + 2]]) act[k] = 1;
    for (int k = 0; k < nt; k++)
      if (act[k]) vact[P.tri[3 * k]] = vact[P.tri[3 * k + 1]] = vact[P.tri[3 * k + 2]] = 1;
    if (l < nlayer) share();
  }
}

// Distributed recursive bisection of the barycentres: tgt = process of each
// triangle. The medians are found by bisection on counts
// (MPI_Allreduce), without gathering the triangles.
// fixed0 (periodic boundaries): these triangles go to process 0, the others are cut between the processes 1 to size-1.
static void DistributedRCB(const DPiece &P, MPI_Comm comm, int size, vector<int> &tgt, const vector<char> *fixed0 = 0) {
  int nt = P.nt();
  vector<double> g(2 * nt);
  for (int k = 0; k < nt; k++)
    for (int c = 0; c < 2; c++)
      g[2 * k + c] = (P.xy[2 * P.tri[3 * k] + c] + P.xy[2 * P.tri[3 * k + 1] + c] + P.xy[2 * P.tri[3 * k + 2] + c]) / 3;
  const int p0 = (fixed0 && size > 1) ? 1 : 0;
  vector<int> lo(nt, p0), np(nt, size - p0);
  if (p0)
    for (int k = 0; k < nt; k++)
      if ((*fixed0)[k]) lo[k] = 0, np[k] = 1;
  for (int level = 0; (1 << level) < size - p0; level++) {
    // group = first process lo; bounding box and number of triangles
    vector<double> bmin(2 * size, 1e300), bmax(2 * size, -1e300), gmin(2 * size), gmax(2 * size);
    vector<long> n(size, 0), gn(size);
    for (int k = 0; k < nt; k++)
      if (np[k] > 1) {
        n[lo[k]]++;
        for (int c = 0; c < 2; c++)
          bmin[2 * lo[k] + c] = std::min(bmin[2 * lo[k] + c], g[2 * k + c]),
                           bmax[2 * lo[k] + c] = std::max(bmax[2 * lo[k] + c], g[2 * k + c]);
      }
    MPI_Allreduce(bmin.data(), gmin.data(), 2 * size, MPI_DOUBLE, MPI_MIN, comm);
    MPI_Allreduce(bmax.data(), gmax.data(), 2 * size, MPI_DOUBLE, MPI_MAX, comm);
    MPI_Allreduce(n.data(), gn.data(), size, MPI_LONG, MPI_SUM, comm);
    vector<int> axis(size, 0), gnp(size, 0);
    for (int k = 0; k < nt; k++) gnp[lo[k]] = np[k];
    {
      vector<int> t(gnp);
      MPI_Allreduce(t.data(), gnp.data(), size, MPI_INT, MPI_MAX, comm);
    }
    vector<double> a(size), b(size), cut(size);
    vector<long> want(size, 0);
    for (int r = 0; r < size; r++)
      if (gn[r] > 0 && gnp[r] > 1) {
        axis[r] = (gmax[2 * r] - gmin[2 * r] >= gmax[2 * r + 1] - gmin[2 * r + 1]) ? 0 : 1;
        a[r] = gmin[2 * r + axis[r]], b[r] = gmax[2 * r + axis[r]];
        want[r] = (long)((double)gn[r] * (gnp[r] / 2) / gnp[r]);
      }
    for (int it = 0; it < 60; it++) {    // bisection: number of barycentres < cut
      for (int r = 0; r < size; r++) cut[r] = 0.5 * (a[r] + b[r]);
      vector<long> c(size, 0), gc(size);
      for (int k = 0; k < nt; k++)
        if (np[k] > 1 && g[2 * k + axis[lo[k]]] < cut[lo[k]]) c[lo[k]]++;
      MPI_Allreduce(c.data(), gc.data(), size, MPI_LONG, MPI_SUM, comm);
      for (int r = 0; r < size; r++)
        if (gc[r] < want[r])
          a[r] = cut[r];
        else
          b[r] = cut[r];
    }
    for (int k = 0; k < nt; k++)
      if (np[k] > 1) {
        int h = np[k] / 2;
        if (g[2 * k + axis[lo[k]]] < b[lo[k]])
          np[k] = h;
        else
          lo[k] += h, np[k] -= h;
      }
  }
  tgt = lo;
}

AnyType AdaptationDDM::Distributed(Stack stack) const {
  using namespace bamg;
  using bamg::Abs;
  using bamg::Max;
  using bamg::Min;

  Real8 err = arg(2, stack, 0.01);
  Real8 errg = arg(3, stack, Min(0.01, err));
  long nbsx = Max(100L, arg(4, stack, 9000L));
  long nbsmooth = arg(5, stack, 3L);
  long nbjacobi = arg(6, stack, 0L);
  const Real8 raison = arg(7, stack, 1.8);
  const Real8 omega = arg(8, stack, 1.0);
  bool iso = arg(9, stack, false);
  bool AbsError = arg(10, stack, true);
  Real8 CutOff = arg(11, stack, 1.0e-6);
  verbosity = arg(12, stack, (long)verbosity);
  bool SplitEdgeWith2Boundary = arg(14, stack, true);
  double maxsubdiv = Max(Min(arg(15, stack, 10.0), 10.0), 0.1);
  double anisomax = Max((double)arg(16, stack, 1.0e6), 1.0);
  bool rescaling = arg(17, stack, true);
  bool KeepBackVertices = arg(18, stack, true);
  int givenmetric = arg(19, stack, false);
  double powerM = arg(20, stack, 1.0);
  double cutoffradian = arg(21, stack, -1.0) * bamg::Pi / 180.;
  bool split = arg(22, stack, false);
  bool nomeshgeneration = arg(23, stack, false);
  long lwarning = 0;
  long *pwarning = arg(27, stack, &lwarning);
  long &warning = *pwarning;
  long nbpass = Max(1L, arg(29, stack, 3L));
  long nblayer = Max(0L, arg(30, stack, 6L));

  pcommworld pcomm = nargs[28] ? GetAny<pcommworld>((*nargs[28])(stack)) : nullptr;
  int mpiinit = 0;
  MPI_Initialized(&mpiinit);
  if (!mpiinit) ExecError("adaptmeshddm : owned= requires MPI (FreeFem++-mpi)");
  MPI_Comm comm = pcomm ? *(MPI_Comm *)pcomm : MPI_COMM_WORLD;
  int mpirank = 0, mpisize = 1;
  MPI_Comm_rank(comm, &mpirank);
  MPI_Comm_size(comm, &mpisize);

  KN<long> reqedges0;
  KN<long> reqedges(nargs[26] ? GetAny<KN_<long> >((*nargs[26])(stack)) : (KN_<long>)reqedges0);
  const Mesh *Thh = GetAny<pmesh>((*getmesh)(stack));
  ffassert(Thh);
  const Mesh &Th(*Thh);
  KN<double> *pown = GetAny<KN<double> *>((*nargs[31])(stack));
  if (!pown || (pown->N() != Th.nt && pown->N() != Th.nv))
    ExecError("adaptmeshddm : owned= must have one element per triangle (P0) or per vertex (P1)");
  vector<char> own(Th.nt);
  if (pown->N() == Th.nt)// P0: the triangles owned by this process
    for (int k = 0; k < Th.nt; k++) own[k] = fabs((*pown)[k]) > 1e-2;
  else {// P1 (the partition of unity A.D of a P1): a triangle is owned by the owner of its vertex of smallest
        // coordinates (x, then y): the same choice on all the processes (no local numbering); the owner of a vertex
        // has all the triangles around it in its local mesh (overlap >= 1), so each triangle is owned exactly once
    double aown = 0, ap1 = 0;
    for (int k = 0; k < Th.nt; k++) {
      int lmin = 0;
      for (int l = 1; l < 3; l++) {
        const Fem2D::R2 &P = Th[k][l], &Q = Th[k][lmin];
        if (P.x < Q.x || (P.x == Q.x && P.y < Q.y)) lmin = l;
      }
      own[k] = fabs((*pown)[Th(k, lmin)]) > 0.5;
      const double a = Th[k].area;
      if (own[k]) aown += a;
      for (int l = 0; l < 3; l++) ap1 += (*pown)[Th(k, l)]*a/3.;
    }
    double loc[2] = {aown, ap1}, glo[2] = {0, 0};
    MPI_Allreduce(loc, glo, 2, MPI_DOUBLE, MPI_SUM, comm);
    if (fabs(glo[0] - glo[1]) > 1e-8*max(glo[1], 1e-300))
      ExecError("adaptmeshddm : owned= (P1): the owned triangles do not cover the domain once (overlap >= 1 needed)");
  }

  const int fake = -111111;    // label of the artificial boundaries of macro_ddm
  // label of the frozen edges (largest label + 1, on all the processes)
  long labi = 0;
  for (int i = 0; i < Th.neb; i++) labi = max(labi, (long)Th.bedges[i].lab);
  for (int i = 0; i < reqedges.N(); i++) labi = max(labi, reqedges[i]);
  {
    long g = labi;
    MPI_Allreduce(&labi, &g, 1, MPI_LONG, MPI_MAX, comm);
    labi = g + 1;
  }
  KN<long> reqlab(reqedges.N() + 1);
  for (int i = 0; i < reqedges.N(); i++) reqlab[i] = reqedges[i];
  reqlab[reqedges.N()] = labi;
  // periodic=: on one process, as adaptmesh. On several, the periodic boundaries are frozen during the passes
  // (reqlabP), then a band around them is gathered on process 0 and adapted again with the periodicity, and it
  // stays on process 0 at the rebalancing: the 2 sides of a periodic boundary are in the same local mesh (as
  // macro ThPeriodicity of macro_ddm.idp, needed by fvscheme(..., periodic=...)); the other processes have no
  // periodic boundary
  vector<long> plabs;
  for (int i = 0; i < nbcperiodic; i++)
    plabs.push_back(GetAny<long>((*periodic[4 * i])(stack))), plabs.push_back(GetAny<long>((*periodic[4 * i + 2])(stack)));
  const bool perextra = nbcperiodic && mpisize > 1;
  KN<long> reqlabP(reqlab.N() + plabs.size());    // + frozen periodic labels
  for (int i = 0; i < reqlab.N(); i++) reqlabP[i] = reqlab[i];
  for (int i = 0; i < (int)plabs.size(); i++) reqlabP[reqlab.N() + i] = plabs[i];
  const KN<long> &rqP = perextra ? reqlabP : reqlab;    // required labels of the passes
  // labels of the internal edges of the user (on all the processes)
  std::set<long> intlabs;
  {
    vector<int> li, all, c, d;
    for (int i = 0; i < Th.neb; i++) {
      int e, k = Th.BoundaryElement(i, e);
      int ee = e, kk = Th.ElementAdj(k, ee);
      if (kk >= 0 && kk != k && Th.bedges[i].lab != fake) li.push_back(Th.bedges[i].lab);
    }
    AllGather(comm, mpisize, li, all, c, d, MPI_INT);
    intlabs.insert(all.begin(), all.end());
  }
  // global bounding box: default hmin, hmax and tolerance of the gluing
  Fem2D::R2 Pmin, Pmax;
  Th.BoundingBox(Pmin, Pmax);
  double bb[4] = {-Pmin.x, -Pmin.y, Pmax.x, Pmax.y}, gbb[4];
  MPI_Allreduce(bb, gbb, 4, MPI_DOUBLE, MPI_MAX, comm);
  Real8 extent = 1.1 * Max(gbb[2] + gbb[0], gbb[3] + gbb[1]);
  Real8 hmax = 0.3 * extent;
  Real8 hmin = 2.0 * extent / MaxICoor;
  hmin = Max(hmin, arg(0, stack, hmin));
  hmax = Min(hmax, arg(1, stack, hmax));
  if (iso) anisomax = 1;
  const double tol = 1e-10 * extent;
  int ksol = 0;
  for (int i = 0; i < nbsol; i++) ksol += typesol[i] + 1;
  GenParams gp = {KeepBackVertices, SplitEdgeWith2Boundary, nbsmooth, omega};

  bool mtx = em11 && em22 && em12;
  KN<double> *mm11 = 0, *mm12 = 0, *mm22 = 0;
  if (mtx) {
    mm11 = GetAny<KN<double> *>((*em11)(stack));
    mm22 = GetAny<KN<double> *>((*em22)(stack));
    mm12 = GetAny<KN<double> *>((*em12)(stack));
    if (mm11->N() != Th.nv || mm22->N() != Th.nv || mm12->N() != Th.nv)
      ExecError("The size of3  metrics array must be equal to nb of vertex");
  }

  MeshPoint *mp(Fem2D::MeshPointStack(stack)), mps = *mp;
  const long verb0 = verbosity;
  long lwarn = 0;
  int lerr = 0;
  string msg;
  double t0 = MPI_Wtime();

  // ---- pass 1: own triangles, metric on the whole local mesh
  DPiece P;
  vector<char> seeds;
  vector<int> l2g, gl2g;
  Mesh *loc = 0, *gloc = 0;
  Triangles *oTh = 0, *gTh = 0;
  double *lessol = 0;
  vector<double> smin(nbsol, 1e300), smax(nbsol, -1e300), sabs(nbsol, 0.);
  vector<double> sming(nbsol, 1e300), smaxg(nbsol, -1e300), sabsg(nbsol, 0.);
  std::map<DSeg, int> keep;    // internal edges of the user on an interface
  int ntl = 0;
  for (int k = 0; k < Th.nt; k++) ntl += own[k];
  try {
    if (mpirank) verbosity = 0;
    // whole local mesh (overlap included): artificial boundaries -> labi
    {
      vector<char> all(Th.nt, 1);
      gloc = SubMesh(Th, all, labi, gl2g);
      for (int i = 0; i < gloc->neb; i++)
        if (gloc->bedges[i].lab == fake) gloc->bedges[i].lab = labi;
      gTh = msh2bamgDDM(*gloc, cutoffradian, (long *)reqlab, reqlab.N(), labi, &Th, &gl2g);
      gTh->ReMakeTriangleContainingTheVertex();
    }
    // own triangles: edges towards the other processes -> labi
    if (ntl) {
      loc = SubMesh(Th, own, labi, l2g);
      for (int k = 0; k < Th.nt; k++)
        if (own[k])
          for (int e = 0; e < 3; e++) {
            int ee = e, kk = Th.ElementAdj(k, ee);
            if (kk < 0 || kk == k || own[kk]) continue;
            int i0 = Th(k, (e + 1) % 3), i1 = Th(k, (e + 2) % 3);
            Fem2D::BoundaryEdge *pbe = Th.TheBoundaryEdge(i0, i1);
            if (pbe && pbe->lab != fake) keep[Sg(Th(i0).x, Th(i0).y, Th(i1).x, Th(i1).y)] = pbe->lab;
          }
      for (int i = 0; i < loc->neb; i++)
        if (loc->bedges[i].lab == fake) loc->bedges[i].lab = labi;
      if (nbcperiodic && !perextra) {    // one process: the equivalent periodic edges, as adaptmesh
        KN<int> ndfv(loc->nv), ndfe(loc->neb);
        for (int i = 0; i < ndfv.N(); ++i) ndfv[i] = i;
        int nbdfv = 0, nbdfe = 0;
        BuildPeriodic2(nbcperiodic, periodic, *loc, stack, nbdfv, ndfv, nbdfe, ndfe);
        *mp = mps;
        oTh = msh2bamgDDM(*loc, cutoffradian, (long *)reqlab, reqlab.N(), labi, &Th, &l2g, nbdfe, (int *)ndfv, (int *)ndfe);
      } else
        oTh = msh2bamgDDM(*loc, cutoffradian, (long *)rqP, rqP.N(), labi, &Th, &l2g);
      oTh->ReMakeTriangleContainingTheVertex();
    }
    // solutions at the vertices of the local mesh (numbers of Th = numbers of gTh)
    int nvg = gl2g.size();
    lessol = new double[nvg * ksol];
    vector<char> done(nvg, 0), vown(Th.nv, 0);
    for (int k = 0; k < Th.nt; k++)
      if (own[k]) vown[Th(k, 0)] = vown[Th(k, 1)] = vown[Th(k, 2)] = 1;
    for (int k = 0; k < Th.nt; k++)
      for (int jt = 0; jt < 3; jt++) {
        int iv = Th(k, jt);
        if (!done[iv]) {
          done[iv] = 1;
          mp->setP(&Th, k, jt);
          double *ss = lessol + ksol * iv;
          for (int j = 0; j < ksol; j++) *ss++ = GetAny<double>((*sol[j])(stack));
        }
      }
    *mp = mps;
    for (int i = 0, k0 = 0; i < nbsol; k0 += typesol[i] + 1, i++)
      for (int iv = 0; iv < nvg; iv++) {
        double *s = lessol + ksol * iv + k0, v = s[0];
        if (typesol[i]) {
          v = 0;
          for (int j = 0; j <= typesol[i]; j++) v += s[j] * s[j];
          v = sqrt(v);
        }
        sming[i] = Min(sming[i], v), smaxg[i] = Max(smaxg[i], v), sabsg[i] = Max(sabsg[i], Abs(v));
        if (vown[iv]) smin[i] = Min(smin[i], v), smax[i] = Max(smax[i], v), sabs[i] = Max(sabs[i], Abs(v));
      }
  } catch (std::exception &e) {
    lerr = 1, msg = e.what();
  } catch (...) {
    lerr = 1, msg = "unknown error";
  }
  verbosity = verb0;
  *mp = mps;
  CheckErrors(comm, mpisize, lerr, msg);
  vector<double> gmin(smin), gmax(smax), gabs(sabs);
  if (nbsol) {
    MPI_Allreduce(smin.data(), gmin.data(), nbsol, MPI_DOUBLE, MPI_MIN, comm);
    MPI_Allreduce(smax.data(), gmax.data(), nbsol, MPI_DOUBLE, MPI_MAX, comm);
    MPI_Allreduce(sabs.data(), gabs.data(), nbsol, MPI_DOUBLE, MPI_MAX, comm);
  }

  // metric: as adaptmesh, on the whole local mesh
  double lmass = 0;
  try {
    if (mpirank) verbosity = 0;
    Triangles &GTh(*gTh);
    int nvg = gl2g.size();
    Metric Mhmax(hmax);
    for (int iv = 0; iv < GTh.nbv; iv++) GTh[iv].m = Mhmax;
    if (mtx)
      for (int iv = 0; iv < GTh.nbv; iv++) {
        int g = gl2g[iv];
        GTh[iv].m.IntersectWith(MetricAnIso((*mm11)[g], (*mm12)[g], (*mm22)[g]));
      }
    if (givenmetric) {
      if (ksol == 1) {
        for (int iv = 0; iv < GTh.nbv; iv++) GTh[iv].m.IntersectWith(Metric(lessol[iv]));
      } else if (ksol == 3) {
        for (int iv = 0, k = 0; iv < GTh.nbv; iv++, k += 3) {
          Metric MM(lessol[k], lessol[k + 1], lessol[k + 2]);
          MatVVP2x2 vp(MM);
          vp.Abs();
          GTh[iv].m.IntersectWith(vp);
        }
      } else
        ExecError("adaptmeshddm : IsMetric and ksol != 1 or 3");
    } else
      for (int i = 0, k0 = 0; i < nbsol; k0 += typesol[i] + 1, i++) {
        int nf = typesol[i] + 1;
        double dl = smaxg[i] - sming[i], dg = gmax[i] - gmin[i];
        double coef = sqrt(err), cut = 0;
        if (AbsError) {
          if (dl <= 1e-10 * Max(sabsg[i], 1e-20)) continue;
          if (rescaling) coef = sqrt(err * dg / dl);
        } else {
          if (sabsg[i] <= 0) continue;
          cut = CutOff * gabs[i] / sabsg[i];
        }
        vector<double> s1(nvg * nf);
        for (int iv = 0; iv < nvg; iv++)
          for (int j = 0; j < nf; j++) s1[iv * nf + j] = lessol[iv * ksol + k0 + j];
        GTh.IntersectConsMetric(s1.data(), 1, typesol + i, hmin, hmax, coef, anisomax, cut, nbjacobi, rescaling,
                                powerM, 0);
      }
    GTh.IntersectGeomMetric(errg, iso);
    GTh.SmoothMetric(raison);
    GTh.MaxSubDivision(maxsubdiv);
    GTh.BoundAnisotropy(anisomax);
    if (mtx)    // metric= on output: at the vertices of the local mesh
      for (int iv = 0; iv < GTh.nbv; iv++) {
        int g = gl2g[iv];
        (*mm11)[g] = GTh[iv].m.a11, (*mm12)[g] = GTh[iv].m.a21, (*mm22)[g] = GTh[iv].m.a22;
      }
    if (ntl && !nomeshgeneration) {
      Triangles &BTh(*oTh);
      for (int iv = 0; iv < BTh.nbv; iv++) BTh[iv].m = GTh[l2g[iv]].m;    // gl2g = identity
      for (int k = 0; k < loc->nt; k++) {
        double d = 0;
        for (int j = 0; j < 3; j++) {
          const MetricAnIso &m = BTh[(*loc)(k, j)].m;
          d += sqrt(Max(m.a11 * m.a22 - m.a21 * m.a21, 0.)) / 3;
        }
        lmass += (*loc)[k].area * d;
      }
    }
  } catch (std::exception &e) {
    lerr = 1, msg = e.what();
  } catch (...) {
    lerr = 1, msg = "unknown error";
  }
  verbosity = verb0;
  delete[] lessol;
  delete gTh;
  delete gloc;
  CheckErrors(comm, mpisize, lerr, msg);
  if (nomeshgeneration) {
    delete oTh;
    delete loc;
    return SetAny<pmesh>(Thh);
  }

  long cap = ShareBudget(comm, mpisize, mpirank, lmass, ntl ? l2g.size() + 10. : 0., nbsx);
  try {
    if (mpirank) verbosity = 0;
    if (ntl) GenerateDPiece(loc, oTh, cap, gp, labi, keep, P, seeds, lwarn);
  } catch (std::exception &e) {
    lerr = 1, msg = e.what();
  } catch (...) {
    lerr = 1, msg = "unknown error";
  }
  verbosity = verb0;
  delete oTh;
  delete loc;
  CheckErrors(comm, mpisize, lerr, msg);
  if (verbosity > 1) {
    long n = P.nt(), gn;
    MPI_Allreduce(&n, &gn, 1, MPI_LONG, MPI_SUM, comm);
    if (mpirank == 0)
      cout << "  -- adaptmeshddm (distributed) pass 0 : " << gn << " triangles, " << MPI_Wtime() - t0 << " s" << endl;
  }

  // remeshing of a received piece B (metric carried with the vertices) -> Bn; per: the periodic boundaries of B
  // adapted with their equivalent edges (BuildPeriodic2), otherwise frozen (rqP)
  auto RemeshPiece = [&](const DPiece &B, long capb, bool per, DPiece &Bn) {
    vector<char> onl;
    try {
      if (mpirank) verbosity = 0;
      if (B.nt()) {
        std::map<DSeg, int> keepB;
        Mesh *bl = PieceMesh(B, labi, intlabs, &keepB);
        Triangles *bTh = 0;
        if (per) {
          KN<int> ndfv(bl->nv), ndfe(bl->neb);
          for (int i = 0; i < ndfv.N(); ++i) ndfv[i] = i;
          int nbdfv = 0, nbdfe = 0;
          BuildPeriodic2(nbcperiodic, periodic, *bl, stack, nbdfv, ndfv, nbdfe, ndfe);
          *mp = mps;
          bTh = msh2bamgDDM(*bl, cutoffradian, (long *)reqlab, reqlab.N(), labi, 0, 0, nbdfe, (int *)ndfv, (int *)ndfe);
        } else
          bTh = msh2bamgDDM(*bl, cutoffradian, (long *)rqP, rqP.N(), labi, 0, 0);
        bTh->ReMakeTriangleContainingTheVertex();
        for (int iv = 0; iv < bTh->nbv; iv++)
          (*bTh)[iv].m = MetricAnIso(B.met[3 * iv], B.met[3 * iv + 1], B.met[3 * iv + 2]);
        bTh->SmoothMetric(raison);    // gradation across the old interfaces
        GenerateDPiece(bl, bTh, capb, gp, labi, keepB, Bn, onl, lwarn);
        delete bTh;
        delete bl;
      }
    } catch (std::exception &e) {
      lerr = 1, msg = e.what();
    } catch (...) {
      lerr = 1, msg = "unknown error";
    }
    verbosity = verb0;
    *mp = mps;
    CheckErrors(comm, mpisize, lerr, msg);
  };

  // ---- passes 2 and 3: bands around the interfaces, sent and remeshed
  for (int pass = 1; pass < nbpass; ++pass) {
    t0 = MPI_Wtime();
    int nt = P.nt();
    vector<char> act(nt, 0), vact(seeds);
    vact.resize(P.nv(), 0);
    for (int l = 0; l <= nblayer; l++) {
      for (int k = 0; k < nt; k++)
        if (vact[P.tri[3 * k]] || vact[P.tri[3 * k + 1]] || vact[P.tri[3 * k + 2]]) act[k] = 1;
      for (int k = 0; k < nt; k++)
        if (act[k]) vact[P.tri[3 * k]] = vact[P.tri[3 * k + 1]] = vact[P.tri[3 * k + 2]] = 1;
    }
    long nact = 0, gnact;
    for (int k = 0; k < nt; k++) nact += act[k];
    MPI_Allreduce(&nact, &gnact, 1, MPI_LONG, MPI_SUM, comm);
    if (gnact == 0) break;
    vector<int> tgt(nt, -1);
    if (pass == 1) {    // bisection rotated by pi/4 of the barycentres of the band
      double c = cos(bamg::Pi / 4), s = sin(bamg::Pi / 4);
      vector<double> uv, auv;
      for (int k = 0; k < nt; k++)
        if (act[k]) {
          double gx = 0, gy = 0;
          for (int j = 0; j < 3; j++) gx += P.xy[2 * P.tri[3 * k + j]] / 3, gy += P.xy[2 * P.tri[3 * k + j] + 1] / 3;
          uv.push_back(c * gx + s * gy), uv.push_back(-s * gx + c * gy);
        }
      vector<int> cn, ds;
      AllGather(comm, mpisize, uv, auv, cn, ds, MPI_DOUBLE);
      int N = auv.size() / 2;
      vector<double> u(N), v(N);
      vector<int> idx(N), part(N);
      for (int i = 0; i < N; i++) u[i] = auv[2 * i], v[i] = auv[2 * i + 1], idx[i] = i;
      RCB(u, v, idx.data(), N, mpisize, 0, part);
      for (int k = 0, q = ds[mpirank] / 2; k < nt; k++)
        if (act[k]) tgt[k] = part[q++];
    } else
      DistributedComponents(P, act, comm, mpisize, mpirank, tol, tgt);

    DPiece F, B, Bn;
    std::set<DXY> seedB;
    Migrate(P, tgt, comm, mpisize, tol, F, B, seedB);

    // budget: nbvx minus the vertices of the frozen part (all processes)
    long nf = F.nv(), gnf;
    MPI_Allreduce(&nf, &gnf, 1, MPI_LONG, MPI_SUM, comm);
    long capb = ShareBudget(comm, mpisize, mpirank, PieceMass(B), B.nt() ? B.nv() + 10. : 0., nbsx - gnf);
    RemeshPiece(B, capb, false, Bn);
    P = MergePieces(F, Bn, tol);
    seeds.assign(P.nv(), 0);
    for (int i = 0; i < P.nv(); i++) seeds[i] = seedB.count(DXY(P.xy[2 * i], P.xy[2 * i + 1])) > 0;
    if (verbosity > 1) {
      long n[2] = {P.nt(), nact}, gn[2];
      MPI_Allreduce(n, gn, 2, MPI_LONG, MPI_SUM, comm);
      if (mpirank == 0)
        cout << "  -- adaptmeshddm (distributed) pass " << pass << " : " << gn[1] << " triangles adapted again -> " << gn[0]
             << " triangles, " << MPI_Wtime() - t0 << " s" << endl;
    }
  }

  // ---- pass of the periodic boundaries (several processes): a band of nblayer layers around them gathered on
  // process 0 and adapted again with the equivalent periodic edges (the 2 sides discretized in the same way)
  const long nbandp = Max(nblayer, 3L);    // >= the overlap + 1: the overlap of the other processes stays off them
  if (perextra) {
    t0 = MPI_Wtime();
    vector<char> act;
    BandAround(P, plabs, nbandp, act, comm, mpisize, tol);
    long nact = 0, gnact;
    for (int k = 0; k < P.nt(); k++) nact += act[k];
    MPI_Allreduce(&nact, &gnact, 1, MPI_LONG, MPI_SUM, comm);
    if (gnact) {
      vector<int> tgt(P.nt(), -1);
      for (int k = 0; k < P.nt(); k++)
        if (act[k]) tgt[k] = 0;
      DPiece F, B, Bn;
      std::set<DXY> seedB;
      Migrate(P, tgt, comm, mpisize, tol, F, B, seedB);
      long nf = F.nv(), gnf;
      MPI_Allreduce(&nf, &gnf, 1, MPI_LONG, MPI_SUM, comm);
      long capb = ShareBudget(comm, mpisize, mpirank, PieceMass(B), B.nt() ? B.nv() + 10. : 0., nbsx - gnf);
      RemeshPiece(B, capb, true, Bn);
      P = MergePieces(F, Bn, tol);
      if (verbosity > 1) {
        long n = P.nt(), gn;
        MPI_Allreduce(&n, &gn, 1, MPI_LONG, MPI_SUM, comm);
        if (mpirank == 0)
          cout << "  -- adaptmeshddm (distributed) periodic pass : " << gnact << " triangles adapted again -> " << gn
               << " triangles, " << MPI_Wtime() - t0 << " s" << endl;
      }
    }
  }

  // ---- final rebalancing (as parmmg): distributed bisection, sending; periodic: the band around the periodic
  // boundaries on process 0, the rest cut between the other processes
  {
    t0 = MPI_Wtime();
    vector<int> tgt;
    vector<char> band;
    if (perextra) BandAround(P, plabs, nbandp, band, comm, mpisize, tol);
    DistributedRCB(P, comm, mpisize, tgt, perextra ? &band : 0);
    DPiece F, B;
    std::set<DXY> sd;
    Migrate(P, tgt, comm, mpisize, tol, F, B, sd);
    P = B;
    if (verbosity > 1) {
      int n = P.nt(), nmin, nmax;
      MPI_Allreduce(&n, &nmin, 1, MPI_INT, MPI_MIN, comm);
      MPI_Allreduce(&n, &nmax, 1, MPI_INT, MPI_MAX, comm);
      if (mpirank == 0)
        cout << "  -- adaptmeshddm (distributed) rebalancing: " << nmin << " to " << nmax << " triangles per process, "
             << MPI_Wtime() - t0 << " s" << endl;
    }
  }

  // ---- local mesh without overlap (interfaces: label -111111)
  for (int i = 0; i < P.nv(); i++)
    if (P.vlab[i] == labi) P.vlab[i] = 0;
  {
    int vide = P.nt() == 0, gvide;
    MPI_Allreduce(&vide, &gvide, 1, MPI_INT, MPI_MAX, comm);
    if (gvide) ExecError("adaptmeshddm : a process has no triangle (mesh too small for mpisize)");
  }
  std::set<long> none;
  Mesh *res = PieceMesh(P, fake, none, 0);
  if (split) {
    KN<int> s(res->nt);
    s = 2;
    Mesh *r2 = new Mesh(*res, (int *)s, false, 0);
    delete res;
    res = r2;
  }
  res->MakeQuadTree();
  long gwarn = lwarn;
  MPI_Allreduce(&lwarn, &gwarn, 1, MPI_LONG, MPI_SUM, comm);
  warning = gwarn;
  Add2StackOfPtr2FreeRC(stack, res);
  return SetAny<pmesh>(res);
}

// ============================================================================================================
// remapP0ddm(Tho, uo[], Do[], Th, u[]): the conservative transfer of P0 (finite volume) unknowns from a distributed
// mesh to an other one (domain decomposition, MPI_COMM_WORLD), the parallel version of remapP0 (msh3.cpp)
//   Tho: the old local mesh (with its overlap), uo: P0 on Tho (also on the overlap: after the exchange), Do: P0 on
//   Tho, 1 on the cells owned by this process (the partition of unity A.D of macro_ddm for P0), 0 elsewhere;
//   Th: the new local mesh, u: P0 on Th (all its cells, also its overlap)
//   uo is reconstructed affine in each owned old cell (least squares on the cells which share a vertex with it,
//   exact for an affine function, limited: Barth-Jespersen, no new extremum); each process sends its owned old
//   cells (vertices, values, slopes) to the processes whose new local mesh meets them (bounding boxes,
//   MPI_Alltoallv), and u on each new cell is the exact mean of these reconstructions (the exact intersections of
//   the triangles): the mass on the owned new cells is conserved exactly (each old cell is owned by one process)
//   a vector FE function [P0,...,P0] of m components (uo[m*k+c]): the m components together, the same limiter for
//   the components of a cell (a constant affine relation between them stays constant: the lake at rest H + zb)
// ============================================================================================================
namespace RemapDDM {
using Fem2D::R2;
static inline double Det(const R2 &a, const R2 &b, const R2 &c) { return (b.x - a.x)*(c.y - a.y) - (b.y - a.y)*(c.x - a.x); }
// the part of the convex polygon P (n points, counterclockwise) on the left of the line a -> b
static int Clip(const R2 *P, int n, const R2 &a, const R2 &b, R2 *Q) {
  int m = 0;
  for (int i = 0; i < n; ++i) {
    const R2 &p = P[i], &q = P[(i + 1)%n];
    double dp = Det(a, b, p), dq = Det(a, b, q);
    if (dp >= 0) Q[m++] = p;
    if ((dp > 0 && dq < 0) || (dp < 0 && dq > 0)) Q[m++] = p + (dp/(dp - dq))*(q - p);
  }
  return m;
}
// the area and the centroid C of the intersection of two triangles (counterclockwise)
static double TriInter(const R2 *A, const R2 *B, R2 &C) {
  R2 P[12], Q[12];
  int n = 3;
  for (int i = 0; i < 3; ++i) P[i] = A[i];
  for (int j = 0; j < 3 && n > 2; ++j) {
    n = Clip(P, n, B[j], B[(j + 1)%3], Q);
    for (int i = 0; i < n; ++i) P[i] = Q[i];
  }
  double s = 0;
  R2 c(0., 0.);
  for (int i = 1; i + 1 < n; ++i) {
    double d = Det(P[0], P[i], P[i + 1]);
    s += d;
    c += (P[0] + P[i] + P[i + 1])*(d/3.);
  }
  C = s > 0 ? c/s : A[0];
  return n > 2 ? max(0., s/2) : 0.;
}
}// namespace RemapDDM

// ---- the transfer operator of remapP0ddm in 2d (as RemapDDM3::Op: built once, applied to several vectors)
namespace RemapDDM2 {
using namespace RemapDDM;
struct Op {
  int nto, ntn;// the numbers of cells of the old and new local meshes
  std::vector< int > own;// the owned old cells
  std::vector< int > nbBeg, nbIdx;// per owned cell: its neighbours (the cells which share a vertex) and
  std::vector< R2 > nbC;// the coefficients of the slope: g = sum_j nbC_j (u_j - u_k)
  std::vector< R2 > vOff;// per owned cell: its 3 vertices minus its barycentre (the limiter)
  std::vector< int > scnt, sdsp, sendCells;// per process: the owned cells sent (indices in own)
  std::vector< int > rcnt, rdsp;// per process: the number of the received cells
  std::vector< int > rowBeg, colQ;// per new cell: the received cells which meet it,
  std::vector< double > wgt;// the weights |K n T|/|K n Tho| and
  std::vector< R2 > dKT;// the vectors C_KT - G_T
};

static Op *Build(const Mesh &Tho, const KN_< double > &Do, const Mesh &Th) {
  int mpisize = 1;
  MPI_Comm comm = MPI_COMM_WORLD;
  MPI_Comm_size(comm, &mpisize);
  const int nto = Tho.nt, nvo = Tho.nv;
  int lerr = Do.N( ) != nto, gerr = 0;
  MPI_Allreduce(&lerr, &gerr, 1, MPI_INT, MPI_MAX, comm);
  if (gerr) ExecError("remapP0ddm: Do must be P0 on Tho");
  Op *op = new Op;
  op->nto = nto; op->ntn = Th.nt;
  // the triangles around each vertex (CSR) and the barycentres
  KN< int > vbeg(nvo + 1), vtri(3*nto);
  vbeg = 0;
  for (int k = 0; k < nto; ++k) for (int l = 0; l < 3; ++l) vbeg[Tho(k, l) + 1]++;
  for (int i = 0; i < nvo; ++i) vbeg[i + 1] += vbeg[i];
  {
    KN< int > fill(nvo);
    fill = 0;
    for (int k = 0; k < nto; ++k) for (int l = 0; l < 3; ++l) { int i = Tho(k, l); vtri[vbeg[i] + fill[i]++] = k; }
  }
  KN< R2 > G(nto);
  for (int k = 0; k < nto; ++k) G[k] = (R2(Tho[k][0]) + R2(Tho[k][1]) + R2(Tho[k][2]))/3.;
  // the owned old cells: the coefficients of their slopes, their geometry records (3 vertices counterclockwise) and
  // their bounding boxes
  std::vector< double > geo, obox;
  {
    KN< int > mark(nto);
    mark = -1;
    std::vector< int > nb;
    op->nbBeg.push_back(0);
    for (int k = 0; k < nto; ++k) {
      if (Do[k] < 0.5) continue;
      op->own.push_back(k);
      nb.clear( );
      mark[k] = k;
      for (int l = 0; l < 3; ++l) {
        int i = Tho(k, l);
        for (int p = vbeg[i]; p < vbeg[i + 1]; ++p) if (mark[vtri[p]] != k) { mark[vtri[p]] = k; nb.push_back(vtri[p]); }
      }
      double m11 = 0, m12 = 0, m22 = 0;
      for (size_t q = 0; q < nb.size( ); ++q) {
        R2 d = G[nb[q]] - G[k];
        double w = 1./(d.x*d.x + d.y*d.y);
        m11 += w*d.x*d.x; m12 += w*d.x*d.y; m22 += w*d.y*d.y;
      }
      double dt = m11*m22 - m12*m12;
      if (nb.size( ) >= 2 && dt > 1e-12*(m11 + m22)*(m11 + m22))// otherwise no slope (no neighbour stored)
        for (size_t q = 0; q < nb.size( ); ++q) {
          R2 d = G[nb[q]] - G[k];
          double w = 1./(d.x*d.x + d.y*d.y);
          op->nbIdx.push_back(nb[q]);
          op->nbC.push_back(R2((m22*d.x - m12*d.y)*w/dt, (m11*d.y - m12*d.x)*w/dt));
        }
      op->nbBeg.push_back(op->nbIdx.size( ));
      R2 P[3] = {Tho[k][0], Tho[k][1], Tho[k][2]};
      for (int l = 0; l < 3; ++l) op->vOff.push_back(P[l] - G[k]);
      if (Det(P[0], P[1], P[2]) < 0) swap(P[1], P[2]);
      for (int l = 0; l < 3; ++l) { geo.push_back(P[l].x); geo.push_back(P[l].y); }
      obox.push_back(min(P[0].x, min(P[1].x, P[2].x))); obox.push_back(max(P[0].x, max(P[1].x, P[2].x)));
      obox.push_back(min(P[0].y, min(P[1].y, P[2].y))); obox.push_back(max(P[0].y, max(P[1].y, P[2].y)));
    }
  }
  // the bounding boxes of the new local meshes (all the processes)
  double bb[4] = {1e300, -1e300, 1e300, -1e300};
  for (int i = 0; i < Th.nv; ++i) {
    bb[0] = min(bb[0], Th(i).x); bb[1] = max(bb[1], Th(i).x);
    bb[2] = min(bb[2], Th(i).y); bb[3] = max(bb[3], Th(i).y);
  }
  double eps = 1e-9*max(1., max(bb[1] - bb[0], bb[3] - bb[2]));
  if (Th.nv) { bb[0] -= eps; bb[1] += eps; bb[2] -= eps; bb[3] += eps; }
  std::vector< double > abb(4*mpisize);
  MPI_Allgather(bb, 4, MPI_DOUBLE, abb.data( ), 4, MPI_DOUBLE, comm);
  // the lists of the exchanges: the owned old cells which meet the box of each process
  const int no = op->own.size( );
  op->scnt.assign(mpisize, 0); op->sdsp.assign(mpisize + 1, 0);
  for (int r = 0; r < mpisize; ++r) {
    const double *B = &abb[4*r];
    op->sdsp[r] = op->sendCells.size( );
    for (int q = 0; q < no; ++q) {
      const double *b = &obox[4*q];
      if (b[1] < B[0] || b[0] > B[1] || b[3] < B[2] || b[2] > B[3]) continue;
      op->sendCells.push_back(q);
    }
    op->scnt[r] = op->sendCells.size( ) - op->sdsp[r];
  }
  op->sdsp[mpisize] = op->sendCells.size( );
  op->rcnt.assign(mpisize, 0); op->rdsp.assign(mpisize + 1, 0);
  MPI_Alltoall(op->scnt.data( ), 1, MPI_INT, op->rcnt.data( ), 1, MPI_INT, comm);
  for (int r = 0; r < mpisize; ++r) op->rdsp[r + 1] = op->rdsp[r] + op->rcnt[r];
  const int nr = op->rdsp[mpisize];
  // the geometry of the cells sent (6 coordinates per cell)
  std::vector< double > sbuf;
  for (int q : op->sendCells) sbuf.insert(sbuf.end( ), geo.begin( ) + 6*q, geo.begin( ) + 6*q + 6);
  std::vector< int > sc(mpisize), sd(mpisize), rc(mpisize), rd(mpisize);
  for (int r = 0; r < mpisize; ++r) { sc[r] = 6*op->scnt[r]; sd[r] = 6*op->sdsp[r]; rc[r] = 6*op->rcnt[r]; rd[r] = 6*op->rdsp[r]; }
  std::vector< double > rbuf(max(6*nr, 1));
  MPI_Alltoallv(sbuf.data( ), sc.data( ), sd.data( ), MPI_DOUBLE, rbuf.data( ), rc.data( ), rd.data( ), MPI_DOUBLE, comm);
  // a grid of buckets on the box of the new local mesh: the received cells in each bucket
  const int ng = max(1, int(sqrt(double(max(nr, 1)))/2) + 1);
  const double gx0 = bb[0], gy0 = bb[2], hx = max(bb[1] - bb[0], 1e-300)/ng, hy = max(bb[3] - bb[2], 1e-300)/ng;
  auto cellx = [&](double x) { return min(ng - 1, max(0, int((x - gx0)/hx))); };
  auto celly = [&](double y) { return min(ng - 1, max(0, int((y - gy0)/hy))); };
  std::vector< std::vector< int > > bucket(ng*ng);
  std::vector< R2 > rG(nr);
  std::vector< double > rbox(4*max(nr, 1));// the bounding boxes of the received cells (the quick rejection)
  for (int q = 0; q < nr; ++q) {
    const double *p = &rbuf[6*q];
    rG[q] = R2((p[0] + p[2] + p[4])/3., (p[1] + p[3] + p[5])/3.);
    rbox[4*q] = min(p[0], min(p[2], p[4])); rbox[4*q + 1] = max(p[0], max(p[2], p[4]));
    rbox[4*q + 2] = min(p[1], min(p[3], p[5])); rbox[4*q + 3] = max(p[1], max(p[3], p[5]));
    int i0 = cellx(rbox[4*q]), i1 = cellx(rbox[4*q + 1]), j0 = celly(rbox[4*q + 2]), j1 = celly(rbox[4*q + 3]);
    for (int i = i0; i <= i1; ++i) for (int j = j0; j <= j1; ++j) bucket[i + ng*j].push_back(q);
  }
  // the intersections: per new cell, the received cells which meet it, the weights and the vectors C - G
  std::vector< int > seen(nr, -1);
  op->rowBeg.assign(1, 0);
  for (int kn = 0; kn < Th.nt; ++kn) {
    R2 A[3] = {Th[kn][0], Th[kn][1], Th[kn][2]};
    if (Det(A[0], A[1], A[2]) < 0) swap(A[1], A[2]);
    double Abox[4] = {min(A[0].x, min(A[1].x, A[2].x)) - eps, max(A[0].x, max(A[1].x, A[2].x)) + eps,
                      min(A[0].y, min(A[1].y, A[2].y)) - eps, max(A[0].y, max(A[1].y, A[2].y)) + eps};
    int i0 = cellx(Abox[0]), i1 = cellx(Abox[1]), j0 = celly(Abox[2]), j1 = celly(Abox[3]);
    size_t row0 = op->colQ.size( );
    double sa = 0;
    for (int i = i0; i <= i1; ++i)
      for (int j = j0; j <= j1; ++j)
        for (int q : bucket[i + ng*j]) {
          if (seen[q] == kn) continue;
          seen[q] = kn;
          const double *bq = &rbox[4*q];// the quick rejection: the bounding boxes do not meet
          if (bq[1] < Abox[0] || bq[0] > Abox[1] || bq[3] < Abox[2] || bq[2] > Abox[3]) continue;
          const double *p = &rbuf[6*q];
          R2 B[3] = {R2(p[0], p[1]), R2(p[2], p[3]), R2(p[4], p[5])}, C;
          double a = TriInter(A, B, C);
          if (a <= 0) continue;
          sa += a;
          op->colQ.push_back(q); op->wgt.push_back(a); op->dKT.push_back(C - rG[q]);
        }
    if (sa > 0)
      for (size_t e = row0; e < op->colQ.size( ); ++e) op->wgt[e] /= sa;
    else {// not covered by the old cells (a new border): the nearest received cell
      R2 Gk = (A[0] + A[1] + A[2])/3.;
      int qb = -1;
      double db = 1e300;
      for (int q = 0; q < nr; ++q) { double d = (rG[q].x - Gk.x)*(rG[q].x - Gk.x) + (rG[q].y - Gk.y)*(rG[q].y - Gk.y); if (d < db) { db = d; qb = q; } }
      if (qb >= 0) { op->colQ.push_back(qb); op->wgt.push_back(1.); op->dKT.push_back(R2(0., 0.)); }
    }
    op->rowBeg.push_back(op->colQ.size( ));
  }
  return op;
}

// the transfer of uo (m components, groups of components sharing a limiter) with the operator op
static void Apply(const Op &op, const KN_< double > &uo, KN< double > &u, const std::vector< int > &groups0) {
  int mpisize = 1;
  MPI_Comm comm = MPI_COMM_WORLD;
  MPI_Comm_size(comm, &mpisize);
  const int nto = op.nto;
  int m = nto ? uo.N( )/nto : 1;
  {// the number of components: the same on all the processes (a process without old cell)
    int mg = 0, ml = nto ? m : 0;
    MPI_Allreduce(&ml, &mg, 1, MPI_INT, MPI_MAX, comm);
    m = max(mg, 1);
  }
  int lerr = nto && uo.N( ) != m*nto, gerr = 0;
  MPI_Allreduce(&lerr, &gerr, 1, MPI_INT, MPI_MAX, comm);
  if (gerr) ExecError("remapP0ddmApply: uo must be P0 on the old mesh of the operator (or [P0,...,P0])");
  std::vector< int > groups(groups0);
  if (groups.empty( )) groups.assign(1, m);
  {
    int s = 0;
    for (int g : groups) { if (g < 1) ExecError("remapP0ddmApply: groups must be positive"); s += g; }
    if (s != m) ExecError("remapP0ddmApply: the sum of groups must be the number of components");
  }
  // the values and the limited slopes of the owned old cells (3 m numbers per cell)
  const int no = op.own.size( ), rs = 3*m;
  std::vector< double > vs(no*rs);
  std::vector< R2 > g(m);
  std::vector< double > umin(m), umax(m);
  for (int q = 0; q < no; ++q) {
    const int k = op.own[q];
    for (int c = 0; c < m; ++c) { g[c] = R2(0., 0.); umin[c] = umax[c] = uo[m*k + c]; }
    for (int e = op.nbBeg[q]; e < op.nbBeg[q + 1]; ++e) {
      const int j = op.nbIdx[e];
      for (int c = 0; c < m; ++c) {
        double du = uo[m*j + c] - uo[m*k + c];
        g[c] += du*op.nbC[e];
        umin[c] = min(umin[c], uo[m*j + c]); umax[c] = max(umax[c], uo[m*j + c]);
      }
    }
    for (int c0 = 0, ig = 0; ig < (int)groups.size( ); c0 += groups[ig], ++ig) {// the limiter of each group
      double a = 1.;
      for (int c = c0; c < c0 + groups[ig]; ++c)
        for (int l = 0; l < 3; ++l) {
          double dv = g[c].x*op.vOff[3*q + l].x + g[c].y*op.vOff[3*q + l].y, uk = uo[m*k + c];
          if (dv > 1e-300) a = min(a, (umax[c] - uk)/dv);
          else if (dv < -1e-300) a = min(a, (umin[c] - uk)/dv);
        }
      a = max(0., a);
      for (int c = c0; c < c0 + groups[ig]; ++c) g[c] *= a;
    }
    double *w = &vs[q*rs];
    for (int c = 0; c < m; ++c) { w[3*c] = uo[m*k + c]; w[3*c + 1] = g[c].x; w[3*c + 2] = g[c].y; }
  }
  // the exchange with the fixed lists
  std::vector< double > sbuf(max((size_t)op.sendCells.size( )*rs, (size_t)1));
  for (size_t i = 0; i < op.sendCells.size( ); ++i) std::copy(&vs[op.sendCells[i]*rs], &vs[op.sendCells[i]*rs] + rs, &sbuf[i*rs]);
  std::vector< int > sc(mpisize), sd(mpisize), rc(mpisize), rd(mpisize);
  for (int r = 0; r < mpisize; ++r) { sc[r] = rs*op.scnt[r]; sd[r] = rs*op.sdsp[r]; rc[r] = rs*op.rcnt[r]; rd[r] = rs*op.rdsp[r]; }
  std::vector< double > rbuf(max((size_t)op.rdsp[mpisize]*rs, (size_t)1));
  MPI_Alltoallv(sbuf.data( ), sc.data( ), sd.data( ), MPI_DOUBLE, rbuf.data( ), rc.data( ), rd.data( ), MPI_DOUBLE, comm);
  // the products: the exact means of the affine reconstructions on the new cells
  u.resize(m*op.ntn);
  for (int kn = 0; kn < op.ntn; ++kn)
    for (int c = 0; c < m; ++c) {
      double s = 0;
      for (int e = op.rowBeg[kn]; e < op.rowBeg[kn + 1]; ++e) {
        const double *w = &rbuf[op.colQ[e]*rs + 3*c];
        const R2 &d = op.dKT[e];
        s += op.wgt[e]*(w[0] + w[1]*d.x + w[2]*d.y);
      }
      u[m*kn + c] = s;
    }
}
}// namespace RemapDDM2

// remapP0ddm(Tho, uo[], Do[], Th, u[]) for 2d meshes: the operator built, applied once (all the components together)
static double RemapP0DDM(const pmesh &pTho, KN_< double > const &uo, KN_< double > const &Do, const pmesh &pTh, KN< double > *const &pu) {
  if (!pTho || !pTh) ExecError("remapP0ddm: a mesh is not defined");
  RemapDDM2::Op *op = RemapDDM2::Build(*pTho, Do, *pTh);
  RemapDDM2::Apply(*op, uo, *pu, std::vector< int >( ));
  delete op;
  return 0.;
}

// ============================================================================================================
// remapP1ddm(Tho, uo[], Do[], Th, u[]): the transfer of the P1 unknowns of the finite volumes on the dual mesh
// (FreeVol, eq = "advectiondm", "swtopodm", ...) from a distributed 2d mesh to an other one (domain decomposition,
// MPI_COMM_WORLD), the parallel version of remapP1 (msh3.cpp), the control volumes of builddualmesh (the dual of
// F. Bouchut, computed again here from the 2 local meshes)
//   Tho: the old local mesh (with its overlap), uo: P1 on Tho (also on the overlap: after the exchange), m components
//   [P1,...,P1] (uo[m*i+c]); Do: P1 on Tho, 1 on the vertices owned by this process (the partition of unity A.D of
//   macro_ddm for P1), 0 elsewhere; Th: the new local mesh, u: P1 on Th (all its vertices)
//   uo is reconstructed affine in each owned old control volume C_i, uo[i] + (g_i, x - G_i) (least squares on the
//   centers of gravity of the neighbours, exact for an affine function, limited: the values at the vertices of the
//   pieces of C_i between the min and the max of uo on i and its neighbours, the same limiter for all the
//   components); each process sends the pieces of its owned control volumes (the triangles (P_v, c_e, I_K), with
//   G_i, the value and the slope) to the processes whose new local mesh meets them (bounding boxes, MPI_Alltoallv);
//   u on each new control volume is the exact mean of these reconstructions (the exact intersections of the
//   pieces): the sums |C_i| u_i on the owned new control volumes are conserved exactly (each old control volume is
//   owned by one process); the overlap needs 3 layers (the control volumes of the owned vertices and of their
//   neighbours complete in the local meshes)
// ============================================================================================================
namespace RemapP1DDM2 {
using namespace RemapDDM;
// the dual of F. Bouchut (as RemapP1Bouchut of msh3.cpp): the centers I[k] of the inscribed circles, the points
// cut[3k+e] of the edges (e the edge opposite to the vertex e of k)
static void Bouchut(const Mesh &Th, KN< R2 > &I, KN< R2 > &cut) {
  I.resize(Th.nt); cut.resize(3*Th.nt);
  for (int k = 0; k < Th.nt; ++k) {
    R2 P[3] = {Th[k][0], Th[k][1], Th[k][2]};
    double l[3];
    for (int e = 0; e < 3; ++e) l[e] = R2(P[(e + 1)%3], P[(e + 2)%3]).norme( );
    I[k] = (P[0]*l[0] + P[1]*l[1] + P[2]*l[2])/(l[0] + l[1] + l[2]);
  }
  for (int k = 0; k < Th.nt; ++k)
    for (int e = 0; e < 3; ++e) {
      int ee = e, k2 = Th.ElementAdj(k, ee);
      R2 P1 = Th[k][(e + 1)%3], P2 = Th[k][(e + 2)%3];
      if (k2 < 0 || k2 == k) { cut[3*k + e] = (P1 + P2)*0.5; continue; }// boundary: the middle
      R2 E(P1, P2), D(I[k], I[k2]);
      double den = D.x*E.y - D.y*E.x;
      cut[3*k + e] = fabs(den) > 1e-300 ? I[k] + D*(((P1.x - I[k].x)*E.y - (P1.y - I[k].y)*E.x)/den) : (P1 + P2)*0.5;
    }
}
// the 6 pieces of the control volumes in the triangle k: the piece 2*l+q (q = 0, 1) belongs to the vertex l of k,
// the triangle (P_l, cut of the edge (l+1+q)%3, I_k), counterclockwise
static void Piece(const Mesh &Th, const KN< R2 > &I, const KN< R2 > &cut, int k, int p, R2 *S) {
  int l = p/2, e = (l + 1 + p%2)%3;
  S[0] = Th[k][l]; S[1] = cut[3*k + e]; S[2] = I[k];
  if (Det(S[0], S[1], S[2]) < 0) swap(S[1], S[2]);
}

}// namespace RemapP1DDM2


// ============================================================================================================
// interpP1ddm(Tho, uo[], Do[], Th, u[]): the P1 interpolation (finite elements) from a distributed 2d mesh to an
// other one (domain decomposition, MPI_COMM_WORLD), the parallel version of u = uo for P1 functions (no global mesh)
//   Tho: the old local mesh (with its overlap), uo: P1 on Tho, consistent on the overlap (after the exchange),
//   m components [P1,...,P1] (uo[m*i+c]); Do: P1 on Tho, 1 on the vertices owned by this process (the partition
//   of unity A.D of macro_ddm for P1), 0 elsewhere; Th: the new local mesh (with its overlap: all its vertices
//   get a value, no exchange needed), u: P1 on Th, m components
//   Each process sends the old triangles with an owned vertex (they cover the whole domain: the owner of a vertex
//   has all the triangles around it in its local mesh), with the values at their 3 vertices, to the processes
//   whose new local mesh meets them (bounding boxes, MPI_Alltoallv); each new vertex is located in the received
//   triangles (a grid of buckets, barycentric coordinates) and the P1 function is evaluated there (exact for a
//   function which is P1 on the old mesh, as the sequential interpolation); a new vertex outside all the received
//   triangles (a new border slightly outside the old one) takes the nearest triangle, with its barycentric
//   coordinates clamped to [0,1]
// ============================================================================================================
namespace InterpP1DDM2 {
using namespace RemapDDM;
static void Interp(const Mesh &Tho, const KN_< double > &uo, const KN_< double > &Do, const Mesh &Th, KN< double > &u) {
  int mpisize = 1;
  MPI_Comm comm = MPI_COMM_WORLD;
  MPI_Comm_size(comm, &mpisize);
  const int nvo = Tho.nv, nto = Tho.nt, nvn = Th.nv;
  int m = nvo ? uo.N( )/nvo : 1;
  {// the number of components: the same on all the processes (a process without old vertex)
    int mg = 0, ml = nvo ? m : 0;
    MPI_Allreduce(&ml, &mg, 1, MPI_INT, MPI_MAX, comm);
    m = max(mg, 1);
  }
  int lerr = (Do.N( ) != nvo) ? 1 : ((nvo && uo.N( ) != m*nvo) ? 2 : 0), gerr = 0;
  MPI_Allreduce(&lerr, &gerr, 1, MPI_INT, MPI_MAX, comm);
  if (gerr == 1) ExecError("interpP1ddm: Do must be P1 on Tho (the partition of unity of the P1 degrees of freedom)");
  if (gerr == 2) ExecError("interpP1ddm(Tho, uo[], Do[], Th, u[]): uo must be P1 on Tho (one value by vertex, or by component and vertex: [P1,...,P1])");
  // the triangles with an owned vertex: a record of 6 + 3 m numbers (the 3 vertices, the values at the vertices)
  const int ps = 6 + 3*m;
  std::vector< double > prec, pbox;
  for (int k = 0; k < nto; ++k) {
    int i0 = Tho(k, 0), i1 = Tho(k, 1), i2 = Tho(k, 2);
    if (Do[i0] < 0.5 && Do[i1] < 0.5 && Do[i2] < 0.5) continue;
    R2 P[3] = {Tho[k][0], Tho[k][1], Tho[k][2]};
    for (int s = 0; s < 3; ++s) { prec.push_back(P[s].x); prec.push_back(P[s].y); }
    for (int s = 0; s < 3; ++s) { int i = Tho(k, s); for (int c = 0; c < m; ++c) prec.push_back(uo[m*i + c]); }
    pbox.push_back(min(P[0].x, min(P[1].x, P[2].x))); pbox.push_back(max(P[0].x, max(P[1].x, P[2].x)));
    pbox.push_back(min(P[0].y, min(P[1].y, P[2].y))); pbox.push_back(max(P[0].y, max(P[1].y, P[2].y)));
  }
  const int np = pbox.size( )/4;
  // the bounding boxes of the new local meshes (all the processes)
  double bb[4] = {1e300, -1e300, 1e300, -1e300};
  for (int i = 0; i < nvn; ++i) {
    bb[0] = min(bb[0], Th(i).x); bb[1] = max(bb[1], Th(i).x);
    bb[2] = min(bb[2], Th(i).y); bb[3] = max(bb[3], Th(i).y);
  }
  // a margin: a new vertex slightly outside the old mesh must still receive the nearest old triangles
  double hmax = 0;
  for (int k = 0; k < Th.nt; ++k)
    for (int e = 0; e < 3; ++e) hmax = max(hmax, R2(Th[k][e], Th[k][(e + 1)%3]).norme( ));
  double eps = 1e-9*max(1., max(bb[1] - bb[0], bb[3] - bb[2])), mg = eps + hmax;
  if (nvn) { bb[0] -= mg; bb[1] += mg; bb[2] -= mg; bb[3] += mg; }
  std::vector< double > abb(4*mpisize);
  MPI_Allgather(bb, 4, MPI_DOUBLE, abb.data( ), 4, MPI_DOUBLE, comm);
  // the triangles which meet the box of each process, sent with MPI_Alltoallv
  std::vector< int > scnt(mpisize, 0), sdsp(mpisize, 0), rcnt(mpisize, 0), rdsp(mpisize + 1, 0);
  std::vector< double > sbuf;
  for (int r = 0; r < mpisize; ++r) {
    const double *B = &abb[4*r];
    sdsp[r] = sbuf.size( );
    for (int q = 0; q < np; ++q) {
      const double *b = &pbox[4*q];
      if (b[1] < B[0] || b[0] > B[1] || b[3] < B[2] || b[2] > B[3]) continue;
      sbuf.insert(sbuf.end( ), prec.begin( ) + q*ps, prec.begin( ) + (q + 1)*ps);
    }
    scnt[r] = sbuf.size( ) - sdsp[r];
  }
  MPI_Alltoall(scnt.data( ), 1, MPI_INT, rcnt.data( ), 1, MPI_INT, comm);
  for (int r = 0; r < mpisize; ++r) rdsp[r + 1] = rdsp[r] + rcnt[r];
  std::vector< double > rbuf(max(rdsp[mpisize], 1));
  if (sbuf.empty( )) sbuf.push_back(0.);
  MPI_Alltoallv(sbuf.data( ), scnt.data( ), sdsp.data( ), MPI_DOUBLE, rbuf.data( ), rcnt.data( ), rdsp.data( ), MPI_DOUBLE, comm);
  const int nr = rdsp[mpisize]/ps;
  // a grid of buckets on the box of the new local mesh: the received triangles in each bucket
  const int ng = max(1, int(sqrt(double(max(nr, 1)))/2) + 1);
  const double gx0 = bb[0], gy0 = bb[2], hx = max(bb[1] - bb[0], 1e-300)/ng, hy = max(bb[3] - bb[2], 1e-300)/ng;
  auto cellx = [&](double x) { return min(ng - 1, max(0, int((x - gx0)/hx))); };
  auto celly = [&](double y) { return min(ng - 1, max(0, int((y - gy0)/hy))); };
  std::vector< std::vector< int > > bucket(ng*ng);
  for (int q = 0; q < nr; ++q) {
    const double *p = &rbuf[q*ps];
    int i0 = cellx(min(p[0], min(p[2], p[4]))), i1 = cellx(max(p[0], max(p[2], p[4])));
    int j0 = celly(min(p[1], min(p[3], p[5]))), j1 = celly(max(p[1], max(p[3], p[5])));
    for (int i = i0; i <= i1; ++i) for (int j = j0; j <= j1; ++j) bucket[i + ng*j].push_back(q);
  }
  // the barycentric coordinates of X in the received triangle q; the smallest one is the "depth" of X (>= 0 inside)
  auto bary = [&](int q, const R2 &X, double *l) {
    const double *p = &rbuf[q*ps];
    R2 A(p[0], p[1]), B(p[2], p[3]), C(p[4], p[5]);
    double d = Det(A, B, C);
    if (fabs(d) < 1e-300) { l[0] = l[1] = l[2] = -1e300; return -1e300; }
    l[0] = Det(X, B, C)/d; l[1] = Det(A, X, C)/d; l[2] = 1. - l[0] - l[1];
    return min(l[0], min(l[1], l[2]));
  };
  u.resize(m*nvn);
  const double tol = 1e-10;
  std::vector< int > seen(max(nr, 1), -1);
  double l[3], lb[3];
  for (int vn = 0; vn < nvn; ++vn) {
    const R2 X = Th(vn);
    int qb = -1;
    double best = -1e300;
    // the bucket of X (it contains the triangles containing X), then for a vertex outside the old mesh rings of
    // buckets around it, up to one ring after the first triangle found
    const int ic = cellx(X.x), jc = celly(X.y);
    int lastRing = ng;
    for (int ring = 0; ring < ng; ++ring) {
      for (int i = max(0, ic - ring); i <= min(ng - 1, ic + ring); ++i)
        for (int j = max(0, jc - ring); j <= min(ng - 1, jc + ring); ++j) {
          if (max(abs(i - ic), abs(j - jc)) != ring) continue;
          for (int q : bucket[i + ng*j]) {
            if (seen[q] == vn) continue;
            seen[q] = vn;
            double dq = bary(q, X, l);
            if (dq > best) { best = dq; qb = q; lb[0] = l[0]; lb[1] = l[1]; lb[2] = l[2]; }
          }
        }
      if (best >= -tol) break;// X is in the triangle qb
      if (qb >= 0 && lastRing == ng) lastRing = ring + 1;
      if (ring >= lastRing) break;
    }
    if (qb < 0) {// no received triangle (should not happen): 0
      for (int c = 0; c < m; ++c) u[m*vn + c] = 0.;
      continue;
    }
    if (best < -tol) {// outside: the barycentric coordinates clamped to [0,1]
      double s = 0;
      for (int e = 0; e < 3; ++e) { lb[e] = max(0., lb[e]); s += lb[e]; }
      for (int e = 0; e < 3; ++e) lb[e] = s > 0 ? lb[e]/s : 1./3;
    }
    const double *w = &rbuf[qb*ps + 6];
    for (int c = 0; c < m; ++c) u[m*vn + c] = lb[0]*w[c] + lb[1]*w[m + c] + lb[2]*w[2*m + c];
  }
}
}// namespace InterpP1DDM2

// interpP1ddm(Tho, uo[], Do[], Th, u[]) for 2d meshes: all the components together
static double InterpP1DDM(const pmesh &pTho, KN_< double > const &uo, KN_< double > const &Do, const pmesh &pTh, KN< double > *const &pu) {
  if (!pTho || !pTh) ExecError("interpP1ddm: a mesh is not defined");
  InterpP1DDM2::Interp(*pTho, uo, Do, *pTh, *pu);
  return 0.;
}

// ============================================================================================================
// interpP2ddm(Vho, uo[], Do[], Vhn, u[]): the interpolation of a finite element function from a distributed 2d
// fespace to an other one (domain decomposition, MPI_COMM_WORLD), the parallel version of u = uo (no global mesh),
// for the Lagrange P1 and P2 elements and their products (for instance [P2,P2,P1,P2])
//   Vho: the old fespace (on the old local mesh, with its overlap), uo: a function of Vho, consistent on the overlap;
//   Do: P1 on the old local mesh, 1 on the vertices owned by this process (A.D of macro_ddm for P1), 0 elsewhere;
//   Vhn: the new fespace (on the new local mesh with its overlap: all its degrees of freedom get a value, no
//   exchange needed), the same components as Vho; u: the function of Vhn
//   Each process sends the old triangles with an owned vertex with, for each component, its values at the 3
//   vertices and at the 3 midpoints of the edges (P2; P1: the vertices), to the processes whose new local mesh
//   meets them (bounding boxes, MPI_Alltoallv); each degree of freedom of Vhn (a component at a vertex or at the
//   midpoint of an edge) is located in the received triangles (a grid of buckets, barycentric coordinates) and
//   the P1 or P2 function evaluated there: exact (as the sequential interpolation u = uo); a point outside all
//   the received triangles (a new border slightly outside the old one) takes the nearest triangle, with its
//   barycentric coordinates clamped to [0,1]
// ============================================================================================================
namespace InterpP2DDM2 {
using namespace RemapDDM;
using Fem2D::FESpace;
using Fem2D::FElement;
// the node of a reference point of interpolation: 0, 1, 2 the vertices, 3 + e the midpoint of the edge opposite
// to the vertex e; -1 another point (not a P1 or P2 Lagrange element)
static int RefNode(const R2 &P) {
  const double t = 1e-8;
  double l[3] = {1. - P.x - P.y, P.x, P.y};
  for (int v = 0; v < 3; ++v)
    if (fabs(l[v] - 1.) < t) return v;
  for (int e = 0; e < 3; ++e)
    if (fabs(l[e]) < t && fabs(l[(e + 1)%3] - .5) < t && fabs(l[(e + 2)%3] - .5) < t) return 3 + e;
  return -1;
}
// for each component of the fespace: 1 (P1: values at the vertices) or 2 (P2: also at the midpoints), checked
// on all the elements; for each element the list (local dof, node, component) of its degrees of freedom
static void Nodes(const FESpace &Vh, const char *name, std::vector< int > &deg, std::vector< std::vector< int > > &loc) {
  const int nc = Vh.N;
  deg.assign(nc, 1);
  loc.assign(Vh.NbOfElements, std::vector< int >( ));
  for (int k = 0; k < Vh.NbOfElements; ++k) {
    FElement K = Vh[k];
    auto ipj = K.Pi_h_ipj( );
    auto P = K.Pi_h_R2( );
    for (int a = 0; a < ipj.N( ); ++a) {
      int nd = RefNode(P[ipj[a].p]);
      if (nd < 0 || ipj[a].j < 0 || ipj[a].j >= nc)
        ExecError(string(name) + ": only the P1 and P2 Lagrange elements (and their products)");
      if (nd >= 3) deg[ipj[a].j] = 2;
      loc[k].push_back(ipj[a].i); loc[k].push_back(nd); loc[k].push_back(ipj[a].j);
    }
  }
}
static void Interp(const FESpace &Vho, const KN_< double > &uo, const KN_< double > &Do, const FESpace &Vhn, KN< double > &u) {
  int mpisize = 1;
  MPI_Comm comm = MPI_COMM_WORLD;
  MPI_Comm_size(comm, &mpisize);
  const Mesh &Tho = Vho.Th, &Th = Vhn.Th;
  const int nto = Tho.nt, nvo = Tho.nv;
  // the number of components and their degrees: the same on all the processes (a process without old element)
  std::vector< int > dego, degn;
  std::vector< std::vector< int > > loco, locn;
  Nodes(Vho, "interpP2ddm", dego, loco);
  Nodes(Vhn, "interpP2ddm", degn, locn);
  int m = Vho.N, lerr = 0, gerr = 0;
  if (Vhn.N != m) lerr = 3;
  else if (Do.N( ) != nvo) lerr = 1;
  else if (uo.N( ) != Vho.NbOfDF) lerr = 2;
  MPI_Allreduce(&lerr, &gerr, 1, MPI_INT, MPI_MAX, comm);
  if (gerr == 1) ExecError("interpP2ddm: Do must be P1 on the old mesh (the partition of unity of the P1 degrees of freedom)");
  if (gerr == 2) ExecError("interpP2ddm(Vho, uo[], Do[], Vhn, u[]): uo must be a function of Vho");
  if (gerr == 3) ExecError("interpP2ddm: Vho and Vhn must have the same components");
  {
    std::vector< int > dl(m), dg(m);
    for (int c = 0; c < m; ++c) dl[c] = max(nto ? dego[c] : 0, Th.nt ? degn[c] : 0);
    MPI_Allreduce(dl.data( ), dg.data( ), m, MPI_INT, MPI_MAX, comm);
    dego = dg;
  }
  // the triangles with an owned vertex: a record of 6 + 6 m numbers (the 3 vertices, for each component the
  // values at the 3 vertices and at the 3 midpoints)
  const int ps = 6 + 6*m;
  std::vector< double > prec, pbox, rec(ps);
  for (int k = 0; k < nto; ++k) {
    int i0 = Tho(k, 0), i1 = Tho(k, 1), i2 = Tho(k, 2);
    if (Do[i0] < 0.5 && Do[i1] < 0.5 && Do[i2] < 0.5) continue;
    R2 P[3] = {Tho[k][0], Tho[k][1], Tho[k][2]};
    for (int s = 0; s < 3; ++s) { rec[2*s] = P[s].x; rec[2*s + 1] = P[s].y; }
    std::fill(rec.begin( ) + 6, rec.end( ), 0.);
    FElement K = Vho[k];
    const std::vector< int > &L = loco[k];
    for (size_t a = 0; a < L.size( ); a += 3) rec[6 + 6*L[a + 2] + L[a + 1]] = uo[K(L[a])];
    prec.insert(prec.end( ), rec.begin( ), rec.end( ));
    pbox.push_back(min(P[0].x, min(P[1].x, P[2].x))); pbox.push_back(max(P[0].x, max(P[1].x, P[2].x)));
    pbox.push_back(min(P[0].y, min(P[1].y, P[2].y))); pbox.push_back(max(P[0].y, max(P[1].y, P[2].y)));
  }
  const int np = pbox.size( )/4;
  // the bounding boxes of the new local meshes (all the processes), with a margin (points slightly outside)
  const int nvn = Th.nv;
  double bb[4] = {1e300, -1e300, 1e300, -1e300};
  for (int i = 0; i < nvn; ++i) {
    bb[0] = min(bb[0], Th(i).x); bb[1] = max(bb[1], Th(i).x);
    bb[2] = min(bb[2], Th(i).y); bb[3] = max(bb[3], Th(i).y);
  }
  double hmax = 0;
  for (int k = 0; k < Th.nt; ++k)
    for (int e = 0; e < 3; ++e) hmax = max(hmax, R2(Th[k][e], Th[k][(e + 1)%3]).norme( ));
  double eps = 1e-9*max(1., max(bb[1] - bb[0], bb[3] - bb[2])), mg = eps + hmax;
  if (nvn) { bb[0] -= mg; bb[1] += mg; bb[2] -= mg; bb[3] += mg; }
  std::vector< double > abb(4*mpisize);
  MPI_Allgather(bb, 4, MPI_DOUBLE, abb.data( ), 4, MPI_DOUBLE, comm);
  std::vector< int > scnt(mpisize, 0), sdsp(mpisize, 0), rcnt(mpisize, 0), rdsp(mpisize + 1, 0);
  std::vector< double > sbuf;
  for (int r = 0; r < mpisize; ++r) {
    const double *B = &abb[4*r];
    sdsp[r] = sbuf.size( );
    for (int q = 0; q < np; ++q) {
      const double *b = &pbox[4*q];
      if (b[1] < B[0] || b[0] > B[1] || b[3] < B[2] || b[2] > B[3]) continue;
      sbuf.insert(sbuf.end( ), prec.begin( ) + q*ps, prec.begin( ) + (q + 1)*ps);
    }
    scnt[r] = sbuf.size( ) - sdsp[r];
  }
  MPI_Alltoall(scnt.data( ), 1, MPI_INT, rcnt.data( ), 1, MPI_INT, comm);
  for (int r = 0; r < mpisize; ++r) rdsp[r + 1] = rdsp[r] + rcnt[r];
  std::vector< double > rbuf(max(rdsp[mpisize], 1));
  if (sbuf.empty( )) sbuf.push_back(0.);
  MPI_Alltoallv(sbuf.data( ), scnt.data( ), sdsp.data( ), MPI_DOUBLE, rbuf.data( ), rcnt.data( ), rdsp.data( ), MPI_DOUBLE, comm);
  const int nr = rdsp[mpisize]/ps;
  // a grid of buckets on the box of the new local mesh: the received triangles in each bucket
  const int ng = max(1, int(sqrt(double(max(nr, 1)))/2) + 1);
  const double gx0 = bb[0], gy0 = bb[2], hx = max(bb[1] - bb[0], 1e-300)/ng, hy = max(bb[3] - bb[2], 1e-300)/ng;
  auto cellx = [&](double x) { return min(ng - 1, max(0, int((x - gx0)/hx))); };
  auto celly = [&](double y) { return min(ng - 1, max(0, int((y - gy0)/hy))); };
  std::vector< std::vector< int > > bucket(ng*ng);
  for (int q = 0; q < nr; ++q) {
    const double *p = &rbuf[q*ps];
    int i0 = cellx(min(p[0], min(p[2], p[4]))), i1 = cellx(max(p[0], max(p[2], p[4])));
    int j0 = celly(min(p[1], min(p[3], p[5]))), j1 = celly(max(p[1], max(p[3], p[5])));
    for (int i = i0; i <= i1; ++i) for (int j = j0; j <= j1; ++j) bucket[i + ng*j].push_back(q);
  }
  auto bary = [&](int q, const R2 &X, double *l) {
    const double *p = &rbuf[q*ps];
    R2 A(p[0], p[1]), B(p[2], p[3]), C(p[4], p[5]);
    double d = Det(A, B, C);
    if (fabs(d) < 1e-300) { l[0] = l[1] = l[2] = -1e300; return -1e300; }
    l[0] = Det(X, B, C)/d; l[1] = Det(A, X, C)/d; l[2] = 1. - l[0] - l[1];
    return min(l[0], min(l[1], l[2]));
  };
  // the degrees of freedom of Vhn: a point (a vertex or a midpoint of a triangle of the new mesh) and a component
  u.resize(Vhn.NbOfDF);
  u = 0.;
  std::vector< char > done(Vhn.NbOfDF, 0);
  std::vector< int > seen(max(nr, 1), -1);
  const double tol = 1e-10;
  int stamp = 0;
  double l[3], lb[3];
  for (int k = 0; k < Th.nt; ++k) {
    FElement K = Vhn[k];
    const std::vector< int > &L = locn[k];
    R2 V[3] = {Th[k][0], Th[k][1], Th[k][2]};
    int lastnd = -2, qb = -1;
    for (size_t a = 0; a < L.size( ); a += 3) {
      const int g = K(L[a]), nd = L[a + 1], c = L[a + 2];
      if (done[g]) continue;
      done[g] = 1;
      if (nd != lastnd) {// locate the point of this node (once for the components at the same point)
        lastnd = nd;
        R2 X = nd < 3 ? V[nd] : (V[(nd - 2)%3] + V[(nd - 1)%3])*0.5;
        ++stamp; qb = -1;
        double best = -1e300;
        const int ic = cellx(X.x), jc = celly(X.y);
        int lastRing = ng;
        for (int ring = 0; ring < ng; ++ring) {
          for (int i = max(0, ic - ring); i <= min(ng - 1, ic + ring); ++i)
            for (int j = max(0, jc - ring); j <= min(ng - 1, jc + ring); ++j) {
              if (max(abs(i - ic), abs(j - jc)) != ring) continue;
              for (int q : bucket[i + ng*j]) {
                if (seen[q] == stamp) continue;
                seen[q] = stamp;
                double dq = bary(q, X, l);
                if (dq > best) { best = dq; qb = q; lb[0] = l[0]; lb[1] = l[1]; lb[2] = l[2]; }
              }
            }
          if (best >= -tol) break;
          if (qb >= 0 && lastRing == ng) lastRing = ring + 1;
          if (ring >= lastRing) break;
        }
        if (qb >= 0 && best < -tol) {// outside: the barycentric coordinates clamped to [0,1]
          double s = 0;
          for (int e = 0; e < 3; ++e) { lb[e] = max(0., lb[e]); s += lb[e]; }
          for (int e = 0; e < 3; ++e) lb[e] = s > 0 ? lb[e]/s : 1./3;
        }
      }
      if (qb < 0) continue;// no received triangle (should not happen): 0
      const double *w = &rbuf[qb*ps + 6 + 6*c];
      double val;
      if (dego[c] == 1) val = lb[0]*w[0] + lb[1]*w[1] + lb[2]*w[2];
      else {
        val = 0;
        for (int e = 0; e < 3; ++e)
          val += lb[e]*(2*lb[e] - 1)*w[e] + 4*lb[(e + 1)%3]*lb[(e + 2)%3]*w[3 + e];
      }
      u[g] = val;
    }
  }
}
}// namespace InterpP2DDM2

// interpP2ddm(Vho, uo[], Do[], Vhn, u[]) for 2d fespaces (P1 and P2 Lagrange components)
static double InterpP2DDM(pfes *const &pVho, KN_< double > const &uo, KN_< double > const &Do, pfes *const &pVhn, KN< double > *const &pu) {
  if (!pVho || !pVhn || !*pVho || !*pVhn) ExecError("interpP2ddm: a fespace is not defined");
  const Fem2D::FESpace *Vho = (Fem2D::FESpace *)**pVho, *Vhn = (Fem2D::FESpace *)**pVhn;
  if (!Vho || !Vhn) ExecError("interpP2ddm: a fespace is not defined");
  InterpP2DDM2::Interp(*Vho, uo, Do, *Vhn, *pu);
  return 0.;
}

// ---- remapP0ddm for 3d meshes (mesh3): the same method with tetrahedra (the exact intersections of 2 tetrahedra:
// a new tetrahedron clipped by the 4 half-spaces of an old one, as remapP0 of msh3.cpp)
namespace RemapDDM3 {
using Fem2D::R3;
// a convex polyhedron with fixed arrays (no allocation): the intersection of 2 tetrahedra has at most 8 faces (4 + 4
// planes), each face at most 7 vertices (3, plus at most 1 per cut)
struct Poly {
  int nf;
  int nv[8];
  R3 p[8][12];
};
// the part of the convex polyhedron P where (n, x - p0) >= 0 (in place); eps: the tolerance on the distances
static void PolyClip(Poly &P, const R3 &n, const R3 &p0, double eps) {
  bool cut = false;// a vertex removed: otherwise P is unchanged (a face of P on the plane is not added twice)
  for (int f = 0; f < P.nf && !cut; ++f)
    for (int i = 0; i < P.nv[f] && !cut; ++i) cut = (n, P.p[f][i] - p0) < -eps;
  if (!cut) return;
  Poly Q;
  Q.nf = 0;
  R3 cap[96];// the points of the cut, on the plane
  int nc = 0;
  for (int f = 0; f < P.nf; ++f) {
    const int nvf = P.nv[f];
    R3 *G = Q.p[Q.nf];
    int m = 0;
    for (int i = 0; i < nvf; ++i) {
      const R3 &p = P.p[f][i], &q = P.p[f][(i + 1)%nvf];
      double dp = (n, p - p0), dq = (n, q - p0);
      if (dp >= -eps) {
        if (m < 12) G[m++] = p;
        if (dp <= eps && nc < 96) cap[nc++] = p;
      }
      if ((dp > eps && dq < -eps) || (dp < -eps && dq > eps)) {
        R3 r = p + (dp/(dp - dq))*(q - p);
        if (m < 12) G[m++] = r;
        if (nc < 96) cap[nc++] = r;
      }
    }
    if (m >= 3 && Q.nf < 8) Q.nv[Q.nf++] = m;
  }
  // the face of the cut: its points without the duplicates, ordered by their angle around their centre
  R3 C[96];
  int ncc = 0;
  for (int i = 0; i < nc; ++i) {
    bool dup = false;
    for (int j = 0; j < ncc && !dup; ++j) dup = (cap[i] - C[j]).norme2( ) <= eps*eps;
    if (!dup) C[ncc++] = cap[i];
  }
  if (ncc >= 3 && ncc <= 12 && Q.nf < 8) {
    R3 c(0., 0., 0.);
    for (int i = 0; i < ncc; ++i) c += C[i];
    c /= ncc;
    R3 e1 = C[0] - c;
    e1 /= max(e1.norme( ), 1e-300);
    R3 e2 = n ^ e1;
    e2 /= max(e2.norme( ), 1e-300);
    pair< double, int > ang[12];
    for (int i = 0; i < ncc; ++i) ang[i] = make_pair(atan2((C[i] - c, e2), (C[i] - c, e1)), i);
    sort(ang, ang + ncc);
    for (int i = 0; i < ncc; ++i) Q.p[Q.nf][i] = C[ang[i].second];
    Q.nv[Q.nf++] = ncc;
  }
  P = Q;
}
// the volume and the centroid C of the intersection of two tetrahedra A and B
static double TetInter(const R3 *A, const R3 *B, R3 &C) {
  static const int fv[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};// the face opposite to each vertex
  Poly P;
  P.nf = 4;
  for (int f = 0; f < 4; ++f) {
    P.nv[f] = 3;
    for (int j = 0; j < 3; ++j) P.p[f][j] = A[fv[f][j]];
  }
  double h = 0;
  for (int i = 0; i < 4; ++i)
    for (int j = i + 1; j < 4; ++j) h = max(h, (A[i] - A[j]).norme( ));
  const double eps = 1e-12*h;
  for (int f = 0; f < 4 && P.nf >= 4; ++f) {
    const R3 &a = B[fv[f][0]], &b = B[fv[f][1]], &c = B[fv[f][2]];
    R3 n = (b - a) ^ (c - a);
    if ((n, B[f] - a) < 0) n = -n;// inward: towards the opposite vertex
    n /= max(n.norme( ), 1e-300);
    PolyClip(P, n, a, eps);
  }
  C = A[0];
  if (P.nf < 4) return 0.;
  R3 O(0., 0., 0.);
  int no = 0;
  for (int f = 0; f < P.nf; ++f)
    for (int i = 0; i < P.nv[f]; ++i) O += P.p[f][i], no++;
  O /= no;// inside the convex polyhedron: the tetrahedra (O, face triangle) have positive volumes
  double v = 0;
  R3 c(0., 0., 0.);
  for (int f = 0; f < P.nf; ++f)
    for (int i = 1; i + 1 < P.nv[f]; ++i) {
      const R3 &p0 = P.p[f][0], &p1 = P.p[f][i], &p2 = P.p[f][i + 1];
      double vt = fabs(((p1 - p0) ^ (p2 - p0), O - p0))/6.;
      v += vt;
      c += (O + p0 + p1 + p2)*(vt/4.);
    }
  if (v > 0) C = c/v;
  return v;
}
}// namespace RemapDDM3

// ---- the transfer operator of remapP0ddm in 3d, built once and applied to several vectors
//   u_new(K) = sum_T w_KT (u_T + alpha_T g_T . d_KT), w_KT = |K n T|/|K n Tho|, d_KT = C_KT - G_T: the geometry (the
//   expensive part: the intersections of the tetrahedra) does not depend on u; g_T = sum_j c_Tj (u_j - u_T) (least
//   squares, linear in u), alpha_T the limiter (Barth-Jespersen, the same for the components of a group): local, cheap
//   remapP0ddmBuild(Tho, Do[], Th, R): the geometry, the coefficients of the slopes and the lists of the exchanges
//   (R: an integer, the number of the operator; a new build on the same R frees the old one)
//   remapP0ddmApply(R, uo[], u[] [, groups]): the slopes, the limiter, the exchange of the values and slopes of the owned
//   old cells (fixed lists), the products; uo: m components [P0,...,P0] (uo[m*k+c]); groups: the numbers of
//   consecutive components which share a limiter (default: all the m components together, as remapP0ddm)
//   remapP0ddmFree(R): frees the operator
namespace RemapDDM3 {
struct Op {
  int nto, ntn;// the numbers of cells of the old and new local meshes
  int nvk = 4;// the number of vertices of a cell (4: mesh3, 3: meshS)
  std::vector< int > own;// the owned old cells
  std::vector< int > nbBeg, nbIdx;// per owned cell: its neighbours (the cells which share a vertex) and
  std::vector< R3 > nbC;// the coefficients of the slope: g = sum_j nbC_j (u_j - u_k)
  std::vector< R3 > vOff;// per owned cell: its nvk vertices minus its barycentre (the limiter)
  std::vector< int > scnt, sdsp, sendCells;// per process: the owned cells sent (indices in own)
  std::vector< int > rcnt, rdsp;// per process: the number of the received cells
  std::vector< int > rowBeg, colQ;// per new cell: the received cells which meet it,
  std::vector< double > wgt;// the weights |K n T|/|K n Tho| and
  std::vector< R3 > dKT;// the vectors C_KT - G_T
  std::vector< double > volo, voln;// meshS: the areas of the owned old cells (in own) and of the owned new cells (0 for
                                   // the other cells, Dn): the correction of the mass; empty in 3d
};

static Op *Build(const Fem2D::Mesh3 &Tho, const KN_< double > &Do, const Fem2D::Mesh3 &Th) {
  int mpirank = 0, mpisize = 1;
  MPI_Comm comm = MPI_COMM_WORLD;
  MPI_Comm_rank(comm, &mpirank);
  MPI_Comm_size(comm, &mpisize);
  const int nto = Tho.nt, nvo = Tho.nv;
  int lerr = Do.N( ) != nto, gerr = 0;
  MPI_Allreduce(&lerr, &gerr, 1, MPI_INT, MPI_MAX, comm);
  if (gerr) ExecError("remapP0ddm: Do must be P0 on Tho");
  Op *op = new Op;
  op->nto = nto; op->ntn = Th.nt;
  // the tetrahedra around each vertex (CSR) and the barycentres
  KN< int > vbeg(nvo + 1), vtet(4*nto);
  vbeg = 0;
  for (int k = 0; k < nto; ++k) for (int l = 0; l < 4; ++l) vbeg[Tho(k, l) + 1]++;
  for (int i = 0; i < nvo; ++i) vbeg[i + 1] += vbeg[i];
  {
    KN< int > fill(nvo);
    fill = 0;
    for (int k = 0; k < nto; ++k) for (int l = 0; l < 4; ++l) { int i = Tho(k, l); vtet[vbeg[i] + fill[i]++] = k; }
  }
  KN< R3 > G(nto);
  for (int k = 0; k < nto; ++k) G[k] = (R3(Tho[k][0]) + R3(Tho[k][1]) + R3(Tho[k][2]) + R3(Tho[k][3]))/4.;
  // the owned old cells: the coefficients of their slopes, their geometry records (4 vertices) and bounding boxes
  std::vector< double > geo, obox;
  {
    KN< int > mark(nto);
    mark = -1;
    std::vector< int > nb;
    op->nbBeg.push_back(0);
    for (int k = 0; k < nto; ++k) {
      if (Do[k] < 0.5) continue;
      op->own.push_back(k);
      nb.clear( );
      mark[k] = k;
      for (int l = 0; l < 4; ++l) {
        int i = Tho(k, l);
        for (int p = vbeg[i]; p < vbeg[i + 1]; ++p) if (mark[vtet[p]] != k) { mark[vtet[p]] = k; nb.push_back(vtet[p]); }
      }
      double M[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
      for (size_t q = 0; q < nb.size( ); ++q) {
        R3 d = G[nb[q]] - G[k];
        double w = 1./(d, d), dd[3] = {d.x, d.y, d.z};
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) M[a][b] += w*dd[a]*dd[b];
      }
      double I[3][3];// the inverse of M (cofactors)
      I[0][0] = M[1][1]*M[2][2] - M[1][2]*M[2][1]; I[0][1] = M[0][2]*M[2][1] - M[0][1]*M[2][2]; I[0][2] = M[0][1]*M[1][2] - M[0][2]*M[1][1];
      I[1][0] = M[1][2]*M[2][0] - M[1][0]*M[2][2]; I[1][1] = M[0][0]*M[2][2] - M[0][2]*M[2][0]; I[1][2] = M[0][2]*M[1][0] - M[0][0]*M[1][2];
      I[2][0] = M[1][0]*M[2][1] - M[1][1]*M[2][0]; I[2][1] = M[0][1]*M[2][0] - M[0][0]*M[2][1]; I[2][2] = M[0][0]*M[1][1] - M[0][1]*M[1][0];
      double dt = M[0][0]*I[0][0] + M[0][1]*I[1][0] + M[0][2]*I[2][0], tr = M[0][0] + M[1][1] + M[2][2];
      if (nb.size( ) >= 3 && dt > 1e-12*tr*tr*tr)// otherwise no slope (no neighbour stored)
        for (size_t q = 0; q < nb.size( ); ++q) {
          R3 d = G[nb[q]] - G[k];
          double w = 1./(d, d);
          op->nbIdx.push_back(nb[q]);
          op->nbC.push_back(R3((I[0][0]*d.x + I[0][1]*d.y + I[0][2]*d.z)*w/dt, (I[1][0]*d.x + I[1][1]*d.y + I[1][2]*d.z)*w/dt,
                               (I[2][0]*d.x + I[2][1]*d.y + I[2][2]*d.z)*w/dt));
        }
      op->nbBeg.push_back(op->nbIdx.size( ));
      double b[6] = {1e300, -1e300, 1e300, -1e300, 1e300, -1e300};
      for (int l = 0; l < 4; ++l) {
        R3 P(Tho[k][l]);
        op->vOff.push_back(P - G[k]);
        geo.push_back(P.x); geo.push_back(P.y); geo.push_back(P.z);
        b[0] = min(b[0], P.x); b[1] = max(b[1], P.x); b[2] = min(b[2], P.y); b[3] = max(b[3], P.y);
        b[4] = min(b[4], P.z); b[5] = max(b[5], P.z);
      }
      obox.insert(obox.end( ), b, b + 6);
    }
  }
  // the bounding boxes of the new local meshes (all the processes)
  double bb[6] = {1e300, -1e300, 1e300, -1e300, 1e300, -1e300};
  for (int i = 0; i < Th.nv; ++i) {
    bb[0] = min(bb[0], Th(i).x); bb[1] = max(bb[1], Th(i).x);
    bb[2] = min(bb[2], Th(i).y); bb[3] = max(bb[3], Th(i).y);
    bb[4] = min(bb[4], Th(i).z); bb[5] = max(bb[5], Th(i).z);
  }
  double eps = 1e-9*max(1., max(bb[1] - bb[0], max(bb[3] - bb[2], bb[5] - bb[4])));
  if (Th.nv) for (int d = 0; d < 3; ++d) { bb[2*d] -= eps; bb[2*d + 1] += eps; }
  std::vector< double > abb(6*mpisize);
  MPI_Allgather(bb, 6, MPI_DOUBLE, abb.data( ), 6, MPI_DOUBLE, comm);
  // the lists of the exchanges: the owned old cells which meet the box of each process
  const int no = op->own.size( );
  op->scnt.assign(mpisize, 0); op->sdsp.assign(mpisize + 1, 0);
  for (int r = 0; r < mpisize; ++r) {
    const double *B = &abb[6*r];
    op->sdsp[r] = op->sendCells.size( );
    for (int q = 0; q < no; ++q) {
      const double *b = &obox[6*q];
      if (b[1] < B[0] || b[0] > B[1] || b[3] < B[2] || b[2] > B[3] || b[5] < B[4] || b[4] > B[5]) continue;
      op->sendCells.push_back(q);
    }
    op->scnt[r] = op->sendCells.size( ) - op->sdsp[r];
  }
  op->sdsp[mpisize] = op->sendCells.size( );
  op->rcnt.assign(mpisize, 0); op->rdsp.assign(mpisize + 1, 0);
  MPI_Alltoall(op->scnt.data( ), 1, MPI_INT, op->rcnt.data( ), 1, MPI_INT, comm);
  for (int r = 0; r < mpisize; ++r) op->rdsp[r + 1] = op->rdsp[r] + op->rcnt[r];
  const int nr = op->rdsp[mpisize];
  // the geometry of the cells sent (12 coordinates per cell)
  std::vector< double > sbuf;
  for (int q : op->sendCells) sbuf.insert(sbuf.end( ), geo.begin( ) + 12*q, geo.begin( ) + 12*q + 12);
  std::vector< int > sc(mpisize), sd(mpisize), rc(mpisize), rd(mpisize);
  for (int r = 0; r < mpisize; ++r) { sc[r] = 12*op->scnt[r]; sd[r] = 12*op->sdsp[r]; rc[r] = 12*op->rcnt[r]; rd[r] = 12*op->rdsp[r]; }
  std::vector< double > rbuf(max(12*nr, 1));
  MPI_Alltoallv(sbuf.data( ), sc.data( ), sd.data( ), MPI_DOUBLE, rbuf.data( ), rc.data( ), rd.data( ), MPI_DOUBLE, comm);
  // a grid of buckets on the box of the new local mesh: the received cells in each bucket
  const int ng = max(1, int(cbrt(double(max(nr, 1)))/2) + 1);
  double h[3];
  for (int d = 0; d < 3; ++d) h[d] = max(bb[2*d + 1] - bb[2*d], 1e-300)/ng;
  auto cell = [&](double x, int d) { return min(ng - 1, max(0, int((x - bb[2*d])/h[d]))); };
  std::vector< std::vector< int > > bucket(ng*ng*ng);
  std::vector< R3 > rG(nr);
  std::vector< double > rbox(6*max(nr, 1));// the bounding boxes of the received cells (the quick rejection)
  for (int q = 0; q < nr; ++q) {
    const double *p = &rbuf[12*q];
    rG[q] = R3((p[0] + p[3] + p[6] + p[9])/4., (p[1] + p[4] + p[7] + p[10])/4., (p[2] + p[5] + p[8] + p[11])/4.);
    int i0[3], i1[3];
    for (int d = 0; d < 3; ++d) {
      double lo = min(min(p[d], p[3 + d]), min(p[6 + d], p[9 + d])), hi = max(max(p[d], p[3 + d]), max(p[6 + d], p[9 + d]));
      rbox[6*q + 2*d] = lo; rbox[6*q + 2*d + 1] = hi;
      i0[d] = cell(lo, d); i1[d] = cell(hi, d);
    }
    for (int i = i0[0]; i <= i1[0]; ++i) for (int j = i0[1]; j <= i1[1]; ++j) for (int l = i0[2]; l <= i1[2]; ++l)
      bucket[i + ng*(j + ng*l)].push_back(q);
  }
  // the intersections: per new cell, the received cells which meet it, the weights and the vectors C - G
  std::vector< int > seen(nr, -1);
  op->rowBeg.assign(1, 0);
  for (int kn = 0; kn < Th.nt; ++kn) {
    R3 A[4] = {Th[kn][0], Th[kn][1], Th[kn][2], Th[kn][3]};
    const double vK = Th[kn].mesure( );
    int i0[3], i1[3];
    double Abox[6];
    for (int d = 0; d < 3; ++d) {
      double c0 = d == 0 ? A[0].x : d == 1 ? A[0].y : A[0].z, lo = c0, hi = c0;
      for (int l = 1; l < 4; ++l) { double c = d == 0 ? A[l].x : d == 1 ? A[l].y : A[l].z; lo = min(lo, c); hi = max(hi, c); }
      Abox[2*d] = lo - eps; Abox[2*d + 1] = hi + eps;
      i0[d] = cell(lo, d); i1[d] = cell(hi, d);
    }
    size_t row0 = op->colQ.size( );
    double sv = 0;
    for (int i = i0[0]; i <= i1[0]; ++i)
      for (int j = i0[1]; j <= i1[1]; ++j)
        for (int l = i0[2]; l <= i1[2]; ++l)
          for (int q : bucket[i + ng*(j + ng*l)]) {
            if (seen[q] == kn) continue;
            seen[q] = kn;
            const double *bq = &rbox[6*q];// the quick rejection: the bounding boxes do not meet
            if (bq[1] < Abox[0] || bq[0] > Abox[1] || bq[3] < Abox[2] || bq[2] > Abox[3] || bq[5] < Abox[4] || bq[4] > Abox[5]) continue;
            const double *p = &rbuf[12*q];
            R3 B[4] = {R3(p[0], p[1], p[2]), R3(p[3], p[4], p[5]), R3(p[6], p[7], p[8]), R3(p[9], p[10], p[11])}, C;
            double v = TetInter(A, B, C);
            if (v <= 1e-14*vK) continue;
            sv += v;
            op->colQ.push_back(q); op->wgt.push_back(v); op->dKT.push_back(C - rG[q]);
          }
    if (sv > 0)
      for (size_t e = row0; e < op->colQ.size( ); ++e) op->wgt[e] /= sv;
    else {// not covered by the old cells (a new border): the nearest received cell
      R3 Gk = (A[0] + A[1] + A[2] + A[3])/4.;
      int qb = -1;
      double db = 1e300;
      for (int q = 0; q < nr; ++q) { double d = (rG[q] - Gk).norme2( ); if (d < db) { db = d; qb = q; } }
      if (qb >= 0) { op->colQ.push_back(qb); op->wgt.push_back(1.); op->dKT.push_back(R3(0., 0., 0.)); }
    }
    op->rowBeg.push_back(op->colQ.size( ));
  }
  return op;
}

// the transfer of uo (m components, groups of components sharing a limiter) with the operator op
static void Apply(const Op &op, const KN_< double > &uo, KN< double > &u, const std::vector< int > &groups0) {
  int mpisize = 1;
  MPI_Comm comm = MPI_COMM_WORLD;
  MPI_Comm_size(comm, &mpisize);
  const int nto = op.nto;
  int m = nto ? uo.N( )/nto : 1;
  {// the number of components: the same on all the processes (a process without old cell)
    int mg = 0, ml = nto ? m : 0;
    MPI_Allreduce(&ml, &mg, 1, MPI_INT, MPI_MAX, comm);
    m = max(mg, 1);
  }
  int lerr = nto && uo.N( ) != m*nto, gerr = 0;
  MPI_Allreduce(&lerr, &gerr, 1, MPI_INT, MPI_MAX, comm);
  if (gerr) ExecError("remapP0ddmApply: uo must be P0 on the old mesh of the operator (or [P0,...,P0])");
  std::vector< int > groups(groups0);
  if (groups.empty( )) groups.assign(1, m);
  {
    int s = 0;
    for (int g : groups) { if (g < 1) ExecError("remapP0ddmApply: groups must be positive"); s += g; }
    if (s != m) ExecError("remapP0ddmApply: the sum of groups must be the number of components");
  }
  // the values and the limited slopes of the owned old cells (4 m numbers per cell)
  const int no = op.own.size( ), rs = 4*m;
  std::vector< double > vs(no*rs);
  std::vector< R3 > g(m);
  std::vector< double > umin(m), umax(m);
  for (int q = 0; q < no; ++q) {
    const int k = op.own[q];
    for (int c = 0; c < m; ++c) { g[c] = R3(0., 0., 0.); umin[c] = umax[c] = uo[m*k + c]; }
    for (int e = op.nbBeg[q]; e < op.nbBeg[q + 1]; ++e) {
      const int j = op.nbIdx[e];
      for (int c = 0; c < m; ++c) {
        double du = uo[m*j + c] - uo[m*k + c];
        g[c] += du*op.nbC[e];
        umin[c] = min(umin[c], uo[m*j + c]); umax[c] = max(umax[c], uo[m*j + c]);
      }
    }
    for (int c0 = 0, ig = 0; ig < (int)groups.size( ); c0 += groups[ig], ++ig) {// the limiter of each group
      double a = 1.;
      for (int c = c0; c < c0 + groups[ig]; ++c)
        for (int l = 0; l < op.nvk; ++l) {
          double dv = (g[c], op.vOff[op.nvk*q + l]), uk = uo[m*k + c];
          if (dv > 1e-300) a = min(a, (umax[c] - uk)/dv);
          else if (dv < -1e-300) a = min(a, (umin[c] - uk)/dv);
        }
      a = max(0., a);
      for (int c = c0; c < c0 + groups[ig]; ++c) g[c] *= a;
    }
    double *w = &vs[q*rs];
    for (int c = 0; c < m; ++c) { w[4*c] = uo[m*k + c]; w[4*c + 1] = g[c].x; w[4*c + 2] = g[c].y; w[4*c + 3] = g[c].z; }
  }
  // the exchange with the fixed lists
  std::vector< double > sbuf(max((size_t)op.sendCells.size( )*rs, (size_t)1));
  for (size_t i = 0; i < op.sendCells.size( ); ++i) std::copy(&vs[op.sendCells[i]*rs], &vs[op.sendCells[i]*rs] + rs, &sbuf[i*rs]);
  std::vector< int > sc(mpisize), sd(mpisize), rc(mpisize), rd(mpisize);
  for (int r = 0; r < mpisize; ++r) { sc[r] = rs*op.scnt[r]; sd[r] = rs*op.sdsp[r]; rc[r] = rs*op.rcnt[r]; rd[r] = rs*op.rdsp[r]; }
  std::vector< double > rbuf(max((size_t)op.rdsp[mpisize]*rs, (size_t)1));
  MPI_Alltoallv(sbuf.data( ), sc.data( ), sd.data( ), MPI_DOUBLE, rbuf.data( ), rc.data( ), rd.data( ), MPI_DOUBLE, comm);
  // the products: the exact means of the affine reconstructions on the new cells
  u.resize(m*op.ntn);
  for (int kn = 0; kn < op.ntn; ++kn)
    for (int c = 0; c < m; ++c) {
      double s = 0;
      for (int e = op.rowBeg[kn]; e < op.rowBeg[kn + 1]; ++e) {
        const double *w = &rbuf[op.colQ[e]*rs + 4*c];
        const R3 &d = op.dKT[e];
        s += op.wgt[e]*(w[0] + w[1]*d.x + w[2]*d.y + w[3]*d.z);
      }
      u[m*kn + c] = s;
    }
  if (op.nvk == 3) {// meshS (the same on all the processes): the same correction on all the new cells
    std::vector< double > loc(2*m + 1, 0.), glo(2*m + 1);// the old masses, the new masses, the new area (global sums)
    for (int q = 0; q < no; ++q) for (int c = 0; c < m; ++c) loc[c] += op.volo[q]*uo[m*op.own[q] + c];
    for (int kn = 0; kn < op.ntn; ++kn) {
      for (int c = 0; c < m; ++c) loc[m + c] += op.voln[kn]*u[m*kn + c];
      loc[2*m] += op.voln[kn];
    }
    MPI_Allreduce(loc.data( ), glo.data( ), 2*m + 1, MPI_DOUBLE, MPI_SUM, comm);
    for (int c = 0; c < m; ++c) {
      const double du = glo[2*m] > 0 ? (glo[c] - glo[m + c])/glo[2*m] : 0.;
      for (int kn = 0; kn < op.ntn; ++kn) u[m*kn + c] += du;
    }
  }
}
}// namespace RemapDDM3

// ---- the transfer operator of remapP0ddm for surface meshes (meshS): the parallel version of remapP0 on a meshS
//   (msh3.cpp, RemapP0BuildS) with the operator and the Apply of the 3d version (nvk = 3)
//   the slopes in the tangent plane of each owned old triangle (least squares on the barycentres of the triangles which
//   share a vertex, projected on its plane); each owned old triangle is sent to the processes whose new local mesh
//   meets its box widened by a margin (the 2 discrete surfaces differ); a new triangle K and an old triangle T (normals
//   at less than 60 degrees): T projected on the plane of K and clipped by K (TriInter)
//   u on K is the mean of the reconstructions on its pieces (the weights |piece|/sum of the pieces of K: exact for a
//   constant, an affine relation between the components of a group, H + zb = c, stays exact); the 2 discrete
//   surfaces differ (their areas), so the mass of each component is then corrected by the same value on all the new
//   cells, (M_old - M_new)/|Th| (global sums: the owned old cells, Do, and the owned new cells, Dn, the partition of
//   unity of the new mesh): the mass is conserved exactly and a lake at rest H + zb stays at rest
namespace RemapDDMS {
using Fem2D::R2;
using Fem2D::R3;
static RemapDDM3::Op *Build(const Fem2D::MeshS &Tho, const KN_< double > &Do, const Fem2D::MeshS &Th, const KN_< double > &Dn) {
  int mpisize = 1;
  MPI_Comm comm = MPI_COMM_WORLD;
  MPI_Comm_size(comm, &mpisize);
  const int nto = Tho.nt, nvo = Tho.nv;
  int lerr = Do.N( ) != nto || Dn.N( ) != Th.nt, gerr = 0;
  MPI_Allreduce(&lerr, &gerr, 1, MPI_INT, MPI_MAX, comm);
  if (gerr) ExecError("remapP0ddm (meshS): Do must be P0 on Tho and Dn P0 on Th");
  RemapDDM3::Op *op = new RemapDDM3::Op;
  op->nto = nto; op->ntn = Th.nt; op->nvk = 3;
  // the triangles around each vertex (CSR), the barycentres, the normals and the bases of the planes
  KN< int > vbeg(nvo + 1), vtri(3*nto);
  vbeg = 0;
  for (int k = 0; k < nto; ++k) for (int l = 0; l < 3; ++l) vbeg[Tho(k, l) + 1]++;
  for (int i = 0; i < nvo; ++i) vbeg[i + 1] += vbeg[i];
  {
    KN< int > fill(nvo);
    fill = 0;
    for (int k = 0; k < nto; ++k) for (int l = 0; l < 3; ++l) { int i = Tho(k, l); vtri[vbeg[i] + fill[i]++] = k; }
  }
  KN< R3 > G(nto), E1(nto), E2(nto);
  for (int k = 0; k < nto; ++k) {
    R3 P0(Tho[k][0]), P1(Tho[k][1]), P2(Tho[k][2]);
    G[k] = (P0 + P1 + P2)/3.;
    R3 n = (P1 - P0) ^ (P2 - P0);
    n = n/max(n.norme( ), 1e-300);
    R3 e1 = P1 - P0;
    E1[k] = e1/max(e1.norme( ), 1e-300);
    E2[k] = n ^ E1[k];
  }
  // the owned old cells: the coefficients of their slopes, the vertices minus the barycentre, the geometry (9 numbers)
  std::vector< double > geo, obox;
  double hmaxo = 0;
  {
    KN< int > mark(nto);
    mark = -1;
    std::vector< int > nb;
    op->nbBeg.push_back(0);
    for (int k = 0; k < nto; ++k) {
      if (Do[k] < 0.5) continue;
      op->own.push_back(k);
      nb.clear( );
      mark[k] = k;
      for (int l = 0; l < 3; ++l) {
        int i = Tho(k, l);
        for (int p = vbeg[i]; p < vbeg[i + 1]; ++p) if (mark[vtri[p]] != k) { mark[vtri[p]] = k; nb.push_back(vtri[p]); }
      }
      double m11 = 0, m12 = 0, m22 = 0;
      for (size_t q = 0; q < nb.size( ); ++q) {
        R3 d3 = G[nb[q]] - G[k];
        double dx = (d3, E1[k]), dy = (d3, E2[k]), w = 1./max(dx*dx + dy*dy, 1e-300);
        m11 += w*dx*dx; m12 += w*dx*dy; m22 += w*dy*dy;
      }
      double dt = m11*m22 - m12*m12;
      if (nb.size( ) >= 2 && dt > 1e-12*(m11 + m22)*(m11 + m22))// otherwise no slope
        for (size_t q = 0; q < nb.size( ); ++q) {
          R3 d3 = G[nb[q]] - G[k];
          double dx = (d3, E1[k]), dy = (d3, E2[k]), w = 1./max(dx*dx + dy*dy, 1e-300);
          op->nbIdx.push_back(nb[q]);
          op->nbC.push_back(((m22*dx - m12*dy)*w/dt)*E1[k] + ((m11*dy - m12*dx)*w/dt)*E2[k]);
        }
      op->nbBeg.push_back(op->nbIdx.size( ));
      double b[6] = {1e300, -1e300, 1e300, -1e300, 1e300, -1e300};
      for (int l = 0; l < 3; ++l) {
        R3 P(Tho[k][l]);
        op->vOff.push_back(P - G[k]);
        geo.push_back(P.x); geo.push_back(P.y); geo.push_back(P.z);
        b[0] = min(b[0], P.x); b[1] = max(b[1], P.x); b[2] = min(b[2], P.y); b[3] = max(b[3], P.y);
        b[4] = min(b[4], P.z); b[5] = max(b[5], P.z);
        hmaxo = max(hmaxo, (R3(Tho[k][(l + 1)%3]) - P).norme( ));
      }
      obox.insert(obox.end( ), b, b + 6);
    }
  }
  double hg;
  MPI_Allreduce(&hmaxo, &hg, 1, MPI_DOUBLE, MPI_MAX, comm);
  const double margin = 0.25*hg;// the distance between the 2 discrete surfaces is much smaller than the triangles
  // the bounding boxes of the new local meshes, widened by the margin (all the processes)
  double bb[6] = {1e300, -1e300, 1e300, -1e300, 1e300, -1e300};
  for (int i = 0; i < Th.nv; ++i) {
    bb[0] = min(bb[0], Th(i).x); bb[1] = max(bb[1], Th(i).x);
    bb[2] = min(bb[2], Th(i).y); bb[3] = max(bb[3], Th(i).y);
    bb[4] = min(bb[4], Th(i).z); bb[5] = max(bb[5], Th(i).z);
  }
  if (Th.nv) for (int d = 0; d < 3; ++d) { bb[2*d] -= margin; bb[2*d + 1] += margin; }
  std::vector< double > abb(6*mpisize);
  MPI_Allgather(bb, 6, MPI_DOUBLE, abb.data( ), 6, MPI_DOUBLE, comm);
  // the lists of the exchanges: the owned old cells which meet the box of each process
  const int no = op->own.size( );
  op->scnt.assign(mpisize, 0); op->sdsp.assign(mpisize + 1, 0);
  for (int r = 0; r < mpisize; ++r) {
    const double *B = &abb[6*r];
    op->sdsp[r] = op->sendCells.size( );
    for (int q = 0; q < no; ++q) {
      const double *b = &obox[6*q];
      if (b[1] < B[0] || b[0] > B[1] || b[3] < B[2] || b[2] > B[3] || b[5] < B[4] || b[4] > B[5]) continue;
      op->sendCells.push_back(q);
    }
    op->scnt[r] = op->sendCells.size( ) - op->sdsp[r];
  }
  op->sdsp[mpisize] = op->sendCells.size( );
  op->rcnt.assign(mpisize, 0); op->rdsp.assign(mpisize + 1, 0);
  MPI_Alltoall(op->scnt.data( ), 1, MPI_INT, op->rcnt.data( ), 1, MPI_INT, comm);
  for (int r = 0; r < mpisize; ++r) op->rdsp[r + 1] = op->rdsp[r] + op->rcnt[r];
  const int nr = op->rdsp[mpisize];
  // the geometry of the cells sent (9 coordinates per cell)
  std::vector< double > sbuf;
  for (int q : op->sendCells) sbuf.insert(sbuf.end( ), geo.begin( ) + 9*q, geo.begin( ) + 9*q + 9);
  std::vector< int > sc(mpisize), sd(mpisize), rc(mpisize), rd(mpisize);
  for (int r = 0; r < mpisize; ++r) { sc[r] = 9*op->scnt[r]; sd[r] = 9*op->sdsp[r]; rc[r] = 9*op->rcnt[r]; rd[r] = 9*op->rdsp[r]; }
  std::vector< double > rbuf(max(9*nr, 1));
  MPI_Alltoallv(sbuf.data( ), sc.data( ), sd.data( ), MPI_DOUBLE, rbuf.data( ), rc.data( ), rd.data( ), MPI_DOUBLE, comm);
  // the received cells: barycentres, normals, areas, boxes (widened by the margin), in a grid of buckets on the box of
  // the new local mesh
  std::vector< R3 > rG(nr), rN(nr);
  std::vector< double > rbox(6*max(nr, 1));
  const int ng = max(1, int(cbrt(double(max(nr, 1)))/2) + 1);
  double h[3];
  for (int d = 0; d < 3; ++d) h[d] = max(bb[2*d + 1] - bb[2*d], 1e-300)/ng;
  auto cell = [&](double x, int d) { return min(ng - 1, max(0, int((x - bb[2*d])/h[d]))); };
  std::vector< std::vector< int > > bucket(ng*ng*ng);
  for (int q = 0; q < nr; ++q) {
    const double *p = &rbuf[9*q];
    R3 P0(p[0], p[1], p[2]), P1(p[3], p[4], p[5]), P2(p[6], p[7], p[8]);
    rG[q] = (P0 + P1 + P2)/3.;
    R3 n = (P1 - P0) ^ (P2 - P0);
    rN[q] = n/max(n.norme( ), 1e-300);
    int i0[3], i1[3];
    for (int d = 0; d < 3; ++d) {
      double lo = min(p[d], min(p[3 + d], p[6 + d])) - margin, hi = max(p[d], max(p[3 + d], p[6 + d])) + margin;
      rbox[6*q + 2*d] = lo; rbox[6*q + 2*d + 1] = hi;
      i0[d] = cell(lo, d); i1[d] = cell(hi, d);
    }
    for (int i = i0[0]; i <= i1[0]; ++i) for (int j = i0[1]; j <= i1[1]; ++j) for (int l = i0[2]; l <= i1[2]; ++l)
      bucket[i + ng*(j + ng*l)].push_back(q);
  }
  // the pieces: per new triangle, the received triangles met, the areas of the pieces and their centroids minus G_T
  std::vector< int > seen(nr, -1);
  std::vector< double > area;// the area of each piece (< 0: the nearest received triangle, K not covered)
  op->rowBeg.assign(1, 0);
  for (int kn = 0; kn < Th.nt; ++kn) {
    R3 A0(Th[kn][0]), A1(Th[kn][1]), A2(Th[kn][2]);
    R3 nK = (A1 - A0) ^ (A2 - A0);
    nK = nK/max(nK.norme( ), 1e-300);
    R3 f1 = A1 - A0;
    f1 = f1/max(f1.norme( ), 1e-300);
    R3 f2 = nK ^ f1;
    R2 A[3] = {R2(0., 0.), R2((A1 - A0, f1), (A1 - A0, f2)), R2((A2 - A0, f1), (A2 - A0, f2))};// counterclockwise
    double lo[3], hi[3];
    for (int d = 0; d < 3; ++d) { lo[d] = min(A0[d], min(A1[d], A2[d])); hi[d] = max(A0[d], max(A1[d], A2[d])); }
    int i0[3], i1[3];
    for (int d = 0; d < 3; ++d) { i0[d] = cell(lo[d], d); i1[d] = cell(hi[d], d); }
    size_t row0 = op->colQ.size( );
    for (int i = i0[0]; i <= i1[0]; ++i)
      for (int j = i0[1]; j <= i1[1]; ++j)
        for (int l = i0[2]; l <= i1[2]; ++l)
          for (int q : bucket[i + ng*(j + ng*l)]) {
            if (seen[q] == kn) continue;
            seen[q] = kn;
            const double *b = &rbox[6*q];
            if (b[1] < lo[0] || b[0] > hi[0] || b[3] < lo[1] || b[2] > hi[1] || b[5] < lo[2] || b[4] > hi[2]) continue;
            if ((nK, rN[q]) < 0.5) continue;// not the same part of the surface
            const double *p = &rbuf[9*q];
            R2 B[3];
            for (int m = 0; m < 3; ++m) { R3 P = R3(p[3*m], p[3*m + 1], p[3*m + 2]) - A0; B[m] = R2((P, f1), (P, f2)); }
            if (RemapDDM::Det(B[0], B[1], B[2]) < 0) std::swap(B[1], B[2]);
            R2 C;
            double a = RemapDDM::TriInter(A, B, C);
            if (a <= 0) continue;
            R3 d = A0 + C.x*f1 + C.y*f2 - rG[q];
            op->colQ.push_back(q); area.push_back(a); op->dKT.push_back(d);
          }
    if (op->colQ.size( ) == row0 && nr) {// K not covered: the nearest received triangle
      R3 Gk = (A0 + A1 + A2)/3.;
      int qb = 0;
      double db = 1e300;
      for (int q = 0; q < nr; ++q) { double dd = (rG[q] - Gk).norme2( ); if (dd < db) { db = dd; qb = q; } }
      op->colQ.push_back(qb); area.push_back(-1.); op->dKT.push_back(R3(0., 0., 0.));
    }
    op->rowBeg.push_back(op->colQ.size( ));
  }
  // the weights: the area of the piece / the total area of the pieces of K (the mean on K); the areas of the owned
  // cells for the correction of the mass (Apply)
  op->wgt.resize(area.size( ));
  for (int kn = 0; kn < Th.nt; ++kn) {
    double sK = 0;
    for (int e = op->rowBeg[kn]; e < op->rowBeg[kn + 1]; ++e) if (area[e] > 0) sK += area[e];
    for (int e = op->rowBeg[kn]; e < op->rowBeg[kn + 1]; ++e) op->wgt[e] = area[e] < 0 ? 1. : area[e]/sK;
  }
  op->volo.resize(no); op->voln.resize(Th.nt);
  for (int q = 0; q < no; ++q) op->volo[q] = Tho[op->own[q]].mesure( );
  for (int kn = 0; kn < Th.nt; ++kn) op->voln[kn] = Dn[kn] > 0.5 ? Th[kn].mesure( ) : 0.;
  return op;
}
}// namespace RemapDDMS

// remapP0ddm(Tho, uo[], Do[], Th, u[]) for 3d meshes: the operator built, applied once (all the components together)
static double RemapP0DDM3(const Fem2D::Mesh3 *const &pTho, KN_< double > const &uo, KN_< double > const &Do,
                          const Fem2D::Mesh3 *const &pTh, KN< double > *const &pu) {
  if (!pTho || !pTh) ExecError("remapP0ddm: a mesh3 is not defined");
  RemapDDM3::Op *op = RemapDDM3::Build(*pTho, Do, *pTh);
  RemapDDM3::Apply(*op, uo, *pu, std::vector< int >( ));
  delete op;
  return 0.;
}
// the operators of remapP0ddmBuild (2d or 3d), by their number
struct RemapOp {
  RemapDDM2::Op *o2;
  RemapDDM3::Op *o3;
};
static std::map< long, RemapOp > remapOps;
static long remapOpCount = 0;
static void RemapOpFree(long R) {
  auto it = remapOps.find(R);
  if (it == remapOps.end( )) return;
  delete it->second.o2;
  delete it->second.o3;
  remapOps.erase(it);
}
// remapP0ddmBuild(Tho, Do[], Th, R): the operator number R (a former operator R is freed)
static long RemapP0DDMBuild2(const pmesh &pTho, KN_< double > const &Do, const pmesh &pTh, long *const &pR) {
  if (!pTho || !pTh) ExecError("remapP0ddmBuild: a mesh is not defined");
  RemapOpFree(*pR);
  long R = ++remapOpCount;
  remapOps[R] = RemapOp{RemapDDM2::Build(*pTho, Do, *pTh), nullptr};
  *pR = R;
  return R;
}
static long RemapP0DDMBuild3(const Fem2D::Mesh3 *const &pTho, KN_< double > const &Do, const Fem2D::Mesh3 *const &pTh,
                             long *const &pR) {
  if (!pTho || !pTh) ExecError("remapP0ddmBuild: a mesh3 is not defined");
  RemapOpFree(*pR);
  long R = ++remapOpCount;
  remapOps[R] = RemapOp{nullptr, RemapDDM3::Build(*pTho, Do, *pTh)};
  *pR = R;
  return R;
}
static void RemapOpApply(long R, KN_< double > const &uo, KN< double > &u, const std::vector< int > &groups) {
  auto it = remapOps.find(R);
  if (it == remapOps.end( )) ExecError("remapP0ddmApply: unknown operator (remapP0ddmBuild first)");
  if (it->second.o2) RemapDDM2::Apply(*it->second.o2, uo, u, groups);
  else RemapDDM3::Apply(*it->second.o3, uo, u, groups);
}
// remapP0ddmApply(R, uo[], u[]): all the components share the limiter
static long RemapP0DDMApply(long const &R, KN_< double > const &uo, KN< double > *const &pu) {
  RemapOpApply(R, uo, *pu, std::vector< int >( ));
  return 0;
}
// remapP0ddmApply(R, uo[], u[], groups): groups of consecutive components sharing a limiter
static long RemapP0DDMApplyG(long const &R, KN_< double > const &uo, KN< double > *const &pu, KN_< long > const &groups) {
  std::vector< int > g(groups.N( ));
  for (int i = 0; i < groups.N( ); ++i) g[i] = groups[i];
  RemapOpApply(R, uo, *pu, g);
  return 0;
}
// remapP0ddmFree(R)
static long RemapP0DDMFree(long *const &pR) {
  RemapOpFree(*pR);
  *pR = 0;
  return 0;
}

// remapP0ddm(Tho, uo[], Do[], Th, Dn[], u[]) for surface meshes (meshS): Dn the partition of unity of the new mesh
static double RemapP0DDMS(const Fem2D::MeshS *const &pTho, KN_< double > const &uo, KN_< double > const &Do,
                          const Fem2D::MeshS *const &pTh, KN_< double > const &Dn, KN< double > *const &pu) {
  if (!pTho || !pTh) ExecError("remapP0ddm: a meshS is not defined");
  RemapDDM3::Op *op = RemapDDMS::Build(*pTho, Do, *pTh, Dn);
  RemapDDM3::Apply(*op, uo, *pu, std::vector< int >( ));
  delete op;
  return 0.;
}
static long RemapP0DDMBuildS(const Fem2D::MeshS *const &pTho, KN_< double > const &Do, const Fem2D::MeshS *const &pTh,
                             KN_< double > const &Dn, long *const &pR) {
  if (!pTho || !pTh) ExecError("remapP0ddmBuild: a meshS is not defined");
  RemapOpFree(*pR);
  long R = ++remapOpCount;
  remapOps[R] = RemapOp{nullptr, RemapDDMS::Build(*pTho, Do, *pTh, Dn)};
  *pR = R;
  return R;
}

// ============================================================================================================
// remapP1ddm(Tho, uo[], Do[], Th, u[]) for 3d meshes (mesh3) and remapP1ddm(Tho, uo[], Do[], Th, Dn[], u[]) for surface
// meshes (meshS): the parallel version of remapP1 on a mesh3 / meshS (msh3.cpp, the median dual of builddualmesh: the
// part of C_v in a cell K is the part of K where the barycentric coordinate of v is the largest)
//   Do: P1 on Tho, 1 on the vertices owned by this process (the partition of unity A.D of a P1), 0 elsewhere; uo
//   consistent on the overlap; Th: the new local mesh (after DmeshReconstruct, overlap of 3 layers); meshS: Dn the P1
//   partition of unity of the new mesh
//   each owned old control volume: its center of gravity, its limited affine reconstruction (least squares on the
//   centers of gravity of the neighbours, limited at the vertices of its pieces, the same limiter for all the
//   components); each old cell with an owned vertex is sent (MPI_Alltoallv, bounding boxes) with, for each of its
//   vertices, owned or not, G, the value and the slope; the receiver intersects exactly the pieces of the owned
//   vertices with the pieces of its new cells (mesh3: polyhedra; meshS: the old triangle projected on the plane of the
//   new one, normals at less than 60 degrees): u = the mean on the new control volume; each old piece is counted
//   once (by the owner of its vertex): mesh3: the sums |C_i| u_i conserved exactly; meshS (the 2 discrete surfaces
//   differ, their areas): then the mass of each component corrected by the same value on all the new control volumes
//   (global sums with Do and Dn): the mass is exact and H + zb stays constant (a lake at rest stays at rest)
// ============================================================================================================
namespace RemapP1DDM3 {
using Fem2D::R2;
using Fem2D::R3;
// a convex polyhedron (as RemapPolyB of msh3.cpp): K n T and the 3 + 3 planes of 2 pieces
struct Poly {
  int nf;
  int nv[16];
  R3 p[16][16];
};
// the part of the convex polyhedron P where (n, x - p0) >= -eps (in place), n a unit vector; a face whose kept part is
// on the plane (the near-coplanar planes of 2 meshes) is removed: the face of the cut replaces it (not twice)
static void Clip(Poly &P, const R3 &n, const R3 &p0, double eps) {
  bool cut = false;
  for (int f = 0; f < P.nf && !cut; ++f)
    for (int i = 0; i < P.nv[f] && !cut; ++i) cut = (n, P.p[f][i] - p0) < -eps;
  if (!cut) return;
  Poly Q;
  Q.nf = 0;
  R3 cap[256];
  int nc = 0;
  for (int f = 0; f < P.nf; ++f) {
    const int nvf = P.nv[f];
    R3 *G = Q.p[Q.nf];
    int m = 0;
    bool fon = true;// the kept part of the face on the plane (its kept vertices on the plane, the cuts are on it)
    for (int i = 0; i < nvf; ++i) {
      const R3 &p = P.p[f][i], &q = P.p[f][(i + 1)%nvf];
      double dp = (n, p - p0), dq = (n, q - p0);
      if (dp >= -eps) {
        if (m < 16) G[m++] = p;
        if (dp <= eps) { if (nc < 256) cap[nc++] = p; }
        else fon = false;
      }
      if ((dp > eps && dq < -eps) || (dp < -eps && dq > eps)) {
        R3 r = p + (dp/(dp - dq))*(q - p);
        if (m < 16) G[m++] = r;
        if (nc < 256) cap[nc++] = r;
      }
    }
    if (fon && m >= 3) continue;// on the plane: the face of the cut replaces it
    if (m >= 3 && Q.nf < 16) Q.nv[Q.nf++] = m;
  }
  R3 C[256];
  int ncc = 0;
  for (int i = 0; i < nc; ++i) {
    bool dup = false;
    for (int j = 0; j < ncc && !dup; ++j) dup = (cap[i] - C[j]).norme2( ) <= eps*eps;
    if (!dup) C[ncc++] = cap[i];
  }
  if (ncc >= 3 && ncc <= 16 && Q.nf < 16) {
    R3 c(0., 0., 0.);
    for (int i = 0; i < ncc; ++i) c += C[i];
    c /= ncc;
    R3 e1 = C[0] - c;
    e1 /= max(e1.norme( ), 1e-300);
    R3 e2 = n ^ e1;
    e2 /= max(e2.norme( ), 1e-300);
    std::pair< double, int > ang[16];
    for (int i = 0; i < ncc; ++i) ang[i] = std::make_pair(atan2((C[i] - c, e2), (C[i] - c, e1)), i);
    std::sort(ang, ang + ncc);
    for (int i = 0; i < ncc; ++i) Q.p[Q.nf][i] = C[ang[i].second];
    Q.nv[Q.nf++] = ncc;
  }
  P = Q;
}
static const int Fv[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};
static void Tet(Poly &P, const R3 *A) {
  P.nf = 4;
  for (int f = 0; f < 4; ++f) { P.nv[f] = 3; for (int j = 0; j < 3; ++j) P.p[f][j] = A[Fv[f][j]]; }
}
static double Vol(const Poly &P, R3 &C) {
  C = R3(0., 0., 0.);
  if (P.nf < 4) return 0.;
  R3 O(0., 0., 0.);
  int no = 0;
  for (int f = 0; f < P.nf; ++f) for (int i = 0; i < P.nv[f]; ++i) O += P.p[f][i], no++;
  O /= no;
  double v = 0;
  R3 c(0., 0., 0.);
  for (int f = 0; f < P.nf; ++f)
    for (int i = 1; i + 1 < P.nv[f]; ++i) {
      const R3 &p0 = P.p[f][0], &p1 = P.p[f][i], &p2 = P.p[f][i + 1];
      double vt = fabs(((p1 - p0) ^ (p2 - p0), O - p0))/6.;
      v += vt;
      c += (O + p0 + p1 + p2)*(vt/4.);
    }
  C = v > 0 ? c/v : O;
  return v;
}
static void Grad(const R3 *A, R3 *g) {// the gradients of the barycentric coordinates of the tetrahedron A
  for (int i = 0; i < 4; ++i) {
    const R3 &a = A[Fv[i][0]], &b = A[Fv[i][1]], &c = A[Fv[i][2]];
    R3 n = (b - a) ^ (c - a);
    double s = (n, A[i] - a);
    g[i] = n/(fabs(s) > 1e-300 ? s : 1e-300);
  }
}
static void InTet(Poly &P, const R3 *A, const R3 *g, double eps) {
  for (int i = 0; i < 4 && P.nf >= 4; ++i) Clip(P, g[i]/max(g[i].norme( ), 1e-300), A[(i + 1)%4], eps);
}
static void Piece(Poly &P, const R3 *A, const R3 *g, int l, double eps) {// lambda_l >= lambda_w (w != l)
  for (int w = 0; w < 4 && P.nf >= 4; ++w) {
    if (w == l) continue;
    R3 n = g[l] - g[w];
    Clip(P, n/max(n.norme( ), 1e-300), (A[l] + A[w])*0.5, eps);
  }
}
// 2d polygons (meshS, in the plane of the new triangle)
static int Clip2(const R2 *P, int n, const R2 &nr, const R2 &p0, R2 *Q) {
  int m = 0;
  for (int i = 0; i < n; ++i) {
    const R2 &p = P[i], &q = P[(i + 1)%n];
    double dp = (nr, p - p0), dq = (nr, q - p0);
    if (dp >= 0) Q[m++] = p;
    if ((dp > 0 && dq < 0) || (dp < 0 && dq > 0)) Q[m++] = p + (dp/(dp - dq))*(q - p);
  }
  return m;
}
static double Area2(const R2 *P, int n, R2 &C) {
  double s = 0;
  R2 c(0., 0.);
  for (int i = 1; i + 1 < n; ++i) {
    double d = RemapDDM::Det(P[0], P[i], P[i + 1]);
    s += d;
    c += (P[0] + P[i] + P[i + 1])*(d/3.);
  }
  C = fabs(s) > 0 ? c/s : (n ? P[0] : R2(0., 0.));
  return n > 2 ? fabs(s)/2 : 0.;
}
static void Grad2(const R2 *B, R2 *g) {
  for (int i = 0; i < 3; ++i) {
    R2 e = B[(i + 2)%3] - B[(i + 1)%3], nr(-e.y, e.x);
    double s = (nr, B[i] - B[(i + 1)%3]);
    g[i] = nr/(fabs(s) > 1e-300 ? s : 1e-300);
  }
}
static int Piece2(R2 *P, int n, const R2 *B, const R2 *g, int l) {
  R2 Q[24];
  for (int w = 0; w < 3 && n > 2; ++w) {
    if (w == l) continue;
    n = Clip2(P, n, g[l] - g[w], (B[l] + B[w])*0.5, Q);
    for (int i = 0; i < n; ++i) P[i] = Q[i];
  }
  return n;
}
// the cells of Th around each vertex (CSR)
template< class M >
static void Around(const M &Th, int nvk, KN< int > &vbeg, KN< int > &vcell) {
  const int nt = Th.nt, nv = Th.nv;
  vbeg.resize(nv + 1); vcell.resize(max(nvk*nt, 1));
  vbeg = 0;
  for (int k = 0; k < nt; ++k) for (int l = 0; l < nvk; ++l) vbeg[Th(k, l) + 1]++;
  for (int i = 0; i < nv; ++i) vbeg[i + 1] += vbeg[i];
  KN< int > fill(nv);
  fill = 0;
  for (int k = 0; k < nt; ++k) for (int l = 0; l < nvk; ++l) { int i = Th(k, l); vcell[vbeg[i] + fill[i]++] = k; }
}
}// namespace RemapP1DDM3

// ============================================================================================================
// remapP1ddmBuild(Tho, Do[], Th, R) (mesh, mesh3), remapP1ddmBuild(Tho, Do[], Th, Dn[], R) (meshS),
// remapP1ddmApply(R, uo[], u[] [, groups]), remapP1ddmFree(R): remapP1ddm split in 2 parts, to transfer several
// fields between the same distributed meshes at the cost of one (as remapP0ddmBuild)
//   Build (computed once): the coefficients of the slopes of the owned old control volumes and the points of the
//   limiter; the old pieces (2d: the triangles (P_v, c_e, I_K) of the owned vertices) or cells (mesh3, meshS: with an
//   owned vertex) sent to the processes whose new local mesh meets them, with the list of the owned vertices sent to
//   each process (their centers of gravity); the receiver: the exact intersections with the pieces of its new control
//   volumes, per new vertex the received vertices which meet it, the weights and the vectors C - G
//   Apply: the limited slopes of the owned vertices (groups of components sharing a limiter, default: all together),
//   the exchange of the values and slopes with the fixed lists (MPI_Alltoallv), the products; meshS: then the mass of
//   each component corrected by the same value on all the new control volumes (global sums with Do and Dn)
//   remapP1ddm(...): built, applied once (all the components together), freed
// ============================================================================================================
namespace RemapP1DDMOp {
using Fem2D::R2;
using Fem2D::R3;
struct Op {
  int nvo, nvn;// the numbers of vertices of the old and new local meshes
  std::vector< int > own;// the owned old vertices
  std::vector< int > nbBeg, nbIdx;// per owned vertex: its neighbours (local numbers) and the coefficients of its
  std::vector< R3 > nbC;// slope: g = sum_w nbC_w (u_w - u_v) (no neighbour stored: no slope)
  std::vector< int > offBeg;// per owned vertex: the points of its pieces minus its center of gravity (the limiter)
  std::vector< R3 > off;
  std::vector< int > scnt, sdsp, sendV;// per process: the owned vertices sent (indices in own)
  std::vector< int > rcnt, rdsp;// per process: the number of the received vertices (the slots)
  std::vector< int > rowBeg, colQ;// per new vertex: the received vertices (slots) which meet its control volume,
  std::vector< double > wgt;// the weights and
  std::vector< R3 > dC;// the vectors (center of gravity of the intersection) - G
  bool surf = false;// meshS: the mass corrected
  std::vector< double > volo;// meshS: the areas of the owned old control volumes (indices in own)
  std::vector< double > voln;// meshS: the areas of the new control volumes, 0 if not owned (Dn)
};
struct Ent {
  int vn, q;
  double a;
  R3 m;
};
// the rows of op from the intersections (merged by (vn, slot), the weights divided by the measure covered); a new
// vertex not covered (a new border): the nearest received vertex
static void Rows(Op &op, std::vector< Ent > &ent, const std::vector< R3 > &rG, const KN< R3 > &Pn) {
  std::sort(ent.begin( ), ent.end( ), [](const Ent &x, const Ent &y) { return x.vn < y.vn || (x.vn == y.vn && x.q < y.q); });
  op.rowBeg.assign(1, 0);
  size_t e = 0;
  for (int vn = 0; vn < op.nvn; ++vn) {
    const size_t row0 = op.colQ.size( );
    double sa = 0;
    while (e < ent.size( ) && ent[e].vn == vn) {
      const int q = ent[e].q;
      double a = 0;
      R3 mm(0., 0., 0.);
      for (; e < ent.size( ) && ent[e].vn == vn && ent[e].q == q; ++e) { a += ent[e].a; mm += ent[e].m; }
      if (a <= 0) continue;
      sa += a;
      op.colQ.push_back(q); op.wgt.push_back(a); op.dC.push_back(mm/a);
    }
    if (sa > 0) for (size_t k = row0; k < op.colQ.size( ); ++k) op.wgt[k] /= sa;
    else {
      int qb = -1;
      double db = 1e300;
      for (size_t q = 0; q < rG.size( ); ++q) { double d = (rG[q] - Pn[vn]).norme2( ); if (d < db) { db = d; qb = q; } }
      if (qb >= 0) { op.colQ.push_back(qb); op.wgt.push_back(1.); op.dC.push_back(R3(0., 0., 0.)); }
    }
    op.rowBeg.push_back(op.colQ.size( ));
  }
  std::vector< Ent >( ).swap(ent);
}
// the exchange of the geometry: the old records (gsz numbers, nvk references to the owned vertices: indices in own or
// -1) whose box (6 numbers) meets the box bb of the new local mesh of each process; fixes the lists of the owned
// vertices sent (op.scnt, sdsp, sendV) and received (op.rcnt, rdsp); returns the received records (rgeo), their
// references as slots (rref: -1 or the number of the received vertex) and the centers of gravity of the slots (rG)
static void Lists(Op &op, int gsz, int nvk, const std::vector< double > &geo, const std::vector< double > &box,
                  const std::vector< int > &ref, const std::vector< R3 > &Gown, const double *bb,
                  std::vector< double > &rgeo, std::vector< int > &rref, std::vector< R3 > &rG) {
  int mpisize = 1;
  MPI_Comm comm = MPI_COMM_WORLD;
  MPI_Comm_size(comm, &mpisize);
  std::vector< double > abb(6*mpisize);
  MPI_Allgather(const_cast< double * >(bb), 6, MPI_DOUBLE, abb.data( ), 6, MPI_DOUBLE, comm);
  const int nc = box.size( )/6, no = op.own.size( );
  std::vector< int > pos(max(no, 1), -1), ccnt(mpisize, 0), cdsp(mpisize, 0);
  std::vector< double > sgeo;
  std::vector< int > sref;
  op.scnt.assign(mpisize, 0); op.sdsp.assign(mpisize + 1, 0);
  op.sendV.clear( );
  for (int r = 0; r < mpisize; ++r) {
    const double *B = &abb[6*r];
    op.sdsp[r] = op.sendV.size( );
    cdsp[r] = sref.size( )/max(nvk, 1);
    for (int c = 0; c < nc; ++c) {
      const double *b = &box[6*c];
      if (b[1] < B[0] || b[0] > B[1] || b[3] < B[2] || b[2] > B[3] || b[5] < B[4] || b[4] > B[5]) continue;
      sgeo.insert(sgeo.end( ), geo.begin( ) + c*gsz, geo.begin( ) + (c + 1)*gsz);
      for (int l = 0; l < nvk; ++l) {
        int q = ref[c*nvk + l];
        if (q < 0) { sref.push_back(-1); continue; }
        if (pos[q] < 0) { pos[q] = op.sendV.size( ) - op.sdsp[r]; op.sendV.push_back(q); }
        sref.push_back(pos[q]);
      }
    }
    op.scnt[r] = op.sendV.size( ) - op.sdsp[r];
    ccnt[r] = sref.size( )/max(nvk, 1) - cdsp[r];
    for (int i = op.sdsp[r]; i < (int)op.sendV.size( ); ++i) pos[op.sendV[i]] = -1;
  }
  op.sdsp[mpisize] = op.sendV.size( );
  op.rcnt.assign(mpisize, 0); op.rdsp.assign(mpisize + 1, 0);
  std::vector< int > rccnt(mpisize, 0), rcdsp(mpisize + 1, 0);
  MPI_Alltoall(op.scnt.data( ), 1, MPI_INT, op.rcnt.data( ), 1, MPI_INT, comm);
  MPI_Alltoall(ccnt.data( ), 1, MPI_INT, rccnt.data( ), 1, MPI_INT, comm);
  for (int r = 0; r < mpisize; ++r) { op.rdsp[r + 1] = op.rdsp[r] + op.rcnt[r]; rcdsp[r + 1] = rcdsp[r] + rccnt[r]; }
  const int nrv = op.rdsp[mpisize], nrc = rcdsp[mpisize];
  std::vector< int > sc(mpisize), sd(mpisize), rc(mpisize), rd(mpisize);
  // the centers of gravity of the vertices sent
  std::vector< double > sG(max(3*(size_t)op.sendV.size( ), (size_t)1)), rGb(max(3*nrv, 1));
  for (size_t i = 0; i < op.sendV.size( ); ++i) { const R3 &g = Gown[op.sendV[i]]; sG[3*i] = g.x; sG[3*i + 1] = g.y; sG[3*i + 2] = g.z; }
  for (int r = 0; r < mpisize; ++r) { sc[r] = 3*op.scnt[r]; sd[r] = 3*op.sdsp[r]; rc[r] = 3*op.rcnt[r]; rd[r] = 3*op.rdsp[r]; }
  MPI_Alltoallv(sG.data( ), sc.data( ), sd.data( ), MPI_DOUBLE, rGb.data( ), rc.data( ), rd.data( ), MPI_DOUBLE, comm);
  rG.resize(nrv);
  for (int q = 0; q < nrv; ++q) rG[q] = R3(rGb[3*q], rGb[3*q + 1], rGb[3*q + 2]);
  // the records
  if (sgeo.empty( )) sgeo.push_back(0.);
  rgeo.assign(max(gsz*nrc, 1), 0.);
  for (int r = 0; r < mpisize; ++r) { sc[r] = gsz*ccnt[r]; sd[r] = gsz*cdsp[r]; rc[r] = gsz*rccnt[r]; rd[r] = gsz*rcdsp[r]; }
  MPI_Alltoallv(sgeo.data( ), sc.data( ), sd.data( ), MPI_DOUBLE, rgeo.data( ), rc.data( ), rd.data( ), MPI_DOUBLE, comm);
  rgeo.resize(gsz*nrc);
  if (sref.empty( )) sref.push_back(-1);
  rref.assign(max(nvk*nrc, 1), -1);
  for (int r = 0; r < mpisize; ++r) { sc[r] = nvk*ccnt[r]; sd[r] = nvk*cdsp[r]; rc[r] = nvk*rccnt[r]; rd[r] = nvk*rcdsp[r]; }
  MPI_Alltoallv(sref.data( ), sc.data( ), sd.data( ), MPI_INT, rref.data( ), rc.data( ), rd.data( ), MPI_INT, comm);
  rref.resize(nvk*nrc);
  for (int r = 0; r < mpisize; ++r)// the slots: the vertex positions of the sender r shifted
    for (int c = rcdsp[r]; c < rcdsp[r + 1]; ++c)
      for (int l = 0; l < nvk; ++l) if (rref[c*nvk + l] >= 0) rref[c*nvk + l] += op.rdsp[r];
}
static void CheckDo(int nvo, const KN_< double > &Do, int nvn, const KN_< double > *Dn) {
  MPI_Comm comm = MPI_COMM_WORLD;
  int lerr = (Do.N( ) != nvo) ? 1 : ((Dn && Dn->N( ) != nvn) ? 2 : 0), gerr = 0;
  MPI_Allreduce(&lerr, &gerr, 1, MPI_INT, MPI_MAX, comm);
  if (gerr == 1) ExecError("remapP1ddmBuild: Do must be P1 on Tho (the partition of unity of the P1 degrees of freedom)");
  if (gerr == 2) ExecError("remapP1ddmBuild (meshS): Dn must be P1 on Th (the partition of unity of the new mesh)");
}
// the coefficients of the slope of an owned vertex (least squares: in 2d or 3d, or in the tangent plane E1, E2) on the
// differences d to the centers of gravity of its neighbours nb; false: no slope (too few or aligned neighbours)
static bool SlopeCoef(int dim, const std::vector< int > &nb, const std::vector< R3 > &d, const R3 &E1, const R3 &E2, Op &op) {
  const int n = nb.size( );
  if (dim == 3) {
    double M[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    for (int q = 0; q < n; ++q) {
      double wt = 1./max((d[q], d[q]), 1e-300), dd[3] = {d[q].x, d[q].y, d[q].z};
      for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) M[a][b] += wt*dd[a]*dd[b];
    }
    double I[3][3];
    I[0][0] = M[1][1]*M[2][2] - M[1][2]*M[2][1]; I[0][1] = M[0][2]*M[2][1] - M[0][1]*M[2][2]; I[0][2] = M[0][1]*M[1][2] - M[0][2]*M[1][1];
    I[1][0] = M[1][2]*M[2][0] - M[1][0]*M[2][2]; I[1][1] = M[0][0]*M[2][2] - M[0][2]*M[2][0]; I[1][2] = M[0][2]*M[1][0] - M[0][0]*M[1][2];
    I[2][0] = M[1][0]*M[2][1] - M[1][1]*M[2][0]; I[2][1] = M[0][1]*M[2][0] - M[0][0]*M[2][1]; I[2][2] = M[0][0]*M[1][1] - M[0][1]*M[1][0];
    double dt = M[0][0]*I[0][0] + M[0][1]*I[1][0] + M[0][2]*I[2][0], tr = M[0][0] + M[1][1] + M[2][2];
    if (n < 3 || !(dt > 1e-12*tr*tr*tr)) return false;
    for (int q = 0; q < n; ++q) {
      R3 r = d[q]/max((d[q], d[q]), 1e-300);
      op.nbIdx.push_back(nb[q]);
      op.nbC.push_back(R3((I[0][0]*r.x + I[0][1]*r.y + I[0][2]*r.z)/dt, (I[1][0]*r.x + I[1][1]*r.y + I[1][2]*r.z)/dt,
                          (I[2][0]*r.x + I[2][1]*r.y + I[2][2]*r.z)/dt));
    }
    return true;
  }
  // dim 2: the plane (E1, E2) (2d: x, y)
  double m11 = 0, m12 = 0, m22 = 0;
  std::vector< double > dx(n), dy(n), wt(n);
  for (int q = 0; q < n; ++q) {
    dx[q] = (d[q], E1); dy[q] = (d[q], E2);
    wt[q] = 1./max(dx[q]*dx[q] + dy[q]*dy[q], 1e-300);
    m11 += wt[q]*dx[q]*dx[q]; m12 += wt[q]*dx[q]*dy[q]; m22 += wt[q]*dy[q]*dy[q];
  }
  double dt = m11*m22 - m12*m12;
  if (n < 2 || !(dt > 1e-12*(m11 + m22)*(m11 + m22))) return false;
  for (int q = 0; q < n; ++q) {
    op.nbIdx.push_back(nb[q]);
    op.nbC.push_back(((m22*wt[q]*dx[q] - m12*wt[q]*dy[q])/dt)*E1 + ((m11*wt[q]*dy[q] - m12*wt[q]*dx[q])/dt)*E2);
  }
  return true;
}
// the neighbours of the vertex v (the vertices of the cells around it, nvk vertices per cell)
template< class M >
static void Neighbours(const M &Th, int nvk, int v, const KN< int > &vbeg, const KN< int > &vcell, KN< int > &mark, std::vector< int > &nb) {
  nb.clear( );
  mark[v] = v;
  for (int p = vbeg[v]; p < vbeg[v + 1]; ++p)
    for (int l = 0; l < nvk; ++l) { int w = Th(vcell[p], l); if (mark[w] != v) { mark[w] = v; nb.push_back(w); } }
}

// ---- mesh: the dual of F. Bouchut
static Op *Build2(const Mesh &Tho, const KN_< double > &Do, const Mesh &Th) {
  using namespace RemapP1DDM2;
  const int nvo = Tho.nv, nto = Tho.nt, nvn = Th.nv;
  CheckDo(nvo, Do, nvn, 0);
  Op *op = new Op;
  op->nvo = nvo; op->nvn = nvn;
  KN< R2 > Io, cuto;
  Bouchut(Tho, Io, cuto);
  KN< R2 > G(nvo);
  KN< double > A(nvo);
  G = R2(0., 0.); A = 0.;
  R2 S[3], Sn[3];
  for (int k = 0; k < nto; ++k)
    for (int p = 0; p < 6; ++p) {
      RemapP1DDM2::Piece(Tho, Io, cuto, k, p, S);
      double a = Det(S[0], S[1], S[2])/2.;
      int v = Tho(k, p/2);
      A[v] += a; G[v] += (S[0] + S[1] + S[2])*(a/3.);
    }
  for (int v = 0; v < nvo; ++v) if (A[v] > 0) G[v] /= A[v];
  KN< int > vbeg, vtri;
  RemapP1DDM3::Around(Tho, 3, vbeg, vtri);
  // the owned vertices: the coefficients of the slopes and the points of the limiter
  KN< int > ownIdx(nvo);
  ownIdx = -1;
  std::vector< R3 > Gown;
  op->nbBeg.assign(1, 0); op->offBeg.assign(1, 0);
  {
    KN< int > markv(nvo);
    markv = -1;
    std::vector< int > nb;
    std::vector< R3 > d;
    for (int v = 0; v < nvo; ++v) {
      if (Do[v] < 0.5) continue;
      ownIdx[v] = op->own.size( );
      op->own.push_back(v);
      Gown.push_back(R3(G[v].x, G[v].y, 0.));
      Neighbours(Tho, 3, v, vbeg, vtri, markv, nb);
      d.resize(nb.size( ));
      for (size_t q = 0; q < nb.size( ); ++q) d[q] = R3(G[nb[q]].x - G[v].x, G[nb[q]].y - G[v].y, 0.);
      if (SlopeCoef(2, nb, d, R3(1., 0., 0.), R3(0., 1., 0.), *op))
        for (int p = vbeg[v]; p < vbeg[v + 1]; ++p) {
          int k = vtri[p], l = Tho(k, 0) == v ? 0 : (Tho(k, 1) == v ? 1 : 2);
          for (int q = 0; q < 2; ++q) {
            RemapP1DDM2::Piece(Tho, Io, cuto, k, 2*l + q, S);
            for (int s = 0; s < 3; ++s) op->off.push_back(R3(S[s].x - G[v].x, S[s].y - G[v].y, 0.));
          }
        }
      op->nbBeg.push_back(op->nbIdx.size( ));
      op->offBeg.push_back(op->off.size( ));
    }
  }
  // the pieces of the owned control volumes: 6 coordinates, their vertex
  std::vector< double > geo, box;
  std::vector< int > ref;
  for (int k = 0; k < nto; ++k)
    for (int p = 0; p < 6; ++p) {
      int v = Tho(k, p/2);
      if (ownIdx[v] < 0) continue;
      RemapP1DDM2::Piece(Tho, Io, cuto, k, p, S);
      if (Det(S[0], S[1], S[2]) <= 0) continue;
      for (int s = 0; s < 3; ++s) { geo.push_back(S[s].x); geo.push_back(S[s].y); }
      ref.push_back(ownIdx[v]);
      double b[6] = {min(S[0].x, min(S[1].x, S[2].x)), max(S[0].x, max(S[1].x, S[2].x)),
                     min(S[0].y, min(S[1].y, S[2].y)), max(S[0].y, max(S[1].y, S[2].y)), 0., 0.};
      box.insert(box.end( ), b, b + 6);
    }
  double bb[6] = {1e300, -1e300, 1e300, -1e300, -1., 1.};
  for (int i = 0; i < nvn; ++i) {
    bb[0] = min(bb[0], Th(i).x); bb[1] = max(bb[1], Th(i).x);
    bb[2] = min(bb[2], Th(i).y); bb[3] = max(bb[3], Th(i).y);
  }
  double eps = 1e-9*max(1., max(bb[1] - bb[0], bb[3] - bb[2]));
  if (nvn) { bb[0] -= eps; bb[1] += eps; bb[2] -= eps; bb[3] += eps; }
  std::vector< double > rgeo;
  std::vector< int > rref;
  std::vector< R3 > rG;
  Lists(*op, 6, 1, geo, box, ref, Gown, bb, rgeo, rref, rG);
  const int nr = rgeo.size( )/6;
  // a grid of buckets on the box of the new local mesh: the received pieces in each bucket
  const int ng = max(1, int(sqrt(double(max(nr, 1)))/2) + 1);
  const double gx0 = bb[0], gy0 = bb[2], hx = max(bb[1] - bb[0], 1e-300)/ng, hy = max(bb[3] - bb[2], 1e-300)/ng;
  auto cellx = [&](double x) { return min(ng - 1, max(0, int((x - gx0)/hx))); };
  auto celly = [&](double y) { return min(ng - 1, max(0, int((y - gy0)/hy))); };
  std::vector< std::vector< int > > bucket(ng*ng);
  std::vector< double > rbox(4*max(nr, 1));
  for (int q = 0; q < nr; ++q) {
    const double *p = &rgeo[q*6];
    rbox[4*q] = min(p[0], min(p[2], p[4])); rbox[4*q + 1] = max(p[0], max(p[2], p[4]));
    rbox[4*q + 2] = min(p[1], min(p[3], p[5])); rbox[4*q + 3] = max(p[1], max(p[3], p[5]));
    int i0 = cellx(rbox[4*q]), i1 = cellx(rbox[4*q + 1]), j0 = celly(rbox[4*q + 2]), j1 = celly(rbox[4*q + 3]);
    for (int i = i0; i <= i1; ++i) for (int j = j0; j <= j1; ++j) bucket[i + ng*j].push_back(q);
  }
  // the new control volumes: the intersections of their pieces with the received pieces
  KN< R2 > In, cutn;
  Bouchut(Th, In, cutn);
  std::vector< Ent > ent;
  std::vector< int > seen(max(nr, 1), -1);
  for (int kn = 0; kn < Th.nt; ++kn)
    for (int pn = 0; pn < 6; ++pn) {
      RemapP1DDM2::Piece(Th, In, cutn, kn, pn, Sn);
      if (Det(Sn[0], Sn[1], Sn[2]) <= 0) continue;
      const int vn = Th(kn, pn/2), stamp = 6*kn + pn;
      double Abox[4] = {min(Sn[0].x, min(Sn[1].x, Sn[2].x)) - eps, max(Sn[0].x, max(Sn[1].x, Sn[2].x)) + eps,
                        min(Sn[0].y, min(Sn[1].y, Sn[2].y)) - eps, max(Sn[0].y, max(Sn[1].y, Sn[2].y)) + eps};
      int i0 = cellx(Abox[0]), i1 = cellx(Abox[1]), j0 = celly(Abox[2]), j1 = celly(Abox[3]);
      for (int i = i0; i <= i1; ++i)
        for (int j = j0; j <= j1; ++j)
          for (int q : bucket[i + ng*j]) {
            if (seen[q] == stamp) continue;
            seen[q] = stamp;
            const double *bq = &rbox[4*q];// the quick rejection: the bounding boxes do not meet
            if (bq[1] < Abox[0] || bq[0] > Abox[1] || bq[3] < Abox[2] || bq[2] > Abox[3]) continue;
            const double *p = &rgeo[q*6];
            R2 B[3] = {R2(p[0], p[1]), R2(p[2], p[3]), R2(p[4], p[5])}, C;
            double a = TriInter(Sn, B, C);
            if (a <= 0) continue;
            const int slot = rref[q];
            ent.push_back(Ent{vn, slot, a, a*(R3(C.x, C.y, 0.) - rG[slot])});
          }
    }
  KN< R3 > Pn(nvn);
  for (int i = 0; i < nvn; ++i) Pn[i] = R3(Th(i).x, Th(i).y, 0.);
  Rows(*op, ent, rG, Pn);
  return op;
}

// ---- mesh3: the median dual
static Op *Build3(const Fem2D::Mesh3 &Tho, const KN_< double > &Do, const Fem2D::Mesh3 &Th) {
  using namespace RemapP1DDM3;
  const int nvo = Tho.nv, nto = Tho.nt, nvn = Th.nv;
  CheckDo(nvo, Do, nvn, 0);
  Op *op = new Op;
  op->nvo = nvo; op->nvn = nvn;
  KN< int > vbeg, vtet;
  Around(Tho, 4, vbeg, vtet);
  std::vector< R3 > go(4*max(nto, 1));
  std::vector< double > ho(max(nto, 1));
  for (int k = 0; k < nto; ++k) {
    R3 A[4] = {Tho[k][0], Tho[k][1], Tho[k][2], Tho[k][3]};
    Grad(A, &go[4*k]);
    double h = 0;
    for (int i = 0; i < 4; ++i) for (int j = i + 1; j < 4; ++j) h = max(h, (A[i] - A[j]).norme( ));
    ho[k] = h;
  }
  KN< R3 > G(nvo);
  KN< double > V(nvo);
  G = R3(0., 0., 0.); V = 0.;
  for (int k = 0; k < nto; ++k) {
    R3 A[4] = {Tho[k][0], Tho[k][1], Tho[k][2], Tho[k][3]}, C;
    for (int l = 0; l < 4; ++l) {
      Poly P;
      RemapP1DDM3::Tet(P, A);
      RemapP1DDM3::Piece(P, A, &go[4*k], l, 1e-12*ho[k]);
      double v = Vol(P, C);
      V[Tho(k, l)] += v; G[Tho(k, l)] += C*v;
    }
  }
  for (int i = 0; i < nvo; ++i) if (V[i] > 0) G[i] /= V[i];
  KN< int > ownIdx(nvo);
  ownIdx = -1;
  std::vector< R3 > Gown;
  op->nbBeg.assign(1, 0); op->offBeg.assign(1, 0);
  {
    KN< int > markv(nvo);
    markv = -1;
    std::vector< int > nb;
    std::vector< R3 > d;
    for (int iv = 0; iv < nvo; ++iv) {
      if (Do[iv] < 0.5) continue;
      ownIdx[iv] = op->own.size( );
      op->own.push_back(iv);
      Gown.push_back(G[iv]);
      Neighbours(Tho, 4, iv, vbeg, vtet, markv, nb);
      d.resize(nb.size( ));
      for (size_t q = 0; q < nb.size( ); ++q) d[q] = G[nb[q]] - G[iv];
      if (SlopeCoef(3, nb, d, R3( ), R3( ), *op))
        for (int p = vbeg[iv]; p < vbeg[iv + 1]; ++p) {// v, the middles of the edges, the centroids of the faces and of the cell
          const int k = vtet[p];
          R3 A[4] = {Tho[k][0], Tho[k][1], Tho[k][2], Tho[k][3]};
          int l = 0;
          while (l < 3 && Tho(k, l) != iv) ++l;
          int o[3], no = 0;
          for (int w = 0; w < 4; ++w) if (w != l) o[no++] = w;
          op->off.push_back(A[l] - G[iv]);
          for (int j = 0; j < 3; ++j) op->off.push_back((A[l] + A[o[j]])*0.5 - G[iv]);
          for (int j = 0; j < 3; ++j) op->off.push_back((A[l] + A[o[j]] + A[o[(j + 1)%3]])/3. - G[iv]);
          op->off.push_back((A[0] + A[1] + A[2] + A[3])/4. - G[iv]);
        }
      op->nbBeg.push_back(op->nbIdx.size( ));
      op->offBeg.push_back(op->off.size( ));
    }
  }
  // the old tetrahedra with an owned vertex: 12 coordinates, their 4 vertices (owned: index in own, else -1)
  std::vector< double > geo, box;
  std::vector< int > ref;
  for (int k = 0; k < nto; ++k) {
    bool own = false;
    for (int l = 0; l < 4; ++l) own = own || ownIdx[Tho(k, l)] >= 0;
    if (!own) continue;
    double b[6] = {1e300, -1e300, 1e300, -1e300, 1e300, -1e300};
    for (int l = 0; l < 4; ++l) {
      R3 P(Tho[k][l]);
      geo.push_back(P.x); geo.push_back(P.y); geo.push_back(P.z);
      for (int dd = 0; dd < 3; ++dd) { b[2*dd] = min(b[2*dd], P[dd]); b[2*dd + 1] = max(b[2*dd + 1], P[dd]); }
      ref.push_back(ownIdx[Tho(k, l)]);
    }
    box.insert(box.end( ), b, b + 6);
  }
  double bb[6] = {1e300, -1e300, 1e300, -1e300, 1e300, -1e300};
  for (int i = 0; i < nvn; ++i) { R3 P(Th(i)); for (int dd = 0; dd < 3; ++dd) { bb[2*dd] = min(bb[2*dd], P[dd]); bb[2*dd + 1] = max(bb[2*dd + 1], P[dd]); } }
  double eps0 = 1e-9*max(1., max(bb[1] - bb[0], max(bb[3] - bb[2], bb[5] - bb[4])));
  if (nvn) for (int dd = 0; dd < 3; ++dd) { bb[2*dd] -= eps0; bb[2*dd + 1] += eps0; }
  std::vector< double > rgeo;
  std::vector< int > rref;
  std::vector< R3 > rG;
  Lists(*op, 12, 4, geo, box, ref, Gown, bb, rgeo, rref, rG);
  const int nr = rgeo.size( )/12;
  const int ng = max(1, int(cbrt(double(max(nr, 1)))/2) + 1);
  double hgr[3];
  for (int dd = 0; dd < 3; ++dd) hgr[dd] = max(bb[2*dd + 1] - bb[2*dd], 1e-300)/ng;
  auto cell = [&](double x, int dd) { return min(ng - 1, max(0, int((x - bb[2*dd])/hgr[dd]))); };
  std::vector< std::vector< int > > bucket(ng*ng*ng);
  std::vector< double > rbox(6*max(nr, 1));
  for (int q = 0; q < nr; ++q) {
    const double *p = &rgeo[q*12];
    int i0[3], i1[3];
    for (int dd = 0; dd < 3; ++dd) {
      double lo = min(min(p[dd], p[3 + dd]), min(p[6 + dd], p[9 + dd])), hi = max(max(p[dd], p[3 + dd]), max(p[6 + dd], p[9 + dd]));
      rbox[6*q + 2*dd] = lo; rbox[6*q + 2*dd + 1] = hi;
      i0[dd] = cell(lo, dd); i1[dd] = cell(hi, dd);
    }
    for (int i = i0[0]; i <= i1[0]; ++i) for (int j = i0[1]; j <= i1[1]; ++j) for (int l = i0[2]; l <= i1[2]; ++l) bucket[i + ng*(j + ng*l)].push_back(q);
  }
  std::vector< Ent > ent;
  std::vector< int > seen(max(nr, 1), -1);
  for (int kn = 0; kn < Th.nt; ++kn) {
    R3 An[4] = {Th[kn][0], Th[kn][1], Th[kn][2], Th[kn][3]}, gn[4];
    Grad(An, gn);
    double lo[3], hi[3], hn = 0;
    for (int dd = 0; dd < 3; ++dd) { lo[dd] = hi[dd] = An[0][dd]; for (int l = 1; l < 4; ++l) { lo[dd] = min(lo[dd], An[l][dd]); hi[dd] = max(hi[dd], An[l][dd]); } }
    for (int i = 0; i < 4; ++i) for (int j = i + 1; j < 4; ++j) hn = max(hn, (An[i] - An[j]).norme( ));
    const double eps = 1e-12*hn, vK = Th[kn].mesure( );
    int i0[3], i1[3];
    for (int dd = 0; dd < 3; ++dd) { i0[dd] = cell(lo[dd] - 1e-9*hn, dd); i1[dd] = cell(hi[dd] + 1e-9*hn, dd); }
    for (int i = i0[0]; i <= i1[0]; ++i)
      for (int j = i0[1]; j <= i1[1]; ++j)
        for (int l = i0[2]; l <= i1[2]; ++l)
          for (int q : bucket[i + ng*(j + ng*l)]) {
            if (seen[q] == kn) continue;
            seen[q] = kn;
            const double *b = &rbox[6*q];
            if (b[1] < lo[0] || b[0] > hi[0] || b[3] < lo[1] || b[2] > hi[1] || b[5] < lo[2] || b[4] > hi[2]) continue;
            const double *p = &rgeo[q*12];
            R3 B[4] = {R3(p[0], p[1], p[2]), R3(p[3], p[4], p[5]), R3(p[6], p[7], p[8]), R3(p[9], p[10], p[11])}, gb[4], C;
            Grad(B, gb);
            Poly P;
            RemapP1DDM3::Tet(P, An);
            InTet(P, B, gb, eps);
            if (Vol(P, C) <= 1e-14*vK) continue;
            for (int lo2 = 0; lo2 < 4; ++lo2) {
              const int slot = rref[4*q + lo2];
              if (slot < 0) continue;// not an owned vertex of the sender
              Poly Po = P;
              RemapP1DDM3::Piece(Po, B, gb, lo2, eps);
              if (Po.nf < 4) continue;
              for (int ln = 0; ln < 4; ++ln) {
                Poly Pn = Po;
                RemapP1DDM3::Piece(Pn, An, gn, ln, eps);
                double a = Vol(Pn, C);
                if (a <= 0) continue;
                ent.push_back(Ent{Th(kn, ln), slot, a, a*(C - rG[slot])});
              }
            }
          }
  }
  KN< R3 > Pn(nvn);
  for (int i = 0; i < nvn; ++i) Pn[i] = R3(Th(i));
  Rows(*op, ent, rG, Pn);
  return op;
}

// ---- meshS: the median dual, the old triangles projected on the planes of the new ones, the mass corrected
static Op *BuildS(const Fem2D::MeshS &Tho, const KN_< double > &Do, const Fem2D::MeshS &Th, const KN_< double > &Dn) {
  using namespace RemapP1DDM3;
  MPI_Comm comm = MPI_COMM_WORLD;
  const int nvo = Tho.nv, nto = Tho.nt, nvn = Th.nv;
  CheckDo(nvo, Do, nvn, &Dn);
  Op *op = new Op;
  op->nvo = nvo; op->nvn = nvn; op->surf = true;
  KN< int > vbeg, vtri;
  Around(Tho, 3, vbeg, vtri);
  KN< R3 > G(nvo), Nv(nvo);
  KN< double > V(nvo);
  G = R3(0., 0., 0.); Nv = R3(0., 0., 0.); V = 0.;
  double hmaxo = 0;
  for (int k = 0; k < nto; ++k) {
    R3 A[3] = {Tho[k][0], Tho[k][1], Tho[k][2]};
    R3 n = (A[1] - A[0]) ^ (A[2] - A[0]);
    const double aT = 0.5*n.norme( );
    R3 c = (A[0] + A[1] + A[2])/3.;
    for (int l = 0; l < 3; ++l) {
      R3 m1 = (A[l] + A[(l + 1)%3])*0.5, m2 = (A[l] + A[(l + 2)%3])*0.5;
      int iv = Tho(k, l);
      V[iv] += aT/3.;
      G[iv] += (((A[l] + m1 + c)/3. + (A[l] + c + m2)/3.)*0.5)*(aT/3.);
      Nv[iv] += n;
      hmaxo = max(hmaxo, (A[(l + 1)%3] - A[l]).norme( ));
    }
  }
  for (int i = 0; i < nvo; ++i) { if (V[i] > 0) G[i] /= V[i]; Nv[i] /= max(Nv[i].norme( ), 1e-300); }
  double hg;
  MPI_Allreduce(&hmaxo, &hg, 1, MPI_DOUBLE, MPI_MAX, comm);
  const double margin = 0.25*hg;// the distance between the 2 discrete surfaces is much smaller than the triangles
  KN< int > ownIdx(nvo);
  ownIdx = -1;
  std::vector< R3 > Gown;
  op->nbBeg.assign(1, 0); op->offBeg.assign(1, 0);
  {
    KN< int > markv(nvo);
    markv = -1;
    std::vector< int > nb;
    std::vector< R3 > d;
    for (int iv = 0; iv < nvo; ++iv) {
      if (Do[iv] < 0.5) continue;
      ownIdx[iv] = op->own.size( );
      op->own.push_back(iv);
      Gown.push_back(G[iv]);
      op->volo.push_back(V[iv]);
      R3 E1 = fabs(Nv[iv].x) < 0.9 ? R3(1., 0., 0.) ^ Nv[iv] : R3(0., 1., 0.) ^ Nv[iv];
      E1 /= max(E1.norme( ), 1e-300);
      R3 E2 = Nv[iv] ^ E1;
      Neighbours(Tho, 3, iv, vbeg, vtri, markv, nb);
      d.resize(nb.size( ));
      for (size_t q = 0; q < nb.size( ); ++q) d[q] = G[nb[q]] - G[iv];
      if (SlopeCoef(2, nb, d, E1, E2, *op))
        for (int p = vbeg[iv]; p < vbeg[iv + 1]; ++p) {// v, the middles of its 2 edges, the centroid
          const int k = vtri[p];
          R3 A[3] = {Tho[k][0], Tho[k][1], Tho[k][2]};
          int l = Tho(k, 0) == iv ? 0 : (Tho(k, 1) == iv ? 1 : 2);
          op->off.push_back(A[l] - G[iv]);
          op->off.push_back((A[l] + A[(l + 1)%3])*0.5 - G[iv]);
          op->off.push_back((A[l] + A[(l + 2)%3])*0.5 - G[iv]);
          op->off.push_back((A[0] + A[1] + A[2])/3. - G[iv]);
        }
      op->nbBeg.push_back(op->nbIdx.size( ));
      op->offBeg.push_back(op->off.size( ));
    }
  }
  std::vector< double > geo, box;
  std::vector< int > ref;
  for (int k = 0; k < nto; ++k) {
    bool own = false;
    for (int l = 0; l < 3; ++l) own = own || ownIdx[Tho(k, l)] >= 0;
    if (!own) continue;
    double b[6] = {1e300, -1e300, 1e300, -1e300, 1e300, -1e300};
    for (int l = 0; l < 3; ++l) {
      R3 P(Tho[k][l]);
      geo.push_back(P.x); geo.push_back(P.y); geo.push_back(P.z);
      for (int dd = 0; dd < 3; ++dd) { b[2*dd] = min(b[2*dd], P[dd] - margin); b[2*dd + 1] = max(b[2*dd + 1], P[dd] + margin); }
      ref.push_back(ownIdx[Tho(k, l)]);
    }
    box.insert(box.end( ), b, b + 6);
  }
  double bb[6] = {1e300, -1e300, 1e300, -1e300, 1e300, -1e300};
  for (int i = 0; i < nvn; ++i) { R3 P(Th(i)); for (int dd = 0; dd < 3; ++dd) { bb[2*dd] = min(bb[2*dd], P[dd]); bb[2*dd + 1] = max(bb[2*dd + 1], P[dd]); } }
  if (nvn) for (int dd = 0; dd < 3; ++dd) { bb[2*dd] -= margin; bb[2*dd + 1] += margin; }
  std::vector< double > rgeo;
  std::vector< int > rref;
  std::vector< R3 > rG;
  Lists(*op, 9, 3, geo, box, ref, Gown, bb, rgeo, rref, rG);
  const int nr = rgeo.size( )/9;
  const int ng = max(1, int(cbrt(double(max(nr, 1)))/2) + 1);
  double hgr[3];
  for (int dd = 0; dd < 3; ++dd) hgr[dd] = max(bb[2*dd + 1] - bb[2*dd], 1e-300)/ng;
  auto cell = [&](double x, int dd) { return min(ng - 1, max(0, int((x - bb[2*dd])/hgr[dd]))); };
  std::vector< std::vector< int > > bucket(ng*ng*ng);
  std::vector< double > rbox(6*max(nr, 1));
  std::vector< R3 > rN(max(nr, 1));
  for (int q = 0; q < nr; ++q) {
    const double *p = &rgeo[q*9];
    R3 P0(p[0], p[1], p[2]), P1(p[3], p[4], p[5]), P2(p[6], p[7], p[8]);
    R3 n = (P1 - P0) ^ (P2 - P0);
    rN[q] = n/max(n.norme( ), 1e-300);
    int i0[3], i1[3];
    for (int dd = 0; dd < 3; ++dd) {
      double lo = min(p[dd], min(p[3 + dd], p[6 + dd])) - margin, hi = max(p[dd], max(p[3 + dd], p[6 + dd])) + margin;
      rbox[6*q + 2*dd] = lo; rbox[6*q + 2*dd + 1] = hi;
      i0[dd] = cell(lo, dd); i1[dd] = cell(hi, dd);
    }
    for (int i = i0[0]; i <= i1[0]; ++i) for (int j = i0[1]; j <= i1[1]; ++j) for (int l = i0[2]; l <= i1[2]; ++l) bucket[i + ng*(j + ng*l)].push_back(q);
  }
  std::vector< Ent > ent;
  op->voln.assign(nvn, 0.);
  std::vector< int > seen(max(nr, 1), -1);
  for (int kn = 0; kn < Th.nt; ++kn) {
    R3 A0(Th[kn][0]), A1(Th[kn][1]), A2(Th[kn][2]);
    R3 nK = (A1 - A0) ^ (A2 - A0);
    const double aK = 0.5*nK.norme( );
    for (int l = 0; l < 3; ++l) if (Dn[Th(kn, l)] > 0.5) op->voln[Th(kn, l)] += aK/3.;
    nK = nK/max(nK.norme( ), 1e-300);
    R3 f1 = A1 - A0;
    f1 = f1/max(f1.norme( ), 1e-300);
    R3 f2 = nK ^ f1;
    R2 Ak[3] = {R2(0., 0.), R2((A1 - A0, f1), (A1 - A0, f2)), R2((A2 - A0, f1), (A2 - A0, f2))}, gk[3];
    Grad2(Ak, gk);
    double lo[3], hi[3];
    for (int dd = 0; dd < 3; ++dd) { lo[dd] = min(A0[dd], min(A1[dd], A2[dd])); hi[dd] = max(A0[dd], max(A1[dd], A2[dd])); }
    int i0[3], i1[3];
    for (int dd = 0; dd < 3; ++dd) { i0[dd] = cell(lo[dd], dd); i1[dd] = cell(hi[dd], dd); }
    for (int i = i0[0]; i <= i1[0]; ++i)
      for (int j = i0[1]; j <= i1[1]; ++j)
        for (int l = i0[2]; l <= i1[2]; ++l)
          for (int q : bucket[i + ng*(j + ng*l)]) {
            if (seen[q] == kn) continue;
            seen[q] = kn;
            const double *b = &rbox[6*q];
            if (b[1] < lo[0] || b[0] > hi[0] || b[3] < lo[1] || b[2] > hi[1] || b[5] < lo[2] || b[4] > hi[2]) continue;
            if ((nK, rN[q]) < 0.5) continue;// not the same part of the surface
            const double *p = &rgeo[q*9];
            R2 B[3], gb[3];
            for (int s = 0; s < 3; ++s) { R3 P = R3(p[3*s], p[3*s + 1], p[3*s + 2]) - A0; B[s] = R2((P, f1), (P, f2)); }
            Grad2(B, gb);
            R2 P[24], Q[24], C;
            int n = 3;
            for (int s = 0; s < 3; ++s) P[s] = Ak[s];
            for (int s = 0; s < 3 && n > 2; ++s) { n = Clip2(P, n, gb[s], B[(s + 1)%3], Q); for (int t = 0; t < n; ++t) P[t] = Q[t]; }
            if (n < 3 || Area2(P, n, C) <= 0) continue;
            for (int lo2 = 0; lo2 < 3; ++lo2) {
              const int slot = rref[3*q + lo2];
              if (slot < 0) continue;// not an owned vertex of the sender
              R2 Po[24];
              for (int s = 0; s < n; ++s) Po[s] = P[s];
              int no = Piece2(Po, n, B, gb, lo2);
              if (no < 3) continue;
              for (int ln = 0; ln < 3; ++ln) {
                R2 Pnn[24];
                for (int s = 0; s < no; ++s) Pnn[s] = Po[s];
                int nn = Piece2(Pnn, no, Ak, gk, ln);
                if (nn < 3) continue;
                double a = Area2(Pnn, nn, C);
                if (a <= 0) continue;
                ent.push_back(Ent{Th(kn, ln), slot, a, a*(A0 + C.x*f1 + C.y*f2 - rG[slot])});
              }
            }
          }
  }
  KN< R3 > Pn(nvn);
  for (int i = 0; i < nvn; ++i) Pn[i] = R3(Th(i));
  Rows(*op, ent, rG, Pn);
  return op;
}

// the transfer of uo (m components, groups of components sharing a limiter) with the operator op
static void Apply(const Op &op, const KN_< double > &uo, KN< double > &u, const std::vector< int > &groups0) {
  int mpisize = 1;
  MPI_Comm comm = MPI_COMM_WORLD;
  MPI_Comm_size(comm, &mpisize);
  const int nvo = op.nvo;
  int m = nvo ? uo.N( )/nvo : 1;
  {// the number of components: the same on all the processes (a process without old vertex)
    int mg = 0, ml = nvo ? m : 0;
    MPI_Allreduce(&ml, &mg, 1, MPI_INT, MPI_MAX, comm);
    m = max(mg, 1);
  }
  int lerr = nvo && uo.N( ) != m*nvo, gerr = 0;
  MPI_Allreduce(&lerr, &gerr, 1, MPI_INT, MPI_MAX, comm);
  if (gerr) ExecError("remapP1ddmApply: uo must be P1 on the old mesh of the operator (or [P1,...,P1])");
  std::vector< int > groups(groups0);
  if (groups.empty( )) groups.assign(1, m);
  {
    int s = 0;
    for (int g : groups) { if (g < 1) ExecError("remapP1ddmApply: groups must be positive"); s += g; }
    if (s != m) ExecError("remapP1ddmApply: the sum of groups must be the number of components");
  }
  // the values and the limited slopes of the owned vertices (4 m numbers per vertex)
  const int no = op.own.size( ), rs = 4*m;
  std::vector< double > vs(max(no*rs, 1));
  std::vector< R3 > g(m);
  std::vector< double > umin(m), umax(m);
  for (int q = 0; q < no; ++q) {
    const int v = op.own[q];
    for (int c = 0; c < m; ++c) { g[c] = R3(0., 0., 0.); umin[c] = umax[c] = uo[m*v + c]; }
    if (op.nbBeg[q] < op.nbBeg[q + 1]) {
      for (int e = op.nbBeg[q]; e < op.nbBeg[q + 1]; ++e) {
        const int w = op.nbIdx[e];
        for (int c = 0; c < m; ++c) {
          g[c] += (uo[m*w + c] - uo[m*v + c])*op.nbC[e];
          umin[c] = min(umin[c], uo[m*w + c]); umax[c] = max(umax[c], uo[m*w + c]);
        }
      }
      for (int c0 = 0, ig = 0; ig < (int)groups.size( ); c0 += groups[ig], ++ig) {// the limiter of each group
        double a = 1.;
        for (int c = c0; c < c0 + groups[ig]; ++c)
          for (int s = op.offBeg[q]; s < op.offBeg[q + 1]; ++s) {
            double dv = (g[c], op.off[s]), uv = uo[m*v + c];
            if (dv > 1e-300) a = min(a, (umax[c] - uv)/dv);
            else if (dv < -1e-300) a = min(a, (umin[c] - uv)/dv);
          }
        a = max(0., a);
        for (int c = c0; c < c0 + groups[ig]; ++c) g[c] *= a;
      }
    }
    double *w = &vs[q*rs];
    for (int c = 0; c < m; ++c) { w[4*c] = uo[m*v + c]; w[4*c + 1] = g[c].x; w[4*c + 2] = g[c].y; w[4*c + 3] = g[c].z; }
  }
  // the exchange with the fixed lists
  std::vector< double > sbuf(max((size_t)op.sendV.size( )*rs, (size_t)1));
  for (size_t i = 0; i < op.sendV.size( ); ++i) std::copy(&vs[op.sendV[i]*rs], &vs[op.sendV[i]*rs] + rs, &sbuf[i*rs]);
  std::vector< int > sc(mpisize), sd(mpisize), rc(mpisize), rd(mpisize);
  for (int r = 0; r < mpisize; ++r) { sc[r] = rs*op.scnt[r]; sd[r] = rs*op.sdsp[r]; rc[r] = rs*op.rcnt[r]; rd[r] = rs*op.rdsp[r]; }
  std::vector< double > rbuf(max((size_t)op.rdsp[mpisize]*rs, (size_t)1));
  MPI_Alltoallv(sbuf.data( ), sc.data( ), sd.data( ), MPI_DOUBLE, rbuf.data( ), rc.data( ), rd.data( ), MPI_DOUBLE, comm);
  // the products: the exact means of the affine reconstructions on the new control volumes
  u.resize(m*op.nvn);
  for (int vn = 0; vn < op.nvn; ++vn)
    for (int c = 0; c < m; ++c) {
      double s = 0;
      for (int e = op.rowBeg[vn]; e < op.rowBeg[vn + 1]; ++e) {
        const double *w = &rbuf[op.colQ[e]*rs + 4*c];
        const R3 &d = op.dC[e];
        s += op.wgt[e]*(w[0] + w[1]*d.x + w[2]*d.y + w[3]*d.z);
      }
      u[m*vn + c] = s;
    }
  if (op.surf) {// meshS: the same correction on all the new control volumes, the mass of each component exact
    std::vector< double > loc(2*m + 1, 0.), glo(2*m + 1);
    for (int q = 0; q < no; ++q) for (int c = 0; c < m; ++c) loc[c] += op.volo[q]*uo[m*op.own[q] + c];
    for (int vn = 0; vn < op.nvn; ++vn) {
      if (op.voln[vn] <= 0) continue;
      for (int c = 0; c < m; ++c) loc[m + c] += op.voln[vn]*u[m*vn + c];
      loc[2*m] += op.voln[vn];
    }
    MPI_Allreduce(loc.data( ), glo.data( ), 2*m + 1, MPI_DOUBLE, MPI_SUM, comm);
    for (int c = 0; c < m; ++c) {
      const double du = glo[2*m] > 0 ? (glo[c] - glo[m + c])/glo[2*m] : 0.;
      for (int vn = 0; vn < op.nvn; ++vn) u[m*vn + c] += du;
    }
  }
}
}// namespace RemapP1DDMOp

// the operators of remapP1ddmBuild, by their number
static std::map< long, RemapP1DDMOp::Op * > remapP1Ops;
static long remapP1OpCount = 0;
static void RemapP1OpFree(long R) {
  auto it = remapP1Ops.find(R);
  if (it == remapP1Ops.end( )) return;
  delete it->second;
  remapP1Ops.erase(it);
}
static long RemapP1OpSet(long *pR, RemapP1DDMOp::Op *op) {
  RemapP1OpFree(*pR);
  long R = ++remapP1OpCount;
  remapP1Ops[R] = op;
  *pR = R;
  return R;
}
// remapP1ddmBuild(Tho, Do[], Th, R): the operator number R (a former operator R is freed)
static long RemapP1DDMBuild2(const pmesh &pTho, KN_< double > const &Do, const pmesh &pTh, long *const &pR) {
  if (!pTho || !pTh) ExecError("remapP1ddmBuild: a mesh is not defined");
  RemapP1OpFree(*pR);
  return RemapP1OpSet(pR, RemapP1DDMOp::Build2(*pTho, Do, *pTh));
}
static long RemapP1DDMBuild3(const Fem2D::Mesh3 *const &pTho, KN_< double > const &Do, const Fem2D::Mesh3 *const &pTh,
                             long *const &pR) {
  if (!pTho || !pTh) ExecError("remapP1ddmBuild: a mesh3 is not defined");
  RemapP1OpFree(*pR);
  return RemapP1OpSet(pR, RemapP1DDMOp::Build3(*pTho, Do, *pTh));
}
static long RemapP1DDMBuildS(const Fem2D::MeshS *const &pTho, KN_< double > const &Do, const Fem2D::MeshS *const &pTh,
                             KN_< double > const &Dn, long *const &pR) {
  if (!pTho || !pTh) ExecError("remapP1ddmBuild: a meshS is not defined");
  RemapP1OpFree(*pR);
  return RemapP1OpSet(pR, RemapP1DDMOp::BuildS(*pTho, Do, *pTh, Dn));
}
static void RemapP1OpApply(long R, KN_< double > const &uo, KN< double > &u, const std::vector< int > &groups) {
  auto it = remapP1Ops.find(R);
  if (it == remapP1Ops.end( )) ExecError("remapP1ddmApply: unknown operator (remapP1ddmBuild first)");
  RemapP1DDMOp::Apply(*it->second, uo, u, groups);
}
// remapP1ddmApply(R, uo[], u[]): all the components share the limiter
static long RemapP1DDMApply(long const &R, KN_< double > const &uo, KN< double > *const &pu) {
  RemapP1OpApply(R, uo, *pu, std::vector< int >( ));
  return 0;
}
// remapP1ddmApply(R, uo[], u[], groups): groups of consecutive components sharing a limiter
static long RemapP1DDMApplyG(long const &R, KN_< double > const &uo, KN< double > *const &pu, KN_< long > const &groups) {
  std::vector< int > g(groups.N( ));
  for (int i = 0; i < groups.N( ); ++i) g[i] = groups[i];
  RemapP1OpApply(R, uo, *pu, g);
  return 0;
}
// remapP1ddmFree(R)
static long RemapP1DDMFree(long *const &pR) {
  RemapP1OpFree(*pR);
  *pR = 0;
  return 0;
}

// remapP1ddm(Tho, uo[], Do[], Th, u[]) for 2d meshes (the dual of F. Bouchut): the operator built, applied once, freed
static double RemapP1DDM(const pmesh &pTho, KN_< double > const &uo, KN_< double > const &Do, const pmesh &pTh, KN< double > *const &pu) {
  if (!pTho || !pTh) ExecError("remapP1ddm: a mesh is not defined");
  RemapP1DDMOp::Op *op = RemapP1DDMOp::Build2(*pTho, Do, *pTh);
  RemapP1DDMOp::Apply(*op, uo, *pu, std::vector< int >( ));
  delete op;
  return 0.;
}
// remapP1ddm(Tho, uo[], Do[], Th, u[]) for 3d meshes (the median dual): the operator built, applied once, freed
static double RemapP1DDM3d(const Fem2D::Mesh3 *const &pTho, KN_< double > const &uo, KN_< double > const &Do, const Fem2D::Mesh3 *const &pTh, KN< double > *const &pu) {
  if (!pTho || !pTh) ExecError("remapP1ddm: a mesh3 is not defined");
  RemapP1DDMOp::Op *op = RemapP1DDMOp::Build3(*pTho, Do, *pTh);
  RemapP1DDMOp::Apply(*op, uo, *pu, std::vector< int >( ));
  delete op;
  return 0.;
}
// remapP1ddm(Tho, uo[], Do[], Th, Dn[], u[]) for surface meshes (the median dual): Dn the P1 partition of unity of Th
static double RemapP1DDMS(const Fem2D::MeshS *const &pTho, KN_< double > const &uo, KN_< double > const &Do, const Fem2D::MeshS *const &pTh,
                          KN_< double > const &Dn, KN< double > *const &pu) {
  if (!pTho || !pTh) ExecError("remapP1ddm: a meshS is not defined");
  RemapP1DDMOp::Op *op = RemapP1DDMOp::BuildS(*pTho, Do, *pTh, Dn);
  RemapP1DDMOp::Apply(*op, uo, *pu, std::vector< int >( ));
  delete op;
  return 0.;
}

static void Load_Init() {
  Global.Add("adaptmeshddm", "(", new OneOperatorCode<AdaptationDDM>);
  Global.Add("remapP0ddm", "(", new OneOperator5_< double, pmesh, KN_< double >, KN_< double >, pmesh, KN< double > * >(RemapP0DDM));
  Global.Add("remapP0ddm", "(", new OneOperator5_< double, const Fem2D::Mesh3 *, KN_< double >, KN_< double >, const Fem2D::Mesh3 *, KN< double > * >(RemapP0DDM3));// 3d meshes
  Global.Add("remapP0ddmBuild", "(", new OneOperator4_< long, pmesh, KN_< double >, pmesh, long * >(RemapP0DDMBuild2));
  Global.Add("remapP0ddmBuild", "(", new OneOperator4_< long, const Fem2D::Mesh3 *, KN_< double >, const Fem2D::Mesh3 *, long * >(RemapP0DDMBuild3));
  Global.Add("remapP0ddm", "(", new OneOperator6_< double, const Fem2D::MeshS *, KN_< double >, KN_< double >, const Fem2D::MeshS *, KN_< double >, KN< double > * >(RemapP0DDMS));// meshS
  Global.Add("remapP0ddmBuild", "(", new OneOperator5_< long, const Fem2D::MeshS *, KN_< double >, const Fem2D::MeshS *, KN_< double >, long * >(RemapP0DDMBuildS));// meshS
  Global.Add("remapP0ddmApply", "(", new OneOperator3_< long, long, KN_< double >, KN< double > * >(RemapP0DDMApply));
  Global.Add("remapP0ddmApply", "(", new OneOperator4_< long, long, KN_< double >, KN< double > *, KN_< long > >(RemapP0DDMApplyG));
  Global.Add("remapP0ddmFree", "(", new OneOperator1_< long, long * >(RemapP0DDMFree));
  Global.Add("remapP1ddm", "(", new OneOperator5_< double, pmesh, KN_< double >, KN_< double >, pmesh, KN< double > * >(RemapP1DDM));// the dual mesh (2d)
  Global.Add("interpP1ddm", "(", new OneOperator5_< double, pmesh, KN_< double >, KN_< double >, pmesh, KN< double > * >(InterpP1DDM));// P1 interpolation (2d)
  Global.Add("interpP2ddm", "(", new OneOperator5_< double, pfes *, KN_< double >, KN_< double >, pfes *, KN< double > * >(InterpP2DDM));// P1/P2 interpolation of fespaces (2d)
  Global.Add("remapP1ddm", "(", new OneOperator5_< double, const Fem2D::Mesh3 *, KN_< double >, KN_< double >, const Fem2D::Mesh3 *, KN< double > * >(RemapP1DDM3d));// the median dual (3d)
  Global.Add("remapP1ddm", "(", new OneOperator6_< double, const Fem2D::MeshS *, KN_< double >, KN_< double >, const Fem2D::MeshS *, KN_< double >, KN< double > * >(RemapP1DDMS));// the median dual (meshS)
  Global.Add("remapP1ddmBuild", "(", new OneOperator4_< long, pmesh, KN_< double >, pmesh, long * >(RemapP1DDMBuild2));
  Global.Add("remapP1ddmBuild", "(", new OneOperator4_< long, const Fem2D::Mesh3 *, KN_< double >, const Fem2D::Mesh3 *, long * >(RemapP1DDMBuild3));
  Global.Add("remapP1ddmBuild", "(", new OneOperator5_< long, const Fem2D::MeshS *, KN_< double >, const Fem2D::MeshS *, KN_< double >, long * >(RemapP1DDMBuildS));// meshS
  Global.Add("remapP1ddmApply", "(", new OneOperator3_< long, long, KN_< double >, KN< double > * >(RemapP1DDMApply));
  Global.Add("remapP1ddmApply", "(", new OneOperator4_< long, long, KN_< double >, KN< double > *, KN_< long > >(RemapP1DDMApplyG));
  Global.Add("remapP1ddmFree", "(", new OneOperator1_< long, long * >(RemapP1DDMFree));
  if (verbosity > 1 && !mpirank) cout << " load: adaptmesh_ddm (adaptmeshddm)" << endl;
}

LOADFUNC(Load_Init)
