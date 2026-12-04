/* clang-format off */
//ff-c++-LIBRARY-dep: parmmg mmg mpi metis scotch [mshmet]
//ff-c++-cpp-dep:
/* clang-format on */

#include "ff++.hpp"
#include <cstring>// memcpy, ... (not "memory.h": the one of libMesh with [libMesh])
#if defined(__clang__)
  #pragma clang diagnostic push
  #pragma clang diagnostic ignored "-Wzero-as-null-pointer-constant"
#elif defined(__GNUC__) || defined(__GNUG__)
  #pragma GCC diagnostic push
  #pragma GCC diagnostic ignored "-Wzero-as-null-pointer-constant"
#endif
#include <parmmg/libparmmg.h>
#include <mmg/libmmg.h>// parmmgs: mmgs on the pieces of a distributed surface mesh
#if defined(__clang__)
  #pragma clang diagnostic pop
#elif defined(__GNUC__) || defined(__GNUG__)
  #pragma GCC diagnostic pop
#endif
#include "GenericMesh.hpp"
#include "../seq/mmgsS.hpp"// parmmgs: the pieces, mmgs on a piece, the periodic pass (shared with mmgs)
#include "../seq/mmg3S.hpp"// parmmg3d(..., periodic=): the periodic pass in 3d (shared with mmg3d)
#include "../seq/mshmetS.hpp"// the metric on a meshS (parmmgs), MshmetGroupMax, MshmetGroupScale: as adaptmesh
#ifdef WITH_mshmet
#include "../seq/mshmet3.hpp"// parmmg3d(Th, u, ...): the metric of the solutions by the mshmet library
#endif
#include <array>
#include <set>
#include <functional>
#include <map>
#include <vector>
#include <climits>
#include <algorithm>

using namespace Fem2D;

int ffmesh_to_PMMG_pParMesh(const Mesh3 &Th, PMMG_pParMesh& mesh, bool distributed) {
  int nVertices       = Th.nv;
  int nTetrahedra     = Th.nt;
  int nPrisms         = 0;
  int nTriangles      = Th.nbe;
  int nQuadrilaterals = 0;
  int nEdges          = 0;

  if(mesh->myrank == mesh->info.root || distributed) {
    if ( PMMG_Set_meshSize(mesh,nVertices,nTetrahedra,nPrisms,nTriangles,
                           nQuadrilaterals,nEdges) != 1 ) {
      exit(EXIT_FAILURE);
    }

    for (int k = 0; k < Th.nv; k++) {
      if ( PMMG_Set_vertex(mesh,Th.vertices[k].x,Th.vertices[k].y,
                           Th.vertices[k].z, Th.vertices[k].lab, k+1) != 1 ) {
        exit(EXIT_FAILURE);
      }
    }

    for (int k = 0; k < Th.nt; k++) {
      const Tet &K(Th.elements[k]);
      if ( PMMG_Set_tetrahedron(mesh,Th.operator()(K[0])+1,Th.operator()(K[1])+1,
                                Th.operator()(K[2])+1,Th.operator()(K[3])+1,K.lab,k+1) != 1 ) {
        exit(EXIT_FAILURE);
      }
    }

    for (int k = 0; k < Th.nbe; k++) {
      const Triangle3 &K(Th.be(k));
      if ( PMMG_Set_triangle(mesh,Th.operator()(K[0])+1,Th.operator()(K[1])+1,Th.operator()(K[2])+1,
                             K.lab,k+1) != 1 ) {
        exit(EXIT_FAILURE);
      }
    }
  }
  return 0;
}

int PMMG_pParMesh_to_ffmesh(const PMMG_pParMesh& mesh, Mesh3 *&T_TH3, bool distributed) {
    int ier;

    int nVertices   = 0;
    int nTetrahedra = 0;
    int nTriangles  = 0;
    int nEdges      = 0;

    if(mesh->myrank == mesh->info.root || distributed) {
      if ( PMMG_Get_meshSize(mesh,&nVertices,&nTetrahedra,NULL,&nTriangles,NULL,
                         &nEdges) !=1 ) {
        ier = MMG5_STRONGFAILURE;
      }

      Vertex3 *v = new Vertex3[nVertices];
      Tet *t = new Tet[nTetrahedra];
      Tet *tt = t;
      Triangle3 *b = new Triangle3[nTriangles];
      Triangle3 *bb = b;
      int k;

      int corner, required;

      for (k = 0; k < nVertices; k++) {
        if ( PMMG_Get_vertex(mesh,&(v[k].x),&(v[k].y),&(v[k].z),
                                     &(v[k].lab),&(corner),&(required)) != 1 ) {
          cout << "Unable to get mesh vertex " << k << endl;
          ier = MMG5_STRONGFAILURE;
        }
      }

      for ( k=0; k<nTetrahedra; k++ ) {
        int iv[4], lab;
        if ( PMMG_Get_tetrahedron(mesh,
                                 &(iv[0]),&(iv[1]),
                                 &(iv[2]),&(iv[3]),
                                 &(lab),&(required)) != 1 ) {
          cout << "Unable to get mesh tetra " << k << endl;
          ier = MMG5_STRONGFAILURE;
        }
        for (int i=0; i<4; i++)
          iv[i]--;
        tt++->set(v, iv, lab);
      }

      for ( k=0; k<nTriangles; k++ ) {
        int iv[3], lab;
        if ( PMMG_Get_triangle(mesh,
                                 &(iv[0]),&(iv[1]),&(iv[2]),
                                 &(lab),&(required)) != 1 ) {
          cout << "Unable to get mesh triangle " << k << endl;
          ier = MMG5_STRONGFAILURE;
        }
        for (int i=0; i<3; i++)
          iv[i]--;
        if(lab == 0 && distributed)
            lab = -111111;
        bb++->set(v, iv, lab);
      }

      T_TH3 = new Mesh3(nVertices, nTetrahedra, nTriangles, v, t, b, 1, 1);

      if (verbosity > 1) {
        cout << "transformation maillage --> mesh3 " << endl;
        cout << "vertices =" << nVertices << endl;
        cout << "tetrahedrons =" << nTetrahedra << endl;
        cout << "triangles =" << nTriangles << endl;
        cout << "T_TH3" << T_TH3->nv << " " << T_TH3->nt << " " << T_TH3->nbe << endl;
      }
    }
    return 0;
}

// ---- periodic= in distributed mode: the cells near the periodic boundaries kept on process 0
// After the distributed remeshing, ParMmg cuts the mesh without knowing the periodicity: the 2 sides of a periodic
// boundary may be on different processes. With periodic=labels, the tetrahedra at most periodicLayers layers (through
// the vertices) from a face whose label is in labels are sent to process 0 (as macro ThPeriodicity of macro_ddm.idp
// for the initial partition): with an overlap of periodicLayers cells built afterwards (DmeshReconstruct), the 2 sides
// of each periodic boundary are in the same local mesh (fvscheme(..., periodic=...) glues them) and the other
// processes have no periodic boundary. The layers are counted across the processes: the marks of the interface
// vertices (the vertices of the faces -111111 between the processes, matched by their coordinates) are exchanged.
// The node communicators of ParMmg are no more valid after the move (neighbors=: the neighbours before the move).
// owned= given P1 (one value per vertex: the partition of unity A.D of a P1, overlap >= 1): the P0 ownership of the
// cells, a cell owned by the owner of its vertex of smallest coordinates (x, then y, then z): the same choice on all the
// processes (no local numbering); the owner of a vertex has all the cells around it in its local mesh, so each cell is
// owned exactly once: checked (the owned measures and the measures of the P1 partition, summed over the processes)
template< class M >
static void OwnedFromP1(const M &Th, const KN< double > &D, KN< double > &own, MPI_Comm comm, const char *name) {
  const int nvk = M::Element::nv;
  own.resize(Th.nt);
  double loc[2] = {0, 0}, glo[2] = {0, 0};
  for (int k = 0; k < Th.nt; ++k) {
    int lmin = 0;
    for (int l = 1; l < nvk; ++l) {
      const R3 P = Th[k][l], Q = Th[k][lmin];
      if (P.x < Q.x || (P.x == Q.x && (P.y < Q.y || (P.y == Q.y && P.z < Q.z)))) lmin = l;
    }
    own[k] = fabs(D[Th(k, lmin)]) > 0.5 ? 1. : 0.;
    const double a = Th[k].mesure( );
    loc[0] += own[k]*a;
    for (int l = 0; l < nvk; ++l) loc[1] += D[Th(k, l)]*a/nvk;
  }
  MPI_Allreduce(loc, glo, 2, MPI_DOUBLE, MPI_SUM, comm);
  if (fabs(glo[0] - glo[1]) > 1e-8*max(glo[1], 1e-300)) {
    std::string e = std::string(name) + ": owned= (P1): the owned cells do not cover the domain once (overlap >= 1 needed)";
    ExecError(e.c_str( ));
  }
}

namespace ParMmgPeriodic {
typedef std::array< double, 3 > XYZ;
static const int fv[4][3] = {{3, 2, 1}, {0, 2, 3}, {3, 1, 0}, {0, 1, 2}};// the face opposite to each vertex (outward)
static std::array< int, 3 > FaceKey(int a, int b, int c) {
  std::array< int, 3 > k = {a, b, c};
  std::sort(k.begin( ), k.end( ));
  return k;
}
// a mesh as arrays: the vertices (x, y, z, label), the tetrahedra (4 vertices, label), the boundary faces
struct Arrays {
  std::vector< XYZ > xyz;
  std::vector< int > vlab, tet, tlab, bf, blab;
};
static void FromMesh3(const Mesh3 &Th, Arrays &A) {
  A.xyz.resize(Th.nv); A.vlab.resize(Th.nv);
  for (int i = 0; i < Th.nv; ++i) { A.xyz[i] = {Th(i).x, Th(i).y, Th(i).z}; A.vlab[i] = Th(i).lab; }
  A.tet.resize(4*Th.nt); A.tlab.resize(Th.nt);
  for (int k = 0; k < Th.nt; ++k) { for (int j = 0; j < 4; ++j) A.tet[4*k + j] = Th(k, j); A.tlab[k] = Th[k].lab; }
  A.bf.resize(3*Th.nbe); A.blab.resize(Th.nbe);
  for (int i = 0; i < Th.nbe; ++i) { for (int j = 0; j < 3; ++j) A.bf[3*i + j] = Th(Th.be(i)[j]); A.blab[i] = Th.be(i).lab; }
}
static Mesh3 *ToMesh3(const Arrays &A) {
  int nv = A.xyz.size( ), nt = A.tlab.size( ), nbe = A.blab.size( );
  Vertex3 *v = new Vertex3[nv];
  Tet *t = new Tet[nt];
  Triangle3 *b = new Triangle3[nbe];
  for (int i = 0; i < nv; ++i) { v[i].x = A.xyz[i][0]; v[i].y = A.xyz[i][1]; v[i].z = A.xyz[i][2]; v[i].lab = A.vlab[i]; }
  for (int k = 0; k < nt; ++k) { int iv[4] = {A.tet[4*k], A.tet[4*k + 1], A.tet[4*k + 2], A.tet[4*k + 3]}; t[k].set(v, iv, A.tlab[k]); }
  for (int i = 0; i < nbe; ++i) { int iv[3] = {A.bf[3*i], A.bf[3*i + 1], A.bf[3*i + 2]}; b[i].set(v, iv, A.blab[i]); }
  return new Mesh3(nv, nt, nbe, v, t, b, 1, 1);
}
// the search of points by their coordinates up to a tolerance tol (a grid of cells of size tol: a point is looked for
// in its cell and in the 26 neighbouring cells)
struct PointGrid {
  double tol;
  std::map< std::array< long long, 3 >, std::vector< int > > cells;
  std::vector< XYZ > pts;
  explicit PointGrid(double t) : tol(t) {}
  std::array< long long, 3 > Cell(const XYZ &P) const {
    return {(long long)std::floor(P[0]/tol), (long long)std::floor(P[1]/tol), (long long)std::floor(P[2]/tol)};
  }
  int Find(const XYZ &P) const {
    std::array< long long, 3 > c = Cell(P);
    for (int i = -1; i <= 1; ++i) for (int j = -1; j <= 1; ++j) for (int k = -1; k <= 1; ++k) {
      auto it = cells.find({c[0] + i, c[1] + j, c[2] + k});
      if (it == cells.end( )) continue;
      for (int q : it->second)
        if (std::fabs(pts[q][0] - P[0]) <= tol && std::fabs(pts[q][1] - P[1]) <= tol && std::fabs(pts[q][2] - P[2]) <= tol) return q;
    }
    return -1;
  }
  int Add(const XYZ &P) { int q = pts.size( ); pts.push_back(P); cells[Cell(P)].push_back(q); return q; }
};
// the tolerance of the matching of the points: 1e-9 times the size of the global bounding box
static double Tolerance(const Arrays &A, MPI_Comm comm) {
  double b[6] = {1e300, 1e300, 1e300, 1e300, 1e300, 1e300}, g[6];// min of x, y, z and of -x, -y, -z
  for (const XYZ &P : A.xyz)
    for (int d = 0; d < 3; ++d) { b[d] = std::min(b[d], P[d]); b[3 + d] = std::min(b[3 + d], -P[d]); }
  MPI_Allreduce(b, g, 6, MPI_DOUBLE, MPI_MIN, comm);
  double ext = 0;
  for (int d = 0; d < 3; ++d) ext = std::max(ext, -g[3 + d] - g[d]);
  return 1e-9*std::max(ext, 1e-300);
}
// the interface vertices: the vertices of the faces between the processes (label -111111); their coordinates are
// gathered on all the processes and matched up to tol (the node communicators of ParMmg are not used: their lists do
// not always give the vertices of the output mesh)
struct Interface {
  std::vector< int > ifc;// the local interface vertices
  std::vector< std::vector< int > > same;// for each of them: its positions in the gathered list (other processes)
  std::vector< int > cnt, dsp;// the gathered list: counts and displacements per process
};
static void MatchInterface(const Arrays &A, double tol, Interface &I, MPI_Comm comm) {
  const int fake = -111111;
  int rank, size;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  std::vector< char > on(A.xyz.size( ), 0);
  for (size_t i = 0; i < A.blab.size( ); ++i)
    if (A.blab[i] == fake) for (int j = 0; j < 3; ++j) on[A.bf[3*i + j]] = 1;
  I.ifc.clear( );
  for (size_t v = 0; v < on.size( ); ++v) if (on[v]) I.ifc.push_back(v);
  int n = I.ifc.size( );
  std::vector< double > sc;
  for (int v : I.ifc) sc.insert(sc.end( ), A.xyz[v].begin( ), A.xyz[v].end( ));
  I.cnt.resize(size); I.dsp.assign(size + 1, 0);
  MPI_Allgather(&n, 1, MPI_INT, I.cnt.data( ), 1, MPI_INT, comm);
  for (int r = 0; r < size; ++r) I.dsp[r + 1] = I.dsp[r] + I.cnt[r];
  std::vector< int > c3(size), d3(size);
  for (int r = 0; r < size; ++r) { c3[r] = 3*I.cnt[r]; d3[r] = 3*I.dsp[r]; }
  std::vector< double > all(std::max(3*I.dsp[size], 1));
  MPI_Allgatherv(sc.data( ), 3*n, MPI_DOUBLE, all.data( ), c3.data( ), d3.data( ), MPI_DOUBLE, comm);
  PointGrid grid(tol);// the local interface vertices
  for (int v : I.ifc) grid.Add(A.xyz[v]);
  I.same.assign(n, std::vector< int >( ));
  for (int r = 0; r < size; ++r) {
    if (r == rank) continue;
    for (int q = I.dsp[r]; q < I.dsp[r + 1]; ++q) {
      int j = grid.Find({all[3*q], all[3*q + 1], all[3*q + 2]});
      if (j >= 0) I.same[j].push_back(q);
    }
  }
}
// the marks of the interface vertices: OR over the processes which share them
static void SyncMarks(std::vector< char > &vmark, const Interface &I, MPI_Comm comm) {
  int size;
  MPI_Comm_size(comm, &size);
  std::vector< char > sm(I.ifc.size( )), all(std::max(I.dsp[size], 1));
  for (size_t j = 0; j < I.ifc.size( ); ++j) sm[j] = vmark[I.ifc[j]];
  MPI_Allgatherv(sm.data( ), sm.size( ), MPI_CHAR, all.data( ), I.cnt.data( ), I.dsp.data( ), MPI_CHAR, comm);
  for (size_t j = 0; j < I.ifc.size( ); ++j)
    for (int q : I.same[j]) if (all[q]) vmark[I.ifc[j]] = 1;
}
// the move of the tetrahedra near the periodic boundaries to process 0; A is replaced by the new local mesh
static void MoveToRoot(Arrays &A, const std::vector< long > &labs, long layers, MPI_Comm comm) {
  int rank, size;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  const int fake = -111111;// the interfaces between the processes (macro_ddm.idp)
  const double tol = Tolerance(A, comm);
  Interface I;
  MatchInterface(A, tol, I, comm);
  int nv = A.xyz.size( ), nt = A.tlab.size( ), nbe = A.blab.size( );
  // the cells at most layers layers from a periodic face
  std::vector< char > vmark(nv, 0), cmark(nt, 0);
  for (int i = 0; i < nbe; ++i)
    if (std::find(labs.begin( ), labs.end( ), (long)A.blab[i]) != labs.end( ))
      for (int j = 0; j < 3; ++j) vmark[A.bf[3*i + j]] = 1;
  SyncMarks(vmark, I, comm);
  for (long l = 0; l <= layers; ++l) {
    for (int k = 0; k < nt; ++k)
      for (int j = 0; j < 4; ++j) if (vmark[A.tet[4*k + j]]) cmark[k] = 1;
    if (l == layers) break;
    for (int k = 0; k < nt; ++k)
      if (cmark[k]) for (int j = 0; j < 4; ++j) vmark[A.tet[4*k + j]] = 1;
    SyncMarks(vmark, I, comm);
  }
  if (rank == 0) std::fill(cmark.begin( ), cmark.end( ), 0);// process 0 keeps all its cells
  // the faces: the boundary faces (label) and the tetrahedra of each face
  std::map< std::array< int, 3 >, int > blabel;
  for (int i = 0; i < nbe; ++i) blabel[FaceKey(A.bf[3*i], A.bf[3*i + 1], A.bf[3*i + 2])] = A.blab[i];
  std::map< std::array< int, 3 >, std::vector< int > > ftet;
  for (int k = 0; k < nt; ++k)
    for (int f = 0; f < 4; ++f) ftet[FaceKey(A.tet[4*k + fv[f][0]], A.tet[4*k + fv[f][1]], A.tet[4*k + fv[f][2]])].push_back(k);
  // the label of the face f of the tetrahedron k in the piece kept (keep = 1) or moved (keep = 0); INT_MIN: interior
  auto flabel = [&](int k, int f, bool keep) {
    std::array< int, 3 > key = FaceKey(A.tet[4*k + fv[f][0]], A.tet[4*k + fv[f][1]], A.tet[4*k + fv[f][2]]);
    auto b = blabel.find(key);
    if (b != blabel.end( )) return b->second;
    for (int kk : ftet[key]) if (kk != k && (bool)!cmark[kk] != keep) return fake;// the other side changes of piece
    return INT_MIN;
  };
  // the records sent to process 0: per tetrahedron 12 coordinates, 4 vertex labels, its label, 4 face labels
  std::vector< double > sd;
  std::vector< int > si;
  for (int k = 0; k < nt; ++k)
    if (cmark[k]) {
      for (int j = 0; j < 4; ++j) { const XYZ &P = A.xyz[A.tet[4*k + j]]; sd.insert(sd.end( ), P.begin( ), P.end( )); si.push_back(A.vlab[A.tet[4*k + j]]); }
      si.push_back(A.tlab[k]);
      for (int f = 0; f < 4; ++f) si.push_back(flabel(k, f, false));
    }
  int ns = si.size( );
  std::vector< int > rcnt(size), rdsp(size + 1, 0), rcntd(size), rdspd(size + 1, 0);
  MPI_Gather(&ns, 1, MPI_INT, rcnt.data( ), 1, MPI_INT, 0, comm);
  std::vector< int > rbi, rbd;
  std::vector< double > rd;
  if (rank == 0) {
    for (int r = 0; r < size; ++r) { rdsp[r + 1] = rdsp[r] + rcnt[r]; rcntd[r] = rcnt[r]/9*12; rdspd[r + 1] = rdspd[r] + rcntd[r]; }
    rbi.resize(max(rdsp[size], 1)); rd.resize(max(rdspd[size], 1));
  }
  MPI_Gatherv(si.data( ), ns, MPI_INT, rbi.data( ), rcnt.data( ), rdsp.data( ), MPI_INT, 0, comm);
  MPI_Gatherv(sd.data( ), sd.size( ), MPI_DOUBLE, rd.data( ), rcntd.data( ), rdspd.data( ), MPI_DOUBLE, 0, comm);
  // the new local mesh
  Arrays B;
  std::vector< int > nn(nv, -1);
  PointGrid vgrid(tol);// the vertices of the new piece, merged by their coordinates up to tol
  auto addv = [&](const XYZ &P, int lab) {
    int g = vgrid.Find(P);
    if (g >= 0) return g;
    g = vgrid.Add(P);
    B.xyz.push_back(P); B.vlab.push_back(lab);
    return g;
  };
  std::map< std::array< int, 3 >, std::pair< std::array< int, 3 >, int > > faces;// key -> oriented face, label
  std::map< std::array< int, 3 >, int > fcount;
  auto addf = [&](int a, int b, int c, int lab) {
    std::array< int, 3 > key = FaceKey(a, b, c);
    if (fcount[key]++ == 0) faces[key] = std::make_pair(std::array< int, 3 >{a, b, c}, lab);
    else if (faces[key].second == fake && lab != fake) faces[key].second = lab;// a label of the user wins
  };
  for (int k = 0; k < nt; ++k)
    if (!cmark[k]) {
      int g[4];
      for (int j = 0; j < 4; ++j) g[j] = addv(A.xyz[A.tet[4*k + j]], A.vlab[A.tet[4*k + j]]);
      for (int j = 0; j < 4; ++j) B.tet.push_back(g[j]);
      B.tlab.push_back(A.tlab[k]);
      for (int f = 0; f < 4; ++f) {
        int lab = flabel(k, f, true);
        if (lab != INT_MIN) addf(g[fv[f][0]], g[fv[f][1]], g[fv[f][2]], lab);
      }
    }
  if (rank == 0) {
    int nr = rbi.size( ) >= 9 ? rdsp[size]/9 : 0;
    for (int q = 0; q < nr; ++q) {
      const int *it = &rbi[9*q];
      const double *d = &rd[12*q];
      int g[4];
      for (int j = 0; j < 4; ++j) g[j] = addv({d[3*j], d[3*j + 1], d[3*j + 2]}, it[j]);
      for (int j = 0; j < 4; ++j) B.tet.push_back(g[j]);
      B.tlab.push_back(it[4]);
      for (int f = 0; f < 4; ++f)
        if (it[5 + f] != INT_MIN) addf(g[fv[f][0]], g[fv[f][1]], g[fv[f][2]], it[5 + f]);
    }
  }
  // the faces between 2 cells of the new piece (an old interface fake on both sides) are removed
  std::map< std::array< int, 3 >, int > ncell;
  for (size_t k = 0; k < B.tlab.size( ); ++k)
    for (int f = 0; f < 4; ++f) ncell[FaceKey(B.tet[4*k + fv[f][0]], B.tet[4*k + fv[f][1]], B.tet[4*k + fv[f][2]])]++;
  for (auto &F : faces) {
    if (ncell[F.first] == 2 && F.second.second == fake) continue;
    for (int j = 0; j < 3; ++j) B.bf.push_back(F.second.first[j]);
    B.blab.push_back(F.second.second);
  }
  long nk = B.tlab.size( );
  if (nk == 0) ExecError("parmmg3d periodic=: a process has only cells near the periodic boundaries (too many processes for this mesh)");
  A.xyz.swap(B.xyz); A.vlab.swap(B.vlab); A.tet.swap(B.tet); A.tlab.swap(B.tlab); A.bf.swap(B.bf); A.blab.swap(B.blab);
}
// owned=: the part of the local mesh (with overlap) owned by this process, as trunc(Th, owned > 0.5, label = -111111):
// the tetrahedra of value > 0.5; the faces of the boundary of the part: the label of the user (a boundary face of Th),
// otherwise -111111 (the interfaces with the other processes); the faces of the user inside the part kept (not the old
// interfaces -111111); vmap: the vertex of Th -> the vertex of the part (-1: not in it)
static void OwnedPart3(const Mesh3 &Th, const KN< double > &own, Arrays &B, std::vector< int > &vmap) {
  const int fake = -111111;
  vmap.assign(Th.nv, -1);
  B = Arrays( );
  std::map< std::array< int, 3 >, int > blabel;// the boundary faces of Th (vertices of Th) and their label
  for (int i = 0; i < Th.nbe; ++i)
    if (Th.be(i).lab != fake) blabel[FaceKey(Th(Th.be(i)[0]), Th(Th.be(i)[1]), Th(Th.be(i)[2]))] = Th.be(i).lab;
  std::map< std::array< int, 3 >, std::pair< std::array< int, 3 >, int > > faces;// key (vertices of Th) -> oriented face (part), count
  for (int k = 0; k < Th.nt; ++k) {
    if (own[k] <= 0.5) continue;
    int g[4];
    for (int j = 0; j < 4; ++j) {
      int v = Th(k, j);
      if (vmap[v] < 0) {
        vmap[v] = B.xyz.size( );
        B.xyz.push_back({Th(v).x, Th(v).y, Th(v).z});
        B.vlab.push_back(Th(v).lab);
      }
      g[j] = vmap[v];
      B.tet.push_back(g[j]);
    }
    B.tlab.push_back(Th[k].lab);
    for (int f = 0; f < 4; ++f) {// the faces oriented outward of the tetrahedron
      std::array< int, 3 > key = FaceKey(Th(k, fv[f][0]), Th(k, fv[f][1]), Th(k, fv[f][2]));
      auto it = faces.find(key);
      if (it == faces.end( )) faces[key] = std::make_pair(std::array< int, 3 >{g[fv[f][0]], g[fv[f][1]], g[fv[f][2]]}, 1);
      else it->second.second++;
    }
  }
  for (const auto &F : faces) {
    auto b = blabel.find(F.first);
    int lab;
    if (b != blabel.end( )) lab = b->second;// a face of the user (on the boundary of the part or inside)
    else if (F.second.second == 1) lab = fake;// the boundary of the part: an interface
    else continue;
    for (int j = 0; j < 3; ++j) B.bf.push_back(F.second.first[j]);
    B.blab.push_back(lab);
  }
}
// owned=: the node communicators of ParMmg (comms[0] the neighbours, comms[1+2i] the local numbers (from 1), comms[2+2i]
// the global numbers) of the part B: the interface vertices (faces -111111) matched by their coordinates on all the
// processes (MatchInterface); the global number of a vertex: 1 + its smallest position in the gathered list of all
// the processes which share it (the same number on all of them)
static void NodeCommunicators3(const Arrays &B, MPI_Comm comm, KN< KN< long > > &comms) {
  int rank, size;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  const double tol = Tolerance(B, comm);
  Interface I;
  MatchInterface(B, tol, I, comm);
  std::map< int, std::vector< std::pair< long, long > > > shared;// neighbour -> (local number, global number)
  for (size_t j = 0; j < I.ifc.size( ); ++j) {
    long gmin = I.dsp[rank] + j;
    for (int q : I.same[j]) gmin = std::min(gmin, (long)q);
    for (int q : I.same[j]) {
      int r = std::upper_bound(I.dsp.begin( ), I.dsp.end( ), q) - I.dsp.begin( ) - 1;// the process of the position q
      shared[r].push_back(std::make_pair((long)I.ifc[j] + 1, gmin + 1));
    }
  }
  const int nc = shared.size( );
  comms.resize(1 + 2*nc);
  comms[0].resize(nc);
  int ic = 0;
  for (auto &S : shared) {
    std::sort(S.second.begin( ), S.second.end( ));
    S.second.erase(std::unique(S.second.begin( ), S.second.end( )), S.second.end( ));
    comms[0][ic] = S.first;
    comms[1 + 2*ic].resize(S.second.size( ));
    comms[2 + 2*ic].resize(S.second.size( ));
    for (int j = 0; j < (int)S.second.size( ); ++j) { comms[1 + 2*ic][j] = S.second[j].first; comms[2 + 2*ic][j] = S.second[j].second; }
    ic++;
  }
}
}// namespace ParMmgPeriodic

// parmmg3d(Th, u, ...), distributed mode: the metric of the vertices shared by several processes (the node
// communicators: comms[0] the neighbours, comms[1+2i] the local numbers (from 1), comms[2+2i] the global numbers)
// made the same on all of them: isotropic, the smallest size; anisotropic, the mean of the tensors
static void SyncInterfaceMetric(KN< double > &met, bool iso, const KN< KN< long > > &comms, MPI_Comm comm) {
  const int nc = comms[0].N( ), m = iso ? 1 : 6;
  if (nc == 0) return;
  std::vector< std::vector< int > > idx(nc);
  std::vector< std::vector< double > > sbuf(nc), rbuf(nc);
  std::vector< MPI_Request > rq(2*nc);
  for (int ic = 0; ic < nc; ++ic) {
    const KN< long > &loc = comms[1 + 2*ic], &glo = comms[2 + 2*ic];
    std::vector< std::pair< long, int > > g(loc.N( ));
    for (int j = 0; j < loc.N( ); ++j) g[j] = std::make_pair(glo[j], int(loc[j]) - 1);
    std::sort(g.begin( ), g.end( ));// the same order on both processes: the global numbers
    idx[ic].resize(g.size( ));
    sbuf[ic].resize(m*g.size( ));
    rbuf[ic].resize(m*g.size( ));
    for (size_t j = 0; j < g.size( ); ++j) {
      idx[ic][j] = g[j].second;
      for (int l = 0; l < m; ++l) sbuf[ic][m*j + l] = met[m*g[j].second + l];
    }
    MPI_Irecv(rbuf[ic].data( ), rbuf[ic].size( ), MPI_DOUBLE, comms[0][ic], 765, comm, &rq[2*ic]);
    MPI_Isend(sbuf[ic].data( ), sbuf[ic].size( ), MPI_DOUBLE, comms[0][ic], 765, comm, &rq[2*ic + 1]);
  }
  MPI_Waitall(rq.size( ), rq.data( ), MPI_STATUSES_IGNORE);
  const int nv = met.N( )/m;
  std::vector< int > cnt(nv, 1);
  KN< double > sum(met);
  for (int ic = 0; ic < nc; ++ic)
    for (size_t j = 0; j < idx[ic].size( ); ++j) {
      const int i = idx[ic][j];
      if (iso) met[i] = std::min(met[i], rbuf[ic][j]);
      else {
        for (int l = 0; l < 6; ++l) sum[6*i + l] += rbuf[ic][6*j + l];
        cnt[i]++;
      }
    }
  if (!iso)
    for (int i = 0; i < nv; ++i)
      for (int l = 0; l < 6; ++l) met[6*i + l] = sum[6*i + l]/cnt[i];
}

class parmmg_Op : public E_F0mps {
 public:
  Expression eTh, xx, yy, zz;
  std::vector< Expression > sol;// parmmg3d(Th, u, v, ...): the solutions which give the metric (their components)
  std::vector< int > grp;// grp[k]: the solution of the component k (a vector: one solution, as adaptmesh)
  static const int n_name_param = 43;
  static basicAC_F0::name_and_type name_param[];
  Expression nargs[n_name_param];

  KN_< long > arg(int i, Stack stack, KN_< long > a) const {
    return nargs[i] ? GetAny< KN_< long > >((*nargs[i])(stack)) : a;
  }

  KN_< double > arg(int i, Stack stack, KN_< double > a) const {
    return nargs[i] ? GetAny< KN_< double > >((*nargs[i])(stack)) : a;
  }

  double arg(int i, Stack stack, double a) const {
    return nargs[i] ? GetAny< double >((*nargs[i])(stack)) : a;
  }

  long arg(int i, Stack stack, long a) const {
    return nargs[i] ? GetAny< long >((*nargs[i])(stack)) : a;
  }

  long arg(int i, Stack stack, bool a) const {
    return nargs[i] ? GetAny< bool >((*nargs[i])(stack)) : a;
  }

 public:
  parmmg_Op(const basicAC_F0 &args, Expression tth) : eTh(tth) {
    if (verbosity > 1) {
      cout << "parmmg" << endl;
    }

    args.SetNameParam(n_name_param, name_param, nargs);
    for (int i = 1; i < args.size( ); i++) {// the solutions: expressions of any finite element space
      if (args[i].left( ) == atype< E_Array >( )) {// [ux, uy, uz]: each component a solution (as adaptmesh)
        const E_Array *a = dynamic_cast< const E_Array * >(args[i].LeftValue( ));
        ffassert(a);
        for (int j = 0; j < a->size( ); j++) { sol.push_back(to< double >((*a)[j])); grp.push_back(i - 1); }
      }
      else { sol.push_back(to< double >(args[i])); grp.push_back(i - 1); }
    }
  }

  AnyType operator( )(Stack stack) const;
};

basicAC_F0::name_and_type parmmg_Op::name_param[] = {
{"metric"            , &typeid(KN< double > *)},
{"comm"              , &typeid(pcommworld)},
{"verbose"           , &typeid(long)},/*!< [-10..10], Tune level of verbosity */
{"mmgVerbose"        , &typeid(long)},/*!< [-10..10], Tune level of verbosity of Mmg */
{"mem"               , &typeid(long)},/*!< [n/-1], Set memory size to n Mbytes or keep the default value */
{"debug"             , &typeid(bool)},/*!< [1/0], Turn on/off debug mode */
{"mmgDebug"          , &typeid(bool)},/*!< [1/0], Turn on/off debug mode */
{"angle"             , &typeid(bool)},/*!< [1/0], Turn on/off angle detection */
{"iso"               , &typeid(bool)},/*!< [1/0], Level-set meshing */
{"lag"               , &typeid(long)},/*!< [-1/0/1/2], Lagrangian option */
{"opnbdy"            , &typeid(bool)},/*!< [0/1], Enable preservation of open boundaries */
{"optim"             , &typeid(bool)},/*!< [1/0], Optimize mesh keeping its initial edge sizes */
{"optimLES"          , &typeid(bool)},/*!< [1/0], Strong mesh optimization for Les computations */
{"noinsert"          , &typeid(bool)},/*!< [1/0], Avoid/allow point insertion */
{"noswap"            , &typeid(bool)},/*!< [1/0], Avoid/allow edge or face flipping */
{"nomove"            , &typeid(bool)},/*!< [1/0], Avoid/allow point relocation */
{"nosurf"            , &typeid(bool)},/*!< [1/0], Avoid/allow surface modifications */
{"anisosize"         , &typeid(bool)},/*!< [1/0], Turn on/off anisotropic metric creation when no metric is provided */
{"octree"            , &typeid(long)},/*!< [n], Specify the max number of points per octree cell (DELAUNAY) */
{"meshSize"          , &typeid(long)},/*!< [n], Target mesh size of Mmg (advanced use) */
{"metisRatio"        , &typeid(long)},/*!< [n], wanted ratio # mesh / # metis super nodes (advanced use) */
{"ifcLayers"         , &typeid(long)},/*!< [n], Number of layers of interface displacement */
{"groupsRatio"       , &typeid(double)},/*!< [val], Allowed imbalance between current and desired groups size */
{"niter"             , &typeid(long)},/*!< [n], Set the number of remeshing iterations */
{"angleDetection"    , &typeid(double)},/*!< [val], Value for angle detection */
{"hmin"              , &typeid(double)},/*!< [val], Minimal mesh size */
{"hmax"              , &typeid(double)},/*!< [val], Maximal mesh size */
{"hsiz"              , &typeid(double)},/*!< [val], Constant mesh size */
{"hausd"             , &typeid(double)},/*!< [val], Control global Hausdorff distance (on all the boundary surfaces of the mesh) */
{"hgrad"             , &typeid(double)},/*!< [val], Control gradation */
{"hgradreq"          , &typeid(double)},/*!< [val], Control gradation from required entities */
{"ls"                , &typeid(double)},/*!< [val], Value of level-set */
{"requiredTriangle"  , &typeid(KN<long>*)},/*!< [val], References of surfaces with required triangles */
{"localParameter"    , &typeid(KNM<double>*)},/*!< [val], Local parameters on given surfaces */
{"nodeCommunicators" , &typeid(KN<KN<long>>*)},
{"neighbors"         , &typeid(KN<long>*)},
{"periodic"          , &typeid(KN<long>*)},/*!< [val], distributed mode: labels of the periodic boundaries, the cells near them sent to process 0 */
{"periodicLayers"    , &typeid(long)},/*!< [n], distributed mode with periodic=: the number of layers of cells sent to process 0 (the overlap, 2) */
{"nobalancing"       , &typeid(bool)},/*!< [1/0], Deactivate load balancing of the output mesh */
{"err"               , &typeid(double)},/*!< [val], parmmg3d(Th, u, ...): the error of the metric of the solutions (0.01) */
{"aniso"             , &typeid(bool)},/*!< [0/1], parmmg3d(Th, u, ...): an anisotropic metric */
{"normalization"     , &typeid(bool)},/*!< [1/0], parmmg3d(Th, u, ...): the error relative to the global max|u| */
{"owned"             , &typeid(KN< double > *)}/*!< P0 or P1 on Th (the partition of unity A.D): Th with overlap, the owned part adapted (distributed mode, no nodeCommunicators=) */
};

class parmmg_ff : public OneOperator {
 public:
  // parmmg3d(Th [, u, v, ...], ...): with solutions (expressions of any finite element space, as adaptmesh), the
  // metric is the one of mshmet(Th, u, v, ...) (the mshmet library, mshmet3.hpp)
  parmmg_ff( ) : OneOperator(atype< const Mesh3* >( ), ArrayOfaType(atype< const Mesh3* >( ), true)) {}

  E_F0 *code(const basicAC_F0 &args) const { return new parmmg_Op(args, t[0]->CastTo(args[0])); }
};

AnyType parmmg_Op::operator( )(Stack stack) const {
  // initialisation
  MeshPoint *mp(MeshPointStack(stack)), mps = *mp;
  Mesh3 *pTh = GetAny< Mesh3 * >((*eTh)(stack));

  ffassert(pTh);

  KN< double > *pmetric = nullptr;

  if (nargs[0]) {
    pmetric = GetAny< KN< double > * >((*nargs[0])(stack));
  }

  pcommworld pcomm = nullptr;

  if (nargs[1]) {
    pcomm = GetAny<pcommworld>((*nargs[1])(stack));
  }

  MPI_Comm comm = pcomm ? *(MPI_Comm*)pcomm : MPI_COMM_WORLD;

  // owned= (the P0 or P1 partition of unity A.D, as adaptmeshddm; P1: OwnedFromP1): Th is the local mesh WITH
  // overlap; the owned part (without
  // overlap, the interfaces -111111) and its node communicators are built here (as macro ParMmgCreateCommunicators of
  // macro_ddm.idp, without PETSc); the metric of the solutions is computed on the whole local mesh, then restricted
  Mesh3 &Th0 = *pTh;// the mesh given
  Mesh3 *pOwned = nullptr;
  std::vector< int > vmapOwned;// the vertex of Th0 -> the vertex of the owned part (-1: not in it)
  KN< KN< long > > ownedComms;
  if (nargs[42]) {
    if (nargs[34]) ExecError("parmmg3d: owned= and nodeCommunicators= can not be given together");
    const KN< double > &own0 = *GetAny< KN< double > * >((*nargs[42])(stack));
    if (own0.N( ) != Th0.nt && own0.N( ) != Th0.nv) ExecError("parmmg3d: owned= must be P0 or P1 on Th (the partition of unity A.D)");
    KN< double > ownP0;// owned= P1: the owned tetrahedra
    if (own0.N( ) != Th0.nt) OwnedFromP1(Th0, own0, ownP0, comm, "parmmg3d");
    const KN< double > &own = own0.N( ) == Th0.nt ? own0 : ownP0;
    ParMmgPeriodic::Arrays B;
    ParMmgPeriodic::OwnedPart3(Th0, own, B, vmapOwned);
    if (B.tlab.empty( )) ExecError("parmmg3d: owned= gives no tetrahedron on a process");
    ParMmgPeriodic::NodeCommunicators3(B, comm, ownedComms);
    pOwned = ParMmgPeriodic::ToMesh3(B);
  }
  Mesh3 &Th = pOwned ? *pOwned : Th0;// the mesh given to ParMmg
  int nv = Th.nv;
  // owned= with metric=: the metric given on Th0, restricted to the owned part
  KN< double > metOwned;
  if (pOwned && pmetric && pmetric->N( ) > 0) {
    const int m = pmetric->N( )/Th0.nv;
    if (m*Th0.nv != pmetric->N( ) || (m != 1 && m != 6)) ExecError("parmmg3d: with owned=, metric= must be given on the vertices of Th");
    metOwned.resize(m*Th.nv);
    for (int i = 0; i < Th0.nv; ++i)
      if (vmapOwned[i] >= 0) for (int l = 0; l < m; ++l) metOwned[m*vmapOwned[i] + l] = (*pmetric)[m*i + l];
    pmetric = &metOwned;
  }

  PMMG_pParMesh mesh;
  MMG5_pSol sol;
  MMG5_pSol met;

  mesh = nullptr;
  sol = nullptr;
  met = nullptr;

  PMMG_Init_parMesh(PMMG_ARG_start,
                    PMMG_ARG_ppParMesh,&mesh,
                    PMMG_ARG_pMesh,PMMG_ARG_pMet,PMMG_ARG_pLs,
                    PMMG_ARG_dim,3,PMMG_ARG_MPIComm,comm,
                    PMMG_ARG_end);

  KN< KN< long > >* communicators = nargs[34] ? GetAny< KN< KN< long > >* >((*nargs[34])(stack)) : (pOwned ? &ownedComms : nullptr);
  ffmesh_to_PMMG_pParMesh(Th, mesh, communicators != NULL);

  int root = mesh->info.root;
  int myrank = mesh->myrank;
  KN< double > metsol;// parmmg3d(Th, u, v, ...): the metric of the solutions, as mshmet(Th, u, v, ...)
  if (this->sol.size( )) {
#ifdef WITH_mshmet
    if (nargs[0]) ExecError("parmmg3d: the solutions and metric= can not be given together");
    if (nargs[8] && arg(8, stack, false)) ExecError("parmmg3d: the solutions can not be given with iso=1 (level set)");
    if (nargs[9]) ExecError("parmmg3d: the solutions can not be given with lag= (lagrangian mode)");
    const bool distributed = communicators != NULL;
    const int ns = this->sol.size( );
    const bool aniso = arg(40, stack, false);
    int nnu = arg(41, stack, true);
    // the default hmax: the diameter of the (global) mesh, as adaptmesh
    double bb[6] = {1e300, 1e300, 1e300, 1e300, 1e300, 1e300}, gb[6];// min x, y, z and -max x, y, z
    for (int i = 0; i < nv; i++) {
      R3 P(Th(i));
      bb[0] = min(bb[0], P.x); bb[1] = min(bb[1], P.y); bb[2] = min(bb[2], P.z);
      bb[3] = min(bb[3], -P.x); bb[4] = min(bb[4], -P.y); bb[5] = min(bb[5], -P.z);
    }
    if (distributed) MPI_Allreduce(bb, gb, 6, MPI_DOUBLE, MPI_MIN, comm);
    else for (int l = 0; l < 6; l++) gb[l] = bb[l];
    const double diam = sqrt((gb[0] + gb[3])*(gb[0] + gb[3]) + (gb[1] + gb[4])*(gb[1] + gb[4]) + (gb[2] + gb[5])*(gb[2] + gb[5]));
    const double hmin = arg(25, stack, 1e-100), hmax = arg(26, stack, diam);
    KN< double > tabsol;
    // owned=: the solutions and the metric on the whole local mesh Th0 (the vertices of the interfaces see the cells of
    // the overlap), then restricted to the owned part
    if (distributed || myrank == root) MshmetM3Values(stack, Th0, this->sol, tabsol);
    if (nnu == 1 && (distributed || myrank == root)) {// as adaptmesh: a scale per solution (a vector: the max of its
      std::vector< double > gmax, gg;// norm), over all the processes in the distributed mode (the same criterion)
      MshmetGroupMax(tabsol, grp, gmax);
      if (distributed) {
        gg.resize(gmax.size( ));
        MPI_Allreduce(gmax.data( ), gg.data( ), gmax.size( ), MPI_DOUBLE, MPI_MAX, comm);
        gmax = gg;
      }
      MshmetGroupScale(tabsol, grp, gmax);
      nnu = 0;
    }
    if (distributed || myrank == root) {
      MshmetM3Metric(Th0, tabsol, ns, nnu, !aniso, hmin, hmax, arg(39, stack, 0.01), metsol);
      if (pOwned) {
        const int m = aniso ? 6 : 1;
        KN< double > mo(m*Th.nv);
        for (int i = 0; i < Th0.nv; ++i)
          if (vmapOwned[i] >= 0) for (int l = 0; l < m; ++l) mo[m*vmapOwned[i] + l] = metsol[m*i + l];
        metsol.resize(mo.N( ));
        metsol = mo;
      }
      if (distributed) SyncInterfaceMetric(metsol, !aniso, *communicators, comm);
    }
    pmetric = &metsol;
#else
    ExecError("parmmg3d(Th, u, ...): the plugin parmmg is compiled without the mshmet library");
#endif
  }

  if(myrank == root || communicators != NULL) {
    if (pmetric && pmetric->N( ) > 0) {
      const KN< double > &metric = *pmetric;
      if (metric.N( ) == Th.nv) {
        if ( PMMG_Set_metSize(mesh,MMG5_Vertex,Th.nv,MMG5_Scalar) != 1 ) {
          printf("Unable to allocate the metric array.\n");
          exit(EXIT_FAILURE);
        }
        if ( PMMG_Set_scalarMets(mesh,metric) != 1 ) {
          printf("Unable to set metric.\n");
          exit(EXIT_FAILURE);
        }
      }
      else {
        if ( PMMG_Set_metSize(mesh,MMG5_Vertex,Th.nv,MMG5_Tensor) != 1 ) {
          printf("Unable to allocate the metric array.\n");
          exit(EXIT_FAILURE);
        }
        static const int perm[6] = {0, 1, 3, 2, 4, 5};
        for (int k=0; k<Th.nv; k++) {
          if ( PMMG_Set_tensorMet(mesh, metric[6*k+perm[0]], metric[6*k+perm[1]], metric[6*k+perm[2]],
                                  metric[6*k+perm[3]], metric[6*k+perm[4]], metric[6*k+perm[5]], k+1) != 1 ) {
            printf("Unable to set metric.\n");
            exit(EXIT_FAILURE);
          }
        }
      }
    }
  KN< long > *prequiredTriangle = nullptr;
  KNM< double > *plocalParameter = nullptr;
  if (nargs[32]) {
    prequiredTriangle = GetAny< KN< long > * >((*nargs[32])(stack));
  }
  if (nargs[33]) {
    plocalParameter = GetAny< KNM< double > * >((*nargs[33])(stack));
  }
    // the required faces: the labels of requiredTriangle= and, with periodic=, the periodic labels (frozen here,
    // remeshed afterwards by the periodic passes, as in mmg3d(..., periodic=))
    std::vector< long > reqTriLabs;
    if (prequiredTriangle) for (int i = 0; i < prequiredTriangle->N( ); ++i) reqTriLabs.push_back((*prequiredTriangle)[i]);
    if (nargs[36]) { KN< long > *pp = GetAny< KN< long > * >((*nargs[36])(stack)); for (int i = 0; i < pp->N( ); ++i) reqTriLabs.push_back((*pp)[i]); }
    if (reqTriLabs.size( ) > 0) {
      // a sorted copy (the arrays of the user are not reordered)
      KN< long > requiredTriangle((long)reqTriLabs.size( ));
      for (long i = 0; i < (long)reqTriLabs.size( ); ++i) requiredTriangle[i] = reqTriLabs[i];
      std::sort(requiredTriangle + 0, requiredTriangle + requiredTriangle.N());
      int nt;
      if ( PMMG_Get_meshSize(mesh,NULL,NULL,NULL,&nt,NULL,NULL) !=1 ) {
        exit(EXIT_FAILURE);
      }
      for (int k=1; k<=nt; k++) {
        int ref, dummy;
        if ( PMMG_Get_triangle(mesh,&dummy,&dummy,&dummy,
                    &ref,NULL) != 1 ) {
          exit(EXIT_FAILURE);
        }
        if (std::binary_search(requiredTriangle + 0, requiredTriangle + requiredTriangle.N(), ref)) {
          if ( PMMG_Set_requiredTriangle(mesh,k) != 1 ) {
            exit(EXIT_FAILURE);
          }
        }
      }
    }
    if (plocalParameter && plocalParameter->M( ) > 0) {
      const KNM< double > &localParameter = *plocalParameter;
      ffassert(localParameter.N() == 4);
      if ( PMMG_Set_iparameter(mesh,/*sol,*/PMMG_IPARAM_numberOfLocalParam,localParameter.M()) != 1 ) {
        exit(EXIT_FAILURE);
      }
      for(int j = 0; j < localParameter.M(); ++j) {
        if ( PMMG_Set_localParameter(mesh,/*sol,*/MMG5_Triangle,localParameter(0,j),localParameter(1,j),localParameter(2,j),localParameter(3,j)) != 1 ) {
          exit(EXIT_FAILURE);
        }
      }
    }
  }

  long iso=0L;

  int i=2;
  if (!verbosity) {
    PMMG_Set_iparameter(mesh,PMMG_IPARAM_verbose,       -1);
    PMMG_Set_iparameter(mesh,PMMG_IPARAM_mmgVerbose,    -1);
  }
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_verbose,       arg(i,stack,0L));    i++;   /*!< [-10..10], Tune level of verbosity */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_mmgVerbose,    arg(i,stack,0L));    i++;   /*!< [-10..10], Tune level of verbosity of Mmg */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_mem,           arg(i,stack,0L));    i++;   /*!< [n/-1], Set memory size to n Mbytes or keep the default value */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_debug,         arg(i,stack,false)); i++;   /*!< [1/0], Turn on/off debug mode */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_mmgDebug,      arg(i,stack,false)); i++;   /*!< [1/0], Turn on/off debug mode */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_angle,         arg(i,stack,false)); i++;   /*!< [1/0], Turn on/off angle detection */
  if (nargs[i]) {iso = arg(i,stack,false); PMMG_Set_iparameter(mesh,PMMG_IPARAM_iso,iso);} i++; /*!< [1/0], Level-set meshing */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_lag,           arg(i,stack,0L));    i++;   /*!< [-1/0/1/2], Lagrangian option */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_opnbdy,        arg(i,stack,false)); i++;   /*!< [0/1], Enable preservation of open boundaries */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_optim,         arg(i,stack,false)); i++;   /*!< [1/0], Optimize mesh keeping its initial edge sizes */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_optimLES,      arg(i,stack,false)); i++;   /*!< [1/0], Strong mesh optimization for Les computations */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_noinsert,      arg(i,stack,false)); i++;   /*!< [1/0], Avoid/allow point insertion */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_noswap,        arg(i,stack,false)); i++;   /*!< [1/0], Avoid/allow edge or face flipping */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_nomove,        arg(i,stack,false)); i++;   /*!< [1/0], Avoid/allow point relocation */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_nosurf,        arg(i,stack,false)); i++;   /*!< [1/0], Avoid/allow surface modifications */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_anisosize,     arg(i,stack,false)); i++;   /*!< [1/0], Turn on/off anisotropic metric creation when no metric is provided */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_octree,        arg(i,stack,0L));    i++;   /*!< [n], Specify the max number of points per octree cell (DELAUNAY) */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_meshSize,      arg(i,stack,0L));    i++;   /*!< [n], Target mesh size of Mmg (advanced use) */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_metisRatio,    arg(i,stack,0L));    i++;   /*!< [n], wanted ratio # mesh / # metis super nodes (advanced use) */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_ifcLayers,     arg(i,stack,0L));    i++;   /*!< [n], Number of layers of interface displacement */
  if (nargs[i]) PMMG_Set_dparameter(mesh,PMMG_DPARAM_groupsRatio,   arg(i,stack,0.));    i++;   /*!< [val], Allowed imbalance between current and desired groups size */
  if (nargs[i]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_niter,         arg(i,stack,0L));    i++;   /*!< [n], Set the number of remeshing iterations */
  if (nargs[i]) PMMG_Set_dparameter(mesh,PMMG_DPARAM_angleDetection,arg(i,stack,0.));    i++;   /*!< [val], Value for angle detection */
  if (nargs[i]) PMMG_Set_dparameter(mesh,PMMG_DPARAM_hmin,          arg(i,stack,0.));    i++;   /*!< [val], Minimal mesh size */
  if (nargs[i]) PMMG_Set_dparameter(mesh,PMMG_DPARAM_hmax,          arg(i,stack,0.));    i++;   /*!< [val], Maximal mesh size */
  if (nargs[i]) PMMG_Set_dparameter(mesh,PMMG_DPARAM_hsiz,          arg(i,stack,0.));    i++;   /*!< [val], Constant mesh size */
  if (nargs[i]) PMMG_Set_dparameter(mesh,PMMG_DPARAM_hausd,         arg(i,stack,0.));    i++;   /*!< [val], Control global Hausdorff distance (on all the boundary surfaces of the mesh) */
  if (nargs[i]) PMMG_Set_dparameter(mesh,PMMG_DPARAM_hgrad,         arg(i,stack,0.));    i++;   /*!< [val], Control gradation */
  if (nargs[i]) PMMG_Set_dparameter(mesh,PMMG_DPARAM_hgradreq,      arg(i,stack,0.));    i++;   /*!< [val], Control gradation from required entities */
  if (nargs[i]) PMMG_Set_dparameter(mesh,PMMG_DPARAM_ls,            arg(i,stack,0.));    i++;   /*!< [val], Value of level-set */
  if (nargs[38]) PMMG_Set_iparameter(mesh,PMMG_IPARAM_nobalancing, arg(38,stack,false));       /*!< [1/0], Deactivate load balancing of the output mesh */

  if(communicators != NULL) {
    /* Set API mode */
    if( !PMMG_Set_iparameter( mesh, PMMG_IPARAM_APImode, PMMG_APIDISTRIB_nodes ) ) {
      exit(EXIT_FAILURE);
    }

    /* Set the number of interfaces */
    if( !PMMG_Set_numberOfNodeCommunicators(mesh, communicators->operator[](0).N()) ) {
      exit(EXIT_FAILURE);
    }

    /* Loop on each interface (proc pair) seen by the current rank) */
    for(int icomm=0; icomm<communicators->operator[](0).N(); icomm++ ) {

      /* Set nb. of entities on interface and rank of the outward proc */
      if( !PMMG_Set_ithNodeCommunicatorSize(mesh, icomm,
                                            communicators->operator[](0)[icomm],
                                            communicators->operator[](1 + 2 * icomm).N()) ) {
        exit(EXIT_FAILURE);
      }

      /* Set local and global index for each entity on the interface */
      KN<int> local = communicators->operator[](1 + 2 * icomm);
      KN<int> global = communicators->operator[](2 + 2 * icomm);
      if( !PMMG_Set_ithNodeCommunicator_nodes(mesh, icomm,
                                              local.operator int*(),
                                              global.operator int*(), 1) ) {
        exit(EXIT_FAILURE);
      }
    }
  }

  if(myrank == root || communicators != NULL) {
    if (pmetric && pmetric->N( ) > 0) {
      if (iso) {
        MMG5_pSol tmp = mesh->listgrp[0].ls;
        mesh->listgrp[0].ls  = mesh->listgrp[0].met;
        mesh->listgrp[0].met = tmp;
      }
    }
  }

  int ier = communicators == NULL
    ? (iso ? PMMG_parmmg_centralized(mesh) : PMMG_parmmglib_centralized(mesh))
    : (iso ? PMMG_parmmg_distributed(mesh) : PMMG_parmmglib_distributed(mesh));
  if( ier == PMMG_STRONGFAILURE ) exit(EXIT_FAILURE);
  // periodic= (distributed mode): the cells near the periodic boundaries moved to process 0 (after the remeshing)
  KN< long > *pperiodic = nargs[36] ? GetAny< KN< long > * >((*nargs[36])(stack)) : nullptr;
  long periodicLayers = arg(37, stack, 2L);
  int commSize = 1;
  MPI_Comm_size(comm, &commSize);
  const bool movePeriodic = communicators != NULL && pperiodic && pperiodic->N( ) > 0 && commSize > 1;
  // the sizes wanted at the vertices of the periodic sides (the metric given, isotropic): ParMmg keeps these sides
  // (required) and the periodic pass would take the length of their old edges as the size; x, y, z, size of these
  // vertices, gathered on process 0 in distributed mode (the process of the periodic pass)
  std::vector< double > sideXM;
  if (pperiodic && pperiodic->N( ) >= 2 && pperiodic->N( ) % 2 == 0) {
    std::vector< double > loc;
    if (pmetric && pmetric->N( ) == Th.nv)
      for (int i = 0; i < Th.nbe; ++i) {
        long lab = Th.be(i).lab;
        bool isp = false;
        for (int q = 0; q < pperiodic->N( ); ++q) isp = isp || (*pperiodic)[q] == lab;
        if (!isp) continue;
        for (int j = 0; j < 3; ++j) {
          int v = Th(Th.be(i)[j]);
          loc.push_back(Th(v).x); loc.push_back(Th(v).y); loc.push_back(Th(v).z); loc.push_back((*pmetric)[v]);
        }
      }
    if (communicators != NULL && commSize > 1) {
      int rk = 0, n = loc.size( );
      MPI_Comm_rank(comm, &rk);
      std::vector< int > cnt(commSize, 0), dsp(commSize + 1, 0);
      MPI_Gather(&n, 1, MPI_INT, cnt.data( ), 1, MPI_INT, 0, comm);
      if (rk == 0) { for (int r = 0; r < commSize; ++r) dsp[r + 1] = dsp[r] + cnt[r]; sideXM.resize(std::max(dsp[commSize], 1)); }
      MPI_Gatherv(loc.data( ), n, MPI_DOUBLE, sideXM.data( ), cnt.data( ), dsp.data( ), MPI_DOUBLE, 0, comm);
      if (rk == 0) sideXM.resize(dsp[commSize]);
    }
    else sideXM.swap(loc);
  }
  KN< long > *pneighbors = nullptr;
  if (nargs[35]) {
    pneighbors = GetAny< KN< long > * >((*nargs[35])(stack));
    int icomm,i;
    int n_node_comm_out;
    int nitem_node_comm_out;
    int color_node_out;

    /* Get number of node interfaces */
    ier = PMMG_Get_numberOfNodeCommunicators(mesh,&n_node_comm_out);
    pneighbors->resize(n_node_comm_out);

    /* Get outward proc rank and number of nodes on each interface */
    for( icomm = 0; icomm < n_node_comm_out; icomm++ ) {
      ier = PMMG_Get_ithNodeCommunicatorSize(mesh, icomm,
                                             &color_node_out,
                                             &nitem_node_comm_out);
      pneighbors->operator[](icomm) = color_node_out;
    }
  }
  Mesh3 *Th_T = nullptr;

  PMMG_pParMesh_to_ffmesh(mesh, Th_T, communicators != NULL);
  if (movePeriodic) {// the cells near the periodic boundaries sent to process 0
    ParMmgPeriodic::Arrays A;
    ParMmgPeriodic::FromMesh3(*Th_T, A);
    std::vector< long > labs(pperiodic->N( ));
    for (int i = 0; i < pperiodic->N( ); ++i) labs[i] = (*pperiodic)[i];
    ParMmgPeriodic::MoveToRoot(A, labs, periodicLayers, comm);
    delete Th_T;
    Th_T = ParMmgPeriodic::ToMesh3(A);
  }

  PMMG_Free_all(PMMG_ARG_start,
              PMMG_ARG_ppParMesh, &mesh,
              PMMG_ARG_end);
  // periodic=[A1, B1, A2, B2, ...] (pairs of labels): the periodic sides remeshed too, on the process which has the
  // cells near them (distributed: process 0 after MoveToRoot; centralized: the root, before the broadcast), as
  // mmg3d(..., periodic=): for each pair the band around its 2 sides unfolded, remeshed by mmg3d with the side A as an
  // interior surface, folded back (the 2 sides discretized in the same way); the size at a vertex: the mean length of
  // its edges (the resolution of the adapted mesh); the interfaces between the processes (-111111) required
  if (pperiodic && pperiodic->N( ) >= 2 && pperiodic->N( ) % 2 == 0) {
    const bool owner = communicators == NULL ? myrank == root : (commSize == 1 || myrank == 0);
    if (owner && Th_T) {
      using namespace Mmg3S;
      std::vector< long > plabs;
      for (int i = 0; i < pperiodic->N( ); ++i) plabs.push_back((*pperiodic)[i]);
      const Mesh3 &M = *Th_T;
      KN< double > sz(M.nv);
      KN< int > ne(M.nv);
      sz = 0.; ne = 0;
      for (int k = 0; k < M.nt; ++k)
        for (int a = 0; a < 4; ++a)
          for (int b = a + 1; b < 4; ++b) {
            int i = M(k, a), j = M(k, b);
            double l = R3(M(i), M(j)).norme( );
            sz[i] += l; sz[j] += l; ne[i]++; ne[j]++;
          }
      for (int i = 0; i < M.nv; ++i) if (ne[i]) sz[i] /= ne[i];
      VPiece P;
      FromMesh3(M, sz, P);
      long labi = 0;
      for (int i = 0; i < (int)P.blab.size( ); ++i) labi = std::max(labi, (long)P.blab[i]);
      std::vector< long > reqlabs;
      if (nargs[32]) { KN< long > *rt = GetAny< KN< long > * >((*nargs[32])(stack)); for (int i = 0; i < rt->N( ); ++i) { reqlabs.push_back((*rt)[i]); labi = std::max(labi, (long)(*rt)[i]); } }
      labi++;
      reqlabs.push_back(labi);
      reqlabs.push_back(fake);// the interfaces between the processes
      for (long l : plabs) if (std::find(reqlabs.begin( ), reqlabs.end( ), l) == reqlabs.end( )) reqlabs.push_back(l);
      double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
      for (const XYZ &X : P.xyz) for (int d = 0; d < 3; ++d) { lo[d] = std::min(lo[d], X[d]); hi[d] = std::max(hi[d], X[d]); }
      const double ext = std::max(hi[0] - lo[0], std::max(hi[1] - lo[1], hi[2] - lo[2])), tol = 1e-9*std::max(ext, 1e-300);
      {// the sizes wanted at the vertices of the periodic sides given back (the same vertices: the sides were required)
        PointGrid Gs(tol);
        std::vector< double > ms;
        for (size_t q = 0; q + 3 < sideXM.size( ); q += 4) {
          XYZ X = {sideXM[q], sideXM[q + 1], sideXM[q + 2]};
          if (Gs.Find(X) < 0) { Gs.Add(X); ms.push_back(sideXM[q + 3]); }
        }
        RestoreSideSizes3(P, plabs, Gs, ms);
      }
      RemeshParams3 prm = {arg(25, stack, 0.), arg(26, stack, 0.), arg(28, stack, 0.), arg(29, stack, 0.), -1L, false};
      int nok = 0, nfall = 0;
      PeriodicPasses3(P, plabs, 2L, (int)labi, reqlabs, prm, tol, nok, nfall);
      delete Th_T;
      Th_T = ToMesh3(P, (int)labi);
    }
  }
  if(communicators == NULL) {
    Serialize *buf = nullptr;
    long nbsize = 0;
    if (myrank == root) {
      buf = new Serialize((*Th_T).serialize());
      nbsize = buf->size();
    }

    MPI_Bcast(reinterpret_cast<void*>(&nbsize), 1, MPI_LONG, root, comm);
    if (myrank != root)
      buf = new Serialize(nbsize, Fem2D::GenericMesh_magicmesh);
    MPI_Bcast(reinterpret_cast<void*>((char *)(*buf)), nbsize, MPI_BYTE, root, comm);
    if (myrank != root)
      Th_T = new Fem2D::Mesh3(*buf);
    delete buf;
  }

  delete pOwned;// owned=: the owned part given to ParMmg
  Th_T->BuildGTree();

  Add2StackOfPtr2FreeRC(stack, Th_T);
  return Th_T;
}

// ============================================================================================================
// parmmgs(Th, u [, v, ...], ...): parallel adaptation of a DISTRIBUTED surface mesh (meshS) by mmgs (ParMmg treats
// only tetrahedral meshes); the same principle as the distributed mode of adaptmeshddm (adaptmesh_ddm.cpp)
//   Th: the local mesh of each process WITHOUT overlap, the interfaces between the processes: boundary edges of
//     label -111111 (trunc(Th, Dunity > 0.5, label = -111111)); or, with owned= (the P0 or P1 partition of unity
//     A.D, as adaptmeshddm), the local mesh WITH overlap: the owned part taken by the plugin (OwnedPart), the metric computed
//     on the whole local mesh; u, v, ...: functions or expressions on Th
//   the metric: as mmgs(Th, u, ...) (mshmetS.hpp, the hessian in the tangent planes, isotropic), the error relative to
//     the global scale of each solution, the same size at an interface vertex on all its processes (the smallest)
//   pass 1: each process remeshes its part by mmgs, the interface edges required (frozen), the metric interpolated
//     by mmgs at the new vertices
//   rebalancing: distributed recursive bisection of the barycentres (3d), the triangles sent (MPI_Alltoallv), glued by
//     the coordinates of their vertices
//   output: the adapted local mesh without overlap, the interfaces of label -111111, for DmeshReconstruct
// ============================================================================================================
namespace ParMmgS {
using namespace MmgsS;// the pieces, mmgs on a piece, the periodic pass (mmgsS.hpp)
// the global extent of the vertices (tolerance of the gluing, default hmax)
static double Extent(const SPiece &P, MPI_Comm comm) {
  double b[6] = {1e300, 1e300, 1e300, 1e300, 1e300, 1e300}, g[6];
  for (const XYZ &X : P.xyz) for (int d = 0; d < 3; ++d) { b[d] = std::min(b[d], X[d]); b[3 + d] = std::min(b[3 + d], -X[d]); }
  MPI_Allreduce(b, g, 6, MPI_DOUBLE, MPI_MIN, comm);
  double e = 0;
  for (int d = 0; d < 3; ++d) e = std::max(e, -g[3 + d] - g[d]);
  return e > 0 ? e : 1.;
}
// all the processes: a vector of doubles of each process, concatenated
static void AllGatherD(MPI_Comm comm, const std::vector< double > &loc, std::vector< double > &all) {
  int size;
  MPI_Comm_size(comm, &size);
  int n = loc.size( );
  std::vector< int > cnt(size), dsp(size + 1, 0);
  MPI_Allgather(&n, 1, MPI_INT, cnt.data( ), 1, MPI_INT, comm);
  for (int r = 0; r < size; ++r) dsp[r + 1] = dsp[r] + cnt[r];
  all.resize(dsp[size]);
  MPI_Allgatherv(loc.data( ), n, MPI_DOUBLE, all.data( ), cnt.data( ), dsp.data( ), MPI_DOUBLE, comm);
}
// the size at the vertices on an interface edge: the smallest on all the processes (vertices by their coordinates)
static void SyncInterfaceSizes(SPiece &P, int labi, MPI_Comm comm, double tol) {
  std::vector< char > on(P.nv( ), 0);
  for (int i = 0; i < (int)P.blab.size( ); ++i) if (P.blab[i] == labi) on[P.bed[2*i]] = on[P.bed[2*i + 1]] = 1;
  std::vector< double > loc, all;
  for (int i = 0; i < P.nv( ); ++i)
    if (on[i]) { loc.push_back(P.xyz[i][0]); loc.push_back(P.xyz[i][1]); loc.push_back(P.xyz[i][2]); loc.push_back(P.met[i]); }
  AllGatherD(comm, loc, all);
  PointGrid G(tol);
  std::vector< double > m;
  for (size_t q = 0; q + 3 < all.size( ); q += 4) {
    XYZ X = {all[q], all[q + 1], all[q + 2]};
    int g = G.Find(X);
    if (g < 0) { G.Add(X); m.push_back(all[q + 3]); }
    else m[g] = std::min(m[g], all[q + 3]);
  }
  for (int i = 0; i < P.nv( ); ++i) if (on[i]) { int g = G.Find(P.xyz[i]); if (g >= 0) P.met[i] = m[g]; }
}
// distributed recursive bisection of the barycentres in 3d: tgt = the process of each triangle (the medians found by
// bisection on the counts, MPI_Allreduce, without gathering the triangles); fixed0 (periodic=): these triangles go to
// process 0, the others are cut between the processes 1 to size - 1
static void DistributedRCB3(const SPiece &P, MPI_Comm comm, int size, std::vector< int > &tgt, const std::vector< char > *fixed0 = 0) {
  int nt = P.nt( );
  std::vector< double > g(3*nt);
  for (int k = 0; k < nt; ++k)
    for (int c = 0; c < 3; ++c) g[3*k + c] = (P.xyz[P.tri[3*k]][c] + P.xyz[P.tri[3*k + 1]][c] + P.xyz[P.tri[3*k + 2]][c])/3;
  const int p0 = (fixed0 && size > 1) ? 1 : 0;
  std::vector< int > lo(nt, p0), np(nt, size - p0);
  if (p0) for (int k = 0; k < nt; ++k) if ((*fixed0)[k]) { lo[k] = 0; np[k] = 1; }
  for (int level = 0; (1 << level) < size - p0; ++level) {
    std::vector< double > bmin(3*size, 1e300), bmax(3*size, -1e300), gmin(3*size), gmax(3*size);
    std::vector< long > n(size, 0), gn(size);
    for (int k = 0; k < nt; ++k)
      if (np[k] > 1) {
        n[lo[k]]++;
        for (int c = 0; c < 3; ++c) {
          bmin[3*lo[k] + c] = std::min(bmin[3*lo[k] + c], g[3*k + c]);
          bmax[3*lo[k] + c] = std::max(bmax[3*lo[k] + c], g[3*k + c]);
        }
      }
    MPI_Allreduce(bmin.data( ), gmin.data( ), 3*size, MPI_DOUBLE, MPI_MIN, comm);
    MPI_Allreduce(bmax.data( ), gmax.data( ), 3*size, MPI_DOUBLE, MPI_MAX, comm);
    MPI_Allreduce(n.data( ), gn.data( ), size, MPI_LONG, MPI_SUM, comm);
    std::vector< int > axis(size, 0), gnp(size, 0);
    for (int k = 0; k < nt; ++k) gnp[lo[k]] = np[k];
    { std::vector< int > t(gnp); MPI_Allreduce(t.data( ), gnp.data( ), size, MPI_INT, MPI_MAX, comm); }
    std::vector< double > a(size), b(size), cut(size);
    std::vector< long > want(size, 0);
    for (int r = 0; r < size; ++r)
      if (gn[r] > 0 && gnp[r] > 1) {
        int ax = 0;
        for (int c = 1; c < 3; ++c) if (gmax[3*r + c] - gmin[3*r + c] > gmax[3*r + ax] - gmin[3*r + ax]) ax = c;
        axis[r] = ax; a[r] = gmin[3*r + ax]; b[r] = gmax[3*r + ax];
        want[r] = (long)((double)gn[r]*(gnp[r]/2)/gnp[r]);
      }
    for (int it = 0; it < 60; ++it) {
      for (int r = 0; r < size; ++r) cut[r] = 0.5*(a[r] + b[r]);
      std::vector< long > c(size, 0), gc(size);
      for (int k = 0; k < nt; ++k) if (np[k] > 1 && g[3*k + axis[lo[k]]] < cut[lo[k]]) c[lo[k]]++;
      MPI_Allreduce(c.data( ), gc.data( ), size, MPI_LONG, MPI_SUM, comm);
      for (int r = 0; r < size; ++r) { if (gc[r] < want[r]) a[r] = cut[r]; else b[r] = cut[r]; }
    }
    for (int k = 0; k < nt; ++k)
      if (np[k] > 1) {
        int h = np[k]/2;
        if (g[3*k + axis[lo[k]]] < b[lo[k]]) np[k] = h; else { lo[k] += h; np[k] -= h; }
      }
  }
  tgt = lo;
}
// the triangles of P sent to tgt (>= 0), F = the remaining triangles (tgt < 0), B = the received triangles glued by the
// coordinates of their vertices; per triangle: 3 vertices (x, y, z, size, label), its label, the labels of its 3 edges
// (INT_MIN: no edge of the user)
static void MigrateS(const SPiece &P, const std::vector< int > &tgt, MPI_Comm comm, double tol, SPiece &F, SPiece &B) {
  int size;
  MPI_Comm_size(comm, &size);
  std::map< EKey, int > ulab;
  for (int i = 0; i < (int)P.blab.size( ); ++i) ulab[Ek(P.bed[2*i], P.bed[2*i + 1])] = P.blab[i];
  std::vector< std::vector< double > > sd(size);
  std::vector< std::vector< int > > si(size);
  for (int k = 0; k < P.nt( ); ++k) {
    int t = tgt[k];
    if (t < 0) continue;
    for (int j = 0; j < 3; ++j) {
      int v = P.tri[3*k + j];
      for (int c = 0; c < 3; ++c) sd[t].push_back(P.xyz[v][c]);
      sd[t].push_back(P.met[v]);
      si[t].push_back(P.vlab[v]);
    }
    si[t].push_back(P.tlab[k]);
    for (int e = 0; e < 3; ++e) {
      auto u = ulab.find(Ek(P.tri[3*k + (e + 1)%3], P.tri[3*k + (e + 2)%3]));
      si[t].push_back(u == ulab.end( ) ? INT_MIN : u->second);
    }
  }
  std::vector< int > scd(size), sci(size), rcd(size), rci(size), sdd(size + 1, 0), sdi(size + 1, 0), rdd(size + 1, 0), rdi(size + 1, 0);
  std::vector< double > bd;
  std::vector< int > bi;
  for (int r = 0; r < size; ++r) {
    scd[r] = sd[r].size( ); sci[r] = si[r].size( );
    bd.insert(bd.end( ), sd[r].begin( ), sd[r].end( )); bi.insert(bi.end( ), si[r].begin( ), si[r].end( ));
    sdd[r + 1] = sdd[r] + scd[r]; sdi[r + 1] = sdi[r] + sci[r];
  }
  MPI_Alltoall(scd.data( ), 1, MPI_INT, rcd.data( ), 1, MPI_INT, comm);
  MPI_Alltoall(sci.data( ), 1, MPI_INT, rci.data( ), 1, MPI_INT, comm);
  for (int r = 0; r < size; ++r) { rdd[r + 1] = rdd[r] + rcd[r]; rdi[r + 1] = rdi[r] + rci[r]; }
  std::vector< double > rd(rdd[size]);
  std::vector< int > ri(rdi[size]);
  MPI_Alltoallv(bd.data( ), scd.data( ), sdd.data( ), MPI_DOUBLE, rd.data( ), rcd.data( ), rdd.data( ), MPI_DOUBLE, comm);
  MPI_Alltoallv(bi.data( ), sci.data( ), sdi.data( ), MPI_INT, ri.data( ), rci.data( ), rdi.data( ), MPI_INT, comm);
  // the remaining part
  F = SPiece( );
  std::vector< int > fn(P.nv( ), -1);
  std::set< EKey > fe;
  for (int k = 0; k < P.nt( ); ++k)
    if (tgt[k] < 0) {
      for (int j = 0; j < 3; ++j) {
        int v = P.tri[3*k + j];
        if (fn[v] < 0) fn[v] = F.addv(P.xyz[v], P.vlab[v], P.met[v]);
        F.tri.push_back(fn[v]);
      }
      F.tlab.push_back(P.tlab[k]);
      for (int e = 0; e < 3; ++e) fe.insert(Ek(P.tri[3*k + (e + 1)%3], P.tri[3*k + (e + 2)%3]));
    }
  for (int i = 0; i < (int)P.blab.size( ); ++i)
    if (fe.count(Ek(P.bed[2*i], P.bed[2*i + 1]))) { F.bed.push_back(fn[P.bed[2*i]]); F.bed.push_back(fn[P.bed[2*i + 1]]); F.blab.push_back(P.blab[i]); }
  // the received part
  B = SPiece( );
  PointGrid G(tol);
  std::map< EKey, int > elab;
  int ntr = ri.size( )/7;
  for (int q = 0; q < ntr; ++q) {
    const double *d = &rd[12*q];
    const int *it = &ri[7*q];
    int vv[3];
    for (int j = 0; j < 3; ++j) {
      XYZ X = {d[4*j], d[4*j + 1], d[4*j + 2]};
      int g = G.Find(X);
      if (g < 0) { G.Add(X); g = B.addv(X, it[j], d[4*j + 3]); }
      vv[j] = g;
    }
    for (int j = 0; j < 3; ++j) B.tri.push_back(vv[j]);
    B.tlab.push_back(it[3]);
    for (int e = 0; e < 3; ++e)
      if (it[4 + e] != INT_MIN) elab[Ek(vv[(e + 1)%3], vv[(e + 2)%3])] = it[4 + e];
  }
  for (auto &e : elab) { B.bed.push_back(e.first.first); B.bed.push_back(e.first.second); B.blab.push_back(e.second); }
}
// ---- step 2: the bands around the frozen edges, sent and remeshed (passes 2 and 3, as adaptmeshddm)
// the vertices of P marked in vm, on all the processes: a vertex with the same coordinates as a marked vertex of an
// other process is marked
static void ShareMarks(const SPiece &P, std::vector< char > &vm, MPI_Comm comm, double tol) {
  int size;
  MPI_Comm_size(comm, &size);
  if (size <= 1) return;
  std::vector< double > loc, all;
  for (int i = 0; i < P.nv( ); ++i) if (vm[i]) for (int c = 0; c < 3; ++c) loc.push_back(P.xyz[i][c]);
  AllGatherD(comm, loc, all);
  PointGrid G(tol);
  for (size_t q = 0; q + 2 < all.size( ); q += 3) G.Add({all[q], all[q + 1], all[q + 2]});
  for (int i = 0; i < P.nv( ); ++i) if (!vm[i] && G.Find(P.xyz[i]) >= 0) vm[i] = 1;
}
// the band of nlayer layers of triangles (through the vertices) around the marked vertices vm (the same band as on the
// global mesh: the active vertices shared between the processes after each layer)
static void BandS(const SPiece &P, std::vector< char > vm, long nlayer, std::vector< char > &act, MPI_Comm comm, double tol) {
  int nt = P.nt( );
  act.assign(nt, 0);
  ShareMarks(P, vm, comm, tol);
  for (long l = 0; l <= nlayer; ++l) {
    for (int k = 0; k < nt; ++k) if (vm[P.tri[3*k]] || vm[P.tri[3*k + 1]] || vm[P.tri[3*k + 2]]) act[k] = 1;
    for (int k = 0; k < nt; ++k) if (act[k]) vm[P.tri[3*k]] = vm[P.tri[3*k + 1]] = vm[P.tri[3*k + 2]] = 1;
    if (l < nlayer) ShareMarks(P, vm, comm, tol);
  }
}
// sequential recursive bisection of n points (3 coordinates) into np parts p0, ..., p0 + np - 1
static void RCB3(const std::vector< double > &X, int *idx, int n, int np, int p0, std::vector< int > &part) {
  if (np <= 1 || n <= 1) { for (int i = 0; i < n; ++i) part[idx[i]] = p0; return; }
  double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
  for (int i = 0; i < n; ++i) for (int c = 0; c < 3; ++c) { lo[c] = std::min(lo[c], X[3*idx[i] + c]); hi[c] = std::max(hi[c], X[3*idx[i] + c]); }
  int ax = 0;
  for (int c = 1; c < 3; ++c) if (hi[c] - lo[c] > hi[ax] - lo[ax]) ax = c;
  int h = np/2, m = (int)((long)n*h/np);
  std::nth_element(idx, idx + m, idx + n, [&](int a, int b) { return X[3*a + ax] < X[3*b + ax]; });
  RCB3(X, idx, m, h, p0, part);
  RCB3(X, idx + m, n - m, np - h, p0 + h, part);
}
// the band cut into size parts: recursive bisection of its barycentres (all the processes), in a frame rotated by pi/4
// around z then around x (the cuts do not fall on the frozen edges)
static void BandRCB(const SPiece &P, const std::vector< char > &act, MPI_Comm comm, std::vector< int > &tgt) {
  int rank, size;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  const double c = std::cos(M_PI/4), s = std::sin(M_PI/4);
  std::vector< double > loc, all;
  for (int k = 0; k < P.nt( ); ++k)
    if (act[k]) {
      double g[3] = {0, 0, 0};
      for (int j = 0; j < 3; ++j) for (int d = 0; d < 3; ++d) g[d] += P.xyz[P.tri[3*k + j]][d]/3;
      double x1 = c*g[0] - s*g[1], y1 = s*g[0] + c*g[1], z1 = g[2];// around z
      loc.push_back(x1); loc.push_back(c*y1 - s*z1); loc.push_back(s*y1 + c*z1);// around x
    }
  int n = loc.size( )/3;
  std::vector< int > cnt(size), dsp(size + 1, 0);
  MPI_Allgather(&n, 1, MPI_INT, cnt.data( ), 1, MPI_INT, comm);
  for (int r = 0; r < size; ++r) dsp[r + 1] = dsp[r] + cnt[r];
  AllGatherD(comm, loc, all);
  int N = all.size( )/3;
  std::vector< int > idx(N), part(N);
  for (int i = 0; i < N; ++i) idx[i] = i;
  RCB3(all, idx.data( ), N, size, 0, part);
  tgt.assign(P.nt( ), -1);
  for (int k = 0, q = dsp[rank]; k < P.nt( ); ++k) if (act[k]) tgt[k] = part[q++];
}
// the connected components (through the vertices) of the band, joined between the processes by their common
// boundary vertices, each given entirely to one process (the largest first, to the least loaded)
static void BandComponents(const SPiece &P, const std::vector< char > &act, MPI_Comm comm, double tol, std::vector< int > &tgt) {
  int rank, size;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  int nt = P.nt( );
  std::vector< std::vector< int > > vt(P.nv( ));
  for (int k = 0; k < nt; ++k) if (act[k]) for (int j = 0; j < 3; ++j) vt[P.tri[3*k + j]].push_back(k);
  std::vector< int > comp(nt, -1);
  std::vector< long > csize;
  int nc = 0;
  for (int k0 = 0; k0 < nt; ++k0)
    if (act[k0] && comp[k0] < 0) {
      std::vector< int > st(1, k0);
      comp[k0] = nc;
      long n = 0;
      while (!st.empty( )) {
        int k = st.back( );
        st.pop_back( );
        n++;
        for (int j = 0; j < 3; ++j) for (int kk : vt[P.tri[3*k + j]]) if (comp[kk] < 0) { comp[kk] = nc; st.push_back(kk); }
      }
      csize.push_back(n);
      nc++;
    }
  // the boundary vertices of the piece in a component: shared with the other processes
  std::map< EKey, int > cnt;
  for (int k = 0; k < nt; ++k) for (int e = 0; e < 3; ++e) cnt[Ek(P.tri[3*k + (e + 1)%3], P.tri[3*k + (e + 2)%3])]++;
  std::vector< char > bv(P.nv( ), 0);
  for (auto &e : cnt) if (e.second == 1) bv[e.first.first] = bv[e.first.second] = 1;
  std::vector< int > ncs(size), off(size + 1, 0);
  MPI_Allgather(&nc, 1, MPI_INT, ncs.data( ), 1, MPI_INT, comm);
  for (int r = 0; r < size; ++r) off[r + 1] = off[r] + ncs[r];
  std::vector< double > loc, all;// x, y, z, global component
  for (int v = 0; v < P.nv( ); ++v)
    if (bv[v] && !vt[v].empty( )) { for (int c = 0; c < 3; ++c) loc.push_back(P.xyz[v][c]); loc.push_back(comp[vt[v][0]] + off[rank]); }
  AllGatherD(comm, loc, all);
  std::vector< double > lcs(csize.begin( ), csize.end( )), acs;
  AllGatherD(comm, lcs, acs);
  int NC = off[size];
  std::vector< int > uf(NC);
  for (int i = 0; i < NC; ++i) uf[i] = i;
  std::function< int(int) > root = [&](int i) { return uf[i] == i ? i : uf[i] = root(uf[i]); };
  PointGrid G(tol);
  std::vector< int > pc;
  for (size_t q = 0; q + 3 < all.size( ); q += 4) {
    XYZ X = {all[q], all[q + 1], all[q + 2]};
    int ci = (int)all[q + 3], g = G.Find(X);
    if (g < 0) { G.Add(X); pc.push_back(ci); }
    else { int a = root(pc[g]), b = root(ci); if (a != b) uf[std::max(a, b)] = std::min(a, b); }
  }
  std::vector< double > rs(NC, 0);
  for (int i = 0; i < NC; ++i) rs[root(i)] += acs[i];
  std::vector< int > order;
  for (int i = 0; i < NC; ++i) if (root(i) == i) order.push_back(i);
  std::stable_sort(order.begin( ), order.end( ), [&rs](int a, int b) { return rs[a] > rs[b]; });
  std::vector< double > load(size, 0);
  std::vector< int > assign(NC, 0);
  for (int c : order) { int r = std::min_element(load.begin( ), load.end( )) - load.begin( ); load[r] += rs[c]; assign[c] = r; }
  tgt.assign(nt, -1);
  for (int k = 0; k < nt; ++k) if (act[k]) tgt[k] = assign[root(comp[k] + off[rank])];
}
// owned=: the part of the local mesh (with overlap) owned by this process, as trunc(Th, owned > 0.5, label = -111111):
// the triangles of value > 0.5, the edges of the user on them, the other edges of the boundary of the part (the
// interfaces with the other processes) of label -111111; vmap: the vertex of P -> the vertex of the part (-1: removed)
static void OwnedPart(SPiece &P, const KN< double > &own, std::vector< int > &vmap) {
  SPiece Q;
  vmap.assign(P.nv( ), -1);
  std::map< EKey, int > cnt;// the edges of the owned triangles: the number of their triangles
  for (int k = 0; k < P.nt( ); ++k) {
    if (own[k] <= 0.5) continue;
    int w[3];
    for (int j = 0; j < 3; ++j) {
      int v = P.tri[3*k + j];
      if (vmap[v] < 0) vmap[v] = Q.addv(P.xyz[v], P.vlab[v], P.met[v]);
      w[j] = vmap[v];
      Q.tri.push_back(w[j]);
    }
    Q.tlab.push_back(P.tlab[k]);
    for (int j = 0; j < 3; ++j) cnt[Ek(w[j], w[(j + 1)%3])]++;
  }
  std::set< EKey > kept;
  for (int i = 0; i < (int)P.blab.size( ); ++i) {// the edges of the user (not the old interfaces) on the owned triangles
    if (P.blab[i] == fake) continue;
    int a = vmap[P.bed[2*i]], b = vmap[P.bed[2*i + 1]];
    if (a < 0 || b < 0 || !cnt.count(Ek(a, b)) || !kept.insert(Ek(a, b)).second) continue;
    Q.bed.push_back(a); Q.bed.push_back(b); Q.blab.push_back(P.blab[i]);
  }
  for (const auto &c : cnt)// the boundary of the part: the interfaces
    if (c.second == 1 && !kept.count(c.first)) { Q.bed.push_back(c.first.first); Q.bed.push_back(c.first.second); Q.blab.push_back(fake); }
  P = Q;
}
}// namespace ParMmgS

class parmmgs_Op : public E_F0mps {
 public:
  Expression eTh;
  std::vector< Expression > sol;// the solutions which give the metric (their components)
  std::vector< int > grp;// grp[k]: the solution of the component k (a vector: one solution, as adaptmesh)
  static const int n_name_param = 16;
  static basicAC_F0::name_and_type name_param[];
  Expression nargs[n_name_param];
  double arg(int i, Stack stack, double a) const { return nargs[i] ? GetAny< double >((*nargs[i])(stack)) : a; }
  long arg(int i, Stack stack, long a) const { return nargs[i] ? GetAny< long >((*nargs[i])(stack)) : a; }
  long arg(int i, Stack stack, bool a) const { return nargs[i] ? GetAny< bool >((*nargs[i])(stack)) : a; }
  parmmgs_Op(const basicAC_F0 &args, Expression tth) : eTh(tth) {
    args.SetNameParam(n_name_param, name_param, nargs);
    for (int i = 1; i < args.size( ); i++) {
      if (args[i].left( ) == atype< E_Array >( )) {// [ux, uy, uz]: each component a solution (as adaptmesh)
        const E_Array *a = dynamic_cast< const E_Array * >(args[i].LeftValue( ));
        ffassert(a);
        for (int j = 0; j < a->size( ); j++) { sol.push_back(to< double >((*a)[j])); grp.push_back(i - 1); }
      }
      else { sol.push_back(to< double >(args[i])); grp.push_back(i - 1); }
    }
  }
  AnyType operator( )(Stack stack) const;
};
basicAC_F0::name_and_type parmmgs_Op::name_param[] = {
{"metric"            , &typeid(KN< double > *)},/*!< sizes at the vertices (instead of the solutions) */
{"comm"              , &typeid(pcommworld)},
{"err"               , &typeid(double)},/*!< [val], the error of the metric of the solutions (0.01) */
{"normalization"     , &typeid(bool)},/*!< [1/0], the error relative to the global scale of each solution */
{"hmin"              , &typeid(double)},/*!< [val], Minimal mesh size */
{"hmax"              , &typeid(double)},/*!< [val], Maximal mesh size (default: the diameter of the global mesh) */
{"hausd"             , &typeid(double)},/*!< [val], Hausdorff distance */
{"hgrad"             , &typeid(double)},/*!< [val], Gradation */
{"requiredEdge"      , &typeid(KN<long>*)},/*!< [val], labels of the required edges of the user */
{"verbose"           , &typeid(long)},/*!< [-1..10], verbosity of mmgs */
{"nbpass"            , &typeid(long)},/*!< [n], 1: the interfaces frozen; 3 (default): bands around them remeshed twice */
{"nblayer"           , &typeid(long)},/*!< [n], the number of layers of the bands (4) */
{"periodic"          , &typeid(KN<long>*)},/*!< [val], labels of the periodic boundaries: remeshed in pairs, the cells near them on process 0 */
{"periodicLayers"    , &typeid(long)},/*!< [n], with periodic=: the number of layers of cells kept on process 0 (the overlap, 2) */
{"angle"             , &typeid(bool)},/*!< [0/1], the angle detection (ridges) of mmgs (0: off) */
{"owned"             , &typeid(KN< double > *)}/*!< P0 or P1 on Th (the partition of unity A.D): Th with overlap, the owned part adapted */
};
class parmmgs_ff : public OneOperator {
 public:
  parmmgs_ff( ) : OneOperator(atype< const MeshS* >( ), ArrayOfaType(atype< const MeshS* >( ), true)) {}
  E_F0 *code(const basicAC_F0 &args) const { return new parmmgs_Op(args, t[0]->CastTo(args[0])); }
};
AnyType parmmgs_Op::operator( )(Stack stack) const {
  using namespace ParMmgS;
  MeshS *pTh = GetAny< MeshS * >((*eTh)(stack));
  ffassert(pTh);
  const MeshS &Th = *pTh;
  pcommworld pcomm = nargs[1] ? GetAny< pcommworld >((*nargs[1])(stack)) : nullptr;
  MPI_Comm comm = pcomm ? *(MPI_Comm *)pcomm : MPI_COMM_WORLD;
  int rank, size;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  // the label of the frozen edges (the interfaces in pass 1): the largest label + 1, on all the processes
  long labi = 0;
  for (int i = 0; i < Th.nbe; ++i) labi = std::max(labi, (long)Th.be(i).lab);
  KN< long > req;
  if (nargs[8]) req = *GetAny< KN< long > * >((*nargs[8])(stack));
  for (int i = 0; i < req.N( ); ++i) labi = std::max(labi, req[i]);
  { long g; MPI_Allreduce(&labi, &g, 1, MPI_LONG, MPI_MAX, comm); labi = g + 1; }
  // periodic=: the periodic boundaries required in the passes between the processes (no requiredEdge= needed), then
  // remeshed in pairs by the periodic pass below (the 2 sides discretized in the same way: one the translation of
  // the other), and the cells near them on process 0 at the rebalancing (as macro ThPeriodicity of macro_ddm.idp:
  // the 2 sides of a periodic boundary in the same local mesh, overlap included)
  std::vector< long > plabs;
  if (nargs[12]) { KN< long > *pp = GetAny< KN< long > * >((*nargs[12])(stack)); for (int i = 0; i < pp->N( ); ++i) plabs.push_back((*pp)[i]); }
  const long periodicLayers = std::max(0L, arg(13, stack, 2L));
  std::vector< long > reqlabs(req.N( ) + 1);
  for (int i = 0; i < req.N( ); ++i) reqlabs[i] = req[i];
  reqlabs[req.N( )] = labi;
  for (long l : plabs) if (std::find(reqlabs.begin( ), reqlabs.end( ), l) == reqlabs.end( )) reqlabs.push_back(l);
  // the sizes at the vertices: metric= or the metric of the solutions (as mmgs(Th, u, ...), mshmetS.hpp)
  SPiece P;
  {
    KN< double > zero(Th.nv);
    zero = 0.;
    FromMeshS(Th, zero, P);
  }
  std::vector< int > vmap;// owned=: the vertex of Th -> the vertex of the owned part (-1: not in it)
  if (nargs[15]) {
    const KN< double > &own0 = *GetAny< KN< double > * >((*nargs[15])(stack));
    if (own0.N( ) != Th.nt && own0.N( ) != Th.nv) ExecError("parmmgs: owned= must be P0 or P1 on Th (the partition of unity A.D)");
    KN< double > ownP0;// owned= P1: the owned triangles
    if (own0.N( ) != Th.nt) OwnedFromP1(Th, own0, ownP0, comm, "parmmgs");
    const KN< double > &own = own0.N( ) == Th.nt ? own0 : ownP0;
    OwnedPart(P, own, vmap);
  }
  {// the interfaces (-111111 on the boundary of the part): frozen (labi); the edges -111111 inside the part (left by
    // trunc, change(rmInternalEdges=) is not implemented for a meshS): removed
    std::map< EKey, int > cnt;
    for (int k = 0; k < P.nt( ); ++k) for (int e = 0; e < 3; ++e) cnt[Ek(P.tri[3*k + (e + 1)%3], P.tri[3*k + (e + 2)%3])]++;
    std::vector< int > bed, blab;
    for (int i = 0; i < (int)P.blab.size( ); ++i) {
      int lab = P.blab[i];
      if (lab == fake) { if (cnt[Ek(P.bed[2*i], P.bed[2*i + 1])] != 1) continue; lab = labi; }
      bed.push_back(P.bed[2*i]); bed.push_back(P.bed[2*i + 1]); blab.push_back(lab);
    }
    P.bed = bed; P.blab = blab;
  }
  const double ext = Extent(P, comm), tol = 1e-9*ext;
  const double hmin = arg(4, stack, 0.), hmax = arg(5, stack, ext*std::sqrt(3.));
  KN< double > metsol;
  if (sol.size( )) {
    if (nargs[0]) ExecError("parmmgs: the solutions and metric= can not be given together");
    KN< double > tabsol;
    MshmetSValues(stack, Th, sol, tabsol);
    int nnu = arg(3, stack, true);
    if (nnu == 1) {// the global scale of each solution (a vector: the max of its norm)
      std::vector< double > gmax, gg;
      MshmetGroupMax(tabsol, grp, gmax);
      gg.resize(gmax.size( ));
      MPI_Allreduce(gmax.data( ), gg.data( ), gmax.size( ), MPI_DOUBLE, MPI_MAX, comm);
      MshmetGroupScale(tabsol, grp, gg);
      nnu = 0;
    }
    MshmetSMetric(Th, tabsol, sol.size( ), nnu, true, hmin > 0 ? hmin : 1e-100, hmax, arg(2, stack, 0.01), metsol);
  }
  else if (nargs[0]) {
    metsol = *GetAny< KN< double > * >((*nargs[0])(stack));
    if (metsol.N( ) != Th.nv) ExecError("parmmgs: metric= must be a size per vertex (isotropic)");
  }
  else ExecError("parmmgs: give solutions or metric=");
  if (vmap.size( )) { for (int i = 0; i < Th.nv; ++i) if (vmap[i] >= 0) P.met[vmap[i]] = metsol[i];}
  else for (int i = 0; i < P.nv( ); ++i) P.met[i] = metsol[i];
  SyncInterfaceSizes(P, labi, comm, tol);// the same size at an interface vertex on all its processes
  if (verbosity > 1) cout << "  -- parmmgs rank " << rank << ": metric, " << P.nt( ) << " triangles, " << P.blab.size( ) << " edges" << endl;
  // the sizes wanted at the vertices of the periodic sides: the passes keep these sides (required) and mmgs sets the size
  // at a required vertex from the length of its old edges; x, y, z, size of these vertices on all the processes (the
  // triangles move between the processes), given back before each periodic pass
  PointGrid Gs(tol);
  std::vector< double > ms;
  if (plabs.size( )) {
    std::vector< double > loc, all;
    for (int i = 0; i < (int)P.blab.size( ); ++i) {
      if (std::find(plabs.begin( ), plabs.end( ), (long)P.blab[i]) == plabs.end( )) continue;
      for (int j = 0; j < 2; ++j) { int v = P.bed[2*i + j]; for (int d = 0; d < 3; ++d) loc.push_back(P.xyz[v][d]); loc.push_back(P.met[v]); }
    }
    int n = loc.size( );
    std::vector< int > cnt(size, 0), dsp(size + 1, 0);
    MPI_Allgather(&n, 1, MPI_INT, cnt.data( ), 1, MPI_INT, comm);
    for (int r = 0; r < size; ++r) dsp[r + 1] = dsp[r] + cnt[r];
    all.resize(std::max(dsp[size], 1));
    MPI_Allgatherv(loc.data( ), n, MPI_DOUBLE, all.data( ), cnt.data( ), dsp.data( ), MPI_DOUBLE, comm);
    for (int q = 0; q + 3 < dsp[size]; q += 4) {
      XYZ X = {all[q], all[q + 1], all[q + 2]};
      if (Gs.Find(X) < 0) { Gs.Add(X); ms.push_back(all[q + 3]); }
    }
  }
  RemeshParams prm = {hmin, nargs[5] ? hmax : 0., arg(6, stack, 0.), arg(7, stack, 0.), arg(9, stack, -1L), arg(14, stack, false) != 0};
  // pass 1: each process remeshes its part, the interfaces frozen
  int lerr = 0;
  {
    SPiece Pn;
    int fall = 0;
    if (P.nt( )) { if (RemeshSafe(P, reqlabs, prm, Pn, fall)) P = Pn; else lerr = 1; }
    if (verbosity > 1 && fall) cout << "  -- parmmgs rank " << rank << ": pass 1, " << (fall == 1 ? "remeshed again with nomove" : "the part kept (mmgs result not valid)") << endl;
    int gerr;
    MPI_Allreduce(&lerr, &gerr, 1, MPI_INT, MPI_MAX, comm);
    if (gerr) ExecError("parmmgs: mmgs failed on a process (pass 1)");
    if (verbosity > 1) cout << "  -- parmmgs rank " << rank << ": pass 1, " << P.nt( ) << " triangles" << endl;
  }
  // passes 2, 3, ...: a band of nblayer layers around the boundaries between the processes (the frozen edges), sent and
  // remeshed with its boundary frozen; pass 2: the band cut by bisection (rotated frame), pass 3 and the next ones: its
  // connected components given entirely to one process (no frozen edge left at the crossings of the cuts)
  const long nbpass = std::max(1L, arg(10, stack, 3L)), nblayer = std::max(0L, arg(11, stack, 4L));
  for (int pass = 1; pass < nbpass && size > 1; ++pass) {
    std::vector< char > vm(P.nv( ), 0);
    {// the seeds: the vertices on the boundary edges which are not edges of the user
      std::map< EKey, int > cnt;
      for (int k = 0; k < P.nt( ); ++k) for (int e = 0; e < 3; ++e) cnt[Ek(P.tri[3*k + (e + 1)%3], P.tri[3*k + (e + 2)%3])]++;
      std::set< EKey > user;
      for (int i = 0; i < (int)P.blab.size( ); ++i) if (P.blab[i] != labi) user.insert(Ek(P.bed[2*i], P.bed[2*i + 1]));
      for (auto &c : cnt) if (c.second == 1 && !user.count(c.first)) vm[c.first.first] = vm[c.first.second] = 1;
    }
    std::vector< char > act;
    BandS(P, vm, nblayer, act, comm, tol);
    long nact = 0, gnact;
    for (int k = 0; k < P.nt( ); ++k) nact += act[k];
    MPI_Allreduce(&nact, &gnact, 1, MPI_LONG, MPI_SUM, comm);
    if (!gnact) break;
    std::vector< int > tgt;
    if (pass == 1) BandRCB(P, act, comm, tgt);
    else BandComponents(P, act, comm, tol, tgt);
    SPiece F, B, Bn;
    MigrateS(P, tgt, comm, tol, F, B);
    int lerr2 = 0, gerr2;
    int fall = 0;
    if (B.nt( )) { SPiece Q = PrepareS(B, labi); if (!RemeshSafe(Q, reqlabs, prm, Bn, fall)) lerr2 = 1; }
    if (verbosity > 1 && fall) cout << "  -- parmmgs rank " << rank << ": pass " << pass + 1 << ", " << (fall == 1 ? "remeshed again with nomove" : "the piece kept (mmgs result not valid)") << endl;
    MPI_Allreduce(&lerr2, &gerr2, 1, MPI_INT, MPI_MAX, comm);
    if (gerr2) ExecError("parmmgs: mmgs failed on a process (pass 2 or 3)");
    P = MergeS(F, Bn, tol, labi);
    if (verbosity > 1) cout << "  -- parmmgs rank " << rank << ": pass " << pass + 1 << ", " << gnact << " triangles of the band (all), "
                            << B.nt( ) << " received -> " << Bn.nt( ) << ", " << P.nt( ) << " triangles" << endl;
  }
  // the periodic pass (periodic=[A1, B1, A2, B2, ...]): for each pair, the band of nblayer layers around its 2 sides
  // gathered on process 0, unfolded, remeshed by mmgs with the side A free (an edge of reference), folded back: the
  // periodic boundaries are adapted too, the 2 sides discretized in the same way (the other pairs frozen)
  if (plabs.size( ) % 2) ExecError("parmmgs: periodic= must give pairs of labels [A1, B1, A2, B2, ...]");
  for (size_t ip = 0; ip + 1 < plabs.size( ); ip += 2) {
    const int la = plabs[ip], lb = plabs[ip + 1];
    RestoreSideSizesS(P, plabs, Gs, ms);// the sizes wanted at the vertices of the periodic sides (not their old edges)
    std::vector< char > vm(P.nv( ), 0);
    for (int i = 0; i < (int)P.blab.size( ); ++i) if (P.blab[i] == la || P.blab[i] == lb) vm[P.bed[2*i]] = vm[P.bed[2*i + 1]] = 1;
    std::vector< char > act;
    BandS(P, vm, nblayer, act, comm, tol);
    std::vector< int > tgt(P.nt( ), -1);
    for (int k = 0; k < P.nt( ); ++k) if (act[k]) tgt[k] = 0;
    SPiece F, B, Bn;
    MigrateS(P, tgt, comm, tol, F, B);
    int ok = 1, fall = 0;
    if (B.nt( )) { ok = PeriodicPair(B, la, lb, labi, reqlabs, prm, tol, Bn, fall); if (!ok) Bn = B; }
    P = MergeS(F, Bn, tol, labi);
    if (verbosity > 1 && B.nt( ))
      cout << "  -- parmmgs rank " << rank << ": periodic pass " << la << "-" << lb << ", " << B.nt( ) << " triangles -> " << Bn.nt( )
           << (ok ? "" : " (not unfolded: the band touches itself, the sides stay frozen)")
           << (fall == 1 ? ", remeshed again with nomove" : fall == 2 ? ", kept (mmgs result not valid)" : "") << endl;
  }
  // rebalancing: distributed bisection of the barycentres, the triangles sent
  if (size > 1) {
    std::vector< int > tgt;
    std::vector< char > band;
    if (plabs.size( )) {// the cells at most periodicLayers layers from a periodic boundary: on process 0
      std::vector< char > vm(P.nv( ), 0);
      for (int i = 0; i < (int)P.blab.size( ); ++i)
        if (std::find(plabs.begin( ), plabs.end( ), (long)P.blab[i]) != plabs.end( )) vm[P.bed[2*i]] = vm[P.bed[2*i + 1]] = 1;
      BandS(P, vm, periodicLayers, band, comm, tol);
    }
    DistributedRCB3(P, comm, size, tgt, plabs.size( ) ? &band : 0);
    SPiece F, B;
    MigrateS(P, tgt, comm, tol, F, B);
    P = B;
    if (verbosity > 1) cout << "  -- parmmgs rank " << rank << ": rebalancing, " << P.nt( ) << " triangles" << endl;
  }
  {
    int vide = P.nt( ) == 0, gvide;
    MPI_Allreduce(&vide, &gvide, 1, MPI_INT, MPI_MAX, comm);
    if (gvide) ExecError("parmmgs: a process has no triangle (mesh too small for the number of processes)");
  }
  MeshS *res = ToMeshS(P, labi);
  res->BuildGTree( );
  Add2StackOfPtr2FreeRC(stack, res);
  return res;
}

static void Load_Init( ) {
  if (verbosity && !mpirank) {
    cout << " load: parmmg  " << endl;
  }

  Global.Add("parmmg3d", "(", new parmmg_ff);
  Global.Add("parmmgs", "(", new parmmgs_ff);// distributed meshS adapted by mmgs
}

LOADFUNC(Load_Init)
