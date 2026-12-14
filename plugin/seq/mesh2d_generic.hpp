// mesh2d_generic.hpp
// Small tools to write the 2D plugins once for the two 2D meshes: the old one (Fem2D::Mesh, language type mesh)
// and the generic one (Fem2D::Mesh2 on GenericMesh, language type mesh2).  The plugins are templates on the mesh
// type MMesh2 and use Mesh2dTools< MMesh2 > where the two classes do not have the same interface (number of
// boundary edges, adjacency on the boundary, construction of a new mesh).  When the old class is deleted, only
// the specialization for Fem2D::Mesh has to be removed.
#ifndef MESH2D_GENERIC_HPP_
#define MESH2D_GENERIC_HPP_

#include <map>
#include <utility>
#include <vector>
#include <iostream>

template< class MMesh2 >
struct Mesh2dTools;

// ---- old 2D mesh ----------------------------------------------------------------------------------------
template<>
struct Mesh2dTools< Fem2D::Mesh > {
  typedef Fem2D::Mesh Mesh;
  typedef Fem2D::Vertex V;
  typedef Fem2D::Triangle T;
  typedef Fem2D::BoundaryEdge B;
  static int nbe(const Mesh &Th) { return Th.neb; }    // number of boundary edges
  static double area(const Mesh &Th) { return Th.area; }    // area of the mesh
  static double area(const T &K) { return K.area; }    // area of a triangle
  typedef Fem2D::FQuadTree QuadTree;    // quadtree of vertices
  // a quadtree with the nv first vertices of the mesh
  static QuadTree *newQuadTree(const Mesh &Th, Fem2D::R2 Pmin, Fem2D::R2 Pmax, long nv) { return new QuadTree(&Th, Pmin, Pmax, nv); }
  static V *nearest(QuadTree &q, Fem2D::R2 P) { return q.NearestVertex(P); }    // the vertex of the quadtree near P
  // the triangle adjacent to the edge e of the triangle k (e: edge number in the adjacent triangle on return);
  // on the boundary: k itself, e unchanged
  static int adj(const Mesh &Th, int k, int &e) {
    int ee = e, kk = Th.ElementAdj(k, ee);
    if (kk == k || kk < 0) return k;
    e = ee;
    return kk;
  }
  static void setT(T &t, V *v, int i0, int i1, int i2, int lab) { t.set(v, i0, i1, i2, lab); }
  static void setB(B &b, V *v, int i0, int i1, int lab) { b = B(v, i0, i1, lab); }
  // the boundary edge of vertices (i,j) (0 if none)
  static const B *boundaryEdge(const Mesh &Th, int i, int j) { return Th.TheBoundaryEdge(i, j); }
  // a new mesh from the arrays (owned by the mesh), ready for the language
  static Mesh *build(int nv, int nt, int nbe, V *v, T *t, B *b) {
    Mesh *m = new Mesh(nv, nt, nbe, v, t, b);
    Fem2D::R2 Pn, Px;
    m->BoundingBox(Pn, Px);
    m->quadtree = new Fem2D::FQuadTree(m, Pn, Px, m->nv);
    return m;
  }
};

// ---- generic 2D mesh ------------------------------------------------------------------------------------
template<>
struct Mesh2dTools< Fem2D::Mesh2 > {
  typedef Fem2D::Mesh2 Mesh;
  typedef Fem2D::Mesh2::Vertex V;
  typedef Fem2D::Mesh2::Element T;
  typedef Fem2D::Mesh2::BorderElement B;
  static int nbe(const Mesh &Th) { return Th.nbe; }
  static double area(const Mesh &Th) { return Th.mes; }
  static double area(const T &K) { return K.mesure( ); }
  typedef EF23::GTree< V > QuadTree;
  static QuadTree *newQuadTree(const Mesh &Th, Fem2D::R2 Pmin, Fem2D::R2 Pmax, long nv) { return new QuadTree(Th.vertices, Pmin, Pmax, nv); }
  static V *nearest(QuadTree &q, Fem2D::R2 P) { return q.NearestVertex(P); }
  static int adj(const Mesh &Th, int k, int &e) {
    int ee = e, kk = Th.ElementAdj(k, ee);
    if (kk == k || kk < 0) return k;
    e = ee;
    return kk;
  }
  static void setT(T &t, V *v, int i0, int i1, int i2, int lab) {
    int iv[3] = {i0, i1, i2};
    t.set(v, iv, lab);
    ffassert(t.mesure( ) > 0);    // as Fem2D::Triangle::set
  }
  static void setB(B &b, V *v, int i0, int i1, int lab) {
    int iv[2] = {i0, i1};
    b.set(v, iv, lab);
  }
  static const B *boundaryEdge(const Mesh &Th, int i, int j) {
    // the boundary edges of an element are known (BoundaryElement gives the element of a boundary edge), not
    // the boundary edges of a vertex: linear search, only for a few calls; see BoundaryEdgeMap for many calls.
    // The last one if the edge is given several times, as Mesh::TheBoundaryEdge.
    for (int e = Th.nbe - 1; e >= 0; --e) {
      int a = Th(Th.be(e)[0]), c = Th(Th.be(e)[1]);
      if ((a == i && c == j) || (a == j && c == i)) return &Th.be(e);
    }
    return 0;
  }
  static Mesh *build(int nv, int nt, int nbe, V *v, T *t, B *b) { return new Mesh(nv, nt, nbe, v, t, b); }
};

// ---- Gibbs renumbering of the vertices -----------------------------------------------------------------
// GibbsRenumbering2d(nv, nt, tri, r) of the kernel (declared in src/fflib/lgmesh3.hpp): same as Mesh::renum
// (src/femlib/gibbs.cpp) for triangles given by vertex numbers (tri[3*k+j]).

// A 2D mesh given by plain arrays (vertices x, y, label; triangles tri[3*k+j], region; boundary edges
// edge[2*e+j], label): the mesh MMesh2 (ready for the language) with or without the Gibbs renumbering of the
// vertices of Mesh::renum( ).  The numbering of the triangles and of the boundary edges is kept.
template< class MMesh2 >
inline MMesh2 *BuildMesh2d(const std::vector< double > &xy, const std::vector< int > &vlab, const std::vector< int > &tri,
                           const std::vector< int > &tlab, const std::vector< int > &edge, const std::vector< int > &elab,
                           bool renum) {
  typedef Mesh2dTools< MMesh2 > Tools;
  int nv = vlab.size( ), nt = tlab.size( ), nbe = elab.size( );
  std::vector< long > r;
  bool renumbered = renum && nv && nt && GibbsRenumbering2d(nv, nt, &tri[0], r);
  typename Tools::V *v = new typename Tools::V[nv];
  typename Tools::T *t = new typename Tools::T[nt];
  typename Tools::B *b = new typename Tools::B[nbe];
  for (int i = 0; i < nv; ++i) {
    int j = renumbered ? r[i] : i;
    v[j].x = xy[2 * i];
    v[j].y = xy[2 * i + 1];
    v[j].lab = vlab[i];
  }
#define MESH2D_NUM_(i) (renumbered ? (int)r[i] : (i))
  for (int k = 0; k < nt; ++k)
    Tools::setT(t[k], v, MESH2D_NUM_(tri[3 * k]), MESH2D_NUM_(tri[3 * k + 1]), MESH2D_NUM_(tri[3 * k + 2]), tlab[k]);
  for (int e = 0; e < nbe; ++e) Tools::setB(b[e], v, MESH2D_NUM_(edge[2 * e]), MESH2D_NUM_(edge[2 * e + 1]), elab[e]);
#undef MESH2D_NUM_
  return Tools::build(nv, nt, nbe, v, t, b);
}

// ---- an old 2D mesh expression which can give its result directly as a generic 2D mesh: the interface class
// E_F0_NativeMesh2 of the kernel (src/fflib/lgmesh3.hpp), used by vtkload and gmshload

// number of boundary edges of a 2D mesh
template< class MMesh2 >
inline int NbBE2d(const MMesh2 &Th) {
  return Mesh2dTools< MMesh2 >::nbe(Th);
}

// the boundary edge of two vertices, for many calls (a map built once)
template< class MMesh2 >
class BoundaryEdgeMap {
  typedef typename Mesh2dTools< MMesh2 >::B B;
  const MMesh2 &Th;
  std::map< std::pair< int, int >, int > m;

 public:
  BoundaryEdgeMap(const MMesh2 &TTh) : Th(TTh) {
    for (int e = 0; e < NbBE2d(Th); ++e) {
      int a = Th(Th.be(e)[0]), c = Th(Th.be(e)[1]);
      m[a < c ? std::make_pair(a, c) : std::make_pair(c, a)] = e;
    }
  }
  const B *operator( )(int i, int j) const {
    std::map< std::pair< int, int >, int >::const_iterator p =
      m.find(i < j ? std::make_pair(i, j) : std::make_pair(j, i));
    return p == m.end( ) ? 0 : &Th.be(p->second);
  }
};

#endif
