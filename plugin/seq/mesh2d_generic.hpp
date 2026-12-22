// mesh2d_generic.hpp
// Small tools of the plugins working on the 2D mesh (Fem2D::Mesh2 on GenericMesh, language type mesh):
// Mesh2dTools (adjacency on the boundary, construction of the triangles and boundary edges, boundary edge of two
// vertices), BuildMesh2d (a mesh from plain arrays, with the Gibbs renumbering), BoundaryEdgeMap.
#ifndef MESH2D_GENERIC_HPP_
#define MESH2D_GENERIC_HPP_

#include <map>
#include <memory>
#include <utility>
#include <vector>
#include <iostream>

// ---- 2D mesh --------------------------------------------------------------------------------------------
struct Mesh2dTools {
  typedef Fem2D::Mesh2::Vertex V;
  typedef Fem2D::Mesh2::Element T;
  typedef Fem2D::Mesh2::BorderElement B;
  static int nbe(const Fem2D::Mesh2 &Th) { return Th.nbe; }
  static double area(const Fem2D::Mesh2 &Th) { return Th.mes; }
  static double area(const T &K) { return K.mesure( ); }
  typedef EF23::GTree< V > QuadTree;
  static QuadTree *newQuadTree(const Fem2D::Mesh2 &Th, Fem2D::R2 Pmin, Fem2D::R2 Pmax, long nv) { return new QuadTree(Th.vertices, Pmin, Pmax, nv); }
  static V *nearest(QuadTree &q, Fem2D::R2 P) { return q.NearestVertex(P); }
  static int adj(const Fem2D::Mesh2 &Th, int k, int &e) {
    int ee = e, kk = Th.ElementAdj(k, ee);
    if (kk == k || kk < 0) return k;
    e = ee;
    return kk;
  }
  static void setT(T &t, V *v, int i0, int i1, int i2, int lab) {
    int iv[3] = {i0, i1, i2};
    Fem2D::R2 A = v[i0], B = v[i1], C = v[i2];
    if (((B - A) ^ (C - A)) <= 0) {    // a script error (not an abort) for a clockwise triangle
      std::cerr << " triangle " << i0 << " " << i1 << " " << i2 << std::endl;
      ExecError("mesh: a triangle has a negative or zero area (clockwise vertices)");
    }
    t.set(v, iv, lab);
  }
  static void setB(B &b, V *v, int i0, int i1, int lab) {
    int iv[2] = {i0, i1};
    b.set(v, iv, lab);
  }
  static const B *boundaryEdge(const Fem2D::Mesh2 &Th, int i, int j) {
    // the boundary edges of an element are known (BoundaryElement gives the element of a boundary edge), not
    // the boundary edges of a vertex: linear search, only for a few calls; see BoundaryEdgeMap for many calls.
    // The last one if the edge is given several times.
    for (int e = Th.nbe - 1; e >= 0; --e) {
      int a = Th(Th.be(e)[0]), c = Th(Th.be(e)[1]);
      if ((a == i && c == j) || (a == j && c == i)) return &Th.be(e);
    }
    return 0;
  }
  // no triangle: the Delaunay triangulation of the vertices inside the boundary, or of their convex hull without
  // boundary edge (as buildmesh(nv, 0, nbe, ...))
  static Fem2D::Mesh2 *build(int nv, int nt, int nbe, V *v, T *t, B *b) {
    if (nt == 0) {    // as the old 2D kernel (Mesh(nv, 0, nbe, ...) triangulates)
      // the arrays are freed on every path (the triangulation can fail with a script error)
      std::unique_ptr< V[] > pv(v);
      std::unique_ptr< T[] > pt(t);
      std::unique_ptr< B[] > pb(b);
      return BuildMesh2OfBoundary(nv, nbe, v, b);
    }
    return new Fem2D::Mesh2(nv, nt, nbe, v, t, b);
  }
};

// ---- Gibbs renumbering of the vertices -----------------------------------------------------------------
// GibbsRenumbering2d(nv, nt, tri, r) of the kernel (declared in src/fflib/lgmesh3.hpp): the renumbering of
// gibbs.cpp for triangles given by vertex numbers (tri[3*k+j]).

// A 2D mesh given by plain arrays (vertices x, y, label; triangles tri[3*k+j], region; boundary edges
// edge[2*e+j], label): the mesh (ready for the language) with or without the Gibbs renumbering of the
// vertices.  The numbering of the triangles and of the boundary edges is kept.
inline Fem2D::Mesh2 *BuildMesh2d(const std::vector< double > &xy, const std::vector< int > &vlab, const std::vector< int > &tri,
                                const std::vector< int > &tlab, const std::vector< int > &edge, const std::vector< int > &elab,
                                bool renum) {
  typedef Mesh2dTools Tools;
  int nv = vlab.size( ), nt = tlab.size( ), nbe = elab.size( );
  std::vector< long > r;
  bool renumbered = renum && nv && nt && GibbsRenumbering2d(nv, nt, &tri[0], r);
  Tools::V *v = new Tools::V[nv];
  Tools::T *t = new Tools::T[nt];
  Tools::B *b = new Tools::B[nbe];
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

// the boundary edge of two vertices, for many calls (a map built once)
class BoundaryEdgeMap {
  typedef Mesh2dTools::B B;
  const Fem2D::Mesh2 &Th;
  std::map< std::pair< int, int >, int > m;

 public:
  BoundaryEdgeMap(const Fem2D::Mesh2 &TTh) : Th(TTh) {
    for (int e = 0; e < Th.nbe; ++e) {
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
