/****************************************************************************/
/* This file is part of FreeFEM.                                            */
/*                                                                          */
/* FreeFEM is free software: you can redistribute it and/or modify          */
/* it under the terms of the GNU Lesser General Public License as           */
/* published by the Free Software Foundation, either version 3 of           */
/* the License, or (at your option) any later version.                      */
/*                                                                          */
/* FreeFEM is distributed in the hope that it will be useful,               */
/* but WITHOUT ANY WARRANTY; without even the implied warranty of           */
/* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the            */
/* GNU Lesser General Public License for more details.                      */
/*                                                                          */
/* You should have received a copy of the GNU Lesser General Public License */
/* along with FreeFEM. If not, see <http://www.gnu.org/licenses/>.          */
/****************************************************************************/
// SUMMARY : ...
// LICENSE : LGPLv3
// ORG     : LJLL Universite Pierre et Marie Curie, Paris, FRANCE
// AUTHORS : ...
// E-MAIL  : ...

/* clang-format off */
//ff-c++-LIBRARY-dep:
//ff-c++-cpp-dep:
/* clang-format on */
/* add
 add Powell-Sabin division:
 – Center of triangle is taken the center of the inscribed circle
 – Points on edges are obtained by intersecting the edge with the line joining the centers of the two and on boundary just barycenter .


 
 */
#include <iostream>
#include <cfloat>
using namespace std;
#include "error.hpp"
#include "AFunction.hpp"
using namespace std;
#include "rgraph.hpp"
#include "RNM.hpp"
#include <fem.hpp>
#include "ff++.hpp"    // Mesh2
#include "mesh2d_generic.hpp"    // the two 2D meshes: Mesh and Mesh2
#include <cmath>

using namespace Fem2D;
// seg intersection in 2d
R2 Intersection(R2 B,R2 BB,R2 A,R2 AA)
{
    double b = -det(A, AA, B);
    double bb = det(A, AA, BB);
    double s = b + bb;
    assert( b/s > 0 && bb/s >=0 );
    R2 P = BB * b / s + B* bb / s;
    return P;

}
// c
R2 incircleCenter(R2 A, R2 B, R2 C)
{
    R2 AB(A,B),CA(C,A),BC(B,C);
    double lc=AB.norme(),lb=CA.norme(),la=BC.norme();
    R2 ABu =AB/lc, CAu=CA/lb, BCu = BC/la;
    R2 AA = A + (ABu-CAu);
    R2 BB = B + (BCu-ABu);
    R2 CC = C + (CAu-BCu);
    //  inter (A,AA) et ((B,BB)
    // intersection ddroite [a,aa] and [b,bb]
    R2 G= Intersection(A,AA,B,BB);
    assert(det(A,B,G)>0);
    assert(det(A,G,C)>0);
    assert(det(G,B,C)>0);
    return G;
 }

// MMesh2: the mesh to split and the result, the old 2D mesh (Fem2D::Mesh) or the generic one (Fem2D::Mesh2).
// The new mesh is first built as plain arrays; the old mesh is then renumbered by Mesh::renum( ) as before, and
// the generic one by the same Gibbs renumbering on the arrays (GibbsRenumbering2d of mesh2d_generic.hpp): the
// two meshes have the same numbering.
static Fem2D::Mesh *SplitMesh6Build(const Fem2D::Mesh *, const std::vector< double > &xy, const std::vector< int > &vlab,
                                    const std::vector< int > &tri, const std::vector< int > &tlab,
                                    const std::vector< int > &edge, const std::vector< int > &elab) {
  using namespace Fem2D;
  int nv = vlab.size( ), nt = tlab.size( ), neb = elab.size( );
  Vertex *v = new Vertex[nv];
  Triangle *t = new Triangle[nt];
  BoundaryEdge *b = new BoundaryEdge[neb];
  for (int i = 0; i < nv; i++) {
    v[i].x = xy[2 * i];
    v[i].y = xy[2 * i + 1];
    v[i].lab = vlab[i];
  }
  for (int k = 0; k < nt; k++) t[k].set(v, tri[3 * k], tri[3 * k + 1], tri[3 * k + 2], tlab[k]);
  for (int e = 0; e < neb; e++) b[e] = BoundaryEdge(v, edge[2 * e], edge[2 * e + 1], elab[e]);
  Mesh *m = new Mesh(nv, nt, neb, v, t, b);
  m->renum( );
  R2 Pn, Px;
  m->BoundingBox(Pn, Px);
  m->quadtree = new Fem2D::FQuadTree(m, Pn, Px, m->nv);
  return m;
}
static Fem2D::Mesh2 *SplitMesh6Build(const Fem2D::Mesh2 *, const std::vector< double > &xy, const std::vector< int > &vlab,
                                     const std::vector< int > &tri, const std::vector< int > &tlab,
                                     const std::vector< int > &edge, const std::vector< int > &elab) {
  return BuildMesh2d< Fem2D::Mesh2 >(xy, vlab, tri, tlab, edge, elab, true);
}

template< class MMesh2 >
MMesh2 const *SplitMesh6New(Stack stack, MMesh2 const *const &pTh,int flags) {
  //  flags == 0 basis
    //  flags == 1  Powell-Sabin refinend
    
  assert(pTh);
    bool PowellSabin = flags ==1;
    if(verbosity>1)
         cout << "SplitMesh6New "<<flags <<endl;
  const MMesh2 &Th(*pTh);    // le maillage d'origne a decoupe
  typedef Mesh2dTools< MMesh2 > Tools;
  using Fem2D::R2;
  int nbv = Th.nv;     // nombre de sommet
  int nbt = Th.nt;     // nombre de triangles
  int neb = Tools::nbe(Th);    // nombre d'aretes fontiere
  // allocation des nouveaux items du maillage
  int nbe = 0;

  for (int k = 0; k < nbt; ++k) {
    for (int e = 0; e < 3; ++e) {
      int ee = e;
      int kk = Tools::adj(Th, k, ee);    // k itself on the boundary
      if (kk <= k) {
        nbe++;
      }
    }
  }

  // the new mesh as plain arrays
  std::vector< double > xy;    // coordinates of the vertices
  std::vector< int > vlab, tri, tlab, edge, elab;
  xy.reserve(2 * (nbv + nbt + nbe));
  vlab.reserve(nbv + nbt + nbe);
  tri.reserve(3 * nbt * 6);
  tlab.reserve(nbt * 6);
  edge.reserve(2 * neb * 2);
  elab.reserve(neb * 2);
  KN< int > mm(3 * nbt);

  // copie des anciens sommets
  for (int i = 0; i < nbv; i++) {
    const typename Tools::V &V = Th(i);
    xy.push_back(V.x);
    xy.push_back(V.y);
    vlab.push_back(V.lab);
  }

  // generation des points barycentre de trianngles o c
  for (int k = 0; k < nbt; k++) {
    const typename Tools::T &K = Th[k];
      R2 G;
      if(PowellSabin)
          G = incircleCenter(K[0] ,K[1] ,K[2] );
      else
          G = ((R2)K[0] + K[1] + K[2]) / 3.;
    xy.push_back(G.x);
    xy.push_back(G.y);
    vlab.push_back(0);
  }

  // generation des milieux des cote
  BoundaryEdgeMap< MMesh2 > bem(Th);    // the boundary edge of two vertices
  int nn = 0;

  for (int k = 0; k < nbt; ++k) {
    for (int e = 0; e < 3; ++e) {
      int ee = e;
      int kk = Tools::adj(Th, k, ee);    // k itself on the boundary
      if ((kk >= k) || (kk < 0)) {
        int v0 = Th(k, EdgesVertexTriangle[e][0]);
        int v1 = Th(k, EdgesVertexTriangle[e][1]);
          R2 M;
        if(PowellSabin && kk >0 && k !=kk)
            M = Intersection(Th(v0),Th(v1),R2(xy[2*(nbv+k)],xy[2*(nbv+k)+1]),R2(xy[2*(nbv+kk)],xy[2*(nbv+kk)+1]));
        else
          M = ((R2)Th(v0) + Th(v1)) / 2.;
        int lab = 0;
        const typename Tools::B *be = bem(v0, v1);
        if (be) {
          lab = be->lab;
        }

        mm[k * 3 + e] = vlab.size( );    // numero du sommet
        xy.push_back(M.x);
        xy.push_back(M.y);
        vlab.push_back(lab);
        nn++;
      } else {
        mm[k * 3 + e] = mm[kk * 3 + ee];
      }
    }
  }
  if(verbosity>9)
  cout << " SplitMesh6New:: nb edge = " << nbe << " == " << nn << endl;
  ffassert(nbe == nn);

  // generation des triangles
#define SPLIT6_TRIANGLE_(a, b, c) (tri.push_back(a), tri.push_back(b), tri.push_back(c), tlab.push_back(Th[i].lab))
  for (int i = 0; i < nbt; i++) {
    int i0 = Th(i, 0), i1 = Th(i, 1), i2 = Th(i, 2);
    int j0 = mm[i * 3], j1 = mm[i * 3 + 1], j2 = mm[i * 3 + 2];
    int ii = nbv + i;    // numero du
    // les 3 triangles par triangles origines
    SPLIT6_TRIANGLE_(ii, i1, j0);
    SPLIT6_TRIANGLE_(ii, j0, i2);
    SPLIT6_TRIANGLE_(i0, ii, j1);
    SPLIT6_TRIANGLE_(j1, ii, i2);
    SPLIT6_TRIANGLE_(i0, j2, ii);
    SPLIT6_TRIANGLE_(j2, i1, ii);
  }
#undef SPLIT6_TRIANGLE_

  // les arete frontieres
  for (int i = 0; i < neb; i++) {
    int ki;
    int k = Th.BoundaryElement(i, ki);
    int i1 = Th(Th.be(i)[0]);
    int i2 = Th(Th.be(i)[1]);
    int ii = mm[3 * k + ki];
    int lab = Th.be(i).lab;
    edge.push_back(i1);
    edge.push_back(ii);
    elab.push_back(lab);
    edge.push_back(ii);
    edge.push_back(i2);
    elab.push_back(lab);
  }

  // generation du maillage a partir des tableaux, renumerote (Gibbs)
  MMesh2 *m = SplitMesh6Build(pTh, xy, vlab, tri, tlab, edge, elab);
  Add2StackOfPtr2FreeRC(stack, m);
  return m;
}
template< class MMesh2 >
MMesh2 const *SplitMesh6(Stack stack, MMesh2 const *const &pTh) { return SplitMesh6New(stack, pTh, 0); }
template< class MMesh2 >
MMesh2 const *SplitPowellSabin(Stack stack, MMesh2 const *const &pTh) { return SplitMesh6New(stack, pTh, 1); }

// truc pour que la fonction
// static void Load_Init() soit appele a moment du chargement dynamique
// du fichier
//
//  PowellSabin
static void Load_Init( ) {    // le constructeur qui ajoute la fonction "splitmesh3"  a freefem++
  if (verbosity) {
    cout << " load: splitmesh6  " << endl;
  }

    Global.Add("splitmesh6", "(", new OneOperator1s_< Mesh const *, Mesh const * >(SplitMesh6< Mesh >));
    Global.Add("splitmesh6PowellSabin", "(", new OneOperator1s_< Mesh const *, Mesh const * >(SplitPowellSabin< Mesh >));
    Global.Add("splitmesh6", "(", new OneOperator1s_< Mesh2 const *, Mesh2 const * >(SplitMesh6< Mesh2 >));    // generic 2D mesh (mesh2)
    Global.Add("splitmesh6PowellSabin", "(", new OneOperator1s_< Mesh2 const *, Mesh2 const * >(SplitPowellSabin< Mesh2 >));
   
     // utilisation
  // mesh Th,Th3;
  // ... construction du maillage Th ici
  // Th3=splitmesh3(Th);
  /*  example complet : splitmesh3.edp
   *  load "splitmesh3"
   *  mesh Th=square(5,5);
   *  mesh Th6=splitmesh6(Th); //  split with barycentrer
   *  mesh ThPS=splitmesh6PowellSabin(Th); //  split with PowellSabin point
   
 
   *  plot(Th3,wait=1);
   */
}

LOADFUNC(Load_Init)
