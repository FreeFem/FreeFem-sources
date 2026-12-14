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

#include "ff++.hpp"
#include "mesh2d_generic.hpp"    // the two 2D meshes: Mesh and Mesh2

using namespace Fem2D;

// MMesh2: the old 2D mesh (Fem2D::Mesh) or the generic one (Fem2D::Mesh2)
template< class MMesh2 >
const MMesh2 *Split_Edges(Stack stack, MMesh2 const *const &pTh, long *dK) {
  bool v10 = verbosity > 10;
  bool vp = verbosity > 1;

  assert(pTh);
  const MMesh2 &Th(*pTh);    // le maillage d'origne a decoupe
  typedef Mesh2dTools< MMesh2 > Tools;    // what differs between the old and the generic 2D mesh
  typedef typename Tools::V Vertex;
  typedef typename Tools::T Triangle;
  typedef typename Tools::B BoundaryEdge;
  using Fem2D::R2;
  int nbtn = Th.nt;
  int nbvn = Th.nv;
  int nebn = Tools::nbe(Th);

  for (int k = 0; k < Th.nt; ++k) {
    for (int e = 0; e < 3; ++e) {
      if (dK[k] & (1 << e)) {
        nbtn++;
        int ee(e), kk;
        kk = Mesh2dTools< MMesh2 >::adj(Th, k, ee);    // k itself on the boundary
        if (kk <= k) {
          nbvn++;
        }
      }
    }
  }

  // bug corrige ????
  for (int i = 0; i < Tools::nbe(Th); i++) {
    int ek, k = Th.BoundaryElement(i, ek);
    if (dK[k] & (1 << ek)) {
      nebn++;
    }
  }

  if (vp) {
    cout << " Split_Edges:  nbv " << nbvn << " nbtn = " << nbtn << " nebn = " << nebn << endl;
  }

  int nbv = Th.nv;     // nombre de sommet
  int nbt = Th.nt;     // nombre de triangles
  int neb = Tools::nbe(Th);    // nombre d'aretes fontiere
  // allocation des nouveaux items du maillage
  Vertex *v = new Vertex[nbvn];
  Triangle *t = new Triangle[nbtn];
  BoundaryEdge *b = new BoundaryEdge[nebn];
  // generation des nouveaus sommets
  Vertex *vv = v;

  // copie des anciens sommets (remarque il n'y a pas operateur de copy des sommets)
  for (int i = 0; i < nbv; i++) {
    const typename MMesh2::Vertex &V = Th(i);
    vv->x = V.x;
    vv->y = V.y;
    vv->lab = V.lab;
    vv++;
  }

  KNM< int > NGP(3, nbt);

  // generation des points barycentre dearete a decoupe
  for (int k = 0; k < nbt; k++) {
    for (int e = 0; e < 3; ++e) {
      if (dK[k] & (1 << e)) {
        int ee(e), kk;
        kk = Mesh2dTools< MMesh2 >::adj(Th, k, ee);    // k itself on the boundary
        if (kk <= k) {
          const typename MMesh2::Element &K = Th[k];
          int i0 = (e + 1) % 3;
          int i1 = (e + 2) % 3;
          R2 A = ((R2)K[i0] + K[i1]) / 2.;
          vv->x = A.x;
          vv->y = A.y;
          vv->lab = 0;
          int j = vv - v;
          NGP(e, k) = j;
          if ((kk != k) && (kk >= 0)) {
            NGP(ee, kk) = j;
          }

          vv++;
        }
      }
    }
  }

  ffassert(vv - v == nbvn);
  // generation des triangles
  Triangle *tt = t;
  int nberr = 0;

  for (int k = 0; k < nbt; k++) {
    const typename MMesh2::Element &K = Th[k];
    int j0 = Th(k, 0), j1 = Th(k, 1), j2 = Th(k, 2);
    int p[] = {0, 1, 2};
    R Le[] = {K.lenEdge2(0), K.lenEdge2(1), K.lenEdge2(2)};
    if (Le[p[0]] < Le[p[1]]) {
      Exchange(p[0], p[1]);
    }

    if (Le[p[1]] < Le[p[2]]) {
      Exchange(p[1], p[2]);
    }

    if (Le[p[0]] < Le[p[1]]) {
      Exchange(p[0], p[1]);
    }

    if (v10) {
      cout << k << " \t " << j0 << " " << j1 << " " << j2 << " ------ " << tt - t << endl;
    }

    Triangle *t0[] = {tt, tt, tt};
    Tools::setT(*tt++, v, j0, j1, j2, Th[k].lab);

    for (int ie = 0; ie < 3; ++ie) {
      int e = p[ie];
      int e1 = (e + 1) % 3, e2 = (e + 2) % 3;
      Triangle *td = t0[e], &Kd = *td;
      ffassert(td);

      if (dK[k] & (1 << e)) {
        Triangle *tn = tt++;
        int iee = NGP(e, k);
        int id[] = {int(&(Kd[0]) - v), int(&(Kd[1]) - v), int(&(Kd[2]) - v)};
        int in[] = {id[0], id[1], id[2]};
        id[e1] = iee;
        in[e2] = iee;

        if (v10) {
          cout << k << " \t " << in[0] << " " << in[1] << " " << in[2] << "  nn " << tn - t << " "
               << Le[e] << endl;
        }

        Tools::setT(*td, v, id[0], id[1], id[2], Th[k].lab);
        if (v10) {
          cout << k << " \t " << id[0] << " " << id[1] << " " << id[2] << "  dd " << td - t << endl;
        }

        Tools::setT(*tn, v, in[0], in[1], in[2], Th[k].lab);
        t0[e] = 0;    // done ..
        if (t0[e1] && t0[e2]) {
          t0[e1] = td;
          t0[e2] = tn;
        }
      }
    }
  }

  ffassert(tt - t == nbtn);
  // les arete frontieres qui n'ont pas change
  BoundaryEdge *bb = b;

  for (int i = 0; i < neb; i++) {
    int ek, k = Th.BoundaryElement(i, ek);
    int i1 = Th(Th.be(i)[0]);
    int i2 = Th(Th.be(i)[1]);
    int lab = Th.be(i).lab;
    if (dK[k] & (1 << ek)) {
      int iee = NGP(ek, k);
      assert(iee > 0);
      if (v10) {
        cout << " " << i1 << " " << iee << " " << i2 << " " << lab << " " << endl;
      }

      Tools::setB(*bb++, v, i1, iee, lab);
      Tools::setB(*bb++, v, iee, i2, lab);
    } else {
      Tools::setB(*bb++, v, i1, i2, lab);
    }
  }

  ffassert(bb - b == nebn);
  // generation de la class Mesh a partir des 3 tableaux : v,t,b
  {
    MMesh2 *m = Tools::build(nbvn, nbtn, nebn, v, t, b);
    // m->decrement();
    Add2StackOfPtr2FreeRC(stack, m);
    return m;
  }
}

// truc pour que la fonction
// static void Load_Init() soit appele a moment du chargement dynamique
// du fichier
//
template< class MMesh2 >
class SplitEdges : public E_F0mps {
 public:
  typedef const MMesh2 *Result;
  Expression expTh;
  Expression spt;

  SplitEdges(const basicAC_F0 &args) {
    args.SetNameParam( );
    expTh = to< const MMesh2 * >(args[0]);    // a the expression to get the mesh
    spt = to< double >(args[1]);     // a the expression to get the mesh
  }

  static ArrayOfaType typeargs( ) { return ArrayOfaType(atype< const MMesh2 * >( ), atype< double >( )); }

  static E_F0 *f(const basicAC_F0 &args) { return new SplitEdges< MMesh2 >(args); }

  AnyType operator( )(Stack s) const;
};

template< class MMesh2 >
AnyType SplitEdges< MMesh2 >::operator( )(Stack stack) const {
  const MMesh2 *pTh = GetAny< const MMesh2 * >((*expTh)(stack));
  MeshPoint *mp(MeshPointStack(stack)), mps = *mp;
  bool v10 = verbosity > 10;

  ffassert(pTh);
  const MMesh2 &Th(*pTh);
  KN< long > dK(Th.nt);
  dK = 0L;
  int ne = 0;

  for (int k = 0; k < Th.nt; k++) {
    for (int e = 0; e < 3; e++) {
      const typename MMesh2::Element &K = Th[k];
      int e1 = (e + 1) % 3;
      int e2 = (e + 2) % 3;
      R2 P1 = K[e1], P2 = K[e2];
      R2 P = (P1 + P2) / 2.;
      MeshPointStack(stack)->set(P.x, P.y);
      double de = fabs(GetAny< double >((*spt)(stack)));
      bool be = fabs(de) > 1e-30;
      if (be) {
        dK[k] += (1 << e);
        ne++;
      }

      if (v10) {
        cout << k << " " << e << "   f " << P << " = " << de << " " << be << " " << dK[k] << " "
             << (1 << e) << endl;
      }

      int ee(e), kk;
      kk = Mesh2dTools< MMesh2 >::adj(Th, k, ee);    // k itself on the boundary
      if ((kk < k) && (kk >= 0)) {
        bool bee = dK[kk] & (1 << ee);
        if (bee != be) {
          cout << " Bizarre edge right != compatible left " << k << " " << e << " P = " << P
               << " kk " << kk << " " << ee << " " << dK[kk] << endl;
          dK[k] = dK[k] | (1 << e);
          dK[kk] = dK[kk] | (1 << ee);
        }
      }
    }
  }

  if (verbosity > 0) {
    cout << "  SplitEdges: nb split edge = " << ne << endl;
  }

  *mp = mps;
  return SetAny< const MMesh2 * >(Split_Edges(stack, pTh, (long *)dK));
}

static void Load_Init( ) {    // le constructeur qui ajoute la fonction "splitmesh3"  a freefem++
  if (verbosity) {
    cout << " lood: Split3  " << endl;
  }

  Global.Add("SplitEdgeMesh", "(", new OneOperatorCode< SplitEdges< Mesh > >( ));
  Global.Add("SplitEdgeMesh", "(", new OneOperatorCode< SplitEdges< Mesh2 > >( ));    // generic 2D mesh (mesh2)
  // utilisation
  // mesh Th,Th3;
  // ... construction du maillage Th ici
  // Th3=splitmesh3(Th);
  /*  example complet : splitmesh3.edp
   *  load "splitedge"
   *  mesh Th=square(5,5);
   *  mesh Th3=SplitEdgeMesh(Th,x<0.51 && y < 0.49 );
   *  plot(Th3,wait=1);
   */
}

LOADFUNC(Load_Init)
