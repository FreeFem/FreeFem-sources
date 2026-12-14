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
#include "AddNewFE.h"
// Finite element on Quadrature Formula ...
// to optimize computation ...
/// ---------------------------------------------------------------
namespace Fem2D {
  // -------------------
  class TypeOfFE_QF2d : public TypeOfFE {
   public:
    static int *DataQF2d(int n) {
      int *d = new int[n * 5 + 3];
      int *p = d;

      for (int i = 0; i < n; ++i) {
        *p++ = 6;
      }

      for (int i = 0; i < n; ++i) {
        *p++ = i;
      }

      for (int i = 0; i < n; ++i) {
        *p++ = 0;
      }

      for (int i = 0; i < n; ++i) {
        *p++ = 0;
      }

      for (int i = 0; i < n; ++i) {
        *p++ = i;
      }

      *p++ = 0;
      *p++ = 0;
      *p++ = n;
      return d;
    }

    typedef GQuadratureFormular< R2 > QF;
    int *Data;
    int m;
    KN< int > w;

    TypeOfFE_QF2d(const QF *qf)
      : TypeOfFE(0, 0, qf->n, 1, DataQF2d(qf->n), 1, 1, qf->n, qf->n, new double[qf->n]), m(2),
        w(m * m) {
      int debug = verbosity > 99;

      for (int i = 0; i < NbDoF; i++) {
        pij_alpha[i] = IPJ(i, i, 0);
        P_Pi_h[i] = (*qf)[i];
        coef_Pi_h_alpha[i] = 1.;
      }

      int err = 0, iter = 0;

      while (1) {
        if (iter++ > 100) {
          break;
        }

        double dx = 1. / m, dy = 1. / m;
        if (debug) {
          cout << " n " << NbDoF << endl;
        }

        for (int i = 0; i < m; ++i) {
          for (int j = 0; j < m; ++j) {
            R2 P(dx * i + dx / 2, dy * j + dy / 2);
            int k = i * m + j;
            double dd = 100000;

            for (int l = 0; l < NbDoF; ++l) {
              R2 PQ(P, P_Pi_h[l]);
              double dPQ = (PQ, PQ);
              if (dd > dPQ) {
                dd = dPQ;
                w[k] = l;
              }
            }

            if (debug) {
              cout << k << " " << i << " " << j << " :  " << w[k] << " ( " << P_Pi_h[w[k]] << " )"
                   << dd << " || " << P << endl;
            }
          }
        }

        // verif
        int err = 0;

        for (int l = 0; l < NbDoF; ++l) {
          int k = ijP(P_Pi_h[l]);
          if (k != l) {
            err++;
          }
        }

        if (err) {
          m++;
          w.resize(m * m);
          w = 0;
        } else {
          break;
        }
      }

      if (verbosity > 9) {
        cout << "  search TypeOfFE_QF2d   NbDoF=" << NbDoF << " m = " << m << endl;
      }
    }

    int ijP(const R2 &P) const {
      int i = P.x * m;
      int j = P.y * m;

      i = min(i, m - 1);
      j = min(j, m - 1);
      return w(i * m + j);
    }

    void FB(const bool *whatd, const Mesh &Th, const Triangle &K, const RdHat &PHat,
            RNMK_ &val) const {
      int k = ijP(PHat);

      val = 0;
      if (whatd[op_id]) {
        assert(val.K( ) > op_id);
        val(k, 0, op_id) = 1;
      }
    }
  };

  class TypeOfFE_QF3d : public GTypeOfFE< Mesh3 > {
   public:
    typedef Mesh3 Mesh;
    typedef Mesh3::Element Element;
    typedef GFElement< Mesh3 > FElement;
    int np, *dfon, m;
    KN< int > w;
    static const int d = Mesh::Rd::d;
    typedef GQuadratureFormular< R1 > QFe;          // quadrature formula on an edge
    typedef GQuadratureFormular< R2 > QFf;          // quadrature formule on a face
    typedef GQuadratureFormular< R3 > QFk;          // quadrature formule on a element
    TypeOfFE_QF3d(const TypeOfFE_QF3d::QFk &qf);    // constructor
    void FB(const What_d whatd, const Mesh &Th, const Mesh3::Element &K, const RdHat &PHat,
            RNMK_ &val) const;
    // void set(const Mesh & Th,const Element & K,InterpolationMatrix<RdHat> & M,int ocoef,int
    // odf,int *nump) const;
    static int *pdfon(int n);
    ~TypeOfFE_QF3d( ) { delete[] dfon; }

    int ijP(const R3 &P) const {
      int i = P.x * m;
      int j = P.y * m;
      int k = P.z * m;

      i = min(i, m - 1);
      j = min(j, m - 1);
      k = min(k, m - 1);
      return w(i * m * m + j * m + k);
    }
  };

  int *TypeOfFE_QF3d::pdfon(int n) {
    int *p = new int[4];
    p[0] = p[1] = p[2] = 0;
    p[3] = n;
    return p;
  }

  TypeOfFE_QF3d::TypeOfFE_QF3d(const TypeOfFE_QF3d::QFk &qf)
    : GTypeOfFE< Mesh3 >(dfon = pdfon(qf.n), 1, 1, qf.n, qf.n, true, true), np(qf.n), m(2),
      w(m * m * m) {
    for (int i = 0; i < np; ++i) {
      this->PtInterpolation[i] = qf[i];
      this->pInterpolation[i] = i;
      this->cInterpolation[i] = 0;
      this->dofInterpolation[i] = i;
      this->coefInterpolation[i] = 1;
    }

    //
    int debug = verbosity > 99;
    if (debug) {
      cout << " n " << NbDoF << endl;
    }

    int err = 0, iter = 0;

    while (1) {
      double dd = 1. / m;
      if (iter++ > 100) {
        break;
      }

      for (int i = 0; i < m; ++i) {
        for (int j = 0; j < m; ++j) {
          for (int k = 0; k < m; ++k) {
            R3 P(dd * i + dd / 2, dd * j + dd / 2, dd * k + dd / 2);
            int kk = i * m * m + j * m + k;
            double dd = 1000000;

            for (int l = 0; l < NbDoF; ++l) {
              R3 PQ(P, this->PtInterpolation[l]);
              double dPQ = (PQ, PQ);
              if (dd > dPQ) {
                dd = dPQ;
                w[kk] = l;
              }
            }

            if (debug) {
              cout << kk << " " << i << " " << j << " " << k << " :  " << w[k] << " ( "
                   << this->PtInterpolation[w[kk]] << " )" << dd << " || " << P << endl;
            }
          }
        }
      }

      // verif
      err = 0;

      for (int l = 0; l < NbDoF; ++l) {
        int kk = ijP(this->PtInterpolation[l]);
        if (kk != l) {
          err++;
          // cout << " Erreur search TypeOfFE_QF3d loose point " << l <<" NbDoF=" << NbDoF <<  " m =
          // " << m << endl;
        }
      }

      if (err) {
        m++;
        w.resize(m * m * m);
        w = 0;
      } else {
        break;
      }
    }

    if (err) {
      cout << " big bug : err m==" << m << endl;
      ErrorExec("TypeOfFE_QF3d: increase  in TypeOfFE_QF3d ", 0);
      ffassert(0);
    }

    if (verbosity > 9) {
      cout << "  search TypeOfFE_QF3d   NbDoF=" << NbDoF << " m = " << m << endl;
    }
  }

  void TypeOfFE_QF3d::FB(const What_d whatd, const Mesh &Th, const Mesh3::Element &K,
                         const RdHat &PHat, RNMK_ &val) const {
    assert(val.N( ) >= 4);
    assert(val.M( ) == 1);
    int kqf = ijP(PHat);
    // wi = signe * (x - qi)/ (volume*d)
    val = 0;
    if (whatd & Fop_D0) {
      val(kqf, 0, op_id) = 1;
    }
  }

  // ---- generic 2D mesh (Mesh2) version ----
  // Port of TypeOfFE_QF2d: one degree of freedom per quadrature point, all inside the triangle; the basis
  // function of a point is the indicator of the set of the points of the reference triangle which are the
  // closest to it (through the same m x m table of the unit square as the 2D element, so that u(x,y) is the
  // same everywhere).
  class TypeOfFE_QF_Mesh2 : public GTypeOfFE< Mesh2 > {
   public:
    typedef Mesh2 Mesh;
    typedef Mesh2::Element Element;
    typedef GFElement< Mesh2 > FElement;
    typedef GQuadratureFormular< R2 > QF;
    int np, *dfon, m;
    KN< int > w;    // w(i*m+j): dof of the cell (i,j) of the m x m grid of the unit square

    static int *pdfon(int n) {
      int *p = new int[4];
      p[0] = p[1] = p[3] = 0;
      p[2] = n;    // all the dof on the triangle
      return p;
    }

    TypeOfFE_QF_Mesh2(const QF &qf)
      : GTypeOfFE< Mesh2 >(dfon = pdfon(qf.n), 1, 1, qf.n, qf.n, true, true), np(qf.n), m(2), w(m * m) {
      for (int i = 0; i < np; ++i) {
        this->PtInterpolation[i] = qf[i];
        this->pInterpolation[i] = i;
        this->cInterpolation[i] = 0;
        this->dofInterpolation[i] = i;
        this->coefInterpolation[i] = 1.;
      }

      // same search table as the old 2D element: increase m until each quadrature point finds itself
      int err = 0, iter = 0;

      while (1) {
        if (iter++ > 100) {
          break;
        }

        double dx = 1. / m, dy = 1. / m;

        for (int i = 0; i < m; ++i) {
          for (int j = 0; j < m; ++j) {
            R2 P(dx * i + dx / 2, dy * j + dy / 2);
            int k = i * m + j;
            double dd = 100000;

            for (int l = 0; l < np; ++l) {
              R2 PQ(P, this->PtInterpolation[l]);
              double dPQ = (PQ, PQ);
              if (dd > dPQ) {
                dd = dPQ;
                w[k] = l;
              }
            }
          }
        }

        err = 0;

        for (int l = 0; l < np; ++l) {
          if (ijP(this->PtInterpolation[l]) != l) {
            err++;
          }
        }

        if (err) {
          m++;
          w.resize(m * m);
          w = 0;
        } else {
          break;
        }
      }

      if (err) {
        ErrorExec("TypeOfFE_QF_Mesh2: a quadrature point is lost in the search table", 0);
      }

      if (verbosity > 9) {
        cout << "  search TypeOfFE_QF_Mesh2   NbDoF=" << np << " m = " << m << endl;
      }
    }

    ~TypeOfFE_QF_Mesh2( ) { delete[] dfon; }

    int ijP(const R2 &P) const {
      int i = P.x * m;
      int j = P.y * m;

      i = std::max(0, std::min(i, m - 1));
      j = std::max(0, std::min(j, m - 1));
      return w(i * m + j);
    }

    void FB(const What_d whatd, const Mesh &, const Element &, const RdHat &PHat, RNMK_ &val) const {
      assert(val.N( ) >= np);
      assert(val.M( ) == 1);
      val = 0;    // piecewise constant: all the derivatives are zero
      if (whatd & Fop_D0) {
        val(ijP(PHat), 0, op_id) = 1;
      }
    }
  };
}    // namespace Fem2D
// generic 2D mesh (mesh2): the mesh2 versions of the elements built at run time (FiniteElement2d fe(qf);)
static map< Fem2D::TypeOfFE *, Fem2D::GTypeOfFE< Fem2D::Mesh2 > * > &RunTimeQF_Mesh2( ) {
  static map< Fem2D::TypeOfFE *, Fem2D::GTypeOfFE< Fem2D::Mesh2 > * > m;
  return m;
}

Fem2D::TypeOfFE **EFQF2(Fem2D::TypeOfFE **ppef, const GQuadratureFormular< R2 > *qf) {
  Fem2D::TypeOfFE_QF2d *FEqf = new Fem2D::TypeOfFE_QF2d(qf);

  *ppef = FEqf;
  // generic 2D mesh (mesh2): the mesh2 version of the new element, registered with the pointer of the 2D
  // element (never deleted: a fespace on a mesh2 can still use it after the end of the FiniteElement2d variable)
  Fem2D::GTypeOfFE< Fem2D::Mesh2 > *FEqf2 = new Fem2D::TypeOfFE_QF_Mesh2(*qf);
  AddNewFEMesh2(FEqf, FEqf2);
  RunTimeQF_Mesh2( )[FEqf] = FEqf2;
  return ppef;
}

// cast of a FiniteElement2d variable to the element of the generic 2D mesh:  fespace Vh2(Th2, fe);
// (the language does not chain the two casts FiniteElement2d -> 2D element -> mesh2 element)
static AnyType FiniteElement2dtoMesh2(Stack, const AnyType &b) {
  Fem2D::TypeOfFE **ppef = GetAny< Fem2D::TypeOfFE ** >(b);
  Fem2D::GTypeOfFE< Fem2D::Mesh2 > *tfe2 = 0;

  if (ppef && *ppef) {
    map< Fem2D::TypeOfFE *, Fem2D::GTypeOfFE< Fem2D::Mesh2 > * >::const_iterator i = RunTimeQF_Mesh2( ).find(*ppef);
    if (i != RunTimeQF_Mesh2( ).end( )) {
      tfe2 = i->second;
    }
  }

  if (tfe2 == 0) {
    ExecError(" FiniteElement2d: the finite element is not set, no cast to the generic 2D mesh (mesh2) ");
  }

  return tfe2;
}

Fem2D::TypeOfFE3 **EFQF3(Fem2D::TypeOfFE3 **const ppef, const GQuadratureFormular< R3 > *qf) {
  Fem2D::TypeOfFE_QF3d *FEqf = new Fem2D::TypeOfFE_QF3d(*qf);

  *ppef = FEqf;
  return ppef;
}

extern mylex *zzzfff;
static void finit( ) {    // equivalent2d  3d EFQF
  typedef Fem2D::TypeOfFE *pEF2d;
  typedef Fem2D::TypeOfFE3 *pEF3d;
  using namespace Fem2D;
  // link with FreeFem++
  static TypeOfFE_QF2d TypeOfFE_QF2d1(&QuadratureFormular_T_1);
  static TypeOfFE_QF2d TypeOfFE_QF2d2(&QuadratureFormular_T_2);
  static TypeOfFE_QF2d TypeOfFE_QF2d5(&QuadratureFormular_T_5);
  static TypeOfFE_QF2d TypeOfFE_QF2d7(&QuadratureFormular_T_7);
  static TypeOfFE_QF2d TypeOfFE_QF2d9(&QuadratureFormular_T_9);
  static TypeOfFE_QF3d TypeOfFE_QF3d1(QuadratureFormular_Tet_1);
  static TypeOfFE_QF3d TypeOfFE_QF3d2(QuadratureFormular_Tet_2);
  static TypeOfFE_QF3d TypeOfFE_QF3d5(QuadratureFormular_Tet_5);
  static AddNewFE AddNewFE_QF2d1("FEQF1", &TypeOfFE_QF2d1);
  static AddNewFE AddNewFE_QF2d2("FEQF2", &TypeOfFE_QF2d2);
  static AddNewFE AddNewFE_QF2d5("FEQF5", &TypeOfFE_QF2d5);
  static AddNewFE AddNewFE_QF2d7("FEQF7", &TypeOfFE_QF2d7);
  static AddNewFE AddNewFE_QF2d9("FEQF9", &TypeOfFE_QF2d9);
  static AddNewFE AddNewFE_QF2ddef("FEQF", &TypeOfFE_QF2d5);
  static AddNewFE3 AddNewFE_QF3d1("FEQF13d", &TypeOfFE_QF3d1);
  static AddNewFE3 AddNewFE_QF3d2("FEQF23d", &TypeOfFE_QF3d2);
  static AddNewFE3 AddNewFE_QF3d5("FEQF53d", &TypeOfFE_QF3d5);
  static AddNewFE3 AddNewFE_QF3ddef("FEQF3d", &TypeOfFE_QF3d5);
  // ---- generic 2D mesh (Mesh2) version ---- (FEQF is FEQF5: same 2D element, so one registration)
  static TypeOfFE_QF_Mesh2 TypeOfFE_QF_Mesh2_1(QuadratureFormular_T_1);
  static TypeOfFE_QF_Mesh2 TypeOfFE_QF_Mesh2_2(QuadratureFormular_T_2);
  static TypeOfFE_QF_Mesh2 TypeOfFE_QF_Mesh2_5(QuadratureFormular_T_5);
  static TypeOfFE_QF_Mesh2 TypeOfFE_QF_Mesh2_7(QuadratureFormular_T_7);
  static TypeOfFE_QF_Mesh2 TypeOfFE_QF_Mesh2_9(QuadratureFormular_T_9);
  static AddNewFEMesh2 AddNewFE_QF_Mesh2_1(&TypeOfFE_QF2d1, &TypeOfFE_QF_Mesh2_1);
  static AddNewFEMesh2 AddNewFE_QF_Mesh2_2(&TypeOfFE_QF2d2, &TypeOfFE_QF_Mesh2_2);
  static AddNewFEMesh2 AddNewFE_QF_Mesh2_5(&TypeOfFE_QF2d5, &TypeOfFE_QF_Mesh2_5);
  static AddNewFEMesh2 AddNewFE_QF_Mesh2_7(&TypeOfFE_QF2d7, &TypeOfFE_QF_Mesh2_7);
  static AddNewFEMesh2 AddNewFE_QF_Mesh2_9(&TypeOfFE_QF2d9, &TypeOfFE_QF_Mesh2_9);


  Dcl_Type< pEF2d * >(::InitializePtr< pEF2d >, ::DeletePtr< pEF2d >);
  if (verbosity > 9) {
    cout << "\n add FE2d\n";
  }

  zzzfff->Add("FiniteElement2d", atype< pEF2d * >( ));
  map_type[typeid(pEF2d).name( )]->AddCast(new E_F1_funcT< pEF2d, pEF2d * >(UnRef< pEF2d >));
  TheOperators->Add("<-",
                    new OneOperator2< pEF2d *, pEF2d *, const GQuadratureFormular< R2 > * >(EFQF2));
  // generic 2D mesh (mesh2): fespace Vh2(Th2, fe); with a FiniteElement2d variable
  typedef Fem2D::GTypeOfFE< Fem2D::Mesh2 > *pEF2dMesh2;
  map_type[typeid(pEF2dMesh2).name( )]->AddCast(new E_F1_funcT< pEF2dMesh2, pEF2d * >(FiniteElement2dtoMesh2));

  Dcl_Type< pEF3d * >(::InitializePtr< pEF3d >, ::DeletePtr< pEF3d >);
  if (verbosity > 9) {
    cout << "\n add FE3d\n";
  }

  zzzfff->Add("FiniteElement3d", atype< pEF3d * >( ));
  map_type[typeid(pEF3d).name( )]->AddCast(new E_F1_funcT< pEF3d, pEF3d * >(UnRef< pEF3d >));
  TheOperators->Add("<-",
                    new OneOperator2< pEF3d *, pEF3d *, const GQuadratureFormular< R3 > * >(EFQF3));
}

LOADFUNC(finit);    // une variable globale qui serat construite  au chargement dynamique

// --- fin --
