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

// Attention probleme de numerotation des inconnues
// -------------------------------------------------
// dans freefem, il y a un noeud par objets  sommet, arete, element.
// et donc la numerotation des dl dans l'element depend
// de l'orientation des aretes
//
/// ---------------------------------------------------------------
namespace Fem2D {
  // ------ P4dc  Hierarchical (just remove P1 node of the P2 finite element)  --------
  class TypeOfFE_P4dcLagrange : public TypeOfFE {
   public:
    static const int k = 4;
    static const int ndf = (k + 2) * (k + 1) / 2;
    static int Data[];
    static double Pi_h_coef[];
    static const int nn[15][4];
    static const int aa[15][4];
    static const int ff[15];
    static const int il[15];
    static const int jl[15];
    static const int kl[15];
    static const R2 G;
    static const R cshrink;
    static const R cshrink1;
    // (1 -1/3)*
    static R2 Shrink(const R2 &P) { return (P - G) * cshrink + G; }

    static R2 Shrink1(const R2 &P) { return (P - G) * cshrink1 + G; }

    TypeOfFE_P4dcLagrange( ) : TypeOfFE(3 + 3 * 3 + 3, 1, Data, 4, 1, 15, 15, Pi_h_coef) {
      static const R2 Pt[15] = {R2(0 / 4., 0 / 4.), R2(4 / 4., 0 / 4.), R2(0 / 4., 4 / 4.),
                                R2(3 / 4., 1 / 4.), R2(2 / 4., 2 / 4.), R2(1 / 4., 3 / 4.),
                                R2(0 / 4., 3 / 4.), R2(0 / 4., 2 / 4.), R2(0 / 4., 1 / 4.),
                                R2(1 / 4., 0 / 4.), R2(2 / 4., 0 / 4.), R2(3 / 4., 0 / 4.),
                                R2(1 / 4., 2 / 4.), R2(2 / 4., 1 / 4.), R2(1 / 4., 1 / 4.)};

      for (int i = 0; i < NbDoF; i++) {
        pij_alpha[i] = IPJ(i, i, 0);
        P_Pi_h[i] = Shrink(Pt[i]);
      }

      // 3,4,5, 6,7,8, 9,10,11,
    }

    void FB(const bool *whatd, const Mesh &Th, const Triangle &K, const RdHat &PHat,
            RNMK_ &val) const;
  };

  const R2 TypeOfFE_P4dcLagrange::G(1. / 3., 1. / 3.);
  const R TypeOfFE_P4dcLagrange::cshrink = 1 - 1e-2;
  const R TypeOfFE_P4dcLagrange::cshrink1 = 1. / TypeOfFE_P4dcLagrange::cshrink;

  // on what     nu df on node node of df
  int TypeOfFE_P4dcLagrange::Data[] = {
    6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6,  6,  6,  6,  6,    // the support number  of the node of the df
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14,    // the number of the df on  the node
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,  0,  0,  0,  0,     // the node of the df
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,  0,  0,  0,  0,     // the df come from which FE (generaly 0)
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14,    // which are de df on sub FE
    0,    // for each compontant $j=0,N-1$ it give the sub FE associated

    0, 15};
  double TypeOfFE_P4dcLagrange::Pi_h_coef[] = {1., 1., 1., 1., 1., 1., 1., 1.,
                                               1., 1., 1., 1., 1., 1., 1.};
  void TypeOfFE_P4dcLagrange::FB(const bool *whatd, const Mesh &, const Triangle &K,
                                 const RdHat &PHat, RNMK_ &val) const {
    R2 P = Shrink1(PHat);
    R2 A(K[0]), B(K[1]), C(K[2]);
    R l0 = 1. - P.x - P.y, l1 = P.x, l2 = P.y;
    R L[3] = {l0 * k, l1 * k, l2 * k};

    throwassert(val.N( ) >= 14);
    throwassert(val.M( ) == 1);
    // Attention il faut renumeroter les fonction de bases
    // car dans freefem++, il y a un node par sommet, arete or element
    // et la numerotation naturelle  mais 2 noud pas arete
    // donc p est la perumation
    // echange de numerotation si les arete sont dans le mauvais sens
    int p[15] = {};

    for (int i = 0; i < 15; ++i) {
      p[i] = i;
    }

    // if(K.EdgeOrientation(0) <0) Exchange(p[3],p[5]);// 3,4
    // if(K.EdgeOrientation(1) <0) Exchange(p[6],p[8]);// 5,6
    // if(K.EdgeOrientation(2) <0) Exchange(p[9],p[11]);// 7,8
    // cout << KN_<int>(p,10) <<endl;
    val = 0;
    /*
     * //  les fonction de base du Pk Lagrange sont
     * //
     * //
     */
    // --

    if (whatd[op_id]) {
      RN_ f0(val('.', 0, op_id));

      for (int df = 0; df < ndf; df++) {
        int pdf = p[df];
        R f = 1. / ff[df];

        for (int i = 0; i < k; ++i) {
          f *= L[nn[df][i]] - aa[df][i];
        }

        f0[pdf] = f;
      }
    }

    if (whatd[op_dx] || whatd[op_dy] || whatd[op_dxx] || whatd[op_dyy] || whatd[op_dxy]) {
      R ks = k * cshrink1;
      R2 D[] = {K.H(0) * ks, K.H(1) * ks, K.H(2) * ks};
      if (whatd[op_dx] || whatd[op_dy]) {
        for (int df = 0; df < ndf; df++) {
          int pdf = p[df];
          R fx = 0., fy = 0., f = 1. / ff[df];

          for (int i = 0; i < k; ++i) {
            int n = nn[df][i];
            R Ln = L[n] - aa[df][i];
            fx = fx * Ln + f * D[n].x;
            fy = fy * Ln + f * D[n].y;
            f = f * Ln;
          }

          if (whatd[op_dx]) {
            val(pdf, 0, op_dx) = fx;
          }

          if (whatd[op_dy]) {
            val(pdf, 0, op_dy) = fy;
          }
        }
      }

      if (whatd[op_dyy] || whatd[op_dxy] || whatd[op_dxx]) {
        for (int df = 0; df < ndf; df++) {
          int pdf = p[df];
          R fx = 0., fy = 0., f = 1. / ff[df];
          R fxx = 0., fyy = 0., fxy = 0.;

          for (int i = 0; i < k; ++i) {
            int n = nn[df][i];
            R Ln = L[n] - aa[df][i];
            fxx = fxx * Ln + 2. * fx * D[n].x;
            fyy = fyy * Ln + 2. * fy * D[n].y;
            fxy = fxy * Ln + fx * D[n].y + fy * D[n].x;
            fx = fx * Ln + f * D[n].x;
            fy = fy * Ln + f * D[n].y;
            f = f * Ln;
          }

          if (whatd[op_dxx]) {
            val(pdf, 0, op_dxx) = fxx;
          }

          if (whatd[op_dyy]) {
            val(pdf, 0, op_dyy) = fyy;
          }

          if (whatd[op_dxy]) {
            val(pdf, 0, op_dxy) = fxy;
          }
        }
      }
    }
  }

#include "Element_P4dc.hpp"

  // link with FreeFem++
  static TypeOfFE_P4dcLagrange P4dcLagrangeP4dc;
  // a static variable to add the finite element to freefem++
  static AddNewFE P4dcLagrange("P4dc", &P4dcLagrangeP4dc);
// ---- generic 2D mesh (Mesh2) version ----
// P4dc discontinuous Lagrange finite element on the generic 2D mesh (mesh2)
// port of TypeOfFE_P4dcLagrange (plugin/seq/Element_P4dc.cpp, old 2D kernel) to GTypeOfFE<Mesh2>
// same local numbering of the 15 dof (order of the nodes of P4: vertices, edges, interior, no exchange with
// the orientation of the edges), all the dof on the triangle, same shrink of the nodes towards the barycenter
// (factor 1 - 1e-2).  Not TypeOfFE_LagrangeDC<Mesh2>(4, 0.001) of PkLagrange.hpp: other order of the dof
// and other shrink.
  class TypeOfFE_P4dc_Mesh2 : public GTypeOfFE< Mesh2 > {
   public:
    typedef Mesh2 Mesh;
    typedef Mesh2::Element Element;
    typedef GFElement< Mesh2 > FElement;
    typedef Mesh::RdHat RdHat;
    typedef Mesh::Rd Rd;

    static const int kp = 4;                             // degree
    static const int ndf = (kp + 2) * (kp + 1) / 2;      // 15
    static const int nn[ndf][kp];
    static const int aa[ndf][kp];
    static const int ff[ndf];
    static const int pp[3][ndf];

    static R2 G( ) { return R2(1. / 3., 1. / 3.); }
    static R cshrink( ) { return 1. - 1e-2; }
    static R cshrink1( ) { return 1. / cshrink( ); }
    static R2 Shrink(const R2 &P) { return (P - G( )) * cshrink( ) + G( ); }
    static R2 Shrink1(const R2 &P) { return (P - G( )) * cshrink1( ) + G( ); }

    static const int *dfon( ) {
      static const int d[4] = {0, 0, ndf, 0};    // all the dof in the triangle
      return d;
    }

    TypeOfFE_P4dc_Mesh2( ) : GTypeOfFE< Mesh2 >(dfon( ), 1, 4, true, true) {
      int n = this->NbDoF;
      ffassert(n == ndf);
      const double cc = 1. / kp;
      RdHat *Pt = this->PtInterpolation;
      for (int i = 0; i < ndf; ++i) {
        Pt[i] = Shrink(RdHat(cc * pp[1][i], cc * pp[2][i]));
      }
      for (int i = 0; i < n; i++) {
        this->pInterpolation[i] = i;
        this->cInterpolation[i] = 0;
        this->dofInterpolation[i] = i;
        this->coefInterpolation[i] = 1.;
      }
    }

    void FB(const What_d whatd, const Mesh &Th, const Element &K, const RdHat &PHat,
            RNMK_ &val) const;
  };

  const int TypeOfFE_P4dc_Mesh2::nn[15][4] = {
    {0, 0, 0, 0}, {1, 1, 1, 1}, {2, 2, 2, 2}, {1, 1, 1, 2}, {1, 1, 2, 2},
    {1, 2, 2, 2}, {0, 2, 2, 2}, {0, 0, 2, 2}, {0, 0, 0, 2}, {0, 0, 0, 1},
    {0, 0, 1, 1}, {0, 1, 1, 1}, {0, 1, 2, 2}, {0, 1, 1, 2}, {0, 0, 1, 2}};
  const int TypeOfFE_P4dc_Mesh2::aa[15][4] = {
    {0, 1, 2, 3}, {0, 1, 2, 3}, {0, 1, 2, 3}, {0, 1, 2, 0}, {0, 1, 0, 1},
    {0, 0, 1, 2}, {0, 0, 1, 2}, {0, 1, 0, 1}, {0, 1, 2, 0}, {0, 1, 2, 0},
    {0, 1, 0, 1}, {0, 0, 1, 2}, {0, 0, 0, 1}, {0, 0, 1, 0}, {0, 1, 0, 0}};
  const int TypeOfFE_P4dc_Mesh2::ff[15] = {24, 24, 24, 6, 4, 6, 6, 4, 6, 6, 4, 6, 2, 2, 2};
  // barycentric coordinates (times kp) of the nodes
  const int TypeOfFE_P4dc_Mesh2::pp[3][15] = {{4, 0, 0, 0, 0, 0, 1, 2, 3, 3, 2, 1, 1, 1, 2},
                                            {0, 4, 0, 3, 2, 1, 0, 0, 0, 1, 2, 3, 1, 2, 1},
                                            {0, 0, 4, 1, 2, 3, 3, 2, 1, 0, 0, 0, 2, 1, 1}};

  void TypeOfFE_P4dc_Mesh2::FB(const What_d whatd, const Mesh &, const Element &K, const RdHat &PHat1,
                             RNMK_ &val) const {
    R2 PHat = Shrink1(PHat1);
    R L[3] = {(1. - PHat.x - PHat.y) * kp, PHat.x * kp, PHat.y * kp};

    throwassert(val.N( ) >= ndf);
    throwassert(val.M( ) == 1);
    val = 0;

    if (whatd & Fop_D0) {
      RN_ f0(val('.', 0, op_id));
      for (int df = 0; df < ndf; df++) {
        R f = 1. / ff[df];
        for (int i = 0; i < kp; ++i) {
          f *= L[nn[df][i]] - aa[df][i];
        }
        f0[df] = f;
      }
    }

    if (whatd & (Fop_D1 | Fop_D2)) {
      R2 D[3];
      K.Gradlambda(D);
      const R ks = kp * cshrink1( );
      D[0] *= ks;
      D[1] *= ks;
      D[2] *= ks;
      for (int df = 0; df < ndf; df++) {
        int pdf = df;
        R fx = 0., fy = 0., f = 1. / ff[df];
        R fxx = 0., fyy = 0., fxy = 0.;

        for (int i = 0; i < kp; ++i) {
          int n = nn[df][i];
          R Ln = L[n] - aa[df][i];
          fxx = fxx * Ln + 2. * fx * D[n].x;
          fyy = fyy * Ln + 2. * fy * D[n].y;
          fxy = fxy * Ln + fx * D[n].y + fy * D[n].x;
          fx = fx * Ln + f * D[n].x;
          fy = fy * Ln + f * D[n].y;
          f = f * Ln;
        }

        if (whatd & Fop_dx) {
          val(pdf, 0, op_dx) = fx;
        }
        if (whatd & Fop_dy) {
          val(pdf, 0, op_dy) = fy;
        }
        if (whatd & Fop_dxx) {
          val(pdf, 0, op_dxx) = fxx;
        }
        if (whatd & Fop_dyy) {
          val(pdf, 0, op_dyy) = fyy;
        }
        if (whatd & Fop_dxy) {
          val(pdf, 0, op_dxy) = fxy;
        }
      }
    }
  }

  static TypeOfFE_P4dc_Mesh2 P4dc_Mesh2;
  static AddNewFEMesh2 Reg_P4dc_Mesh2(&P4dcLagrangeP4dc, &P4dc_Mesh2);    // fespace Vh(Th2, P4dc) on a mesh2
}    // namespace Fem2D

// --- fin --
