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
  // P3dc discontinuous Lagrange finite element on a 2D mesh (triangles)
  // local numbering of the 10 dof: order of the nodes of P3 (vertices, edges, interior; no exchange with the
  // orientation of the edges), all the dof on the triangle, nodes shrunk towards the barycenter (factor 1 - 1e-2).
  // Not TypeOfFE_LagrangeDC<Mesh2>(3, 0.001) of PkLagrange.hpp: other order of the dof and other shrink.
  class TypeOfFE_P3dc_Mesh2 : public GTypeOfFE< Mesh2 > {
   public:
    typedef Mesh2 Mesh;
    typedef Mesh2::Element Element;
    typedef GFElement< Mesh2 > FElement;
    typedef Mesh::RdHat RdHat;
    typedef Mesh::Rd Rd;

    static const int kp = 3;                             // degree (4 subdivisions for the plot)
    static const int ndf = (kp + 2) * (kp + 1) / 2;      // 10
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

    TypeOfFE_P3dc_Mesh2( ) : GTypeOfFE< Mesh2 >(dfon( ), 1, 4, true, true) {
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

#include "Element_P3dc.hpp"    // the tables nn, aa, ff, pp of the element

  void TypeOfFE_P3dc_Mesh2::FB(const What_d whatd, const Mesh &, const Element &K, const RdHat &PHat1,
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
      if (whatd & Fop_D1) {    // dx, dy
        for (int df = 0; df < ndf; df++) {
          int pdf = df;
          R fx = 0., fy = 0., f = 1. / ff[df];

          for (int i = 0; i < kp; ++i) {
            int n = nn[df][i];
            R Ln = L[n] - aa[df][i];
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
        }
      }
      if (whatd & Fop_D2) {    // dxx, dyy, dxy (a loop of its own, the first derivatives alone are the common case)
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
  }

  static TypeOfFE_P3dc_Mesh2 P3dc_Mesh2;
  static AddNewFE Reg_P3dc_Mesh2("P3dc", &P3dc_Mesh2);    // the name P3dc and its 2D element
}    // namespace Fem2D

// --- fin --
