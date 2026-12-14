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
// P1dcnc, P1bdcnc and P1bnc finite elements on a 2D mesh (triangles)
//   P1dcnc  : P1, 3 dof = values at the middle of the edges (dof i on the edge i, opposite to the vertex i),
//             all the dof on the triangle (fully discontinuous)
//   P1bdcnc : the same + the cubic bubble, 4th dof = value at the barycenter, all the dof on the triangle
//   P1bnc   : P1 nonconforming (1 dof per edge, value at the middle) + the cubic bubble (1 dof in the triangle)
// basis functions: 1 - 2 lambda_i (- lb / 3 with the bubble), lb = 27 lambda_0 lambda_1 lambda_2
// The second derivatives are computed (zero for P1dcnc, the ones of the bubble for the 2 others); the elements
// of the old 2D mesh did not have them (P1dcnc returned dy, the 2 others stopped on an assertion).
  class TypeOfFE_P1ncdc_Mesh2 : public GTypeOfFE< Mesh2 > {
   public:
    typedef Mesh2 Mesh;
    typedef Mesh2::Element Element;
    typedef GFElement< Mesh2 > FElement;
    typedef Mesh::RdHat RdHat;
    typedef Mesh::Rd Rd;

    const bool bubble;

    struct A4 {
      int dfon[4];
      // onedge: number of dof on each edge, ontria: number of dof in the triangle
      A4(int onedge, int ontria) {
        dfon[0] = 0;
        dfon[1] = onedge;
        dfon[2] = ontria;
        dfon[3] = 0;
      }
      operator const int *( ) const { return dfon; }
    };

    // nsub: subdivision for the plot (as the old element); discon: no dof shared between the triangles
    TypeOfFE_P1ncdc_Mesh2(int onedge, int ontria, int nsub, bool discon)
      : GTypeOfFE< Mesh2 >(A4(onedge, ontria), 1, nsub, true, discon),
        bubble(3 * onedge + ontria == 4) {
      const R2 Pt[] = {R2(0.5, 0.5), R2(0.0, 0.5), R2(0.5, 0.0), R2(1. / 3., 1. / 3.)};
      ffassert(this->NbDoF == (bubble ? 4 : 3));
      for (int i = 0; i < this->NbDoF; i++) {
        this->PtInterpolation[i] = Pt[i];
        this->pInterpolation[i] = i;
        this->cInterpolation[i] = 0;
        this->dofInterpolation[i] = i;
        this->coefInterpolation[i] = 1.;
      }
    }

    void FB(const What_d whatd, const Mesh &Th, const Element &K, const RdHat &PHat,
            RNMK_ &val) const {
      // first the element of the old 2D mesh, verbatim (same floating-point operations)
      if (!bubble) {
    // const Element & K(FE.T);
    R2 A(K[0]), B(K[1]), C(K[2]);
    // l1(  cshrink1*(cshrink*((1,0)-G)+G)-G)+G  = 1
    R l0 = 1 - PHat.x - PHat.y, l1 = PHat.x, l2 = PHat.y;

    if (val.N( ) < 3) {
      throwassert(val.N( ) >= 3);
    }

    throwassert(val.M( ) == 1);

    val = 0;
    if ((whatd & Fop_id)) {
      RN_ f0(val('.', 0, 0));
      f0[0] = 1 - l0 * 2;
      f0[1] = 1 - l1 * 2;
      f0[2] = 1 - l2 * 2;
    }

    if ((whatd & Fop_dx) || (whatd & Fop_dy)) {
      R2 Dl0(K.H(0)), Dl1(K.H(1)), Dl2(K.H(2));
      if ((whatd & Fop_dx)) {
        RN_ f0x(val('.', 0, op_dx));
        f0x[0] = -Dl0.x * 2;
        f0x[1] = -Dl1.x * 2;
        f0x[2] = -Dl2.x * 2;
      }

      if ((whatd & Fop_dy)) {
        RN_ f0y(val('.', 0, op_dy));
        f0y[0] = -Dl0.y * 2;
        f0y[1] = -Dl1.y * 2;
        f0y[2] = -Dl2.y * 2;
      }
    }
  }
      else {
  // const Element & K(FE.T);
  R2 A(K[0]), B(K[1]), C(K[2]);
  // l1(  cshrink1*(cshrink*((1,0)-G)+G)-G)+G  = 1
  R l0 = 1 - PHat.x - PHat.y, l1 = PHat.x, l2 = PHat.y;
  R lb = 27*l0*l1*l2;
  R clb = (1-2./3.);
  if (val.N( ) < 4) {
    throwassert(val.N( ) >= 4);
  }

  throwassert(val.M( ) == 1);

  val = 0;
  if ((whatd & Fop_id)) {
    RN_ f0(val('.', 0, 0));
    f0[0] = 1 - l0 * 2 - clb*lb;
    f0[1] = 1 - l1 * 2 - clb*lb;
    f0[2] = 1 - l2 * 2 - clb*lb ;
    f0[3] = lb;
  }

  if ((whatd & Fop_dx) || (whatd & Fop_dy)) {
    R2 Dl0(K.H(0)), Dl1(K.H(1)), Dl2(K.H(2));
      R2 Dlb = 27.*(Dl0*l1*l2 +l0*Dl1*l2 +l0*l1*Dl2);
    if ((whatd & Fop_dx)) {
      RN_ f0x(val('.', 0, op_dx));
        f0x[0] = -Dl0.x * 2 - clb*Dlb.x;
        f0x[1] = -Dl1.x * 2 - clb*Dlb.x;
        f0x[2] = -Dl2.x * 2 - clb*Dlb.x;
        f0x[3] = Dlb.x;
    }

    if ((whatd & Fop_dy)) {
      RN_ f0y(val('.', 0, op_dy));
        f0y[0] = -Dl0.y * 2 - clb*Dlb.y;
        f0y[1] = -Dl1.y * 2 - clb*Dlb.y;
        f0y[2] = -Dl2.y * 2 - clb*Dlb.y;
        f0y[3] = Dlb.y;
    }
  }
}
      if (bubble && (whatd & Fop_D2)) {
        // second derivatives of the bubble (the old element does not have them)
        R l[3] = {1. - PHat.x - PHat.y, PHat.x, PHat.y};
        const R clb = 1. / 3.;
        R2 Dl[3];
        K.Gradlambda(Dl);

          // second derivatives of the bubble (the P1 part has none)
          R lbxx = 0., lbxy = 0., lbyy = 0.;
          for (int i = 0; i < 3; ++i) {
            int j = (i + 1) % 3, k = (i + 2) % 3;
            lbxx += 27. * l[i] * 2. * Dl[j].x * Dl[k].x;
            lbyy += 27. * l[i] * 2. * Dl[j].y * Dl[k].y;
            lbxy += 27. * l[i] * (Dl[j].x * Dl[k].y + Dl[j].y * Dl[k].x);
          }
          if (whatd & Fop_dxx) {
            RN_ fxx(val('.', 0, op_dxx));
            fxx[0] = fxx[1] = fxx[2] = -clb * lbxx;
            fxx[3] = lbxx;
          }
          if (whatd & Fop_dyy) {
            RN_ fyy(val('.', 0, op_dyy));
            fyy[0] = fyy[1] = fyy[2] = -clb * lbyy;
            fyy[3] = lbyy;
          }
          if (whatd & Fop_dxy) {
            RN_ fxy(val('.', 0, op_dxy));
            fxy[0] = fxy[1] = fxy[2] = -clb * lbxy;
            fxy[3] = lbxy;
          }
        }
    }

    // point evaluation with the formulas of the old elements (not the generic sum over the basis functions)
    R operator( )(const FElement &K, const RdHat &PHat, const KN_< R > &u, int componante, int op) const {
      if (op > 2) return GTypeOfFE< Mesh2 >::operator( )(K, PHat, u, componante, op);
      if (!bubble) {
    R u0(u(K(0))), u1(u(K(1))), u2(u(K(2)));
    R r = 0;

    if (op == 0) {
      R l0 = 1 - PHat.x - PHat.y, l1 = PHat.x, l2 = PHat.y;
      R ll0 = 1 - l0 * 2, ll1 = 1 - l1 * 2, ll2 = 1 - l2 * 2;
      r = u0 * ll0 + u1 * ll1 + ll2 * u2;
    } else {
      const Element &T = K.T;
      R2 D0 = T.H(0), D1 = T.H(1), D2 = T.H(2);
      if (op == 1) {
        r = -(D0.x * u0 + D1.x * u1 + D2.x * u2) * 2;
      } else if (op == 2) {
        r = -(D0.y * u0 + D1.y * u1 + D2.y * u2) * 2;
      }
    }

    return r;
  }
      else {
  R u0(u(K(0))), u1(u(K(1))), u2(u(K(2))),u3(u(K(3)));
//    cout << " U " << u0 << " " << u1 << " " << u2 << " "<< u3 << endl;
  R r = 0;
  R l0 = 1 - PHat.x - PHat.y, l1 = PHat.x, l2 = PHat.y;
  R lb = 27*l0*l1*l2;
    
  R llb = lb * 1./3;
  if (op == 0) {
    R ll0 = 1 - l0 * 2 -llb , ll1 = 1 - l1 * 2 -llb , ll2 = 1 - l2 * 2 -llb ;
      r = u0 * ll0 + u1 * ll1 + ll2 * u2 + lb * u3 ;
  } else {
    const Element &T = K.T;
    R2 D0 = T.H(0), D1 = T.H(1), D2 = T.H(2);
    R2 Dlb = 27.*(D0*l1*l2 +l0*D1*l2 +l0*l1*D2);

    if (op == 1) {
      r = -(D0.x * u0 + D1.x * u1 + D2.x * u2) * 2 + (-(u0+u1+u2)/3.+u3)*Dlb.x  ;
    } else if(op == 2) {
      r = -(D0.y * u0 + D1.y * u1 + D2.y * u2) * 2 + (-(u0+u1+u2)/3.+u3)*Dlb.y  ;
    }
    
  }

  return r;
}
    }
  };

  static TypeOfFE_P1ncdc_Mesh2 P1dcnc_Mesh2(0, 3, 2, true);
  static TypeOfFE_P1ncdc_Mesh2 P1bdcnc_Mesh2(0, 4, 4, true);
  static TypeOfFE_P1ncdc_Mesh2 P1bnc_Mesh2(1, 1, 4, false);
  // link with FreeFem++: the names P1dcnc, P1bdcnc, P1bnc
  static AddNewFE Reg_P1dcnc_Mesh2("P1dcnc", &P1dcnc_Mesh2);    // the name P1dcnc and its 2D element
  static AddNewFE Reg_P1bdcnc_Mesh2("P1bdcnc", &P1bdcnc_Mesh2);    // the name P1bdcnc and its 2D element
  static AddNewFE Reg_P1bnc_Mesh2("P1bnc", &P1bnc_Mesh2);    // the name P1bnc and its 2D element
}    // namespace Fem2D

// --- fin --
