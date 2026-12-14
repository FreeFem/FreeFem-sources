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
  // P1edge ... P5edge and P0edgedc ... P5edgedc on a 2D mesh (triangles): finite elements living on the edges
  // (one class, dc = discontinuous version: all the dof belong to the triangle).
  // On each edge: polynomial of degree k of the parameter of the edge, the dof are the values at the k+1 Gauss-
  // Legendre points of the edge, sorted along the ORIENTED edge (K.EdgeOrientation), so that the two triangles
  // of an edge see the same dof. Inside the triangle, the function of the closest edge e (smallest barycentric
  // coordinate l_e) is extended by the parameter xe = l_{e0} / (1 - l_e).
  // Derivatives: the tangential derivatives along the edge (gradient = du/dt t, hessian = d2u/dt2 t t^T).
  class TypeOfFE_PkEdge_Mesh2 : public GTypeOfFE< Mesh2 > {
   public:
    typedef Mesh2 Mesh;
    typedef Mesh2::Element Element;
    typedef GFElement< Mesh2 > FElement;
    const int k;      // degree of the polynomials on an edge
    const int npe;    // number of points (dof) on an edge
    const int ndf;    // number of dof of the triangle
    const bool dc;    // true: all the dof belong to the triangle (discontinuous version)
    int *dfon;
    KN< R > X;        // Gauss-Legendre points of [0,1], sorted

    static int *pdfon(int npe, bool dc) {
      int *p = new int[4];
      p[0] = p[3] = 0;
      p[1] = dc ? 0 : npe;        // npe dof per edge
      p[2] = dc ? 3 * npe : 0;    // or 3 npe dof on the triangle, same local numbering
      return p;
    }

    TypeOfFE_PkEdge_Mesh2(int kk, bool ddc)
      // nbsubdivision as in the old 2D classes (-k for the continuous one, -2 for the dc one): only plot reads it
      : GTypeOfFE< Mesh2 >(dfon = pdfon(kk + 1, ddc), 1, ddc ? -2 : -kk, 6 * (kk + 1), 3 * (kk + 1), false, true), k(kk),
        npe(kk + 1), ndf(3 * npe), dc(ddc), X(npe) {
      const QuadratureFormular1d QF(-1 + 2 * npe, npe, GaussLegendre(npe), true);

      for (int i = 0; i < npe; ++i) {
        X[i] = QF[i].x;
      }

      HeapSort((R *)X, npe);
      ffassert(this->NbDoF == ndf);
      // dof i = e*npe + j: the value at the j-th point of the oriented edge e, which is the point i or the
      // mirror point ii of the edge of the reference triangle: two coefficients (1,0) or (0,1), chosen in set()
      const R2 Phat[3] = {R2(0., 0.), R2(1., 0.), R2(0., 1.)};
      int kkk = 0;

      for (int i = 0; i < ndf; i++) {
        int e = i / npe;
        int j = i % npe;
        int ii = e * npe + npe - j - 1;
        R2 A(Phat[Element::nvedge[e][0]]);
        R2 B(Phat[Element::nvedge[e][1]]);
        this->PtInterpolation[i] = A * (1. - X[j]) + B * (X[j]);    // X=0 => A  X=1 => B
        this->pInterpolation[kkk] = i;
        this->cInterpolation[kkk] = 0;
        this->dofInterpolation[kkk] = i;
        this->coefInterpolation[kkk] = 0.;
        kkk++;
        this->pInterpolation[kkk] = ii;
        this->cInterpolation[kkk] = 0;
        this->dofInterpolation[kkk] = i;
        this->coefInterpolation[kkk] = 0.;
        kkk++;
      }
    }

    ~TypeOfFE_PkEdge_Mesh2( ) { delete[] dfon; }

    void set(const Mesh &, const Element &K, InterpolationMatrix< RdHat > &M, int ocoef, int, int *) const {
      int kkk = ocoef;

      for (int e = 0; e < 3; ++e) {
        // the parameter of the dof goes from the second vertex of the edge to the first one if the orientation
        // is positive (xe = l_{e0}): the point of the dof j is then the mirror point
        int i0 = (K.EdgeOrientation(e) < 0) ? 1 : 0;
        int i1 = 1 - i0;

        for (int p = 0; p < npe; ++p) {
          M.coef[kkk + i0] = 0.;
          M.coef[kkk + i1] = 1.;
          kkk += 2;
        }
      }
    }

    void FB(const What_d whatd, const Mesh &, const Element &K, const RdHat &PHat, RNMK_ &val) const {
      R L[3] = {1. - PHat.x - PHat.y, PHat.x, PHat.y};

      assert(val.N( ) >= ndf);
      assert(val.M( ) == 1);
      int ee = 0;    // the closest edge (same choice as the old element)
      if (L[0] <= std::min(L[1], L[2])) {
        ee = 0;
      } else if (L[1] <= std::min(L[0], L[2])) {
        ee = 1;
      } else {
        ee = 2;
      }

      int e3 = ee * npe;
      double s = 1. - L[ee];
      assert(s);
      R xe = L[Element::nvedge[ee][0]] / s;    // 1 at the first vertex of the edge, 0 at the second one
      R dxe = -1.;                             // derivative of xe along E = (first vertex -> second vertex)
      if (K.EdgeOrientation(ee) < 0) {
        xe = 1. - xe;
        dxe = 1.;    // (the old 2D element keeps -1 here: wrong sign of dx, dy on these edges)
      }

      val = 0;
      if (whatd & Fop_D0) {
        RN_ f0(val('.', 0, op_id));

        for (int l = 0; l < npe; l++) {
          R f = 1.;

          for (int i = 0; i < npe; ++i) {
            if (i != l) {
              f *= (xe - X[i]) / (X[l] - X[i]);
            }
          }

          f0[e3 + l] = f;
        }
      }

      if (whatd & (Fop_D1 | Fop_D2)) {
        R2 E = K.Edge(ee);
        R lE2 = (E, E);
        dxe /= lE2;    // d xe / d(curvilinear abscissa) / |E|, to multiply by E

        for (int l = 0; l < npe; l++) {
          int dof = e3 + l;
          R f = 1., df = 0., ddf = 0.;

          for (int i = 0; i < npe; ++i) {
            if (i != l) {
              R xx = (xe - X[i]) / (X[l] - X[i]);
              R dxx = dxe / (X[l] - X[i]);
              ddf = ddf * xx + 2 * df * dxx;
              df = df * xx + f * dxx;
              f *= xx;
            }
          }

          if (whatd & Fop_dx) {
            val(dof, 0, op_dx) = df * E.x;
          }

          if (whatd & Fop_dy) {
            val(dof, 0, op_dy) = df * E.y;
          }

          if (whatd & Fop_dxx) {
            val(dof, 0, op_dxx) = ddf * E.x * E.x;
          }

          if (whatd & Fop_dyy) {
            val(dof, 0, op_dyy) = ddf * E.y * E.y;
          }

          if (whatd & Fop_dxy) {
            val(dof, 0, op_dxy) = ddf * E.x * E.y;
          }
        }
      }
    }
  };

  static TypeOfFE_PkEdge_Mesh2 P0edgedc_Mesh2(0, true);
  static TypeOfFE_PkEdge_Mesh2 P1edgedc_Mesh2(1, true);
  static TypeOfFE_PkEdge_Mesh2 P2edgedc_Mesh2(2, true);
  static TypeOfFE_PkEdge_Mesh2 P3edgedc_Mesh2(3, true);
  static TypeOfFE_PkEdge_Mesh2 P4edgedc_Mesh2(4, true);
  static TypeOfFE_PkEdge_Mesh2 P5edgedc_Mesh2(5, true);
  static TypeOfFE_PkEdge_Mesh2 P1edge_Mesh2(1, false);
  static TypeOfFE_PkEdge_Mesh2 P2edge_Mesh2(2, false);
  static TypeOfFE_PkEdge_Mesh2 P3edge_Mesh2(3, false);
  static TypeOfFE_PkEdge_Mesh2 P4edge_Mesh2(4, false);
  static TypeOfFE_PkEdge_Mesh2 P5edge_Mesh2(5, false);
  // registration with the 2D elements defined above
  static AddNewFE Reg_P0edgedc_Mesh2("P0edgedc", &P0edgedc_Mesh2);    // the name P0edgedc and its 2D element
  static AddNewFE Reg_P1edgedc_Mesh2("P1edgedc", &P1edgedc_Mesh2);    // the name P1edgedc and its 2D element
  static AddNewFE Reg_P2edgedc_Mesh2("P2edgedc", &P2edgedc_Mesh2);    // the name P2edgedc and its 2D element
  static AddNewFE Reg_P3edgedc_Mesh2("P3edgedc", &P3edgedc_Mesh2);    // the name P3edgedc and its 2D element
  static AddNewFE Reg_P4edgedc_Mesh2("P4edgedc", &P4edgedc_Mesh2);    // the name P4edgedc and its 2D element
  static AddNewFE Reg_P5edgedc_Mesh2("P5edgedc", &P5edgedc_Mesh2);    // the name P5edgedc and its 2D element
  static AddNewFE Reg_P1edge_Mesh2("P1edge", &P1edge_Mesh2);    // the name P1edge and its 2D element
  static AddNewFE Reg_P2edge_Mesh2("P2edge", &P2edge_Mesh2);    // the name P2edge and its 2D element
  static AddNewFE Reg_P3edge_Mesh2("P3edge", &P3edge_Mesh2);    // the name P3edge and its 2D element
  static AddNewFE Reg_P4edge_Mesh2("P4edge", &P4edge_Mesh2);    // the name P4edge and its 2D element
  static AddNewFE Reg_P5edge_Mesh2("P5edge", &P5edge_Mesh2);    // the name P5edge and its 2D element
}    // namespace Fem2D

// --- fin --
