// Second order jet (value, gradient, Hessian) of a function of (x,y): small automatic differentiation
// tool used by the mesh2 versions of the plugin elements to get the first and second derivatives of
// polynomials written with the barycentric coordinates.
#ifndef MESH2_JET_HPP_
#define MESH2_JET_HPP_

namespace Fem2D {
  struct Jet2 {
    double v, x, y, xx, xy, yy;
    Jet2( ) : v(0), x(0), y(0), xx(0), xy(0), yy(0) {}
    Jet2(double c) : v(c), x(0), y(0), xx(0), xy(0), yy(0) {}    // constant
    Jet2(double c, const R2 &G) : v(c), x(G.x), y(G.y), xx(0), xy(0), yy(0) {}    // affine function
    Jet2(double c, double gx, double gy, double hxx, double hxy, double hyy)
      : v(c), x(gx), y(gy), xx(hxx), xy(hxy), yy(hyy) {}
    Jet2 &operator+=(const Jet2 &b) {
      v += b.v; x += b.x; y += b.y; xx += b.xx; xy += b.xy; yy += b.yy;
      return *this;
    }
  };
  inline Jet2 operator+(const Jet2 &a, const Jet2 &b) {
    return Jet2(a.v + b.v, a.x + b.x, a.y + b.y, a.xx + b.xx, a.xy + b.xy, a.yy + b.yy);
  }
  inline Jet2 operator-(const Jet2 &a, const Jet2 &b) {
    return Jet2(a.v - b.v, a.x - b.x, a.y - b.y, a.xx - b.xx, a.xy - b.xy, a.yy - b.yy);
  }
  inline Jet2 operator-(const Jet2 &a) { return Jet2(-a.v, -a.x, -a.y, -a.xx, -a.xy, -a.yy); }
  inline Jet2 operator*(const Jet2 &a, const Jet2 &b) {
    return Jet2(a.v * b.v, a.x * b.v + a.v * b.x, a.y * b.v + a.v * b.y,
                a.xx * b.v + 2 * a.x * b.x + a.v * b.xx,
                a.xy * b.v + a.x * b.y + a.y * b.x + a.v * b.xy,
                a.yy * b.v + 2 * a.y * b.y + a.v * b.yy);
  }
  inline Jet2 operator*(double c, const Jet2 &a) {
    return Jet2(c * a.v, c * a.x, c * a.y, c * a.xx, c * a.xy, c * a.yy);
  }
  inline Jet2 operator*(const Jet2 &a, double c) { return c * a; }

  // the 3 barycentric coordinates of the point PHat of the triangle K as jets
  template< class Element >
  inline void BaryJets(const Element &K, const R2 &PHat, Jet2 *l) {
    R2 Dl[3];
    K.Gradlambda(Dl);
    l[0] = Jet2(1. - PHat.x - PHat.y, Dl[0]);
    l[1] = Jet2(PHat.x, Dl[1]);
    l[2] = Jet2(PHat.y, Dl[2]);
  }

  // store the basis function number i (component j) in val for the asked operators
  inline void PutJet(const What_d whatd, RNMK_ &val, int i, int j, const Jet2 &f) {
    if (whatd & Fop_id) val(i, j, op_id) = f.v;
    if (whatd & Fop_dx) val(i, j, op_dx) = f.x;
    if (whatd & Fop_dy) val(i, j, op_dy) = f.y;
    if (whatd & Fop_dxx) val(i, j, op_dxx) = f.xx;
    if (whatd & Fop_dxy) val(i, j, op_dxy) = f.xy;
    if (whatd & Fop_dyy) val(i, j, op_dyy) = f.yy;
  }
}    // namespace Fem2D
#endif
