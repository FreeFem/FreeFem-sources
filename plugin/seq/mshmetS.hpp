// the metric of scalar solutions on a surface mesh (meshS), shared by mshmet (mshmet(ThS, u, ...)) and mmg
// (mmgs(ThS, u, ...)): the method of mshmet in 2d (hessLS_2d, nrmhes_2d, defmet_2d) in the tangent plane of each
// vertex (the surface branch of the mshmet library is for the geometry of a level set: a 3d least squares gradient,
// singular on a plane, aligned with the normal); at each vertex: the unit normal (the mean of the normals of its
// triangles, weighted by their areas), a basis (e1, e2) of the tangent plane, its neighbours (the first ring)
// projected on this plane; the gradient by least squares, then the hessian by least squares with this gradient;
// normalization (nnu: 0 none, 1 relative |H|/(err ||u||_inf), 2 local), the eigenvalues truncated between 1/hmax^2
// and 1/hmin^2; isotropic: the size 1/sqrt(lambda_max) (several solutions: the min); anisotropic (one scalar
// solution): the tensor of the tangent hessian plus 1/hmax^2 in the normal direction (6 values per vertex)
// to include after ff++.hpp (MeshS, KN, Stack, Expression)
#ifndef MSHMETS_HPP_
#define MSHMETS_HPP_
#include <vector>
#include <algorithm>

// the values of the solutions (expressions of any finite element space) at the vertices, evaluated in the first
// triangle of each vertex (a P0 function: the value of this triangle); tabsol: sol.size() values per vertex
inline void MshmetSValues(Stack stack, const MeshS &Th, const std::vector< Expression > &sol, KN< double > &tabsol) {
  MeshPoint *mp(MeshPointStack(stack)), mps = *mp;
  const int nv = Th.nv, ns = sol.size( );
  tabsol.resize(ns*nv);
  tabsol = 0.;
  KN< bool > done(nv);
  done = false;
  for (int it = 0; it < Th.nt; it++)
    for (int iv = 0; iv < 3; iv++) {
      int i = Th(it, iv);
      if (done[i]) continue;
      mp->setP(&Th, it, iv);
      for (int ii = 0; ii < ns; ii++) tabsol[i*ns + ii] = GetAny< double >((*sol[ii])(stack));
      done[i] = true;
    }
  *mp = mps;
}

// the normalization as adaptmesh for mmgs/mmg3d/parmmg3d(Th, u, [vx, vy, vz], ...): grp[k] the solution of the
// component k (a vector [vx, vy, vz]: one solution, its components share one scale); the scale of a solution: max|u|
// (a scalar) or max|v| (the norm of a vector) over the vertices; the components divided by the scale of their solution,
// then the metric without normalization (nnu = 0): the same as nnu = 1 for a scalar (the hessian is linear in u)
inline void MshmetGroupMax(const KN< double > &tabsol, const std::vector< int > &grp, std::vector< double > &gmax) {
  const int ns = grp.size( ), ng = ns ? grp.back( ) + 1 : 0, nv = ns ? tabsol.N( )/ns : 0;
  gmax.assign(ng, 0.);
  std::vector< double > n2(ng);
  for (int i = 0; i < nv; i++) {
    std::fill(n2.begin( ), n2.end( ), 0.);
    for (int k = 0; k < ns; k++) n2[grp[k]] += tabsol[i*ns + k]*tabsol[i*ns + k];
    for (int g = 0; g < ng; g++) gmax[g] = std::max(gmax[g], sqrt(n2[g]));
  }
}
inline void MshmetGroupScale(KN< double > &tabsol, const std::vector< int > &grp, const std::vector< double > &gmax) {
  const int ns = grp.size( ), nv = ns ? tabsol.N( )/ns : 0;
  for (int i = 0; i < nv; i++)
    for (int k = 0; k < ns; k++)
      if (gmax[grp[k]] > 1e-30) tabsol[i*ns + k] /= gmax[grp[k]];// a zero solution: unchanged (the size hmax)
}

// the metric: iso: nv sizes (several solutions: the min), else 6 values per vertex (one solution only)
inline void MshmetSMetric(const MeshS &Th, const KN< double > &tabsol, int nbsolsize, int nnu, bool iso,
                          double hmin, double hmax, double eps, KN< double > &metric) {
  const int nv = Th.nv, nt = Th.nt;
  const double hlmin = 1./(hmax*hmax), hlmax = 1./(hmin*hmin);
  // the normals, the tangent bases and the first ring of each vertex
  std::vector< R3 > nn(nv, R3(0., 0., 0.)), e1(nv), e2(nv);
  std::vector< std::vector< int > > ring(nv);
  for (int k = 0; k < nt; k++) {
    R3 A(Th[k][0]), B(Th[k][1]), C(Th[k][2]);
    R3 n = (B - A) ^ (C - A);
    for (int i = 0; i < 3; i++) {
      int a = Th(k, i);
      nn[a] += n;
      ring[a].push_back(Th(k, (i + 1)%3)); ring[a].push_back(Th(k, (i + 2)%3));
    }
  }
  for (int i = 0; i < nv; i++) {
    std::sort(ring[i].begin( ), ring[i].end( ));
    ring[i].erase(std::unique(ring[i].begin( ), ring[i].end( )), ring[i].end( ));
    nn[i] = nn[i]/std::max(nn[i].norme( ), 1e-300);
    R3 t = fabs(nn[i].x) < 0.9 ? R3(1., 0., 0.) : R3(0., 1., 0.);// a vector not parallel to the normal
    e1[i] = t - (t, nn[i])*nn[i];
    e1[i] = e1[i]/std::max(e1[i].norme( ), 1e-300);
    e2[i] = nn[i] ^ e1[i];
  }
  metric.resize(iso ? nv : 6*nv);
  metric = 0.;
  std::vector< double > hes(3*nv);
  std::vector< char > ok(nv);
  for (int is = 0; is < nbsolsize; is++) {
    auto U = [&](int i) { return tabsol[i*nbsolsize + is]; };
    // the gradient, then the hessian, by least squares in the tangent plane
    for (int i = 0; i < nv; i++) {
      ok[i] = 0;
      const R3 P0(Th(i));
      const double u0 = U(i);
      double a11 = 0, a12 = 0, a22 = 0, b1 = 0, b2 = 0;
      for (int j : ring[i]) {
        R3 d = R3(Th(j)) - P0;
        double ax = (d, e1[i]), ay = (d, e2[i]), du = U(j) - u0;
        a11 += ax*ax; a12 += ax*ay; a22 += ay*ay; b1 += ax*du; b2 += ay*du;
      }
      double det = a11*a22 - a12*a12;
      if (ring[i].size( ) < 3 || !(fabs(det) > 1e-30*(a11 + a22)*(a11 + a22))) continue;
      double gx = (a22*b1 - a12*b2)/det, gy = (a11*b2 - a12*b1)/det;
      double ma[6] = {0, 0, 0, 0, 0, 0}, mb[3] = {0, 0, 0};
      for (int j : ring[i]) {
        R3 d = R3(Th(j)) - P0;
        double ax = (d, e1[i]), ay = (d, e2[i]);
        double a[3] = {0.5*ax*ax, ax*ay, 0.5*ay*ay}, dd = (U(j) - u0) - (ax*gx + ay*gy);
        ma[0] += a[0]*a[0]; ma[1] += a[0]*a[1]; ma[2] += a[1]*a[1];
        ma[3] += a[0]*a[2]; ma[4] += a[1]*a[2]; ma[5] += a[2]*a[2];
        mb[0] += a[0]*dd; mb[1] += a[1]*dd; mb[2] += a[2]*dd;
      }
      double aa = ma[2]*ma[5] - ma[4]*ma[4], bb = ma[4]*ma[3] - ma[1]*ma[5], cc = ma[1]*ma[4] - ma[2]*ma[3];
      double dt = ma[0]*aa + ma[1]*bb + ma[3]*cc;
      if (fabs(dt) < 1e-300 || fabs(ma[0]) < 1e-300) continue;
      double dd2 = ma[0]*ma[5] - ma[3]*ma[3], ee = ma[1]*ma[3] - ma[0]*ma[4], ff = ma[0]*ma[2] - ma[1]*ma[1];
      hes[3*i] = (aa*mb[0] + bb*mb[1] + cc*mb[2])/dt;
      hes[3*i + 1] = (bb*mb[0] + dd2*mb[1] + ee*mb[2])/dt;
      hes[3*i + 2] = (cc*mb[0] + ee*mb[1] + ff*mb[2])/dt;
      ok[i] = 1;
    }
    // the correction: a vertex without hessian gets the mean of its neighbours (as avgval of mshmet)
    for (int iter = 0; iter < 100; iter++) {
      int nbad = 0;
      for (int i = 0; i < nv; i++) {
        if (ok[i]) continue;
        double s[3] = {0, 0, 0};
        int c = 0;
        for (int j : ring[i]) if (ok[j] == 1) { s[0] += hes[3*j]; s[1] += hes[3*j + 1]; s[2] += hes[3*j + 2]; c++; }
        if (c) { hes[3*i] = s[0]/c; hes[3*i + 1] = s[1]/c; hes[3*i + 2] = s[2]/c; ok[i] = 2; }
        else nbad++;
      }
      for (int i = 0; i < nv; i++) if (ok[i] == 2) ok[i] = 1;
      if (!nbad) break;
    }
    // the normalization (nrmhes_2d)
    double umax = 0;
    for (int i = 0; i < nv; i++) umax = std::max(umax, fabs(U(i)));
    if (nnu == 1 && umax < 1e-30) {// a zero solution: the size hmax
      if (iso) for (int i = 0; i < nv; i++) metric[i] = is == 0 ? hmax : std::min(metric[i], hmax);
      continue;
    }
    for (int i = 0; i < nv; i++) {
      double c = 2./9./eps;// CTE2D / err
      if (nnu == 1) c /= umax;
      else if (nnu == 2) c /= std::max(umax > 0 ? 0.01*umax : 0.01, fabs(U(i)));
      for (int l = 0; l < 3; l++) hes[3*i + l] *= c;
    }
    // the metric (defmet_2d): the eigenvalues of the 2x2 hessian, truncated
    for (int i = 0; i < nv; i++) {
      double h11 = hes[3*i], h12 = hes[3*i + 1], h22 = hes[3*i + 2];
      double tr = 0.5*(h11 + h22), d = sqrt(0.25*(h11 - h22)*(h11 - h22) + h12*h12);
      double l1, l2;
      R3 v1;// the eigenvector of l1 (in the tangent plane)
      if (fabs(h12) > 1e-300) { l1 = tr + d; l2 = tr - d; v1 = (l1 - h22)*e1[i] + h12*e2[i]; }
      else { l1 = h11; l2 = h22; v1 = e1[i]; }// already diagonal in (e1, e2)
      v1 = v1/std::max(v1.norme( ), 1e-300);
      R3 v2 = nn[i] ^ v1;
      l1 = std::min(std::max(fabs(l1), hlmin), hlmax);
      l2 = std::min(std::max(fabs(l2), hlmin), hlmax);
      if (iso) {
        double hs = 1./sqrt(std::max(l1, l2));
        metric[i] = is == 0 ? hs : std::min(metric[i], hs);
      }
      else {// the tensor l1 v1 v1t + l2 v2 v2t + hlmin n nt, FreeFEM order: m11, m21, m22, m31, m32, m33
        R3 v[3] = {v1, v2, nn[i]};
        double lam[3] = {l1, l2, hlmin};
        double m[3][3];
        for (int a = 0; a < 3; a++)
          for (int b = 0; b < 3; b++) {
            m[a][b] = 0;
            for (int c = 0; c < 3; c++) m[a][b] += lam[c]*v[c][a]*v[c][b];
          }
        double *mi = &metric[6*i];
        mi[0] = m[0][0]; mi[1] = m[1][0]; mi[2] = m[1][1]; mi[3] = m[2][0]; mi[4] = m[2][1]; mi[5] = m[2][2];
      }
    }
  }
}
#endif // MSHMETS_HPP_
