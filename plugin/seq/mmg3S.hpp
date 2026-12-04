// the remeshing of pieces of a volume mesh (mesh3) by mmg3d, shared by mmg3d(Th, ..., periodic=) (plugin mmg) and
// parmmg3d(..., periodic=) (plugin parmmg): the 3d version of mmgsS.hpp; a piece as arrays (VPiece: the vertices, the
// size of the metric, the tetrahedra, the boundary faces of the user), mmg3d on a piece (Remesh3), the check of the
// result and the fallback (ValidV, RemeshSafe3), the periodic pass (PeriodicPair3: the band around a pair of periodic
// sides unfolded, remeshed by mmg3d with the side A as an interior surface (opnbdy: kept as a surface, remeshed),
// folded back: the 2 sides discretized in the same way, B the exact translation of A), the output (ToMesh3)
// to include after ff++.hpp and mmg/libmmg.h (no MPI)
#ifndef MMG3S_HPP_
#define MMG3S_HPP_
#include "mmgsS.hpp"// XYZ, PointGrid
namespace Mmg3S {
using MmgsS::XYZ;
using MmgsS::PointGrid;
typedef std::array< int, 3 > FKey;
static inline FKey Fk(int a, int b, int c) { FKey k = {a, b, c}; std::sort(k.begin( ), k.end( )); return k; }
static const int fv[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};// the face opposite to each vertex
static const int fake = -111111;// the label of the interfaces of macro_ddm.idp
struct VPiece {
  std::vector< XYZ > xyz;
  std::vector< double > met;
  std::vector< int > vlab, tet, tlab, bf, blab;
  int nv( ) const { return (int)vlab.size( ); }
  int nt( ) const { return (int)tlab.size( ); }
  int addv(const XYZ &P, int lab, double m) { xyz.push_back(P); vlab.push_back(lab); met.push_back(m); return nv( ) - 1; }
};
static void FromMesh3(const Mesh3 &Th, const KN_< double > &met, VPiece &P) {
  P = VPiece( );
  for (int i = 0; i < Th.nv; ++i) P.addv({Th(i).x, Th(i).y, Th(i).z}, Th(i).lab, met[i]);
  for (int k = 0; k < Th.nt; ++k) { for (int j = 0; j < 4; ++j) P.tet.push_back(Th(k, j)); P.tlab.push_back(Th[k].lab); }
  for (int i = 0; i < Th.nbe; ++i) { for (int j = 0; j < 3; ++j) P.bf.push_back(Th(Th.be(i)[j])); P.blab.push_back(Th.be(i).lab); }
}
static inline XYZ Sub(const XYZ &a, const XYZ &b) { return XYZ{a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
static inline XYZ Cross(const XYZ &a, const XYZ &b) { return XYZ{a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]}; }
static inline double Dot(const XYZ &a, const XYZ &b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
static inline double Norm(const XYZ &a) { return std::sqrt(Dot(a, a)); }
static double TetVol(const VPiece &P, int k) {
  const XYZ &A = P.xyz[P.tet[4*k]];
  return Dot(Cross(Sub(P.xyz[P.tet[4*k + 1]], A), Sub(P.xyz[P.tet[4*k + 2]], A)), Sub(P.xyz[P.tet[4*k + 3]], A))/6.;
}
struct RemeshParams3 { double hmin, hmax, hausd, hgrad; long verbose; bool angle; };
// a piece remeshed by mmg3d: the faces of the labels reqlabs required, the other faces given (boundary or interior,
// opnbdy: an interior face kept as a surface and remeshed), the size of the metric at the vertices; out: the new piece
static int Remesh3(const VPiece &P, const std::vector< long > &reqlabs, const RemeshParams3 &prm, VPiece &out, bool nomove = false) {
  MMG5_pMesh mesh = nullptr;
  MMG5_pSol sol = nullptr;
  MMG3D_Init_mesh(MMG5_ARG_start, MMG5_ARG_ppMesh, &mesh, MMG5_ARG_ppMet, &sol, MMG5_ARG_end);
  int nf = P.blab.size( );
  if (MMG3D_Set_meshSize(mesh, P.nv( ), P.nt( ), 0, nf, 0, 0) != 1) return 0;
  for (int i = 0; i < P.nv( ); ++i) MMG3D_Set_vertex(mesh, P.xyz[i][0], P.xyz[i][1], P.xyz[i][2], P.vlab[i], i + 1);
  for (int k = 0; k < P.nt( ); ++k)
    MMG3D_Set_tetrahedron(mesh, P.tet[4*k] + 1, P.tet[4*k + 1] + 1, P.tet[4*k + 2] + 1, P.tet[4*k + 3] + 1, P.tlab[k], k + 1);
  for (int i = 0; i < nf; ++i) {
    MMG3D_Set_triangle(mesh, P.bf[3*i] + 1, P.bf[3*i + 1] + 1, P.bf[3*i + 2] + 1, P.blab[i], i + 1);
    if (std::find(reqlabs.begin( ), reqlabs.end( ), (long)P.blab[i]) != reqlabs.end( )) MMG3D_Set_requiredTriangle(mesh, i + 1);
  }
  if (MMG3D_Set_solSize(mesh, sol, MMG5_Vertex, P.nv( ), MMG5_Scalar) != 1) return 0;
  for (int i = 0; i < P.nv( ); ++i) MMG3D_Set_scalarSol(sol, P.met[i], i + 1);
  MMG3D_Set_iparameter(mesh, sol, MMG3D_IPARAM_verbose, prm.verbose);
  MMG3D_Set_iparameter(mesh, sol, MMG3D_IPARAM_opnbdy, 1);
  MMG3D_Set_iparameter(mesh, sol, MMG3D_IPARAM_angle, prm.angle ? 1 : 0);
  if (nomove) MMG3D_Set_iparameter(mesh, sol, MMG3D_IPARAM_nomove, 1);
  if (prm.hmin > 0) MMG3D_Set_dparameter(mesh, sol, MMG3D_DPARAM_hmin, prm.hmin);
  if (prm.hmax > 0) MMG3D_Set_dparameter(mesh, sol, MMG3D_DPARAM_hmax, prm.hmax);
  if (prm.hausd > 0) MMG3D_Set_dparameter(mesh, sol, MMG3D_DPARAM_hausd, prm.hausd);
  if (prm.hgrad > 0) MMG3D_Set_dparameter(mesh, sol, MMG3D_DPARAM_hgrad, prm.hgrad);
  int ier = MMG3D_mmg3dlib(mesh, sol);
  if (ier == MMG5_STRONGFAILURE) { MMG3D_Free_all(MMG5_ARG_start, MMG5_ARG_ppMesh, &mesh, MMG5_ARG_ppMet, &sol, MMG5_ARG_end); return 0; }
  MMG5_int np, ne, nprism, nt, nquad, na;
  MMG3D_Get_meshSize(mesh, &np, &ne, &nprism, &nt, &nquad, &na);
  out = VPiece( );
  std::vector< double > s(np);
  MMG3D_Get_scalarSols(sol, s.data( ));
  for (MMG5_int i = 0; i < np; ++i) {
    double x, y, z;
    MMG5_int ref;
    int corner, req;
    MMG3D_Get_vertex(mesh, &x, &y, &z, &ref, &corner, &req);
    out.addv({x, y, z}, ref, s[i]);
  }
  for (MMG5_int k = 0; k < ne; ++k) {
    MMG5_int v[4], ref;
    int req;
    MMG3D_Get_tetrahedron(mesh, &v[0], &v[1], &v[2], &v[3], &ref, &req);
    for (int j = 0; j < 4; ++j) out.tet.push_back(v[j] - 1);
    out.tlab.push_back(ref);
  }
  for (MMG5_int i = 0; i < nt; ++i) {
    MMG5_int v[3], ref;
    int req;
    MMG3D_Get_triangle(mesh, &v[0], &v[1], &v[2], &ref, &req);
    for (int j = 0; j < 3; ++j) out.bf.push_back(v[j] - 1);
    out.blab.push_back(ref);
  }
  MMG3D_Free_all(MMG5_ARG_start, MMG5_ARG_ppMesh, &mesh, MMG5_ARG_ppMet, &sol, MMG5_ARG_end);
  return 1;
}
// the check of a piece remeshed by mmg3d: (1) no tetrahedron of volume <= 0 (mmg3d orients them positively), (2) no 2
// vertices closer than 0.2 times the smallest edge at one of them (they can not be joined by an edge)
static bool ValidV(const VPiece &in, const VPiece &out) {
  if (!out.nt( )) return !in.nt( );
  for (int k = 0; k < out.nt( ); ++k) if (TetVol(out, k) <= 0) return false;
  std::vector< double > hv(out.nv( ), 1e300);
  for (int k = 0; k < out.nt( ); ++k)
    for (int a = 0; a < 4; ++a)
      for (int b = a + 1; b < 4; ++b) {
        int i = out.tet[4*k + a], j = out.tet[4*k + b];
        double l = Norm(Sub(out.xyz[i], out.xyz[j]));
        hv[i] = std::min(hv[i], l); hv[j] = std::min(hv[j], l);
      }
  double hvmax = 0;
  for (int i = 0; i < out.nv( ); ++i) if (hv[i] < 1e300) hvmax = std::max(hvmax, hv[i]);
  const double cs = 0.2*hvmax;
  std::map< std::array< long long, 3 >, std::vector< int > > cells;
  auto key = [&](const XYZ &P) { return std::array< long long, 3 >{(long long)std::floor(P[0]/cs), (long long)std::floor(P[1]/cs), (long long)std::floor(P[2]/cs)}; };
  for (int i = 0; i < out.nv( ); ++i) {
    if (hv[i] >= 1e300) continue;
    std::array< long long, 3 > c = key(out.xyz[i]);
    for (int a = -1; a <= 1; ++a) for (int b = -1; b <= 1; ++b) for (int d = -1; d <= 1; ++d) {
      auto it = cells.find({c[0] + a, c[1] + b, c[2] + d});
      if (it == cells.end( )) continue;
      for (int j : it->second) if (Norm(Sub(out.xyz[i], out.xyz[j])) < 0.2*std::min(hv[i], hv[j])) return false;
    }
    cells[c].push_back(i);
  }
  return true;
}
// mmg3d and the check; if not valid: again with nomove=1, then the input piece kept (fall: 0, 1, 2)
static int RemeshSafe3(const VPiece &P, const std::vector< long > &reqlabs, const RemeshParams3 &prm, VPiece &out, int &fall) {
  fall = 0;
  if (Remesh3(P, reqlabs, prm, out) && ValidV(P, out)) return 1;
  fall = 1;
  if (Remesh3(P, reqlabs, prm, out, true) && ValidV(P, out)) return 1;
  fall = 2;
  out = P;
  return 1;
}
// the band of nlayer layers of tetrahedra (through the vertices) around the marked vertices vm (one process)
static void Band3(const VPiece &P, std::vector< char > vm, long nlayer, std::vector< char > &act) {
  int nt = P.nt( );
  act.assign(nt, 0);
  for (long l = 0; l <= nlayer; ++l) {
    for (int k = 0; k < nt; ++k) for (int j = 0; j < 4; ++j) if (vm[P.tet[4*k + j]]) { act[k] = 1; break; }
    for (int k = 0; k < nt; ++k) if (act[k]) for (int j = 0; j < 4; ++j) vm[P.tet[4*k + j]] = 1;
  }
}
// a piece split into the tetrahedra of act (B) and the others (F), with their vertices and the faces of the user of
// their tetrahedra
static void Split3(const VPiece &P, const std::vector< char > &act, VPiece &F, VPiece &B) {
  for (int part = 0; part < 2; ++part) {
    VPiece &Q = part ? B : F;
    Q = VPiece( );
    std::vector< int > nn(P.nv( ), -1);
    std::set< FKey > fs;
    for (int k = 0; k < P.nt( ); ++k)
      if ((act[k] != 0) == (part == 1)) {
        for (int j = 0; j < 4; ++j) {
          int v = P.tet[4*k + j];
          if (nn[v] < 0) nn[v] = Q.addv(P.xyz[v], P.vlab[v], P.met[v]);
          Q.tet.push_back(nn[v]);
        }
        Q.tlab.push_back(P.tlab[k]);
        for (int f = 0; f < 4; ++f) fs.insert(Fk(P.tet[4*k + fv[f][0]], P.tet[4*k + fv[f][1]], P.tet[4*k + fv[f][2]]));
      }
    for (int i = 0; i < (int)P.blab.size( ); ++i)
      if (fs.count(Fk(P.bf[3*i], P.bf[3*i + 1], P.bf[3*i + 2]))) {
        for (int j = 0; j < 3; ++j) Q.bf.push_back(nn[P.bf[3*i + j]]);
        Q.blab.push_back(P.blab[i]);
      }
  }
}
// the faces of the tetrahedra of P and their counts (1: on the boundary of the piece)
static std::map< FKey, int > FaceCount(const VPiece &P) {
  std::map< FKey, int > cnt;
  for (int k = 0; k < P.nt( ); ++k) for (int f = 0; f < 4; ++f) cnt[Fk(P.tet[4*k + fv[f][0]], P.tet[4*k + fv[f][1]], P.tet[4*k + fv[f][2]])]++;
  return cnt;
}
// a piece ready for mmg3d: the faces of the user except the frozen ones inside it, its boundary faces without label
// of the user frozen (labi)
static VPiece Prepare3(const VPiece &B, int labi) {
  VPiece Q = B;
  Q.bf.clear( );
  Q.blab.clear( );
  std::map< FKey, int > cnt = FaceCount(B);
  std::set< FKey > seen;
  for (int i = 0; i < (int)B.blab.size( ); ++i) {
    FKey key = Fk(B.bf[3*i], B.bf[3*i + 1], B.bf[3*i + 2]);
    if (B.blab[i] == labi && cnt[key] != 1) continue;
    if (!seen.insert(key).second) continue;
    for (int j = 0; j < 3; ++j) Q.bf.push_back(B.bf[3*i + j]);
    Q.blab.push_back(B.blab[i]);
  }
  for (auto &c : cnt)
    if (c.second == 1 && seen.insert(c.first).second) { for (int j = 0; j < 3; ++j) Q.bf.push_back(c.first[j]); Q.blab.push_back(labi); }
  return Q;
}
// the gluing of two pieces (the common vertices by their coordinates); the frozen faces (labi) dropped
static VPiece Merge3(const VPiece &A, const VPiece &B, double tol, int labi) {
  VPiece P = A;
  PointGrid G(tol);
  for (int i = 0; i < A.nv( ); ++i) G.Add(A.xyz[i]);
  std::vector< int > nb(B.nv( ));
  for (int i = 0; i < B.nv( ); ++i) {
    int g = G.Find(B.xyz[i]);
    if (g < 0) { G.Add(B.xyz[i]); g = P.addv(B.xyz[i], B.vlab[i], B.met[i]); }
    nb[i] = g;
  }
  for (int k = 0; k < B.nt( ); ++k) { for (int j = 0; j < 4; ++j) P.tet.push_back(nb[B.tet[4*k + j]]); P.tlab.push_back(B.tlab[k]); }
  VPiece R = P;
  R.bf.clear( );
  R.blab.clear( );
  std::set< FKey > seen;
  for (int i = 0; i < (int)A.blab.size( ); ++i)
    if (A.blab[i] != labi && seen.insert(Fk(A.bf[3*i], A.bf[3*i + 1], A.bf[3*i + 2])).second) {
      for (int j = 0; j < 3; ++j) R.bf.push_back(A.bf[3*i + j]);
      R.blab.push_back(A.blab[i]);
    }
  for (int i = 0; i < (int)B.blab.size( ); ++i) {
    int a = nb[B.bf[3*i]], b = nb[B.bf[3*i + 1]], c = nb[B.bf[3*i + 2]];
    if (B.blab[i] != labi && seen.insert(Fk(a, b, c)).second) { R.bf.push_back(a); R.bf.push_back(b); R.bf.push_back(c); R.blab.push_back(B.blab[i]); }
  }
  return R;
}
// the centroid of the faces of label lab (weighted by their areas)
static XYZ SideCentroid3(const VPiece &P, int lab) {
  XYZ c = {0., 0., 0.};
  double w = 0;
  for (int i = 0; i < (int)P.blab.size( ); ++i)
    if (P.blab[i] == lab) {
      const XYZ &a = P.xyz[P.bf[3*i]], &b = P.xyz[P.bf[3*i + 1]], &d = P.xyz[P.bf[3*i + 2]];
      double s = 0.5*Norm(Cross(Sub(b, a), Sub(d, a)));
      for (int k = 0; k < 3; ++k) c[k] += s*(a[k] + b[k] + d[k])/3;
      w += s;
    }
  if (w > 0) for (int k = 0; k < 3; ++k) c[k] /= w;
  return c;
}
// the periodic pass of a pair (A, B) on the band B: unfolded (the tetrahedra near B translated by -T onto A, the
// faces of A interior), remeshed by mmg3d (A not required: an interior surface, opnbdy), folded back (the tetrahedra
// beyond A translated by +T, the vertices of A doubled: the copy is the new side B); 0: not possible (unchanged)
static int PeriodicPair3(const VPiece &B, int labA, int labB, int labi, const std::vector< long > &reqlabs, const RemeshParams3 &prm,
                         double tol, VPiece &out, int &fall) {
  fall = 0;
  XYZ cA = SideCentroid3(B, labA), cB = SideCentroid3(B, labB), T = Sub(cB, cA);
  const double T2 = Dot(T, T);
  if (T2 <= 0) return 0;
  auto side = [&](const XYZ &G) { return Dot(Sub(G, cA), T)/T2; };// 0: A, 1: B
  auto bary = [](const VPiece &P, int k) {
    XYZ G = {0., 0., 0.};
    for (int j = 0; j < 4; ++j) for (int d = 0; d < 3; ++d) G[d] += P.xyz[P.tet[4*k + j]][d]/4;
    return G;
  };
  std::vector< char > tr(B.nt( ), 0), vgrp(B.nv( ), 0);
  for (int k = 0; k < B.nt( ); ++k) {
    tr[k] = side(bary(B, k)) > 0.5;
    for (int j = 0; j < 4; ++j) vgrp[B.tet[4*k + j]] |= tr[k] ? 2 : 1;
  }
  for (int i = 0; i < B.nv( ); ++i) if (vgrp[i] == 3) return 0;// the band touches itself
  // unfolded
  VPiece U;
  PointGrid G(tol);
  std::vector< int > nu(B.nv( ), -1);
  for (int i = 0; i < B.nv( ); ++i) if (vgrp[i] == 1) { nu[i] = U.addv(B.xyz[i], B.vlab[i], B.met[i]); G.Add(B.xyz[i]); }
  for (int i = 0; i < B.nv( ); ++i)
    if (vgrp[i] == 2) {
      XYZ X = Sub(B.xyz[i], T);
      int g = G.Find(X);
      if (g < 0) { g = U.addv(X, B.vlab[i], B.met[i]); G.Add(X); }
      else U.met[g] = std::min(U.met[g], B.met[i]);
      nu[i] = g;
    }
  for (int k = 0; k < B.nt( ); ++k) { for (int j = 0; j < 4; ++j) U.tet.push_back(nu[B.tet[4*k + j]]); U.tlab.push_back(B.tlab[k]); }
  std::set< FKey > seen;
  for (int i = 0; i < (int)B.blab.size( ); ++i) {
    if (B.blab[i] == labB) continue;// glued to A
    int a = nu[B.bf[3*i]], b = nu[B.bf[3*i + 1]], c = nu[B.bf[3*i + 2]];
    if (a < 0 || b < 0 || c < 0 || !seen.insert(Fk(a, b, c)).second) continue;
    U.bf.push_back(a); U.bf.push_back(b); U.bf.push_back(c); U.blab.push_back(B.blab[i]);
  }
  for (int k = 0; k < U.nt( ); ++k)// mmg3d wants positive tetrahedra
    if (TetVol(U, k) < 0) std::swap(U.tet[4*k + 2], U.tet[4*k + 3]);
  VPiece Q = Prepare3(U, labi);
  std::vector< long > req;
  for (long l : reqlabs) if (l != labA && l != labB) req.push_back(l);
  VPiece R;
  if (!RemeshSafe3(Q, req, prm, R, fall)) return 0;
  // folded back
  std::vector< char > rt(R.nt( ), 0), rg(R.nv( ), 0), onA(R.nv( ), 0);
  for (int k = 0; k < R.nt( ); ++k) {
    rt[k] = side(bary(R, k)) < 0;
    for (int j = 0; j < 4; ++j) rg[R.tet[4*k + j]] |= rt[k] ? 2 : 1;
  }
  for (int i = 0; i < (int)R.blab.size( ); ++i) if (R.blab[i] == labA) for (int j = 0; j < 3; ++j) onA[R.bf[3*i + j]] = 1;
  for (int i = 0; i < R.nv( ); ++i) if (rg[i] == 3 && !onA[i]) return 0;// a tetrahedron across A: not possible
  out = VPiece( );
  std::vector< int > n1(R.nv( ), -1), n2(R.nv( ), -1);
  for (int i = 0; i < R.nv( ); ++i) {
    if (rg[i] & 1) n1[i] = out.addv(R.xyz[i], R.vlab[i], R.met[i]);
    if (rg[i] & 2) { XYZ X = R.xyz[i]; for (int d = 0; d < 3; ++d) X[d] += T[d]; n2[i] = out.addv(X, R.vlab[i], R.met[i]); }
  }
  for (int k = 0; k < R.nt( ); ++k) {
    for (int j = 0; j < 4; ++j) out.tet.push_back(rt[k] ? n2[R.tet[4*k + j]] : n1[R.tet[4*k + j]]);
    out.tlab.push_back(R.tlab[k]);
  }
  for (int i = 0; i < (int)R.blab.size( ); ++i) {
    int a = R.bf[3*i], b = R.bf[3*i + 1], c = R.bf[3*i + 2];
    if (R.blab[i] == labA) {
      if (n1[a] >= 0 && n1[b] >= 0 && n1[c] >= 0) { out.bf.push_back(n1[a]); out.bf.push_back(n1[b]); out.bf.push_back(n1[c]); out.blab.push_back(labA); }
      if (n2[a] >= 0 && n2[b] >= 0 && n2[c] >= 0) { out.bf.push_back(n2[a]); out.bf.push_back(n2[b]); out.bf.push_back(n2[c]); out.blab.push_back(labB); }
      continue;
    }
    if (n1[a] >= 0 && n1[b] >= 0 && n1[c] >= 0) { out.bf.push_back(n1[a]); out.bf.push_back(n1[b]); out.bf.push_back(n1[c]); out.blab.push_back(R.blab[i]); }
    else if (n2[a] >= 0 && n2[b] >= 0 && n2[c] >= 0) { out.bf.push_back(n2[a]); out.bf.push_back(n2[b]); out.bf.push_back(n2[c]); out.blab.push_back(R.blab[i]); }
  }
  return 1;
}
// the output mesh: the faces of the user on the boundary (except labi), the other boundary faces of the piece with
// the label of the interfaces (-111111), oriented outwards (the opposite vertex of their tetrahedron behind them)
static Mesh3 *ToMesh3(const VPiece &P, int labi) {
  std::map< FKey, std::pair< int, int > > ft;// face -> a tetrahedron and its opposite vertex, count in a separate map
  std::map< FKey, int > cnt;
  for (int k = 0; k < P.nt( ); ++k)
    for (int f = 0; f < 4; ++f) {
      FKey key = Fk(P.tet[4*k + fv[f][0]], P.tet[4*k + fv[f][1]], P.tet[4*k + fv[f][2]]);
      cnt[key]++;
      ft[key] = std::make_pair(k, P.tet[4*k + f]);
    }
  std::vector< int > bv, bl;
  std::set< FKey > seen;
  auto addf = [&](int a, int b, int c, int lab) {
    FKey key = Fk(a, b, c);
    if (!seen.insert(key).second) return;
    int opp = ft[key].second;
    XYZ n = Cross(Sub(P.xyz[b], P.xyz[a]), Sub(P.xyz[c], P.xyz[a]));
    if (Dot(n, Sub(P.xyz[opp], P.xyz[a])) > 0) std::swap(b, c);// outwards
    bv.push_back(a); bv.push_back(b); bv.push_back(c); bl.push_back(lab);
  };
  for (int i = 0; i < (int)P.blab.size( ); ++i) {
    FKey key = Fk(P.bf[3*i], P.bf[3*i + 1], P.bf[3*i + 2]);
    if (P.blab[i] == labi || !cnt.count(key) || cnt[key] != 1) continue;
    addf(P.bf[3*i], P.bf[3*i + 1], P.bf[3*i + 2], P.blab[i]);
  }
  for (auto &c : cnt) if (c.second == 1) addf(c.first[0], c.first[1], c.first[2], fake);
  int nv = P.nv( ), nt = P.nt( ), nbe = bl.size( );
  Vertex3 *v = new Vertex3[nv];
  Tet *t = new Tet[nt];
  Triangle3 *b = new Triangle3[nbe];
  std::vector< int > vl(nv, 0);
  for (int i = 0; i < nbe; ++i) for (int j = 0; j < 3; ++j) if (!vl[bv[3*i + j]] && bl[i] != fake) vl[bv[3*i + j]] = bl[i];
  for (int i = 0; i < nv; ++i) { v[i].x = P.xyz[i][0]; v[i].y = P.xyz[i][1]; v[i].z = P.xyz[i][2]; v[i].lab = vl[i]; }
  for (int k = 0; k < nt; ++k) {
    int iv[4] = {P.tet[4*k], P.tet[4*k + 1], P.tet[4*k + 2], P.tet[4*k + 3]};
    if (TetVol(P, k) < 0) std::swap(iv[2], iv[3]);
    t[k].set(v, iv, P.tlab[k]);
  }
  for (int i = 0; i < nbe; ++i) { int iv[3] = {bv[3*i], bv[3*i + 1], bv[3*i + 2]}; b[i].set(v, iv, bl[i]); }
  return new Mesh3(nv, nt, nbe, v, t, b, 1, 1);
}
// the sizes wanted at the vertices of the periodic sides (the labels plabs): G their coordinates, m their sizes (taken
// before a remeshing with these sides required: mmg3d sets the size at a required vertex from the length of its old
// edges, so the periodic passes would keep the old sides)
static void SideSizes3(const VPiece &P, const std::vector< long > &plabs, PointGrid &G, std::vector< double > &m) {
  for (int i = 0; i < (int)P.blab.size( ); ++i) {
    if (std::find(plabs.begin( ), plabs.end( ), (long)P.blab[i]) == plabs.end( )) continue;
    for (int j = 0; j < 3; ++j) {
      int v = P.bf[3*i + j];
      if (G.Find(P.xyz[v]) < 0) { G.Add(P.xyz[v]); m.push_back(P.met[v]); }
    }
  }
}
// these sizes given back at the vertices of the periodic sides of P (the same vertices: the sides were required)
static void RestoreSideSizes3(VPiece &P, const std::vector< long > &plabs, const PointGrid &G, const std::vector< double > &m) {
  for (int i = 0; i < (int)P.blab.size( ); ++i) {
    if (std::find(plabs.begin( ), plabs.end( ), (long)P.blab[i]) == plabs.end( )) continue;
    for (int j = 0; j < 3; ++j) {
      int v = P.bf[3*i + j], g = G.Find(P.xyz[v]);
      if (g >= 0) P.met[v] = m[g];
    }
  }
}
// the periodic passes of mmg3d / parmmg3d on a piece P (one process): for each pair of plabs, the band of nlayer layers
// around its 2 sides, PeriodicPair3, glued back; nok: the pairs not unfolded, nfall: the fallbacks
static void PeriodicPasses3(VPiece &P, const std::vector< long > &plabs, long nlayer, int labi, const std::vector< long > &reqlabs,
                            const RemeshParams3 &prm, double tol, int &nok, int &nfall) {
  nok = nfall = 0;
  PointGrid Gs(tol);// the sizes wanted at the vertices of the periodic sides: given back after each pass (the sides of
  std::vector< double > ms;// the other pairs are required in a pass, mmg3d sets their sizes from their old edges)
  SideSizes3(P, plabs, Gs, ms);
  for (size_t ip = 0; ip + 1 < plabs.size( ); ip += 2) {
    const int la = plabs[ip], lb = plabs[ip + 1];
    std::vector< char > vm(P.nv( ), 0), act;
    for (int i = 0; i < (int)P.blab.size( ); ++i)
      if (P.blab[i] == la || P.blab[i] == lb) for (int j = 0; j < 3; ++j) vm[P.bf[3*i + j]] = 1;
    Band3(P, vm, nlayer, act);
    VPiece F, B, Bn;
    Split3(P, act, F, B);
    int fall = 0, ok = 1;
    if (B.nt( )) { ok = PeriodicPair3(B, la, lb, labi, reqlabs, prm, tol, Bn, fall); if (!ok) Bn = B; }
    if (!ok) nok++;
    if (fall) nfall++;
    P = Merge3(F, Bn, tol, labi);
    RestoreSideSizes3(P, plabs, Gs, ms);
    if (verbosity > 1) cout << "  -- mmg3d periodic pass " << la << "-" << lb << ": " << B.nt( ) << " tetrahedra -> " << Bn.nt( )
                            << (ok ? "" : " (not unfolded: the band touches itself, the sides stay frozen)")
                            << (fall == 1 ? ", remeshed again with nomove" : fall == 2 ? ", kept (mmg3d result not valid)" : "") << endl;
  }
}
}// namespace Mmg3S
#endif // MMG3S_HPP_
