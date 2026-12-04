// the remeshing of pieces of a surface mesh (meshS) by mmgs, shared by mmgs(Th, ..., periodic=) (plugin mmg) and
// parmmgs (plugin parmmg): a piece as arrays (SPiece), mmgs on a piece with its required edges and the size of the
// metric at its vertices (RemeshS), the check of the result and the fallback (ValidS, RemeshSafe), the preparation and
// the gluing of pieces (PrepareS, MergeS), the periodic pass (PeriodicPair: the band around a pair of periodic sides
// unfolded, remeshed with the side A free, folded back: the 2 sides discretized in the same way), the output (ToMeshS)
// to include after ff++.hpp and mmg/libmmg.h (no MPI)
#ifndef MMGSS_HPP_
#define MMGSS_HPP_
#include <array>
#include <map>
#include <set>
#include <vector>
#include <string>
#include <climits>
#include <cmath>
#include <algorithm>
namespace MmgsS {
typedef std::array< double, 3 > XYZ;
// the search of points by their coordinates up to a tolerance tol (a grid of cells of size tol: a point is looked for
// in its cell and in the 26 neighbouring cells)
struct PointGrid {
  double tol;
  std::map< std::array< long long, 3 >, std::vector< int > > cells;
  std::vector< XYZ > pts;
  explicit PointGrid(double t) : tol(t) {}
  std::array< long long, 3 > Cell(const XYZ &P) const {
    return {(long long)std::floor(P[0]/tol), (long long)std::floor(P[1]/tol), (long long)std::floor(P[2]/tol)};
  }
  int Find(const XYZ &P) const {
    std::array< long long, 3 > c = Cell(P);
    for (int i = -1; i <= 1; ++i) for (int j = -1; j <= 1; ++j) for (int k = -1; k <= 1; ++k) {
      auto it = cells.find({c[0] + i, c[1] + j, c[2] + k});
      if (it == cells.end( )) continue;
      for (int q : it->second)
        if (std::fabs(pts[q][0] - P[0]) <= tol && std::fabs(pts[q][1] - P[1]) <= tol && std::fabs(pts[q][2] - P[2]) <= tol) return q;
    }
    return -1;
  }
  int Add(const XYZ &P) { int q = pts.size( ); pts.push_back(P); cells[Cell(P)].push_back(q); return q; }
};
typedef std::pair< int, int > EKey;
static inline EKey Ek(int a, int b) { return a < b ? EKey(a, b) : EKey(b, a); }
static const int fake = -111111;// the label of the interfaces of macro_ddm.idp
// a piece of surface mesh: the vertices (x, y, z, label, size of the metric), the triangles, the edges of the user
struct SPiece {
  std::vector< XYZ > xyz;
  std::vector< double > met;
  std::vector< int > vlab, tri, tlab, bed, blab;
  int nv( ) const { return (int)vlab.size( ); }
  int nt( ) const { return (int)tlab.size( ); }
  int addv(const XYZ &P, int lab, double m) { xyz.push_back(P); vlab.push_back(lab); met.push_back(m); return nv( ) - 1; }
};
static void FromMeshS(const MeshS &Th, const KN< double > &met, SPiece &P) {
  P = SPiece( );
  for (int i = 0; i < Th.nv; ++i) P.addv({Th(i).x, Th(i).y, Th(i).z}, Th(i).lab, met[i]);
  for (int k = 0; k < Th.nt; ++k) { for (int j = 0; j < 3; ++j) P.tri.push_back(Th(k, j)); P.tlab.push_back(Th[k].lab); }
  for (int i = 0; i < Th.nbe; ++i) {
    P.bed.push_back(Th(Th.be(i)[0])); P.bed.push_back(Th(Th.be(i)[1])); P.blab.push_back(Th.be(i).lab);
  }
}
struct RemeshParams { double hmin, hmax, hausd, hgrad; long verbose; bool angle; };
// the sizes wanted at the vertices of the periodic sides (the edges of the labels plabs): G their coordinates, m their
// sizes (taken before a remeshing with these sides required: mmgs sets the size at a required vertex from the length of
// its old edges, so the periodic passes would keep the old sides)
static void SideSizesS(const SPiece &P, const std::vector< long > &plabs, PointGrid &G, std::vector< double > &m) {
  for (int i = 0; i < (int)P.blab.size( ); ++i) {
    if (std::find(plabs.begin( ), plabs.end( ), (long)P.blab[i]) == plabs.end( )) continue;
    for (int j = 0; j < 2; ++j) {
      int v = P.bed[2*i + j];
      if (G.Find(P.xyz[v]) < 0) { G.Add(P.xyz[v]); m.push_back(P.met[v]); }
    }
  }
}
// these sizes given back at the vertices of the periodic sides of P (the same vertices: the sides were required)
static void RestoreSideSizesS(SPiece &P, const std::vector< long > &plabs, const PointGrid &G, const std::vector< double > &m) {
  for (int i = 0; i < (int)P.blab.size( ); ++i) {
    if (std::find(plabs.begin( ), plabs.end( ), (long)P.blab[i]) == plabs.end( )) continue;
    for (int j = 0; j < 2; ++j) {
      int v = P.bed[2*i + j], g = G.Find(P.xyz[v]);
      if (g >= 0) P.met[v] = m[g];
    }
  }
}
// a piece remeshed by mmgs: the edges of the labels reqlabs required, the size of the metric at the vertices; out: the
// new piece, the size interpolated by mmgs at the new vertices; the edges of mmgs: those of the user (label != 0) and
// those on the boundary of the piece
static int RemeshS(const SPiece &P, const std::vector< long > &reqlabs, const RemeshParams &prm, SPiece &out, bool nomove = false) {
  MMG5_pMesh mesh = nullptr;
  MMG5_pSol sol = nullptr;
  MMGS_Init_mesh(MMG5_ARG_start, MMG5_ARG_ppMesh, &mesh, MMG5_ARG_ppMet, &sol, MMG5_ARG_end);
  int na = P.blab.size( );
  if (MMGS_Set_meshSize(mesh, P.nv( ), P.nt( ), na) != 1) return 0;
  for (int i = 0; i < P.nv( ); ++i) MMGS_Set_vertex(mesh, P.xyz[i][0], P.xyz[i][1], P.xyz[i][2], P.vlab[i], i + 1);
  for (int k = 0; k < P.nt( ); ++k) MMGS_Set_triangle(mesh, P.tri[3*k] + 1, P.tri[3*k + 1] + 1, P.tri[3*k + 2] + 1, P.tlab[k], k + 1);
  for (int i = 0; i < na; ++i) {
    MMGS_Set_edge(mesh, P.bed[2*i] + 1, P.bed[2*i + 1] + 1, P.blab[i], i + 1);
    if (std::find(reqlabs.begin( ), reqlabs.end( ), (long)P.blab[i]) != reqlabs.end( )) MMGS_Set_requiredEdge(mesh, i + 1);
  }
  if (MMGS_Set_solSize(mesh, sol, MMG5_Vertex, P.nv( ), MMG5_Scalar) != 1) return 0;
  for (int i = 0; i < P.nv( ); ++i) MMGS_Set_scalarSol(sol, P.met[i], i + 1);
  MMGS_Set_iparameter(mesh, sol, MMGS_IPARAM_verbose, prm.verbose);
  if (nomove) MMGS_Set_iparameter(mesh, sol, MMGS_IPARAM_nomove, 1);
  // the angle detection off by default: after several remeshings, small crumpled zones (tiny edges, sharp dihedral
  // angles) are seen as ridges by mmgs, which keeps their tiny edges; they accumulate up to 2 vertices nearly
  // merged (the failure of trunc and DmeshReconstruct); angle=1 for a surface with true ridges
  MMGS_Set_iparameter(mesh, sol, MMGS_IPARAM_angle, prm.angle ? 1 : 0);
  if (prm.hmin > 0) MMGS_Set_dparameter(mesh, sol, MMGS_DPARAM_hmin, prm.hmin);
  if (prm.hmax > 0) MMGS_Set_dparameter(mesh, sol, MMGS_DPARAM_hmax, prm.hmax);
  if (prm.hausd > 0) MMGS_Set_dparameter(mesh, sol, MMGS_DPARAM_hausd, prm.hausd);
  if (prm.hgrad > 0) MMGS_Set_dparameter(mesh, sol, MMGS_DPARAM_hgrad, prm.hgrad);
  int ier = MMGS_mmgslib(mesh, sol);
  if (ier == MMG5_STRONGFAILURE) { MMGS_Free_all(MMG5_ARG_start, MMG5_ARG_ppMesh, &mesh, MMG5_ARG_ppMet, &sol, MMG5_ARG_end); return 0; }
  MMG5_int np, nt, ne;
  MMGS_Get_meshSize(mesh, &np, &nt, &ne);
  out = SPiece( );
  std::vector< double > s(np);
  MMGS_Get_scalarSols(sol, s.data( ));
  for (MMG5_int i = 0; i < np; ++i) {
    double x, y, z;
    MMG5_int ref;
    int corner, req;
    MMGS_Get_vertex(mesh, &x, &y, &z, &ref, &corner, &req);
    out.addv({x, y, z}, ref, s[i]);
  }
  for (MMG5_int k = 0; k < nt; ++k) {
    MMG5_int v0, v1, v2, ref;
    int req;
    MMGS_Get_triangle(mesh, &v0, &v1, &v2, &ref, &req);
    out.tri.push_back(v0 - 1); out.tri.push_back(v1 - 1); out.tri.push_back(v2 - 1); out.tlab.push_back(ref);
  }
  std::map< EKey, int > cnt;
  for (int k = 0; k < out.nt( ); ++k) for (int e = 0; e < 3; ++e) cnt[Ek(out.tri[3*k + (e + 1)%3], out.tri[3*k + (e + 2)%3])]++;
  for (MMG5_int i = 0; i < ne; ++i) {
    MMG5_int e0, e1, ref;
    int ridge, req;
    MMGS_Get_edge(mesh, &e0, &e1, &ref, &ridge, &req);
    if (ref == 0 && cnt[Ek(e0 - 1, e1 - 1)] != 1) continue;// a ridge found by mmgs inside: not an edge of the user
    out.bed.push_back(e0 - 1); out.bed.push_back(e1 - 1); out.blab.push_back(ref);
  }
  MMGS_Free_all(MMG5_ARG_start, MMG5_ARG_ppMesh, &mesh, MMG5_ARG_ppMet, &sol, MMG5_ARG_end);
  return 1;
}
// the check of a piece remeshed by mmgs (with frozen open boundaries, mmgs can produce a triangle flipped against the
// frozen boundary, then a fold of the surface: 2 vertices very close and not joined by an edge, on which trunc and
// DmeshReconstruct fail): out is valid if (1) each triangle has the orientation of the input surface (its normal
// against the normal of the nearest input vertex) and (2) no 2 vertices are closer than 0.2 times its smallest edge
static bool ValidS(const SPiece &in, const SPiece &out) {
  if (!out.nt( )) return !in.nt( );
  auto sub = [](const XYZ &a, const XYZ &b) { return XYZ{a[0] - b[0], a[1] - b[1], a[2] - b[2]}; };
  auto cross = [](const XYZ &a, const XYZ &b) { return XYZ{a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]}; };
  auto norm = [](const XYZ &a) { return std::sqrt(a[0]*a[0] + a[1]*a[1] + a[2]*a[2]); };
  // the normals of the input vertices (the sum of the normals of their triangles, weighted by the areas)
  std::vector< XYZ > vn(in.nv( ), XYZ{0., 0., 0.});
  double hin = 0;
  for (int k = 0; k < in.nt( ); ++k) {
    const XYZ &A = in.xyz[in.tri[3*k]], &B = in.xyz[in.tri[3*k + 1]], &C = in.xyz[in.tri[3*k + 2]];
    XYZ n = cross(sub(B, A), sub(C, A));
    for (int j = 0; j < 3; ++j) for (int c = 0; c < 3; ++c) vn[in.tri[3*k + j]][c] += n[c];
    hin = std::max(hin, std::max(norm(sub(B, A)), std::max(norm(sub(C, B)), norm(sub(A, C)))));
  }
  // the input vertices in a grid of cells of size hin: the nearest one of a point (its cell and the 26 neighbours)
  std::map< std::array< long long, 3 >, std::vector< int > > grid;
  auto key = [&](const XYZ &P) { return std::array< long long, 3 >{(long long)std::floor(P[0]/hin), (long long)std::floor(P[1]/hin), (long long)std::floor(P[2]/hin)}; };
  for (int i = 0; i < in.nv( ); ++i) grid[key(in.xyz[i])].push_back(i);
  double hout = 1e300;
  for (int k = 0; k < out.nt( ); ++k) {
    const XYZ &A = out.xyz[out.tri[3*k]], &B = out.xyz[out.tri[3*k + 1]], &C = out.xyz[out.tri[3*k + 2]];
    hout = std::min(hout, std::min(norm(sub(B, A)), std::min(norm(sub(C, B)), norm(sub(A, C)))));
    XYZ n = cross(sub(B, A), sub(C, A)), g = {(A[0] + B[0] + C[0])/3, (A[1] + B[1] + C[1])/3, (A[2] + B[2] + C[2])/3};
    std::array< long long, 3 > c = key(g);
    int best = -1;
    double db = 1e300;
    for (int a = -1; a <= 1; ++a) for (int b = -1; b <= 1; ++b) for (int d = -1; d <= 1; ++d) {
      auto it = grid.find({c[0] + a, c[1] + b, c[2] + d});
      if (it == grid.end( )) continue;
      for (int i : it->second) { double dd = norm(sub(in.xyz[i], g)); if (dd < db) { db = dd; best = i; } }
    }
    if (best >= 0 && n[0]*vn[best][0] + n[1]*vn[best][1] + n[2]*vn[best][2] <= 0) return false;// flipped
  }
  // 2 vertices closer than 0.2 times the smallest edge at one of them (local: as the test of trunc; they can not be
  // joined by an edge): the candidates in a grid of cells of 0.2 hout, then the local criterion
  std::vector< double > hv(out.nv( ), 1e300);
  for (int k = 0; k < out.nt( ); ++k)
    for (int e = 0; e < 3; ++e) {
      int a = out.tri[3*k + (e + 1)%3], b = out.tri[3*k + (e + 2)%3];
      double l = norm(sub(out.xyz[a], out.xyz[b]));
      hv[a] = std::min(hv[a], l); hv[b] = std::min(hv[b], l);
    }
  double hvmax = 0;
  for (int i = 0; i < out.nv( ); ++i) if (hv[i] < 1e300) hvmax = std::max(hvmax, hv[i]);
  std::map< std::array< long long, 3 >, std::vector< int > > cells;
  const double cs = 0.2*hvmax;
  auto ckey = [&](const XYZ &P) { return std::array< long long, 3 >{(long long)std::floor(P[0]/cs), (long long)std::floor(P[1]/cs), (long long)std::floor(P[2]/cs)}; };
  for (int i = 0; i < out.nv( ); ++i) {
    if (hv[i] >= 1e300) continue;
    std::array< long long, 3 > c = ckey(out.xyz[i]);
    for (int a = -1; a <= 1; ++a) for (int b = -1; b <= 1; ++b) for (int d = -1; d <= 1; ++d) {
      auto it = cells.find({c[0] + a, c[1] + b, c[2] + d});
      if (it == cells.end( )) continue;
      for (int j : it->second) if (norm(sub(out.xyz[i], out.xyz[j])) < 0.2*std::min(hv[i], hv[j])) return false;
    }
    cells[c].push_back(i);
  }
  return true;
}
// a piece remeshed by mmgs and checked (ValidS); if the result is not valid: again with nomove=1 (no relocation of the
// vertices), then the input piece kept as it is (its boundary is unchanged: the gluing with the other pieces stays
// exact); fall: 0 remeshed, 1 remeshed with nomove, 2 kept; returns 0 if mmgs failed (strong failure)
static int RemeshSafe(const SPiece &P, const std::vector< long > &reqlabs, const RemeshParams &prm, SPiece &out, int &fall) {
  fall = 0;
  if (RemeshS(P, reqlabs, prm, out) && ValidS(P, out)) return 1;
  fall = 1;
  if (RemeshS(P, reqlabs, prm, out, true) && ValidS(P, out)) return 1;
  fall = 2;
  out = P;
  return 1;
}

// a piece split into the triangles of act (B) and the others (F), with their vertices and the edges of the user of
// their triangles (one process)
static void SplitS(const SPiece &P, const std::vector< char > &act, SPiece &F, SPiece &B) {
  for (int part = 0; part < 2; ++part) {
    SPiece &Q = part ? B : F;
    Q = SPiece( );
    std::vector< int > nn(P.nv( ), -1);
    std::set< EKey > ed;
    for (int k = 0; k < P.nt( ); ++k)
      if ((act[k] != 0) == (part == 1)) {
        for (int j = 0; j < 3; ++j) {
          int v = P.tri[3*k + j];
          if (nn[v] < 0) nn[v] = Q.addv(P.xyz[v], P.vlab[v], P.met[v]);
          Q.tri.push_back(nn[v]);
        }
        Q.tlab.push_back(P.tlab[k]);
        for (int e = 0; e < 3; ++e) ed.insert(Ek(P.tri[3*k + (e + 1)%3], P.tri[3*k + (e + 2)%3]));
      }
    for (int i = 0; i < (int)P.blab.size( ); ++i)
      if (ed.count(Ek(P.bed[2*i], P.bed[2*i + 1]))) { Q.bed.push_back(nn[P.bed[2*i]]); Q.bed.push_back(nn[P.bed[2*i + 1]]); Q.blab.push_back(P.blab[i]); }
  }
}
// the band of nlayer layers of triangles (through the vertices) around the marked vertices vm (one process)
static void BandSeq(const SPiece &P, std::vector< char > vm, long nlayer, std::vector< char > &act) {
  int nt = P.nt( );
  act.assign(nt, 0);
  for (long l = 0; l <= nlayer; ++l) {
    for (int k = 0; k < nt; ++k) if (vm[P.tri[3*k]] || vm[P.tri[3*k + 1]] || vm[P.tri[3*k + 2]]) act[k] = 1;
    for (int k = 0; k < nt; ++k) if (act[k]) vm[P.tri[3*k]] = vm[P.tri[3*k + 1]] = vm[P.tri[3*k + 2]] = 1;
  }
}
// a received piece ready for mmgs: the edges of the user except the frozen ones inside it (they are remeshed), its
// boundary edges without label of the user frozen (labi: against the remaining part or an other piece)
static SPiece PrepareS(const SPiece &B, int labi) {
  SPiece Q = B;
  Q.bed.clear( );
  Q.blab.clear( );
  std::map< EKey, int > cnt;
  for (int k = 0; k < B.nt( ); ++k) for (int e = 0; e < 3; ++e) cnt[Ek(B.tri[3*k + (e + 1)%3], B.tri[3*k + (e + 2)%3])]++;
  std::set< EKey > seen;
  for (int i = 0; i < (int)B.blab.size( ); ++i) {
    EKey key = Ek(B.bed[2*i], B.bed[2*i + 1]);
    if (B.blab[i] == labi && cnt[key] != 1) continue;// an old frozen edge inside the piece: remeshed
    if (!seen.insert(key).second) continue;
    Q.bed.push_back(B.bed[2*i]); Q.bed.push_back(B.bed[2*i + 1]); Q.blab.push_back(B.blab[i]);
  }
  for (auto &c : cnt)
    if (c.second == 1 && seen.insert(c.first).second) { Q.bed.push_back(c.first.first); Q.bed.push_back(c.first.second); Q.blab.push_back(labi); }
  return Q;
}
// the gluing of two pieces of the same process (the common vertices by their coordinates); the frozen edges (labi)
// are dropped: they are built again at each pass (PrepareS) and at the output (ToMeshS)
static SPiece MergeS(const SPiece &A, const SPiece &B, double tol, int labi) {
  SPiece P = A;
  PointGrid G(tol);
  for (int i = 0; i < A.nv( ); ++i) G.Add(A.xyz[i]);
  std::vector< int > nb(B.nv( ));
  for (int i = 0; i < B.nv( ); ++i) {
    int g = G.Find(B.xyz[i]);
    if (g < 0) { G.Add(B.xyz[i]); g = P.addv(B.xyz[i], B.vlab[i], B.met[i]); }
    nb[i] = g;
  }
  for (int k = 0; k < B.nt( ); ++k) { for (int j = 0; j < 3; ++j) P.tri.push_back(nb[B.tri[3*k + j]]); P.tlab.push_back(B.tlab[k]); }
  SPiece R = P;
  R.bed.clear( );
  R.blab.clear( );
  std::set< EKey > seen;
  for (int i = 0; i < (int)A.blab.size( ); ++i)
    if (A.blab[i] != labi && seen.insert(Ek(A.bed[2*i], A.bed[2*i + 1])).second) { R.bed.push_back(A.bed[2*i]); R.bed.push_back(A.bed[2*i + 1]); R.blab.push_back(A.blab[i]); }
  for (int i = 0; i < (int)B.blab.size( ); ++i) {
    int a = nb[B.bed[2*i]], b = nb[B.bed[2*i + 1]];
    if (B.blab[i] != labi && seen.insert(Ek(a, b)).second) { R.bed.push_back(a); R.bed.push_back(b); R.blab.push_back(B.blab[i]); }
  }
  return R;
}
// ---- the periodic pass: the periodic boundaries remeshed too, the 2 sides of a pair (A, B) discretized in the same way
// the band around A and B (on one process) is unfolded: its triangles near B translated by -T (T: the translation from
// A to B, the difference of the centroids of the middles of their edges), so the 2 sides coincide; the side A becomes
// an interior line, given to mmgs as an edge of reference (not required: mmgs splits and collapses its edges with the
// metric, as a line of the surface); then folded back: the triangles beyond the line A translated by +T, the vertices
// of the line doubled (the copy: the new side B, the exact translation of A); returns 0 if the unfolding is not
// possible (the band touches itself), the piece is then unchanged
static XYZ SideCentroid(const SPiece &P, int lab) {
  XYZ c = {0., 0., 0.};
  double w = 0;
  for (int i = 0; i < (int)P.blab.size( ); ++i)
    if (P.blab[i] == lab) {
      const XYZ &a = P.xyz[P.bed[2*i]], &b = P.xyz[P.bed[2*i + 1]];
      double l = std::sqrt((a[0] - b[0])*(a[0] - b[0]) + (a[1] - b[1])*(a[1] - b[1]) + (a[2] - b[2])*(a[2] - b[2]));
      for (int d = 0; d < 3; ++d) c[d] += l*0.5*(a[d] + b[d]);
      w += l;
    }
  if (w > 0) for (int d = 0; d < 3; ++d) c[d] /= w;
  return c;
}
static int PeriodicPair(const SPiece &B, int labA, int labB, int labi, const std::vector< long > &reqlabs, const RemeshParams &prm,
                        double tol, SPiece &out, int &fall) {
  fall = 0;
  XYZ cA = SideCentroid(B, labA), cB = SideCentroid(B, labB), T = {cB[0] - cA[0], cB[1] - cA[1], cB[2] - cA[2]};
  const double T2 = T[0]*T[0] + T[1]*T[1] + T[2]*T[2];
  if (T2 <= 0) return 0;
  auto side = [&](const XYZ &G) { return ((G[0] - cA[0])*T[0] + (G[1] - cA[1])*T[1] + (G[2] - cA[2])*T[2])/T2; };// 0: A, 1: B
  // the triangles near B (s > 1/2) translated by -T; a vertex of both groups: the band touches itself
  std::vector< char > tr(B.nt( ), 0), vgrp(B.nv( ), 0);// vgrp: 1 not translated, 2 translated, 3 both
  for (int k = 0; k < B.nt( ); ++k) {
    XYZ G = {0., 0., 0.};
    for (int j = 0; j < 3; ++j) for (int d = 0; d < 3; ++d) G[d] += B.xyz[B.tri[3*k + j]][d]/3;
    tr[k] = side(G) > 0.5;
    for (int j = 0; j < 3; ++j) vgrp[B.tri[3*k + j]] |= tr[k] ? 2 : 1;
  }
  for (int i = 0; i < B.nv( ); ++i) if (vgrp[i] == 3) return 0;
  // the unfolded piece: the translated vertices glued to the vertices of A (by their coordinates)
  SPiece U;
  PointGrid G(tol);
  std::vector< int > nu(B.nv( ), -1);
  for (int i = 0; i < B.nv( ); ++i) if (vgrp[i] == 1) { nu[i] = U.addv(B.xyz[i], B.vlab[i], B.met[i]); G.Add(B.xyz[i]); }
  for (int i = 0; i < B.nv( ); ++i)
    if (vgrp[i] == 2) {
      XYZ X = {B.xyz[i][0] - T[0], B.xyz[i][1] - T[1], B.xyz[i][2] - T[2]};
      int g = G.Find(X);
      if (g < 0) { g = U.addv(X, B.vlab[i], B.met[i]); G.Add(X); }
      else U.met[g] = std::min(U.met[g], B.met[i]);
      nu[i] = g;
    }
  for (int k = 0; k < B.nt( ); ++k) { for (int j = 0; j < 3; ++j) U.tri.push_back(nu[B.tri[3*k + j]]); U.tlab.push_back(B.tlab[k]); }
  std::set< EKey > seen;
  for (int i = 0; i < (int)B.blab.size( ); ++i) {
    if (B.blab[i] == labB) continue;// glued to A
    int a = nu[B.bed[2*i]], b = nu[B.bed[2*i + 1]];
    if (a < 0 || b < 0 || !seen.insert(Ek(a, b)).second) continue;
    U.bed.push_back(a); U.bed.push_back(b); U.blab.push_back(B.blab[i]);
  }
  SPiece Q = PrepareS(U, labi);// the boundary of the band frozen
  // the line A: an edge of reference of mmgs, not required
  std::vector< long > req;
  for (long l : reqlabs) if (l != labA && l != labB) req.push_back(l);
  SPiece R;
  if (!RemeshSafe(Q, req, prm, R, fall)) return 0;
  // folded back: the triangles beyond the line A (s < 0) translated by +T, the vertices of the line doubled
  std::vector< char > rt(R.nt( ), 0), rg(R.nv( ), 0);
  for (int k = 0; k < R.nt( ); ++k) {
    XYZ Gk = {0., 0., 0.};
    for (int j = 0; j < 3; ++j) for (int d = 0; d < 3; ++d) Gk[d] += R.xyz[R.tri[3*k + j]][d]/3;
    rt[k] = side(Gk) < 0;
    for (int j = 0; j < 3; ++j) rg[R.tri[3*k + j]] |= rt[k] ? 2 : 1;
  }
  std::vector< char > online(R.nv( ), 0);
  for (int i = 0; i < (int)R.blab.size( ); ++i) if (R.blab[i] == labA) online[R.bed[2*i]] = online[R.bed[2*i + 1]] = 1;
  for (int i = 0; i < R.nv( ); ++i) if (rg[i] == 3 && !online[i]) return 0;// a triangle across the line: not possible
  out = SPiece( );
  std::vector< int > n1(R.nv( ), -1), n2(R.nv( ), -1);
  for (int i = 0; i < R.nv( ); ++i) {
    if (rg[i] & 1) n1[i] = out.addv(R.xyz[i], R.vlab[i], R.met[i]);
    if (rg[i] & 2) n2[i] = out.addv({R.xyz[i][0] + T[0], R.xyz[i][1] + T[1], R.xyz[i][2] + T[2]}, R.vlab[i], R.met[i]);
  }
  for (int k = 0; k < R.nt( ); ++k) {
    for (int j = 0; j < 3; ++j) out.tri.push_back(rt[k] ? n2[R.tri[3*k + j]] : n1[R.tri[3*k + j]]);
    out.tlab.push_back(R.tlab[k]);
  }
  for (int i = 0; i < (int)R.blab.size( ); ++i) {
    int a = R.bed[2*i], b = R.bed[2*i + 1];
    if (R.blab[i] == labA) {// the side A and its copy, the side B
      if (n1[a] >= 0 && n1[b] >= 0) { out.bed.push_back(n1[a]); out.bed.push_back(n1[b]); out.blab.push_back(labA); }
      if (n2[a] >= 0 && n2[b] >= 0) { out.bed.push_back(n2[a]); out.bed.push_back(n2[b]); out.blab.push_back(labB); }
      continue;
    }
    if (n1[a] >= 0 && n1[b] >= 0) { out.bed.push_back(n1[a]); out.bed.push_back(n1[b]); out.blab.push_back(R.blab[i]); }
    else if (n2[a] >= 0 && n2[b] >= 0) { out.bed.push_back(n2[a]); out.bed.push_back(n2[b]); out.blab.push_back(R.blab[i]); }
  }
  return 1;
}
// the output mesh: the edges of the user except the frozen ones (labi), the other edges of the boundary of the piece
// get the label of the interfaces (-111111); the label of a vertex: the one of an edge of the user, 0 otherwise
static MeshS *ToMeshS(const SPiece &P, int labi) {
  std::map< EKey, int > cnt;
  for (int k = 0; k < P.nt( ); ++k) for (int e = 0; e < 3; ++e) cnt[Ek(P.tri[3*k + (e + 1)%3], P.tri[3*k + (e + 2)%3])]++;
  std::vector< int > be, bl;
  std::set< EKey > seen;
  for (int i = 0; i < (int)P.blab.size( ); ++i) {
    EKey key = Ek(P.bed[2*i], P.bed[2*i + 1]);
    if (P.blab[i] == labi || !cnt.count(key) || !seen.insert(key).second) continue;
    be.push_back(P.bed[2*i]); be.push_back(P.bed[2*i + 1]); bl.push_back(P.blab[i]);
  }
  for (auto &c : cnt)
    if (c.second == 1 && seen.insert(c.first).second) { be.push_back(c.first.first); be.push_back(c.first.second); bl.push_back(fake); }
  int nv = P.nv( ), nt = P.nt( ), nbe = bl.size( );
  Vertex3 *v = new Vertex3[nv];
  TriangleS *t = new TriangleS[nt];
  BoundaryEdgeS *b = new BoundaryEdgeS[nbe];
  std::vector< int > vl(nv, 0);
  for (int i = 0; i < nbe; ++i) for (int j = 0; j < 2; ++j) if (!vl[be[2*i + j]] && bl[i] != fake) vl[be[2*i + j]] = bl[i];
  for (int i = 0; i < nv; ++i) { v[i].x = P.xyz[i][0]; v[i].y = P.xyz[i][1]; v[i].z = P.xyz[i][2]; v[i].lab = vl[i]; }
  for (int k = 0; k < nt; ++k) { int iv[3] = {P.tri[3*k], P.tri[3*k + 1], P.tri[3*k + 2]}; t[k].set(v, iv, P.tlab[k]); }
  for (int i = 0; i < nbe; ++i) { int iv[2] = {be[2*i], be[2*i + 1]}; b[i].set(v, iv, bl[i]); }
  return new MeshS(nv, nt, nbe, v, t, b, 1);
}
}// namespace MmgsS
#endif // MMGSS_HPP_
