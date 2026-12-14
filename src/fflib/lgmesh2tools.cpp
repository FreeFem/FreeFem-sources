// Mesh tools on the generic 2D mesh (language type mesh2, class Fem2D::Mesh2), batch "native":
//   movemesh, checkmovemesh, trunc, change, emptymesh, gluing (+, gluemesh), splitmesh, the constructor from a file,
//   savemesh (all the formats of the old 2D mesh), readmesh2, and the accessors of the old 2D mesh missing on mesh2.
// All the tools build the arrays of Vertex2 / Triangle2 / BoundaryEdge2 and call the constructor of Mesh2 (no old
// Fem2D::Mesh); the bamg file formats of savemesh / readmesh2 go through bamg (mesh2tobamg / bamg2mesh2).
// Each section says the kernel file where the code belongs.
#include "ff++.hpp"
#include "AFunction_ext.hpp"
#include "lgmesh.hpp"

using namespace Fem2D;

typedef Mesh2::Vertex Vertex2;

// ----------------------------------------------------------------------------------------------------------------
// Common: a mesh as plain arrays, and the construction of the Mesh2             (kernel: src/femlib/Mesh2dn.cpp)
// ----------------------------------------------------------------------------------------------------------------
struct RawVertex2 {
  double x, y;
  int lab;
};
struct RawTriangle2 {
  int v[3];
  int lab;
};
struct RawEdge2 {
  int v[2];
  int lab;
};
struct RawMesh2 {
  std::vector< RawVertex2 > v;
  std::vector< RawTriangle2 > t;
  std::vector< RawEdge2 > b;
};

static Mesh2 *BuildMesh2(const RawMesh2 &M) {
  int nv = M.v.size( ), nt = M.t.size( ), nbe = M.b.size( );
  Vertex2 *v = new Vertex2[nv];
  Triangle2 *t = new Triangle2[nt];
  BoundaryEdge2 *b = new BoundaryEdge2[nbe];
  for (int i = 0; i < nv; ++i) {
    v[i].x = M.v[i].x;
    v[i].y = M.v[i].y;
    v[i].lab = M.v[i].lab;
  }
  for (int k = 0; k < nt; ++k) {
    int iv[3] = {M.t[k].v[0], M.t[k].v[1], M.t[k].v[2]};
    t[k].set(v, iv, M.t[k].lab);
  }
  for (int i = 0; i < nbe; ++i) {
    int iv[2] = {M.b[i].v[0], M.b[i].v[1]};
    b[i].set(v, iv, M.b[i].lab);
  }
  return new Mesh2(nv, nt, nbe, v, t, b);
}

static int ChangeLab2(const map< int, int > &m, int lab) {
  map< int, int >::const_iterator i = m.find(lab);
  if (i != m.end( )) lab = i->second;
  return lab;
}

// the values of the two expressions U, V at the vertices of the mesh (as in MoveMesh / CheckMoveMesh of the 2D mesh:
// each vertex is seen from the first triangle which contains it)
static void EvalAtVertices(Stack stack, const Mesh2 &Th, Expression U, Expression V, KN< double > &u, KN< double > &v) {
  MeshPoint *mp(MeshPointStack(stack)), mps = *mp;
  const double infini = DBL_MAX;
  u = infini;
  for (int it = 0; it < Th.nt; it++)
    for (int iv = 0; iv < 3; iv++) {
      int i = Th(it, iv);
      if (u[i] == infini) {
        mp->setP(&Th, it, iv);
        u[i] = GetAny< double >((*U)(stack));
        v[i] = GetAny< double >((*V)(stack));
      }
    }
  *mp = mps;
}

// ----------------------------------------------------------------------------------------------------------------
// 1. movemesh(Th2,[X,Y]) and checkmovemesh(Th2,[X,Y])                             (kernel: src/fflib/lgmesh.cpp)
// ----------------------------------------------------------------------------------------------------------------
// port of MoveTheMesh (lgmesh.cpp): same vertices, triangles (all reversed if the total area is negative), labels
const Mesh2 *MoveTheMesh2(const Mesh2 &Th, const KN_< double > &U, const KN_< double > &V) {
  int nbv = Th.nv, nbt = Th.nt, neb = Th.nbe;
  RawMesh2 M;
  M.v.resize(nbv);
  for (int i = 0; i < nbv; i++) {
    M.v[i].x = U[i];
    M.v[i].y = V[i];
    M.v[i].lab = Th(i).lab;
  }
  double atotal = 0, atotal0 = 0;
  for (int i = 0; i < nbt; i++) {
    atotal0 += Th[i].mesure( );
    int i0 = Th(i, 0), i1 = Th(i, 1), i2 = Th(i, 2);
    atotal += det(R2(U[i0], V[i0]), R2(U[i1], V[i1]), R2(U[i2], V[i2])) / 2;
  }
  double eps = 1e-6 * max(abs(atotal), 1e-100) / atotal0;
  bool rev = (atotal < 0);
  if (verbosity > 2 && rev)
    cout << "  -- movemesh negatif tranfomation => reverse all triangle (old area " << atotal0 << ") ( new area  "
         << atotal << ") " << endl;
  int nberr = 0;
  M.t.reserve(nbt);
  for (int i = 0; i < nbt; i++) {
    int i0 = Th(i, 0), i1 = Th(i, 1), i2 = Th(i, 2);
    if (rev) swap(i1, i2);
    R a = det(R2(U[i0], V[i0]), R2(U[i1], V[i1]), R2(U[i2], V[i2])) / 2;
    if (a < Th[i].mesure( ) * eps) {
      nberr++;
      if (verbosity > 1) {
        if (nberr == 1) cerr << "Erreur: MoveMesh ";
        cerr << " T = " << Th[i] << endl;
      }
      if (nberr < verbosity * 5) {
        cerr << " " << i;
        if (nberr % 5) cerr << "\n\t";
      }
    } else {
      RawTriangle2 T = {{i0, i1, i2}, (int)Th[i].lab};
      M.t.push_back(T);
    }
  }
  if (nberr) {
    if (verbosity) cerr << "Error movemesh: " << nberr << " triangles was reverse  (=> no move)" << endl;
    cout << " u min " << U.min( ) << " max " << U.max( ) << endl;
    cout << " v min " << V.min( ) << " max " << V.max( ) << endl;
    throw(ErrorExec("Error move mesh triangles was reverse", 1));
    return 0;
  }
  M.b.resize(neb);
  for (int i = 0; i < neb; i++) {
    int i1 = Th(Th.be(i)[0]), i2 = Th(Th.be(i)[1]);
    if (rev) swap(i1, i2);
    M.b[i].v[0] = i1;
    M.b[i].v[1] = i2;
    M.b[i].lab = Th.be(i).lab;
  }
  return BuildMesh2(M);
}

class MoveMesh2d : public E_F0mps {
 public:
  typedef pmesh2 Result;
  Expression getmesh;
  Expression U, V;

  MoveMesh2d(const basicAC_F0 &args) {
    args.SetNameParam( );    // no named parameter (as the movemesh of the 2D mesh)
    getmesh = to< pmesh2 >(args[0]);
    const E_Array *a = dynamic_cast< const E_Array * >(args[1].LeftValue( ));
    ffassert(a);
    if (a->size( ) != 2) CompileError("movemesh(Th,[u,v],...) need 2 componate in array ", atype< pmesh2 >( ));
    U = to< double >((*a)[0]);
    V = to< double >((*a)[1]);
    // the 2D mesh takes other arguments (functions to move with the mesh) but stops on them at run time
    if (args.size( ) > 2) CompileError("movemesh(Th,[u,v],sol...): the move of the solutions is not written (as for the 2D mesh)", atype< pmesh2 >( ));
  }
  static ArrayOfaType typeargs( ) { return ArrayOfaType(atype< pmesh2 >( ), atype< E_Array >( ), true); }
  static E_F0 *f(const basicAC_F0 &args) { return new MoveMesh2d(args); }
  AnyType operator( )(Stack stack) const {
    const Mesh2 *Thh = GetAny< pmesh2 >((*getmesh)(stack));
    ffassert(Thh);
    KN< double > u(Thh->nv), v(Thh->nv);
    EvalAtVertices(stack, *Thh, U, V, u, v);
    const Mesh2 *pth = MoveTheMesh2(*Thh, u, v);
    Add2StackOfPtr2FreeRC(stack, pth);
    return SetAny< pmesh2 >(pth);
  }
  operator aType( ) const { return atype< Result >( ); }
};

class CheckMoveMesh2d : public E_F0mps {
 public:
  typedef double Result;
  Expression getmesh;
  Expression U, V;

  CheckMoveMesh2d(const basicAC_F0 &args) {
    args.SetNameParam( );
    getmesh = to< pmesh2 >(args[0]);
    const E_Array *a = dynamic_cast< const E_Array * >(args[1].LeftValue( ));
    ffassert(a);
    if (a->size( ) != 2) CompileError("CheckMoveMesh(Th,[u,v]) need 2 componate in array ", atype< pmesh2 >( ));
    U = to< double >((*a)[0]);
    V = to< double >((*a)[1]);
  }
  static ArrayOfaType typeargs( ) { return ArrayOfaType(atype< pmesh2 >( ), atype< E_Array >( ), false); }
  static E_F0 *f(const basicAC_F0 &args) { return new CheckMoveMesh2d(args); }
  AnyType operator( )(Stack stack) const {
    const Mesh2 *Thh = GetAny< pmesh2 >((*getmesh)(stack));
    ffassert(Thh);
    const Mesh2 &Th(*Thh);
    KN< double > u(Th.nv), v(Th.nv);
    EvalAtVertices(stack, Th, U, V, u, v);
    double minarea = DBL_MAX;
    for (int t = 0; t < Th.nt; t++) {
      int i0 = Th(t, 0), i1 = Th(t, 1), i2 = Th(t, 2);
      minarea = Min(minarea, det(R2(u[i0], v[i0]), R2(u[i1], v[i1]), R2(u[i2], v[i2])));
    }
    return SetAny< double >(minarea / 2.);
  }
  operator aType( ) const { return atype< double >( ); }
};

// ----------------------------------------------------------------------------------------------------------------
// Split of the triangles (used by trunc and splitmesh)                             (kernel: src/femlib/Mesh2dn.cpp)
// ----------------------------------------------------------------------------------------------------------------
namespace Fem2D {
  // the Delaunay mesh generator of the kernel (src/femlib/mshptg.cpp), used by the old 2D mesh for the non uniform
  // split and for emptymesh
  extern int mshptg8_(double *cr, double *h, long *c, long *nu, long *nbs, long nbsmx, long *tri, long *arete,
                      long nba, long *sd, long nbsd, long *reft, long *nbt, double coef, double puis, long *err);
}    // namespace Fem2D

static inline double rho2(const Triangle2 &K) {
  return 2 * K.mesure( ) / (K.lenEdge(0) + K.lenEdge(1) + K.lenEdge(2));
}

// Port of the constructor  Mesh::Mesh(const Mesh &Th, int *split, bool WithMortar = false, int label)  of fem.cpp:
// the triangle k of Th is cut in split[k]^2 triangles (removed if split[k] == 0); label is the label of the new
// boundary edges.  Same algorithm in the same order, so the same numbering of the vertices (the old vertices first,
// in their order, then the vertices of the edges, then the internal ones), of the triangles and of the boundary edges.
// If the split is not uniform, the triangles are rebuilt by the Delaunay generator mshptg8_, as for the old mesh.
static void SplitMesh2(const Mesh2 &Th, const int *split, int label, RawMesh2 &M) {
  typedef EF23::GTree< Vertex2 > GTree2;
  R2 Pmin, Pmax;
  Th.BoundingBox(Pmin, Pmax);
  int nt = 0, nv = 0, neb = 0;
  int nebi = 0;     // number of internal edges
  int nbsdd = 0;
  int splitmin = 100, splitmax = 0;
  for (int i = 0; i < Th.nt; i++) {
    if (split[i] < 0 || split[i] > 64) ExecError("trunc / splitmesh of a mesh2: the split of a triangle must be in [0,64]");
    if (split[i]) {
      splitmin = Min(splitmin, split[i]);
      splitmax = Max(splitmax, split[i]);
      nt += NbOfSubTriangle(split[i]);
    }
  }
  M.v.clear( );
  M.t.clear( );
  M.b.clear( );
  if (nt == 0) return;    // no triangle: empty mesh
  bool constsplit = splitmin == splitmax;
  bool noregenereration = constsplit;
  if (verbosity > 2)
    cout << "  -  Mesh construct : from " << &Th << " split min " << splitmin << "  max " << splitmax
         << ", recreate " << !noregenereration << " label =" << label << endl;

  // the boundary edge of 2 vertices (as Mesh::TheBoundaryEdge: the last one in case of duplicates)
  map< pair< int, int >, int > bemap;
  for (int ib = 0; ib < Th.nbe; ++ib) {
    int i0 = Th(Th.be(ib)[0]), i1 = Th(Th.be(ib)[1]);
    bemap[make_pair(Min(i0, i1), Max(i0, i1))] = ib;
  }
  auto TheBoundaryEdge = [&](int i0, int i1) -> int {
    map< pair< int, int >, int >::const_iterator p = bemap.find(make_pair(Min(i0, i1), Max(i0, i1)));
    return p == bemap.end( ) ? -1 : p->second;
  };
  auto VerticesNumberOfEdge = [&](int k, int j, int &j0, int &j1) {
    j0 = Th(k, (j + 1) % 3);
    j1 = Th(k, (j + 2) % 3);
  };

  // count the boundary edges and a bound of the number of vertices
  int nvmax = 0;
  {
    KN< bool > setofv(Th.nv, false);
    for (int i = 0; i < Th.nt; i++)
      if (split[i]) {
        nbsdd++;
        for (int j = 0; j < 3; j++) {
          int jt = j, it = Th.ElementAdj(i, jt);
          if (it == i || it < 0)
            neb += split[i];    // on the boundary
          else if (!split[it])
            neb += split[i];    // the neighbour is removed
          else {                // in the domain and the neighbour is kept
            int ie0, ie1;
            VerticesNumberOfEdge(i, j, ie0, ie1);
            int pbe = TheBoundaryEdge(ie0, ie1);
            if (pbe >= 0 && Th(Th.be(pbe)[0]) == ie0) neb += max(split[i], split[it]);    // internal boundary edge
            if (pbe < 0 && (ie0 < ie1)) nebi += max(split[i], split[it]);                 // internal edge
          }
        }
        for (int j = 0; j < 3; j++)
          if (!setofv[Th(i, j)]) {
            setofv[Th(i, j)] = true;
            nvmax++;
          }
      }
  }
  int nebmax = neb, nebimax = nebi, nbsddmax = nbsdd;
  for (int i = 0; i < Th.nt; i++)
    if (split[i]) nvmax += NbOfSubInternalVertices(split[i]) - 3;

  // the minimal size of the new mesh
  R hm = rho2(Th[0]);
  for (int it = 0; it < Th.nt; it++)
    if (split[it]) hm = Min(hm, rho2(Th[it]) / (R)split[it]);
  R seuil = hm / splitmax / 4.0;
  Vertex2 *vertices = new Vertex2[nvmax];    // work array: the quadtree keeps pointers on it
  GTree2 *quadtree = new GTree2(vertices, Pmin, Pmax, 0);    // empty quadtree
  long iseuilhm = (long)(quadtree->coef * hm);
  if (iseuilhm == 0) {
    cerr << " The generated 2d mesh is too fine: hmin = " << hm << " < " << 1. / quadtree->coef << endl;
    delete quadtree;
    delete[] vertices;
    ExecError("trunc / splitmesh of a mesh2: the generated mesh is too fine");
  }
  KN< int > o2nv(Th.nv, -1);    // old vertex -> new vertex
  {    // the old vertices first, in the same order
    KN< bool > setofv(Th.nv, false);
    for (int i = 0; i < Th.nt; ++i)
      if (split[i])
        for (int j = 0; j < 3; ++j) setofv[Th(i, j)] = true;
    for (int i = 0; i < Th.nv; ++i)
      if (setofv[i]) {
        Vertex2 *pV = quadtree->ToClose(Th(i), seuil);
        if (pV == 0) {
          vertices[nv].x = Th(i).x;
          vertices[nv].y = Th(i).y;
          vertices[nv].lab = Th(i).lab;
          quadtree->Add(vertices[nv]);
          o2nv[i] = nv++;
        } else
          o2nv[i] = pV - vertices;
      }
    if (verbosity > 3) {    // as the old 2D mesh
      cout << "  --- number of old vertices use: " << nv << endl;
      cout << "  --- number of  neb : " << nebmax << endl;
    }
  }
  std::vector< RawEdge2 > bedges(nebmax), bedgesi(nebimax);
  KN< int > sdd(Th.nt);
  sdd = 0;
  // the boundary edges (bedges) and the internal edges (bedgesi, to force them in the regeneration)
  neb = 0;
  nebi = 0;
  nbsdd = 0;
  for (int it = 0; it < Th.nt; it++)
    if (split[it]) {
      for (int jt = 0; jt < 3; jt++) {
        int jtt = jt, itt = Th.ElementAdj(it, jtt);
        int ie0, ie1;
        int re = label;
        VerticesNumberOfEdge(it, jt, ie0, ie1);
        int pbe = TheBoundaryEdge(ie0, ie1);
        bool bbe = (itt == it || itt < 0 || !split[itt] || (pbe >= 0 && Th(Th.be(pbe)[0]) == ie0));
        std::vector< RawEdge2 > &bbedges = bbe ? bedges : bedgesi;
        int &nneb = bbe ? neb : nebi;
        int nnebmax = bbe ? nebmax : nebimax;
        int offset = bbe ? 0 : nebmax;
        if (bbe || (pbe < 0 && (ie0 < ie1))) {    // boundary or internal edge
          int sens = 1;
          int n = split[it];
          if (itt >= 0) n = max(n, split[itt]);
          if (!n) continue;
          if (pbe >= 0) {
            re = Th.be(pbe).lab;
            // The old tool changes the sens here when the boundary edge is not oriented like the triangle (border
            // of a hole given clockwise): wrong, as the new edges below go from ie0 to ie1, so the triangle it is
            // always on their left.  With the change of sens (and n == 1) the subdomain of the triangle was put on
            // the side of the hole and the triangle was lost.  Not reproduced on mesh2.
          }
          int pva = o2nv[ie0], pvb = o2nv[ie1];
          int pv0 = pva;
          R2 A(vertices[pva]), B(vertices[pvb]);
          R la = 1, lb = 0, delta = 1.0 / n;
          for (int j = 1; j < n; j++) {
            sens = 1;
            la -= delta;
            lb += delta;
            ffassert(nv < nvmax);
            int pv1 = nv;
            R2 P = A * la + B * lb;
            vertices[nv].x = P.x;
            vertices[nv].y = P.y;
            vertices[nv].lab = re;
            quadtree->Add(vertices[nv]);
            nv++;
            ffassert(nneb < nnebmax);
            bbedges[nneb].v[0] = pv0;
            bbedges[nneb].v[1] = pv1;
            bbedges[nneb].lab = re;
            nneb++;
            pv0 = pv1;
          }
          ffassert(nneb < nnebmax);
          bbedges[nneb].v[0] = pv0;
          bbedges[nneb].v[1] = pvb;
          bbedges[nneb].lab = re;
          sdd[it] = (1 + (nneb++ + offset)) * sens;    // number of the last edge, with its sens
          if (itt >= 0 && itt != it) sdd[itt] = -sdd[it];
        }
      }
      nbsdd++;
    }
  ffassert(neb == nebmax);
  ffassert(nebi == nebimax);
  ffassert(nbsdd == nbsddmax);

  // the new vertices and the new triangles
  M.t.resize(nt);
  int kt = 0, nwarm = 0;
  for (int K = 0; K < Th.nt; K++) {
    const Triangle2 &T(Th[K]);
    R2 A(T[0]), B(T[1]), C(T[2]);
    long N = split[K];
    if (!N) continue;
    long N2 = N * N;
    int vt[3];
    for (int n = 0; n < N2; n++, kt++) {    // loop on the sub triangles
      for (int j = 0; j < 3; j++) {
        R2 PTj = SubTriangle(N, n, j);
        R la = 1 - PTj.x - PTj.y, lb = PTj.x, lc = PTj.y;
        R lmin = Min(la, lb, lc);
        R2 Pj = A * la + B * lb + C * lc;
        Vertex2 *pV = quadtree->ToClose(Pj, seuil, true);
        bool addv = !pV;
        if (!noregenereration && pV == 0) addv = lmin > 1e-5;    // the points of the edges are already there
        if (addv) {    // new internal vertex
          ffassert(nv < nvmax);
          vertices[nv].x = Pj.x;
          vertices[nv].y = Pj.y;
          vertices[nv].lab = 0;
          pV = vertices + nv;
          quadtree->Add(*pV);
          nv++;
        }
        if (noregenereration) {
          ffassert(pV);
          vt[j] = pV - vertices;
        }
      }
      if (noregenereration) {
        R2 A = vertices[vt[0]], B = vertices[vt[1]], C = vertices[vt[2]];
        R a = ((B - A) ^ (C - A)) * 0.5;
        if (a < 0 && nwarm++ < 10 && verbosity > 9) cout << " warning: bad oriantiation in trunc " << kt << " " << a << endl;
        if (!(a > 0)) swap(vt[1], vt[2]);
        M.t[kt].v[0] = vt[0];
        M.t[kt].v[1] = vt[1];
        M.t[kt].v[2] = vt[2];
        M.t[kt].lab = T.lab;
      }
    }
  }
  if (verbosity > 3) {
    cout << "  - regeneration = " << !noregenereration << endl;
    cout << "  - Nb of vertices       " << nv << endl;
    cout << "  - Nb of triangle       " << nt << endl;
    cout << "  - Nb of boundary edges " << neb << endl;
  }
  if (!noregenereration) {    // the triangles are rebuilt by the Delaunay generator
    long nba = neb + nebi;
    long nbsd = nbsdd;
    long *sd = new long[2 * nbsd + 2];
    sd[0] = -1;
    sd[1] = Th[0].lab;
    long nbs = nv, nbsmax = nv, err = 0;
    long nbtmax = 2 * nbsmax;
    long *arete = new long[2 * nba];
    long *nu = new long[6 * nbtmax];
    long *c = new long[2 * nbsmax];
    long *tri = new long[Max((4 * nbsmax + 2 * nbsd), nba)];
    long *reft = new long[nbtmax];
    double *cr = new double[(2 * nbsmax + 2)];
    double *h = new double[nbsmax];
    for (int i = 0, k = 0; i < nv; i++) {
      cr[k++] = vertices[i].x;
      cr[k++] = vertices[i].y;
      h[i] = 1;
    }
    {
      int k = 0;
      for (int i = 0; i < neb; i++) {
        arete[k++] = bedges[i].v[0] + 1;
        arete[k++] = bedges[i].v[1] + 1;
      }
      for (int i = 0; i < nebi; i++) {
        arete[k++] = bedgesi[i].v[0] + 1;
        arete[k++] = bedgesi[i].v[1] + 1;
      }
    }
    for (int it = 0, j = 0; it < Th.nt; it++)
      if (split[it]) {    // one subdomain by old triangle
        ffassert(sdd[it]);
        sd[j++] = sdd[it];
        sd[j++] = Th[it].lab;
      }
    long nbt = 0;
    mshptg8_(cr, h, c, nu, &nbs, nbs, tri, arete, nba, (long *)sd, nbsd, reft, &nbt, .25, .75, &err);
    if (!(err == 0 && nbt != 0)) {
      cerr << " Error mesh generation in mshptg : err = " << err << " nb triangles = " << nbt << endl;
      ffassert(err == 0 && nbt != 0);
    }
    // keep the triangles which are in a kept triangle of Th (holes), with its region
    kt = 0;
    for (int i = 0, k = 0; i < nbt; i++, k += 3) {
      reft[i] = -1;
      R2 A = vertices[nu[k] - 1], B = vertices[nu[k + 1] - 1], C = vertices[nu[k + 2] - 1];
      R2 G = (A + B + C) / 3., PHat;
      bool outside;
      const Triangle2 *t = Th.Find(G, PHat, outside, 0);
      if (!outside) {
        int k = Th(t);
        if (split[k]) {
          reft[i] = k;
          kt++;
        }
      }
    }
    nt = kt;
    if (verbosity > 3) cout << "  - Nb Triangles = " << nt << " remove triangle in hole :" << nbt - nt << endl;
    M.t.resize(nt);
    kt = 0;
    for (int i = 0, k = 0; i < nbt; i++, k += 3)
      if (reft[i] >= 0) {
        M.t[kt].v[0] = nu[k] - 1;
        M.t[kt].v[1] = nu[k + 1] - 1;
        M.t[kt].v[2] = nu[k + 2] - 1;
        M.t[kt++].lab = Th[reft[i]].lab;
      }
    ffassert(kt == nt);
    delete[] arete;
    delete[] nu;
    delete[] c;
    delete[] tri;
    delete[] reft;
    delete[] cr;
    delete[] h;
    delete[] sd;
  }
  M.v.resize(nv);
  for (int i = 0; i < nv; ++i) {
    M.v[i].x = vertices[i].x;
    M.v[i].y = vertices[i].y;
    M.v[i].lab = vertices[i].lab;
  }
  M.b = bedges;
  delete quadtree;
  delete[] vertices;
}

// Port of Mesh::renum (gibbs.cpp): renumbering of the vertices by the Gibbs method (only if the skyline decreases),
// with the Gibbs renumbering shared by the kernel and the plugins (GibbsRenumbering2d, lgmesh2bamg.cpp)
// returns true if the numbering has changed
static bool RenumMesh2(RawMesh2 &M) {
  long nv = M.v.size( ), nt = M.t.size( );
  std::vector< int > tri(3 * nt + 1);
  for (long k = 0; k < nt; ++k)
    for (int j = 0; j < 3; ++j) tri[3 * k + j] = M.t[k].v[j];
  std::vector< long > r;
  if (GibbsRenumbering2d(nv, nt, &tri[0], r)) {
    std::vector< RawVertex2 > f(M.v);
    for (int i = 0; i < nv; ++i) M.v[r[i]] = f[i];
    for (int j = 0; j < nt; ++j)
      for (int i = 0; i < 3; ++i) M.t[j].v[i] = r[M.t[j].v[i]];
    for (size_t j = 0; j < M.b.size( ); ++j)
      for (int i = 0; i < 2; ++i) M.b[j].v[i] = r[M.b[j].v[i]];
    return true;
  }
  return false;
}

// The mesh M built by the split of Th (SplitMesh2) locates the points with a quadtree on the bounding box of Th,
// as the old 2D mesh, which keeps the quadtree made by the split constructor (see SetFindBox, Mesh2dn.hpp)
static void SetFindBoxOfSplit(const Mesh2 &M, const Mesh2 &Th) {
  if (!Th.nv || !M.nv) return;
  R2 Pmin, Pmax;
  Pmin = Pmax = Th.vertices[0];    // as Mesh::BoundingBox
  for (int i = 0; i < Th.nv; ++i) {
    const R2 &P = Th.vertices[i];
    Pmin.x = Min(Pmin.x, P.x);
    Pmin.y = Min(Pmin.y, P.y);
    Pmax.x = Max(Pmax.x, P.x);
    Pmax.y = Max(Pmax.y, P.y);
  }
  SetFindBox(M, Pmin, Pmax);
}

// ----------------------------------------------------------------------------------------------------------------
// 2. trunc(Th2, boolean expression, split=, label=, new2old=, old2new=, renum=, labels=, region=, flabel=, fregion=)
//                                                                                   (kernel: src/fflib/lgmesh.cpp)
// ----------------------------------------------------------------------------------------------------------------
struct Op_trunc_mesh2d : public OneOperator {
  class Op : public E_F0mps {
   public:
    static basicAC_F0::name_and_type name_param[];
    static const int n_name_param = 9;
    Expression nargs[n_name_param];
    Expression getmesh, bbb;
    long arg(int i, Stack stack, long a) const { return nargs[i] ? GetAny< long >((*nargs[i])(stack)) : a; }
    bool arg(int i, Stack stack, bool a) const { return nargs[i] ? GetAny< bool >((*nargs[i])(stack)) : a; }
    KN< long > *arg(int i, Stack stack) const { return nargs[i] ? GetAny< KN< long > * >((*nargs[i])(stack)) : 0; }
    Op(const basicAC_F0 &args, Expression t, Expression b) : getmesh(t), bbb(b) {
      args.SetNameParam(n_name_param, name_param, nargs);
    }
    AnyType operator( )(Stack s) const;
  };
  E_F0 *code(const basicAC_F0 &args) const { return new Op(args, to< pmesh2 >(args[0]), to< bool >(args[1])); }
  Op_trunc_mesh2d( ) : OneOperator(atype< pmesh2 >( ), atype< pmesh2 >( ), atype< bool >( )) {}
};

basicAC_F0::name_and_type Op_trunc_mesh2d::Op::name_param[Op_trunc_mesh2d::Op::n_name_param] = {
  {"split", &typeid(long)},   {"label", &typeid(long)},        {"new2old", &typeid(KN< long > *)},
  {"old2new", &typeid(KN< long > *)}, {"renum", &typeid(bool)}, {"labels", &typeid(KN_< long >)},
  {"region", &typeid(KN_< long >)},   {"flabel", &typeid(long)}, {"fregion", &typeid(long)},
};

// the labels of the boundary edges (flab) and the regions (freg) of the mesh M (= BuildMesh2(R)) are computed as the
// trunc of the 2D mesh does (the expressions are evaluated at the middle of the edge / at the barycentre, on the
// new mesh) and stored in R and in the mesh; mape / mapt are the changes of labels / regions seen by the expressions
static bool SetLabelsByExpr(Stack stack, RawMesh2 &R, Mesh2 &Th, const map< int, int > &mape, const map< int, int > &mapt,
                            Expression flab, Expression freg) {
  if (!flab && !freg) return false;
  MeshPoint *mp = MeshPointStack(stack), mps = *mp;
  R2 PtHat(1. / 3, 1. / 3.);
  for (int i = 0; i < Th.nt; i++) {
    int lab = ChangeLab2(mapt, Th[i].lab);
    if (freg) {
      mp->set(Th, Th[i](PtHat), PtHat, Th[i], lab);
      R.t[i].lab = Th.t(i).lab = GetAny< long >((*freg)(stack));
    }
  }
  for (int i = 0; i < Th.nbe; i++) {
    int ke, k = Th.BoundaryElement(i, ke);
    const Triangle2 &K(Th[k]);
    int l1 = ChangeLab2(mape, Th.be(i).lab);
    if (flab) {
      R2 E = K.Edge(ke);
      double le = sqrt((E, E));
      double sa = 0.5, sb = 1 - sa;
      R2 PA(TriangleHat[VerticesOfTriangularEdge[ke][0]]), PB(TriangleHat[VerticesOfTriangularEdge[ke][1]]);
      R2 Pt(PA * sa + PB * sb);
      mp->set(Th, K(Pt), Pt, K, l1, R2(E.y, -E.x) / le, ke);
      R.b[i].lab = Th.borderelements[i].lab = GetAny< long >((*flab)(stack));
    }
  }
  *mp = mps;
  return true;
}

AnyType Op_trunc_mesh2d::Op::operator( )(Stack stack) const {
  const pmesh2 pTh = GetAny< pmesh2 >((*getmesh)(stack));
  if (!pTh) return SetAny< pmesh2 >(pTh);
  const Mesh2 &Th = *pTh;
  long kkksplit = std::max(1L, arg(0, stack, 1L));
  long label = arg(1, stack, 2L);
  KN< long > *pn2o = arg(2, stack);
  KN< long > *po2n = arg(3, stack);
  KN< int > split(Th.nt);
  bool renum = arg(4, stack, false);
  KN< long > kempty;
  KN< long > nre(nargs[5] ? GetAny< KN_< long > >((*nargs[5])(stack)) : (KN_< long >)kempty);
  KN< long > nrt(nargs[6] ? GetAny< KN_< long > >((*nargs[6])(stack)) : (KN_< long >)kempty);
  Expression flab = nargs[7];
  Expression freg = nargs[8];
  split = kkksplit;
  long ks = kkksplit * kkksplit;
  MeshPoint *mp = MeshPointStack(stack), mps = *mp;
  long kk = 0;
  for (int k = 0; k < Th.nt; k++) {
    const Triangle2 &K(Th[k]);
    R2 B(1. / 3., 1. / 3.);
    mp->set(Th, K(B), B, K, 0);
    if (GetAny< bool >((*bbb)(stack)))
      kk++;
    else
      split[k] = 0;
  }
  if (pn2o) {
    pn2o->resize(kk * ks);
    KN< long > &n2o(*pn2o);
    int l = 0;
    for (int k = 0; k < Th.nt; ++k)
      if (split[k])
        for (int i = 0; i < ks; ++i) n2o[l++] = k;
  }
  if (po2n) {
    po2n->resize(Th.nt);
    KN< long > &o2n(*po2n);
    int l = 0;
    for (int k = 0; k < Th.nt; ++k)
      if (split[k]) {
        o2n[k] = l;
        l += ks;
      } else
        o2n[k] = -1;
  }
  *mp = mps;
  if (verbosity > 1) cout << "  -- Trunc mesh(2d): Nb of Triangle = " << kk << " label=" << label << endl;
  RawMesh2 R;
  SplitMesh2(Th, split, label, R);
  bool renumbered = renum && R.v.size( ) && RenumMesh2(R);
  Mesh2 *pmsh = BuildMesh2(R);
  if (!renumbered) SetFindBoxOfSplit(*pmsh, Th);    // Mesh::renum rebuilds the quadtree on the new mesh
  if ((flab || freg) && pmsh->nt) {
    ffassert(nre.N( ) % 2 == 0 && nrt.N( ) % 2 == 0);
    map< int, int > mape, mapt;
    for (int i = 0; i < nre.N( ); i += 2) mape[nre[i]] = nre[i + 1];
    for (int i = 0; i < nrt.N( ); i += 2) mapt[nrt[i]] = nrt[i + 1];
    SetLabelsByExpr(stack, R, *pmsh, mape, mapt, flab, freg);    // the labels are set in the mesh too
  }
  Add2StackOfPtr2FreeRC(stack, pmsh);
  return SetAny< pmesh2 >(pmsh);
}

// ----------------------------------------------------------------------------------------------------------------
// 3. change(Th2, label=, region=, refe=, reft=, renumv=, renumt=, flabel=, fregion=, rmledges=, rmInternalEdges=)
//                                                                                (kernel: src/fflib/glumesh2D.cpp)
// ----------------------------------------------------------------------------------------------------------------
class SetMesh2d_Op : public E_F0mps {
 public:
  Expression a;
  static const int n_name_param = 2 + 2 + 2 + 2 + 2;
  static basicAC_F0::name_and_type name_param[];
  Expression nargs[n_name_param];
  KN_< long > arg(int i, Stack stack, KN_< long > a) const { return nargs[i] ? GetAny< KN_< long > >((*nargs[i])(stack)) : a; }
  long arg(int i, Stack stack, long a) const { return nargs[i] ? GetAny< long >((*nargs[i])(stack)) : a; }
  bool arg(int i, Stack stack, bool a) const { return nargs[i] ? GetAny< bool >((*nargs[i])(stack)) : a; }

  SetMesh2d_Op(const basicAC_F0 &args, Expression aa) : a(aa) {
    args.SetNameParam(n_name_param, name_param, nargs);
    if (nargs[0] && nargs[2]) CompileError("uncompatible change (Th, label= , refe=  ");
    if (nargs[1] && nargs[3]) CompileError("uncompatible change (Th, region= , reft=  ");
  }
  AnyType operator( )(Stack stack) const;
};

basicAC_F0::name_and_type SetMesh2d_Op::name_param[] = {
  {"refe", &typeid(KN_< long >)},   {"reft", &typeid(KN_< long >)},   {"label", &typeid(KN_< long >)},
  {"region", &typeid(KN_< long >)}, {"renumv", &typeid(KN_< long >)}, {"renumt", &typeid(KN_< long >)},
  {"flabel", &typeid(long)},        {"fregion", &typeid(long)},       {"rmledges", &typeid(long)},
  {"rmInternalEdges", &typeid(bool)}};

AnyType SetMesh2d_Op::operator( )(Stack stack) const {
  MeshPoint *mp = MeshPointStack(stack), smp = *mp;
  pmesh2 pTh = GetAny< pmesh2 >((*a)(stack));
  if (!pTh) return SetAny< pmesh2 >(pTh);
  const Mesh2 &Th = *pTh;
  int nbv = Th.nv, nbt = Th.nt, neb = Th.nbe;
  KN< long > zz;
  KN< long > nre(arg(0, stack, arg(2, stack, (KN_< long >)zz)));
  KN< long > nrt(arg(1, stack, arg(3, stack, (KN_< long >)zz)));
  KN< long > rv(arg(4, stack, (KN_< long >)zz));
  KN< long > rt(arg(5, stack, (KN_< long >)zz));
  Expression flab = nargs[6];
  Expression freg = nargs[7];
  bool rm_edge = nargs[8];
  long rmlabedges(arg(8, stack, 0L));
  bool rm_i_edges = (arg(9, stack, false));
  bool rV = (rv.size( ) == nbv);
  bool rT = (rt.size( ) == nbt);
  if (verbosity > 1)
    cout << "  -- SetMesh_Op: nb vertices" << nbv << " nb Trai " << nbt << " nb b. edges  " << neb << "renum V " << rV
         << " , renum T " << rT << " rm internal edges " << rm_i_edges << endl;
  if (nre.N( ) <= 0 && nrt.N( ) <= 0 && !rV && !rT && !flab && !freg && !rm_i_edges && !rm_edge) return SetAny< pmesh2 >(pTh);
  ffassert(nre.N( ) % 2 == 0);
  ffassert(nrt.N( ) % 2 == 0);
  map< int, int > mape, mapt;
  int err = 0;
  for (int i = 0; i < nre.N( ); i += 2) {
    if (mape.find(nre[i]) != mape.end( )) {
      err++;
      if (err < 10 && verbosity)
        cerr << " Warning Err label the change of label " << nre[i] << " in " << nre[i] << "  is previouly set to " << mape[nre[i]] << endl;
    }
    if (nre[i] != nre[i + 1]) mape[nre[i]] = nre[i + 1];
  }
  for (int i = 0; i < nrt.N( ); i += 2) mapt[nrt[i]] = nrt[i + 1];

  RawMesh2 M;
  M.v.resize(nbv);
  M.t.resize(nbt);
  for (int i = 0; i < nbv; i++) {
    int ii = rV ? rv(i) : i;
    M.v[ii].x = Th(i).x;
    M.v[ii].y = Th(i).y;
    M.v[ii].lab = Th(i).lab;
  }
  R2 PtHat(1. / 3., 1. / 3.);
  for (int i = 0; i < nbt; i++) {
    int ii = rT ? rt(i) : i;
    int i0 = Th(i, 0), i1 = Th(i, 1), i2 = Th(i, 2);
    if (rV) {
      i0 = rv(i0);
      i1 = rv(i1);
      i2 = rv(i2);
    }
    M.t[ii].v[0] = i0;
    M.t[ii].v[1] = i1;
    M.t[ii].v[2] = i2;
    M.t[ii].lab = ChangeLab2(mapt, Th[i].lab);
    if (freg) {
      mp->set(Th, Th[i](PtHat), PtHat, Th[i], Th[i].lab);
      M.t[ii].lab = GetAny< long >((*freg)(stack));
    }
  }
  int nrmedge = 0;
  M.b.reserve(neb);
  for (int i = 0; i < neb; i++) {
    int ke, k = Th.BoundaryElement(i, ke);
    int kke = ke, kk = Th.ElementAdj(k, kke);
    int intern = !((kk == k) || (kk < 0));
    const Triangle2 &K(Th[k]);
    int i1 = Th(Th.be(i)[0]), i2 = Th(Th.be(i)[1]);
    if (rV) {
      i1 = rv(i1);
      i2 = rv(i2);
    }
    int l1 = ChangeLab2(mape, Th.be(i).lab);
    if (flab) {
      R2 E = K.Edge(ke);
      double le = sqrt((E, E));
      double sa = 0.5, sb = 1 - sa;
      R2 PA(TriangleHat[VerticesOfTriangularEdge[ke][0]]), PB(TriangleHat[VerticesOfTriangularEdge[ke][1]]);
      R2 Pt(PA * sa + PB * sb);
      mp->set(Th, K(Pt), Pt, K, l1, R2(E.y, -E.x) / le, ke);
      l1 = GetAny< long >((*flab)(stack));
    }
    if (!(intern && (rm_i_edges || (rmlabedges && (l1 == rmlabedges))))) {
      RawEdge2 be = {{i1, i2}, l1};
      M.b.push_back(be);
    } else
      ++nrmedge;
  }
  if (nrmedge && verbosity > 2) cout << "   change  mesh2 : number of removed  internal edges " << nrmedge << endl;
  *mp = smp;
  Mesh2 *m = BuildMesh2(M);
  Add2StackOfPtr2FreeRC(stack, m);
  return SetAny< pmesh2 >(m);
}

class SetMesh2d : public OneOperator {
 public:
  SetMesh2d( ) : OneOperator(atype< pmesh2 >( ), atype< pmesh2 >( )) {}
  E_F0 *code(const basicAC_F0 &args) const { return new SetMesh2d_Op(args, t[0]->CastTo(args[0])); }
};

// ----------------------------------------------------------------------------------------------------------------
// 4. emptymesh(Th2) and emptymesh(Th2, ssd)                                        (kernel: src/fflib/lgmesh.cpp)
// ----------------------------------------------------------------------------------------------------------------
// Port of Mesh::BuilTriangles(true, removeoutside) (fem.cpp): the triangles of M are the constrained Delaunay
// triangulation of its vertices and of its boundary edges (kernel generator mshptg8_, no internal vertex);
// the region of a triangle is its subdomain number
static void BuildEmptyTriangles(RawMesh2 &M, bool removeoutside) {
  long nv = M.v.size( ), nba = M.b.size( );
  long *sd = new long[2];
  sd[0] = -1;
  sd[1] = 0;
  long nbsd = removeoutside ? 0 : -1;
  long nbs = nv, nbsmax = nv, err = 0;
  long nbtmax = 2 * nbsmax;
  long *arete = nba ? new long[2 * nba] : 0;
  long *nu = new long[6 * nbtmax];
  long *c = new long[2 * nbsmax];
  long *tri = new long[(4 * nbsmax + 2 * nbsd)];
  long *reft = new long[nbtmax];
  double *cr = new double[(2 * nbsmax + 2)];
  double *h = new double[nbsmax];
  for (int i = 0, k = 0; i < nv; i++) {
    cr[k++] = M.v[i].x;
    cr[k++] = M.v[i].y;
    h[i] = 1;
  }
  for (int i = 0, k = 0; i < nba; i++) {
    arete[k++] = M.b[i].v[0] + 1;
    arete[k++] = M.b[i].v[1] + 1;
  }
  long nbt = 0;
  mshptg8_(cr, h, c, nu, &nbs, nbs, tri, arete, nba, (long *)sd, nbsd, reft, &nbt, .25, .75, &err);
  if (!err) {
    if (verbosity > 1) cout << " Nb Triangles = " << nbt << endl;
    M.t.resize(nbt);
    for (int i = 0, k = 0; i < nbt; i++, k += 3) {
      M.t[i].v[0] = nu[k] - 1;
      M.t[i].v[1] = nu[k + 1] - 1;
      M.t[i].v[2] = nu[k + 2] - 1;
      M.t[i].lab = reft[i];
    }
  }
  delete[] arete;
  delete[] nu;
  delete[] c;
  delete[] tri;
  delete[] reft;
  delete[] cr;
  delete[] h;
  delete[] sd;
  if (err) {
    cerr << " Sorry Error build delaunay triangle   error = " << err << endl;
    throw(ErrorExec("Error mshptg8_", 1));
  }
}

// Port of EmptyTheMesh (lgmesh.cpp): the mesh without internal vertex which has the boundary edges of Th, or, with
// ssd (one integer by triangle), the edges between 2 triangles of different ssd (label 100*max region + min region)
static const Mesh2 *EmptyTheMesh2(const Mesh2 &Th, long *ssd) {
  int nbv = Th.nv, neb = Th.nbe;
  KN< int > renum(Th.nv);
  renum = -1;
  RawMesh2 M;
  if (ssd) {
    for (int i = 0; i < Th.nt; i++)
      for (int e = 0; e < 3; e++) {
        int ee = e, ii = Th.ElementAdj(i, ee);
        if ((ii >= 0 && ii != i) && (i < ii && ssd[ii] != ssd[i])) {
          cout << Th(i, (e + 1) % 3) << " " << Th(i, (e + 2) % 3) << endl;    // printed by the old emptymesh(Th,ssd)
          renum[Th(i, (e + 1) % 3)] = 1;
          renum[Th(i, (e + 2) % 3)] = 1;
        }
      }
  } else
    for (int i = 0; i < neb; i++) {
      renum[Th(Th.be(i)[0])] = 1;
      renum[Th(Th.be(i)[1])] = 1;
    }
  int nbvnew = 0;
  for (int i = 0; i < nbv; i++)
    if (renum[i] >= 0) renum[i] = nbvnew++;
  if (ssd) {
    for (int i = 0; i < Th.nt; i++)
      for (int e = 0; e < 3; e++) {
        int ee = e, ii = Th.ElementAdj(i, ee);
        if ((ii >= 0 && ii != i) && (i < ii && ssd[ii] != ssd[i])) {
          int labM = Th[i].lab, labm = Th[ii].lab;
          if (labM < labm) Exchange(labM, labm);
          RawEdge2 be = {{renum[Th(i, (e + 1) % 3)], renum[Th(i, (e + 2) % 3)]}, 100 * labM + labm};
          M.b.push_back(be);
        }
      }
  } else
    for (int i = 0; i < neb; i++) {
      RawEdge2 be = {{renum[Th(Th.be(i)[0])], renum[Th(Th.be(i)[1])]}, (int)Th.be(i).lab};
      M.b.push_back(be);
    }
  M.v.resize(nbvnew);
  for (int i = 0; i < nbv; i++) {
    int j = renum[i];
    if (j >= 0) {
      M.v[j].x = Th(i).x;
      M.v[j].y = Th(i).y;
      M.v[j].lab = Th(i).lab;
    }
  }
  if (nbvnew < 3) ExecError("emptymesh of a mesh2: less than 3 vertices");
  BuildEmptyTriangles(M, !ssd);    // with ssd the outside of the edges is kept (as for the old mesh)
  return BuildMesh2(M);
}
pmesh2 EmptyTheMesh2(pmesh2 const &pTh) {
  if (!pTh) ExecError("emptymesh: unset mesh2");
  return EmptyTheMesh2(*pTh, 0);
}
pmesh2 EmptyTheMesh2(pmesh2 const &pTh, KN< long > *const &k) {
  if (!pTh) ExecError("emptymesh: unset mesh2");
  if (k->N( ) < pTh->nt) ExecError("emptymesh(Th2,ssd): the array ssd is smaller than the number of triangles");
  return EmptyTheMesh2(*pTh, *k);
}

// ----------------------------------------------------------------------------------------------------------------
// 5. gluing  Th2a + Th2b  (and gluemesh of an array of mesh2)                    (kernel: src/fflib/glumesh2D.cpp)
// ----------------------------------------------------------------------------------------------------------------
class listMesh2d {
 public:
  list< Mesh2 const * > *lth;
  void init( ) { lth = new list< Mesh2 const * >; }
  void destroy( ) { delete lth; }
  listMesh2d(Stack s, Mesh2 const *th) : lth(Add2StackOfPtr2Free(s, new list< Mesh2 const * >)) { lth->push_back(th); }
  listMesh2d(Stack s, Mesh2 const *const tha, Mesh2 const *const thb) : lth(Add2StackOfPtr2Free(s, new list< Mesh2 const * >)) {
    lth->push_back(tha);
    lth->push_back(thb);
  }
  listMesh2d(Stack s, const listMesh2d &l, Mesh2 const *const th) : lth(Add2StackOfPtr2Free(s, new list< Mesh2 const * >(*l.lth))) {
    lth->push_back(th);
  }
};

// Port of GluMesh (glumesh2D.cpp): the vertices closer than eps (default: hmin/10) are merged, the boundary edges of
// label labtodel and the duplicated boundary edges are removed; same numbering as the old gluing
static Mesh2 *GluMesh2(list< Mesh2 const * > const &lth, long labtodel = -1, double eps = -1) {
  typedef EF23::GTree< Vertex2 > GTree2;
  int nbt = 0, neb = 0, nebx = 0, nbv = 0, nbvx = 0;
  double hmin = 1e100;
  R2 Pn(1e100, 1e100), Px(-1e100, -1e100);
  int kk = 0;
  for (list< Mesh2 const * >::const_iterator i = lth.begin( ); i != lth.end( ); ++i) {
    if (!*i) continue;
    ++kk;
    const Mesh2 &Th(**i);
    if (verbosity > 1) cout << " GluMesh  " << kk << " + " << Th.nv << " " << Th.nt << endl;
    nbt += Th.nt;
    nbvx += Th.nv;
    nebx += Th.nbe;
    for (int k = 0; k < Th.nt; k++)
      for (int e = 0; e < 3; e++) hmin = min(hmin, Th[k].lenEdge(e));
    for (int i = 0; i < Th.nv; i++) {
      R2 P(Th(i));
      Pn = Minc(P, Pn);
      Px = Maxc(P, Px);
    }
  }
  if (kk == 0) return 0;    // no mesh
  if (verbosity > 2) cout << "      - hmin =" << hmin << " ,  Bounding Box: " << Pn << " " << Px << endl;
  ffassert(hmin > Norme2(Pn - Px) / 1e9);
  double hseuil = hmin / 10.;
  if (eps >= 0.) hseuil = eps;

  Vertex2 *v = new Vertex2[nbvx];
  Triangle2 *t = new Triangle2[nbt];
  Triangle2 *tt = t;
  BoundaryEdge2 *b = new BoundaryEdge2[nebx];
  BoundaryEdge2 *bb = b;
  GTree2 *quadtree = hseuil ? new GTree2(v, Pn, Px, 0) : 0;
  {
    map< pair< int, int >, int > bbe;
    for (list< Mesh2 const * >::const_iterator i = lth.begin( ); i != lth.end( ); ++i) {
      if (!*i) continue;
      int offset = nbv;
      const Mesh2 &Th(**i);
      if (verbosity > 1) cout << "        GluMesh + " << Th.nv << " " << Th.nt << " " << hseuil << " " << offset << endl;
      for (int ii = 0; ii < Th.nv; ii++) {
        const Vertex2 &vi(Th(ii));
        Vertex2 *pvi = 0;
        if (quadtree) pvi = quadtree->ToClose(vi, hseuil);
        if (!pvi) {
          v[nbv].x = vi.x;
          v[nbv].y = vi.y;
          v[nbv].lab = vi.lab;
          if (quadtree) quadtree->Add(v[nbv]);
          ++nbv;
        }
      }
      for (int k = 0; k < Th.nt; k++) {
        const Triangle2 &K(Th[k]);
        int iv[3];
        if (quadtree)
          for (int j = 0; j < 3; ++j) iv[j] = quadtree->ToClose(K[j], hseuil) - v;
        else
          for (int j = 0; j < 3; ++j) iv[j] = offset + Th(K[j]);
        (*tt++).set(v, iv, K.lab);
      }
      for (int k = 0; k < Th.nbe; k++) {
        const BoundaryEdge2 &be(Th.be(k));
        int iv[2];
        if (quadtree) {
          iv[0] = quadtree->ToClose(be[0], hseuil) - v;
          iv[1] = quadtree->ToClose(be[1], hseuil) - v;
          pair< int, int > i01(Min(iv[0], iv[1]), Max(iv[0], iv[1]));
          if (be.lab != labtodel && bbe.find(i01) == bbe.end( )) {
            (*bb++).set(v, iv, be.lab);
            bbe[i01] = neb++;
          }
        } else {
          iv[0] = offset + Th(be[0]);
          iv[1] = offset + Th(be[1]);
          (*bb++).set(v, iv, be.lab);
          neb++;
        }
      }
      ffassert(quadtree || (offset + Th.nv == nbv));
    }
  }
  delete quadtree;
  if (verbosity > 1) {
    cout << "     eps for equal points " << hseuil << " (0 => no equal points) " << endl;
    cout << "     Nb points :  " << nbv << " , nb edges : " << neb << endl;
    cout << "     Nb of glue point         " << nbvx - nbv;
    cout << "     Nb of glue Boundary edge " << nebx - neb;    // no end of line, as the old gluemesh
  }
  return new Mesh2(nbv, nbt, neb, v, t, b);
}

template< class RR, class AA = RR, class BB = AA >
struct Op2_addmesh2d {
  using first_argument_type = AA;
  using second_argument_type = BB;
  using result_type = RR;
  static RR f(Stack s, const AA &a, const BB &b) { return RR(s, a, b); }
};

template< bool INIT, class RR, class AA = RR, class BB = AA >
struct Op2_setmesh2d {
  using first_argument_type = AA;
  using second_argument_type = BB;
  using result_type = RR;
  static RR f(Stack stack, const AA &a, const BB &b) {
    ffassert(a);
    pmesh2 p = GluMesh2(*(b.lth));
    if (!INIT && *a) (**a).destroy( );
    return *a = p, a;
  }
};

// gluemesh(array of mesh2, labtodel=, eps=), gluemesh(Th2a + Th2b, ...), gluemesh([Th2a, Th2b, ...], ...)
struct Op_GluMesh2dtab : public OneOperator {
  class Op : public E_F0mps {
   public:
    static basicAC_F0::name_and_type name_param[];
    static const int n_name_param = 2;
    Expression nargs[n_name_param];
    Expression getmeshtab;
    int kind;               // 0: array of mesh2, 1: list Th2a + Th2b, 2: [Th2a, Th2b, ...]
    KN< Expression > te;    // the items of [Th2a, Th2b, ...]
    Op(const basicAC_F0 &args, Expression t, int k) : getmeshtab(t), kind(k), te(0) {
      args.SetNameParam(n_name_param, name_param, nargs);
      if (kind == 2) {
        const E_Array *at = dynamic_cast< const E_Array * >(args[0].LeftValue( ));
        ffassert(at);
        if (at->size( ) == 0) CompileError("EMPTY MESH ARRAY", atype< pmesh2 >( ));
        te.resize(at->size( ));
        for (int i = 0; i < at->size( ); ++i) te[i] = CastTo< pmesh2 >((*at)[i]);
      }
    }
    AnyType operator( )(Stack stack) const {
      long labtodel = nargs[0] ? GetAny< long >((*nargs[0])(stack)) : LONG_MIN;
      double eps = nargs[1] ? GetAny< double >((*nargs[1])(stack)) : -1.;
      list< Mesh2 const * > l;
      if (kind == 0) {
        KN< pmesh2 > *tab = GetAny< KN< pmesh2 > * >((*getmeshtab)(stack));
        for (int i = 0; i < tab->N( ); i++) l.push_back((*tab)[i]);
      } else if (kind == 1)
        l = *GetAny< listMesh2d >((*getmeshtab)(stack)).lth;
      else
        for (int i = 0; i < te.N( ); ++i) l.push_back(GetAny< pmesh2 >((*te[i])(stack)));
      Mesh2 *Tht = GluMesh2(l, labtodel, eps);
      Add2StackOfPtr2FreeRC(stack, Tht);
      return SetAny< pmesh2 >(Tht);
    }
  };
  int kind;
  E_F0 *code(const basicAC_F0 &args) const { return new Op(args, kind == 2 ? (Expression)0 : (Expression)t[0]->CastTo(args[0]), kind); }
  Op_GluMesh2dtab( ) : OneOperator(atype< pmesh2 >( ), atype< KN< pmesh2 > * >( )), kind(0) {}
  Op_GluMesh2dtab(int) : OneOperator(atype< pmesh2 >( ), atype< listMesh2d >( )), kind(1) {}
  Op_GluMesh2dtab(int, int) : OneOperator(atype< pmesh2 >( ), atype< E_Array >( )), kind(2) {}
};
basicAC_F0::name_and_type Op_GluMesh2dtab::Op::name_param[Op_GluMesh2dtab::Op::n_name_param] = {
  {"labtodel", &typeid(long)}, {"eps", &typeid(double)}};

// ----------------------------------------------------------------------------------------------------------------
// 6. splitmesh(Th2, integer expression)                                            (kernel: src/fflib/lgmesh.cpp)
// ----------------------------------------------------------------------------------------------------------------
// The triangle K is cut in n^2 triangles, n = the expression at the barycentre of K (0: removed).  Geometric and
// native if n is the same for all the triangles; otherwise the triangles are rebuilt by the Delaunay generator
// mshptg8_ of the kernel (not bamg), exactly as for the old mesh
// the split alone (declared in lgmesh3.hpp, used by the plugins)
Mesh2 *SplitMesh2d(const Mesh2 &Th, const int *split) {
  RawMesh2 M;
  SplitMesh2(Th, split, 0, M);
  Mesh2 *pth = BuildMesh2(M);
  SetFindBoxOfSplit(*pth, Th);
  return pth;
}
class SplitMesh2dOp : public E_F0mps {
 public:
  typedef pmesh2 Result;
  Expression getmesh;
  Expression U;
  SplitMesh2dOp(const basicAC_F0 &args) {
    args.SetNameParam( );
    getmesh = to< pmesh2 >(args[0]);
    U = to< long >(args[1]);
  }
  static ArrayOfaType typeargs( ) { return ArrayOfaType(atype< pmesh2 >( ), atype< long >( )); }
  static E_F0 *f(const basicAC_F0 &args) { return new SplitMesh2dOp(args); }
  AnyType operator( )(Stack stack) const {
    MeshPoint *mp(MeshPointStack(stack)), mps = *mp;
    const Mesh2 *Thh = GetAny< pmesh2 >((*getmesh)(stack));
    ffassert(Thh);
    const Mesh2 &Th(*Thh);
    KN< int > split(Th.nt);
    R2 B(1. / 3., 1. / 3.);
    int smax = 0, smin = 100000;
    for (int it = 0; it < Th.nt; it++) {
      const Triangle2 &K(Th[it]);
      mp->set(Th, K(B), B, K, K.lab);
      split[it] = GetAny< long >((*U)(stack));
      smin = min(smin, split[it]);
      smax = max(smax, split[it]);
    }
    *mp = mps;
    if (verbosity) cout << "  -- Splitmesh " << Thh << " split  min: " << smin << " max: " << smax << endl;
    Mesh2 *pth = SplitMesh2d(Th, split);
    Add2StackOfPtr2FreeRC(stack, pth);
    return SetAny< pmesh2 >(pth);
  }
  operator aType( ) const { return atype< Result >( ); }
};

// ----------------------------------------------------------------------------------------------------------------
// 7. Files: mesh2 T("file.msh"), savemesh(Th2, "file.xxx"), savemesh(Th2, "name", [u, v(, w)]), readmesh2("file.xxx")
//                                        (kernel: src/femlib/Mesh2dn.cpp for the readers / writers, the language
//                                         part in src/fflib/lgmesh3.cpp where SaveMesh2d is today)
// ----------------------------------------------------------------------------------------------------------------

// the .msh format of FreeFEM (text: nv nt nbe / x y label / i0 i1 i2 region / i0 i1 label, numbers from 1), as
// Mesh::read (fem.cpp) for the old mesh (mesh Th("file.msh"): the boundary edges of the file).
static Mesh2 *ReadMsh2(const string &filename) {
  ifstream f(filename.c_str( ));
  if (!f) {
    cerr << "Erreur ouverture du fichier " << filename << endl;
    throw(ErrorExec("exit", 1));
  }
  if (verbosity) cout << "  -- Mesh::read On file \"" << filename << "\"" << endl;
  int nv, nt, neb;
  f >> nv >> nt >> neb;
  if (!(f.good( ) && nt > 0 && nv > 0 && neb >= 0)) ExecError("mesh2: the file is not a .msh mesh file (nv nt nbe ...)");
  RawMesh2 M;
  M.v.resize(nv);
  M.t.resize(nt);
  M.b.resize(neb);
  for (int i = 0; i < nv; i++) {
    f >> M.v[i].x >> M.v[i].y >> M.v[i].lab;
    if (!f.good( )) ExecError("mesh2: error in the vertices of the .msh file");
  }
  for (int i = 0; i < nt; i++) {
    int i0, i1, i2, ir;
    f >> i0 >> i1 >> i2 >> ir;
    if (!(f.good( ) && i0 > 0 && i0 <= nv && i1 > 0 && i1 <= nv && i2 > 0 && i2 <= nv)) ExecError("mesh2: error in the triangles of the .msh file");
    RawTriangle2 T = {{i0 - 1, i1 - 1, i2 - 1}, ir};
    M.t[i] = T;
  }
  for (int i = 0; i < neb; i++) {
    int i0, i1, ir;
    f >> i0 >> i1 >> ir;
    if (!(!f.fail( ) && i0 > 0 && i0 <= nv && i1 > 0 && i1 <= nv)) ExecError("mesh2: error in the boundary edges of the .msh file");
    RawEdge2 E = {{i0 - 1, i1 - 1}, ir};
    M.b[i] = E;
  }
  if (verbosity) {    // as Mesh::read
    double area = 0;
    for (int i = 0; i < nt; i++) {
      const RawVertex2 &A = M.v[M.t[i].v[0]], &B = M.v[M.t[i].v[1]], &C = M.v[M.t[i].v[2]];
      area += ((B.x - A.x) * (C.y - A.y) - (B.y - A.y) * (C.x - A.x)) / 2;
    }
    cout << "   End of read: area on mesh = " << area << endl;
  }
  return BuildMesh2(M);
}

// mesh2 T("file"): the .msh format whatever the name, as for the old mesh
pmesh2 *initMesh2d(pmesh2 *const &p, string *const &s) {
  *p = ReadMsh2(*s);
  return p;
}

// readmesh("file") (and its other name readmesh2): all the formats of readmesh of the old mesh (.msh,
// the bamg .mesh recognized by its first word MeshVersionFormatted, .am_fmt .amdba .am .nopo .ftq by the name) are
// read by bamg and converted by bamg2mesh2, exactly as ReadMeshbamg (BamgFreeFem.cpp) does for the old mesh with
// bamg2msh: same mesh (bamg builds the boundary edges again from the triangles) and same messages.  No old mesh.
pmesh2 ReadMesh2(string *const &s) {
  ::bamg::Triangles *bTh = new ::bamg::Triangles(s->c_str( ));
  const Mesh2 *m = bamg2mesh2(bTh, false);    // no renumbering
  delete bTh;
  return m;
}

// TRANSITION (until the old 2D mesh is deleted; for the tests which compare the two kernels and for the functions
// which still build an old mesh):  mesh T = To;  T = To;  where To is an old 2D mesh (meshold): the conversion
// (same numbering, Mesh2FromMesh of lgmesh3.cpp).  Only in an assignment: there is no implicit cast meshold -> mesh.
AnyType pmesh2pmesh2d(Stack stack, const AnyType &a);    // lgmesh3.cpp: the conversion
class SetMesh2FromOldMesh : public OneOperator {
 public:
  bool init;
  SetMesh2FromOldMesh(bool i) : OneOperator(atype< pmesh2 * >( ), atype< pmesh2 * >( ), atype< pmesh >( )), init(i) {}
  E_F0 *code(const basicAC_F0 &args) const {
    if (args.named_parameter && !args.named_parameter->empty( )) CompileError(" They are used Named parameter ");
    Expression a = t[0]->CastTo(args[0]);
    Expression b = new E_F0_Func1(pmesh2pmesh2d, t[1]->CastTo(args[1]));
    if (init) {
      pmesh2 *(*fi)(pmesh2 *const &, pmesh2 const &) = &set_copy_incr;
      return new E_F_F0F0_< pmesh2 *, pmesh2 *, pmesh2, E_F0 >(fi, a, b);
    }
    pmesh2 *(*fe)(pmesh2 *, pmesh2) = &set_eqdestroy_incr;
    return new E_F_F0F0< pmesh2 *, pmesh2 *, pmesh2 >(fe, a, b);
  }
};

// savemesh(Th2, "file.xxx"): the formats are those of the writer of bamg (chosen from
// the name: .msh .am_fmt .amdba .am .nopo .ftq, and the bamg .mesh + geometry file for any other name): the mesh is
// given to bamg by mesh2tobamg and written by bamg, exactly as savemesh of the old mesh does with msh2bamg (same
// files: bamg builds the edges again from the triangles, and same messages).  No old mesh.
// savemesh(Th2, "name", [u, v]) or [u, v, w]: the files name.points and name.faces (native)
class SaveMesh2d : public E_F0 {
 public:
  typedef pmesh2 Result;
  Expression getmesh;
  Expression filename;
  Expression xx, yy, zz;
  SaveMesh2d(const basicAC_F0 &args) {
    xx = 0;
    yy = 0;
    zz = 0;
    args.SetNameParam( );
    getmesh = to< pmesh2 >(args[0]);
    filename = to< string * >(args[1]);
    if (args.size( ) > 2) {
      const E_Array *a = dynamic_cast< const E_Array * >(args[2].LeftValue( ));
      if (!a) CompileError("savemesh(Th,\"filename\",[u,v,w],...");
      int k = a->size( );
      if (k != 2 && k != 3) CompileError("savemesh(Th,\"filename\",[u,v,w]) need 2 or 3  componate in array ", atype< pmesh2 >( ));
      xx = to< double >((*a)[0]);
      yy = to< double >((*a)[1]);
      if (k == 3) zz = to< double >((*a)[2]);
    }
  }
  static ArrayOfaType typeargs( ) { return ArrayOfaType(atype< pmesh2 >( ), atype< string * >( ), true); }
  static E_F0 *f(const basicAC_F0 &args) { return new SaveMesh2d(args); }
  AnyType operator( )(Stack stack) const {
    const Mesh2 *Thh = GetAny< pmesh2 >((*getmesh)(stack));
    string *fn = GetAny< string * >((*filename)(stack));
    if (!Thh) ExecError("savemesh: unset mesh2");
    const Mesh2 &Th = *Thh;
    if (!xx && !yy) {
      const ::bamg::Triangles *bTh = mesh2tobamg(Th, -1.0, 0, 0);
      (*bTh).Write(fn->c_str( ), ::bamg::Triangles::AutoMesh);
      delete bTh;
    } else {
      MeshPoint *mp(MeshPointStack(stack)), mps = *mp;
      ofstream fp((*fn + ".points").c_str( ));
      ofstream ff((*fn + ".faces").c_str( ));
      fp.precision(17);
      if (verbosity > 1) cout << "  -- Opening files " << (*fn + ".points") << " and " << (*fn + ".faces") << endl;
      long nbv = Th.nv, nbt = Th.nt;
      ff << nbt << endl;
      fp << nbv << endl;
      KN< long > num(nbv);
      num = -1;
      int k = 0;
      for (int it = 0; it < nbt; it++) {
        num[Th(it, 0)] = k++;
        num[Th(it, 1)] = k++;
        num[Th(it, 2)] = k++;
        ff << " 3 " << Th(it, 0) + 1 << ' ' << Th(it, 1) + 1 << ' ' << Th(it, 2) + 1 << ' ' << " 0 0 0 " << Th[it].lab << '\n';
      }
      for (int iv = 0; iv < nbv; iv++) {
        ffassert(iv == Th(num[iv] / 3, num[iv] % 3));
        mp->setP(Thh, num[iv] / 3, num[iv] % 3);
        fp << GetAny< double >((*xx)(stack)) << ' ';
        fp << GetAny< double >((*yy)(stack)) << ' ';
        if (zz)
          fp << GetAny< double >((*zz)(stack)) << ' ';
        else
          fp << " 0 ";
        fp << Th(iv).lab << '\n';
      }
      *mp = mps;
    }
    return SetAny< pmesh2 >(Thh);
  }
};

// ----------------------------------------------------------------------------------------------------------------
// 8. Accessors and small functions of the old mesh missing on mesh2
//    (kernel: Th.area, Th[k].area, Th.be(e).length in init_lgmesh1<Mesh2> of src/fflib/lgmesh3.cpp; the functions
//     boundingbox, chi, dist, projection, SameMesh, savegnuplot, arealevelset, AddLayers in src/fflib/lgmesh.cpp)
// ----------------------------------------------------------------------------------------------------------------
// The language types of an element and of a boundary element of a mesh2 are the classes GlgElement<Mesh2> and
// GlgBoundaryElement<Mesh2> (lgmesh3.hpp)
double pmesh2_area(pmesh2 *p) {
  ffassert(p);
  return *p ? (**p).mes : 0.0;
}
double getarea2d(GlgElement< Mesh2 > const &a) {
  if (!a.k || !a.pTh) ExecError("Unset Triangle,Sorry!");
  return a.k->mesure( );
}
double getlength2d(GlgBoundaryElement< Mesh2 > const &a) {
  if (!a.k || !a.pTh) ExecError("Unset BoundaryEdge,Sorry!");
  return a.k->mesure( );
}

long Boundingbox2d(KN< double > *const &pb, pmesh2 const &pTh) {
  KN< double > &bb = *pb;
  if (pTh && bb.N( ) >= 4) {
    R2 Pn, Px;
    pTh->BoundingBox(Pn, Px);
    bb[0] = Pn.x;
    bb[1] = Px.x;
    bb[2] = Pn.y;
    bb[3] = Px.y;
    return 0;
  }
  return -1;
}
long Boundingbox2d(pmesh2 const &pTh, KN< double > *const &pb) { return Boundingbox2d(pb, pTh); }

// chi(Th2): 1 if the current point is in the mesh
double Chi2d(Stack stack, pmesh2 const &pTh) {
  if (pTh == 0) return 0.;
  R2 PHat;
  bool outside;
  MeshPoint &mp = *MeshPointStack(stack);
  if (mp.isMesh2( ) && pTh == mp.Th2) return 1.;
  const Triangle2 *K = pTh->Find(mp.P.p2( ), PHat, outside);
  if (!outside)
    mp.set(*pTh, mp.P.p2( ), PHat, *K, K->lab);
  else
    return 0.;
  return 1.;
}
// dist(Th2): the distance of the current point to the mesh
double Dist2d(Stack stack, pmesh2 const &pTh) {
  if (pTh == 0) return 0.;
  R2 PHat;
  bool outside;
  MeshPoint &mp = *MeshPointStack(stack);
  if (mp.isMesh2( ) && pTh == mp.Th2) return 0.;
  R2 P = mp.P.p2( );
  const Triangle2 *K = pTh->Find(P, PHat, outside);
  if (!outside)
    mp.set(*pTh, P, PHat, *K, K->lab);
  else {
    R2 Pb = (*K)(PHat);
    return (P - Pb).norme( );
  }
  return 0.;
}
// projection(Th2, nu=, Phat=, outside=): the projection of the current point on the mesh
R3 Projection2d(Stack stack, pmesh2 const &pTh, long *pnu, R3 *phat, bool *poutside) {
  R3 UnSet(doublenotset, doublenotset, doublenotset);
  if (pTh == 0) return UnSet;
  R2 PHat;
  bool outside;
  MeshPoint &mp = *MeshPointStack(stack);
  if (mp.isMesh2( ) && pTh == mp.Th2) return UnSet;
  R2 P = mp.P.p2( );
  const Triangle2 *K = pTh->Find(P, PHat, outside);
  if (phat) *phat = R3(PHat.x, PHat.y, 0.);
  if (pnu) *pnu = (*pTh)(K);
  if (poutside) *poutside = outside;
  R2 Pb = (*K)(PHat);
  return R3(Pb.x, Pb.y, 0.);
}
static basicAC_F0::name_and_type Projection2d_name_param[3] = {{"nu", &typeid(long *)}, {"Phat", &typeid(R3 *)}, {"outside", &typeid(bool *)}};
class Projection2d_E : public E_F0mps {
 public:
  Expression a, b, c, d;
  Projection2d_E(Expression aa, Expression bb, Expression cc, Expression dd) : a(aa), b(bb), c(cc), d(dd) {}
  AnyType operator( )(Stack s) const {
    long *nu = b ? GetAny< long * >((*b)(s)) : 0;
    R3 *Phat = c ? GetAny< R3 * >((*c)(s)) : 0;
    bool *poutside = d ? GetAny< bool * >((*d)(s)) : 0;
    return SetAny< R3 >(Projection2d(s, GetAny< pmesh2 >((*a)(s)), nu, Phat, poutside));
  }
  operator aType( ) const { return atype< R3 >( ); }
};
class Projection2d_Op : public OneOperator {
 public:
  E_F0 *code(const basicAC_F0 &args) const {
    Expression nargs[] = {0, 0, 0};
    args.SetNameParam(3, Projection2d_name_param, nargs);
    return new Projection2d_E(t[0]->CastTo(args[0]), nargs[0], nargs[1], nargs[2]);
  }
  Projection2d_Op( ) : OneOperator(atype< R3 >( ), atype< pmesh2 >( )) {}
};

// SameMesh(Th2a, Th2b).  (For the old mesh, 2 different meshes of the same sizes stop on an assertion "a faire";
// here the vertices and the triangles are compared)
bool SameMesh2d(pmesh2 const &pTh1, pmesh2 const &pTh2) {
  if (!pTh1 || !pTh2) return 0;
  if (pTh1 == pTh2) return 1;
  if (pTh1->nv != pTh2->nv || pTh1->nt != pTh2->nt) return 0;
  const Mesh2 &Th1 = *pTh1, &Th2 = *pTh2;
  for (int i = 0; i < Th1.nv; ++i)
    if (Th1(i).x != Th2(i).x || Th1(i).y != Th2(i).y) return 0;
  for (int k = 0; k < Th1.nt; ++k)
    for (int j = 0; j < 3; ++j)
      if (Th1(k, j) != Th2(k, j)) return 0;
  return 1;
}

long savegnuplot2d(pmesh2 const &pTh, string *const &pgp) {
  ffassert(pTh);
  const Mesh2 &Th(*pTh);
  ofstream of(pgp->c_str( ));
  for (int k = 0; k < Th.nt; ++k) {
    R2 G = ((R2)Th[k][0] + Th[k][1] + Th[k][2]) / 3.;
    of << G << " " << k << "\n\n\n";
    for (int ip = 0; ip <= 3; ++ip) {
      int i3 = ip % 3;
      of << (R2)Th[k][i3] << " " << Th(k, i3) << endl;
    }
    of << "\n\n";
  }
  return 0;
}

double arealevelset2d(pmesh2 const &pTh, KN< double > *const &pphi, const double &phi0, KN< double > *const &where) {
  const Mesh2 &Th = *pTh;
  KN< double > &phi = *pphi;
  ffassert(phi.N( ) == Th.nv);    // P1
  double arean = 0., areap = 0.;
  for (int k = 0; k < Th.nt; k++)
    if (!where || (*where)[k]) {
      const Triangle2 &K(Th[k]);
      int iK[3] = {Th(k, 0), Th(k, 1), Th(k, 2)};
      R fk[3] = {phi[iK[0]] - phi0, phi[iK[1]] - phi0, phi[iK[2]] - phi0};
      int i0 = 0, i1 = 1, i2 = 2;
      if (fk[i0] > fk[i1]) swap(i0, i1);
      if (fk[i0] > fk[i2]) swap(i0, i2);
      if (fk[i1] > fk[i2]) swap(i1, i2);
      if (fk[i2] <= 0.)
        arean += K.mesure( );
      else if (fk[i0] >= 0.)
        areap += K.mesure( );
      else {
        double c = (fk[i2] - fk[i1]) / (fk[i2] - fk[i0]);
        if (fk[i1] < 0) {
          double y = fk[i2] / (fk[i2] - fk[i1]);
          c *= y * y;
        } else {
          double y = fk[i0] / (fk[i0] - fk[i1]);
          c = 1. - (1. - c) * y * y;
        }
        areap += c * K.mesure( );
        arean += (1 - c) * K.mesure( );
      }
    }
  return arean;
}
double arealevelset2d(pmesh2 const &pTh, KN< double > *const &pphi, const double &phi0) { return arealevelset2d(pTh, pphi, phi0, 0); }

// AddLayers(Vh2, supp, nlayer, phi): the fespace form (same as AddLayersVh of the old mesh, src/fflib/lgmesh.cpp)
bool AddLayersVh2d(pfes2d const &pVh, KN< double > *const &psupp, long const &nlayer, KN< double > *const &pphi) {
  ffassert(pVh && psupp && pphi);
  const FESpace2 &Uh = **pVh;
  const int n = Uh.NbOfDF;
  const int nve = Uh.MaxNbNodePerElement;
  const Mesh2 &Th = Uh.Th;
  const int nt = Th.nt;
  KN< double > &supp(*psupp);
  KN< double > u(n), s(nt);
  KN< double > &phi(*pphi);
  ffassert(supp.N( ) == nt);    // P0
  ffassert(phi.N( ) == n);      // the fespace
  s = supp;
  phi = 0.;
  for (int step = 0; step < nlayer; ++step) {
    u = 0.;
    for (int k = 0; k < nt; ++k)
      if (s[k] > 0.0)
        for (int i = 0; i < nve; ++i) u[Uh(k, i)] = 1.0;
    phi += u;
    s = 0.;
    for (int k = 0; k < nt; ++k)
      for (int i = 0; i < nve; ++i)
        if (u[Uh(k, i)] > 0.0) s[k] = 1.0;
    supp += s;
  }
  if (nlayer > 1) phi *= (1. / nlayer);
  return true;
}

bool AddLayers2d(pmesh2 const &pTh, KN< double > *const &psupp, long const &nlayer, KN< double > *const &pphi) {
  ffassert(pTh && psupp && pphi);
  const Mesh2 &Th = *pTh;
  const int nt = Th.nt, nv = Th.nv;
  KN< double > &supp(*psupp);
  KN< double > u(nv), s(nt);
  KN< double > &phi(*pphi);
  ffassert(supp.N( ) == nt);    // P0
  ffassert(phi.N( ) == nv);     // P1
  s = supp;
  phi = 0.;
  for (int step = 0; step < nlayer; ++step) {
    u = 0.;
    for (int k = 0; k < nt; ++k)
      if (s[k] > 0.0)
        for (int i = 0; i < 3; ++i) u[Th(k, i)] = 1.0;
    phi += u;
    s = 0.;
    for (int k = 0; k < nt; ++k)
      for (int i = 0; i < 3; ++i)
        if (u[Th(k, i)] > 0.0) s[k] = 1.0;
    supp += s;
  }
  if (nlayer > 1) phi *= (1. / nlayer);
  return true;
}

// ----------------------------------------------------------------------------------------------------------------
// 9. The producers of a 2D mesh: square, triangulate, buildmesh from arrays, the mesh of buildmeshborder
//    (kernel: Carre_ / classBuildMeshArray of src/fflib/lgmesh.cpp, ReadTriangulate / Triangulate / bamg2msh(Geometry)
//     of src/femlib/BamgFreeFem.cpp, with the constructors of the old mesh of src/femlib/fem.cpp)
// Same vertices, triangles, boundary edges and messages as the old producers.  The point location of these meshes
// uses the bounding box of the vertices, as the quadtree of the old producers (the default of Mesh2::Find).
// ----------------------------------------------------------------------------------------------------------------
// a triangle of a producer: the old triangle stops on a negative or null area (Triangle::set of fem.hpp)
static inline void SetProducerTriangle(Triangle2 &K, Vertex2 *v, int i0, int i1, int i2, int r) {
  R2 A = v[i0], B = v[i1], C = v[i2];
  double area = ((B - A) ^ (C - A)) * 0.5;
  ffassert(area > 0);
  int iv[3] = {i0, i1, i2};
  K.set(v, iv, r);
}

// Port of Carre_ (lgmesh.cpp) and, for removeduplicate=, of the constructor Mesh(nv,nt,neb,v,t,b,rmdup) (fem.cpp)
Mesh2 *Carre2_(int nx, int ny, Expression fx, Expression fy, Stack stack, int flags, KN_< long > lab, long reg, bool rmdup) {
  if (verbosity > 99) cout << " region = " << reg << " labels " << lab << endl;
  const int unionjack = 1;
  int nx1 = nx + 1, ny1 = ny + 1;
  int nbv = (nx1) * (ny1);
  int nbt = (nx)*ny * 2;
  int neb = (nx + ny) * 2;
  int l1 = 1, l2 = 2, l3 = 3, l4 = 4;
  if (lab.N( ) >= 1) l1 = lab[0];
  if (lab.N( ) >= 2) l2 = lab[1];
  if (lab.N( ) >= 3) l3 = lab[2];
  if (lab.N( ) >= 4) l4 = lab[3];

  Vertex2 *v = new Vertex2[nbv];
  Triangle2 *t = new Triangle2[nbt];
  BoundaryEdge2 *b = new BoundaryEdge2[neb];
  Vertex2 *vv = v;
  for (int j = 0; j < ny1; j++)
    for (int i = 0; i < nx1; i++) {
      R2 P((R)i / nx, (R)j / ny);
      vv->x = P.x;
      vv->y = P.y;
      vv->lab = 0;
      vv++;
    }
  if (fx || fy) {
    MeshPoint *mp = MeshPointStack(stack);
    vv = v;
    for (int j = 0; j < ny1; j++)
      for (int i = 0; i < nx1; i++) {
        mp->set(vv->x, vv->y);
        if (fx) vv->x = GetAny< R >((*fx)(stack));
        if (fy) vv->y = GetAny< R >((*fy)(stack));
        vv++;
      }
  }
  bool direct = det(v[0], v[1], v[nx1 + 1]) > 0;    //  sign of the triangle 0
  if (verbosity > 1 && !direct) cout << "  -- square : all triangles are reversed" << endl;

  // the triangles (vertex numbers), set at the end (after the removal of the duplicate vertices)
  KN< int > nut(3 * nbt);
  int *tt = nut;
#define CARRE2_T(a, b, c) (tt[0] = (a), tt[1] = (b), tt[2] = (c), tt += 3)
  for (int j = 0; j < ny; j++)
    for (int i = 0; i < nx; i++) {
      int i0 = i + j * nx1;
      int i1 = i0 + 1;
      int i2 = i1 + nx1;
      int i3 = i2 - 1;
      bool c00 = (i == 0) && (j == 0);
      bool c10 = (i == nx - 1) && (j == 0);
      bool c01 = (i == 0) && (j == ny - 1);
      bool c11 = (i == nx - 1) && (j == ny - 1);
      bool cas = true;
      switch (flags) {
        case unionjack:
          cas = (i + j) % 2;
          break;
        case 2:
          cas = false;
          break;
        case 3:    // never triangle with 3 vertex on boundary
          cas = c01 || c10 ? false : true;
          break;
        case 4:    // never triangle with 3 vertex on boundary
          cas = c00 || c11 ? true : false;
          break;
        default:
          cas = true;
      };
      if (cas) {    // diag 1
        if (direct) {
          CARRE2_T(i0, i1, i2);
          CARRE2_T(i0, i2, i3);
        } else {
          CARRE2_T(i1, i0, i2);
          CARRE2_T(i2, i0, i3);
        }
      } else {    // diag 2
        if (direct) {
          CARRE2_T(i0, i1, i3);
          CARRE2_T(i3, i1, i2);
        } else {
          CARRE2_T(i1, i0, i3);
          CARRE2_T(i1, i3, i2);
        }
      }
    }
#undef CARRE2_T
  // the old triangles are built here: stop on a negative or null triangle as they do
  for (int k = 0; k < nbt; k++) {
    R2 A = v[nut[3 * k]], B = v[nut[3 * k + 1]], C = v[nut[3 * k + 2]];
    ffassert(((B - A) ^ (C - A)) * 0.5 > 0);
  }
  KN< int > nub(2 * neb), labb(neb);
  int kb = 0;
#define CARRE2_B(a, b, l) (nub[2 * kb] = (a), nub[2 * kb + 1] = (b), labb[kb] = (l), kb++, v[a].lab = v[b].lab = (l))
  for (int i = 0; i < nx; i++) {    // bottom
    int i1 = i, i2 = i1 + 1;
    CARRE2_B(i1, i2, l1);
  }
  for (int j = 0; j < ny; j++) {    // right
    int i = nx;
    int i1 = i + j * nx1, i2 = i1 + nx1;
    CARRE2_B(i1, i2, l2);
  }
  for (int i = 0; i < nx; i++) {    // up
    int j = ny;
    int i1 = i + j * nx1, i2 = i1 + 1;
    CARRE2_B(i1, i2, l3);
  }
  for (int j = 0; j < ny; j++) {    // left
    int i = 0;
    int i1 = i + j * nx1, i2 = i1 + nx1;
    CARRE2_B(i1, i2, l4);
  }
#undef CARRE2_B
  int nv = nbv, nt = nbt, nbe = neb;
  if (rmdup) {    //  remove duplicate points
    map< pair< int, int >, int > bbe;
    KN< int > renum(nbv), rsave(nbv, 0);    // old -> new
    double hmin = 1e100;
    R2 Pn(1e100, 1e100), Px(-1e100, -1e100);
    for (int k = 0; k < nbt; k++)
      for (int e = 0; e < 3; e++) {
        R2 E = (R2)v[nut[3 * k + (e + 2) % 3]] - (R2)v[nut[3 * k + (e + 1) % 3]];
        hmin = min(hmin, sqrt((E, E)));
      }
    for (int i = 0; i < nbv; i++) {
      R2 P(v[i]);
      Pn = Minc(P, Pn);
      Px = Maxc(P, Px);
    }
    ffassert(hmin > Norme2(Pn - Px) / 1e9);
    double hseuil = hmin / 10.;
    if (verbosity > 2) cout << "      - hmin =" << hmin << " ,  Bounding Box: " << Pn << " " << Px << " hseuil =" << hseuil << endl;
    {
      // the quadtree of the old mesh, on a copy of the vertices
      Fem2D::Vertex *ov = new Fem2D::Vertex[nbv];
      for (int i = 0; i < nbv; i++) {
        ov[i].x = v[i].x;
        ov[i].y = v[i].y;
      }
      FQuadTree *quadtree = new FQuadTree(ov, Pn, Px, 0);
      nv = 0;
      for (int ii = 0; ii < nbv; ii++) {
        Fem2D::Vertex *pvi = quadtree->ToClose(ov[ii], hseuil);
        if (!pvi) {
          quadtree->Add(ov[ii]);
          rsave[ii] = 1;
          renum[ii] = nv++;
        } else
          renum[ii] = renum[pvi - ov];
      }
      delete quadtree;
      delete[] ov;
    }
    for (int i = 0; i < 3 * nbt; i++) nut[i] = renum[nut[i]];
    nbe = 0;
    for (int k = 0; k < neb; k++) {
      int i0 = renum[nub[2 * k]], i1 = renum[nub[2 * k + 1]];
      int ii0 = i0, ii1 = i1;
      if (ii1 < ii0) Exchange(ii0, ii1);
      pair< int, int > i01(ii0, ii1);
      if (bbe.find(i01) == bbe.end( )) {    // no exist
        nub[2 * nbe] = i0;
        nub[2 * nbe + 1] = i1;
        labb[nbe] = labb[k];
        nbe++;
        bbe[i01] = k;
      }
    }
    // compression vertices
    for (int ii = 0; ii < nbv; ii++)
      if (rsave[ii] == 1) {
        int i = renum[ii];
        v[i].x = v[ii].x;
        v[i].y = v[ii].y;
        v[i].lab = v[ii].lab;
      }
    if (verbosity > 1) cout << "     Mesh Compress:   vertices  " << nbv - nv << " Triangle " << nbt - nt << " Boundary Edge " << neb - nbe << endl;
  }
  for (int k = 0; k < nt; k++) {
    int iv[3] = {nut[3 * k], nut[3 * k + 1], nut[3 * k + 2]};
    t[k].set(v, iv, reg);
  }
  for (int k = 0; k < nbe; k++) {
    int iv[2] = {nub[2 * k], nub[2 * k + 1]};
    b[k].set(v, iv, labb[k]);
  }
  Mesh2 *m = new Mesh2(nv, nt, nbe, v, t, b);
  if (verbosity)
    cout << "  -- Square mesh : nb vertices  =" << m->nv << " ,  nb triangles = " << m->nt << " ,  nb boundary edges " << m->nbe << " rmdup= " << rmdup << endl;
  return m;
}
Mesh2 *Carre2(int nx, int ny, Expression fx, Expression fy, Stack stack, int flags, KN_< long > lab, long reg, bool rmdup) {
  Mesh2 *m = Carre2_(nx, ny, fx, fy, stack, flags, lab, reg, rmdup);
  Add2StackOfPtr2FreeRC(stack, m);
  return m;
}

// Port of the constructor Mesh(nv, R2 *) (fem.cpp): the Delaunay triangulation of the points (vertices of label 0,
// kernel generator mshptg8_), and the boundary edges built by the mesh (label 1)
static const Mesh2 *TriangulatePoints(int nv, const R2 *P) {
  RawMesh2 M;
  M.v.resize(nv);
  for (int i = 0; i < nv; i++) {
    M.v[i].x = P[i].x;
    M.v[i].y = P[i].y;
    M.v[i].lab = 0;
  }
  BuildEmptyTriangles(M, true);
  return BuildMesh2(M);
}
// Port of ReadTriangulate and Triangulate (BamgFreeFem.cpp)
pmesh2 ReadTriangulate2(string *const &s) {
  KN< R2 > xy;
  char c;
  int nv = 0;
  for (int step = 0; step < 2; step++) {
    nv = 0;
    ifstream f(s->c_str( ));
    if (!f) {
      cerr << " Error opening file " << *s << endl;
      ExecError("Opening file ");
    }
    while (f.good( )) {
      R2 P;
      f >> P;
      if (!f.good( )) break;
      if (step) xy[nv] = P;
      nv++;
      while (f.get(c) && (c != '\n' && c != '\r')) (void)0;    // eat until control (new line
    }
    if (!step && nv) xy.init(nv);    // alloc the array
  }
  if (verbosity) cout << " we read  " << nv << " coordinates  xy " << endl;
  return TriangulatePoints(nv, xy);
}
pmesh2 Triangulate2(const KN_< double > &xx, const KN_< double > &yy) {
  ffassert(xx.N( ) == yy.N( ));
  int nv = xx.N( );
  KN< R2 > xy(nv);
  for (int i = 0; i < nv; ++i) xy[i] = R2(xx[i], yy[i]);
  return TriangulatePoints(nv, xy);
}

// Port of classBuildMeshArray (lgmesh.cpp): buildmesh(nv, nt, nbe, xyl, nut, nube), the mesh given by its arrays
// (numbers from 0)
const Mesh2 *BuildMeshArray2(long nv, long nt, long nbe, const KNM_< double > &xyl, const KNM_< long > &nut, const KNM_< long > &nube) {
  cout << nv << " " << nt << " " << nbe << endl;
  cout << xyl.N( ) << " " << xyl.M( ) << endl;
  cout << nut.N( ) << " " << nut.M( ) << endl;
  cout << nube.N( ) << " " << nube.M( ) << endl;
  ffassert(xyl.N( ) >= nv && xyl.M( ) >= 3);
  ffassert(nut.N( ) >= nt && nut.M( ) >= 4);
  ffassert(nube.N( ) >= nbe && nube.M( ) >= 3);
  Vertex2 *v = new Vertex2[nv];
  Triangle2 *t = new Triangle2[nt];
  BoundaryEdge2 *b = new BoundaryEdge2[nbe];
  for (int i = 0; i < nv; ++i) {
    v[i].x = xyl(i, 0);
    v[i].y = xyl(i, 1);
    v[i].lab = xyl(i, 2);
  }
  for (int i = 0; i < nt; ++i) SetProducerTriangle(t[i], v, nut(i, 0), nut(i, 1), nut(i, 2), nut(i, 3));
  for (int i = 0; i < nbe; ++i) {
    int iv[2] = {(int)nube(i, 0), (int)nube(i, 1)};
    b[i].set(v, iv, nube(i, 2));
  }
  Mesh2 *pth = new Mesh2(nv, nt, nbe, v, t, b);
  if (verbosity) cout << "  -- BuildMesh " << pth << " " << nv << " " << nt << " " << nbe << endl;
  return pth;
}

// Port of bamg2msh(const bamg::Geometry &) (BamgFreeFem.cpp), the mesh of buildmeshborder: the vertices of the
// geometry and one boundary edge by edge of the geometry, given as the old one gives it (twice its first vertex),
// and the triangles made by the constructor of a mesh without triangle (Mesh::BuilTriangles)
const Mesh2 *bamg2mesh2(const bamg::Geometry &Gh) {
  int nv = Gh.nbv;
  int neb = Gh.nbe;
  RawMesh2 M;
  M.v.resize(nv);
  M.b.resize(neb);
  for (int i = 0; i < nv; i++) {
    const bamg::GeometricalVertex &vg(Gh[i]);
    M.v[i].x = vg.r.x;
    M.v[i].y = vg.r.y;
    M.v[i].lab = vg.ref( );
  }
  for (int ie = 0; ie < neb; ie++) {
    const bamg::GeometricalEdge &e = Gh(ie);
    int i0 = Gh.Number(e[0]), i1 = Gh.Number(e[0]);
    M.b[ie].v[0] = i0;
    M.b[ie].v[1] = i1;
    M.b[ie].lab = e.ref;
  }
  BuildEmptyTriangles(M, true);
  return BuildMesh2(M);
}

// ----------------------------------------------------------------------------------------------------------------
static void Load_Init( ) {
  if (verbosity > 1) cout << " load: Mesh2_tools_native (mesh tools on mesh2)" << endl;
  // 1. movemesh, checkmovemesh
  Global.Add("movemesh", "(", new OneOperatorCode< MoveMesh2d >);
  Global.Add("checkmovemesh", "(", new OneOperatorCode< CheckMoveMesh2d >);
  // 2. trunc
  Global.Add("trunc", "(", new Op_trunc_mesh2d);
  // 3. change
  Global.Add("change", "(", new SetMesh2d);
  // 4. emptymesh
  Global.Add("emptymesh", "(", new OneOperator1_< pmesh2, pmesh2, E_F_F0_Add2RC< pmesh2, pmesh2 > >(EmptyTheMesh2));
  Global.Add("emptymesh", "(", new OneOperator2_< pmesh2, pmesh2, KN< long > *, E_F_F0F0_Add2RC< pmesh2, pmesh2, KN< long > * > >(EmptyTheMesh2));
  // 5. gluing
  Dcl_Type< listMesh2d >( );
  TheOperators->Add("+", new OneBinaryOperator_st< Op2_addmesh2d< listMesh2d, pmesh2, pmesh2 > >);
  TheOperators->Add("+", new OneBinaryOperator_st< Op2_addmesh2d< listMesh2d, listMesh2d, pmesh2 > >);
  TheOperators->Add("=", new OneBinaryOperator_st< Op2_setmesh2d< false, pmesh2 *, pmesh2 *, listMesh2d > >);
  TheOperators->Add("<-", new OneBinaryOperator_st< Op2_setmesh2d< true, pmesh2 *, pmesh2 *, listMesh2d > >);
  Global.Add("gluemesh", "(", new Op_GluMesh2dtab);
  Global.Add("gluemesh", "(", new Op_GluMesh2dtab(1));
  Global.Add("gluemesh", "(", new Op_GluMesh2dtab(1, 1));    // gluemesh([Tha, Thb, ...])
  // 6. splitmesh
  Global.Add("splitmesh", "(", new OneOperatorCode< SplitMesh2dOp >);
  // 7. files (savemesh has the preference 1: the kernel has a savemesh(mesh2, string) for the .msh format only)
  TheOperators->Add("<-", new OneOperator2_< pmesh2 *, pmesh2 *, string * >(&initMesh2d));
  Global.Add("savemesh", "(", new OneOperatorCode< SaveMesh2d, 1 >);
  // readmesh2: another name of readmesh (registered in lgmesh.cpp)
  Global.Add("readmesh2", "(", new OneOperator1_< pmesh2, string *, E_F_F0_Add2RC< pmesh2, string * > >(ReadMesh2));
  TheOperators->Add("<-", new SetMesh2FromOldMesh(true));
  TheOperators->Add("=", new SetMesh2FromOldMesh(false));
  // 8. accessors and small functions
  Add< pmesh2 * >("area", ".", new OneOperator1< double, pmesh2 * >(pmesh2_area));
  Add< GlgElement< Mesh2 > >("area", ".", new OneOperator1_< double, GlgElement< Mesh2 > >(getarea2d));
  Add< GlgBoundaryElement< Mesh2 > >("length", ".", new OneOperator1_< double, GlgBoundaryElement< Mesh2 > >(getlength2d));
  Global.Add("boundingbox", "(", new OneOperator2_< long, KN< double > *, pmesh2 >(Boundingbox2d));
  Global.Add("boundingbox", "(", new OneOperator2_< long, pmesh2, KN< double > * >(Boundingbox2d));
  Global.Add("chi", "(", new OneOperator1s_< double, pmesh2, E_F_F0s_< double, pmesh2, E_F0mps > >(Chi2d));
  Global.Add("dist", "(", new OneOperator1s_< double, pmesh2, E_F_F0s_< double, pmesh2, E_F0mps > >(Dist2d));
  Global.Add("projection", "(", new Projection2d_Op);
  Global.Add("SameMesh", "(", new OneOperator2_< bool, pmesh2, pmesh2 >(SameMesh2d));
  Global.Add("savegnuplot", "(", new OneOperator2_< long, pmesh2, string * >(savegnuplot2d));
  Global.Add("arealevelset", "(", new OneOperator3_< double, pmesh2, KN< double > *, double >(arealevelset2d));
  Global.Add("arealevelset", "(", new OneOperator4_< double, pmesh2, KN< double > *, double, KN< double > * >(arealevelset2d));
  Global.Add("AddLayers", "(", new OneOperator4_< bool, pmesh2, KN< double > *, long, KN< double > * >(AddLayers2d));
  Global.Add("AddLayers", "(", new OneOperator4_< bool, pfes2d, KN< double > *, long, KN< double > * >(AddLayersVh2d));
}
// called by the kernel initialisation (lgfem.cpp)
void init_lgmesh2tools( ) { Load_Init( ); }
