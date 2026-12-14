// Mesh tools on the generic 2D mesh (mesh2) tied to the bamg mesh generator and to the interpolation
// between meshes:
//   - adaptmesh(Th2, ...)                 -> mesh2   (direct Mesh2 <-> bamg::Triangles, no old Fem2D::Mesh)
//   - interpolate(Vh2, Wh2, ...)          -> matrix  (mesh2/mesh2, mesh2/mesh, mesh/mesh2, and (Vh2, xx, yy))
// Kernel destination of each block: see the banner comment of the block.
//
// build: ff-c++ -auto Mesh2_tools_bamg.cpp
#include <sstream>
#include "ff++.hpp"
#include "AFunction_ext.hpp"

#include "Meshio.h"
#include "Mesh2.h"
#include "QuadTree.h"
#include "SetOfE4.h"
#include "BamgFreeFem.hpp"

#include <set>
#include <map>
#include <cstring>

using namespace std;
using Fem2D::Mesh2;
using Fem2D::MeshPoint;

// =====================================================================================================
//  Block 1: Mesh2 <-> bamg::Triangles                         (kernel: src/femlib/BamgFreeFem.cpp/.hpp)
// =====================================================================================================

namespace {

  // Same as Mesh::gibbsv (src/femlib/gibbs.cpp), for a triangle array given by vertex numbers
  // (tri[3*k+j]): builds the vertex-vertex graph (ptvoi, vois) used by gibbsa_.
  int gibbsv2(long nbss, long nbt, const int *tri, long *ptvoi, long *vois, long *lvois, long *w, long *v) {
    long i, j, k, T, ss, iii, ptv, ptv1, i2;
    --v;
    --w;
    --vois;
    --ptvoi;
    for (i = 1; i <= nbss; ++i) {
      w[i] = -1;
      ptvoi[i] = 0;
    }
    ptvoi[nbss + 1] = 0;
    for (i = 0; i < nbt; ++i)
      for (j = 0; j < 3; ++j) {
        ss = tri[3 * i + j] + 1;
        ++ptvoi[ss + 1];
        w[ss] = 0;
      }
    for (i = 1; i <= nbss; ++i) ptvoi[i + 1] += ptvoi[i];
    for (i = 0; i < nbt; ++i)
      for (j = 0; j < 3; ++j) {
        ss = tri[3 * i + j] + 1;
        ++ptvoi[ss];
        v[ptvoi[ss]] = i;
      }
    ptv1 = 0;
    iii = 1;
    for (i = 1; i <= nbss; ++i) {
      ptv = ptv1 + 1;
      ptv1 = ptvoi[i];
      ptvoi[i] = iii;
      i2 = ptv1;
      for (j = ptv; j <= i2; ++j) {
        T = v[j];
        for (k = 0; k < 3; ++k) {
          ss = tri[3 * T + k] + 1;
          if (w[ss] != i) {
            w[ss] = i;
            if (iii > *lvois) return 2;    // not enough room
            vois[iii] = ss;
            ++iii;
          }
        }
      }
    }
    ptvoi[nbss + 1] = iii;
    *lvois = iii - 1;
    return 0;
  }

}    // namespace

// Same as Mesh::renum (src/femlib/gibbs.cpp): Gibbs renumbering of the vertices.  Returns true and
// fills r (old number -> new number) when the renumbering has to be applied (same test as the old code).
// Declared in lgmesh3.hpp: the only Gibbs renumbering of the vertices of a 2D triangle mesh (kernel and plugins).
bool GibbsRenumbering2d(long nv, long nt, const int *tri, std::vector< long > &r) {
  long pfold = 0, pfnew = 0;
  long nbvoisin = 10 * nv;
  long printint = 0, iodev = 6;
  KN< long > ptvois(nv + 1), nn(3 * nt + 1), vois(nbvoisin + 10);
  r.resize(nv + 1);
  int err = gibbsv2(nv, nt, tri, ptvois, vois, &nbvoisin, &r[0], nn);
  if (err == 0) {
    KN< long > m(nv + 1), nn1(nv + 1), nnv((nv + 1) << 1), nx(nv + 1), ny(nv + 1), w1(nv + 1), w2(nv + 1);
    long lnv = nv;
    err = gibbsa_(&lnv, ptvois, vois, &r[0], m, nnv, nx, ny, nn1, w1, w2, &pfold, &pfnew, &printint, &iodev);
  }
  if (verbosity > 1)
    cout << "  -- Mesh: Gibbs: old skyline = " << pfold << "  new skyline = " << pfnew << endl;
  if (err == 0 && (pfnew <= pfold)) {
    for (long i = 0; i < nv; i++) r[i] -= 1;
    return true;
  }
  return false;
}

// bamg::Triangles -> Mesh2: same algorithm, same numbering as bamg2msh (src/femlib/BamgFreeFem.cpp),
// including the duplication of the vertices of the cracks and the Gibbs renumbering of the vertices.
const Mesh2 *bamg2mesh2(bamg::Triangles *tTh, bool renumbering) {
  using namespace bamg;
  typedef Mesh2::Vertex Vertex2;
  using Fem2D::BoundaryEdge2;
  using Fem2D::Triangle2;
  bamg::Triangles &th(*tTh);
  tTh->ReNumberingTheTriangleBySubDomain(!renumbering);    //  just compress
  Int4 i, j, k = 0;
  int nv = tTh->nbv;
  int nt = tTh->nbt - tTh->NbOutT;
  int neb = tTh->nbe;

  int nbcrakev = 0;
  tTh->ReMakeTriangleContainingTheVertex( );
  KN< int > tri(3 * nt);    // vertex numbers of the triangles (-1: unset)
  tri = -1;
  if (verbosity > 5)
    cout << "  -- Before cracking mesh:  Nb Triangles = " << nt << " Nb of Vertices " << nv << endl;
  for (int iv = 0; iv < th.nbv; iv++) {    // vertex
    const bamg::Vertex &v(th[iv]);
    int kk = 0;     // nb cracked
    int kc = 0;
    int kkk = 0;    // nb triangle  with same number
    bamg::Triangle *tbegin = v.t;
    int vv = iv;
    int i = v.vint;
    throwassert(tbegin && (i >= 0) && (i < 3));
    // turn around the vertex v
    TriangleAdjacent ta(tbegin, bamg::EdgesVertexTriangle[i][0]);    // previous edge
    int k = 0;
    do {
      int kv = bamg::VerticesOfTriangularEdge[ta][1];
      k++;
      bamg::Triangle *tt(ta);
      throwassert(&v == &(*tt)[kv]);
      if (ta.Cracked( )) {
        if (kk == 0) tbegin = ta, kkk = 0;    //  begin by a cracked edge  => restart
        if (kkk) {
          kc = 1;
          vv = nv++;
          kkk = 0;
        }    // new vertex if use
        kk++;
        // number of cracked edge view
      }
      if (tt->link) {    // if good triangles store the value
        int it = th.Number(tt);
        throwassert(it < nt);
        tri[3 * it + kv] = vv;
        kkk++;
      } else if (kk) {    // crack + boundary
        if (kkk) {
          kc = 1;
          vv = nv++;
          kkk = 0;
        }    // new vertex if use
      }

      ta = Next(ta).Adj( );
    } while ((tbegin != ta));
    throwassert(k);
    if (kc) nbcrakev++;
  }
  double badvalue = 12345e100;
  KN< double > vx(nv), vy(nv);    // the vertices (the Vertex2 array is built at the end, after the renumbering)
  KN< int > vlab(nv);
  vx = badvalue;
  //  set the vertices --
  for (i = 0; i < nt; i++)
    for (j = 0; j < 3; j++) {
      int k = tri[3 * i + j];
      throwassert(k >= 0 && k < nv);
      bamg::Vertex &thv(th(i)[j]);
      vx[k] = thv.r.x;
      vy[k] = thv.r.y;
      vlab[k] = thv.ref( );
    }
  int kerr = 0;
  for (int i = 0; i < nv; ++i)
    if (vx[i] == badvalue) kerr++;
  if (kerr) {
    cerr << " bamg2mesh2: Error: missing " << kerr << " vertices ???? " << endl;
    cerr << " I  May be: Some giving point are outside the domain ???? " << endl;
    ExecError("Buildmesh : bamg2mesh2 missing vertices");
  }
  if (nbcrakev && verbosity > 2)
    cout << "  -- Nb of craked vertices = " << nbcrakev << " Nb of created vertices " << nv - th.nbv << endl;

  // the boundary edges
  KN< int > edg(2 * neb), edglab(neb);
  for (i = 0; i < tTh->nbe; i++) {
    int i0 = tTh->Number(tTh->edges[i][0]), i1 = tTh->Number(tTh->edges[i][1]);
    throwassert(i0 >= 0 && i0 < nv);
    throwassert(i1 >= 0 && i1 < nv);
    edg[2 * i] = i0;
    edg[2 * i + 1] = i1;
    edglab[i] = tTh->edges[i].ref;
  }
  // the regions of the triangles
  KN< int > trilab(nt);
  Int4 *reft = new Int4[tTh->nbt];
  long nerr = 0;
  tTh->ConsRefTriangle(reft);
  for (i = 0, k = 0; i < tTh->nbt; i++)
    if (tTh->triangles[i].link) {
      int i0 = tri[3 * k], i1 = tri[3 * k + 1], i2 = tri[3 * k + 2];
      Fem2D::R2 A(vx[i0], vy[i0]), B(vx[i1], vy[i1]), C(vx[i2], vy[i2]);
      nerr += (((B - A) ^ (C - A)) * 0.5) <= 0;
      trilab[k] = tTh->subdomains[reft[i]].ref;
      throwassert(k == i);
      k++;
    }
  delete[] reft;
  throwassert(nt == k);
  tTh->ReMakeTriangleContainingTheVertex( );

  if (verbosity)
    cout << "  --  mesh:  Nb of Triangles = " << setw(6) << nt << ", Nb of Vertices " << nv << endl;
  if (nerr) {
    cerr << "Fatal error: Number of Negative triangles " << nerr << endl;
    ExecError("bamg2mesh2 error negative triangle ");
  }
  // Gibbs renumbering of the vertices (as Mesh::renum called by bamg2msh)
  // (the old mesh is built, with its messages, before its renumbering: the message of the renumbering is kept
  //  and printed after the messages of the construction of the mesh)
  std::vector< long > r;
  std::ostringstream gibbsmessage;
  std::streambuf *coutbuf = cout.rdbuf(gibbsmessage.rdbuf( ));
  bool renum = false;
  try {
    renum = renumbering && GibbsRenumbering2d(nv, nt, tri, r);
  } catch (...) {
    cout.rdbuf(coutbuf);
    throw;
  }
  cout.rdbuf(coutbuf);
  Vertex2 *v = new Vertex2[nv];
  for (int i = 0; i < nv; ++i) {
    int ir = renum ? r[i] : i;
    v[ir].x = vx[i];
    v[ir].y = vy[i];
    v[ir].lab = vlab[i];
  }
  if (renum) {
    for (int i = 0; i < 3 * nt; ++i) tri[i] = r[tri[i]];
    for (int i = 0; i < 2 * neb; ++i) edg[i] = r[edg[i]];
  }
  Triangle2 *t = new Triangle2[nt];
  BoundaryEdge2 *b = new BoundaryEdge2[neb];
  for (int k = 0; k < nt; ++k) {
    int iv[3] = {tri[3 * k], tri[3 * k + 1], tri[3 * k + 2]};
    t[k].set(v, iv, trilab[k]);
  }
  for (int i = 0; i < neb; ++i) {
    int iv[2] = {edg[2 * i], edg[2 * i + 1]};
    b[i].set(v, iv, edglab[i]);
  }
  Mesh2 *m = new Mesh2(nv, nt, neb, v, t, b);
  cout << gibbsmessage.str( );
  return m;
}

// Mesh2 -> bamg::Triangles: same as the two msh2bamg of src/femlib/BamgFreeFem.cpp in one function
// (periodic = true: the second one, with the numbering of the periodic vertices and boundary edges)
bamg::Triangles *mesh2tobamg(const Mesh2 &Th, double cutoffradian, long *reqedgeslab, int nreqedgeslab,
                             bool periodic, int nbdfe, const int *ndfv, const int *ndfe) {
  using namespace bamg;
  Triangles *Tn = new Triangles(Th.nv);
  KN< int > equiedges(Th.nbe);
  for (int i = 0; i < Th.nbe; i++) equiedges[i] = 2 * i;
  if (periodic && nbdfe != 0) {
    KN< int > kk(Th.nbe), kn(Th.nbe);
    kk = 0;
    for (int i = 0; i < Th.nbe; i++) {
      int df = ndfe[i];
      kk[df]++;
      if (kk[df] == 1)
        kn[df] = i;
      else {
        int k = kn[df], sens = 0;
        int di0 = ndfv[Th(Th.be(i)[0])];
        int di1 = ndfv[Th(Th.be(i)[1])];
        int dk0 = ndfv[Th(Th.be(k)[0])];
        int dk1 = ndfv[Th(Th.be(k)[1])];
        if ((di0 == dk0) && (di1 == dk1))
          sens = 0;
        else if ((di1 == dk0) && (di0 == dk1))
          sens = 1;
        else {
          cout << "Error in periodic mesh " << di0 << " " << di1 << " <=> " << dk0 << " " << dk1 << endl;
          ExecError("bug periodic mesh in ??? ");
        }
        equiedges[i] = 2 * k + sens;
      }
    }
  }
  Tn->nbv = Th.nv;
  Tn->nbt = Th.nt;
  Tn->nbe = Th.nbe;
  Tn->name = new char[strlen("msh2bamg") + 1];
  strcpy(Tn->name, "msh2bamg");
  throwassert(Tn->triangles);
  Tn->edges = new bamg::Edge[Th.nbe];

  Int4 i;
  Metric Mid(1.);
  for (i = 0; i < Th.nv; i++) {
    Tn->vertices[i].r.x = Th(i).x;
    Tn->vertices[i].r.y = Th(i).y;
    Tn->vertices[i].m = Mid;
    Tn->vertices[i].ReferenceNumber = Th(i).lab;
  }
  for (i = 0; i < Th.nt; i++) {
    Tn->triangles[i] = bamg::Triangle(Tn, Th(i, 0), Th(i, 1), Th(i, 2));
    Tn->triangles[i].color = Th[i].lab;
  }
  // the required edges: no adaptation on this part of the boundary
  set< int > labreq;
  if (nreqedgeslab && verbosity) cout << " label of required edges ";
  for (int i = 0; i < nreqedgeslab; ++i) {
    if (verbosity) cout << " " << reqedgeslab[i];
    labreq.insert(reqedgeslab[i]);
  }
  bamg::GeometricalEdge paszero;
  if (nreqedgeslab && verbosity) cout << endl;
  int k = 0;
  for (i = 0; i < Th.nbe; i++) {
    Tn->edges[i].v[0] = Tn->vertices + Th(Th.be(i)[0]);
    Tn->edges[i].v[1] = Tn->vertices + Th(Th.be(i)[1]);
    Tn->edges[i].ref = Th.be(i).lab;
    Tn->edges[i].on = 0;
    if (labreq.find(Tn->edges[i].ref) != labreq.end( )) {
      k++;
      Tn->edges[i].on = &paszero;
    }
  }
  if (!periodic) {
    if (verbosity) cout << "  number of required edges : " << k << endl;
    Tn->ConsGeometry(cutoffradian);
  } else
    Tn->ConsGeometry(cutoffradian, equiedges);
  Tn->Gh.AfterRead( );
  Tn->SetIntCoor( );
  Tn->FillHoleInMesh( );
  return Tn;
}

// =====================================================================================================
//  Block 2: periodic numbering of the vertices and of the boundary edges of a Mesh2, for bamg
//  (same as BuildPeriodic2(..., const Mesh &, ...) of src/fflib/lgfem.cpp; kernel: same place, the
//   function can be made a template on the mesh type with the accessors nbe / be(i))
// =====================================================================================================
namespace {
  template< class T, int N >
  struct SmallVect {
    T v[N];
    T &operator[](int i) { return v[i]; }
    const T &operator[](int i) const { return v[i]; }
  };

  template< typename int2 >
  typename map< int, int2 >::iterator CloseTo(map< int, int2 > &m, int k) {
    typename map< int, int2 >::iterator i = m.find(k);
    if (i == m.end( )) {
      i = m.find(k + 1);
      if (i == m.end( )) i = m.find(k - 1);
    }
    return i;
  }

  int NumberCircularLinks(KN_< int > &ndfv) {
    int nbdfv = 0;
    for (int i = 0; i < ndfv.N( ); i++) {
      if (ndfv[i] >= i) {
        int j = i;
        int ii;
        int kkk = 0;
        do {
          ii = ndfv[j];
          ffassert(kkk++ < 10);
          assert(nbdfv <= j);
          ndfv[j] = nbdfv;
          j = ii;
        } while (j != nbdfv);
        nbdfv++;
      }
    }
    return nbdfv;
  }

  //  find k in circular list:  i , p[i], p[p[i]], ...
  bool InCircularList2(const int *p, int i, int k) {
    int j = i;
    int l = 0;
    do {
      if (j == k) return true;
      ffassert(l++ < 10);
      j = p[j];
    } while (j != i);
    return false;
  }
}    // namespace

bool BuildPeriodic2(int nbcperiodic, Expression *periodic, const Mesh2 &Th, Stack stack, int &nbdfv,
                    KN< int > &ndfv, int &nbdfe, KN< int > &ndfe) {
  typedef SmallVect< int, 2 > int2;
  typedef Fem2D::BoundaryEdge2 BoundaryEdge2;
  if (nbcperiodic) {
    ffassert(ndfv.N( ) == Th.nv);
    ffassert(ndfe.N( ) == Th.nbe);

    MeshPoint *mp = MeshPointStack(stack);
    MeshPoint smp = *mp;
    int n = nbcperiodic;
    if (verbosity > 2) cout << " Nb of pair of periodic conditions = " << n << endl;
    int *link1 = 0;
    int *link2 = 0;
    KN< int * > plk1(n), plk2(n);
    KN< int > nlk1(n), nlk2(n);
    KN< int > lab1(n), lab2(n);
    const double infty = numeric_limits< double >::infinity( );
    int nblink1, nblink2;
    int *plink1, *plink2;
    for (int step = 0; step < 2; step++) {
      nblink1 = 0, nblink2 = 0;
      plink1 = link1, plink2 = link2;
      for (int ip = 0, k = 0; ip < n; ip++, k += 4) {
        int label1 = GetAny< long >((*periodic[k + 0])(stack));
        int label2 = GetAny< long >((*periodic[k + 2])(stack));
        lab1[ip] = label1;
        lab2[ip] = label2;

        int l1 = nblink1;
        int l2 = nblink2;
        plk1[ip] = plink1;
        plk2[ip] = plink2;

        for (int ke = 0; ke < Th.nbe; ke++) {
          if (Th.be(ke).lab == label1) {
            if (plink1) *plink1++ = ke;
            nblink1++;
          } else if (Th.be(ke).lab == label2) {
            if (plink2) *plink2++ = ke;
            nblink2++;
          }
        }
        nlk1[ip] = nblink1 - l1;
        nlk2[ip] = nblink2 - l2;
      }
      if (step) break;    // no realloc
      if (verbosity > 3) cout << "  Periodic = " << nblink1 << " " << nblink2 << " step=" << step << endl;
      link1 = new int[nblink1];
      link2 = new int[nblink2];
      if (nblink1 != nblink2) ExecError("Periodic:  the both number of edges is not the same ");
    }
    if (nblink1 > 0) {
      for (int ip = 0, k = 0; ip < n; ip++, k += 4) {
        map< int, int2 > m;
        const int kk1 = 1, kk2 = 3;
        int label1 = lab1[ip], label2 = lab2[ip];
        int n1 = nlk1[ip], n2 = nlk2[ip];
        int *pke1 = plk1[ip], *pke2 = plk2[ip];
        double xmn = infty, xmx = -infty, hmn = infty;
        if (verbosity > 1)
          cout << "  --Update: periodic  couple label1= " << label1 << ", n edges= " << n1 << "; "
               << ", label2= " << label2 << ", n edges= " << n2 << endl;
        if (n1 != n2) ExecError("periodic BC:  the number of edges is not the same");
        for (int i1 = 0; i1 < n1; i1++) {
          const BoundaryEdge2 &e = Th.be(pke1[i1]);
          if (e.lab == label1) {
            mp->set(e[0].x, e[0].y);
            double x0 = GetAny< double >((*periodic[k + kk1])(stack));
            mp->set(e[1].x, e[1].y);
            double x1 = GetAny< double >((*periodic[k + kk1])(stack));
            xmn = Min(x1, x0, xmn);
            xmx = Max(x1, x0, xmx);
            hmn = Min(hmn, Abs(x1 - x0));
          }
        }
        ffassert(hmn > 1.0e-20);
        double coef = 8 / hmn;
        double x0 = xmn;
        if (verbosity > 2)
          cout << "  --Update: periodic " << xmn << " " << xmx << " "
               << " h=" << hmn << endl;
        ffassert(!n1 || (coef > 1e-10 && (xmx - xmn) * coef < 1.e7));

        //  map construction ----
        for (int i1 = 0; i1 < n1; i1++) {
          int ie = pke1[i1];
          const BoundaryEdge2 &e = Th.be(pke1[i1]);
          if (e.lab == label1)
            for (int ne = 0; ne < 2; ne++) {
              int2 i2;
              i2[0] = ie;
              i2[1] = -1;
              mp->set(e[ne].x, e[ne].y);
              double xx = GetAny< double >((*periodic[k + kk1])(stack));
              int i0 = (int)((xx - x0) * coef);
              map< int, int2 >::iterator im = CloseTo(m, i0);
              if (im == m.end( )) {
                im = m.insert(pair< int, int2 >(i0, i2)).first;
              } else {
                assert((im->second[1] < 0) && (im->second[0] >= 0));
                im->second[1] = ie;
              }
            }
        }

        for (int i2 = 0; i2 < n2; i2++) {
          int ie2 = pke2[i2];
          const BoundaryEdge2 &e = Th.be(ie2);
          if (e.lab == label2) {
            mp->set(e[0].x, e[0].y);
            double xx0 = GetAny< double >((*periodic[k + kk2])(stack));
            mp->set(e[1].x, e[1].y);
            double xx1 = GetAny< double >((*periodic[k + kk2])(stack));

            int i0 = int((xx0 - x0) * coef);
            int i1 = int((xx1 - x0) * coef);
            map< int, int2 >::iterator im0 = CloseTo(m, i0);
            map< int, int2 >::iterator im1 = CloseTo(m, i1);
            if (im0 == m.end( ) || im1 == m.end( )) {
              cout << "Abscisse: s0 = " << xx0 << " <==> s1 " << xx1 << endl;
              ExecError("periodic: Sorry one vertex of edge is losted ");
            }
            int ie1 = -1;
            if (((ie1 = im0->second[0]) == im1->second[1]) && (ie1 >= 0))
              ;
            else if (((ie1 = im0->second[1]) == im1->second[1]) && (ie1 >= 0))
              ;
            else if (((ie1 = im0->second[1]) == im1->second[0]) && (ie1 >= 0))
              ;
            else if (((ie1 = im0->second[0]) == im1->second[0]) && (ie1 >= 0))
              ;
            else {
              cout << ie2 << " ~ " << im0->second[0] << " " << im0->second[1] << ", " << im1->second[0] << " "
                   << im1->second[1] << endl;
              ExecError("periodic: Sorry one edge is lost");
            }
            ffassert(ie1 >= 0 && ie1 < Th.nbe);
            const BoundaryEdge2 &ep = Th.be(ie1);
            mp->set(ep[0].x, ep[0].y);
            double yy0 = GetAny< double >((*periodic[k + kk1])(stack));
            mp->set(ep[1].x, ep[1].y);
            double yy1 = GetAny< double >((*periodic[k + kk1])(stack));

            pke1[i2] = ie1 * 2 + (((yy1 - yy0) < 0) == ((xx1 - xx0) < 0));
          }
        }
      }

      *mp = smp;
      for (int i = 0; i < Th.nbe; i++) ndfe[i] = i;    // circular link
      for (int i = 0; i < Th.nv; i++) ndfv[i] = i;     // circular link
      for (int i = 0; i < nblink1; i++) {
        int ie1 = link1[i] / 2;
        int sens = link1[i] % 2;
        int ie2 = link2[i];
        assert(ie1 != ie2);
        if (!InCircularList2(ndfe, ie1, ie2))    // merge of two list
          Exchange(ndfe[ie1], ndfe[ie2]);
        for (int ke2 = 0; ke2 < 2; ke2++) {
          int ke1 = ke2;
          if (!sens) ke1 = 1 - ke1;
          int iv1 = Th(Th.be(ie1)[ke1]);
          int iv2 = Th(Th.be(ie2)[ke2]);
          if (!InCircularList2(ndfv, iv1, iv2))    // merge of two list
            Exchange(ndfv[iv2], ndfv[iv1]);
        }
      }
      nbdfv = NumberCircularLinks(ndfv);
      nbdfe = NumberCircularLinks(ndfe);
      if (verbosity > 2) cout << "  -- nb df on vertices " << nbdfv << endl;
      delete[] link1;
      delete[] link2;
      return true;
    } else {
      delete[] link1;
      delete[] link2;
    }
  }
  return false;
}

// =====================================================================================================
//  Block 3: adaptmesh(Th2, ...)       (kernel: src/fflib/lgmesh.cpp, next to the class Adaptation;
//  the two classes only differ by the mesh type: a template Adaptation<MeshT> is the natural merge)
// =====================================================================================================
class Adaptation2d : public E_F0mps {
 public:
  typedef pmesh2 Result;

  static basicAC_F0::name_and_type name_param[];
  static const int n_name_param = 28;

  int nbsol;
  Expression nargs[n_name_param];
  Expression getmesh;
  Expression em11, em22, em12;
  int typesol[1000];
  vector< Expression > sol;
  int nbcperiodic;
  Expression *periodic;

  double arg(int i, Stack stack, double a) const { return nargs[i] ? GetAny< double >((*nargs[i])(stack)) : a; }
  long arg(int i, Stack stack, long a) const { return nargs[i] ? GetAny< long >((*nargs[i])(stack)) : a; }
  long *arg(int i, Stack stack, long *a) const { return nargs[i] ? GetAny< long * >((*nargs[i])(stack)) : a; }
  bool arg(int i, Stack stack, bool a) const { return nargs[i] ? GetAny< bool >((*nargs[i])(stack)) : a; }
  int arg(int i, Stack stack, int a) const { return nargs[i] ? GetAny< int >((*nargs[i])(stack)) : a; }

  Adaptation2d(const basicAC_F0 &args) : nbsol(args.size( ) - 1), sol(args.size( ) - 1) {
    em11 = 0;
    em22 = 0;
    em12 = 0;

    args.SetNameParam(n_name_param, name_param, nargs);
    getmesh = to< pmesh2 >(args[0]);
    int ksol = 0;
    ffassert(nbsol < (int)(sizeof(typesol) / sizeof(int)));
    for (int i = 1; i < nbsol + 1; i++)
      if (args[i].left( ) == atype< E_Array >( )) {
        const E_Array *a = dynamic_cast< const E_Array * >(args[i].LeftValue( ));
        ffassert(a);
        ksol += a->size( );
      } else
        ksol++;
    sol.resize(ksol);
    ksol = 0;
    for (int i = 1; i < nbsol + 1; i++)
      if (args[i].left( ) == atype< E_Array >( )) {
        const E_Array *a = dynamic_cast< const E_Array * >(args[i].LeftValue( ));
        ffassert(a);
        int N = a->size( );
        typesol[i - 1] = N - 1;    // ok in 2D
        if (N <= 4) {
          for (int j = 0; j < N; j++) sol[ksol++] = to< double >((*a)[j]);
        } else {
          lgerror(" adaptmesh: a vector with more than 4 components");
        }
      } else {
        typesol[i - 1] = 0;
        sol[ksol++] = to< double >(args[i]);
      }
    const E_Array *expmetrix = dynamic_cast< const E_Array * >(nargs[24]);

    if (expmetrix) {
      if (expmetrix->nbitem( ) != 3) ExecError("\nSorry we wait an array with 3 componants in: metrix=[m11,m12,m22]");

      em11 = (*expmetrix)[0];
      em12 = (*expmetrix)[1];
      em22 = (*expmetrix)[2];

      if ((*expmetrix)[0].left( ) != atype< KN< double > * >( ))
        CompileError("Sorry the fist  array componant in metrix=[m11,m12,m22] must be vector");
      if ((*expmetrix)[1].left( ) != atype< KN< double > * >( ))
        CompileError("Sorry the second  array componant in metrix=[m11,m12,m22] must be vector");
      if ((*expmetrix)[2].left( ) != atype< KN< double > * >( ))
        CompileError("Sorry the third  array componant in metrix=[m11,m12,m22] must be vector");
    }
    nbcperiodic = 0;
    periodic = 0;
    GetPeriodic(2, nargs[25], nbcperiodic, periodic);
  }

  static ArrayOfaType typeargs( ) { return ArrayOfaType(atype< pmesh2 >( ), true); }
  static E_F0 *f(const basicAC_F0 &args) { return new Adaptation2d(args); }
  AnyType operator( )(Stack s) const;
  operator aType( ) const { return atype< pmesh2 >( ); }
};

basicAC_F0::name_and_type Adaptation2d::name_param[Adaptation2d::n_name_param] = {
  {"hmin", &typeid(double)},
  {"hmax", &typeid(double)},
  {"err", &typeid(double)},
  {"errg", &typeid(double)},
  {"nbvx", &typeid(long)},    // 4
  {"nbsmooth", &typeid(long)},
  {"nbjacoby", &typeid(long)},
  {"ratio", &typeid(double)},
  {"omega", &typeid(double)},
  {"iso", &typeid(bool)},    // 9
  {"abserror", &typeid(bool)},
  {"cutoff", &typeid(double)},
  {"verbosity", &typeid(long)},
  {"inquire", &typeid(bool)},
  {"splitpbedge", &typeid(bool)},    // 14
  {"maxsubdiv", &typeid(double)},
  {"anisomax", &typeid(double)},
  {"rescaling", &typeid(bool)},
  {"keepbackvertices", &typeid(bool)},
  {"IsMetric", &typeid(bool)},    // 19
  {"power", &typeid(double)},     // 20
  {"thetamax", &typeid(double)},
  {"splitin2", &typeid(bool)},
  {"nomeshgeneration", &typeid(bool)},
  {"metric", &typeid(E_Array)},              // 24
  {"periodic", &typeid(E_Array)},            // 25
  {"requirededges", &typeid(KN_< long >)},    // 26
  {"warning", &typeid(long *)}               // 27
};

AnyType Adaptation2d::operator( )(Stack stack) const {
  using namespace bamg;
  using bamg::Abs;
  using bamg::Max;
  using bamg::Min;

  Real8 err = arg(2, stack, 0.01);                // coef in the metric
  Real8 errg = arg(3, stack, Min(0.01, err));
  // nbvx (arg 4) is not used: the maximal number of vertices is computed from the metric (below)
  static bool nbvxmessage = false;    // the message of the adaptmesh of the old mesh, once
  if (nargs[4] && verbosity && mpirank == 0 && !nbvxmessage) {
    nbvxmessage = true;
    cout << " -- adaptmesh: the parameter nbvx is not used any more, the number of vertices is computed "
            "automatically from the metric" << endl;
  }
  long nbsx = 9000L;
  long nbsmooth = arg(5, stack, 3L);
  long nbjacobi = arg(6, stack, 0L);    // if increased will be more smooth
  const Real8 raison = arg(7, stack, 1.8);
  const Real8 omega = arg(8, stack, 1.0);
  bool iso = arg(9, stack, false);
  bool AbsError = arg(10, stack, true);
  Real8 CutOff = arg(11, stack, 1.0e-6);
  verbosity = arg(12, stack, (long)verbosity);
  bool inq = arg(13, stack, false);    // inquire: graphic of bamg, not available (no DRAWING in the kernel)
  bool SplitEdgeWith2Boundary = arg(14, stack, true);
  double maxsubdiv = Max(Min(arg(15, stack, 10.0), 10.0), 0.1);
  double anisomax = Max((double)arg(16, stack, 1.0e6), 1.0);
  bool rescaling = arg(17, stack, true);
  bool KeepBackVertices = arg(18, stack, true);
  int givenmetric = arg(19, stack, false);
  double powerM = arg(20, stack, 1.0);
  double cutoffradian = arg(21, stack, -1.0) * bamg::Pi / 180.;
  bool split = arg(22, stack, false);
  bool nomeshgeneration = arg(23, stack, false);
  long lwarning = 0;

  long *pwarning = arg(27, stack, &lwarning);
  long &warning = *pwarning;    //  get warning message ...
  inq = false;

  //  list of label of required edges , for no adaptation on this part of the boundary.
  KN< long > reqedges0;
  KN< long > reqedges(nargs[26] ? GetAny< KN_< long > >((*nargs[26])(stack)) : (KN_< long >)reqedges0);

  if (reqedges.N( ) && verbosity) cout << " reqedges labels " << reqedges << endl;
  KN< double > *mm11 = 0, *mm12 = 0, *mm22 = 0;

  const Mesh2 *Thh = GetAny< pmesh2 >((*getmesh)(stack));
  ffassert(Thh);
  Triangles *oTh = 0;
  if (nbcperiodic) {
    KN< int > ndfv(Thh->nv), ndfe(Thh->nbe);
    for (int i = 0; i < ndfv.N( ); ++i) ndfv[i] = i;
    int nbdfv = 0, nbdfe = 0;
    BuildPeriodic2(nbcperiodic, periodic, *Thh, stack, nbdfv, ndfv, nbdfe, ndfe);
    oTh = mesh2tobamg(*Thh, cutoffradian, reqedges, reqedges.N( ), true, nbdfe, ndfv, ndfe);
  } else
    oTh = mesh2tobamg(*Thh, cutoffradian, reqedges, reqedges.N( ));
  Triangles &Th(*oTh);
  bool mtx = em11 && em22 && em12;
  if (mtx) {
    mm11 = GetAny< KN< double > * >((*em11)(stack));
    mm22 = GetAny< KN< double > * >((*em22)(stack));
    mm12 = GetAny< KN< double > * >((*em12)(stack));
    if (mm11->N( ) != Th.nbv || mm22->N( ) != Th.nbv || mm12->N( ) != Th.nbv)
      ExecError("The size of3  metrics array must be equal to nb of vertex");
  }

  KN< double > &m11 = *mm11;
  KN< double > &m12 = *mm12;
  KN< double > &m22 = *mm22;

  Real8 hmax = 0.3 * Th.MaximalHmax( );    // final largest edge
  Real8 hmin = Th.MinimalHmin( );          // final smallest edge

  Real8 coef = 1;    // a priori don't touch
  hmin = Max(hmin, arg(0, stack, hmin));
  hmax = Min(hmax, arg(1, stack, hmax));

  if (iso) anisomax = 1;
  if (verbosity > 2) {
    cout << endl << endl;
    cout << " \t\t ## adapt : nbsol= " << nbsol << ", nbsx = " << nbsx << ", err = " << err;
    cout << ", hmin = " << hmin << ", hmax = " << hmax << endl;
    cout << " \t\t    ratio  = " << raison << ", nbsmooth = " << nbsmooth;
    cout << ", omega = " << omega << ", coef = " << coef << ", iso = " << iso << endl;
    cout << " \t\t    AbsError =" << AbsError << ", CutOff = " << CutOff << ", nbjacobi = " << nbjacobi << endl;
    cout << " \t\t    maxsubdiv = " << maxsubdiv << " splitpbedge = " << SplitEdgeWith2Boundary << endl;
    cout << " \t\t    anisomax = " << anisomax << ", rescaling = " << rescaling << ", power = " << powerM
         << ", KeepBackvertices = " << KeepBackVertices << " IsMetric = " << givenmetric << endl
         << endl;
  }

  Th.ReMakeTriangleContainingTheVertex( );
  MeshPoint *mp(Fem2D::MeshPointStack(stack));

  Int4 i, iv;
  int ksol = 0;
  for (i = 0; i < nbsol; i++) ksol += typesol[i] + 1;

  double *lessol = new double[Th.nbv * ksol];
  double *ss = lessol;
  // the values of the functions at the vertices (the triangles are not renumbered in the bamg mesh)
  for (iv = 0; iv < Th.nbv; iv++) Th[iv].color = 1;    // color
  for (Int4 it = 0; it < Thh->nt; it++)
    for (Int4 jt = 0; jt < 3; jt++) {
      bamg::Vertex &v = Th(it)[jt];
      if (v.color) {
        v.color = 0;    // uncolor
        mp->setP(Thh, it, jt);

        ss = lessol + ksol * Th.Number(v);
        for (int j = 0; j < ksol; j++) *ss++ = GetAny< double >((*sol[j])(stack));
      }
    }
  mp->unset( );
  // computation of the metric ---
  Metric Mhmax(hmax);

  for (iv = 0; iv < Th.nbv; iv++) Th[iv].m = Mhmax;
  if (mtx)
    for (iv = 0; iv < Th.nbv; iv++) Th[iv].m.IntersectWith(MetricAnIso(m11[iv], m12[iv], m22[iv]));
  if (givenmetric) {
    if (ksol == 1) {
      for (Int4 iv = 0, k = 0; iv < Th.nbv; iv++) Th[iv].m.IntersectWith(Metric(lessol[k++]));
    } else if (ksol == 3) {
      for (Int4 iv = 0, k = 0; iv < Th.nbv; iv++, k += 3) {
        Metric MM(lessol[k], lessol[k + 1], lessol[k + 2]);
        MatVVP2x2 vp(MM);
        vp.Abs( );
        Th[iv].m.IntersectWith(vp);
      }
    } else
      lgerror("Adapt mesh: ksol is wrong, IsMetric  and ksol != 1 or 3");
  } else
    Th.IntersectConsMetric(lessol, nbsol, typesol, hmin, hmax, sqrt(err) * coef, anisomax,
                           AbsError ? 0.0 : CutOff, nbjacobi, rescaling, powerM, 0);
  delete[] lessol;
  Th.IntersectGeomMetric(errg, iso);
  Th.SmoothMetric(raison);
  Th.MaxSubDivision(maxsubdiv);
  Th.BoundAnisotropy(anisomax);
  // end of metric's computation
  if (mtx)
    for (iv = 0; iv < Th.nbv; iv++) {
      m11[iv] = Th[iv].m.a11;
      m22[iv] = Th[iv].m.a22;
      m12[iv] = Th[iv].m.a21;
    }

  Triangles *nTh = 0;

  if (!nomeshgeneration) {
    {
      // the maximal number of vertices from the metric (no nbvx), as in the kernel adaptmesh
      double areaM = 0., lenM = 0.;
      for (Int4 it = 0; it < Th.nbt; it++)
        if (Th.triangles[it].link) {
          bamg::Triangle &K = Th.triangles[it];
          double s = 0.;
          for (int i = 0; i < 3; i++) s += sqrt(Max(K[i].m.det( ), 0.));
          areaM += Abs(Area2((bamg::R2)K[0], (bamg::R2)K[1], (bamg::R2)K[2])) * 0.5 * s / 3.;
        }
      for (Int4 ie = 0; ie < Th.nbe; ie++) {
        bamg::Edge &e = Th.edges[ie];
        bamg::R2 AB = e[1].r - e[0].r;
        lenM += 0.5 * (e[0].m(AB) + e[1].m(AB));
      }
      double nvM = 0.5 * areaM * 4. / sqrt(3.) + lenM;
      nbsx = Max(1000L, (long)(1.5 * nvM) + (long)Th.nbv + 1000L);
      if (verbosity > 2)
        cout << "  -- adaptmesh: the metric asks about " << (long)nvM << " vertices, nbvx = " << nbsx << endl;
    }
    for (int iter = 0;; iter++) {
      try {
        nTh = new Triangles(nbsx, Th, KeepBackVertices);    // Adaption is here
      } catch (ErrorMesh &e) {
        if (iter >= 4) throw;
        nTh = 0;
      }
      if (nTh && nTh->nbv < 0.95 * nbsx) break;
      if (iter >= 4) break;
      if (verbosity > 1) cout << "  -- adaptmesh: more than " << nbsx << " vertices, again with " << 2 * nbsx << endl;
      delete nTh;
      nTh = 0;
      nbsx *= 2;
    }
    if (split) nTh->SplitElement(1);

    if (SplitEdgeWith2Boundary) nTh->SplitInternalEdgeWithBorderVertices( );
    if (verbosity > 3) nTh->ShowHistogram( );
    if (nbsmooth) nTh->SmoothingVertex(nbsmooth, omega);
    if (verbosity > 2 && nbsmooth) nTh->ShowHistogram( );
    if (verbosity > 0) nTh->ShowRegulaty( );

    Metric M(hmax);
    for (iv = 0; iv < Th.nbv; iv++) Th[iv].m = M;
    warning = nTh->warning;

    const Mesh2 *g = bamg2mesh2(nTh, true);

    delete nTh;
    delete oTh;
    Add2StackOfPtr2FreeRC(stack, g);

    return SetAny< pmesh2 >(g);
  } else {
    if (verbosity > 1) {
      cout << " regularty Old mesh / New metrix ";
      oTh->ShowRegulaty( );
    }
    delete oTh;
    return SetAny< pmesh2 >(Thh);
  }
}

// =====================================================================================================
//  Block 4: interpolate(Vh2, Wh2, ...): interpolation matrix between two fespaces, on mesh2 / mesh2,
//  mesh2 / mesh, mesh / mesh2, and interpolate(Vh2, xx, yy)
//  (kernel: src/fflib/lgmat.cpp: instances of MatrixInterpolation<pfes2d,...> and of
//   buildInterpolationMatrixT; the three builders below are one template on the two sides)
// =====================================================================================================
typedef double R;

// the two interfaces of the finite element spaces (old 2D FESpace and GFESpace<Mesh2>) for the builder
namespace {
  // row side: the interpolation operator of the element K of Uh:  dof_i = sum coef * f_comp(P_p)
  struct RowSideOld {
    typedef FESpace FESpaceT;
    typedef Fem2D::FElement FElementT;
    const FESpace &Uh;
    FElementT Uh0;
    FElementT::aIPJ ipjU;
    FElementT::aR2 PtHatU;
    KN< R > AipjU;
    int np, ncoef;
    RowSideOld(const FESpace &U) : Uh(U), Uh0(U[0]), ipjU(Uh0.Pi_h_ipj( )), PtHatU(Uh0.Pi_h_R2( )), AipjU(ipjU.N( )),
                                   np(PtHatU.N( )), ncoef(ipjU.N( )) {}
    void set(const FElementT &KU) { KU.Pi_h(AipjU); }
    R2 P(int p) const { return PtHatU[p]; }
    int dofe(int i) const { return ipjU[i].i; }
    int comp(int i) const { return ipjU[i].j; }
    int p(int i) const { return ipjU[i].p; }
    R coef(int i) const { return AipjU[i]; }
  };
  struct RowSideNew {
    typedef FESpace2 FESpaceT;
    typedef FElement2 FElementT;
    InterpolationMatrix< R2 > ipmat;
    int np, ncoef;
    RowSideNew(const FESpace2 &U) : ipmat(U), np(ipmat.np), ncoef(ipmat.ncoef) {}
    void set(const FElementT &KU) { ipmat.set(KU); }
    R2 P(int p) const { return ipmat.P[p]; }
    int dofe(int i) const { return ipmat.dofe[i]; }
    int comp(int i) const { return ipmat.comp[i]; }
    int p(int i) const { return ipmat.p[i]; }
    R coef(int i) const { return ipmat.coef[i]; }
  };
  // column side: the basis functions of the element of Vh
  inline void BasisFunctions(const FESpace &Vh, int op, int it, const R2 &PHat, KNMK_< R > &fb) {
    bool whatd[last_operatortype];
    for (int i = 0; i < last_operatortype; i++) whatd[i] = false;
    whatd[op] = true;
    Vh[0].tfe->FB(whatd, Vh.Th, Vh.Th[it], PHat, fb);
  }
  inline void BasisFunctions(const FESpace2 &Vh, int op, int it, const R2 &PHat, KNMK_< R > &fb) {
    What_d whatd = 1 << op;
    Vh[0].tfe->FB(whatd, Vh.Th, Vh.Th[it], PHat, fb);
  }
  template< class FESpaceT >
  struct RowSide {};
  template<>
  struct RowSide< FESpace > {
    typedef RowSideOld type;
  };
  template<>
  struct RowSide< FESpace2 > {
    typedef RowSideNew type;
  };
}    // namespace

// same algorithm as buildInterpolationMatrix (old 2D, src/fflib/lgmat.cpp); op = 0: value, 1: dx, 2: dy
// (3: dxx as in the old 2D code, no renumbering to dz)
template< class FESpaceT1, class FESpaceT2 >
MatriceMorse< R > *buildInterpolationMatrix2d(const FESpaceT1 &Uh, const FESpaceT2 &Vh, void *data) {
  typedef typename FESpaceT1::Mesh MeshU;
  typedef typename FESpaceT2::Mesh MeshV;
  typedef typename FESpaceT1::FElement FElementU;
  typedef typename FESpaceT2::FElement FElementV;
  typedef typename MeshU::Element ElementU;
  typedef typename MeshV::Element ElementV;
  typedef typename RowSide< FESpaceT1 >::type Rows;

  MatriceMorse< R > *m = 0;
  int op = op_id;    //  value of the function
  bool transpose = false;
  bool inside = false;
  int *iU2V = 0;
  if (data) {
    int *idata = static_cast< int * >(data);
    transpose = idata[0];
    op = idata[1];
    inside = idata[2];
    iU2V = idata + 4;
    ffassert(op >= 0 && op < 4);
  }
  if (verbosity > 2) {
    cout << "  -- buildInterpolationMatrix   transpose =" << transpose << endl
         << "              value, dx , dy          op = " << op << endl
         << "                            just  inside = " << inside << endl;
  }
  using namespace Fem2D;
  int n = Uh.NbOfDF;
  int mm = Vh.NbOfDF;
  if (transpose) Exchange(n, mm);
  m = new MatriceMorse< R >(n, mm, 0, 0);
  const MeshU &ThU = Uh.Th;    // line
  const MeshV &ThV = Vh.Th;    // column
  bool samemesh = (void *)&Uh.Th == (void *)&Vh.Th;    // same Mesh (false for two different types)

  FElementV Vh0 = Vh[0];
  Rows rows(Uh);

  int nbdfVK = Vh0.NbDoF( );
  int NVh = Vh0.N;

  int nbp = rows.np;
  KN< R2 > PV(nbp);        //  the PtHat in ThV mesh
  KN< int > itV(nbp);      // the Triangle number
  KN< bool > intV(nbp);    // outside or not

  const R eps = 1.0e-10;
  const int sfb1 = Vh0.N * last_operatortype * Vh0.NbDoF( );
  KN< R > kv(sfb1 * nbp);
  R *v = kv;

  KN< bool > fait(Uh.NbOfDF);
  fait = false;
  R2 Gh(1. / 3, 1. / 3);
  for (int it = 0; it < ThU.nt; it++) {
    const ElementU &TU(ThU[it]);
    FElementU KU(Uh[it]);
    rows.set(KU);
    if (samemesh) {
      for (int i = 0; i < nbp; i++) PV[i] = rows.P(i);
      itV = it;
      intV = false;
    } else {
      const ElementV *ts = 0, *ts0 = 0;
      bool outside;
      R2 G;
      ts0 = ThV.Find(TU(Gh), G, outside, ts0);    // the barycenter: a good start if the meshes are nested
      if (outside) ts0 = 0;                       // not found
      for (int i = 0; i < nbp; i++) {
        ts = ThV.Find(TU(rows.P(i)), PV[i], outside, ts0);
        if (!outside && ts0 == 0) ts0 = ts;
        itV[i] = ThV(ts);
        intV[i] = outside && inside;    //  outside and inside flag
      }
    }

    for (int p = 0; p < nbp; p++) {
      KNMK_< R > fb(v + p * sfb1, nbdfVK, NVh, last_operatortype);    // the basis functions of Vh
      BasisFunctions(Vh, op, itV[p], PV[p], fb);
    }

    for (int i = 0; i < rows.ncoef; i++) {
      int dfu = KU(rows.dofe(i));    // the global number of the dof
      if (fait[dfu]) continue;
      int jU = rows.comp(i);    // the component in U
      int p = rows.p(i);        //  the point
      if (intV[p]) continue;    //  outside and inside flag => next
      R aipj = rows.coef(i);
      FElementV KV(Vh[itV[p]]);
      int jV = jU;
      if (iU2V) jV = iU2V[jU];

      if (jV >= 0 && jV < NVh) {
        KNMK_< R > fb(v + p * sfb1, nbdfVK, NVh, last_operatortype);
        KN_< R > fbj(fb('.', jV, op));

        for (int idfv = 0; idfv < nbdfVK; idfv++)
          if (Abs(fbj[idfv]) > eps) {
            int dfv = KV(idfv);
            int ii = dfu, jj = dfv;
            if (transpose) Exchange(ii, jj);
            R c = fbj[idfv] * aipj;
            if (Abs(c) > eps) (*m)(ii, jj) += c;
          }
      }
    }

    for (int df = 0; df < KU.NbDoF( ); df++) fait[KU(df)] = true;
  }
  return m;
}

// interpolate(Vh2, xx, yy): same as buildInterpolationMatrix1 (old 2D, src/fflib/lgmat.cpp)
MatriceMorse< R > *buildInterpolationMatrix2d1(const FESpace2 &Uh, const KN_< double > &xx, const KN_< double > &yy,
                                               int *data) {
  int op = op_id;    //  value of the function
  int icomp = 0;
  bool transpose = false;
  bool inside = false;
  if (data) {
    transpose = data[0];
    op = data[1];
    inside = data[2];
    icomp = data[3];
    ffassert(op >= 0 && op < 4);
  }
  using namespace Fem2D;
  int n = Uh.NbOfDF;
  int mm = xx.N( );
  int nbxx = mm;
  if (transpose) Exchange(n, mm);
  const Mesh2 &ThU = Uh.Th;
  FElement2 Uh0 = Uh[0];
  int nbdfUK = Uh0.NbDoF( );
  int NUh = Uh0.N;
  ffassert(icomp < NUh && icomp >= 0);

  const int sfb1 = Uh0.N * last_operatortype * Uh0.NbDoF( );
  KN< R > kv(sfb1);
  R *v = kv;
  const R eps = 1.0e-10;
  R2 Phat;
  bool outside;
  MatriceMorse< R > *m = new MatriceMorse< R >(n, mm, 0, 0);
  for (int ii = 0; ii < nbxx; ii++) {
    const Fem2D::Triangle2 *ts = ThU.Find(R2(xx[ii], yy[ii]), Phat, outside);
    if (outside && inside) continue;
    int it = ThU(ts);
    FElement2 KU(Uh[it]);
    KNMK_< R > fb(v, nbdfUK, NUh, last_operatortype);
    BasisFunctions(Uh, op, it, Phat, fb);
    KN_< R > Fwi(fb('.', icomp, op));
    for (int idfu = 0; idfu < nbdfUK; idfu++) {
      int j = ii;
      int i = KU(idfu);
      if (transpose) Exchange(i, j);
      R c = Fwi(idfu);
      if (Abs(c) > eps) (*m)(i, j) += c;
    }
  }
  return m;
}

// the language operator interpolate(Uh, Vh, t=, op=, inside=, composante=, U2Vc=) (as MatrixInterpolation
// of src/fflib/lgmat.cpp, which is local to that file)
template< class pfes1, class pfes2 >
class MatrixInterpolation2d : public OneOperator {
 public:
  class Op : public E_F0info {
   public:
    Expression a, b, c;
    static const int n_name_param = 5;
    static basicAC_F0::name_and_type name_param[];
    Expression nargs[n_name_param];
    bool arg(int i, Stack stack, bool a) const { return nargs[i] ? GetAny< bool >((*nargs[i])(stack)) : a; }
    long arg(int i, Stack stack, long a) const { return nargs[i] ? GetAny< long >((*nargs[i])(stack)) : a; }
    KN_< long > arg(int i, Stack stack, KN_< long > a) const {
      return nargs[i] ? GetAny< KN_< long > >((*nargs[i])(stack)) : a;
    }
    Op(const basicAC_F0 &args, Expression aa, Expression bb, Expression cc = 0) : a(aa), b(bb), c(cc) {
      args.SetNameParam(n_name_param, name_param, nargs);
    }
  };
  // interpolate(Uh,Vh)
  MatrixInterpolation2d( )
    : OneOperator(atype< const typename MatrixInterpolation2d< pfes1, pfes2 >::Op * >( ), atype< pfes1 * >( ),
                  atype< pfes2 * >( )) {}
  // interpolate(Uh,xx,yy)
  MatrixInterpolation2d(int)
    : OneOperator(atype< const typename MatrixInterpolation2d< pfes1, pfes2 >::Op * >( ), atype< pfes1 * >( ),
                  atype< KN_< double > >( ), atype< KN_< double > >( )) {}

  E_F0 *code(const basicAC_F0 &args) const {
    if (args.size( ) == 2)
      return new Op(args, t[0]->CastTo(args[0]), t[1]->CastTo(args[1]));
    else if (args.size( ) == 3)
      return new Op(args, t[0]->CastTo(args[0]), t[1]->CastTo(args[1]), t[2]->CastTo(args[2]));
    CompileError("Bug in MatrixInterpolation2d: number of arguments != 2 or 3");
    return 0;
  }
};

template< class pfes1, class pfes2 >
basicAC_F0::name_and_type MatrixInterpolation2d< pfes1, pfes2 >::Op::name_param[] = {
  {"t", &typeid(bool)}, {"op", &typeid(long)}, {"inside", &typeid(bool)}, {"composante", &typeid(long)},
  {"U2Vc", &typeid(KN_< long >)}};

namespace {
  inline const KN_< double > *noPoints( ) { return 0; }
  // interpolate(Uh, xx, yy) only exists for Uh on a mesh2 in this file
  template< class FESpaceT1 >
  MatriceMorse< R > *PointMatrix(const FESpaceT1 &, const KN_< double > &, const KN_< double > &, int *) {
    ffassert(0);
    return 0;
  }
  inline MatriceMorse< R > *PointMatrix(const FESpace2 &Uh, const KN_< double > &xx, const KN_< double > &yy, int *data) {
    return buildInterpolationMatrix2d1(Uh, xx, yy, data);
  }
}    // namespace

// A = interpolate(...) and matrix A = interpolate(...)  (as SetMatrixInterpolation1 of src/fflib/lgmat.cpp)
template< class pfesT1, class FESpaceT1, class pfesT2, class FESpaceT2, int init >
AnyType SetMatrixInterpolation2d(Stack stack, Expression emat, Expression einter) {
  using namespace Fem2D;
  typedef typename MatrixInterpolation2d< pfesT1, pfesT2 >::Op Op;
  Matrice_Creuse< R > *sparse_mat = GetAny< Matrice_Creuse< R > * >((*emat)(stack));
  const Op *mi(dynamic_cast< const Op * >(einter));
  ffassert(mi);
  pfesT1 *pUh = GetAny< pfesT1 * >((*mi->a)(stack));
  FESpaceT1 *Uh = **pUh;
  int NUh = Uh ? Uh->N : 0;
  KN< int > data(4 + NUh);
  data[0] = mi->arg(0, stack, false);          // transpose
  data[1] = mi->arg(1, stack, (long)op_id);    // operator
  data[2] = mi->arg(2, stack, false);          // inside
  data[3] = mi->arg(3, stack, 0L);             // component
  KN< long > U2Vc;
  U2Vc = mi->arg(4, stack, U2Vc);
  if (mi->c == 0) {
    pfesT2 *pVh = GetAny< pfesT2 * >((*mi->b)(stack));
    FESpaceT2 *Vh = **pVh;
    if (Vh && Uh) {
      int NVh = Vh->N;
      for (int i = 0; i < NUh; ++i) data[4 + i] = i;
      for (int i = 0; i < min(NUh, (int)U2Vc.size( )); ++i) data[4 + i] = U2Vc[i];
      if (verbosity > 3)
        for (int i = 0; i < NUh; ++i)
          cout << "The Uh componante " << i << " -> " << data[4 + i] << "  Componante of Vh  " << endl;
      for (int i = 0; i < NUh; ++i)
        if (data[4 + i] >= NVh) {
          cout << "The Uh componante " << i << " -> " << data[4 + i] << " >= " << NVh
               << " number of Vh Componante " << endl;
          ExecError("Interpolation incompability between componante ");
        }
      if (!init) sparse_mat->init( );
      sparse_mat->typemat = 0;    //  non square matrix (morse)
      sparse_mat->A.master(buildInterpolationMatrix2d< FESpaceT1, FESpaceT2 >(*Uh, *Vh, (int *)data));
    } else {
      int n = Uh ? Uh->NbOfDF : 0;
      int m = Vh ? Vh->NbOfDF : 0;
      HashMatrix< int, R > *phm = new HashMatrix< int, R >(n, m, 0, 0);
      MatriceCreuse< R > *pmc(phm);
      if (!init) sparse_mat->init( );
      sparse_mat->typemat = 0;
      sparse_mat->A.master(pmc);
    }
  } else {
    KN_< double > xx = GetAny< KN_< double > >((*mi->b)(stack));
    KN_< double > yy = GetAny< KN_< double > >((*mi->c)(stack));
    ffassert(xx.N( ) == yy.N( ));
    ffassert(Uh);
    if (!init) sparse_mat->init( );
    sparse_mat->typemat = 0;
    sparse_mat->A.master(PointMatrix(*Uh, xx, yy, (int *)data));
  }
  return sparse_mat;
}

template< class pfesT1, class FESpaceT1, class pfesT2, class FESpaceT2 >
void AddInterpolate2d(bool points) {
  typedef MatrixInterpolation2d< pfesT1, pfesT2 > MI;
  typedef const typename MI::Op *POp;
  Dcl_Type< POp >( );
  Global.Add("interpolate", "(", new MI);
  if (points) Global.Add("interpolate", "(", new MI(1));
  TheOperators->Add("<-", new OneOperator2_< Matrice_Creuse< R > *, Matrice_Creuse< R > *, POp, E_F_StackF0F0 >(
                            SetMatrixInterpolation2d< pfesT1, FESpaceT1, pfesT2, FESpaceT2, 0 >));    // "<-": init = 0 (the flags were exchanged: leak on re-assignment)
  TheOperators->Add("=", new OneOperator2_< Matrice_Creuse< R > *, Matrice_Creuse< R > *, POp, E_F_StackF0F0 >(
                           SetMatrixInterpolation2d< pfesT1, FESpaceT1, pfesT2, FESpaceT2, 1 >));    // "=": init = 1, as in lgmat.cpp
}

// =====================================================================================================
static void Load_Init( ) {
  if (verbosity > 1 && mpirank == 0) cout << " load: Mesh2_tools_bamg (adaptmesh, interpolate on mesh2)" << endl;
  Global.Add("adaptmesh", "(", new OneOperatorCode< Adaptation2d >);
  AddInterpolate2d< pfes2d, FESpace2, pfes2d, FESpace2 >(true);
  AddInterpolate2d< pfes2d, FESpace2, pfes, FESpace >(false);
  AddInterpolate2d< pfes, FESpace, pfes2d, FESpace2 >(false);
}

// called by the kernel initialisation (lgfem.cpp)
void init_lgmesh2bamg( ) { Load_Init( ); }
