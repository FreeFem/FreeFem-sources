// ORIG-DATE:     Dec 2007
// -*- Mode : c++ -*-
//
// SUMMARY  :  Model  mesh 2d
// USAGE    : LGPL
// ORG      : LJLL Universite Pierre et Marie Curi, Paris,  FRANCE
// AUTHOR   : Frederic Hecht
// E-MAIL   : frederic.hecht@ann.jussieu.fr
//

/*

 This file is part of Freefem++

 Freefem++ is free software; you can redistribute it and/or modify
 it under the terms of the GNU Lesser General Public License as published by
 the Free Software Foundation; either version 2.1 of the License, or
 (at your option) any later version.

 Freefem++  is distributed in the hope that it will be useful,
 but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 GNU Lesser General Public License for more details.

 You should have received a copy of the GNU Lesser General Public License
 along with Freefem++; if not, write to the Free Software
 Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA

 Thank to the ARN ()  FF2A3 grant
 ref:ANR-07-CIS7-002-01
 */

#include <fstream>
#include <iostream>
#include <cfloat>
#include <map>
#include <vector>
#include <utility>
#include <algorithm>
#include "ufunction.hpp"
#include "error.hpp"
#include "RNM.hpp"
#include "libmeshb7.h"


#include "Mesh2dn.hpp"
//  for plotStream (a change)
#include "Mesh3dn.hpp"
#include "MeshSn.hpp"
#include "MeshLn.hpp"
#include "rgraph.hpp"
#include "fem.hpp"
#include "PlotStream.hpp"

extern long npichon2d;    // number of brute force searches (Mesh2::Find)

namespace Fem2D {

//  static const int  nvfaceTet[4][3]  = {{3,2,1}, {0,2,3},{ 3,1,0},{ 0,1,2}}    ;;
//  static const int  nvedgeTet[6][2] = { {0,1},{0,2},{0,3},{1,2},{1,3},{2,3} };;

  static const int  nvfaceTria[1][3]  = { {0,1,2} };
  static const int  nvedgeTria[3][2] = { {1,2},{2,0},{0,1}}; //  tourne de le sens trigo  donc Normal ext   vect(1,0) ^ perp

  //static const int   nvfaceSeg[1][3]  = {{-1,-1,1}};
  static const int  nvedgeSeg[1][2] = { {0,1} };

  static const int  nvadjSeg[2][1] = { {0},{1} };


  template<> const int (* const GenericElement<DataSeg2>::nvface)[3] = 0 ;
  template<> const int (* const GenericElement<DataSeg2>::nvedge)[2] = nvedgeSeg; //nvedgeTria ;
  template<> const int (* const GenericElement<DataSeg2>::nvadj)[1] = nvadjSeg ;


  template<> const int (* const GenericElement<DataTriangle2>::nvface)[3] = nvfaceTria ;
  template<>  const int (* const GenericElement<DataTriangle2>::nvedge)[2] = nvedgeTria ;
  template<>  const int (* const GenericElement<DataTriangle2>::nvadj)[2] = nvedgeTria ;
  template<> const int  GenericElement<DataTriangle2>::nitemdim[4] = {3,3,1,0 }  ;


  static const int onWhatIsEdge2d[3][7] = {  {0,1,3, 2,0,0, 0}, // edge 0
					   {3,0,1, 0,2,0, 0},
					   {1,3,0, 0,0,2, 0}};

  template<>
  const int (* const GenericElement<DataTriangle2>::onWhatBorder)[7] = onWhatIsEdge2d ;

  template<> int   GenericMesh<Triangle2,BoundaryEdge2,Vertex2>::kfind=0;
  template<> int   GenericMesh<Triangle2,BoundaryEdge2,Vertex2>::kthrough=0;


Mesh2::Mesh2(const char * filename)
{ // read the mesh

  int nt,nv,nbe;
  int ok=load(filename);
  if(ok)
    {
      ifstream f(filename);
      if(!f) {cerr << "Mesh2::Mesh2 Erreur opening " << filename<<endl;exit(1);}
      if(verbosity)
      cout << " Read On file \"" <<filename<<"\""<<  endl;
      f >> nv >> nt >> nbe ;
      this->set(nv,nt,nbe);
      if(verbosity)
      cout << "  -- Nb of Vertex " << nv << " " << " Nb of Triangles " << nt
	   << " , Nb of border edges " << nbe <<  endl;
      assert(f.good() && nt && nv) ;
      for (int i=0;i<nv;i++)
	{
	  f >> this->vertices[i];
	  assert(f.good());
	}
      mes=0;
      for (int i=0;i<nt;i++)
	{
	  this->t(i).Read1(f,this->vertices,nv);
	  mes += t(i).mesure();
	}
      mesb=0.;
      for (int i=0;i<nbe;i++)
	{
	  this->be(i).Read1(f,this->vertices,nv);
	  mesb += be(i).mesure();
	}
    }
  BuildBound();
  BuildAdj();
  Buildbnormalv();
  BuildjElementConteningVertex();

  if(verbosity)
  cout << "   - mesh mesure = " << mes << " border mesure: " << mesb << endl;
}

int Mesh2::load(const string & filename)
{

  int bin;
  int ver;
  int64_t inm;
  int dim;
  int lf=filename.size()+20;
  KN<char>  fileb(lf),filef(lf);
  char * pfile;
  strcpy(filef,filename.c_str());
  strcpy(fileb,filef);
  strcat(filef,".mesh");
  strcat(fileb,".meshb");
  if( (inm=GmfOpenMesh(pfile=fileb, GmfRead,&ver,&dim)) )
    bin=true;
  else if( (inm=GmfOpenMesh(pfile=filef, GmfRead,&ver,&dim)) )
    bin=false;
  else
    { cerr << " Erreur ouverture file " << (char *) fileb << " " << (char *) filef << endl;
      return   1;
    }
  int nv,nt,neb;
  nv = GmfStatKwd(inm,GmfVertices);
  nt = GmfStatKwd(inm,GmfTriangles);
  neb=GmfStatKwd(inm,GmfEdges);
  this->set(nv,nt,neb);

  if(verbosity)
  cout << pfile <<": ver " << ver << ", d "<< dim  << ", nt " << nt << ", nv " << nv << " nbe:  = " << nbe << endl;
  if(dim  != Rd::d) {
    cerr << "Err dim == " << dim << " != " << Rd::d << endl;
    return 2; }
  if( nv<=0 && nt <=0 ) {
    cerr << " missing data "<< endl;
    return 3;
  }
  int iv[4],lab;
  float cr[3]={0,0,0};
  // read vertices
  GmfGotoKwd(inm,GmfVertices);
  int mxlab=0;
  int mnlab=0;
  for(int i=0;i<nv;++i)
    {
      if(ver<2) {
	GmfGetLin(inm,GmfVertices,&cr[0],&cr[1],&lab);
	vertices[i].x=cr[0];
	vertices[i].y=cr[1];
    }
      else
	GmfGetLin(inm,GmfVertices,&vertices[i].x,&vertices[i].y,&lab);
      vertices[i].lab=lab;

      mxlab= max(mxlab,lab);
      mnlab= min(mnlab,lab);
    }


  //    /* read mesh triangles */
    {
      mes=0;
      GmfGotoKwd(inm,GmfTriangles);
      for(int i=0;i<nt;++i)
	{
	  GmfGetLin(inm,GmfTriangles,&iv[0],&iv[1],&iv[2],&lab);
	  for (int j=0;j<3;++j)
	    iv[j]--;
	  this->elements[i].set(this->vertices,iv,lab);
	  mes += this->elements[i].mesure();
	}

    }


  /* read mesh segement */
  mesb=0;
  GmfGotoKwd(inm,GmfEdges);
  for(int i=0;i<nbe;++i)
    {
      GmfGetLin(inm,GmfEdges,&iv[0],&iv[1],&lab);
      assert( iv[0]>0 && iv[0]<=nv && iv[1]>0 && iv[1]<=nv);
      for (int j=0;j<2;j++) iv[j]--;
      this->borderelements[i].set(vertices,iv,lab);
      mesb += this->borderelements[i].mesure();
    }

  GmfCloseMesh(inm);
    if(verbosity>1)  cout << "   mesure :  "<< mes << " border mesure : " << mesb<< endl;
  return(0); // OK

}

int Mesh2::Save(const string & filename)
{
    int ver = GmfDouble;
    int64_t outm;
  if ( !(outm = GmfOpenMesh(filename.c_str(),GmfWrite,ver,2)) ) {
    cerr <<"  -- Mesh2::Save  UNABLE TO OPEN  :"<< filename << endl;
    return(1);
  }
  double fx,fy;
  GmfSetKwd(outm,GmfVertices,this->nv);
  for (int k=0; k<nv; k++) {
    const  Vertex & P = this->vertices[k];
    GmfSetLin(outm,GmfVertices,fx=P.x,fy=P.y,P.lab);
  }

  GmfSetKwd(outm,GmfTriangles,nt);
  for (int k=0; k<nt; k++) {
    const Element & K(this->elements[k]);
    int i0=this->operator()(K[0])+1;
    int i1=this->operator()(K[1])+1;
    int i2=this->operator()(K[2])+1;
    int lab=K.lab;
    GmfSetLin(outm,GmfTriangles,i0,i1,i2,lab);
  }

  GmfSetKwd(outm,GmfEdges,nbe);
  for (int k=0; k<nbe; k++) {
    const BorderElement & K(this->borderelements[k]);
    int i0=this->operator()(K[0])+1;
    int i1=this->operator()(K[1])+1;
    int lab=K.lab;
    GmfSetLin(outm,GmfEdges,i0,i1,lab);
  }

  GmfCloseMesh(outm);
  return (0);

}

const     string Gsbegin="Mesh2::GSave v0",Gsend="end";

template<class Mesh>
void GSave2(FILE * ff,const Mesh & Th)
    {
	PlotStream f(ff);

	f <<  Gsbegin ;
	int nbe=Th.nbBrdElmts();
	f << Th.nv << Th.nt << nbe;
	for (int k=0; k<Th.nv; k++) {
	    const  typename Mesh::Vertex & P = Th(k);
	    f << P.x <<P.y  << P.lab ;
	}

	    for (int k=0; k<Th.nt; k++) {
		const typename Mesh::Element & K(Th[k]);
		int i0=Th(K[0]);
		int i1=Th(K[1]);
		int i2=Th(K[2]);

		int lab=K.lab;
		f << i0 << i1 << i2  << lab;
	    }



	for (int k=0; k<nbe; k++) {
	    const typename Mesh::BorderElement & K(Th.be(k));
	    int i0=Th(K[0]);
	    int i1=Th(K[1]);
	    int lab=K.lab;
	    f << i0 << i1  << lab;
	}
	f << Gsend;
    }

 template   void GSave2<Mesh2>(FILE * ff,const Mesh2 & Th) ;    // used by PlotStream << Mesh2 (Mesh2::GSave)


    Mesh2::Mesh2(FILE *f)
    {

	GRead(f);
	assert( (nt >= 0 || nbe>=0)  && nv>0) ;
	BuildBound();
	if(verbosity>1)
	    cout << "  -- End of read: mesure = " << mes << " border mesure " << mesb << endl;

	if(nt > 0){
	    BuildAdj();
	    Buildbnormalv();
	    BuildjElementConteningVertex();
	}

	if(verbosity>1)
	    cout << "  -- Mesh2  (File *), d "<< 2  << ", n Tet " << nt << ", n Vtx "
	    << nv << " n Bord " << nbe << endl;

    }

    void Mesh2::GRead(FILE * ff)
    {
	PlotStream f(ff);
	string s;
	f >> s;
	ffassert( s== Gsbegin);
	f >> nv >> nt >> nbe;
	if(verbosity>1)
	    cout << " GRead : nv " << nv << " " << nt << " " << nbe << endl;
	this->vertices = new Vertex[nv];
	this->elements = new Element [nt];
	this->borderelements = new BorderElement[nbe];
	for (int k=0; k<nv; k++) {
	    Vertex & P = this->vertices[k];
	    f >> P.x >>P.y >> P.lab ;
	}
	mes=0.;
	mesb=0.;

	if(nt != 0)
	  {

	      for (int k=0; k<nt; k++) {
		  int i[4],lab;
		  Element & K(this->elements[k]);
		  f >> i[0] >> i[1] >> i[2] >> lab;
		  K.set(this->vertices,i,lab);
		  mes += K.mesure();

	      }
	  }


	for (int k=0; k<nbe; k++) {
	    int i[4],lab;
	    BorderElement & K(this->borderelements[k]);
	    f >> i[0] >> i[1]   >> lab;
	    K.set(this->vertices,i,lab);
	    mesb += K.mesure();

	}
	f >> s;
	ffassert( s== Gsend);
    }

// ---------------------------------------------------------------------------------------------------------
//  Point location on a Mesh2: the starting triangle is given by a quadtree of the vertices (FQuadTree, integer
//  coordinates, on a copy of the vertices), then a walk in the triangles; a point outside is projected on the
//  boundary.  The triangle, the reference point and the outside flag returned for a point on an edge, on a
//  vertex or outside are part of the results of the scripts: this algorithm must not change.
// ---------------------------------------------------------------------------------------------------------
static inline int BinaryRandFind() {    // one value of the sequence of rand() by call (reproducible results)
#ifdef RAND_MAX
  const long HalfRandMax = RAND_MAX/2;
  return rand() < HalfRandMax;
#else
  return rand() & 16384;
#endif
}

struct Mesh2::FindData {
  typedef Fem2D::Vertex OVertex;    // a vertex with its exterior normal: the points of FQuadTree
  const Mesh2 & Th;
  OVertex *v;               // copy of the vertices
  R2 *bnormalv;             // normals of the boundary vertices
  FQuadTree *quadtree;      // quadtree of the vertices
  int *contening;           // a triangle of each vertex (the last one)
  int *bhead, *blink;       // boundary edges of each vertex (chained list)
  int *behl;                // 3*k+e : the triangle k and the edge e of each boundary edge
  // boundary data, built at the first point found outside
  FQuadTree *tree;
  KN<OVertex> P;            // middle of the boundary edges, lab = 3*k+e
  KN<double> delta;
  double halfmax;           // the largest distance from a point of a side to a point of the tree
  double boxsize;           // the size of the box of the tree
  R2 boxmin, boxmax;        // the box of the points of the tree
  mutable KN<OVertex *> lp;

  FindData(const Mesh2 & TTh);
  ~FindData();
  void BuildBoundary();
  int FindBoundary(R2 PP, R *l, int & outside, int *krestart = 0) const;
private:
  FindData(const FindData &);
  void operator=(const FindData &);
};

// The messages of the generic kernel (GMesh2, BuildAdj, item(k,i), nb adj, HashTable, GTree, ...) are not printed
// for a Mesh2: it has its own messages (see PrintMeshSummary).
namespace {
  struct QuietGeneric {
    long v;
    QuietGeneric() : v(verbosity) { if (verbosity > 1) verbosity = 1; }
    ~QuietGeneric() { verbosity = v; }
  };
}

// the boxes given by SetFindBox / SetFindQuadTreeBox (see Mesh2dn.hpp)
namespace {
  struct FindBox { R2 cMin, cMax; double coef; };
  std::map<const Mesh2 *, FindBox> & FindBoxes() { static std::map<const Mesh2 *, FindBox> m; return m; }
}
void SetFindQuadTreeBox(const Mesh2 & Th, const R2 & cMin, const R2 & cMax, double coef)
{
  FindBox b;
  b.cMin = cMin;
  b.cMax = cMax;
  b.coef = coef;
  FindBoxes()[&Th] = b;
}
void SetFindBox(const Mesh2 & Th, const R2 & Pmin, const R2 & Pmax)
{   // same formulas as the constructors of FQuadTree
  R2 cMin(Pmin - (Pmax - Pmin)/2), cMax(Pmax + (Pmax - Pmin)/2);
  SetFindQuadTreeBox(Th, cMin, cMax, MaxISize/Norme_infty(cMax - cMin));
}

Mesh2::FindData::FindData(const Mesh2 & TTh)
  : Th(TTh), v(new OVertex[TTh.nv]), bnormalv(0), quadtree(0), contening(new int[TTh.nv]),
    bhead(new int[TTh.nv]), blink(new int[2*TTh.nbe]), behl(new int[TTh.nbe]), tree(0), halfmax(0), boxsize(0)
{
  const int nv = Th.nv, nt = Th.nt, nbe = Th.nbe;
  for (int i = 0; i < nv; i++) {
    (R2 &) v[i] = (const R2 &) Th.vertices[i];
    v[i].lab = Th.vertices[i].lab;
  }
  // the last triangle of each vertex
  for (int i = 0; i < nv; i++) contening[i] = -1;
  for (int it = 0; it < nt; it++)
    for (int j = 0; j < 3; j++)
      contening[Th(it, j)] = it;
  // the boundary edges of each vertex
  for (int i = 0; i < nv; i++) bhead[i] = -1;
  for (int j = 0, j2 = 0; j < nbe; j++)
    for (int k = 0; k < 2; k++, j2++) {
      int i = Th(Th.be(j)[k]);
      blink[j2] = bhead[i];
      bhead[i] = j2;
    }
  // the triangle of each boundary edge: the one of the mesh (see Mesh2::BuildAdj); -1 for an edge in no triangle
  for (int i = 0; i < nbe; i++) {
    int e, k = Th.BoundaryElement(i, e);
    behl[i] = e < 0 ? -1 : 3*k + e;
  }
  // the exterior normal at the vertices of the true boundary
  bnormalv = new R2[nv];
  R2 *n = bnormalv;
  for (int k = 0; k < nt; k++)
    for (int i = 0; i < 3; i++) {
      int ii(i), kk = Th.ElementAdj(k, ii);
      if (kk < 0 || kk == k) {
        const Triangle2 & K(Th[k]);
        int i0 = Th(k, (i + 1)%3), i1 = Th(k, (i + 2)%3);
        R2 E = (R2) K[(i + 2)%3] - (R2) K[(i + 1)%3];
        R2 N = R2(E.y, -E.x)/Norme2(E);
        v[i0].SetNormal(n, N);
        v[i1].SetNormal(n, N);
      }
    }
  ffassert(n - bnormalv <= nv);
  // the quadtree, on the bounding box of the vertices
  R2 Pn, Px;
  // the box of the vertices of the triangles only: a vertex of no triangle is not in the tree, and a box larger than
  // the tree makes the search of the nearest vertex slow for the points between (e.g. near a detached edge)
  int i0 = 0;
  while (i0 < nv - 1 && contening[i0] < 0) ++i0;
  Pn = Px = v[i0];
  for (int i = 0; i < nv; i++) {
    if (contening[i] < 0 && contening[i0] >= 0) continue;
    const R2 & Q = v[i];
    Pn.x = Min(Pn.x, Q.x);
    Pn.y = Min(Pn.y, Q.y);
    Px.x = Max(Px.x, Q.x);
    Px.y = Max(Px.y, Q.y);
  }
  // only the vertices of a triangle: a vertex of no triangle (allowed in a Mesh2) gives no starting triangle
  bool allused = true;
  for (int i = 0; i < nv; i++)
    if (contening[i] < 0) allused = false;
  std::map<const Mesh2 *, FindBox>::const_iterator ib = FindBoxes().find(&Th);
  if (ib == FindBoxes().end())
    quadtree = new FQuadTree(v, Pn, Px, allused ? nv : 0);
  else {    // the box given by the tool which built the mesh
    quadtree = new FQuadTree();
    quadtree->cMin = ib->second.cMin;
    quadtree->cMax = ib->second.cMax;
    quadtree->coef = ib->second.coef;
  }
  if (ib != FindBoxes().end() || !allused)
    for (int i = 0; i < nv; i++)
      if (contening[i] >= 0) quadtree->Add(v[i]);
}

Mesh2::FindData::~FindData()
{
  delete tree;
  delete quadtree;
  delete [] behl;
  delete [] blink;
  delete [] bhead;
  delete [] contening;
  delete [] bnormalv;
  delete [] v;
}

void Mesh2::FindData::BuildBoundary()
{
  if (tree) return;
  const int nt = Th.nt;
  // the sides in the tree: the sides of the triangles on the true boundary (no adjacent triangle), boundary edges of
  // the mesh or not (e.g. removed by gluemesh(..., labtodel=)); not the internal boundary edges: the nearest point of
  // the mesh to a point outside is on the true boundary, and a point near an internal edge is inside
  std::vector<int> sides;    // 3*k+e
  for (int k = 0; k < nt; ++k)
    for (int e = 0; e < 3; ++e) {
      int ee = e, kk = Th.ElementAdj(k, ee);
      if (kk < 0 || kk == k) sides.push_back(3*k + e);
    }
  const int ns = sides.size();
  // points of the tree: each side is cut in m equal parts of length <= hs, with a point in the middle of each part,
  // so that every point of a side is at a distance <= halfmax (the largest half part) from a point of the tree;
  // hs is the median length of the sides, at least 1/4 of the mean (at most 5 ns points)
  std::vector<double> len(ns);
  double perimeter = 0;
  for (int i = 0; i < ns; ++i) {
    const Triangle2 & K(Th[sides[i]/3]);
    int e = sides[i]%3;
    len[i] = R2(K[(e + 1)%3], K[(e + 2)%3]).norme();
    perimeter += len[i];
  }
  double hs = 0;
  if (ns) {
    std::vector<double> sl(len);
    std::nth_element(sl.begin(), sl.begin() + ns/2, sl.end());
    hs = max(sl[ns/2], perimeter/(4.*ns));
  }
  std::vector<int> m(ns);
  int np = 0;
  for (int i = 0; i < ns; ++i) {
    m[i] = hs > 0 ? max(1, (int) ceil(len[i]/hs)) : 1;
    np += m[i];
  }
  P.resize(np);
  delta.resize(np);
  halfmax = 0;
  int nv = 0;
  for (int i = 0; i < ns; ++i) {
    const Triangle2 & K(Th[sides[i]/3]);
    int e = sides[i]%3;
    R2 A = K[(e + 1)%3], AB(A, K[(e + 2)%3]);
    halfmax = max(halfmax, len[i]/(2*m[i]));
    for (int j = 0; j < m[i]; ++j) {
      delta[nv] = 1.5*len[i]/m[i];    // only for outside = 1 (close) or 2 (far)
      P[nv].lab = sides[i];    // element and edge
      (R2 &) P[nv++] = A + AB*((j + 0.5)/m[i]);
    }
  }
  lp.resize(nv);
  R2 Pn, Px;
  int i0 = 0;    // the box of the vertices of the triangles, as for the quadtree (the tree has the sides of triangles)
  while (i0 < Th.nv - 1 && contening[i0] < 0) ++i0;
  Pn = Px = v[i0];
  for (int i = 0; i < Th.nv; i++) {
    if (contening[i] < 0 && contening[i0] >= 0) continue;
    const R2 & Q = v[i];
    Pn.x = Min(Pn.x, Q.x);
    Pn.y = Min(Pn.y, Q.y);
    Px.x = Max(Px.x, Q.x);
    Px.y = Max(Px.y, Q.y);
  }
  boxsize = Norme_infty(Px - Pn);
  boxmin = Pn;
  boxmax = Px;
  tree = new FQuadTree(&P[0], Pn, Px, nv);
}

int Mesh2::FindData::FindBoundary(R2 PP, R *l, int & outside, int *krestart) const
{
  // 2 * the signed area of the triangle k with its vertex e replaced by Q: > 0 if Q is on the inner side of the side e
  auto Lambda = [this](int k, int e, const R2 & Q) {
    const Triangle2 & K(Th[k]);
    return Area2(e == 0 ? Q : (const R2 &) K[0], e == 1 ? Q : (const R2 &) K[1], e == 2 ? Q : (const R2 &) K[2]);
  };   // outside : 0 inside, 1 out close, 2 out far, -1 restart towards the inside
  auto InTriangle = [this, &PP](int t) {
    const Triangle2 & K(Th[t]);
    R a2 = Area2(K[0], K[1], K[2]), eps2 = -a2*1e-6;
    return Area2(PP, K[1], K[2]) >= eps2 && Area2(K[0], PP, K[2]) >= eps2 && Area2(K[0], K[1], PP) >= eps2;
  };
  // The triangle with PP in its cone at its vertex iv, turning around iv from the triangle t0 in the two directions
  // until the boundary (the part of the mesh around iv with t0); -1 if none
  // (PP on the edge between two triangles can be, with the rounding, on the outer side of this edge in both: it is
  // then taken on the inner side in the second one, "crossed")
  auto TurnCone = [this, &PP, &Lambda](int t0, int iv) {
    for (int dir = 0; dir < 2; ++dir) {
      int t = t0, eprev = -1;
      bool crossed = false;
      for (int step = 0; step < Th.nt; ++step) {
        int i = Th(t, 0) == iv ? 0 : (Th(t, 1) == iv ? 1 : 2);
        int en = eprev < 0 ? (dir == 0 ? (i + 1)%3 : (i + 2)%3) : 3 - i - eprev;    // the next edge with iv
        const bool inn = Lambda(t, en, PP) >= 0;
        if (inn && (crossed || Lambda(t, 3 - i - en, PP) >= 0)) return t;
        int tt = Th.ElementAdj(t, en);    // (en is now the edge in tt)
        if (tt < 0 || tt == t || tt == t0) break;
        t = tt;
        eprev = en;
        crossed = !inn;
      }
    }
    return -1;
  };
  // A walk from the triangle t to PP along the segment from Q (a point of t) to PP: 1 if PP is reached (t is its
  // triangle), 0 if the boundary is reached before PP, -1 if not decided (too many steps). As in the usual walk, a
  // triangle is left by an edge with PP on its outer side; if there are two, by the one crossed by the segment (and
  // by the other one if it is on the boundary): the answer 1 is always true, whatever the rounding
  auto SegWalk = [this, &PP, &InTriangle, &Lambda, &TurnCone](int & t, const R2 & Q) {
    for (int step = 0; step < Th.nt; ++step) {
      if (InTriangle(t)) return 1;
      const Triangle2 & K(Th[t]);
      int en[2], nn = 0;
      for (int i = 0; i < 3; ++i)
        if (Lambda(t, i, PP) < 0 && nn < 2) en[nn++] = i;
      if (nn == 2) {
        const R sg[3] = {Area2(Q, PP, K[0]), Area2(Q, PP, K[1]), Area2(Q, PP, K[2])};
        // the segment through a vertex of t (the furthest one on the line): it goes on in the triangle with PP in
        // its cone at this vertex
        int w = -1;
        R dw = 0;
        for (int i = 0; i < 3; ++i)
          if (sg[i] == 0) {
            const R di = (R2(Q, K[i]), R2(Q, PP));
            if (w < 0 || di > dw) w = i, dw = di;
          }
        if (w >= 0) {
          const int tc = TurnCone(t, Th(t, w));
          if (tc >= 0 && tc != t) {
            t = tc;
            continue;
          }
        }
        // the edge en[0] (vertices m and en[1], m the vertex of the two edges) is crossed if they are on the two
        // sides of the line
        const int m = 3 - en[0] - en[1];
        const R sm = sg[m], s1 = sg[en[1]];
        if (!((sm > 0 && s1 < 0) || (sm < 0 && s1 > 0))) std::swap(en[0], en[1]);
      }
      int tt = -1;
      for (int j = 0; j < nn && tt < 0; ++j) {
        int e = en[j];
        int ta = Th.ElementAdj(t, e);
        if (ta >= 0 && ta != t) tt = ta;
      }
      if (tt < 0) return 0;
      t = tt;
    }
    return -1;
  };
  // The same from a vertex iv of the triangle t with PP in the cone of t at this vertex
  auto SegWalkFromVertex = [this, &SegWalk](int & t, int iv) {
    const R2 Q = Th(iv);
    return SegWalk(t, Q);
  };
  // The nearest side of the boundary to PP: a point of the tree on this side is at a distance <= dm + halfmax from PP
  // (dm the distance to any point of the tree: the distance to its side is >= that to the nearest side), so all the
  // sides with a point in this disk are candidates, and for each one the distance from PP to the side itself is
  // computed; the nearest one (and the smallest 3*k+e if equal) does not depend on the order of the candidates.
  // The point is given by NearestVertex (a point close to PP, found from the box of PP): TrueNearestVertex can go
  // through the whole tree before the boxes near PP.
  outside = 0;
  OVertex *p = tree->NearestVertex(PP);
  int i = p - (OVertex *) P;
  R dm = R2(PP, P[i]).norme(), rad = dm + halfmax;
  // a square box with the part of the disk in the box of the points of the tree: for a point far away it is the
  // small part of the disk near the boundary, not the whole disk (the number of sides in the list)
  const R r = rad*(1 + 1e-6);
  const R dx = max(0., max(boxmin.x - PP.x, PP.x - boxmax.x)), dy = max(0., max(boxmin.y - PP.y, PP.y - boxmax.y));
  const R wx = sqrt(max(0., r*r - dy*dy)), wy = sqrt(max(0., r*r - dx*dx));
  R x0 = max(boxmin.x, PP.x - wx), x1 = min(boxmax.x, PP.x + wx);
  R y0 = max(boxmin.y, PP.y - wy), y1 = min(boxmax.y, PP.y + wy);
  if (x0 > x1 || y0 > y1) {    // (rounding) the box of the tree
    x0 = boxmin.x; x1 = boxmax.x;
    y0 = boxmin.y; y1 = boxmax.y;
  }
  const R half = max(x1 - x0, y1 - y0)/2;
  const R cmax = max(max(fabs(boxmin.x), fabs(boxmax.x)), max(fabs(boxmin.y), fabs(boxmax.y)));
  // in the integer coordinates of the tree: rounded up, plus cells (a truncation could exclude the next cell) and
  // the rounding of the coordinates (a mesh far from the origin: many cells)
  long hx = (long) ceil(tree->coef*(half*(1 + 1e-6) + 1e-14*cmax)) + 2;
  if (hx > MaxISize) hx = MaxISize;
  // the square is on the side of PP (a thin part of the disk along the boundary: not the inside of the mesh)
  FQuadTree::I2 IP = tree->R2ToI2(R2(min(max(PP.x, x1 - half), x0 + half), min(max(PP.y, y1 - half), y0 + half)));
  long lvp = tree->ListNearestVertex(lp, lp.N(), hx, IP.x, IP.y);
  int nu = -1, ne = -1, labnu = -1;
  R dnu = 1e200, denu = 0;
  // the sides at the smallest distance, up to the rounding (two parts of the boundary at the same place, e.g. two
  // meshes glued with sides which do not match, or the sides at a vertex): the point is inside if one of them says so
  struct Near { int lab; R d, de, l; };
  std::vector<Near> nears;
  // (the rounding of a distance: that of the coordinates and of the distance, not more: seen from far away, many
  // sides of a straight part of the boundary are at nearly the same distance)
  const R tol = 1e-13*(dm + cmax);
  for (int pass = 0; pass < 2 && nu < 0; ++pass) {
  if (pass == 1) {    // (rounding: no side in the square) all the points of the tree
    IP = tree->R2ToI2(R2((boxmin.x + boxmax.x)/2, (boxmin.y + boxmax.y)/2));
    lvp = tree->ListNearestVertex(lp, lp.N(), MaxISize, IP.x, IP.y);
    rad = 1e200;
  }
  for (int j = 0; j < lvp; ++j) {
    if (R2(PP, *lp[j]).norme() > rad*(1 + 1e-6)) continue;
    int lab = lp[j]->lab, k = lab/3, e = lab%3;
    const Triangle2 & K = Th[k];
    const R2 & A(K[0]), & B(K[1]), & C(K[2]);
    R area2 = Area2(A, B, C);
    R eps = -area2*1e-6;
    l[0] = Area2(PP, B, C);
    l[1] = Area2(A, PP, C);
    l[2] = area2 - l[0] - l[1];
    if (l[0] >= eps && l[1] >= eps && l[2] >= eps) {    // in the triangle
      l[0] /= area2;
      l[1] /= area2;
      l[2] /= area2;
      return k;
    }
    // the distance to the side e (vertices j0 j1)
    int j0 = (e + 1)%3, j1 = (e + 2)%3;
    R2 AB(K[j0], K[j1]), AP(K[j0], PP), BP(K[j1], PP);
    R la = (AB, AP), lb = -(AB, BP), lab2 = AB.norme2();
    // (the area of the side and PP from the vectors at the vertex of the side: its rounding is that of the distance,
    // not that of the coordinates in the triangle, which grows with the distance over the length of the side)
    // (only the distance: the side of PP is that of the coordinates in the triangle, as in the walk)
    const R cr = AB.x*AP.y - AB.y*AP.x;
    R d, de;
    if (la <= 0) de = 0, d = AP.norme();
    else if (lb <= 0) de = 1, d = BP.norme();
    else de = la/lab2, d = fabs(cr)/sqrt(lab2);
    if (d <= dnu + tol) {
      Near nr = {lab, d, de, l[e]};
      nears.push_back(nr);
    }
    if (nu < 0 || d < dnu || (d == dnu && lab < labnu)) {    // (nu < 0: also if d is not finite)
      nu = k;
      ne = e;
      labnu = lab;
      dnu = d;
      denu = de;
    }
  }
  }
  ffassert(nu >= 0);    // the side of the nearest middle is in the disk
  bool inside = false;
  int kin = nu;    // the triangle to walk again from
  // the sides at the smallest distance: PP is inside if it is on the inner side of one whose nearest point is inside
  // the side, or in the cone of a triangle at a vertex V which is the nearest point (the segment from V to PP cannot
  // leave the mesh: it would cross the boundary nearer to PP than V)
  // A side or a vertex which is not the nearest one is at the same distance only up to the rounding (e.g. the side of
  // another mesh glued at the same place, but also the other face of a part thinner than the rounding): it is then
  // checked along the segment from its nearest point to PP (SegWalk: 1 inside, 0 not by this one, -1 not decided:
  // inside as for the nearest one, i.e. the walk again, and all the triangles if needed)
  // atv: (vertex, side) when the nearest point of the side is this vertex; and (vertex, -1 - side) for the two
  // vertices of the other sides, to count the sides at a vertex
  // (nothing of this for a point out of the box of the vertices of the triangles: it is not in the mesh; seen from
  // very far away, all the sides are at the same distance up to the rounding)
  std::vector<std::pair<int, int> > atv;
  std::vector<int> inner;    // the other sides
  const bool outbox = dx > 0 || dy > 0;
  for (size_t jn = 0; !outbox && jn < nears.size() && !inside; ++jn) {
    const Near & nr = nears[jn];
    if (nr.d > dnu + tol) continue;
    int k = nr.lab/3, e = nr.lab%3;
    if (nr.de > 0 && nr.de < 1) {
      inner.push_back(nr.lab);
      if (nr.l > 0) {
        if (nr.lab == labnu) {    // the nearest side
          inside = true;
          kin = k;
        }
        else {
          const Triangle2 & K0(Th[k]);
          const R2 A0 = K0[(e + 1)%3], Q = A0 + R2(A0, K0[(e + 2)%3])*nr.de;
          int t = k;
          int found = SegWalk(t, Q);
          if (found) {
            inside = true;
            kin = found == 1 ? t : k;
          }
        }
      }
    }
    else
      atv.push_back(std::make_pair((int) Th(k, (e + (nr.de <= 0 ? 1 : 2))%3), nr.lab));
  }
  if (!inside && !outbox && !atv.empty()) {
    // by vertex (sorted: linear in the number of sides, also with many vertices at the same distance)
    std::sort(atv.begin(), atv.end());
    {
      // (the other sides at these vertices only: nothing to sort at an exact tie between many sides, e.g. the centre
      // of a round hole)
      const size_t na = atv.size();
      for (size_t j = 0; j < inner.size(); ++j)
        for (int i = 1; i < 3; ++i) {
          const int iv = Th(inner[j]/3, (inner[j]%3 + i)%3);
          std::vector<std::pair<int, int> >::const_iterator it = std::lower_bound(atv.begin(), atv.begin() + na, std::make_pair(iv, 0));
          if (it != atv.begin() + na && it->first == iv) atv.push_back(std::make_pair(iv, -1 - inner[j]));
        }
      if (atv.size() > na) std::sort(atv.begin(), atv.end());
    }
    atv.erase(std::unique(atv.begin(), atv.end()), atv.end());    // (several points of the tree on a side)
    const int ivnu = (denu > 0 && denu < 1) ? -1 : (int) Th(nu, (ne + (denu <= 0 ? 1 : 2))%3);    // the nearest vertex
    std::vector<char> done;
    for (size_t j0 = 0, j1; j0 < atv.size() && !inside; j0 = j1) {
      const int iv = atv[j0].first;
      for (j1 = j0 + 1; j1 < atv.size() && atv[j1].first == iv; ++j1) {}
      size_t jv = j0;    // the sides with the nearest point at V: [jv, j1) (the others are before)
      while (jv < j1 && atv[jv].second < 0) ++jv;
      if (jv == j1) continue;
      int kc = -1;    // a triangle with PP in its cone at V
      bool two = jv == j0 && j1 - j0 == 2;
      R lw = 0;
      if (two) {
        // (not if the two sides are on the same line up to the rounding, e.g. the end of a slit of zero width:
        // convex or reflex is not known, the triangles are turned around V as below)
        int k = atv[j0].second/3, e = atv[j0].second%3, k2 = atv[j0 + 1].second/3, e2 = atv[j0 + 1].second%3;
        int w = Th(k2, (e2 + 1)%3) == iv ? Th(k2, (e2 + 2)%3) : Th(k2, (e2 + 1)%3);    // the other vertex of the 2nd side
        lw = Lambda(k, e, Th(w));
        const R len1 = R2(Th[k][(e + 1)%3], Th[k][(e + 2)%3]).norme(), len2 = R2(Th(iv), Th(w)).norme();
        // (with the rounding of the coordinates of a mesh far from the origin)
        if (fabs(lw) <= 1e-8*len1*len2 + 1e-14*cmax*(len1 + len2)) two = false;
      }
      if (two) {
        // two sides at V (one part of the mesh around V), the usual case: PP is in the cone if it is on the inner
        // side of the two sides at a convex vertex, of one of them at a reflex vertex
        int k = atv[j0].second/3, e = atv[j0].second%3, k2 = atv[j0 + 1].second/3, e2 = atv[j0 + 1].second%3;
        bool convex = lw > 0;
        bool in1 = Lambda(k, e, PP) >= 0, in2 = Lambda(k2, e2, PP) >= 0;
        if (convex ? (in1 && in2) : (in1 || in2)) {
          kc = in1 ? k : k2;
          if (iv != ivnu) kc = TurnCone(kc, iv);    // (the triangle itself, for the segment)
        }
        if (kc >= 0) {
          int t = kc, fnd = iv != ivnu ? SegWalkFromVertex(t, iv) : -1;
          if (fnd) {
            inside = true;
            kin = fnd == 1 ? t : kc;
          }
        }
        continue;
      }
      // any number of sides at V: the triangles are turned around V from each side, across the other edge with V,
      // until the boundary, each part of the mesh around V once; the cost is the number of triangles around V.
      // PP is inside by a part with PP in the cone of one of its triangles, but not if V is not the nearest point
      // of the other side of this part with PP on its inner side (this side says it by itself, at its nearest point)
      done.assign(j1 - jv, 0);
      for (size_t j = jv; j < j1 && !inside; ++j) {
        if (done[j - jv]) continue;
        const int lab = atv[j].second;
        int k = lab/3, e = lab%3, kcone = -1;
        bool crossed = false;    // (PP on the outer side of the edge crossed, in the triangle before: see TurnCone)
        for (int step = 0; step < Th.nt; ++step) {
          int i = Th(k, 0) == iv ? 0 : (Th(k, 1) == iv ? 1 : 2);    // V in k
          const bool inn = Lambda(k, 3 - i - e, PP) >= 0;    // on the inner side of the next edge with V
          if (kcone < 0 && inn && (crossed || Lambda(k, e, PP) >= 0)) kcone = k;
          int e2 = 3 - i - e;    // the edge with V which is not e
          const int side2 = 3*k + e2;
          int kk = Th.ElementAdj(k, e2);    // (e2 is now the edge in kk)
          if (kk < 0 || kk == k) {    // the other side of the boundary of this part around V: not again from it
            std::vector<std::pair<int, int> >::const_iterator it2 =
              std::lower_bound(atv.begin() + jv, atv.begin() + j1, std::make_pair(iv, side2));
            const bool both = it2 != atv.begin() + j1 && it2->second == side2;
            if (both) done[it2 - (atv.begin() + jv)] = 1;
            if (kcone >= 0 && (both || !inn)) {
              int t = kcone, fnd = iv != ivnu ? SegWalkFromVertex(t, iv) : -1;
              if (fnd) {    // (0: not inside by this part around V)
                inside = true;
                kin = fnd == 1 ? t : kcone;
              }
            }
            break;
          }
          if (kk == lab/3) break;
          k = kk;
          e = e2;
          crossed = !inn;
        }
      }
    }
  }
  if (!(dnu < 1e150)) inside = false;    // (a point so far away that the areas overflow)
  if (outbox && !(denu > 0 && denu < 1)) {
    // a point out of the box of the mesh whose nearest point is a vertex: if the nearest point of another side at
    // the same distance in floating point (the same number, no tolerance) is inside this side, it is the projection
    // (a straight part of the boundary seen from far away: the distances to the sides next to the foot of the
    // normal are equal)
    int jb = -1;
    for (size_t jn = 0; jn < nears.size(); ++jn) {
      const Near & nr = nears[jn];
      if (nr.d > dnu || !(nr.de > 0 && nr.de < 1)) continue;
      if (jb < 0 || nr.d < nears[jb].d || (nr.d == nears[jb].d && nr.lab < nears[jb].lab)) jb = jn;
    }
    if (jb >= 0) {
      nu = nears[jb].lab/3;
      ne = nears[jb].lab%3;
      denu = nears[jb].de;
      if (!inside) kin = nu;
    }
  }
  if (krestart) *krestart = kin;
  if (inside) outside = -1;    // restart towards the inside
  else outside = (dnu <= delta[i]) ? 1 : 2;
  l[ne] = 0;
  l[(ne + 1)%3] = 1 - denu;
  l[(ne + 2)%3] = denu;
  return nu;
}

Mesh2::~Mesh2()
{
  delete [] beofelement;
  delete finddata;
  FindBoxes().erase(this);
  {
    QuietGeneric quiet;    // no message of the destructor of the GTree
    delete gtree;
    gtree = 0;
  }
}

const Mesh2::Element * Mesh2::Find(R2 P, R2 & Phat, bool & outside, const Element * tstart) const
{
  if (nt == 0)    // no triangle: no point location (a script error, which can be caught)
    throw(ErrorExec("mesh: no triangle in the mesh, the point cannot be located", 1));
  if (!finddata) finddata = new FindData(*this);
  FindData & fd = *finddata;
  const Element *triangles = elements;
  int CasePichon = 0;
  int securesearch = 0;
  int itsave = -1;    // the projection on the nearest side of the boundary, if the point was not found from there
  R2 Phatsave;
  // it00 (starting triangle given by the quadtree) is not set when tstart is given,
  // and it is read after a search that ends outside (test "it != it00" below): it then has
  // the value left by the last search without tstart, kept in a static
  // variable (interpolation matrices, searchMethod > 0); required for reproducible results.
  static int lastit00 = -1;
  int it, j, it00 = lastit00;
  const Element *rett = 0;
  if (tstart)
    it = (*this)(tstart);
  else {
    const FindData::OVertex *v = fd.quadtree->NearestVertex(P);
    ffassert(v);
    lastit00 = it00 = it = fd.contening[v - fd.v];
  }
RESTART:
  outside = true;
  int iib = -1;
  R dP = DBL_MAX;
  R2 PPhat;
  const Element *tt = 0;
  int k = 0, kout = 0;
  kfind++;
  while (1) {
    const Element & K(triangles[it]);
    kthrough++;
    if (k++ >= 10000) {
      ffassert(k++ < 10000);
    }
    int kk, n = 0, nl[3] = {};

    const R2 & A(K[0]), & B(K[1]), & C(K[2]);
    R l[3] = {0, 0, 0};
    R area2 = Area2(A, B, C);    // 2*area of the triangle
    R eps = -area2*1e-6;
    l[0] = Area2(P, B, C);
    l[1] = Area2(A, P, C);
    l[2] = area2 - l[0] - l[1];
    if (l[0] < eps) nl[n++] = 0;
    if (l[1] < eps) nl[n++] = 1;
    if (l[2] < eps) nl[n++] = 2;

    if (n == 0) {    // interior => return
      outside = false;
      Phat = R2(l[1]/area2, l[2]/area2);
      return &K;
    }
    else if (n == 1)
      kk = 0;
    else
      kk = BinaryRandFind() ? 1 : 0;

    j = nl[kk];

    int jj0 = j;
    int itt = ElementAdj(it, jj0);
    if (itt != it && itt >= 0) {
      dP = DBL_MAX;
      it = itt;
      continue;
    }

    // edge j on border
    l[j] = 0;

    if (n == 2) {
      kk = 1 - kk;
      j = nl[kk];
      jj0 = j;
      itt = ElementAdj(it, jj0);
      if (itt >= 0 && itt != it) {
        dP = DBL_MAX;
        it = itt;
        continue;
      }
      // on a corner of the mesh
      l[0] = l[1] = l[2] = 0.;
      l[3 - nl[0] - nl[1]] = 1.;
      Phat = R2(l[1], l[2]);
      rett = triangles + it;
      if (outside) goto SECURESEARCH;
      return rett;
    }
    // on the border: orthogonal projection

    kout++;

    int j0 = (j + 1)%3, i0 = (*this)(it, j0);
    int j1 = (j + 2)%3, i1 = (*this)(it, j1);
    int ii = 0, jj = 0, iii = 0;
    bool ret = false;

    R2 AB = R2(K[j0], K[j1]), AP(K[j0], P), BP(K[j1], P);
    R la = (AB, AP);
    R lb = -(AB, BP);
    if (la < 0)
      ii = i0, jj = j0, iii = i1;
    else if (lb < 0)
      ii = i1, jj = j1, iii = i0;
    else    // projection between A and B
      ret = true;
    if (!ret) {    // check that the distance decreases
      R2 Pjj(P, K[jj]);
      R dd = (Pjj, Pjj);
      if (dd >= dP) {
        Phat = PPhat;
        rett = tt;
        if (outside) goto SECURESEARCH;
        return tt;
      }
      else {
        l[0] = l[1] = l[2] = 0;
        l[jj] = 1;
        PPhat.x = l[1];
        PPhat.y = l[2];
        dP = dd;
        tt = triangles + it;
      }
    }
    if (ret || ii == iib) {
      l[j] = 0;
      l[j0] = Max(0., Min(+lb/(la + lb), 1.));
      l[j1] = 1 - l[j0];
      Phat = R2(l[1], l[2]);
      rett = triangles + it;
      if (outside) goto SECURESEARCH;
      return rett;
    }
    bool ok = false;
    // next edge on the boundary
    for (int p = fd.bhead[ii]; p >= 0; p = fd.blink[p]) {
      int e = p/2;
      const BorderElement & E = be(e);
      if (fd.behl[e] >= 0 && (*this)(E[0]) != iii && (*this)(E[1]) != iii) {    // not the edge i0 i1, in a triangle
        ok = true;
        iib = ii;
        it = fd.behl[e]/3;    // next triangle
        break;
      }
    }
    if (!ok) {    // no other boundary edge of the mesh at ii (e.g. removed by gluemesh(..., labtodel=)): the next side
      // of the true boundary at ii, turning around ii from the side i0 i1 through the adjacent triangles
      int t = it, s = j;    // the triangle and its side just crossed (or the side i0 i1)
      for (int nturn = 0; nturn < nt && !ok; ++nturn) {    // at most all the triangles around ii
        int a = (*this)(t, 0) == ii ? 0 : (*this)(t, 1) == ii ? 1 : 2;    // ii in t
        int s2 = 3 - s - a;    // the other side of t with ii
        int s3 = s2, t2 = ElementAdj(t, s3);
        if (t2 < 0 || t2 == t) {    // s2 on the true boundary
          ok = true;
          iib = ii;
          it = t;
        }
        else {
          t = t2;
          s = s3;
        }
      }
      if (!ok) {    // not found (should not happen): stop at the vertex
        Phat = PPhat;
        rett = tt;
        if (outside) goto SECURESEARCH;
        return tt;
      }
    }
  }
SECURESEARCH:

  static long count = 0;
  if (securesearch++ == 0) fd.BuildBoundary();
  if (securesearch == 1 && fd.lp.N() > 0) {    // no boundary edge in a triangle (all in no triangle): no boundary search
    R l[3];
    int loutside;
    int krestart = -1;
    int itt = fd.FindBoundary(P, l, loutside, &krestart);
    outside = loutside;
    // the projection is kept: it is the result if the point is found in no triangle below
    itsave = itt;
    Phatsave = R2(l[1], l[2]);
    if (loutside == -1) {    // the point is towards the inside: the walk again from there
      it = krestart;
      goto RESTART;
    }
    if (searchMethod == 0 || !outside) {
      Phat = R2(l[1], l[2]);
      return triangles + itt;
    }
  }

  CasePichon++;
  if (CasePichon == 1 && rett) {    // another starting triangle
    R2 PF = (*rett)(Phat);
    R2 PP = P + (P - PF);
    const FindData::OVertex *v = fd.quadtree->NearestVertexWithNormal(PP);
    if (!v) {
      v = fd.quadtree->NearestVertex(P);
      assert(v);
    }
    it = fd.contening[v - fd.v];
    if (it != it00) goto RESTART;
  }

  ::npichon2d++;
  // brute force
  for (int k = 0; k < nt; ++k) {
    int n = 0;
    const Element & K = triangles[k];
    const R2 & A(K[0]), & B(K[1]), & C(K[2]);
    R l[3] = {0, 0, 0};
    R area2 = 2*K.mesure();    // the stored area (as develop: K.area)
    R eps = -area2*1e-6;
    l[0] = Area2(P, B, C);
    l[1] = Area2(A, P, C);
    l[2] = area2 - l[0] - l[1];
    if (!(l[0] >= eps)) n++;    // (also if not a number: a point so far away that the areas overflow)
    if (!(l[1] >= eps)) n++;
    if (!(l[2] >= eps)) n++;
    if (n == 0) {    // interior => return
      outside = false;
      Phat = R2(l[1]/area2, l[2]/area2);
      if (verbosity > 2 && count++ < 100) cout << " BUG in new search method????" << endl;
      return &K;
    }
  }
  if (itsave >= 0) {    // outside: the projection on the nearest side of the boundary
    outside = true;
    Phat = Phatsave;
    return triangles + itsave;
  }
  return rett;
}

// The groups of equal edges (same two vertices) of the triangles: grp[3*k+e] is the group of the edge e of the triangle
// k (the vertices (e+1)%3, (e+2)%3), numbered from 0, and, if bgrp is given, bgrp[i] is the group of the boundary edge i
// (-1: its two vertices are the edge of no triangle). Returns the number of groups. Linear time and memory for any
// numbering of the vertices (counting sort by the smallest vertex, then a mark by the other vertex): no hash table,
// no chain by a function of the vertex numbers.
static int EdgeGroups(const Mesh2 & Th, int *grp, int *bgrp)
{
	const int nv=Th.nv, ne=3*Th.nt, nbe = bgrp ? Th.nbe : 0;
	int *first = new int[nv+1], *order = new int[ne], *mark = new int[nv];
	int *va = new int[ne], *vb = new int[ne];    // the smallest and the largest vertex of each edge (itemadj)
	for (int k=0,nk=0;k<Th.nt;++k)
	  {
	    const int i0=Th(k,0), i1=Th(k,1), i2=Th(k,2);
	    const int e[3][2]={{i1,i2},{i2,i0},{i0,i1}};    // edge j: the vertices (j+1)%3, (j+2)%3 (nvadj)
	    for (int j=0;j<3;++j,++nk)
	      {
	        va[nk]=Min(e[j][0],e[j][1]);
	        vb[nk]=Max(e[j][0],e[j][1]);
	      }
	  }
	for (int i=0;i<=nv;++i) first[i]=0;
	for (int nk=0;nk<ne;++nk) first[va[nk]+1]++;
	for (int i=0;i<nv;++i) first[i+1]+=first[i];
	for (int nk=0;nk<ne;++nk) order[first[va[nk]]++]=nk;    // by smallest vertex, nk increasing
	for (int i=nv;i>0;--i) first[i]=first[i-1];
	first[0]=0;
	// the boundary edges by smallest vertex
	int *bfirst = 0, *border = 0, *bb = 0;
	if (nbe)
	  {
	    bfirst = new int[nv+1];
	    border = new int[nbe];
	    bb = new int[nbe];    // the largest vertex
	    for (int i=0;i<=nv;++i) bfirst[i]=0;
	    for (int i=0;i<nbe;++i)
	      {
	        int i0=Th(Th.be(i)[0]), i1=Th(Th.be(i)[1]);
	        bb[i]=Max(i0,i1);
	        bfirst[Min(i0,i1)+1]++;
	      }
	    for (int i=0;i<nv;++i) bfirst[i+1]+=bfirst[i];
	    for (int i=0;i<nbe;++i) border[bfirst[Min(Th(Th.be(i)[0]),Th(Th.be(i)[1]))]++]=i;
	    for (int i=nv;i>0;--i) bfirst[i]=bfirst[i-1];
	    bfirst[0]=0;
	  }
	for (int i=0;i<nv;++i) mark[i]=-1;
	int ng=0;
	for (int a=0;a<nv;++a)
	  {
	    for (int j=first[a];j<first[a+1];++j)
	      {
	        int b=vb[order[j]];
	        if (mark[b]<0) mark[b]=ng++;
	        grp[order[j]]=mark[b];
	      }
	    if (nbe)
	      for (int j=bfirst[a];j<bfirst[a+1];++j) bgrp[border[j]]=mark[bb[border[j]]];
	    for (int j=first[a];j<first[a+1];++j) mark[vb[order[j]]]=-1;
	  }
	delete [] bb;
	delete [] border;
	delete [] bfirst;
	delete [] vb;
	delete [] va;
	delete [] mark;
	delete [] order;
	delete [] first;
	return ng;
}

// beofelement from the groups of EdgeGroups: the last boundary edge of the group of each edge of triangle
static void BoundaryEdgeOfGroups(int ne, int nbe, int ng, const int *grp, const int *bgrp, int *beofelement)
{
	int *lastb = new int[ng];
	for (int g=0;g<ng;++g) lastb[g]=-1;
	for (int ib=0;ib<nbe;++ib)
	  if (bgrp[ib]>=0) lastb[bgrp[ib]]=ib;
	for (int n=0;n<ne;++n) beofelement[n]=lastb[grp[n]];
	delete [] lastb;
}

void Mesh2::BuildBoundaryEdgeOfElement()
{
	// beofelement[3*k+e] : the boundary edge with the two vertices of the edge e of the triangle k (or -1), seen
	// from the two triangles of an internal boundary edge; the last one if an edge is given several times
	delete [] beofelement;
	beofelement = new int[3*nt];
	for (int i=0;i<3*nt;i++) beofelement[i]=-1;
	if (nt==0 || nbe==0) return;
	int *grp = new int[3*nt], *bgrp = new int[nbe];
	int ng = EdgeGroups(*this,grp,bgrp);
	BoundaryEdgeOfGroups(3*nt,nbe,ng,grp,bgrp,beofelement);
	delete [] bgrp;
	delete [] grp;
}

// The messages of the construction of a 2D mesh, with
// their verbosity conditions
static void PrintMeshSummary(const Mesh2 & Th)
{
  if (verbosity <= 1) return;
  int nbedges = 0, nbbedges = 0;    // edges, edges with one triangle
  for (int k = 0; k < Th.nt; k++)
    for (int i = 0; i < 3; i++) {
      int ii(i), kk = Th.ElementAdj(k, ii);
      if (kk < 0 || kk == k) nbbedges++, nbedges++;
      else if (k < kk || (k == kk && i < ii)) nbedges++;
    }
  cout << "    Nb of Vertices " << Th.nv << " ,  Nb of Triangles " << Th.nt << endl;
  cout << "    Nb of edge on user boundary  " << Th.nbe << " ,  Nb of edges on true boundary  " << nbbedges << endl;
  if (verbosity > 2) cout << " number of real boundary edges " << nbbedges << endl;
  if (verbosity > 4) {
    cout << "    Number of Edges                 = " << nbedges << endl;
    cout << "    Number of Boundary Edges        = " << nbbedges << " neb = " << Th.nbe << endl;
    cout << "    Nb Of Mortars with Paper Def    = " << 0 << " Nb Of Mortars = " << 0;
    cout << "    Euler Number nt- NbOfEdges + nv = " << Th.nt - nbedges + Th.nv
         << "= Nb of Connected Componant - Nb Of Hole " << endl;
  }
}

void Mesh2::BuildAdj()
{
	if (TheAdjacencesLink!=0) return;    // already built
	// adjacency of the triangles: the generic construction (GenericMesh::BuildAdj without the boundary edges: with
	// them, it changes the orientation of the boundary edges and stops if a boundary edge is in no triangle), with the
	// same processing of the edges in the same order, but the equal edges are found by a linear grouping (EdgeGroups)
	// instead of a hash table: linear time and memory for any numbering, same TheAdjacencesLink
	int *grp = 0, *bgrp = 0, ng = 0;    // the groups of equal edges: triangles, boundary edges
	{
	  const int ne = 3*nt;
	  TheAdjacencesLink = new int[ne];
	  grp = new int[ne];
	  bgrp = new int[nbe];
	  ng = EdgeGroups(*this,grp,bgrp);
	  // the loop of GenericMesh::BuildAdj, the state of a group being the value p->v of the hash table
	  int *state = new int[ng];
	  bool *present = new bool[ng];
	  for (int g=0;g<ng;++g) present[g]=false;
	  int nba=0;
	  nadjnomanifold=0;
	  for (int nk=0;nk<ne;++nk)
	    {
	      TheAdjacencesLink[nk]=-1;
	      const int g=grp[nk];
	      if (!present[g]) { present[g]=true; state[g]=nk; nba++; }
	      else if (state[g]<0)
	        {    // no manifold
	          int nk1=-1-state[g];
	          int nk2=TheAdjacencesLink[nk1];
	          if (nk2>=0) { nadjnomanifold++; TheAdjacencesLink[nk1]=nk; TheAdjacencesLink[nk]=nk2; }
	        }
	      else
	        {
	          TheAdjacencesLink[nk]=state[g];
	          TheAdjacencesLink[state[g]]=nk;
	          state[g]=-1-nk;
	          nba--;
	        }
	    }
	  int nbordnomanifold=0;
	  if (nadjnomanifold)
	    {    // remove all adj of no manifold border: -2 in all the list (as GenericMesh::BuildAdj)
	      for (int p=0;p<ne;++p)
	        {
	          int pp=TheAdjacencesLink[p];
	          if (pp>0 && TheAdjacencesLink[pp]>=0 && TheAdjacencesLink[pp]!=p)
	            {
	              ++nbordnomanifold;
	              TheAdjacencesLink[p]=-2;
	              while (pp>=0 && TheAdjacencesLink[pp]>=0)
	                {
	                  int ppp=pp;
	                  pp=TheAdjacencesLink[pp];
	                  TheAdjacencesLink[ppp]=-2;
	                }
	            }
	        }
	      if (verbosity) cerr << "  --- Warning no manifold obj nb:" << nbordnomanifold << " adj " << nadjnomanifold << " of  dim =2" << endl;
	    }
	  delete [] present;
	  delete [] state;
	}
	delete [] BoundaryElementHeadLink;
	BoundaryElementHeadLink = new int[nbe];
	// triangle and edge of each boundary edge (reproducible results: the order of this search is fixed). The equal
	// edges of the triangles (one group of EdgeGroups) are chained, the last one first; a boundary edge (i0,i1)
	// takes the first edge of the list of its group which goes from i0 to i1 (triangle on the left of the boundary
	// edge), otherwise the last edge of the list (smallest 3*k+e), and -1 if the edge is in no triangle (tolerated,
	// with a message). Linear for any numbering of the vertices.
	const int ne = 3*nt;
	int *head = new int[ng], *link = new int[ne];
	for (int g=0;g<ng;g++) head[g]=-1;
	for (int n=0;n<ne;n++)
	  {
	    link[n]=head[grp[n]];
	    head[grp[n]]=n;
	  }
	int nbbadsensedge=0;
	for (int i=0;i<nbe;i++)
	  {
	    int i0=(*this)(be(i)[0]), i1=(*this)(be(i)[1]);
	    BoundaryElementHeadLink[i]=-1;
	    int badsens=1;
	    for (int n = bgrp[i]>=0 ? head[bgrp[i]] : -1; n>=0; n=link[n])
	      {
	        BoundaryElementHeadLink[i]=n;
	        if (i0==(*this)(n/3,(n%3+1)%3)) {badsens=0;break;}    // the good side of the edge
	      }
	    if (BoundaryElementHeadLink[i]<0 && verbosity && nt)    // no triangle (buildmeshborder): no message
	      cout << "   Warning: the boundary edge " << i << " is not in the mesh " << i0 << " " << i1 << endl;
	    else if (badsens) nbbadsensedge++;
	  }
	delete [] link;
	delete [] head;
	// the boundary edge of each edge of triangle (as BuildBoundaryEdgeOfElement, with the groups already built)
	delete [] beofelement;
	beofelement = new int[ne];
	for (int i=0;i<ne;i++) beofelement[i]=-1;
	if (nt && nbe) BoundaryEdgeOfGroups(ne,nbe,ng,grp,bgrp,beofelement);
	delete [] bgrp;
	delete [] grp;
}

Mesh2::Mesh2(int nnv, int nnt, int nnbe, Vertex2 *vv, Triangle2 *tt, BoundaryEdge2 *bb)
{

	nv = nnv;
	nt = nnt;
	nbe =nnbe;

	vertices = vv;
	elements = tt;
	borderelements = bb;

	// A mesh given without boundary edge takes the edges which are in one triangle only, in the order of the
	// triangles, with the label 1 and the orientation of the triangle
	// (with a message)
	if (nbe == 0 && nt > 0)
	  {
	    int *grp = new int[3*nt];
	    int ng = EdgeGroups(*this,grp,0);
	    int *count = new int[ng];    // number of triangles of each edge
	    for (int g=0;g<ng;g++) count[g]=0;
	    for (int n=0;n<3*nt;n++) count[grp[n]]++;
	    for (int step=0;step<2;step++)
	      {
	        nbe=0;
	        for (int k=0;k<nt;k++)
	          for (int j=0;j<3;j++)
	            if (count[grp[3*k+j]]==1)
	              {
	                int iv[2]={(*this)(k,(j+1)%3),(*this)(k,(j+2)%3)};
	                if (step) borderelements[nbe].set(vertices,iv,1);
	                nbe++;
	              }
	        if (step==0)
	          {
	            if (verbosity) cout << " we build " << nbe << " boundary edges" << endl;
	            delete [] borderelements;
	            borderelements = nbe ? new BoundaryEdge2[nbe] : nullptr;
	          }
	      }
	    delete [] count;
	    delete [] grp;
	  }

	mes=0.;
	mesb=0.;

	for (int i=0;i<nt;i++)
	  mes += this->elements[i].mesure();

	for (int i=0;i<nbe;i++)
	  mesb += this->be(i).mesure();

	// same construction as MeshS / MeshL: boundary links, adjacency, vertex normals, element of a vertex
	{
	  QuietGeneric quiet;
	  BuildBound();
	}
	BuildAdj();
	{
	  QuietGeneric quiet;
	  Buildbnormalv();
	  BuildjElementConteningVertex();
	  // no GTree: Mesh2::Find has its own search structure (FindData, built at the first search); the generic
	  // Find builds the GTree when it needs it
	}
	PrintMeshSummary(*this);

}

}
