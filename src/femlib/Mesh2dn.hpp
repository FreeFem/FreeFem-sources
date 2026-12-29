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

#ifndef MESH2DN_HPP_
#define MESH2DN_HPP_

namespace Fem2D {
#include "R2.hpp"
}

#include "GenericMesh.hpp" 
#include <cstdio>
#include <cstdlib>
using namespace std;

namespace Fem2D {
    
    
    
    typedef GenericVertex<R2> Vertex2;
    
    struct DataTriangle2  {
	static const int NbOfVertices =3;
	static const int NbOfFaces =1;
	static const int NbOfEdges =3;
	static const int NT =0;
	static const int NbOfAdjElem =NbOfVertices;
	static const int NbOfVertexOnHyperFace =NbOfVertices-1;
	typedef Vertex2 V;
	typedef  V::Rd Rd ;
	static R mesure(  V *  pv[NbOfVertices]) {    
	    return det(*pv[0],*pv[1],*pv[2])*0.5;
	} 
	typedef R2 RdHat;
	typedef R1 RdHatBord;
	static RdHat PBord(const int * nvb,const RdHatBord & P)  { return RdHat::KHat[nvb[0]]*(1-P.x)+R2::KHat[nvb[1]]*(P.x) ;}  
	
	//  static const int (* const nvface)[3];// = nvfaceTria  ;
	//static const int (* const nvedge)[2];// = nvedgeTrai;
	
    };
    
    
    struct DataSeg2  {
	static const int NbOfVertices =2;
	static const int NbOfEdges =1;
	static const int NbOfFaces =0;
	static const int NT =0;
	static const int NbOfAdjElem =NbOfVertices;
	static const int NbOfVertexOnHyperFace =NbOfVertices-1;
	typedef Vertex2 V;
	typedef  V::Rd Rd;
	static R mesure(  V *  pv[NbOfVertices]) {    
	    return R2(*pv[0],*pv[1]).norme();
	}
	typedef R1 RdHat;
	typedef R0 RdHatBord;
	static RdHat PBord(const int * nvb,const RdHatBord &)  { return RdHat(*nvb) ;}  
	
	//static const int (* const nvface)[3];// = nvfaceSeg ;
	//static const int (* const nvedge)[2];//  = nvedgeSeg;
	
    };
    
    
    
    class Triangle2: public GenericElement<DataTriangle2>  
  {
  public: 
      Triangle2() {} // constructor empty for array

      // reference point -> physical point; this exact expression is required for reproducible results:
      // the generic one, (1-(x+y))*A + x*B + y*C, differs by 1 ulp
      R2 operator()(const R2 & Phat) const {
	  return (const R2 &) at(0) * (1-Phat.x-Phat.y) + (const R2 &) at(1) * (Phat.x) + (const R2 &) at(2) * (Phat.y);
      }
      
      
      // the edge i (opposite to the vertex i) and its orientation with the vertices (i+1)%3, (i+2)%3 written
      // directly (the table nvedge of the triangle: {1,2},{2,0},{0,1}), not read through the pointer of the
      // generic element: these are called for each evaluation of a basis function
      R2 Edge(int i) const { ASSERTION(i>=0 && i <3);
        return R2(at((i+1)%3),at((i+2)%3));}
      int EdgeOrientation(int i) const
        { return 2*(&at((i+1)%3) < &at((i+2)%3))-1;}

      R2 H(int i) const { ASSERTION(i>=0 && i <3);
      R2 E=Edge(i);return E.perp()/(2.*this->mesure());} // heigth 
      
      void Gradlambda(R2 * GradL) const
      {
	  GradL[1]= H(1);
	  GradL[2]= H(2);
	  GradL[0]= H(0);    // not -GradL[1]-GradL[2]: 1 ulp of difference, this expression is required for reproducible results
      }

      R2 n(int i) const    // unit exterior normal of the edge i (as n(i) of Tet, TriangleS, EdgeL)
      { ASSERTION(i>=0 && i <3);
        R2 E=Edge(i); return R2(E.y,-E.x)/E.norme(); }

  };
    
    class BoundaryEdge2: public GenericElement<DataSeg2>  
  {
  public: 
      BoundaryEdge2() {} // constructor empty for array
      
      
  };
    
    template<typename Mesh> void GSave2(FILE * ff,const Mesh & Th) ;
    
    class Mesh2 : public GenericMesh<Triangle2,BoundaryEdge2,Vertex2> 
    { 
    public:
	Mesh2(const char *); // 
	Mesh2(int nnv, int nnt, int nnbe, Vertex2 *vv, Triangle2 *tt, BoundaryEdge2 *bb);
	// Find(P,Phat,outside,tstart): the point location of the 2D mesh, defined in
	// Mesh2dn.cpp: starting triangle from a quadtree of the vertices (FQuadTree), walk, projection on the boundary, searchMethod modes.
	// It hides GenericMesh::Find (EF23::Find), which gives another triangle / projection for the points on an
	// edge or a vertex, and outside of the mesh.
	const Element * Find(R2 P, R2 & Phat, bool & outside, const Element * tstart=0) const;
	struct FindData;    // data of this search (built at the first call), defined in Mesh2dn.cpp
	int Save(const string & filename);
	//int Popen(const FILE *namestream);
	Mesh2(FILE *f);     
	void GSave(FILE * f) const { return GSave2<Mesh2>(f,*this);}
	void GRead(FILE * f);
	// number of the boundary edge on the edge e of the triangle k, or -1  (built with the mesh):
	// known from the two triangles of an internal boundary
	// edge, and the last boundary edge if the same edge is given several times.
	int BoundaryEdgeOfElement(int k,int e) const { return beofelement ? beofelement[3*k+e] : -1; }
	void BuildBoundaryEdgeOfElement();
	// Adjacency of the triangles (generic) and triangle of each boundary edge:
	// the boundary edges keep the vertex order given by the user, and
	// BoundaryElement(be,e) is the triangle where the edge has the orientation of the boundary edge if it
	// exists.  It hides GenericMesh::BuildAdj, which re-orients the boundary elements.
	void BuildAdj();
	~Mesh2();
    private:
	int *beofelement = nullptr;
	mutable FindData *finddata = nullptr;
	int load(const string & filename); 
	Mesh2(const Mesh2 &); // pas de construction par copie
	void operator=(const Mesh2 &);// pas affectation par copy 
    };

  // Box of the quadtree used by the point location (Mesh2::Find) when it is not the bounding box of the vertices.
  // A mesh built by splitting another one (trunc, splitmesh) uses the quadtree made during
  // the split, on the bounding box of the mesh it comes from; the vertex nearest to a point outside the mesh
  // (the start of the search), so the triangle returned and the use of rand(), depend on this box.  So
  // the tools which build such a mesh give this box (before the first Find on the mesh):
  //   SetFindBox(Th, Pmin, Pmax): the quadtree of FQuadTree(.., Pmin, Pmax, ..)
  //   SetFindQuadTreeBox(Th, cMin, cMax, coef): the box of an existing FQuadTree
  // (kept in a table of Mesh2dn.cpp, removed by the destructor of the mesh: no change of the class layout)
  void SetFindBox(const Mesh2 & Th, const R2 & Pmin, const R2 & Pmax);
  void SetFindQuadTreeBox(const Mesh2 & Th, const R2 & cMin, const R2 & cMax, double coef);

  template<> const int (* const GenericElement<DataTriangle2>::nvface)[3];
  template<> const int (* const GenericElement<DataTriangle2>::nvedge)[2];
  template<> const int (* const GenericElement<DataTriangle2>::nvadj)[2];
  template<> const int  GenericElement<DataTriangle2>::nitemdim[4];
    
}

#endif

