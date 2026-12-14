/*!
 * \file 
 * 
 * \brief Exposed functions from lgmesh.cpp
 * 
 * 
 * \author Written by Antoine Le Hyaric
 * \author http://www.ljll.math.upmc.fr/lehyaric
 * \author Laboratoire Jacques-Louis Lions
 * \author Université Pierre et Marie Curie-Paris6, UMR 7598, Paris, F-75005 France
 * 
 * \copyright This file is part of Freefem++
 * 
 * \copyright Freefem++ is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as
 * published by the Free Software Foundation; either version 2.1 of
 * the License, or (at your option) any later version.
 * 
 * \copyright Freefem++ is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 * 
 * \copyright You should have received a copy of the GNU Lesser General Public
 * License along with Freefem++; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA
 * 
 * headeralh brief="Exposed functions from lgmesh.cpp" cpp default=0 dox freefem start=21/10/2013 upmc written
 */

  // <<Carre>> [[file:lgmesh.cpp::Carre]]
  Fem2D::Mesh * Carre_(int nx,int ny,Expression fx,Expression fy,Stack stack,int flags,KN_<long> lab,long reg=0,bool rmdup=false);
  Fem2D::Mesh* Carre(int nx,int ny,Expression fx,Expression fy,Stack stack,int flags,KN_<long> lab,long reg=0,bool rmdup=false);

  // The same producers building the generic 2D mesh (Fem2D::Mesh2): same vertices, triangles, boundary edges and
  // messages (src/fflib/lgmesh2tools.cpp)
  Fem2D::Mesh2 * Carre2_(int nx,int ny,Expression fx,Expression fy,Stack stack,int flags,KN_<long> lab,long reg=0,bool rmdup=false);
  Fem2D::Mesh2 * Carre2(int nx,int ny,Expression fx,Expression fy,Stack stack,int flags,KN_<long> lab,long reg=0,bool rmdup=false);
  const Fem2D::Mesh2 * ReadTriangulate2(string * const & s);
  const Fem2D::Mesh2 * Triangulate2(const KN_<double> & xx,const KN_<double> & yy);
  const Fem2D::Mesh2 * BuildMeshArray2(long nv,long nt,long nbe,const KNM_<double> & xyl,const KNM_<long> & nut,const KNM_<long> & nube);
  const Fem2D::Mesh2 * ReadMesh2(string * const & s);// readmesh: all the formats

  // TRANSITION (until the old 2D mesh is deleted; only for the tests which compare the two kernels).
  // The producers of a 2D mesh (square, buildmesh, readmesh, triangulate, vtkload, ...) build the generic mesh.  The
  // old producer of the same expression (same arguments) is kept as its twin: it is what is run when the result is
  // assigned to an old mesh,  meshold To = square(5,5);  or given to mesh2old( ):  trunc(mesh2old(square(5,5)),...).
  // The expression class of a producer derives from E_F0_OldMeshTwin (src/fflib/lgmesh3.hpp);
  // OldMeshTwinOf(e) is the old producer of the expression e, or 0 if e is not a producer.
  E_F0 * OldMeshTwinOf(const E_F0 * e);

/*!
 * Local Variables:
 * mode:c++
 * ispell-local-dictionary:"british"
 * coding:utf-8
 * End:
 */
