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
// AUTHORS : Frederic Hecht
// E-MAIL  : frederic.hecht@sorbonne-universite.fr
// DATE    : Dec. 2007

/*
 Thank to the ARN () FF2A3 grant
 ref:ANR-07-CIS7-002-01
 */

#ifndef FREEFEMBAMG_H_
#define FREEFEMBAMG_H_

namespace bamg {
  extern void (*MeshIstreamErrorHandler)(ios &);
  class Triangles;
  class Geometry;
}



// the producers of a 2D mesh (Fem2D::Mesh2)
const Fem2D::Mesh2 *bamg2mesh2(const bamg::Geometry &Gh);// the mesh of buildmeshborder (src/fflib/lgmesh2tools.cpp)
const Fem2D::Mesh2 *BuildMesh2(Stack stack, E_BorderN const *const &b, bool justboundary, int nbvmax=0, bool Requiredboundary=true,
                               KNM<double> *pintern=nullptr, double alea=0,bool SplitEdgeWith2Boundary=false);
const Fem2D::Mesh2 *BuildMesh2(Stack stack, const  Fem2D::MeshL *pmshL , bool justboundary, int nbvmax=0, bool Requiredboundary=true,
                               KNM<double> *pintern=nullptr, double alea=0,bool SplitEdgeWith2Boundary=false);
const Fem2D::Mesh2 *BuildMeshBorder2(Stack stack, E_BorderN const *const &b);
const Fem2D::Mesh2 *buildmeshbamg2(string *const &s, int =0);

#endif //FREEFEMBAMG_H_
