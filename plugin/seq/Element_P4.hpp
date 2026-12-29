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
// AUTHORS : ...
// E-MAIL  : ...

// Tables of the P4 Lagrange elements of Element_P4.cpp: the basis function i is
// prod_{j<4} (4*lambda_{nn[i][j]} - aa[i][j]) / ff[i].
// The file is included twice: after the class of the surface element (TypeOfFE_P4_S), and, with
// ELEMENT_P4_TABLES_2D defined, after the class of the element on triangles (TypeOfFE_P4_Mesh2).

#ifndef ELEMENT_P4_TABLES_2D
const int TypeOfFE_P4_S::nn[15][4] = {{0, 0, 0, 0}, {1, 1, 1, 1}, {2, 2, 2, 2}, {1, 1, 1, 2},
                                            {1, 1, 2, 2}, {1, 2, 2, 2}, {0, 2, 2, 2}, {0, 0, 2, 2},
                                            {0, 0, 0, 2}, {0, 0, 0, 1}, {0, 0, 1, 1}, {0, 1, 1, 1},
                                            {0, 1, 2, 2}, {0, 1, 1, 2}, {0, 0, 1, 2}};
const int TypeOfFE_P4_S::aa[15][4] = {{0, 1, 2, 3}, {0, 1, 2, 3}, {0, 1, 2, 3}, {0, 1, 2, 0},
                                            {0, 1, 0, 1}, {0, 0, 1, 2}, {0, 0, 1, 2}, {0, 1, 0, 1},
                                            {0, 1, 2, 0}, {0, 1, 2, 0}, {0, 1, 0, 1}, {0, 0, 1, 2},
                                            {0, 0, 0, 1}, {0, 0, 1, 0}, {0, 1, 0, 0}};
const int TypeOfFE_P4_S::ff[15] = {24, 24, 24, 6, 4, 6, 6, 4, 6, 6, 4, 6, 2, 2, 2};
const int TypeOfFE_P4_S::il[15] = {4, 0, 0, 0, 0, 0, 1, 2, 3, 3, 2, 1, 1, 1, 2};
const int TypeOfFE_P4_S::jl[15] = {0, 4, 0, 3, 2, 1, 0, 0, 0, 1, 2, 3, 1, 2, 1};
const int TypeOfFE_P4_S::kl[15] = {0, 0, 4, 1, 2, 3, 3, 2, 1, 0, 0, 0, 2, 1, 1};
#else
const int TypeOfFE_P4_Mesh2::nn[15][4] = {
  {0, 0, 0, 0}, {1, 1, 1, 1}, {2, 2, 2, 2}, {1, 1, 1, 2}, {1, 1, 2, 2},
  {1, 2, 2, 2}, {0, 2, 2, 2}, {0, 0, 2, 2}, {0, 0, 0, 2}, {0, 0, 0, 1},
  {0, 0, 1, 1}, {0, 1, 1, 1}, {0, 1, 2, 2}, {0, 1, 1, 2}, {0, 0, 1, 2}};
const int TypeOfFE_P4_Mesh2::aa[15][4] = {
  {0, 1, 2, 3}, {0, 1, 2, 3}, {0, 1, 2, 3}, {0, 1, 2, 0}, {0, 1, 0, 1},
  {0, 0, 1, 2}, {0, 0, 1, 2}, {0, 1, 0, 1}, {0, 1, 2, 0}, {0, 1, 2, 0},
  {0, 1, 0, 1}, {0, 0, 1, 2}, {0, 0, 0, 1}, {0, 0, 1, 0}, {0, 1, 0, 0}};
const int TypeOfFE_P4_Mesh2::ff[15] = {24, 24, 24, 6, 4, 6, 6, 4, 6, 6, 4, 6, 2, 2, 2};
// barycentric coordinates (times kp) of the nodes
const int TypeOfFE_P4_Mesh2::pp[3][15] = {{4, 0, 0, 0, 0, 0, 1, 2, 3, 3, 2, 1, 1, 1, 2},
                                          {0, 4, 0, 3, 2, 1, 0, 0, 0, 1, 2, 3, 1, 2, 1},
                                          {0, 0, 4, 1, 2, 3, 3, 2, 1, 0, 0, 0, 2, 1, 1}};
#endif
