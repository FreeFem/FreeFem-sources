// -*- Mode : c++ -*-
//
// SUMMARY  :      
// USAGE    :        
// ORG      : 
// AUTHOR   : Frederic Hecht
// E-MAIL   : hecht@ann.jussieu.fr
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
 */

// Small declarations shared by the kernel: the array types RN_, RN, RNM_, RNMK_, RNMK, FindIn, sum, max, PlotValue.
// (The finite element spaces are GFESpace<Mesh>, FESpacen.hpp.)
#ifndef FESpace_h_
#define FESpace_h_
#include "FESpacen.hpp"

#include <cstdarg>

namespace  Fem2D {
  /*
// numbering of derivative 
enum operatortype { op_id=0,
   op_dx=1,op_dy=2,
   op_dxx=3,op_dyy=4,
   op_dyx=5,op_dxy=5,   
   op_dz=6,
   op_dzz=7,     
   op_dzx=8,op_dxz=8, 
   op_dzy=9,op_dyz=9   
   }; 
    
const int last_operatortype=10;
 

inline void initwhatd(bool *whatd,int k)
{
  for (int i=0;i<last_operatortype;i++)
    whatd[i]=false;    
  whatd[k]=true;
}
  */
typedef KN_<R> RN_;
typedef KN<R>  RN;
typedef KNM_<R> RNM_;
//typedef KNM<R>  RNM;
typedef KNMK_<R> RNMK_;
typedef KNMK<R>  RNMK;

void PlotValue(const RN_ & Viso,int  k0,const char * cmm);    // src/femlib/Drawing.cpp

inline int FindIn(int v,int *a,int n)
{
  for (int i=0;i<n;i++)
    if( v==a[i]) return i;
  return -1;
}


//  Methode boeuf 
//    on suppose que pour chaque elment fini
// on sait calculer 
//   un tableau de point x,y 
// les valeur de la fonction et des derives
// FB(RN_<R2> 
// i  =  df
// j  = [0 N[  (ou N est la dim de l'espace d'arrive N=3 
// k = 0,1,2   f,fx,fy 



template<class T>
inline int sum(const T ** l,int const T::*p,int n)
  {
    int r=0;
    for (int i=0;i<n;i++)
     r += l[i]->*p;
     return r;
  }
  
template<class T>
inline int max(const T ** l,int const T::*p,int n)
  {
    int r=0;
    for (int i=0;i<n;i++)
     r =Max( l[i]->*p,r);
     return r;
  }

}


#endif
