// ********** DO NOT REMOVE THIS BANNER **********
// ORIG-DATE:     Jan 2008
// -*- Mode : c++ -*-
//
// SUMMARY  : P0,P1,P2 lagrange 2D 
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

 Thank to the ARN   FF2A3 grant
 ref:ANR-07-CIS7-002-01 
 */


#include "PkLagrange.hpp"

// P0 

 namespace Fem2D {
class TypeOfFE_P0Lagrange2d : public  TypeOfFE_Lagrange<Mesh2> { 
public:  
  TypeOfFE_P0Lagrange2d(): TypeOfFE_Lagrange<Mesh2>(0) {  }
  void FB(const What_d whatd,const Mesh & Th,const Element & K,const RdHat &PHat, RNMK_ & val) const;
  virtual R operator()(const FElement & K,const  RdHat & PHat,const KN_<R> & u,int componante,int op) const ;
  
} ;



R TypeOfFE_P0Lagrange2d::operator()(const FElement & K,const  RdHat & PHat,const KN_<R> & u,int componante,int op) const
{ 
  R u0(u(K(0)));
  R r=0;
  if (op==0)
    r = u0;
  else  r=0;
  return r;
}

void TypeOfFE_P0Lagrange2d::FB(const What_d whatd,const Mesh & ,const Element & K,const RdHat & PHat,RNMK_ & val) const
{
  assert(val.N() >=1);
  assert(val.M()==1 );
  
  val=0; 
  RN_ f0(val('.',0,op_id)); 
  
  if (whatd & Fop_D0) 
    {
      f0[0] = 1;
    }
}


// P1 
class TypeOfFE_P1Lagrange2d : public  TypeOfFE_Lagrange<Mesh2> { 
public:  
  TypeOfFE_P1Lagrange2d(): TypeOfFE_Lagrange<Mesh2>(1) {  }
  void FB(const What_d whatd,const Mesh & Th,const Element & K,const RdHat &PHat, RNMK_ & val) const;
  virtual R operator()(const FElement & K,const  RdHat & PHat,const KN_<R> & u,int componante,int op) const ;
  
} ;



R TypeOfFE_P1Lagrange2d::operator()(const FElement & K,const  RdHat & PHat,const KN_<R> & u,int componante,int op) const
{ 
  R u0(u(K(0))), u1(u(K(1))), u2(u(K(2)));
  R r=0;
  if (op==0)
    {
      R l0=1-PHat.x-PHat.y,l1=PHat.x,l2=PHat.y; 
      r = u0*l0+u1*l1+l2*u2;
    }
  else if(op==op_dx || op==op_dy )
    { 
      const Element & T=K.T;
      R2 D[3];
      T.Gradlambda(D);
      if (op==op_dx)
	r =  D[0].x*u0 + D[1].x*u1 + D[2].x*u2;
      else 
	r =  D[0].y*u0 + D[1].y*u1 + D[2].y*u2 ;
    }
  //  cout << r << "\t";
  return r;
}

void TypeOfFE_P1Lagrange2d::FB(const What_d whatd,const Mesh & ,const Element & K,const RdHat & PHat,RNMK_ & val) const
{
  //  const Triangle & K(FE.T);
  
  R l[]={1.-PHat.x-PHat.y,PHat.x,PHat.y};    // same round-off as the old 2D elements
  
  assert(val.N() >=Element::nv);
  assert(val.M()==1 );
  
  val=0; 
  RN_ f0(val('.',0,op_id)); 
  
  if (whatd & Fop_D0) 
    {
      f0[0] = l[0];
      f0[1] = l[1];
      f0[2] = l[2];
    }
  if (whatd & Fop_D1)
    {
      R2 Dl[3];
      K.Gradlambda(Dl);
      if (whatd & Fop_dx) 
	{
	  RN_ f0x(val('.',0,op_dx)); 
	  f0x[0] = Dl[0].x;
	  f0x[1] = Dl[1].x;
	  f0x[2] = Dl[2].x;
	  
	}
      
      if (whatd & Fop_dy) {
	RN_ f0y(val('.',0,op_dy)); 
	f0y[0] = Dl[0].y;
	f0y[1] = Dl[1].y;
	f0y[2] = Dl[2].y;
      }

    }
}




class TypeOfFE_P2Lagrange2d : public  TypeOfFE_Lagrange<Mesh2>  { 
public:  
  typedef Mesh2 Mesh;
  typedef GFElement<Mesh2> FElement;
  TypeOfFE_P2Lagrange2d(): TypeOfFE_Lagrange<Mesh2>(2) {
    // plot: 3 subdivisions as the P2 element of the old 2D mesh (the generic default is the degree, 2)
    const_cast<int &>(this->nbsubdivision) = 3;
  }
  void FB(const What_d whatd,const Mesh & Th,const Mesh2::Element & K,const RdHat &PHat, RNMK_ & val) const;
  
} ;



void TypeOfFE_P2Lagrange2d::FB(const What_d whatd,const Mesh & ,const Element & K,const RdHat & PHat,RNMK_ & val) const
{ // body of the old 2D element, verbatim: same floating-point operations (and contractions)

  R2 A(K[0]), B(K[1]),C(K[2]);
  R l0=1-PHat.x-PHat.y,l1=PHat.x,l2=PHat.y;
  R l4_0=(4*l0-1),l4_1=(4*l1-1),l4_2=(4*l2-1);

  assert( val.N()>=6);
  assert(val.M()==1);

  val=0;
 if ((whatd & Fop_id))
  {
   RN_ f0(val('.',0,op_id));
  f0[0] = l0*(2*l0-1);
  f0[1] = l1*(2*l1-1);
  f0[2] = l2*(2*l2-1);
  f0[3] = 4*l1*l2; // oppose au sommet 0
  f0[4] = 4*l0*l2; // oppose au sommet 1
  f0[5] = 4*l1*l0; // oppose au sommet 3
  }
 if(  (whatd & Fop_dx) || (whatd & Fop_dy) || (whatd & Fop_dxx) || (whatd & Fop_dyy) ||  (whatd & Fop_dxy))
 {
   R2 Dl0(K.H(0)), Dl1(K.H(1)), Dl2(K.H(2));
  if ((whatd & Fop_dx))
  {
    RN_ f0x(val('.',0,op_dx));
  f0x[0] = Dl0.x*l4_0;
  f0x[1] = Dl1.x*l4_1;
  f0x[2] = Dl2.x*l4_2;
  f0x[3] = 4*(Dl1.x*l2 + Dl2.x*l1) ;
  f0x[4] = 4*(Dl2.x*l0 + Dl0.x*l2) ;
  f0x[5] = 4*(Dl0.x*l1 + Dl1.x*l0) ;
  }

 if ((whatd & Fop_dy))
  {
    RN_ f0y(val('.',0,op_dy));
  f0y[0] = Dl0.y*l4_0;
  f0y[1] = Dl1.y*l4_1;
  f0y[2] = Dl2.y*l4_2;
  f0y[3] = 4*(Dl1.y*l2 + Dl2.y*l1) ;
  f0y[4] = 4*(Dl2.y*l0 + Dl0.y*l2) ;
  f0y[5] = 4*(Dl0.y*l1 + Dl1.y*l0) ;
  }

 if ((whatd & Fop_dxx))
  {
    RN_ fxx(val('.',0,op_dxx));

    fxx[0] = 4*Dl0.x*Dl0.x;
    fxx[1] = 4*Dl1.x*Dl1.x;
    fxx[2] = 4*Dl2.x*Dl2.x;
    fxx[3] =  8*Dl1.x*Dl2.x;
    fxx[4] =  8*Dl0.x*Dl2.x;
    fxx[5] =  8*Dl0.x*Dl1.x;
  }

 if ((whatd & Fop_dyy))
  {
    RN_ fyy(val('.',0,op_dyy));
    fyy[0] = 4*Dl0.y*Dl0.y;
    fyy[1] = 4*Dl1.y*Dl1.y;
    fyy[2] = 4*Dl2.y*Dl2.y;
    fyy[3] =  8*Dl1.y*Dl2.y;
    fyy[4] =  8*Dl0.y*Dl2.y;
    fyy[5] =  8*Dl0.y*Dl1.y;
  }
 if ((whatd & Fop_dxy))
  {
    assert(val.K()>op_dxy);
    RN_ fxy(val('.',0,op_dxy));

    fxy[0] = 4*Dl0.x*Dl0.y;
    fxy[1] = 4*Dl1.x*Dl1.y;
    fxy[2] = 4*Dl2.x*Dl2.y;
    fxy[3] =  4*(Dl1.x*Dl2.y + Dl1.y*Dl2.x);
    fxy[4] =  4*(Dl0.x*Dl2.y + Dl0.y*Dl2.x);
    fxy[5] =  4*(Dl0.x*Dl1.y + Dl0.y*Dl1.x);
  }

 }

}



static TypeOfFE_P0Lagrange2d  P0_2d;
GTypeOfFE<Mesh2> & P0Lagrange2d(P0_2d);

static TypeOfFE_P1Lagrange2d  P1_2d;
GTypeOfFE<Mesh2> & P1Lagrange2d(P1_2d);

static TypeOfFE_P2Lagrange2d  P2_2d;
GTypeOfFE<Mesh2> & P2Lagrange2d(P2_2d);




// discontinuous Lagrange elements and constants on edges / vertices, from the generic templates
// (same definitions as for MeshS in P012_3dSurf.cpp)
// P1dc with the formulas of the old 2D P1dc (TypeOfFE_P1ttdc of Element_RT.cpp), verbatim: the generic
// TypeOfFE_LagrangeDC gives the same functions with other floating-point operations (1 ulp of difference)
class TypeOfFE_P1dcOld2d : public TypeOfFE_LagrangeDC<Mesh2> {
public:
    typedef GFElement<Mesh2> FElement;
    TypeOfFE_P1dcOld2d(double ccshrink) : TypeOfFE_LagrangeDC<Mesh2>(1,ccshrink) {}
    void FB(const What_d whatd,const Mesh & Th,const Element & K,const RdHat &PHat1, RNMK_ & val) const;
    virtual R operator()(const FElement & K,const  RdHat & P1Hat,const KN_<R> & u,int componante,int op) const ;
};
R TypeOfFE_P1dcOld2d::operator()(const FElement & K,const  RdHat & P1Hat,const KN_<R> & u,int componante,int op) const
{ 

  R2 PHat=Shrink1(P1Hat);  
  R u0(u(K(0))), u1(u(K(1))), u2(u(K(2)));
  R r=0;
  if (op==0)
    {
      R l0=1-PHat.x-PHat.y,l1=PHat.x,l2=PHat.y; 
      r = u0*l0+u1*l1+l2*u2;
    }
   else
    { 
       const Element & T=K.T;
       R2 D0 = T.H(0)*cshrink1 , D1 = T.H(1)*cshrink1  , D2 = T.H(2)*cshrink1 ;
       if (op==1)
         r =  D0.x*u0 + D1.x*u1 + D2.x*u2 ;
        else if (op==2)
         r =  D0.y*u0 + D1.y*u1 + D2.y*u2 ;
    }
 //  cout << r << "\t";
   return r;
}
void TypeOfFE_P1dcOld2d::FB(const What_d whatd,const Mesh & ,const Element & K,const RdHat & PHat1,RNMK_ & val) const
{
  R2 P=Shrink1(PHat1);  
   
  //  const Triangle & K(FE.T);
  R2 A(K[0]), B(K[1]),C(K[2]);
  R l0=1-P.x-P.y,l1=P.x,l2=P.y; 
  
  assert(val.N() >=3);
  assert(val.M()==1 );
  //  assert(val.K()==3 );
  
  val=0; 
  RN_ f0(val('.',0,op_id)); 
  
  if ((whatd & Fop_id)) 
   {
     f0[0] = l0;
    f0[1] = l1;
    f0[2] = l2;}
 if ((whatd & Fop_dx) || (whatd & Fop_dy))
  {
  R2 Dl0(K.H(0)*cshrink1), Dl1(K.H(1)*cshrink1), Dl2(K.H(2)*cshrink1);
  
  if ((whatd & Fop_dx)) 
   {
    RN_ f0x(val('.',0,op_dx)); 
   f0x[0] = Dl0.x;
   f0x[1] = Dl1.x;
   f0x[2] = Dl2.x;
  }
  
  if ((whatd & Fop_dy)) {
    RN_ f0y(val('.',0,op_dy)); 
   f0y[0] = Dl0.y;
   f0y[1] = Dl1.y;
   f0y[2] = Dl2.y;
  }
  }
}
static TypeOfFE_P1dcOld2d  P1dc_2d(1e-4);    // same shrink as the old 2D P1dc
// P2dc with the local numbering of the dof of the old 2D P2dc: the 3 vertices then the middles of the edges
// 0, 1, 2 (the generic TypeOfFE_LagrangeDC numbers the points in the lexicographic order of the simplex)
class TypeOfFE_P2dcOld2d : public TypeOfFE_LagrangeDC<Mesh2> {
public:
    void FB(const What_d whatd,const Mesh & Th,const Element & K,const RdHat &PHat1, RNMK_ & val) const;
    TypeOfFE_P2dcOld2d(double ccshrink) : TypeOfFE_LagrangeDC<Mesh2>(2,ccshrink)
    {
        // plot: 3 subdivisions as the P2dc element of the old 2D mesh (the generic default is the degree, 2)
        const_cast<int &>(this->nbsubdivision) = 3;
        const int n=6, kk=2;
        const int perm[n]={0,3,5,4,2,1}; // new dof i = generic dof perm[i]
        ffassert(this->NbDoF==n);
        KN<RdHat> Pt(n);
        vector<double> ml1(ml),mc1(mc);
        vector<int> mi1(mi);
        for(int i=0;i<n;++i) Pt[i]=this->PtInterpolation[perm[i]];
        for(int i=0;i<n;++i)
        {
            this->PtInterpolation[i]=Pt[i];
            for(int j=0;j<kk;++j)
            {
                ml[kk*i+j]=ml1[kk*perm[i]+j];
                mc[kk*i+j]=mc1[kk*perm[i]+j];
                mi[kk*i+j]=mi1[kk*perm[i]+j];
            }
        }
    }
};
// the formulas of the old 2D P2dc (TypeOfFE_P2ttdc of Element_RT.cpp), verbatim
void TypeOfFE_P2dcOld2d::FB(const What_d whatd,const Mesh & ,const Element & K,const RdHat & PHat1,RNMK_ & val) const
{
    R2 P=Shrink1(PHat1);  
   
//  const Triangle & K(FE.T);
  R2 A(K[0]), B(K[1]),C(K[2]);
  R l0=1-P.x-P.y,l1=P.x,l2=P.y; 
  R l4_0=(4*l0-1),l4_1=(4*l1-1),l4_2=(4*l2-1); 
  
//  assert(FE.N == 1);  
  assert( val.N()>=6);
  assert(val.M()==1);
//  assert(val.K()==3 );
  
  val=0; 
// --     
 if ((whatd & Fop_id))
  {
   RN_ f0(val('.',0,op_id)); 
  f0[0] = l0*(2*l0-1);
  f0[1] = l1*(2*l1-1);
  f0[2] = l2*(2*l2-1);
  f0[3] = 4*l1*l2; // oppose au sommet 0
  f0[4] = 4*l0*l2; // oppose au sommet 1
  f0[5] = 4*l1*l0; // oppose au sommet 3
  }
 if(  (whatd & Fop_dx) || (whatd & Fop_dy) || (whatd & Fop_dxx) || (whatd & Fop_dyy) ||  (whatd & Fop_dxy))
 {
   R2 Dl0(K.H(0)*cshrink1), Dl1(K.H(1)*cshrink1), Dl2(K.H(2)*cshrink1);
  if ((whatd & Fop_dx))
  {
    RN_ f0x(val('.',0,op_dx)); 
  f0x[0] = Dl0.x*l4_0;
  f0x[1] = Dl1.x*l4_1;
  f0x[2] = Dl2.x*l4_2;
  f0x[3] = 4*(Dl1.x*l2 + Dl2.x*l1) ;
  f0x[4] = 4*(Dl2.x*l0 + Dl0.x*l2) ;
  f0x[5] = 4*(Dl0.x*l1 + Dl1.x*l0) ;
  }

 if ((whatd & Fop_dy))
  {  
    RN_ f0y(val('.',0,op_dy)); 
  f0y[0] = Dl0.y*l4_0;
  f0y[1] = Dl1.y*l4_1;
  f0y[2] = Dl2.y*l4_2;
  f0y[3] = 4*(Dl1.y*l2 + Dl2.y*l1) ;
  f0y[4] = 4*(Dl2.y*l0 + Dl0.y*l2) ;
  f0y[5] = 4*(Dl0.y*l1 + Dl1.y*l0) ;
  }
 
 if ((whatd & Fop_dxx))
  {  
    RN_ fxx(val('.',0,op_dxx)); 

    fxx[0] = 4*Dl0.x*Dl0.x;
    fxx[1] = 4*Dl1.x*Dl1.x;
    fxx[2] = 4*Dl2.x*Dl2.x;
    fxx[3] =  8*Dl1.x*Dl2.x;
    fxx[4] =  8*Dl0.x*Dl2.x;
    fxx[5] =  8*Dl0.x*Dl1.x;
  }

 if ((whatd & Fop_dyy))
  {  
    RN_ fyy(val('.',0,op_dyy)); 
    fyy[0] = 4*Dl0.y*Dl0.y;
    fyy[1] = 4*Dl1.y*Dl1.y;
    fyy[2] = 4*Dl2.y*Dl2.y;
    fyy[3] =  8*Dl1.y*Dl2.y;
    fyy[4] =  8*Dl0.y*Dl2.y;
    fyy[5] =  8*Dl0.y*Dl1.y;
  }
 if ((whatd & Fop_dxy))
  {  
    assert(val.K()>op_dxy);
    RN_ fxy(val('.',0,op_dxy)); 
  
    fxy[0] = 4*Dl0.x*Dl0.y;
    fxy[1] = 4*Dl1.x*Dl1.y;
    fxy[2] = 4*Dl2.x*Dl2.y;
    fxy[3] =  4*(Dl1.x*Dl2.y + Dl1.y*Dl2.x);
    fxy[4] =  4*(Dl0.x*Dl2.y + Dl0.y*Dl2.x);
    fxy[5] =  4*(Dl0.x*Dl1.y + Dl0.y*Dl1.x);
  }
 
 }
 
}
static TypeOfFE_P2dcOld2d  P2dc_2d(1e-4);    // same shrink as the old 2D P2dc
static TypeOfFE_LagrangeDC<Mesh2>  P3dc_2d(3,0.001);
static TypeOfFE_LagrangeDC<Mesh2>  P4dc_2d(4,0.001);
// P0edge: the generic element, with the number of subdivisions for plot of the P0edge element of the old 2D mesh (3)
class TypeOfFE_P0EdgeOld2d : public TypeOfFE_ConstDC<Mesh2> {
public:
    TypeOfFE_P0EdgeOld2d() : TypeOfFE_ConstDC<Mesh2>(1,2)
    {
        const_cast<int &>(this->nbsubdivision) = 3;
    }
};
static TypeOfFE_P0EdgeOld2d  P0Edge_2d;
static TypeOfFE_ConstDC<Mesh2>  P0Edgedc_2d(1,1);
static TypeOfFE_ConstDC<Mesh2>  P0VF_2d(3,2);
static TypeOfFE_ConstDC<Mesh2>  P0VFdc_2d(3,1);
GTypeOfFE<Mesh2> & G_P1dc_2d(P1dc_2d);
GTypeOfFE<Mesh2> & G_P2dc_2d(P2dc_2d);
GTypeOfFE<Mesh2> & G_P3dc_2d(P3dc_2d);
GTypeOfFE<Mesh2> & G_P4dc_2d(P4dc_2d);
GTypeOfFE<Mesh2> & G_P0Edge_2d(P0Edge_2d);
GTypeOfFE<Mesh2> & G_P0Edgedc_2d(P0Edgedc_2d);
GTypeOfFE<Mesh2> & G_P0VF_2d(P0VF_2d);
GTypeOfFE<Mesh2> & G_P0VFdc_2d(P0VFdc_2d);


// ---- P1b on the generic 2D mesh (same definition as the old 2D element) ----

  class TypeOfFE_P1b_Mesh2 : public TypeOfFE_Lagrange< Mesh2 > {
   public:
    typedef Mesh2 Mesh;
    typedef Mesh2::Element Element;
    typedef GFElement< Mesh2 > FElement;
    TypeOfFE_P1b_Mesh2( ) : TypeOfFE_Lagrange< Mesh2 >(-1) {
      const_cast< int & >(this->nbsubdivision) = 1;    // as the old 2D element
    }
    void FB(const What_d whatd, const Mesh &Th, const Element &K, const RdHat &PHat, RNMK_ &val) const;
  };

  void TypeOfFE_P1b_Mesh2::FB(const What_d whatd, const Mesh &, const Element &K, const RdHat &PHat, RNMK_ &val) const { // body of the old 2D element, verbatim: same floating-point operations (and contractions)

  R2 A(K[0]), B(K[1]),C(K[2]);
  R l0=1-PHat.x-PHat.y, l1=PHat.x, l2=PHat.y, lb=l0*l1*l2*9.;

  assert(val.N() >=4);
  assert(val.M()==1 );

  val=0;
  RN_ f0(val('.',0,op_id));

  if ((whatd & Fop_id))
   {
    f0[0] = l0-lb;
    f0[1] = l1-lb;
    f0[2] = l2-lb;
    f0[3] = 3.*lb;
   }
  if(  (whatd & Fop_dx) || (whatd & Fop_dy) || (whatd & Fop_dxx) || (whatd & Fop_dyy) ||  (whatd & Fop_dxy))
 {
  R2 Dl0(K.H(0)), Dl1(K.H(1)), Dl2(K.H(2)),
     Dlb((Dl0*l1*l2+Dl1*l0*l2+Dl2*l0*l1)*9.);

  if ((whatd & Fop_dx))
   {
    RN_ f0x(val('.',0,op_dx));
   f0x[0] = Dl0.x-Dlb.x;
   f0x[1] = Dl1.x-Dlb.x;
   f0x[2] = Dl2.x-Dlb.x;
   f0x[3] = 3.*Dlb.x;
  }

  if ((whatd & Fop_dy)) {
    RN_ f0y(val('.',0,op_dy));
   f0y[0] = Dl0.y-Dlb.y;
   f0y[1] = Dl1.y-Dlb.y;
   f0y[2] = Dl2.y-Dlb.y;
   f0y[3] = 3.*Dlb.y;
  }
 if ((whatd & Fop_dxx))
  {
    RN_ fxx(val('.',0,op_dxx));
    R lbdxx= 18*((Dl0.x*Dl1.x)*l2+(Dl1.x*Dl2.x)*l0+(Dl2.x*Dl0.x)*l1);
    fxx[0] = -lbdxx;
    fxx[1] = -lbdxx;
    fxx[2] = -lbdxx;
    fxx[3] = 3*lbdxx;
  }

 if ((whatd & Fop_dyy))
  {
    RN_ fyy(val('.',0,op_dyy));
    R lbdyy= 18*((Dl0.y*Dl1.y)*l2+(Dl1.y*Dl2.y)*l0+(Dl2.y*Dl0.y)*l1);

    fyy[0] =  -lbdyy;
    fyy[1] =  -lbdyy;
    fyy[2] =  -lbdyy;
    fyy[3] =  3*lbdyy;
  }
 if ((whatd & Fop_dxy))
  {
    assert(val.K()>op_dxy);
    RN_ fxy(val('.',0,op_dxy));
    R lbdxy= 9*((Dl0.x*Dl1.y+ Dl0.y*Dl1.x)*l2+(Dl1.x*Dl2.y+Dl1.y*Dl2.x)*l0+(Dl2.x*Dl0.y+Dl2.y*Dl0.x)*l1);
    fxy[0] = -lbdxy;
    fxy[1] = -lbdxy;
    fxy[2] = -lbdxy;
    fxy[3] = +3*lbdxy;
  }
  }

}

  static TypeOfFE_P1b_Mesh2 P1b_Mesh2;

// ---- P1nc on the generic 2D mesh (same definition as the old 2D element) ----

  class TypeOfFE_P1nc_Mesh2 : public TypeOfFE_Lagrange< Mesh2 > {
   public:
    typedef Mesh2 Mesh;
    typedef Mesh2::Element Element;
    typedef GFElement< Mesh2 > FElement;
    // (-1,2): one dof per edge, interpolation at the middle of the edges
    TypeOfFE_P1nc_Mesh2( ) : TypeOfFE_Lagrange< Mesh2 >(-1, 2) {
      const_cast< int & >(this->nbsubdivision) = 1;    // as the old 2D element
    }
    void FB(const What_d whatd, const Mesh &Th, const Element &K, const RdHat &PHat, RNMK_ &val) const;
  };

  void TypeOfFE_P1nc_Mesh2::FB(const What_d whatd, const Mesh &, const Element &K, const RdHat &PHat, RNMK_ &val) const { // body of the old 2D element, verbatim: same floating-point operations (and contractions)

  //  const Triangle & K(FE.T);
  R2 A(K[0]), B(K[1]),C(K[2]);
  //  l1(  cshrink1*(cshrink*((1,0)-G)+G)-G)+G  = 1
  R l0=1-PHat.x-PHat.y,l1=PHat.x,l2=PHat.y; 
  
  assert(val.N() >=3);
  assert(val.M()==1 );
  // assert(val.K()==3 );
  
  val=0; 
  if ((whatd & Fop_id))
   {
  RN_ f0(val('.',0,0)); 
  f0[0] = 1-l0*2;  
  f0[1] = 1-l1*2;
  f0[2] = 1-l2*2;
  }
  if ((whatd & Fop_dx) || (whatd & Fop_dy) )
   {
    R2 Dl0(K.H(0)), Dl1(K.H(1)), Dl2(K.H(2));
    if ((whatd & Fop_dx)) 
      {
      RN_ f0x(val('.',0,op_dx)); 
      f0x[0] = -Dl0.x*2;
      f0x[1] = -Dl1.x*2;
      f0x[2] = -Dl2.x*2;
      }
    if ((whatd & Fop_dy)) 
     {  
     RN_ f0y(val('.',0,op_dy)); 
     f0y[0] = -Dl0.y*2;
     f0y[1] = -Dl1.y*2;
     f0y[2] = -Dl2.y*2;
     }
   }
}

  static TypeOfFE_P1nc_Mesh2 P1nc_Mesh2;

// ---- P2b on the generic 2D mesh (same definition as the old 2D element) ----

  class TypeOfFE_P2b_Mesh2 : public TypeOfFE_Lagrange< Mesh2 > {
   public:
    typedef Mesh2 Mesh;
    typedef Mesh2::Element Element;
    typedef GFElement< Mesh2 > FElement;
    TypeOfFE_P2b_Mesh2( ) : TypeOfFE_Lagrange< Mesh2 >(-2) {
      const_cast< int & >(this->nbsubdivision) = 3;    // as the old 2D element
    }
    void FB(const What_d whatd, const Mesh &Th, const Element &K, const RdHat &PHat, RNMK_ &val) const;
  };

  void TypeOfFE_P2b_Mesh2::FB(const What_d whatd, const Mesh &, const Element &K, const RdHat &PHat, RNMK_ &val) const { // body of the old 2D element, verbatim: same floating-point operations (and contractions)

  R2 A(K[0]), B(K[1]),C(K[2]);
  R l0=1-PHat.x-PHat.y,l1=PHat.x,l2=PHat.y,lb=l0*l1*l2*3.;
  R l4_0=(4*l0-1),l4_1=(4*l1-1),l4_2=(4*l2-1);

  assert( val.N()>=7);
  assert(val.M()==1);

  val=0;
 if ((whatd & Fop_id))
  {
   R lb4=lb*4;
   RN_ f0(val('.',0,op_id));
  f0[0] = l0*(2*l0-1)+lb;
  f0[1] = l1*(2*l1-1)+lb;
  f0[2] = l2*(2*l2-1)+lb;
  f0[3] = 4*l1*l2-lb4; // oppose au sommet 0
  f0[4] = 4*l0*l2-lb4; // oppose au sommet 1
  f0[5] = 4*l1*l0-lb4; // oppose au sommet 3
  f0[6] = 9*lb;

  }
 if(  (whatd & Fop_dx) || (whatd & Fop_dy) || (whatd & Fop_dxx) || (whatd & Fop_dyy) ||  (whatd & Fop_dxy))
 {
   R2 Dl0(K.H(0)), Dl1(K.H(1)), Dl2(K.H(2)),     Dlb((Dl0*l1*l2+Dl1*l0*l2+Dl2*l0*l1)*3.),
    Dlb4(Dlb*4.);

  if ((whatd & Fop_dx))
  {
    RN_ f0x(val('.',0,op_dx));
  f0x[0] = Dl0.x*l4_0 +Dlb.x;
  f0x[1] = Dl1.x*l4_1 +Dlb.x;
  f0x[2] = Dl2.x*l4_2 +Dlb.x;
  f0x[3] = 4*(Dl1.x*l2 + Dl2.x*l1) -Dlb4.x;
  f0x[4] = 4*(Dl2.x*l0 + Dl0.x*l2) -Dlb4.x;
  f0x[5] = 4*(Dl0.x*l1 + Dl1.x*l0) -Dlb4.x;
  f0x[6] = 9.*Dlb.x;
  }

 if ((whatd & Fop_dy))
  {
   RN_ f0y(val('.',0,op_dy));
  f0y[0] = Dl0.y*l4_0  +Dlb.y;
  f0y[1] = Dl1.y*l4_1  +Dlb.y;
  f0y[2] = Dl2.y*l4_2  +Dlb.y;
  f0y[3] = 4*(Dl1.y*l2 + Dl2.y*l1)  -Dlb4.y;
  f0y[4] = 4*(Dl2.y*l0 + Dl0.y*l2)  -Dlb4.y;
  f0y[5] = 4*(Dl0.y*l1 + Dl1.y*l0)  -Dlb4.y;
  f0y[6] = 9*Dlb.y;

  }

 if ((whatd & Fop_dxx))
  {
    RN_ fxx(val('.',0,op_dxx));
    R lbdxx= 6*((Dl0.x*Dl1.x)*l2+(Dl1.x*Dl2.x)*l0+(Dl2.x*Dl0.x)*l1);
    R lbd4xx= 4*lbdxx;

    fxx[0] = 4*Dl0.x*Dl0.x  + lbdxx;
    fxx[1] = 4*Dl1.x*Dl1.x  + lbdxx;;
    fxx[2] = 4*Dl2.x*Dl2.x  + lbdxx;;
    fxx[3] = 8*Dl1.x*Dl2.x  - lbd4xx;
    fxx[4] = 8*Dl0.x*Dl2.x  - lbd4xx;
    fxx[5] = 8*Dl0.x*Dl1.x  - lbd4xx;
    fxx[6] = 9*lbdxx;
      }

 if ((whatd & Fop_dyy))
  {
    RN_ fyy(val('.',0,op_dyy));
    R lbdyy= 6*((Dl0.y*Dl1.y)*l2+(Dl1.y*Dl2.y)*l0+(Dl2.y*Dl0.y)*l1);
    R lbd4yy= lbdyy*4;

    fyy[0] = 4*Dl0.y*Dl0.y + lbdyy;
    fyy[1] = 4*Dl1.y*Dl1.y + lbdyy;
    fyy[2] = 4*Dl2.y*Dl2.y + lbdyy;
    fyy[3] = 8*Dl1.y*Dl2.y - lbd4yy;
    fyy[4] = 8*Dl0.y*Dl2.y - lbd4yy;
    fyy[5] = 8*Dl0.y*Dl1.y - lbd4yy;
    fyy[6] = 9*lbdyy;

  }
 if ((whatd & Fop_dxy))
  {
    assert(val.K()>op_dxy);
    RN_ fxy(val('.',0,op_dxy));
    R lbdxy= 3*((Dl0.x*Dl1.y+ Dl0.y*Dl1.x)*l2+(Dl1.x*Dl2.y+Dl1.y*Dl2.x)*l0+(Dl2.x*Dl0.y+Dl2.y*Dl0.x)*l1);
    R lbd4xy= lbdxy*4;

    fxy[0] = 4*Dl0.x*Dl0.y + lbdxy;
    fxy[1] = 4*Dl1.x*Dl1.y + lbdxy;
    fxy[2] = 4*Dl2.x*Dl2.y + lbdxy;
    fxy[3] =  4*(Dl1.x*Dl2.y + Dl1.y*Dl2.x) - lbd4xy;
    fxy[4] =  4*(Dl0.x*Dl2.y + Dl0.y*Dl2.x) - lbd4xy;
    fxy[5] =  4*(Dl0.x*Dl1.y + Dl0.y*Dl1.x) - lbd4xy;
    fxy[6] =  9.*lbdxy;
  }

 }

}

  static TypeOfFE_P2b_Mesh2 P2b_Mesh2;

// ---- P2h on the generic 2D mesh (same definition as the old 2D element) ----

  class TypeOfFE_P2h_Mesh2 : public GTypeOfFE< Mesh2 > {
   public:
    typedef Mesh2 Mesh;
    typedef Mesh2::Element Element;
    typedef GFElement< Mesh2 > FElement;
    static int dfon[];

    // 1 component, 4 subdivisions for the plot (as the old 2D element), invariant interpolation, continuous
    TypeOfFE_P2h_Mesh2( ) : GTypeOfFE< Mesh2 >(dfon, 1, 4, true, false) {
      const R2 Pt[] = {R2(0.5, 0.5), R2(0.0, 0.5), R2(0.5, 0.0)};    // middle of the edges
      for (int i = 0; i < 3; ++i) {
        this->PtInterpolation[i] = Pt[i];
        this->pInterpolation[i] = i;
        this->cInterpolation[i] = 0;
        this->dofInterpolation[i] = i;
        this->coefInterpolation[i] = 1.;
      }
    }
    void FB(const What_d whatd, const Mesh &Th, const Element &K, const RdHat &PHat, RNMK_ &val) const;
  };

  int TypeOfFE_P2h_Mesh2::dfon[] = {0, 1, 0, 0};    // dof per vertex, edge, face, volume

  void TypeOfFE_P2h_Mesh2::FB(const What_d whatd, const Mesh &, const Element &K, const RdHat &PHat, RNMK_ &val) const { // body of the old 2D element, verbatim: same floating-point operations (and contractions)

  R2 A(K[0]), B(K[1]),C(K[2]);
  R l0=1-PHat.x-PHat.y,l1=PHat.x,l2=PHat.y; 
  //  R l4_0=(4*l0-1),l4_1=(4*l1-1),l4_2=(4*l2-1); 
  
  assert( val.N()>=3);
  assert(val.M()==1);
  
  val=0; 
// --     
 if ((whatd & Fop_id))
  {
   RN_ f0(val('.',0,op_id)); 
  f0[0] = 4*l1*l2; // oppose au sommet 0
  f0[1] = 4*l0*l2; // oppose au sommet 1
  f0[2] = 4*l1*l0; // oppose au sommet 3
  }
 if(  (whatd & Fop_dx) || (whatd & Fop_dy) || (whatd & Fop_dxx) || (whatd & Fop_dyy) ||  (whatd & Fop_dxy))
 {
   R2 Dl0(K.H(0)), Dl1(K.H(1)), Dl2(K.H(2));
  if ((whatd & Fop_dx))
  {
    RN_ f0x(val('.',0,op_dx)); 
  f0x[0] = 4*(Dl1.x*l2 + Dl2.x*l1) ;
  f0x[1] = 4*(Dl2.x*l0 + Dl0.x*l2) ;
  f0x[2] = 4*(Dl0.x*l1 + Dl1.x*l0) ;
  }

 if ((whatd & Fop_dy))
  {  
    RN_ f0y(val('.',0,op_dy)); 
  f0y[0] = 4*(Dl1.y*l2 + Dl2.y*l1) ;
  f0y[1] = 4*(Dl2.y*l0 + Dl0.y*l2) ;
  f0y[2] = 4*(Dl0.y*l1 + Dl1.y*l0) ;
  }
 
 if ((whatd & Fop_dxx))
  {  
    RN_ fxx(val('.',0,op_dxx)); 

    fxx[0] =  8*Dl1.x*Dl2.x;
    fxx[1] =  8*Dl0.x*Dl2.x;
    fxx[2] =  8*Dl0.x*Dl1.x;
  }

 if ((whatd & Fop_dyy))
  {  
    RN_ fyy(val('.',0,op_dyy)); 
    fyy[0] =  8*Dl1.y*Dl2.y;
    fyy[1] =  8*Dl0.y*Dl2.y;
    fyy[2] =  8*Dl0.y*Dl1.y;
  }
 if ((whatd & Fop_dxy))
  {  
    assert(val.K()>op_dxy);
    RN_ fxy(val('.',0,op_dxy)); 
  
    fxy[0] =  4*(Dl1.x*Dl2.y + Dl1.y*Dl2.x);
    fxy[1] =  4*(Dl0.x*Dl2.y + Dl0.y*Dl2.x);
    fxy[2] =  4*(Dl0.x*Dl1.y + Dl0.y*Dl1.x);
  }
 
 }
 
}

  static TypeOfFE_P2h_Mesh2 P2h_Mesh2;

// ---- RT0 on the generic 2D mesh (same definition as the old 2D element) ----

  class TypeOfFE_RT0_Mesh2 : public GTypeOfFE< Mesh2 > {
   public:
    typedef Mesh2 Mesh;
    typedef Mesh2::Element Element;
    typedef GFElement< Mesh2 > FElement;
    static int dfon[];
    static const int d = Mesh::Rd::d;

    TypeOfFE_RT0_Mesh2( );
    void FB(const What_d whatd, const Mesh &Th, const Element &K, const RdHat &PHat, RNMK_ &val) const;
    void set(const Mesh &Th, const Element &K, InterpolationMatrix< RdHat > &M, int ocoef, int odf, int *nump) const;
  };

  int TypeOfFE_RT0_Mesh2::dfon[] = {0, 1, 0, 0};    // dof per vertex, edge, face, volume

  TypeOfFE_RT0_Mesh2::TypeOfFE_RT0_Mesh2( ) : GTypeOfFE< Mesh2 >(dfon, d, 1, 3 * 2, 3, false, true) {
    R2 Pt[] = {R2(0.5, 0.5), R2(0.0, 0.5), R2(0.5, 0.0)};    // middle of the edges

    for (int i = 0; i < 3; ++i) this->PtInterpolation[i] = Pt[i];
    int i = 0;
    for (int e = 0; e < 3; e++)
      for (int c = 0; c < 2; c++, i++) {
        this->pInterpolation[i] = e;
        this->cInterpolation[i] = c;
        this->dofInterpolation[i] = e;
        this->coefInterpolation[i] = 0.;
      }
  }

  void TypeOfFE_RT0_Mesh2::set(const Mesh &Th, const Element &K, InterpolationMatrix< RdHat > &M, int ocoef, int odf, int *nump) const {
    int i = ocoef;
    for (int e = 0; e < 3; e++) {
      R2 E(K.Edge(e));
      R signe = K.EdgeOrientation(e);
      M.coef[i++] = signe * E.y;    // signe * |e| * exterior normal
      M.coef[i++] = -signe * E.x;
    }
  }

  void TypeOfFE_RT0_Mesh2::FB(const What_d whatd, const Mesh &Th, const Element &K, const RdHat &PHat, RNMK_ &val) const { // body of the old 2D element, verbatim: same floating-point operations (and contractions)
 //  
//  const Triangle & K(FE.T);
  R2 P(K(PHat));
  R2 A(K[0]), B(K[1]),C(K[2]);
  // R l0=1-P.x-P.y,l1=P.x,l2=P.y; 
 // R2 Dl0(K.H(0)), Dl1(K.H(1)), Dl2(K.H(2));
  assert(val.N() >=3);
  assert(val.M()==2 );
//  assert(val.K()==3 );
  val=0;     
  R a=1./(2*K.mesure());
  R a0=   K.EdgeOrientation(0) * a ;
  R a1=   K.EdgeOrientation(1) * a  ;
  R a2=   K.EdgeOrientation(2) * a ;
 // if (Th(K)< 2) cout << Th(K) << " " <<  A << " "  << B << " " << C << "; " <<  a0 << " " << a1 << " "<< a2 << endl;;

  //  ------------
  if ((whatd & Fop_id))
   {
   assert(val.K()>op_id);
  RN_ f0(val('.',0,0)); 
  RN_ f1(val('.',1,0)); 
  f0[0] = (P.x-A.x)*a0;
  f1[0] = (P.y-A.y)*a0;
  
  f0[1] = (P.x-B.x)*a1;
  f1[1] = (P.y-B.y)*a1;
  
  f0[2] = (P.x-C.x)*a2;
  f1[2] = (P.y-C.y)*a2;
  }
  // ----------------
  // BUG dans RT correct FH le 17 sept 2002 
  //  dx [x,y] = [1,0] et non [1,1]
  //  dy [x,y] = [0,1] et non [1,1] 
  // -------------------------------------
    if ((whatd & Fop_dx))
   {
   assert(val.K()>op_dx);
   val(0,0,op_dx) =  a0;  
   val(1,0,op_dx) =  a1;  
   val(2,0,op_dx) =  a2; 
  } 
    if ((whatd & Fop_dy))
   {
    assert(val.K()>op_dy);
    val(0,1,op_dy) =  a0;  
    val(1,1,op_dy) =  a1;  
    val(2,1,op_dy) =  a2;  
  }
}

  static TypeOfFE_RT0_Mesh2 RT0_Mesh2;

// ---- RT0Ortho on the generic 2D mesh (same definition as the old 2D element) ----

  class TypeOfFE_RT0Ortho_Mesh2 : public GTypeOfFE< Mesh2 > {
   public:
    typedef Mesh2 Mesh;
    typedef Mesh2::Element Element;
    typedef GFElement< Mesh2 > FElement;
    static int dfon[];
    static const int d = Mesh::Rd::d;

    TypeOfFE_RT0Ortho_Mesh2( );
    void FB(const What_d whatd, const Mesh &Th, const Element &K, const RdHat &PHat, RNMK_ &val) const;
    void set(const Mesh &Th, const Element &K, InterpolationMatrix< RdHat > &M, int ocoef, int odf, int *nump) const;
  };

  int TypeOfFE_RT0Ortho_Mesh2::dfon[] = {0, 1, 0, 0};    // dof per vertex, edge, face, volume

  TypeOfFE_RT0Ortho_Mesh2::TypeOfFE_RT0Ortho_Mesh2( ) : GTypeOfFE< Mesh2 >(dfon, d, 1, 3 * 2, 3, false, true) {
    R2 Pt[] = {R2(0.5, 0.5), R2(0.0, 0.5), R2(0.5, 0.0)};    // middle of the edges

    for (int i = 0; i < 3; ++i) this->PtInterpolation[i] = Pt[i];
    int i = 0;
    for (int e = 0; e < 3; e++)
      for (int c = 0; c < 2; c++, i++) {
        this->pInterpolation[i] = e;
        this->cInterpolation[i] = c;
        this->dofInterpolation[i] = e;
        this->coefInterpolation[i] = 0.;
      }
  }

  void TypeOfFE_RT0Ortho_Mesh2::set(const Mesh &Th, const Element &K, InterpolationMatrix< RdHat > &M, int ocoef, int odf, int *nump) const {
    int i = ocoef;
    for (int e = 0; e < 3; e++) {
      R2 E(K.Edge(e));
      R signe = K.EdgeOrientation(e);
      M.coef[i++] = signe * E.x;    // signe * |e| * tangent
      M.coef[i++] = signe * E.y;
    }
  }

  void TypeOfFE_RT0Ortho_Mesh2::FB(const What_d whatd, const Mesh &Th, const Element &K, const RdHat &PHat, RNMK_ &val) const { // body of the old 2D element, verbatim: same floating-point operations (and contractions)
 //  
//  const Triangle & K(FE.T);
  R2 P(K(PHat));
  R2 A(K[0]), B(K[1]),C(K[2]);
  //R l0=1-P.x-P.y,l1=P.x,l2=P.y; 
 // R2 Dl0(K.H(0)), Dl1(K.H(1)), Dl2(K.H(2));
  assert(val.N() >=3);
  assert(val.M()==2 );
//  assert(val.K()==3 );
  val=0;  
  R a=1./(2*K.mesure());
  R a0=   K.EdgeOrientation(0) * a ;
  R a1=   K.EdgeOrientation(1) * a  ;
  R a2=   K.EdgeOrientation(2) * a ;
 // if (Th(K)< 2) cout << Th(K) << " " <<  A << " "  << B << " " << C << "; " <<  a0 << " " << a1 << " "<< a2 << endl;;

  //  ------------
  if ((whatd & Fop_id))
   {
   assert(val.K()>op_id);
  RN_ f0(val('.',0,0)); 
  RN_ f1(val('.',1,0)); 
  f1[0] =  (P.x-A.x)*a0;
  f0[0] = -(P.y-A.y)*a0;
  
  f1[1] =  (P.x-B.x)*a1;
  f0[1] = -(P.y-B.y)*a1;
  
  f1[2] =  (P.x-C.x)*a2;
  f0[2] = -(P.y-C.y)*a2;
  }
  // ----------------
    if ((whatd & Fop_dx))
   {
   assert(val.K()>op_dx);
   val(0,1,op_dx) =  a0;  
   val(1,1,op_dx) =  a1;  
   val(2,1,op_dx) =  a2; 
  } 
    if ((whatd & Fop_dy))
   {
   assert(val.K()>op_dy);
    val(0,0,op_dy) =  -a0;  
    val(1,0,op_dy) =  -a1;  
    val(2,0,op_dy) =  -a2;  
  }
}

  static TypeOfFE_RT0Ortho_Mesh2 RT0Ortho_Mesh2;

// ---- RTmodif on the generic 2D mesh (same definition as the old 2D element) ----

  class TypeOfFE_RTmodif_Mesh2 : public GTypeOfFE< Mesh2 > {
   public:
    typedef Mesh2 Mesh;
    typedef Mesh2::Element Element;
    typedef GFElement< Mesh2 > FElement;
    static int dfon[];
    static const int d = Mesh::Rd::d;

    TypeOfFE_RTmodif_Mesh2( );
    void FB(const What_d whatd, const Mesh &Th, const Element &K, const RdHat &PHat, RNMK_ &val) const;
    void set(const Mesh &Th, const Element &K, InterpolationMatrix< RdHat > &M, int ocoef, int odf, int *nump) const;
  };

  int TypeOfFE_RTmodif_Mesh2::dfon[] = {0, 1, 0, 0};    // dof per vertex, edge, face, volume

  TypeOfFE_RTmodif_Mesh2::TypeOfFE_RTmodif_Mesh2( ) : GTypeOfFE< Mesh2 >(dfon, d, 1, 3 * 2, 3, false, true) {
    R2 Pt[] = {R2(0.5, 0.5), R2(0.0, 0.5), R2(0.5, 0.0)};    // middle of the edges

    for (int i = 0; i < 3; ++i) this->PtInterpolation[i] = Pt[i];
    int i = 0;
    for (int e = 0; e < 3; e++)
      for (int c = 0; c < 2; c++, i++) {
        this->pInterpolation[i] = e;
        this->cInterpolation[i] = c;
        this->dofInterpolation[i] = e;
        this->coefInterpolation[i] = 0.;
      }
  }

  void TypeOfFE_RTmodif_Mesh2::set(const Mesh &Th, const Element &K, InterpolationMatrix< RdHat > &M, int ocoef, int odf, int *nump) const {
    int i = ocoef;
    for (int e = 0; e < 3; e++) {
      R2 E(K.Edge(e));
      R signe = K.EdgeOrientation(e);
      M.coef[i++] = signe * E.y;    // signe * |e| * exterior normal
      M.coef[i++] = -signe * E.x;
    }
  }

  void TypeOfFE_RTmodif_Mesh2::FB(const What_d whatd, const Mesh &Th, const Element &K, const RdHat &PHat, RNMK_ &val) const { // body of the old 2D element, verbatim: same floating-point operations (and contractions)
 //  
//  const Triangle & K(FE.T);
  R2 P(K(PHat));
  R2 A(K[0]), B(K[1]),C(K[2]);
  R la=1-PHat.x-PHat.y,lb=PHat.x,lc=PHat.y; 
  R2 Dla(K.H(0)), Dlb(K.H(1)), Dlc(K.H(2));
  assert(val.N() >=3);
  assert(val.M()==2 );

  R2 AB(A,B),AC(A,C),BA(B,A),BC(B,C),CA(C,A),CB(C,B);

  R aa0= 1./(((AB,Dlb) + (AC,Dlc))*K.mesure());
  R aa1= 1./(((BA,Dla) + (BC,Dlc))*K.mesure());
  R aa2= 1./(((CA,Dla) + (CB,Dlb))*K.mesure());
  int i=0;
  R a0=   &K[ (i+1)%3] < &K[ (i+2)%3] ? aa0 : -aa0 ;
  i=1;
  R a1=   &K[ (i+1)%3] < &K[ (i+2)%3] ? aa1 : -aa1 ;
  i=2;
  R a2=   &K[ (i+1)%3] < &K[ (i+2)%3] ? aa2 : -aa2 ;
 // if (Th(K)< 2) cout << Th(K) << " " <<  A << " "  << B << " " << C << "; " <<  a0 << " " << a1 << " "<< a2 << endl;;
 
  R2 Va= AB*(lb*a0) + AC*(lc*a0);
  R2 Vb= BA*(la*a1) + BC*(lc*a1);
  R2 Vc= CA*(la*a2) + CB*(lb*a2);
  R2 Va_x= AB*(Dlb.x*a0) + AC*(Dlc.x*a0);
  R2 Vb_x= BA*(Dla.x*a1) + BC*(Dlc.x*a1);
  R2 Vc_x= CA*(Dla.x*a2) + CB*(Dlb.x*a2);
  R2 Va_y= AB*(Dlb.y*a0) + AC*(Dlc.y*a0);
  R2 Vb_y= BA*(Dla.y*a1) + BC*(Dlc.y*a1);
  R2 Vc_y= CA*(Dla.y*a2) + CB*(Dlb.y*a2);
 
 if( (whatd & Fop_id))
  {
    RN_ f0(val('.',0,0)); 
    RN_ f1(val('.',1,0)); 
    
    f0[0] = Va.x;
    f1[0] = Va.y;
    
    f0[1] = Vb.x;
    f1[1] = Vb.y;
    
    f0[2] = Vc.x;
    f1[2] = Vc.y;
  }
 // ----------------
 if( (whatd & Fop_dx))
   {
     val(0,0,1) =  Va_x.x;  
     val(0,1,1) =  Va_x.y;  
     
     val(1,0,1) =  Vb_x.x;  
     val(1,1,1) =  Vb_x.y;  
     
     val(2,0,1) =  Vc_x.x;  
     val(2,1,1) =  Vc_x.y;
   }
 
 if( (whatd & Fop_dy))
   {
     val(0,0,2) =  Va_y.x;  
     val(0,1,2) =  Va_y.y;  

     val(1,0,2) =  Vb_y.x;  
     val(1,1,2) =  Vb_y.y;  
     
  val(2,0,2) =  Vc_y.x;  
  val(2,1,2) =  Vc_y.y;  
   }
 
}

  static TypeOfFE_RTmodif_Mesh2 RTmodif_Mesh2;
GTypeOfFE<Mesh2> & G_P1b_2d(P1b_Mesh2);
GTypeOfFE<Mesh2> & G_P1nc_2d(P1nc_Mesh2);
GTypeOfFE<Mesh2> & G_P2b_2d(P2b_Mesh2);
GTypeOfFE<Mesh2> & G_P2h_2d(P2h_Mesh2);
GTypeOfFE<Mesh2> & G_RT0_2d(RT0_Mesh2);
GTypeOfFE<Mesh2> & G_RT0Ortho_2d(RT0Ortho_Mesh2);
GTypeOfFE<Mesh2> & G_RTmodif_2d(RTmodif_Mesh2);

template<> GTypeOfFE<Mesh2> & DataFE<Mesh2>::P0=P0_2d; 
template<> GTypeOfFE<Mesh2> & DataFE<Mesh2>::P1=P1_2d; 
template<> GTypeOfFE<Mesh2> & DataFE<Mesh2>::P2=P2_2d; 


 }
