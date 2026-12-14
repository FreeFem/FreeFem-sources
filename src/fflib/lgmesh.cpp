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

#include "ff++.hpp"
#include "AFunction_ext.hpp"


#include "lgmesh.hpp"

using Fem2D::Mesh2;
using Fem2D::MeshPoint;

extern bool NoWait;


// The producers of a 2D mesh (buildmesh, square, ...) are templates on MMesh, the mesh they build (Fem2D::Mesh2).
// MeshProducer<MMesh>: the builders of the mesh.
template<class MMesh> struct MeshProducer;
template<> struct MeshProducer<Fem2D::Mesh2> {
  template<class TP>
  static const Mesh2 * Build(Stack stack,const TP * borders,long nbvx,bool requireborder,KNM<double> * p,double alea,bool split)
  { return BuildMesh2(stack,borders,false,nbvx,requireborder,p,alea,split);}
  static const Mesh2 * BuildFile(string * filename,long nbvx) { return buildmeshbamg2(filename,nbvx);}
  static const Mesh2 * BuildArray(long nv,long nt,long nbe,const KNM_<double> & xyl,const KNM_<long> & nut,const KNM_<long> & nube)
  { return BuildMeshArray2(nv,nt,nbe,xyl,nut,nube);}
  static const Mesh2 * Square(int nx,int ny,Stack stack,int flags,KN_<long> lab,long reg)
  { return Carre2(nx,ny,0,0,stack,flags,lab,reg,false);}
  static const Mesh2 * Square(int nx,int ny,Expression fx,Expression fy,Stack stack,int flags,KN_<long> lab,long reg,bool rmdup)
  { return Carre2(nx,ny,fx,fy,stack,flags,lab,reg,rmdup);}
};


template<class TP,class MMesh>
class classBuildMesh :  public E_F0mps { public:

   typedef const MMesh *  Result;

   static basicAC_F0::name_and_type name_param[] ;
   static const int n_name_param =6;

    Expression nargs[n_name_param];

   Expression getborders;

    long arg(int i,Stack stack,long a) const{ return nargs[i] ? GetAny<long>( (*nargs[i])(stack) ): a;}
   bool arg(int i,Stack stack,bool a) const{ return nargs[i] ? GetAny<bool>( (*nargs[i])(stack) ): a;}
   double arg(int i,Stack stack,double a) const{ return nargs[i] ? GetAny<double>( (*nargs[i])(stack) ): a;}
   KNM<double>* arg(int i,Stack stack,KNM<double>* p) const{ return nargs[i] ? GetAny<KNM<double>*>( (*nargs[i])(stack) ): p;}

    classBuildMesh(const basicAC_F0 & args)
    {
      args.SetNameParam(n_name_param,name_param,nargs);
      getborders=to<const TP *>(args[0]);
     }

    static ArrayOfaType  typeargs() { return  ArrayOfaType(atype<const TP *>());}
    static  E_F0 * f(const basicAC_F0 & args){ return new classBuildMesh(args);}
    AnyType operator()(Stack s) const ;
    operator aType () const { return atype<Result>();}

};

template<class MMesh>
class classBuildMeshArray :  public E_F0mps { public:

    typedef const MMesh *  Result;

    //static basicAC_F0::name_and_type name_param[] ;
    static const int n_name_param =0;

//Expression nargs[n_name_param];

    Expression env,ent,enbe;
    Expression ev,et,ebe;




     classBuildMeshArray(const basicAC_F0 & args)
    {
	args.SetNameParam(0,0,0);
	env=to<long>(args[0]);
	ent=to<long>(args[1]);
	enbe=to<long>(args[2]);
	ev=to<KNM_<double> >(args[3]);
	et=to<KNM_<long> >(args[4]);
	ebe=to<KNM_<long> >(args[5]);

    }

    static ArrayOfaType  typeargs() {

	aType ffint =atype< long >();
	aType ffMi =atype< KNM_<long> >();
	aType ffMr =atype< KNM_<double> >();
	return  ArrayOfaType(ffint,ffint,ffint,ffMr,ffMi,ffMi);}

    static  E_F0 * f(const basicAC_F0 & args){ return new classBuildMeshArray(args);}
    AnyType operator()(Stack s) const {
	long nv = GetAny<long >((*env)(s));
	long nt = GetAny<long >((*ent)(s));
	long nbe = GetAny<long >((*enbe)(s));
	KNM_<double> xyl( GetAny<KNM_<double> >((*ev)(s)));
	KNM_<long> nut(	GetAny<KNM_<long> >((*et)(s)));
	KNM_<long> nube( GetAny<KNM_<long> >((*ebe)(s)));
	return SetAny<Result>(Add2StackOfPtr2FreeRC(s,MeshProducer<MMesh>::BuildArray(nv,nt,nbe,xyl,nut,nube)));//  07/2008 FH
    }
    operator aType () const { return atype<Result>();}

};

template<class TP,class MMesh>
basicAC_F0::name_and_type  classBuildMesh<TP,MMesh>::name_param[]= {
    {  "nbvx", &typeid(long)} ,
    {"fixeborder", &typeid(bool)},// obsolete
    {"points", &typeid(KNM<double>*)},
    {"fixedborder", &typeid(bool)},
     {"alea", &typeid(double)},
    {"splitpbedge", &typeid(bool)} // add april 20 FH
};
// modif aout 2007
template<class MMesh>
class BuildMeshFile :  public E_F0mps { public:

    typedef const MMesh *  Result;

    static basicAC_F0::name_and_type name_param[] ;
    static const int n_name_param =1;

    Expression nargs[n_name_param];

    Expression getfilename;

    long arg(int i,Stack stack,long a) const{ return nargs[i] ? GetAny<long>( (*nargs[i])(stack) ): a;}

    BuildMeshFile(const basicAC_F0 & args)
    {
	args.SetNameParam(n_name_param,name_param,nargs);
	getfilename=to<string* >(args[0]);
    }

    static ArrayOfaType  typeargs() { return  ArrayOfaType(atype<string *>());}
    static  E_F0 * f(const basicAC_F0 & args){ return new BuildMeshFile(args);}
    AnyType operator()(Stack s) const ;
    operator aType () const { return atype<Result>();}

};

template<class MMesh>
basicAC_F0::name_and_type  BuildMeshFile<MMesh>::name_param[]= {
    {  "nbvx", &typeid(long) }
};
// fin modif 2007

template<class TP,class MMesh>
AnyType classBuildMesh<TP,MMesh>::operator()(Stack stack)  const {
    const TP * borders = GetAny<const TP *>((*getborders)(stack));
   long  nbvx         = arg(0,stack,0L);
   int defrb = is_same<MeshL, TP>::value ;
   bool  requireborder= arg(3,stack,arg(1,stack,false));// correct 23 nov. 2021 FH
    KNM<double> * p=0;  p=arg(2,stack,p);
    double alea = arg(4,stack,0.);
    bool SplitEdgeWith2Boundary=arg(5,stack,false);
   ffassert(   nbvx >= 0);
   return SetAny<Result>(Add2StackOfPtr2FreeRC(stack,
                MeshProducer<MMesh>::Build(stack,borders,nbvx,requireborder,p,alea,SplitEdgeWith2Boundary)));

}

template<class MMesh>
AnyType BuildMeshFile<MMesh>::operator()(Stack stack)  const {
     string*  filename = GetAny<string* >((*getfilename)(stack));
    long  nbvx         = arg(0,stack,0);
    ffassert(   nbvx >= 0);
    Result pmsh=MeshProducer<MMesh>::BuildFile( filename,nbvx);
    Add2StackOfPtr2FreeRC(stack,pmsh);//  07/2008 FH
    return SetAny<Result>(pmsh);

}
/// <<MeshCarre2>> Creates a square mesh by calling the [[Carre]] function at script evaluation time. Uses class E_F0mps
/// [[file:AFunction.hpp::E_F0mps]] to connect to the FF language.

template<class MMesh>
class MeshCarre2 :   public E_F0mps {
public:
  typedef const MMesh *  Result;
  Expression nx,ny;
  static basicAC_F0::name_and_type name_param[] ;
  static const int n_name_param =1+2;
  Expression nargs[n_name_param];

  long arg(int i,Stack stack,long a) const{ return nargs[i] ? GetAny<long>( (*nargs[i])(stack) ): a;}
  KN_<long>  arg(int i,Stack stack,KN_<long> a ) const
  { return nargs[i] ? GetAny<KN_<long> >( (*nargs[i])(stack) ): a;}


  MeshCarre2(const basicAC_F0 & args)
  {
    args.SetNameParam(n_name_param,name_param,nargs);
    nx=to<long>(args[0]);
    ny=to<long>(args[1]);
  }

  static ArrayOfaType  typeargs() {
    return  ArrayOfaType(atype<long>(),atype<long>(),false);}

  /// <<MeshCarre2_f>>

  static  E_F0 * f(const basicAC_F0 & args){
    return new MeshCarre2(args);}

  AnyType operator()(Stack s) const {
    long flags=arg(0,s,0);
    KN<long> zz;
    KN<long> label=arg(1,s,zz);
    long region=arg(2,s,0L);// correct aout 2010 FH ... 2-> 0

    /// calls [[Carre]]

    return SetAny<Result>(MeshProducer<MMesh>::Square( GetAny<long>( (*nx)(s)) , GetAny<long>( (*ny)(s)),s,flags,label,region ));
  }

  operator aType () const { return atype<Result>();}
};

/// <<MeshCarre2f>> Creates a square mesh by calling the [[Carre]] function at script evaluation time

template<class MMesh>
class MeshCarre2f :   public E_F0mps {
public:
  typedef const MMesh *  Result;
  Expression nx,ny;
  Expression fx,fy;
  static basicAC_F0::name_and_type name_param[] ;
  static const int n_name_param =1+2+1;
  Expression nargs[n_name_param];

  long arg(int i,Stack stack,long a) const{ return nargs[i] ? GetAny<long>( (*nargs[i])(stack) ): a;}
   bool arg(int i,Stack stack,bool a) const{ return nargs[i] ? GetAny<bool>( (*nargs[i])(stack) ): a;}
  KN_<long>  arg(int i,Stack stack,KN_<long> a ) const
  { return nargs[i] ? GetAny<KN_<long> >( (*nargs[i])(stack) ): a;}

  MeshCarre2f(const basicAC_F0 & args)
  {
    args.SetNameParam(n_name_param,name_param,nargs);
    nx=to<long>(args[0]);
    ny=to<long>(args[1]);
    const E_Array *  a= dynamic_cast<const E_Array*>(args[2].LeftValue());
    ffassert(a);fx=0;fy=0;
    if (a->size()>0) fx=to<double>( (*a)[0]);
    if (a->size()>1) fy=to<double>( (*a)[1]);
  }

  static ArrayOfaType  typeargs() {
    return  ArrayOfaType(atype<long>(),atype<long>(),atype<E_Array>(),false);}

  static  E_F0 * f(const basicAC_F0 & args){
    return new MeshCarre2f(args);}

  AnyType operator()(Stack s) const {
    long flags=arg(0,s,0L);
    bool rmdup = arg(3,s,false);
    KN<long> zz;
    KN<long> label=arg(1,s,zz);
    long region=arg(2,s,0L);

    return SetAny<Result>(MeshProducer<MMesh>::Square( GetAny<long>( (*nx)(s)) , GetAny<long>( (*ny)(s)), fx,fy,s , flags,label,region,rmdup));}

  operator aType () const { return atype<Result>();}
};

template<class MMesh>
basicAC_F0::name_and_type  MeshCarre2<MMesh>::name_param[]= {
	{  "flags", &typeid(long) },
	{  "label", &typeid(KN_<long> ) },
	{  "region", &typeid(long) }

};
template<class MMesh>
basicAC_F0::name_and_type  MeshCarre2f<MMesh>::name_param[]= {
	{  "flags", &typeid(long) },
	{  "label", &typeid(KN_<long> )},
	{  "region", &typeid(long)},
        {  "removeduplicate", &typeid(bool)}
    
    };

   void  MeshErrorIO(ios& )
{
   ExecError("Mesh IO Error ");
}

// buildmeshborder(b): the mesh is freed with the expression which uses it
static pmesh2 BuildMeshBorder2s(Stack stack, E_BorderN const * const & b)
{
    return Add2StackOfPtr2FreeRC(stack,BuildMeshBorder2(stack,b));
}

void init_lgmesh() {
  if(verbosity&&(mpirank==0) )  cout <<"lg_mesh ";
  bamg::MeshIstreamErrorHandler = MeshErrorIO;
  // the producers of a 2D mesh (the other mesh tools are in lgmesh2tools.cpp and lgmesh2bamg.cpp)
  Global.Add("buildmesh","(",new OneOperatorCode<classBuildMesh<E_BorderN,Mesh2> >);
  Global.Add("buildmesh","(",new OneOperatorCode<classBuildMesh<MeshL,Mesh2> >);
  Global.Add("buildmesh","(",new OneOperatorCode<classBuildMeshArray<Mesh2> >);
  Global.Add("buildmesh","(",new OneOperatorCode<BuildMeshFile<Mesh2> >);

  Global.Add("buildmeshborder","(",new OneOperator1s_<pmesh2,const E_BorderN *>(BuildMeshBorder2s));

  /// <<square_keyword>> see [[file:AFunction.hpp::OneOperatorCode]]
  Global.Add("square","(",new OneOperatorCode<MeshCarre2<Mesh2> >);
  Global.Add("square","(",new OneOperatorCode<MeshCarre2f<Mesh2> >);

  Global.Add("readmesh","(",new OneOperator1_<pmesh2,string*, E_F_F0_Add2RC<pmesh2,string*> >(ReadMesh2));
  Global.Add("triangulate","(",new OneOperator1_<pmesh2,string*, E_F_F0_Add2RC<pmesh2,string*> >(ReadTriangulate2));
  Global.Add("triangulate","(",new OneOperator2_<pmesh2,KN_<double>,KN_<double>,E_F_F0F0_Add2RC<pmesh2,KN_<double>,KN_<double>,E_F0> >(Triangulate2));
}
