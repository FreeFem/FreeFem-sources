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
// to add Finite Element to ff++
//
// The finite element NAMES of the language (P1, P2, RT0, P3, ...) are constants of type TypeOfFE2d*
// ( = GTypeOfFE<Mesh2>*, the element of the 2D mesh):
//   - a fespace on a 2D mesh takes the element itself;
//   - a fespace on a mesh3 / meshS / meshL takes the element registered under the same NAME by
//     AddNewFE3 / AddNewFES / AddNewFEL (third argument: the 2D name), whatever the order of the registrations.
//
//   static AddNewFE  P3_2d("P3", &myP3);              // the name P3 and its 2D element (GTypeOfFE<Mesh2>)
//   static AddNewFE3 P3_3d("P33d", &myP3_3d, "P3");   // the name P33d, used also when P3 is asked on a mesh3
//   static AddNewFES P3_S("P3S", &myP3_S, "P3");      // idem on a meshS
//   static AddNewFEL P3_L("P3L", &myP3_L, "P3");      // idem on a meshL

class EConstantTypeOfFE2d :public E_F0
{ public:
  typedef Fem2D::TypeOfFE2d * T;
  T  v;
public:
  AnyType operator()(Stack ) const { return SetAny<T>(v);}
  EConstantTypeOfFE2d( T o):v(o) { assert(v);}
  size_t nbitem() const { assert(v); return v->N ;}
  operator aType () const { return atype<T>();}
};

struct AddNewFE {
  // the name FEname of the language and its 2D finite element
  AddNewFE (const char * FEname,Fem2D::TypeOfFE2d* tfe);
  // OLD-KERNEL: to delete with the old 2D kernel
  // the element of the old 2D mesh (meshold) of the name FEname: no name is created by this call, the name
  // exists when its element of the 2D mesh is registered (before or after, see AddNewFEMesh2)
  AddNewFE (const char * FEname,Fem2D::TypeOfFE* tfeold);
};

// Transition (plugins written when the names were the elements of the old 2D mesh):
//   static AddNewFE      P3old("P3", &myP3old);           // OLD-KERNEL: element of the old 2D mesh
//   static AddNewFEMesh2 P3new(&myP3old, &myP3);          // OLD-KERNEL: creates the name(s) of myP3old for myP3
// is the same as   static AddNewFE P3new("P3", &myP3);   plus the element of the old 2D mesh for meshold.
struct AddNewFEMesh2 {
  AddNewFEMesh2 (const char * FEname,Fem2D::TypeOfFE2d * tfe);    // alias of AddNewFE(FEname, tfe)
  // OLD-KERNEL: to delete with the old 2D kernel
  AddNewFEMesh2 (Fem2D::TypeOfFE * tfeold,Fem2D::TypeOfFE2d * tfe);
};

// OLD-KERNEL: to delete with the old 2D kernel
// the element of the old 2D mesh associated with a 2D element (0 if none): used only to build a fespace on a meshold
Fem2D::TypeOfFE * OldKernelFE(const Fem2D::TypeOfFE2d * tfe);

// 3d volume case

class EConstantTypeOfFE3 :public E_F0
{ public:
    //  using namespace   Fem2D;
    typedef Fem2D::TypeOfFE3 * T;
    T  v;
public:
    AnyType operator()(Stack ) const { /*cout << " ()" << v << endl*/;return SetAny<T>(v);}
    EConstantTypeOfFE3( T o):v(o) { /*cout << "New constant " << o << endl;*/}
    size_t nbitem() const { assert(v);
    if(verbosity > 2)
        cout << " nb item = " << v->N << endl;
    return v->N ;} 
    operator aType () const { return atype<T>();} 
};

Type_Expr CConstantTFE3(const EConstantTypeOfFE3::T & v);


// 3d surface case

class EConstantTypeOfFES :public E_F0
{ public:
    //  using namespace   Fem2D;
    typedef Fem2D::TypeOfFES * T;
    T  v;
public:
    AnyType operator()(Stack ) const { /*cout << " ()" << v << endl*/;return SetAny<T>(v);}
    EConstantTypeOfFES( T o):v(o) { /*cout << "New constant " << o << endl;*/}
    size_t nbitem() const { assert(v);
        if(verbosity > 2)
            cout << " nb item = " << v->N << endl;
        return v->N ;}
    operator aType () const { return atype<T>();}
};


Type_Expr CConstantTFES(const EConstantTypeOfFES::T & v);


// 3d curve case

class EConstantTypeOfFEL :public E_F0
{ public:
    //  using namespace   Fem2D;
    typedef Fem2D::TypeOfFEL * T;
    T  v;
public:
    AnyType operator()(Stack ) const { /*cout << " ()" << v << endl*/;return SetAny<T>(v);}
    EConstantTypeOfFEL( T o):v(o) { /*cout << "New constant " << o << endl;*/}
    size_t nbitem() const { assert(v);
        if(verbosity > 2)
            cout << " nb item = " << v->N << endl;
        return v->N ;}
    operator aType () const { return atype<T>();}
};


Type_Expr CConstantTFEL(const EConstantTypeOfFEL::T & v);

/*
class EConstantTypeOfFE3 :public E_F0
{ 
    //  using namespace   Fem2D;
    Fem2D::TypeOfFE3 * v;
    size_t N;
    bool isconst;
public:
    AnyType operator()(Stack ) const { return SetAny<Fem2D::TypeOfFE3*>(v);}
    EConstantTypeOfFE3( Fem2D::TypeOfFE3 * o,bool ic=true):v(o),N(v->N),isconst(ic) {assert(v); //cout << "New constant " << o << endl;}
    size_t nbitem() const { return N ;} 
    EConstantTypeOfFE3 & operator=(Fem2D::TypeOfFE3 * vv) {
	ffassert( !isconst  && vv && (vv->N == N)); //  same type 
	v = vv;       
    }
    operator aType () const { assert(v);return atype<Fem2D::TypeOfFE3*>();} 
};
*/
// the elements of the mesh3 / meshS / meshL used when a 2D name is asked, by 2D name
extern map<string,Fem2D::TypeOfFE3 *> FEName2dto3d;
extern map<string,Fem2D::TypeOfFES *> FEName2dtoS;
extern map<string,Fem2D::TypeOfFEL *> FEName2dtoL;

struct AddNewFE3 {  
    AddNewFE3 (const char * FEname,Fem2D::TypeOfFE3* tfe,const char * FEname2=0) 
    {
      ffassert(tfe); // check 
      Global.New(FEname, Type_Expr(atype<Fem2D::TypeOfFE3*>() ,new  EConstantTypeOfFE3(tfe)));
      if(FEname2 && strlen(FEname2))
	  FEName2dto3d[FEname2]=tfe;
    }
};
struct AddNewFES {
    AddNewFES (const char * FEname,Fem2D::TypeOfFES* tfe,const char * FEname2=0)
    {
        ffassert(tfe); // check
        Global.New(FEname, Type_Expr(atype<Fem2D::TypeOfFES*>() ,new  EConstantTypeOfFES(tfe)));
        if(FEname2 && strlen(FEname2))
        FEName2dtoS[FEname2]=tfe;
    }
};
struct AddNewFEL {
    AddNewFEL (const char * FEname,Fem2D::TypeOfFEL* tfe,const char * FEname2=0)
    {
        ffassert(tfe); // check
        Global.New(FEname, Type_Expr(atype<Fem2D::TypeOfFEL*>() ,new  EConstantTypeOfFEL(tfe)));
        if(FEname2 && strlen(FEname2))
        FEName2dtoL[FEname2]=tfe;
    }
};
