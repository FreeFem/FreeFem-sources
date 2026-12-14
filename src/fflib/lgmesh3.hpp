#ifndef LGMESH3_HPP
#define LGMESH3_HPP
// 3d real (2d equivalent at [[file:problem.hpp::pferbase]])
typedef FEbase<double,v_fes3> * pf3rbase ;
typedef FEbaseArray<double,v_fes3> * pf3rbasearray ;
typedef pair<pf3rbase,int> pf3r ;
typedef pair<pf3rbasearray,int> pf3rarray ;

// 3d complex (2d equivalent at [[file:problem.hpp::pfecbase]])
typedef FEbase<Complex,v_fes3> * pf3cbase ;
typedef FEbaseArray<Complex,v_fes3> * pf3cbasearray ;
typedef pair<pf3cbase,int> pf3c ;
typedef pair<pf3cbasearray,int> pf3carray ;
// fin

// Surf real (2d equivalent at [[file:problem.hpp::pferbase]])
typedef FEbase<double,v_fesS> * pfSrbase ;
typedef FEbaseArray<double,v_fesS> * pfSrbasearray ;
typedef pair<pfSrbase,int> pfSr ;
typedef pair<pfSrbasearray,int> pfSrarray ;

// Surf complex (2d equivalent at [[file:problem.hpp::pfecbase]])
typedef FEbase<Complex,v_fesS> * pfScbase ;
typedef FEbaseArray<Complex,v_fesS> * pfScbasearray ;
typedef pair<pfScbase,int> pfSc ;
typedef pair<pfScbasearray,int> pfScarray ;

// Curve real (2d equivalent at [[file:problem.hpp::pferbase]])
typedef FEbase<double,v_fesL> * pfLrbase ;
typedef FEbaseArray<double,v_fesL> * pfLrbasearray ;
typedef pair<pfLrbase,int> pfLr ;
typedef pair<pfLrbasearray,int> pfLrarray ;

// Curve complex (2d equivalent at [[file:problem.hpp::pfecbase]])
typedef FEbase<Complex,v_fesL> * pfLcbase ;
typedef FEbaseArray<Complex,v_fesL> * pfLcbasearray ;
typedef pair<pfLcbase,int> pfLc ;
typedef pair<pfLcbasearray,int> pfLcarray ;

// generic 2D mesh (language type mesh2)
typedef FEbase<double,v_fes2d> * pf2rbase ;
typedef FEbaseArray<double,v_fes2d> * pf2rbasearray ;
typedef pair<pf2rbase,int> pf2r ;
typedef pair<pf2rbasearray,int> pf2rarray ;
typedef FEbase<Complex,v_fes2d> * pf2cbase ;
typedef FEbaseArray<Complex,v_fes2d> * pf2cbasearray ;
typedef pair<pf2cbase,int> pf2c ;
typedef pair<pf2cbasearray,int> pf2carray ;       

// fin


bool isSameMesh(const list<C_F0> & largs,const void * Thu,const void * Thv,Stack stack) ; // true => VF type of Matrix   
  //bool isSameMesh(const list<C_F0> & largs,const Mesh * Thu,const Mesh * Thv,Stack stack)  ;


inline C_F0 CCastToR(const C_F0 & f){ return C_F0(atype<double>()->CastTo(f),atype<double>());}
inline bool BCastToR(const C_F0 & f){ return atype<double>()->CastingFrom(f.left());}



inline C_F0 CCastToC(const C_F0 & f){ return C_F0(atype<Complex>()->CastTo(f),atype<Complex>());}
inline bool BCastToC(const C_F0 & f){ return atype<Complex>()->CastingFrom(f.left());}

template<class Result>
inline Expression CastTo(const C_F0 & f) { return atype<Result>()->CastTo(f);}

// <<BCastTo>>
template<class Result>
inline bool BCastTo(const C_F0 & f) { return atype<Result>()->CastingFrom(f.left());}

inline void Check(bool  v,const char * mess)
{
  if (!v) { cerr << " Error " << mess ;
  throw(ErrorExec(mess,1));
  }
}           

 

// ---- language types of a vertex Th(i), an element Th[k] and a boundary element Th.be(e) of a generic mesh
//      (used by lgmesh3.cpp and by the tools on the generic 2D mesh, lgmesh2tools.cpp)
template<class Mesh> 
class GlgVertex {
public:
  typedef double R;
  typedef typename Mesh::Rd Rd;
  typedef typename Mesh::Vertex Vertex;
  CountPointer<const Mesh> pTh;
  const Vertex *v;
  void Check() const {   if (!v || !pTh) { ExecError("Too bad! Unset Vertex!"); } }
  void init() { v=0;pTh.init();}
  GlgVertex(const Mesh * Th,long kk): pTh(Th),v( &(*Th)(lgCheckIndex(Th,kk,Th ? Th->nv : 0,"Out of bound in mesh vertex Th(i)"))) {}
  GlgVertex(const Mesh * Th,const Vertex * kk): pTh(Th),v(kk) {}
  operator int() const { Check(); return (* pTh)(v);} 
  operator Rd*(){ Check(); return v;} 
  R x() const {Check() ; return v->X();}
  R y() const {Check() ; return v->Y();}
  R z() const {Check() ; return v->Z();}
  long lab() const {Check() ; return v->lab;}
  void destroy()  {pTh.destroy();}
};

template<class Mesh>
class GlgElement { public:
typedef typename Mesh::Element Element;

    struct Adj {// 
	const Mesh *pTh;
	const Element *k;
	Adj(const GlgElement<Mesh> & pp) : pTh(pp.pTh),k(pp.k) {}
	GlgElement<Mesh> adj(long & e) const  {
	    int ee,ko;
	    ffassert(pTh && k && e >=0 && e < Element::nv );
	    long kk=pTh->ElementAdj(ko=(*pTh)(k),ee=e);
           // cout << "Adj ::: "<< kk << " " << ee <<endl;
            if(! (ee>=0 && kk >= 0 )) return  GlgElement<Mesh>(pTh,ko);// return same ..
	    else { e=ee; // the number of the face in the adjacent element is returned in e (as for the 2D mesh)
	      return  GlgElement<Mesh>(pTh,kk);}}
    }; 
    
    CountPointer<const Mesh> pTh;
  const Element *k;
  
  GlgElement():  k(0) {}
  void  Check() const  {   if (!k || !pTh) { ExecError("Unset Triangle,Sorry!"); } }
  void init() { k=0;pTh.init();}
  void destroy() {pTh.destroy();}
    GlgElement(const Mesh * Th,long kk): pTh(Th),k( kk >=0 ? &(*pTh)[kk]: 0) {
        // BUG here because kk <0 => not element adj ... => k = 0;
        //cout << "..." << kk << endl;
        ffassert(pTh &&  kk <Th->nt);}
  GlgElement(const Mesh * Th,Element * kk): pTh(Th),k(kk) {}
  operator int() const { Check(); return (* pTh)(k);} 
  GlgVertex<Mesh> operator [](const long & i) const { Check();
    if (i < 0 || i >= Element::nv) ExecError("Out of bound in vertex of element Th[k][i]");
    return GlgVertex<Mesh>(pTh,&(*k)[i]);}
  long lab() const {Check() ; return k ? k->lab : LONG_MIN;}
  double mes() const {Check() ; return k->mesure() ;}
  long n() const { return k ? Element::nv: 0 ;}
    
  bool operator==(const GlgElement & l) const { return pTh==l.pTh && k == l.k;}
  bool operator!=(const GlgElement & l) const { return pTh!=l.pTh || k != l.k;}
  bool operator<(const GlgElement & l) const { return pTh==l.pTh && k <l.k;}
  bool operator<=(const GlgElement & l) const { return pTh==l.pTh && k <=l.k;}
    
};

template<class Mesh>
class GlgBoundaryElement { public:
    
    typedef typename Mesh::Element Element;
    typedef typename Mesh::BorderElement BorderElement;
    typedef typename Mesh::Rd Rd;

    struct BE {
	const Mesh * p;
	BE(const Mesh *pp) : p(pp) {}
	BE(const Mesh **pp) : p(*pp) {}
	operator const Mesh * () const {return p;}
    };
    
    CountPointer<const Mesh> pTh;
    const BorderElement *k;
    
    GlgBoundaryElement():  k(0) {}
    void  Check() const  {   if (!k || !pTh) { ExecError("Unset BoundaryEdge,Sorry!"); } }
    void init() { k=0;pTh.init();}
    void destroy() {pTh.destroy();}
    GlgBoundaryElement(const Mesh * Th,long kk): pTh(Th),k( &(*Th).be(lgCheckIndex(Th,kk,Th ? Th->nbe : 0,"Out of bound in boundary element Th.be(k)"))) {}
    GlgBoundaryElement(const Mesh * Th,Fem2D::BoundaryEdge * kk): pTh(Th),k(kk) {}
    GlgBoundaryElement(const BE & be,long kk): pTh(be.p),k( &(*be.p).be(lgCheckIndex(be.p,kk,be.p ? be.p->nbe : 0,"Out of bound in boundary element Th.be(k)"))) {}
    GlgBoundaryElement(const BE & be,Fem2D::BoundaryEdge * kk): pTh(be.p),k(kk) {}
    operator int() const { Check(); return (* pTh)(k);} 
    GlgVertex<Mesh> operator [](const long & i) const { Check();
        if (i < 0 || i >= BorderElement::nv) {
            ExecError("Out of bound in vertex of boundary element Th.be(k)[i]");}
      return GlgVertex<Mesh>(pTh,&(*k)[i]);}
    long lab() const {Check() ; return k ? k->lab : 0;}
    double mes() const {Check() ; return k ? k->mesure() : 0;}
    double length() const {Check() ; return k->length()  ;}
    long n() const { return k ? BorderElement::nv : 0 ;}
    GlgElement<Mesh> element() const {Check() ;int ee; return GlgElement<Mesh>(pTh,(*pTh).BoundaryElement((*pTh)(k),ee));}
    long nuBoundaryElement() const {Check() ;int ee;  (*pTh).BoundaryElement((*pTh)(k),ee);return ee;}
    Rd NBoundaryElement() const {Check() ;int ee;
        int kk=(*pTh).BoundaryElement((*pTh)(k),ee);
        return (*pTh)[kk].n(ee);}

};

// ---- generic 2D mesh (mesh2) and old 2D mesh
// conversions with the same numbering of the vertices, elements and boundary elements (lgmesh3.cpp)
const Fem2D::Mesh2 * Mesh2FromMesh(const Fem2D::Mesh & Th);
const Fem2D::Mesh * MeshFromMesh2(const Fem2D::Mesh2 & Th);

// list of old 2D meshes built by  Tha + Thb + ...  (operators in glumesh2D.cpp; glued as a mesh2 in lgmesh2tools.cpp)
class listMesh {
public:
  list<Fem2D::Mesh const  *> *lth;
  void init()  { lth=new list<Fem2D::Mesh const  *>;}
  void destroy() { delete lth;}
  listMesh(Stack s,Fem2D::Mesh const*th) : lth(Add2StackOfPtr2Free(s,new list<Fem2D::Mesh const*>)) { lth->push_back(th);}
  listMesh(Stack s,Fem2D::Mesh const*const tha,Fem2D::Mesh const* const thb) : lth(Add2StackOfPtr2Free(s,new list<Fem2D::Mesh const*>)) { lth->push_back(tha);lth->push_back(thb);}
  listMesh(Stack s,const listMesh &l,Fem2D::Mesh const*const th) : lth(Add2StackOfPtr2Free(s,new list<Fem2D::Mesh const*>(*l.lth))) { lth->push_back(th);}
};

// gluemesh([Tha, Thb, ...]) when one of the meshes is a mesh2: the result is a mesh2 (lgmesh2tools.cpp);
// true if an item of the array is a mesh2
bool GlueMeshArrayHasMesh2(const basicAC_F0 & args);
C_F0 GlueMesh2dOfArray(const basicAC_F0 & args);

// ---- kernel tools on the generic 2D mesh shared with the plugins ------------------------------------------
// An old 2D mesh expression which can give its result directly as a generic 2D mesh.
// TRANSITION (until the old 2D mesh is deleted).  A function of a plugin which builds a new 2D mesh (vtkload,
// gmshload) is declared with the result type mesh (the result type of a function cannot depend on the variable
// it is assigned to).  Its expression class derives from E_F0_NativeMesh2: the cast mesh -> mesh2 of the kernel
// (class CastMeshToMesh2, lgmesh2tools.cpp) then replaces, at compile time, the expression by CodeMesh2( ),
// which builds the generic mesh directly, instead of building an old mesh and converting it:
//    mesh2 Th = vtkload("f.vtk");   // no old mesh
#ifndef E_F0_NATIVEMESH2_DEFINED
#define E_F0_NATIVEMESH2_DEFINED
class E_F0_NativeMesh2 {
 public:
  virtual E_F0 *CodeMesh2( ) const = 0;    // the expression of type pmesh2 (const Fem2D::Mesh2 *) giving the same mesh
  virtual ~E_F0_NativeMesh2( ) {}
};
#endif

// Gibbs renumbering kernel of src/femlib/gibbs.cpp
int gibbsa_(long *n, long *ptvois, long *vois, long *r, long *m, long *nv, long *nx, long *ny, long *nn,
            long *w1, long *w2, long *pfold, long *pfnew, long *impre, long *nfout);
// Same as Mesh::renum (src/femlib/gibbs.cpp): Gibbs renumbering of the nv vertices of the nt triangles given by
// their vertex numbers tri[3*k+j].  Returns true and r (r[old number] = new number) when the renumbering has to
// be applied (the skyline does not increase: same test as Mesh::renum), false otherwise (r is then meaningless).
// (lgmesh2bamg.cpp)
bool GibbsRenumbering2d(long nv, long nt, const int *tri, std::vector< long > &r);

// Mesh2 <-> bamg::Triangles, same algorithms and numbering as bamg2msh / msh2bamg of BamgFreeFem.cpp (lgmesh2bamg.cpp)
namespace bamg { class Triangles; }
const Fem2D::Mesh2 *bamg2mesh2(bamg::Triangles *tTh, bool renumbering = false);
bamg::Triangles *mesh2tobamg(const Fem2D::Mesh2 &Th, double cutoffradian, long *reqedgeslab, int nreqedgeslab,
                             bool periodic = false, int nbdfe = 0, const int *ndfv = 0, const int *ndfe = 0);
// the periodic vertices and boundary edges of a mesh2, as BuildPeriodic2 of lgfem.cpp for the old mesh (lgmesh2bamg.cpp)
bool BuildPeriodic2(int nbcperiodic, Expression *periodic, const Fem2D::Mesh2 &Th, Stack stack, int &nbdfv,
                    KN< int > &ndfv, int &nbdfe, KN< int > &ndfe);
// what splitmesh(Th, n) does: the triangle k is cut in split[k]^2 triangles (removed if split[k] == 0) (lgmesh2tools.cpp)
Fem2D::Mesh2 *SplitMesh2d(const Fem2D::Mesh2 &Th, const int *split);

#endif
