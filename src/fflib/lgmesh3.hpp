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

// 2D mesh (language type mesh)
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
//      (used by lgmesh3.cpp and by the tools on the 2D mesh, lgmesh2tools.cpp)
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
	    else { if(std::is_same<Mesh,Mesh2>::value) e=ee; // 2D mesh only: the edge in the adjacent triangle is returned in e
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
    GlgBoundaryElement(const Mesh * Th,const BorderElement * kk): pTh(Th),k(kk) {}
    GlgBoundaryElement(const BE & be,long kk): pTh(be.p),k( &(*be.p).be(lgCheckIndex(be.p,kk,be.p ? be.p->nbe : 0,"Out of bound in boundary element Th.be(k)"))) {}
    GlgBoundaryElement(const BE & be,const BorderElement * kk): pTh(be.p),k(kk) {}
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
        if (ee < 0) ExecError("N of a boundary element: it is in no element of the mesh (e.g. buildmeshborder, or an edge not glued to the triangles)");
        return (*pTh)[kk].n(ee);}

};

// ---- kernel tools on the 2D mesh shared with the plugins ------------------------------------------
// Gibbs renumbering kernel of src/femlib/gibbs.cpp
int gibbsa_(long *n, long *ptvois, long *vois, long *r, long *m, long *nv, long *nx, long *ny, long *nn,
            long *w1, long *w2, long *pfold, long *pfnew, long *impre, long *nfout);
// Gibbs renumbering of the nv vertices of the nt triangles given by their vertex numbers tri[3*k+j].  Returns
// true and r (r[old number] = new number) when the renumbering has to be applied (the skyline does not increase),
// false otherwise (r is then meaningless).
// (lgmesh2bamg.cpp)
bool GibbsRenumbering2d(long nv, long nt, const int *tri, std::vector< long > &r);
// a 2D mesh given by its vertices and its boundary edges only: the triangles are the Delaunay triangulation of the
// vertices inside the boundary (lgmesh2tools.cpp; used by buildmesh(nv, 0, nbe, ...) and the importers)
Fem2D::Mesh2 *BuildMesh2OfBoundary(int nv, int nbe, const Fem2D::Vertex2 *v, const Fem2D::BoundaryEdge2 *b);
// the periodic pairs of border elements of a 2D mesh, as for the periodic fespaces (lgmesh3.cpp)
bool BuildPeriodicPairs2d(int nbcperiodic, Expression *periodic, const Fem2D::Mesh2 &Th, Stack stack, KN<int> &ndfe);

// Mesh2 <-> bamg::Triangles (lgmesh2bamg.cpp)
namespace bamg { class Triangles; }
const Fem2D::Mesh2 *bamg2mesh2(bamg::Triangles *tTh, bool renumbering = false);
bamg::Triangles *mesh2tobamg(const Fem2D::Mesh2 &Th, double cutoffradian, long *reqedgeslab, int nreqedgeslab,
                             bool periodic = false, int nbdfe = 0, const int *ndfv = 0, const int *ndfe = 0);
// the periodic vertices and boundary edges of a 2D mesh (lgmesh2bamg.cpp)
bool BuildPeriodic2(int nbcperiodic, Expression *periodic, const Fem2D::Mesh2 &Th, Stack stack, int &nbdfv,
                    KN< int > &ndfv, int &nbdfe, KN< int > &ndfe);
// what splitmesh(Th, n) does: the triangle k is cut in split[k]^2 triangles (removed if split[k] == 0) (lgmesh2tools.cpp)
Fem2D::Mesh2 *SplitMesh2d(const Fem2D::Mesh2 &Th, const int *split);

#endif
