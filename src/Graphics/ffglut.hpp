/*
 *  ffglut.hpp
 *  ff
 *
 *  Created by FrÈdÈric Hecht on 04/11/08.
 *  Copyright 2008 UPMC. All rights reserved.
 *
 */
#include <complex>
typedef std::complex<double> Complex;
extern int debug;
static const double dinfty=numeric_limits<double>::max();
void DefColor(float & r, float & g, float & b,
              int k,int nb, bool hsv,bool grey,KN<R> colors);
void hsvToRgb (float h, float s, float v, float & r, float & g, float & b);


class ThePlot;
extern bool ffglutBlackBg;// key b: black background (as medit), the texts, the lines and the meshes in white
class OneWindow;

//  a grid of buckets to find quickly the element which contains a point (value under the mouse)
struct FFGrid {
    R3 a,h;
    int n[3];
    vector<int> head,nxt,elem;
    bool built;
    FFGrid() : a(0.,0.,0.), h(1.,1.,1.), built(false) { n[0]=n[1]=n[2]=1;}
    int cell(int i,int j,int k) const { return (k*n[1]+j)*n[0]+i;}
    void ijk(const R3 & P,int c[3]) const
    {
        R p[3]={(P.x-a.x)/h.x,(P.y-a.y)/h.y,(P.z-a.z)/h.z};
        for(int d=0;d<3;++d) c[d]=max(0,min(n[d]-1,(int) floor(p[d])));
    }
    void build(const vector<R3> & bmn,const vector<R3> & bmx)
    { //  the element e is in all the cells of its bounding box [bmn[e],bmx[e]]
        built=true;
        int ne=bmn.size();
        if(!ne) return;
        R3 pmn=bmn[0],pmx=bmx[0];
        for(int e=1;e<ne;++e) { pmn=Minc(pmn,bmn[e]); pmx=Maxc(pmx,bmx[e]);}
        R D[3]={pmx.x-pmn.x,pmx.y-pmn.y,pmx.z-pmn.z};
        R Dm=max(D[0],max(D[1],D[2]));
        int dim=0;
        R vol=1;
        for(int d=0;d<3;++d) if(D[d]>1e-9*Dm) dim++, vol*=D[d];
        R side = dim ? pow(vol/max(1.,ne/2.),1./dim) : 1.;
        R hh[3];
        for(int d=0;d<3;++d)
        {
            n[d] = (D[d]>1e-9*Dm) ? max(1,min(2000,(int) ceil(D[d]/side))) : 1;
            hh[d] = (D[d]>1e-9*Dm) ? D[d]/n[d] : 1.;
        }
        a=pmn;
        h=R3(hh[0],hh[1],hh[2]);
        head.assign(n[0]*n[1]*n[2],-1);
        for(int e=0;e<ne;++e)
        {
            int c0[3],c1[3];
            ijk(bmn[e],c0);
            ijk(bmx[e],c1);
            for(int k=c0[2];k<=c1[2];++k)
                for(int j=c0[1];j<=c1[1];++j)
                    for(int i=c0[0];i<=c1[0];++i)
                    {
                        int c=cell(i,j,k);
                        elem.push_back(e);
                        nxt.push_back(head[c]);
                        head[c]=elem.size()-1;
                    }
        }
    }
};

struct OnePlot
{
    int dim;
    R3 Pmin,Pmax;
    double fmin,fmax;
    double vmax2;
    long what;
    GLsizei ngllists;
    GLint gllists;
    KN<int> oklist;
    int setgllists;
    int num; // number of the curve in the 1d graph (color)
    // true if the plot can be drawn in a 1d graph a la gnuplot, and add the bound of the graph
    //  lx, ly: log scale in x, y (then the bound are the log10 of the positive values)
    virtual bool Graph1d(R2 & Pmn,R2 & Pmx,bool lx=false,bool ly=false) const {return false;}
    virtual void Draw(OneWindow *win) =0;
    virtual bool NextCase() {return false;}
    //  the value of the function at the point P (under the mouse): ncomp = 1 (val) or 2, 3 (vec, val = norm)
    virtual bool Probe(const R3 & P,R & val,R3 & vec,int & ncomp) {return false;}
    void bb(R3 & Pmn,R3 &Pmx) const
    {
        Pmn=Minc(Pmin,Pmn);
        Pmx=Maxc(Pmax,Pmx);
    }
    
    void bfv(R & fmn,R &fmx,R & vmx) const
    {
        // cout << "\t\t\t\t  f min, max v max :" << fmin << " " << fmax << " " << vmax2 << endl;
        fmn=Min(fmin,fmn);
        fmx=Max(fmax,fmx);
        vmx=Max(vmax2,vmx);
    }
    
    virtual void dyn_bfv(OneWindow *win,R & fmn,R &fmx,R & vmn,R & vmx) const
    {//  compute the function bound and arrow bound view ....
    }
    
    OnePlot(long w,int ddim=2,int nbgllist=0) :
    dim(ddim),
    Pmin(dinfty,dinfty,dinfty),Pmax(-dinfty,-dinfty,-dinfty),
    fmin(dinfty),fmax(-dinfty),vmax2(0),
    what(w),ngllists(nbgllist),gllists(0),
    oklist(nbgllist),setgllists(0),num(0){
    }
    
    void initlist()
    {
        if(! setgllists)
            if(ngllists>0)
            {
                oklist=0; //
                gllists= glGenLists(ngllists);
                setgllists=1;
                assert(gllists);
            }
    }
    
    void GLDraw(OneWindow *win);
    virtual ~OnePlot() {
        if(setgllists) glDeleteLists(gllists,ngllists);
    };
private: // pas de copy  car il y a des destructeurs dans les classes derives
    OnePlot(const OnePlot & );
    OnePlot & operator=(const OnePlot & );
};

template<class Mesh>
struct OnePlotMesh : public OnePlot
{
    const Mesh *Th;
    OnePlotMesh(const Mesh *T)
    : OnePlot(0,2,3),Th(T)
    {
        R2 P0,P1;
        Th->BoundingBox(P0,P1);
        Pmin=P0;
        Pmax=P1;
    }
    void Draw(OneWindow *win);
    
};

//  dual mesh (meshdual of the plugin fvdualmesh): polygonal control volumes, one around each vertex
//  of the primal mesh, and the finite volume solution (one value by control volume)
//  what = 60: the mesh, 61: the mesh and the values
struct OnePlotMeshD : public OnePlot
{
    KN<double> xy;      // the dual vertices (x,y)
    KN<double> cxy;     // the center of the control volumes (vertex of the primal mesh)
    KN<double> nv;      // the number of vertices of each control volume
    KN<double> cv;      // the vertices of the control volumes (anticlockwise)
    KN<double> be;      // the boundary edges (2 dual vertices)
    KN<double> belab;   // the label of the boundary edges
    KN<double> val;     // the value on each control volume (empty: the mesh only)
    vector<int> first;  // the first vertex of the control volume i in cv
    vector<R2> cmn,cmx; // the box of each control volume (probe)
    OnePlotMeshD(long w,PlotStream & f);
    void Draw(OneWindow *win);
    bool Probe(const R3 & P,R & val,R3 & vec,int & ncomp);
    R2 V(int k) const { return R2(xy[2*k],xy[2*k+1]);}
};

//  3d dual mesh (meshdual3 of the plugin fvdualmesh): the median dual of a mesh3, the control volume of a vertex
//  is made in each tetrahedron K of the 6 tetrahedra (centroid of K, vertex, middle of an edge, centroid of a
//  face); built here from the mesh3; the boundary: 3 quadrilaterals by boundary triangle (one by vertex)
//  what = 62: the mesh, 63: the mesh and the values (one value by vertex of the mesh3 = by control volume)
struct OnePlotMeshD3 : public OnePlot
{
    const Mesh3 *Th;
    KN<double> val;     // the value on each control volume (empty: the mesh only)
    FFGrid grid;        // the search of the tetrahedron of a point (Probe)
    OnePlotMeshD3(const Mesh3 *T,long w,PlotStream & f);
    bool Probe(const R3 & P,R & val,R3 & vec,int & ncomp);// the value of the control volume of P
    void Draw(OneWindow *win);
    void DrawSection(OneWindow *win,R3 N,R c,R fmn,R fmx,bool edges,bool withmesh);
    void DrawSection(OneWindow *win,R3 N,R c);// the section with the options of the plot (key c)
    void Color(OneWindow *win,R f,R fmn,R fmx) const;
    void DrawIsoDual(OneWindow *win,R fmn,R fmx);// key s: the isosurfaces (the faces between control volumes)
    vector<R> isovals;  // the iso values drawn (key s), for the value under the mouse (ProbeRay)
    bool isoshown;      // the isosurfaces drawn (key s)
    bool ProbeRay(const R3 & A,const R3 & B,OneWindow *win,R3 & P,R & val);// the first point of [A,B] on an isosurface
};

//  surface dual mesh (meshdualS of the plugin fvdualmesh): the median dual of a meshS, the control volume of a
//  vertex is made in each triangle K of the quadrilateral (vertex, middles of its 2 edges, centroid of K); built
//  here from the meshS; what = 64: the mesh, 65: the mesh and the values (one value by vertex of the meshS)
struct OnePlotMeshDS : public OnePlot
{
    const MeshS *Th;
    KN<double> val;     // the value on each control volume (empty: the mesh only)
    KN<long> bedges;    // [2b], [2b+1]: the vertices of the edges of the border of the surface (in one triangle)
    KN<char> bddm;      // [b]: 1 if the edge b of the border is an interface of a ddm (a boundary element -111111)
    FFGrid grid;        // the search of the triangle under the mouse
    OnePlotMeshDS(const MeshS *T,long w,PlotStream & f);
    void Draw(OneWindow *win);
    bool Probe(const R3 & P,R & val,R3 & vec,int & ncomp);
    void Color(OneWindow *win,R f,R fmn,R fmx) const;
    // the section by the plane (N,P) = c (key c, segment on the surface): segments P[2i],P[2i+1], the values V of
    // their control volumes (constant on each piece: a step function)
    void Section(R3 N,R c,std::vector<R3> & P,std::vector<R> & V) const;
};

struct OnePlotMesh3 : public OnePlot
{
    const Mesh3 *Th;
    //  cut plane: the section of the elements
    bool cutok;
    R3 lastcutN;
    R lastcutc;
    void DrawSection(ThePlot & plot,R3 N,R c);
    OnePlotMesh3(const Mesh3 *T)
    : OnePlot(0,3,3),Th(T),cutok(false),lastcutc(0)
    {
        Pmin=Th->Pmin;
        Pmax=Th->Pmax;
        //Th->BoundingBox(Pmin,Pmax);
    }
    void Draw(OneWindow *win);
};

struct OnePlotMeshS : public OnePlot
{
    const MeshS *Th;
    OnePlotMeshS(const MeshS *T)
    : OnePlot(0,3,3),Th(T)
    {
        Pmin=Th->Pmin;
        Pmax=Th->Pmax;
        //Th->BoundingBox(Pmin,Pmax);
    }
    void Draw(OneWindow *win);
    void Section(R3 N,R c,std::vector<R3> & P) const;// the section by the plane (N,P) = c: segments P[2i],P[2i+1]
};

struct OnePlotMeshL : public OnePlot
{
    const MeshL *Th;
    OnePlotMeshL(const MeshL *T)
    : OnePlot(0,3,3),Th(T)
    {
        Pmin=Th->Pmin;
        Pmax=Th->Pmax;
        //Th->BoundingBox(Pmin,Pmax);
    }
    void Draw(OneWindow *win);
};

template<class Mesh>
struct OnePlotFE: public OnePlot
{
    const Mesh *Th;
    // long nsub;
    KN<double> v;
    KN<Complex> vc;
    KN<R2> Psub;
    KN<int> Ksub;
    int cas; // in cas of complex  chaage interpertation of complex value
    OnePlotFE(const Mesh *T,long w,PlotStream & f);
    void Draw(OneWindow *win);
    void DrawPretty(OneWindow *win,bool elev);
    FFGrid grid;
    bool Probe(const R3 & P,R & val,R3 & vec,int & ncomp);
    //  pretty rendering: the values of the iso lines (keys n, N), marks on the color bar
    vector<R> isovals;
    bool showisovals;
    void DrawMeshOnSurface(ThePlot & plot,bool border);
    void dyn_bfv(OneWindow *win,R & fmn,R &fmx,R & vmn,R & vmx) const ;
    bool  vc2v();
    bool  NextCase() { cas++; return vc2v();}
};

struct OnePlotFE3: public OnePlot
{
    const Mesh3 *Th;
    long nsub;
    KN<double> v;
    KN<Complex> vc;
    KN<R3> Psub;
    KN<int> Ksub;
    int cas; // in cas of complex  chaage interpertation of complex value
    
    // the boundary faces of the mesh ( 4*k+e : face e of the tet k) to plot the function on the boundary
    vector<int> bfaces;
    vector<int> bedges;// the sharp edges of the boundary (2 vertices by edge), to see the shape of the domain
    //  pretty rendering: the gradient of the function at the vertices (normal of the isosurfaces)
    vector<R3> gradv;
    void ComputeGradV();
    void DrawBoundaryPretty(OneWindow *win,bool plotmesh);
    void DrawBoundaryMesh();
    FFGrid grid;
    bool Probe(const R3 & P,R & val,R3 & vec,int & ncomp);
    bool ProbeRay(const R3 & A,const R3 & B,OneWindow *win,R3 & P,R & val);
    bool bfacesok;
    bool noddm;// cmm: ddmborder=0: the boundary faces of label -111111 (the interfaces of a ddm) not in bfaces
    bool bconstant;// the function is (nearly) constant on the boundary => isosurfaces by default
    R bval;// the value on the boundary if bconstant
    //  pretty rendering: the values of the isosurfaces (marks on the color bar), shown or not
    vector<R> isovals;
    bool showisovals;
    //  p0: the function is constant on each element => one color by element (no iso line, no isosurface),
    //  and the isosurfaces are replaced by the elements with a value greater than a threshold
    bool p0;
    //  key S (default): a P0 function drawn smooth, the means at the vertices (weighted by the volumes) interpolated
    //  in the tetrahedra: then drawn as a continuous function (isosurfaces, as medit); vsmooth3state -1 not known
    KN<double> vsmooth3;
    int vsmooth3state,vsmooth3cas;// vsmooth3cas: the part of a complex function (key k) of vsmooth3
    bool SmoothP0Values();
    R lastthreshold;
    //  exploded view of a P0 function: the elements with the same value are moved away from the center
    //  (each element if there are too many values), expdir = the direction of the move of each element
    vector<R3> expdir;
    R lastexplode;
    void BuildExplode();
    void DrawThreshold(OneWindow *win,R thr,bool plotmesh,R explode);
    void BoundaryConstant();
    void DrawBoundaryEdges(ThePlot & plot);
    //  cut plane (N,P) = c : the function on the section of the mesh
    int lastcutaxis,lastcutmode;
    R lastcutpos;
    R3 lastcutN;
    void DrawSection(OneWindow *win,R3 N,R c,bool plotmesh,R thr);
    int lastmode;// to rebuild the graphic list if the kind of plot change
    void BuildBoundaryFaces();
    void DrawBoundary(OneWindow *win,bool plotmesh);
    void DrawIsoSurfaces(OneWindow *win);
    void DrawArrows(OneWindow *win);
    //  a global plot of local meshes (the pieces of the processes, plot(..., comm=)): the pieces of the same function
    //  analysed together (GroupAnalysis, by the first piece) as one function on the union of the meshes: the tets of
    //  the overlap drawn once (dup: drawn by an other piece), the boundary of the union (not the interfaces between the
    //  processes), the P0 smoothing over all the pieces, the isosurfaces by default or not for all the pieces, and
    //  the translucent isosurfaces of all the pieces drawn by the last piece, level by level (as in sequential)
    vector<OnePlotFE3 *> group;// the pieces of the function (empty or 1: alone)
    vector<char> dup;
    bool groupok,groupsmooth;
    int groupcas;
    bool Dup(int k) const { return !dup.empty() && dup[k];}
    bool Grouped() const { return group.size()>1;}
    void FindGroup(ThePlot & plot,vector<OnePlotFE3 *> & G);
    void GroupAnalysis(ThePlot & plot,bool smooth);
    void BuildBoundaryEdges();

    OnePlotFE3(const Mesh3 *T,long w,PlotStream & f)
    :OnePlot(w,3,5),Th(T),cas(2),bfacesok(false),noddm(false),bconstant(false),bval(0),showisovals(false),p0(false),vsmooth3state(-1),vsmooth3cas(-1),lastthreshold(0),lastexplode(0),lastmode(-1),lastcutaxis(0),lastcutmode(-1),lastcutpos(-1),groupok(false),groupsmooth(false),groupcas(-1)
    {
        Pmin=Th->Pmin;
        Pmax=Th->Pmax;
        
        f >> Psub ;
        f >> Ksub ;
        if(what<10)
            f >>  v;
        else
            f >> vc;
        vc2v();
        if(debug>3) cout << "OnePlotFE3" << Th <<" " << what<< " " << nsub <<" " << v.N() << endl
            << "       Pmin " << Pmin << " Pmax  " << Pmax << endl;
        ffassert(f.good());
        
    }
    void Draw(OneWindow *win);
    bool  vc2v();
    bool  NextCase() { cas++; return vc2v();}
};


struct OnePlotFES: public OnePlot
{
    const MeshS *Th;
    long nsub;
    KN<double> v;
    KN<Complex> vc;
    KN<R2> Psub;
    KN<int> Ksub;
    int cas; // in cas of complex  chaage interpertation of complex value
    
    FFGrid grid;
    bool Probe(const R3 & P,R & val,R3 & vec,int & ncomp);
    // the section by the plane (N,P) = c: segments P[2i],P[2i+1] and the values V (scalar or |vector|) at their ends
    void Section(R3 N,R c,std::vector<R3> & P,std::vector<R> & V) const;
    //  the values drawn: v, or for a P0 scalar function (constant on each triangle) with smooth=true (key S) the
    //  values at the vertices (mean of the triangles around, weighted by the areas) interpolated in the triangles
    int p0state;// -1: not known, 0: not P0, 1: P0
    KN<double> vsmooth;
    int vsmoothcas;
    const KN<double> & DrawnValues(bool smooth,ThePlot & plot);// plot: the other pieces of the same function (global plot)
    //  pretty rendering: the iso lines on the colors (keys n, N, on/off with o), their values (marks on the color bar)
    vector<R> isovals;
    bool showisovals;
    OnePlotFES(const MeshS *T,long w,PlotStream & f)
    :OnePlot(w,3,5),Th(T),cas(2),p0state(-1),vsmoothcas(-1),showisovals(false)
    {
        Pmin=Th->Pmin;
        Pmax=Th->Pmax;
        
        f >> Psub ;
        f >> Ksub ;
        if(what<10)
            f >>  v;
        else
            f >> vc;
        vc2v();
        if(debug>3) cout << "OnePlotFES :" << Th <<" " << what<< " " << nsub <<" " << v.N() << endl
            << "       Pmin " << Pmin << " Pmax  " << Pmax << endl;
        ffassert(f.good());
        
    }
    void DrawArrows(OneWindow *win);// pretty rendering: one arrow by vertex, the colormap of the norm (as OnePlotFE3)
    void Draw(OneWindow *win);
    bool  vc2v();
    bool  NextCase() { cas++; return vc2v();}
};

struct OnePlotFEL: public OnePlot
{
    const MeshL *Th;
    long nsub;
    KN<double> v;
    KN<Complex> vc;
    KN<R1> Psub;
    KN<int> Ksub;
    int cas; // in cas of complex  chaage interpertation of complex value
    
    OnePlotFEL(const MeshL *T,long w,PlotStream & f)
    :OnePlot(w,3,5),Th(T),cas(2)
    {
        Pmin=Th->Pmin;
        Pmax=Th->Pmax;
        
        f >> Psub ;
        f >> Ksub ;
        if(what<16)
            f >>  v;
        else
            f >> vc;
        vc2v();
        if(debug>3) cout << "OnePlotFEL :" << Th <<" " << what<< " " << nsub <<" " << v.N() << endl
            << "       Pmin " << Pmin << " Pmax  " << Pmax << endl;
        ffassert(f.good());
        
    }
    void Draw(OneWindow *win);
    void DrawGraph(OneWindow *win);
    bool Graph1d(R2 & Pmn,R2 & Pmx,bool lx=false,bool ly=false) const;
    bool  vc2v();
    bool  NextCase() { cas++; return vc2v();}
};

struct OnePlotCurve: public OnePlot {
    KN<double> xx,yy,zz,cc;
    int cas;
    bool Graph1d(R2 & Pmn,R2 & Pmx,bool lx=false,bool ly=false) const;
    OnePlotCurve(PlotStream & f,int nfield=2,ThePlot *theplot=0);
    void Draw(OneWindow *win);
    void  dyn_bfv(OneWindow *win,R & fmn,R &fmx,R & vmn2,R & vmx2) const;
     bool  NextCase() { cas++; return false;}
};

struct OnePlotBorder: public OnePlot {
    vector<vector<pair<long,R3> > > data;
    OnePlotBorder(PlotStream & f);
    void Draw(OneWindow *win);
};


struct OnePlotHMatrix: public OnePlot
{
    int si;
    int sj;
    long nbdense;
    long nblr;
    std::vector<std::pair<int,int>> offsetsdense;
    std::vector<std::pair<int,int>> sizesdense;
    std::vector<std::pair<int,int>> offsetslr;
    std::vector<std::pair<int,int>> sizeslr;
    std::vector<int> rankslr;
    std::vector<double> compression;

    OnePlotHMatrix(long w, PlotStream & f)
    :OnePlot(w)
    {
        //dim = 2;
        Pmin = R3(0,0,0);
        Pmax = R3(1,1,0);

        int offseti, offsetj;
        int sizei, sizej;
        int rank;

        f >> si;
        f >> sj;
        f >> nbdense;
        f >> nblr;

        offsetsdense.resize(nbdense);
        sizesdense.resize(nbdense);
        offsetslr.resize(nblr);
        sizeslr.resize(nblr);
        rankslr.resize(nblr);
        compression.resize(nblr);

        for (int i=0;i<nbdense;i++) {
          f >> offseti;
          f >> offsetj;
          f >> sizei;
          f >> sizej;
          offsetsdense[i] = std::pair<int,int>(offseti,offsetj);
          sizesdense[i] = std::pair<int,int>(sizei,sizej);
        }

        for (int i=0;i<nblr;i++) {
          f >> offseti;
          f >> offsetj;
          f >> sizei;
          f >> sizej;
          f >> rankslr[i];
          f >> compression[i];
          offsetslr[i] = std::pair<int,int>(offseti,offsetj);
          sizeslr[i] = std::pair<int,int>(sizei,sizej);
        }

        ffassert(f.good());
    }
    void Draw(OneWindow *win);
};

// add 11/12/2008 for gestion of error FH  (what -1)
struct OnePlotError: public OnePlot {
    long item;
    OnePlotError(PlotStream & f)
    : OnePlot(-1)
    {    f >> item;
    }
    void Draw(OneWindow *win) ;
    
};



class ThePlot
{
public:
    int count;
    int state; // 0 new
    GLint gllist;
    KN<R> colors;
    bool hsv; // hsv  type
    KN<R> boundingbox;
    double coeff;
    bool wait;
    bool value;
    bool pValue;// value= given in the script (then it also shows or hides the color bar)
    int p0mode;// the field p0=smooth (1) or p0=element (0) of cmm (as the key S), -1: not given
    bool ddmborder;// the field ddmborder=0 of cmm: the borders of label -111111 (the interfaces of a ddm) not drawn
    R zfactor;// plot(..., zfactor=): z = value*zfactor (a dilated view): the values z/zfactor written on the axis z
    bool fill;
    bool aspectratio;
    bool clean;
    bool uaspectratio;
    bool pViso,pVarrow;
    bool withiso;
    bool witharrow;
    
    long  Niso,Narrow;
    R3 Pmin,Pmax,PminT,PmaxT;//  with R -> true bound
    R  fmin,fmax,fminT,fmaxT; // with  bound with previous plot.
    R  vmax2;
    KN<R> Viso,Varrow;
    int nbN; // intensity for plotting surface normal
    bool bw;
    string * psfile;
    string * cm;
    
    bool grey;
    bool greyo;
    bool drawborder;
    bool drawmeshes;
    bool add,keepPV,pNormalT;
    int periodNormalT;
    double echelle;
    double ArrowSize;
    vector<Mesh *> Ths;
    vector<Mesh2 *> Ths2;
    vector<Mesh3 *> Ths3;
    vector<MeshS *> ThsS;
    vector<MeshL *> ThsL;
    list<OnePlot *> plots;
    bool changeViso,changeVarrow,changeColor,changeBorder,changeFill;
    R3 Pvue,Peyes;
    R alpha;
    R coefr;
    R z0; //  z pour les objets 2d.
    R ZScale;
    //  for 3d plot jan 2009
    int  plotdim;
    bool blockwin, plotNormalT, changePlotdim;
    R theta, phi, dcoef, focal;
    int datadim;
    // 1d graph a la gnuplot (true if the plot contains only 2d curves
    //  or scalar FE functions on a meshL along the x axis)
    bool graph1d;
    int nbcurves;
    bool GraphBound(R2 & Pmn,R2 & Pmx,bool lx=false,bool ly=false) const;
    //  options of the 1d graph given in the comment (cmm=) of the plot:
    //    cmm="title | xlabel=... | ylabel=... | legend=name1,name2,... | logx | logy | xrange=a:b | yrange=a:b"
    string gtitle,gxlabel,gylabel;
    vector<string> glegend;
    int glogx,glogy;// -1 not given, 1 log scale
    bool gfixx,gfixy;// xrange=, yrange= given: the fixed bounds gxr, gyr of the axis (as in ffmedit)
    double gxr[2],gyr[2];
    void GraphOptions();
    // 2D
    long winnum;
    bool NextCase();
    
    bool Change() const  { return changeViso||changeVarrow||changeColor||changeBorder||changeFill;}
    ~ThePlot()
    {
        for (list<OnePlot *>::iterator i= plots.begin();i != plots.end(); ++i)
            if(*i) delete *i;
        //  the meshes: destroy (the reference counter), not delete: a mesh may be shared with the next plots (the
        //  same mesh kept by ffMeshReadCached, or sent as the one of the previous plot: increment)
        for (vector<Mesh *>::iterator i= Ths.begin();i != Ths.end(); ++i)
            if(*i) (*i)->destroy();
        for (vector<Mesh2 *>::iterator i= Ths2.begin();i != Ths2.end(); ++i)
            if(*i) (*i)->destroy();
        for (vector<Mesh3 *>::iterator i= Ths3.begin();i != Ths3.end(); ++i)
            if(*i) (*i)->destroy();
        for (vector<MeshS *>::iterator i= ThsS.begin();i != ThsS.end(); ++i)
            if(*i) (*i)->destroy();
        for (vector<MeshL *>::iterator i= ThsL.begin();i != ThsL.end(); ++i)
            if(*i) (*i)->destroy();
        
    }
    ThePlot(PlotStream & fin,ThePlot *old , int kcount);
    
    void Draw(OneWindow *win) ;
    void DrawHelp(OneWindow *win) ;
    void DrawHelpAll(OneWindow *win) ;
    void PrettyPlots(OneWindow *win,bool & prettyiso,bool & prettyarrow) const;
    
    struct RGB  { float r,g,b;
        void set(int k,int nb,ThePlot *theplot )
        {
            DefColor(r,g,b, k,nb,theplot->hsv,theplot->grey,theplot->colors);
        }
    } ;
    vector<RGB>  tbc;
    void color(int i,R alpha=1.) {
        ffassert(tbc.size());
        if(ffglutBlackBg && (i==0 || i==1)) i=1-i;// black background (key b): white and black exchanged
        RGB c(tbc[min(max(0,i),(const int) tbc.size()-1)]);
        if(alpha<1) {
            R a1=1.-alpha;
            c.r=c.r*alpha+a1;
            c.g=c.g*alpha+a1;
            c.b=c.b*alpha+a1;
            
            // cout << " aaaa" << alpha << endl;
        }
        glColor4f(c.r,c.g,c.b,alpha);
    }
    void  SetColorTable(int nb);
    //  pretty rendering: the colors of the iso lines in the colormap (cmap >=0), see colorv
    int cmap;
    R cmapfmn,cmapfmx;
    void colorv(int i,R val);
    void SetDefIsoV(int niso=0,int narr=0,R fmn=1.,R fmx=-1.,R vmn=1.,R vmx=-1.);
    void DrawIsoT(const R2 Pt[3],const R ff[3],const R * Viso,int NbIso, R rapz=1);
    void DrawIsoTfill(const R2 Pt[3],const R ff[3],const R * Viso,int NbIso, R rapz=1);
    void DrawIsoT(const R3 Pt[3],const R ff[3],const R3 Nt[3],const R * Viso,int NbIso,bool changePlotdim, int viewdim,R rapz=1);
    void DrawIsoTfill(const R3 Pt[3],const R ff[3],const R3 Nt[3],const R * Viso,int NbIso,bool changePlotdim,int viewdim, R rapz=1);
    void DrawIsoEfill(const R3 Pt[2],const R ff[2],const R3 Nt[2],const R * Viso,int NbIso,bool changePlotdim,int viewdim, R rapz=1);
    void dyn_bfv(OneWindow *win,R & fmn,R &fmx,R & vmn,R & vmx) const ;
    
};

class OneWindow {
public:
    int countdisplay;// for bug mojave 
    ThePlot *theplot;
    list<ThePlot*> lplots;//  to store some plot
    list<ThePlot*>::iterator icurrentPlot;//=lplots.begin();
    int lplotssize;
    
    int height,width;
    R2 Bmin,Bmax;
    R2 oBmin,oBmax;// orign box
    R zmin,zmax;
    R hpixel;// taille pixel en coordonne x,y,z
    int xold,yold;
    bool windowdump,windowdumppng,help;
    bool helpall;// ? once: the help of the current plot, ? twice: all the keys
    int showhx;// spacing of the lines of Show (0: default)
    
    GLdouble modelMatrix[16];
    GLdouble projMatrix[16];
    GLint viewport[4];
    
    int  plotdim, viewdim;
    R theta, phi, coef_dist, focal, dtheta;
    R  rapz,rapz0;
    R3 Bmin3,Bmax3,Pvue3;
    R3 cam;
    bool withlight;
    bool changearrow,changeiso;// to rebuild de graphic list if neccessary
    bool keepPV,init,pNormalT,changePlotdim;
    // 1d graph a la gnuplot
    bool graphgrid,graphkey;// show the grid, the key
    //  pretty rendering of the 3d plots (key R): continuous colors (texture of the colormap),
    //  smooth normals, specular light, gradient background, color bar (key v), colormap (key C)
    bool pretty,prettybar;
    int prettybarSaved;// the state of the key v before a plot with value= (-1: none)
    int cmapkind;// 0 turbo, 1 viridis, 2 cool to warm, 3 rainbow of FreeFEM, 4 grey, 5 the colors hsv= of the plot
    bool cmapchosen;// the colormap is chosen with the key C (then hsv= does not change it)
    GLuint cmaptex;
    int cmaptexkind;
    bool Pretty3d() const { return pretty && plotdim==3 && !Graph1d();}
    bool PrettyOn() const { return pretty && !Graph1d();}// 2d and 3d
    bool probe;// show the value of the function under the mouse (key P)
    bool isolines;// pretty rendering 2d with fill: the iso lines on the colors (key o)
    bool axes;// the axes x, y (and z in 3d) with the tics and the values (key j)
    void DrawAxes();
    void DrawAxis(const R3 & A,const R3 & B,R vmin,R vmax,const R2 & C,R gap,const char *name);
    void DrawProbe();
    GLuint ColormapTexture();
    void DrawBackground();
    void DrawColorBar(R fmn,R fmx,R x0,const char *title,const vector<R> *marks=0);
    int graphstyle;// 0 lines, 1 lines and points, 2 points
    bool graphlogx,graphlogy;// log scale
    int userlogx,userlogy;// log scale asked with the keys x, y (-1: no, so the option of the plot)
    //  cut plane of the 3d function: cutaxis = 0 no cut, 1,2,3 plane orthogonal to the axis x,y,z at the beginning
    //  cutN = the normal of the plane (can be rotated)
    //  cutpos = position of the plane in the bounding box of the mesh (between 0 and 1)
    int cutaxis;
    //  2d: cut line of the function (key c): 0 no, 1 horizontal (u(x) at y = const), 2 vertical,
    //  3 segment cutA cutB (shift + left button); the 1d graph of the function along the line in a
    //  panel at the bottom of the window
    int cut2d;
    R2 cutA,cutB;
    R2 cutP;// 2d: last mouse point of the translation of the segment
    int cutdrag;// 2d segment drag: 0 none, 1 new segment, 2 end A, 3 end B, 4 translation
    bool Cut2d() const { return cut2d && plotdim==2 && !Graph1d();}
    int Cut2dPanel() const;// height (pixel) of the panel of the graph, 0 without cut line
    bool Cut2dLine(R2 & A,R2 & B) const;
    R2 ScreenToWorld2(int x,int y) const;
    void MoveCut2d(R d);
    void DrawCut2d();
    //  3d: plane cut of the 3d function (key c): 0 no, 1 x = const, 2 y = const, 3 z = const (the plane of the
    //  cut F1, moved by < >), the 2d section of the function in a panel at the bottom of the window
    int cut3d;
    bool Cut3d() const { return cut3d && plotdim==3 && theplot && theplot->datadim==3;}
    int Cut3dPanel() const;// height (pixel) of the panel of the section, 0 without cut plane
    void DrawCut3d();
    void DrawCut3dSurface(R3 N,R c,int a,int iu,int iv,R rx0,R rw,R xs1,R ry0,R rh,bool withgraph);// key c on a meshS
    //  the 1d cut of the section, beside it in the panel: the horizontal line v = cut3A.y (cut3line 0, the middle
    //  of the section until shift + click) or the segment [cut3A, cut3B] (cut3line 1, shift + drag), in the
    //  coordinates (u,v) of the plane
    R2 cut3A,cut3B;
    int cut3line;
    bool cut3set,cut3drag;
    R cut3box[6];      // the section in the panel: rx0, ry0, rw, rh (pixel), scale, and umin, vmin in cut3uv
    R2 cut3uv;
    bool InCut3Box(int x,int y,R2 & uv) const;// the mouse (x,y) on the section: its coordinates (u,v)
    R3 Cut3Point(const R2 & uv) const;// the point of the cut plane of coordinates (u,v)
    //  the curves ts[k], vs[k] of the cut in the box [x0,x1]x[y0,y1] (2d cut line and 1d cut of the 3d section)
    void DrawCutGraph(R x0,R y0,R x1,R y1,const vector< vector<R> > & ts,const vector< vector<R> > & vs,
                      const char *xlabel,R dtmax);
    R cutpos;
    R3 cutN;
    void RotateCut(R ah,R av);
    //  the keys of medit: F1 cut plane on/off, F2 edit (the left button rotates the plane),
    //  F3 freeze (the plane is fixed on the object: the mouse turns the object and the plane)
    bool cutedit,cutfreeze;
    R explode;// 3d P0 function: coefficient of the exploded view (0 no)
    bool SetCutPlane(const R3 & Pmn,const R3 & Pmx,R3 & N,R & c);
    bool SetCutPlanePlot(R3 & N,R & c);// the cut plane in the bounding box of all the items of the plot
    GLdouble cuteq[4];// the equation of the clip plane (kept side: >= 0), when cutaxis
    void zoomat(int w,int h,R coef);
    R threshold;// 3d P0 function: plot the elements with a value > min + threshold*(max-min)
    bool isosurf;// 3d scalar function: switch between the isosurfaces and the function on the boundary of the mesh
    int xmouse,ymouse;// mouse position in pixel (to show the coordinates)
    //  the options changed with the keys f, v, m, B, b/g and 3, kept for all the plots of the window (the previous
    //  ones with p, the next ones): -1 = the option of the plot (not changed with the key), else 0/1 (3: the
    //  plotdim 2 or 3 of a 2d function)
    int ovFill,ovValue,ovMeshes,ovBorder,ovGrey,ovPlotdim;
    int ovNiso,ovNarrow;// the numbers of iso values and arrows changed with the keys n, N: kept for all the plots
    int isodefault;// 3d scalar function: isosurfaces (1) or the function on the boundary (0) by default, chosen on the
                   // first plot of the window (function constant on the boundary) and kept for the next plots (-1: not set)
    bool p0smooth;// key S: a P0 function on a surface mesh drawn smooth (default, as medit) or by element
    int p0smoothSaved;// the state of the key S before a plot with p0= in cmm (-1: none)
    //  shift + left button on a surface mesh (meshS, 3d view): a segment on the surface, the graph of the functions
    //  along it in a panel at the bottom; the curve: the section of the surface by the plane through the 2 points
    //  which contains the direction of the view (the surface under the segment on the screen), the piece through A
    bool sseg,ssegdrag,ssegok;// the segment asked, being drawn, its 2 points found on the surface
    int ssegpick;// at the next display, the points to find from the pixels: 1 = A and B, 2 = B
    int ssegx[2],ssegy[2];// the pixels of A and B (from the top left corner)
    R3 ssegA,ssegB,ssegN;// the points on the surface, the normal of the plane of the section
    bool SurfaceOnly() const;// the plot has functions on surface meshes and no volume
    bool SurfaceColorsOnly() const;// the functions on surface meshes are colors only (at most 2 values each)
    bool SurfSeg() const { return sseg && ssegok && plotdim==3 && !Cut3d() && SurfaceOnly();}
    void ResolveSurfSeg();// the points A, B on the surface: the depth of their pixels (after the scene is drawn)
    void DrawSurfSeg();// the curve on the surface and the graph in the panel
    bool Graph1d() const { return theplot && theplot->graph1d && plotdim==2;}
    void GraphBox(int &x0,int &y0,int &x1,int &y1) const;// the box of the axis in pixel
    void DrawGraph();
    //double  aspx, aspy, echx,echy,ech,rxmin,rxmax,rymin,rymax;
    OneWindow(int h,int w,ThePlot *p);
    void DefaultView(int state) ;
    bool  NextCase() ;
    void  SetView() ;
    void MoveXView(R dx,R dy) ;
    void set(ThePlot *p);
    void add(ThePlot *p);
    void cadre(R2 A,R2 B);
    void cadreortho(R2 A,R2 B);
    void getcadre(double &xmin,double &xmax,double &ymin,double &ymax);
    void Display();
    void resize(int w,int h);
    void zoom(int w,int h,R coef);
    void zoom(R coef);
    float GetHeigthFont(){return 10;}
    void color(int i,R alpha=1) {theplot->color(i,alpha);}
    void FillRect(R x0,R y0,R x1,R y1);
    void PlotValue(const KN_<double> & Viso,int  k0,const char * cmm);
    void DrawCommentaire(const char * cm,R x,R y);
    void SetScreenView() const ;
    void Show(const char *str,int i);
    void   setLighting();
    void unsetLighting();
    void Seg(R2 A, R2 B) const  {
        glVertex3d(A.x,A.y,theplot->z0);
        glVertex3d(B.x,B.y,theplot->z0);
    }
    void Seg3(R3 A, R3 B) const  {
        glVertex3d(A.x,A.y,A.z);
        glVertex3d(B.x,B.y,B.z);
    }
    
    int InRecScreen(R2 P1,R2 P2) const
    {
        R2 Pmn=Minc(P1,P2),Pmx=Maxc(P1,P2);
        return (Pmx.x >= Bmin.x) && (Pmn.x <= Bmax.x) && (Pmx.y >= Bmin.y) && (Pmn.y <= Bmax.y);
    }
    int InRecScreen(R3 P1,R3 P2) const
    {
        R3 Pmn=Minc(P1,P2),Pmx=Maxc(P1,P2);
        return (Pmx.x >= viewport[0]) && (Pmn.x <= viewport[2]) && (Pmx.y >= viewport[1]) && (Pmn.y <= viewport[3]);
    }
    
    
};

void plot(double x,double y,const char *cmm,int font=-1);
void plot(double x,double y,double i,int fint = -1);

extern map<int,OneWindow*> AllWindows;

inline OneWindow* CurrentWin()
{
    OneWindow* w= AllWindows[glutGetWindow()];
    ffassert(w);
    return w;
}

