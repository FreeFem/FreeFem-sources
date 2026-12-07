/* clang-format off */
//ff-c++-LIBRARY-dep: mmg [scotch] [mshmet]
//ff-c++-cpp-dep:
/* clang-format on */

#include "ff++.hpp"
#include <cstring>// memcpy, ... (not "memory.h": the one of libMesh with [libMesh])
#include "mmg/libmmg.h"
#include "GenericMesh.hpp"
#include "mshmetS.hpp"// mmgs(Th, u, ...): the metric of the solutions on a meshS (shared with mshmet)
#include "mmgsS.hpp"// mmgs(Th, ..., periodic=): the periodic pass (shared with parmmgs)
#include "mmg3S.hpp"// mmg3d(Th, ..., periodic=): the periodic pass in 3d (shared with parmmg3d)
#ifdef WITH_mshmet
#include "mshmet3.hpp"// mmg3d(Th, u, ...): the metric of the solutions on a mesh3 by the mshmet library
#endif

using namespace Fem2D;

template<class ffmesh> int ffmesh_to_MMG5_pMesh(const ffmesh &, MMG5_pMesh&);

template<>
int ffmesh_to_MMG5_pMesh<Mesh>(const Mesh &Th, MMG5_pMesh& mesh) {
  int nVertices       = Th.nv;
  int nTriangles      = Th.nt;
  int nQuadrilaterals = 0;
  int nEdges          = Th.neb;

    if ( MMG2D_Set_meshSize(mesh,nVertices,nTriangles,
                           nQuadrilaterals,nEdges) != 1 ) {
      exit(EXIT_FAILURE);
    }

    for (int k = 0; k < Th.nv; k++) {
      if ( MMG2D_Set_vertex(mesh,Th.vertices[k].x,Th.vertices[k].y,
                           Th.vertices[k].lab, k+1) != 1 ) {
        exit(EXIT_FAILURE);
      }
    }

    for (int k = 0; k < Th.nt; k++) {
      const Triangle &K(Th[k]);
      if ( MMG2D_Set_triangle(mesh,Th.operator()(K[0])+1,Th.operator()(K[1])+1,
                                Th.operator()(K[2])+1,K.lab,k+1) != 1 ) {
        exit(EXIT_FAILURE);
      }
    }

    for (int k = 0; k < Th.neb; k++) {
      const Mesh::BorderElement &K(Th.be(k));
      if ( MMG2D_Set_edge(mesh,Th.operator()(K[0])+1,Th.operator()(K[1])+1,
                             K.lab,k+1) != 1 ) {
        exit(EXIT_FAILURE);
      }
    }

  return 0;
}

template<>
int ffmesh_to_MMG5_pMesh<Mesh3>(const Mesh3 &Th, MMG5_pMesh& mesh) {
  int nVertices       = Th.nv;
  int nTetrahedra     = Th.nt;
  int nPrisms         = 0;
  int nTriangles      = Th.nbe;
  int nQuadrilaterals = 0;
  int nEdges          = 0;

    if ( MMG3D_Set_meshSize(mesh,nVertices,nTetrahedra,nPrisms,nTriangles,
                           nQuadrilaterals,nEdges) != 1 ) {
      exit(EXIT_FAILURE);
    }

    for (int k = 0; k < Th.nv; k++) {
      if ( MMG3D_Set_vertex(mesh,Th.vertices[k].x,Th.vertices[k].y,
                           Th.vertices[k].z, Th.vertices[k].lab, k+1) != 1 ) {
        exit(EXIT_FAILURE);
      }
    }

    for (int k = 0; k < Th.nt; k++) {
      const Tet &K(Th.elements[k]);
      if ( MMG3D_Set_tetrahedron(mesh,Th.operator()(K[0])+1,Th.operator()(K[1])+1,
                                Th.operator()(K[2])+1,Th.operator()(K[3])+1,K.lab,k+1) != 1 ) {
        exit(EXIT_FAILURE);
      }
    }

    for (int k = 0; k < Th.nbe; k++) {
      const Triangle3 &K(Th.be(k));
      if ( MMG3D_Set_triangle(mesh,Th.operator()(K[0])+1,Th.operator()(K[1])+1,Th.operator()(K[2])+1,
                             K.lab,k+1) != 1 ) {
        exit(EXIT_FAILURE);
      }
    }

  return 0;
}

template<>
int ffmesh_to_MMG5_pMesh<MeshS>(const MeshS &Th, MMG5_pMesh& mesh) {
  int nVertices       = Th.nv;
  int nTetrahedra     = 0;
  int nPrisms         = 0;
  int nTriangles      = Th.nt;
  int nQuadrilaterals = 0;
  int nEdges          = Th.nbe;

    if ( MMGS_Set_meshSize(mesh,nVertices,nTriangles,nEdges) != 1 ) {
      exit(EXIT_FAILURE);
    }

    for (int k = 0; k < Th.nv; k++) {
      if ( MMGS_Set_vertex(mesh,Th.vertices[k].x,Th.vertices[k].y,
                           Th.vertices[k].z, Th.vertices[k].lab, k+1) != 1 ) {
        exit(EXIT_FAILURE);
      }
    }

    for (int k = 0; k < Th.nt; k++) {
      const TriangleS &K(Th.elements[k]);
      if ( MMGS_Set_triangle(mesh,Th.operator()(K[0])+1,Th.operator()(K[1])+1,Th.operator()(K[2])+1,
                             K.lab,k+1) != 1 ) {
        exit(EXIT_FAILURE);
      }
    }

    for (int k = 0; k < Th.nbe; k++) {
      const BoundaryEdgeS &K(Th.be(k));
      if ( MMGS_Set_edge(mesh,Th.operator()(K[0])+1,Th.operator()(K[1])+1,
                             K.lab,k+1) != 1 ) {
        exit(EXIT_FAILURE);
      }
    }

  return 0;
}

template<class ffmesh> int MMG5_pMesh_to_ffmesh(const MMG5_pMesh&, ffmesh *&);

template<>
int MMG5_pMesh_to_ffmesh<Mesh>(const MMG5_pMesh& mesh, Mesh *&T_TH) {
    int ier;

    int nVertices   = 0;
    int nTriangles  = 0;
    int nEdges      = 0;

    if ( MMG2D_Get_meshSize(mesh,&nVertices,&nTriangles,NULL,
                       &nEdges) !=1 ) {
      ier = MMG5_STRONGFAILURE;
    }

    Vertex *v = new Vertex[nVertices];
    Triangle *t = new Triangle[nTriangles];
    Triangle *tt = t;
    Mesh::BorderElement *b = new Mesh::BorderElement[nEdges];
    Mesh::BorderElement *bb = b;
    int k;

    int corner, required;

    for (k = 0; k < nVertices; k++) {
      if ( MMG2D_Get_vertex(mesh,&(v[k].x),&(v[k].y),
                                   &(v[k].lab),&(corner),&(required)) != 1 ) {
        cout << "Unable to get mesh vertex " << k << endl;
        ier = MMG5_STRONGFAILURE;
      }
    }

    for ( k=0; k<nTriangles; k++ ) {
      int iv[3], lab;
      if ( MMG2D_Get_triangle(mesh,
                              &(iv[0]),&(iv[1]),
                              &(iv[2]),
                              &(lab),&(required)) != 1 ) {
        cout << "Unable to get mesh triangle " << k << endl;
        ier = MMG5_STRONGFAILURE;
      }
      for (int i=0; i<3; i++)
        iv[i]--;
      tt++->set(v, iv[0], iv[1], iv[2], lab);
    }

    for ( k=0; k<nEdges; k++ ) {
      int iv[2], lab, ridge;
      if ( MMG2D_Get_edge(mesh,
                          &(iv[0]),&(iv[1]),
                          &(lab),&(ridge),&(required)) != 1 ) {
        cout << "Unable to get mesh edge " << k << endl;
        ier = MMG5_STRONGFAILURE;
      }
      for (int i=0; i<2; i++)
        iv[i]--;
      bb++->set(v, iv[0], iv[1], lab);
    }

    T_TH = new Mesh(nVertices, nTriangles, nEdges, v, t, b);

    if (verbosity > 1) {
      cout << "transformation maillage --> mesh " << endl;
      cout << "vertices =" << nVertices << endl;
      cout << "triangles =" << nTriangles << endl;
      cout << "edges =" << nEdges << endl;
      cout << "T_TH" << T_TH->nv << " " << T_TH->nt << " " << T_TH->neb << endl;
    }

  return 0;
}

template<>
int MMG5_pMesh_to_ffmesh<Mesh3>(const MMG5_pMesh& mesh, Mesh3 *&T_TH3) {
    int ier;

    int nVertices   = 0;
    int nTetrahedra = 0;
    int nTriangles  = 0;
    int nEdges      = 0;

    if ( MMG3D_Get_meshSize(mesh,&nVertices,&nTetrahedra,NULL,&nTriangles,NULL,
                       &nEdges) !=1 ) {
      ier = MMG5_STRONGFAILURE;
    }

    Vertex3 *v = new Vertex3[nVertices];
    Tet *t = new Tet[nTetrahedra];
    Tet *tt = t;
    Triangle3 *b = new Triangle3[nTriangles];
    Triangle3 *bb = b;
    int k;

    int corner, required;

    for (k = 0; k < nVertices; k++) {
      if ( MMG3D_Get_vertex(mesh,&(v[k].x),&(v[k].y),&(v[k].z),
                                   &(v[k].lab),&(corner),&(required)) != 1 ) {
        cout << "Unable to get mesh vertex " << k << endl;
        ier = MMG5_STRONGFAILURE;
      }
    }

    for ( k=0; k<nTetrahedra; k++ ) {
      int iv[4], lab;
      if ( MMG3D_Get_tetrahedron(mesh,
                               &(iv[0]),&(iv[1]),
                               &(iv[2]),&(iv[3]),
                               &(lab),&(required)) != 1 ) {
        cout << "Unable to get mesh tetra " << k << endl;
        ier = MMG5_STRONGFAILURE;
      }
      for (int i=0; i<4; i++)
        iv[i]--;
      tt++->set(v, iv, lab);
    }

    for ( k=0; k<nTriangles; k++ ) {
      int iv[3], lab;
      if ( MMG3D_Get_triangle(mesh,
                               &(iv[0]),&(iv[1]),&(iv[2]),
                               &(lab),&(required)) != 1 ) {
        cout << "Unable to get mesh triangle " << k << endl;
        ier = MMG5_STRONGFAILURE;
      }
      for (int i=0; i<3; i++)
        iv[i]--;
      bb++->set(v, iv, lab);
    }

    T_TH3 = new Mesh3(nVertices, nTetrahedra, nTriangles, v, t, b, 1);

    if (verbosity > 1) {
      cout << "transformation maillage --> mesh3 " << endl;
      cout << "vertices =" << nVertices << endl;
      cout << "tetrahedrons =" << nTetrahedra << endl;
      cout << "triangles =" << nTriangles << endl;
      cout << "T_TH3" << T_TH3->nv << " " << T_TH3->nt << " " << T_TH3->nbe << endl;
    }

  return 0;
}

template<>
int MMG5_pMesh_to_ffmesh<MeshS>(const MMG5_pMesh& mesh, MeshS *&T_TH3) {
    int ier;

    int nVertices   = 0;
    int nTriangles  = 0;
    int nEdges      = 0;

    if ( MMGS_Get_meshSize(mesh,&nVertices,&nTriangles,&nEdges) !=1 ) {
      ier = MMG5_STRONGFAILURE;
    }

    Vertex3 *v = new Vertex3[nVertices];
    TriangleS *t = new TriangleS[nTriangles];
    TriangleS *tt = t;
    BoundaryEdgeS *b = new BoundaryEdgeS[nEdges];
    BoundaryEdgeS *bb = b;
    int k;

    int corner, required, ridge;

    for (k = 0; k < nVertices; k++) {
      if ( MMGS_Get_vertex(mesh,&(v[k].x),&(v[k].y),&(v[k].z),
                                   &(v[k].lab),&(corner),&(required)) != 1 ) {
        cout << "Unable to get mesh vertex " << k << endl;
        ier = MMG5_STRONGFAILURE;
      }
    }

    for ( k=0; k<nTriangles; k++ ) {
      int iv[3], lab;
      if ( MMGS_Get_triangle(mesh,
                               &(iv[0]),&(iv[1]),&(iv[2]),
                               &(lab),&(required)) != 1 ) {
        cout << "Unable to get mesh triangle " << k << endl;
        ier = MMG5_STRONGFAILURE;
      }
      for (int i=0; i<3; i++)
        iv[i]--;
      tt++->set(v, iv, lab);
    }

    for ( k=0; k<nEdges; k++ ) {
      int iv[2], lab;
      if ( MMGS_Get_edge(mesh,
                               &(iv[0]),&(iv[1]),
                               &(lab), &(ridge), &(required)) != 1 ) {
        cout << "Unable to get mesh edge " << k << endl;
        ier = MMG5_STRONGFAILURE;
      }
      for (int i=0; i<2; i++)
        iv[i]--;
      bb++->set(v, iv, lab);
    }

    T_TH3 = new MeshS(nVertices, nTriangles, nEdges, v, t, b, 1);

    if (verbosity > 1) {
      cout << "transformation maillage --> meshS " << endl;
      cout << "vertices =" << nVertices << endl;
      cout << "triangles =" << nTriangles << endl;
      cout << "edges =" << nEdges << endl;
      cout << "T_TH3" << T_TH3->nv << " " << T_TH3->nt << " " << T_TH3->nbe << endl;
    }

  return 0;
}

template<class ffmesh>
class mmg_Op : public E_F0mps {
 public:
  Expression eTh;
  std::vector< Expression > sol;// mmgs(Th, u, v, ...): the solutions which give the metric (their components)
  std::vector< int > grp;// grp[k]: the solution of the component k (a vector: one solution, as adaptmesh)
  static const int n_name_param = std::is_same<ffmesh,Mesh3>::value ? 35 : std::is_same<ffmesh,MeshS>::value ? 29 : 24;
  static basicAC_F0::name_and_type name_param[];
  Expression nargs[n_name_param];

  KN_< long > arg(int i, Stack stack, KN_< long > a) const {
    return nargs[i] ? GetAny< KN_< long > >((*nargs[i])(stack)) : a;
  }

  KN_< double > arg(int i, Stack stack, KN_< double > a) const {
    return nargs[i] ? GetAny< KN_< double > >((*nargs[i])(stack)) : a;
  }

  double arg(int i, Stack stack, double a) const {
    return nargs[i] ? GetAny< double >((*nargs[i])(stack)) : a;
  }

  long arg(int i, Stack stack, long a) const {
    return nargs[i] ? GetAny< long >((*nargs[i])(stack)) : a;
  }

  long arg(int i, Stack stack, bool a) const {
    return nargs[i] ? GetAny< bool >((*nargs[i])(stack)) : a;
  }

 public:
  mmg_Op(const basicAC_F0 &args, Expression tth) : eTh(tth) {
    if (verbosity > 1) {
      cout << "mmg" << endl;
    }

    args.SetNameParam(n_name_param, name_param, nargs);
    for (int i = 1; i < args.size( ); i++) {// the solutions (mmgs, mmg3d): expressions of any finite element space
      if (args[i].left( ) == atype< E_Array >( )) {// [ux, uy, uz]: each component a solution (as adaptmesh)
        const E_Array *a = dynamic_cast< const E_Array * >(args[i].LeftValue( ));
        ffassert(a);
        for (int j = 0; j < a->size( ); j++) { sol.push_back(to< double >((*a)[j])); grp.push_back(i - 1); }
      }
      else { sol.push_back(to< double >(args[i])); grp.push_back(i - 1); }
    }
  }

  AnyType operator( )(Stack stack) const;
};

template<>
basicAC_F0::name_and_type mmg_Op<Mesh3>::name_param[] = {
{"metric"            , &typeid(KN< double > *)},
{"verbose"           , &typeid(long)},/*!< [-1..10], Tune level of verbosity */
{"mem"               , &typeid(long)},/*!< [n/-1], Set memory size to n Mbytes or keep the default value */
{"debug"             , &typeid(bool)},/*!< [1/0], Turn on/off debug mode */
{"angle"             , &typeid(bool)},/*!< [1/0], Turn on/off angle detection */
{"iso"               , &typeid(bool)},/*!< [1/0], Level-set meshing */
{"nofem"             , &typeid(bool)},/*!< [1/0], Generate a non finite element mesh */
{"opnbdy"            , &typeid(bool)},/*!< [1/0], Preserve triangles at interface of 2 domains with same reference */
{"lag"               , &typeid(long)},/*!< [-1/0/1/2], Lagrangian option */
{"optim"             , &typeid(bool)},/*!< [1/0], Optimize mesh keeping its initial edge sizes */
{"optimLES"          , &typeid(bool)},/*!< [1/0], Strong mesh optimization for Les computations */
{"noinsert"          , &typeid(bool)},/*!< [1/0], Avoid/allow point insertion */
{"noswap"            , &typeid(bool)},/*!< [1/0], Avoid/allow edge or face flipping */
{"nomove"            , &typeid(bool)},/*!< [1/0], Avoid/allow point relocation */
{"nosurf"            , &typeid(bool)},/*!< [1/0], Avoid/allow surface modifications */
//{"nreg"              , &typeid(bool)},/*!< [0/1], Enable normal regularization */
{"renum"             , &typeid(bool)},/*!< [1/0], Turn on/off point relocation with Scotch */
{"anisosize"         , &typeid(bool)},/*!< [1/0], Turn on/off anisotropic metric creation when no metric is provided */
{"nosizreq"          , &typeid(bool)},/*!< [0/1], Allow/avoid overwritten of sizes at required points (advanced usage) */
{"octree"            , &typeid(long)},/*!< [n], Specify the max number of points per PROctree cell (DELAUNAY) */
{"angleDetection"    , &typeid(double)},/*!< [val], Value for angle detection */
{"hmin"              , &typeid(double)},/*!< [val], Minimal mesh size */
{"hmax"              , &typeid(double)},/*!< [val], Maximal mesh size */
{"hsiz"              , &typeid(double)},/*!< [val], Constant mesh size */
{"hausd"             , &typeid(double)},/*!< [val], Control global Hausdorff distance (on all the boundary surfaces of the mesh) */
{"hgrad"             , &typeid(double)},/*!< [val], Control gradation */
{"hgradreq"          , &typeid(double)},/*!< [val], Control required gradation */
{"ls"                , &typeid(double)},/*!< [val], Value of level-set */
//{"rmc"               , &typeid(double)},/*!< [-1/val], Remove small connex componants in level-set mode */
{"requiredTriangle"  , &typeid(KN<long>*)},/*!< [val], References of surfaces with required triangles */
{"requiredVertex"    , &typeid(KN<long>*)},/*!< [val], Indices of required vertices */
{"localParameter"    , &typeid(KNM<double>*)},/*!< [val], Local parameters on given surfaces */
{"err"               , &typeid(double)},/*!< [val], mmg3d(Th, u, ...): the error of the metric of the solutions (0.01) */
{"aniso"             , &typeid(bool)},/*!< [0/1], mmg3d(Th, u, ...): an anisotropic metric */
{"normalization"     , &typeid(bool)},/*!< [1/0], mmg3d(Th, u, ...): the error relative to max|u| */
{"periodic"          , &typeid(KN<long>*)},/*!< [val], pairs of labels [A1, B1, ...] of periodic boundaries: remeshed, the 2 sides discretized in the same way */
{"nblayer"           , &typeid(long)}/*!< [n], periodic=: the number of layers of the bands around the periodic sides (2) */
};

template<>
basicAC_F0::name_and_type mmg_Op<MeshS>::name_param[] = {
{"metric"            , &typeid(KN< double > *)},
{"verbose"           , &typeid(long)},/*!< [-1..10], Tune level of verbosity */
{"mem"               , &typeid(long)},/*!< [n/-1], Set memory size to n Mbytes or keep the default value */
{"debug"             , &typeid(bool)},/*!< [1/0], Turn on/off debug mode */
{"angle"             , &typeid(bool)},/*!< [1/0], Turn on/off angle detection */
{"iso"               , &typeid(bool)},/*!< [1/0], Level-set meshing */
{"keepRef"           , &typeid(bool)},/*!< [1/0], Preserve the initial domain references in level-set mode */
{"localParameter"    , &typeid(KNM<double>*)},/*!< [val], Local parameters on given surfaces */
{"noinsert"          , &typeid(bool)},/*!< [1/0], Avoid/allow point insertion */
{"noswap"            , &typeid(bool)},/*!< [1/0], Avoid/allow edge or face flipping */
{"nomove"            , &typeid(bool)},/*!< [1/0], Avoid/allow point relocation */
{"nreg"              , &typeid(bool)},/*!< [0/1], Disabled/enabled normal regularization */
{"renum"             , &typeid(bool)},/*!< [1/0], Turn on/off point relocation with Scotch */
{"nosizreq"          , &typeid(bool)},/*!< [0/1], Allow/avoid overwritten of sizes at required points (advanced usage) */
{"angleDetection"    , &typeid(double)},/*!< [val], Value for angle detection */
{"hmin"              , &typeid(double)},/*!< [val], Minimal mesh size */
{"hmax"              , &typeid(double)},/*!< [val], Maximal mesh size */
{"hsiz"              , &typeid(double)},/*!< [val], Constant mesh size */
{"hausd"             , &typeid(double)},/*!< [val], Control global Hausdorff distance (on all the boundary surfaces of the mesh) */
{"hgrad"             , &typeid(double)},/*!< [val], Control gradation */
{"hgradreq"          , &typeid(double)},/*!< [val], Control required gradation */
{"ls"                , &typeid(double)},/*!< [val], Value of level-set */
{"requiredEdge"      , &typeid(KN<long>*)},/*!< [val], References of boundaries with required edges */
{"requiredVertex"    , &typeid(KN<long>*)},/*!< [val], Indices of required vertices */
{"err"               , &typeid(double)},/*!< [val], mmgs(Th, u, ...): the error of the metric of the solutions (0.01) */
{"aniso"             , &typeid(bool)},/*!< [0/1], mmgs(Th, u, ...): an anisotropic metric (one solution) */
{"normalization"     , &typeid(bool)},/*!< [1/0], mmgs(Th, u, ...): the error relative to max|u| */
{"periodic"          , &typeid(KN<long>*)},/*!< [val], pairs of labels [A1, B1, ...] of periodic boundaries: remeshed, the 2 sides discretized in the same way */
{"nblayer"           , &typeid(long)}/*!< [n], periodic=: the number of layers of the bands around the periodic sides (4) */
};

template<class Mesh>
basicAC_F0::name_and_type mmg_Op<Mesh>::name_param[] = {
{"metric"            , &typeid(KN< double > *)},
{"verbose"           , &typeid(long)},/*!< [-1..10], Tune level of verbosity */
{"mem"               , &typeid(long)},/*!< [n/-1], Set memory size to n Mbytes or keep the default value */
{"debug"             , &typeid(bool)},/*!< [1/0], Turn on/off debug mode */
{"angle"             , &typeid(bool)},/*!< [1/0], Turn on/off angle detection */
{"iso"               , &typeid(bool)},/*!< [1/0], Level-set meshing */
{"keepRef"           , &typeid(bool)},/*!< [1/0], Preserve the initial domain references in level-set mode */
{"localParameter"    , &typeid(KNM<double>*)},/*!< [val], Local parameters on given surfaces */
{"noinsert"          , &typeid(bool)},/*!< [1/0], Avoid/allow point insertion */
{"noswap"            , &typeid(bool)},/*!< [1/0], Avoid/allow edge or face flipping */
{"nomove"            , &typeid(bool)},/*!< [1/0], Avoid/allow point relocation */
{"nreg"              , &typeid(bool)},/*!< [0/1], Disabled/enabled normal regularization */
{"renum"             , &typeid(bool)},/*!< [1/0], Turn on/off point relocation with Scotch */
{"nosizreq"          , &typeid(bool)},/*!< [0/1], Allow/avoid overwritten of sizes at required points (advanced usage) */
{"angleDetection"    , &typeid(double)},/*!< [val], Value for angle detection */
{"hmin"              , &typeid(double)},/*!< [val], Minimal mesh size */
{"hmax"              , &typeid(double)},/*!< [val], Maximal mesh size */
{"hsiz"              , &typeid(double)},/*!< [val], Constant mesh size */
{"hausd"             , &typeid(double)},/*!< [val], Control global Hausdorff distance (on all the boundary surfaces of the mesh) */
{"hgrad"             , &typeid(double)},/*!< [val], Control gradation */
{"hgradreq"          , &typeid(double)},/*!< [val], Control required gradation */
{"ls"                , &typeid(double)},/*!< [val], Value of level-set */
{"requiredEdge"      , &typeid(KN<long>*)},/*!< [val], References of boundaries with required edges */
{"requiredVertex"    , &typeid(KN<long>*)}/*!< [val], Indices of required vertices */
};

template<class ffmesh>
class mmg_ff : public OneOperator {
 public:
    mmg_ff( ) : OneOperator(atype< const ffmesh* >( ), atype< const ffmesh* >( )) {pref=10;}
    // to remove ambiguity with mmg3-v4

  E_F0 *code(const basicAC_F0 &args) const { return new mmg_Op<ffmesh>(args, t[0]->CastTo(args[0])); }
};

// mmgs(Th [, u, v, ...], ...): with solutions (expressions of any finite element space, as adaptmesh), the metric is
// computed from their hessians in the tangent planes (mshmetS.hpp, the same as mshmet(Th, u, v, ...))
class mmgs_ff : public OneOperator {
 public:
  mmgs_ff( ) : OneOperator(atype< const MeshS* >( ), ArrayOfaType(atype< const MeshS* >( ), true)) {}
  E_F0 *code(const basicAC_F0 &args) const { return new mmg_Op<MeshS>(args, t[0]->CastTo(args[0])); }
};

// mmg3d(Th [, u, v, ...], ...): with solutions (expressions of any finite element space, as adaptmesh), the metric
// is the one of mshmet(Th, u, v, ...) (the mshmet library, mshmet3.hpp)
class mmg3d_ff : public OneOperator {
 public:
  mmg3d_ff( ) : OneOperator(atype< const Mesh3* >( ), ArrayOfaType(atype< const Mesh3* >( ), true)) {pref=10;}
  // pref: to remove ambiguity with mmg3-v4
  E_F0 *code(const basicAC_F0 &args) const { return new mmg_Op<Mesh3>(args, t[0]->CastTo(args[0])); }
};

template<>
AnyType mmg_Op<Mesh>::operator( )(Stack stack) const {
  // initialisation
  MeshPoint *mp(MeshPointStack(stack)), mps = *mp;
  Mesh *pTh = GetAny< Mesh * >((*eTh)(stack));

  ffassert(pTh);
  Mesh &Th = *pTh;
  int nv = Th.nv;
  int nt = Th.nt;
  int nbe = Th.neb;

  KN< double > *pmetric = 0;
  KN< long > *prequiredEdge = 0;
  KN< long > *prequiredVertex = 0;
  KNM< double > *plocalParameter = 0;

  if (nargs[0]) {
    pmetric = GetAny< KN< double > * >((*nargs[0])(stack));
  }
  if (nargs[22]) {
    prequiredEdge = GetAny< KN< long > * >((*nargs[22])(stack));
  }
  if (nargs[23]) {
    prequiredVertex = GetAny< KN< long > * >((*nargs[23])(stack));
  }
  if (nargs[7]) {
    plocalParameter = GetAny< KNM< double > * >((*nargs[7])(stack));
  }

  MMG5_pMesh mesh;
  MMG5_pSol sol;

  mesh = nullptr;
  sol = nullptr;

  MMG2D_Init_mesh(MMG5_ARG_start,
                  MMG5_ARG_ppMesh,&mesh,MMG5_ARG_ppMet,&sol,
                  MMG5_ARG_end);

  ffmesh_to_MMG5_pMesh(Th, mesh);

    if (pmetric && pmetric->N( ) > 0) {
      const KN< double > &metric = *pmetric;
      if (metric.N( ) == Th.nv) {
        if ( MMG2D_Set_solSize(mesh,sol,MMG5_Vertex,Th.nv,MMG5_Scalar) != 1 ) {
          printf("Unable to allocate the metric array.\n");
          exit(EXIT_FAILURE);
        }
        if ( MMG2D_Set_scalarSols(sol,metric) != 1 ) {
          printf("Unable to set metric.\n");
          exit(EXIT_FAILURE);
        }
      }
      else {
        if ( MMG2D_Set_solSize(mesh,sol,MMG5_Vertex,Th.nv,MMG5_Tensor) != 1 ) {
          printf("Unable to allocate the metric array.\n");
          exit(EXIT_FAILURE);
        }
        static const int perm[3] = {0, 1, 2};
        for (int k=0; k<Th.nv; k++) {
          if ( MMG2D_Set_tensorSol(sol, metric[3*k+perm[0]], metric[3*k+perm[1]], metric[3*k+perm[2]],
                                  k+1) != 1 ) {
            printf("Unable to set metric.\n");
            exit(EXIT_FAILURE);
          }
        }
      }
    }
    if (prequiredEdge && prequiredEdge->N( ) > 0) {
      // a sorted copy (the array of the user is not reordered: it can be used again, e.g. as periodic=)
      KN< long > requiredEdge(*prequiredEdge);
      std::sort(requiredEdge + 0, requiredEdge + requiredEdge.N());
      int na;
      if ( MMG2D_Get_meshSize(mesh,NULL,NULL,NULL,&na) !=1 ) {
        exit(EXIT_FAILURE);
      }
      for (int k=1; k<=na; k++) {
        int ref, dummy;
        if ( MMG2D_Get_edge(mesh, &dummy, &dummy, &ref,
                                  &dummy, &dummy) != 1 ) {
          exit(EXIT_FAILURE);
        }
        if (std::binary_search(requiredEdge + 0, requiredEdge + requiredEdge.N(), ref)) {
          if ( MMG2D_Set_requiredEdge(mesh,k) != 1 ) {
            exit(EXIT_FAILURE);
          }
        }
      }
    }
    if (prequiredVertex && prequiredVertex->N( ) > 0) {
      const KN< long > &requiredVertex = *prequiredVertex;
      for (int k=0; k<requiredVertex.N( ); k++) {
        if ( MMG2D_Set_requiredVertex(mesh,requiredVertex[k]+1) != 1 ) {
          exit(EXIT_FAILURE);
        }
      }
    }
    if (plocalParameter && plocalParameter->M( ) > 0) {
      const KNM< double > &localParameter = *plocalParameter;
      ffassert(localParameter.N() == 4);
      if ( MMG2D_Set_iparameter(mesh,sol,MMG2D_IPARAM_numberOfLocalParam,localParameter.M()) != 1 ) {
        exit(EXIT_FAILURE);
      }
      for(int j = 0; j < localParameter.M(); ++j) {
        if ( MMG2D_Set_localParameter(mesh,sol,MMG5_Edg,localParameter(0,j),localParameter(1,j),localParameter(2,j),localParameter(3,j)) != 1 ) {
          exit(EXIT_FAILURE);
        }
      }
    }

  long iso=0L;

  int i=1;
  if (nargs[i]) MMG2D_Set_iparameter(mesh,sol,MMG2D_IPARAM_verbose,       arg(i,stack,0L));    i++;   /*!< [-1..10], Tune level of verbosity */
  if (nargs[i]) MMG2D_Set_iparameter(mesh,sol,MMG2D_IPARAM_mem,           arg(i,stack,0L));    i++;   /*!< [n/-1], Set memory size to n Mbytes or keep the default value */
  if (nargs[i]) MMG2D_Set_iparameter(mesh,sol,MMG2D_IPARAM_debug,         arg(i,stack,false)); i++;   /*!< [1/0], Turn on/off debug mode */
  if (nargs[i]) MMG2D_Set_iparameter(mesh,sol,MMG2D_IPARAM_angle,         arg(i,stack,false)); i++;   /*!< [1/0], Turn on/off angle detection */
  if (nargs[i]) {iso = arg(i,stack,false); MMG2D_Set_iparameter(mesh,sol,MMG2D_IPARAM_iso,iso);} i++; /*!< [1/0], Level-set meshing */
                                                                                               i++;   /*!< [1/0], Preserve the initial domain references in level-set mode */
                                                                                               i++;   /*!< [val], Local parameters on given surfaces */
  if (nargs[i]) MMG2D_Set_iparameter(mesh,sol,MMG2D_IPARAM_noinsert,      arg(i,stack,false)); i++;   /*!< [1/0], Avoid/allow point insertion */
  if (nargs[i]) MMG2D_Set_iparameter(mesh,sol,MMG2D_IPARAM_noswap,        arg(i,stack,false)); i++;   /*!< [1/0], Avoid/allow edge or face flipping */
  if (nargs[i]) MMG2D_Set_iparameter(mesh,sol,MMG2D_IPARAM_nomove,        arg(i,stack,false)); i++;   /*!< [1/0], Avoid/allow point relocation */
  if (nargs[i]) MMG2D_Set_iparameter(mesh,sol,MMG2D_IPARAM_nreg,          arg(i,stack,false)); i++;   /*!< [0/1], Disabled/enabled normal regularization */
                                                                                               i++;   /*!< [1/0], Turn on/off point relocation with Scotch */
  if (nargs[i]) MMG2D_Set_iparameter(mesh,sol,MMG2D_IPARAM_nosizreq,      arg(i,stack,false)); i++;   /*!< [0/1], Allow/avoid overwritten of sizes at required points (advanced usage) */
  if (nargs[i]) MMG2D_Set_dparameter(mesh,sol,MMG2D_DPARAM_angleDetection,arg(i,stack,0.));    i++;   /*!< [val], Value for angle detection */
  if (nargs[i]) MMG2D_Set_dparameter(mesh,sol,MMG2D_DPARAM_hmin,          arg(i,stack,0.));    i++;   /*!< [val], Minimal mesh size */
  if (nargs[i]) MMG2D_Set_dparameter(mesh,sol,MMG2D_DPARAM_hmax,          arg(i,stack,0.));    i++;   /*!< [val], Maximal mesh size */
  if (nargs[i]) MMG2D_Set_dparameter(mesh,sol,MMG2D_DPARAM_hsiz,          arg(i,stack,0.));    i++;   /*!< [val], Constant mesh size */
  if (nargs[i]) MMG2D_Set_dparameter(mesh,sol,MMG2D_DPARAM_hausd,         arg(i,stack,0.));    i++;   /*!< [val], Control global Hausdorff distance (on all the boundary surfaces of the mesh) */
  if (nargs[i]) MMG2D_Set_dparameter(mesh,sol,MMG2D_DPARAM_hgrad,         arg(i,stack,0.));    i++;   /*!< [val], Control gradation */
  if (nargs[i]) MMG2D_Set_dparameter(mesh,sol,MMG2D_DPARAM_hgradreq,      arg(i,stack,0.));    i++;   /*!< [val], Control required gradation */
  if (nargs[i]) MMG2D_Set_dparameter(mesh,sol,MMG2D_DPARAM_ls,            arg(i,stack,0.));    i++;   /*!< [val], Value of level-set */

  int ier;
  if (!iso)
    ier = MMG2D_mmg2dlib(mesh,sol);
  else
    ier = MMG2D_mmg2dls(mesh,sol,NULL);

  Mesh *Th_T = nullptr;

  MMG5_pMesh_to_ffmesh(mesh,Th_T);

  MMG2D_Free_all(MMG5_ARG_start,
                 MMG5_ARG_ppMesh,&mesh,MMG5_ARG_ppMet,&sol,
                 MMG5_ARG_end);

  R2 Pn, Px;
  Th_T->BoundingBox(Pn, Px);
  Th_T->quadtree = new Fem2D::FQuadTree(Th_T, Pn, Px, Th_T->nv);

  Add2StackOfPtr2FreeRC(stack, Th_T);
  return Th_T;
}

template<>
AnyType mmg_Op<Mesh3>::operator( )(Stack stack) const {
  // initialisation
  MeshPoint *mp(MeshPointStack(stack)), mps = *mp;
  Mesh3 *pTh = GetAny< Mesh3 * >((*eTh)(stack));

  ffassert(pTh);
  Mesh3 &Th = *pTh;
  int nv = Th.nv;
  int nt = Th.nt;
  int nbe = Th.nbe;

  KN< double > *pmetric = 0;
  KN< long > *prequiredTriangle = 0;
  KN< long > *prequiredVertex = 0;
  KNM< double > *plocalParameter = 0;

  if (nargs[0]) {
    pmetric = GetAny< KN< double > * >((*nargs[0])(stack));
  }
  if (nargs[27]) {
    prequiredTriangle = GetAny< KN< long > * >((*nargs[27])(stack));
  }
  if (nargs[28]) {
    prequiredVertex = GetAny< KN< long > * >((*nargs[28])(stack));
  }
  if (nargs[29]) {
    plocalParameter = GetAny< KNM< double > * >((*nargs[29])(stack));
  }
  KN< double > metsol;// mmg3d(Th, u, v, ...): the metric of the solutions, as mshmet(Th, u, v, ...)
  if (this->sol.size( )) {
#ifdef WITH_mshmet
    if (nargs[0]) ExecError("mmg3d: the solutions and metric= can not be given together");
    if (nargs[5] && arg(5, stack, false)) ExecError("mmg3d: the solutions can not be given with iso=1 (level set)");
    if (nargs[8]) ExecError("mmg3d: the solutions can not be given with lag= (lagrangian mode)");
    R3 Pmin(Th(0)), Pmax(Th(0));// the default hmax: the diameter of the mesh (as adaptmesh)
    for (int i = 1; i < nv; i++) {
      R3 P(Th(i));
      Pmin = R3(min(Pmin.x, P.x), min(Pmin.y, P.y), min(Pmin.z, P.z));
      Pmax = R3(max(Pmax.x, P.x), max(Pmax.y, P.y), max(Pmax.z, P.z));
    }
    const double hmin = arg(20, stack, 1e-100), hmax = arg(21, stack, (Pmax - Pmin).norme( ));
    KN< double > tabsol;
    MshmetM3Values(stack, Th, this->sol, tabsol);
    int nnu = arg(32, stack, true);
    if (nnu == 1) {// as adaptmesh: a scale per solution (a vector: the max of its norm)
      std::vector< double > gmax;
      MshmetGroupMax(tabsol, grp, gmax);
      MshmetGroupScale(tabsol, grp, gmax);
      nnu = 0;
    }
    MshmetM3Metric(Th, tabsol, this->sol.size( ), nnu, !arg(31, stack, false), hmin, hmax, arg(30, stack, 0.01), metsol);
    pmetric = &metsol;
#else
    ExecError("mmg3d(Th, u, ...): the plugin mmg is compiled without the mshmet library");
#endif
  }
  // periodic=[A1, B1, A2, B2, ...]: the periodic boundaries remeshed too (as mmgs(..., periodic=)): mmg3d on the whole
  // mesh with the periodic faces required, then for each pair the band of nblayer layers around its 2 sides unfolded
  // (the tetrahedra near B translated onto A), remeshed by mmg3d with the side A as an interior surface (not
  // required), folded back: the 2 sides discretized in the same way (B: the exact translation of A); an isotropic
  // metric (a size per vertex); the options used: hmin, hmax, hausd, hgrad, verbose, angle (off by default here); the
  // result of each mmg3d checked (Mmg3S::RemeshSafe3)
  if (nargs[33]) {
    using namespace Mmg3S;
    KN< long > *pp = GetAny< KN< long > * >((*nargs[33])(stack));
    std::vector< long > plabs;
    for (int i = 0; i < pp->N( ); ++i) plabs.push_back((*pp)[i]);
    if (plabs.size( ) % 2) ExecError("mmg3d: periodic= must give pairs of labels [A1, B1, A2, B2, ...]");
    if (!pmetric || pmetric->N( ) != nv) ExecError("mmg3d: periodic= needs an isotropic metric (solutions or metric= with a size per vertex)");
    if ((nargs[5] && arg(5, stack, false)) || nargs[8]) ExecError("mmg3d: periodic= can not be given with iso=1 or lag=");
    long labi = 0;
    for (int i = 0; i < Th.nbe; ++i) labi = std::max(labi, (long)Th.be(i).lab);
    std::vector< long > reqlabs;
    if (prequiredTriangle) for (int i = 0; i < prequiredTriangle->N( ); ++i) { reqlabs.push_back((*prequiredTriangle)[i]); labi = std::max(labi, (long)(*prequiredTriangle)[i]); }
    labi++;
    reqlabs.push_back(labi);
    for (long l : plabs) if (std::find(reqlabs.begin( ), reqlabs.end( ), l) == reqlabs.end( )) reqlabs.push_back(l);
    VPiece P;
    FromMesh3(Th, *pmetric, P);
    double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
    for (const XYZ &X : P.xyz) for (int d = 0; d < 3; ++d) { lo[d] = std::min(lo[d], X[d]); hi[d] = std::max(hi[d], X[d]); }
    const double ext = std::max(hi[0] - lo[0], std::max(hi[1] - lo[1], hi[2] - lo[2])), tol = 1e-9*std::max(ext, 1e-300);
    RemeshParams3 prm = {arg(20, stack, 0.), arg(21, stack, 0.), arg(23, stack, 0.), arg(24, stack, 0.), arg(1, stack, -1L), arg(4, stack, false) != 0};
    PointGrid Gs(tol);// the sizes of the metric at the vertices of the periodic sides (given back after the remeshing)
    std::vector< double > ms;
    SideSizes3(P, plabs, Gs, ms);
    VPiece Pn;
    int fall = 0, nok = 0, nfall = 0;
    RemeshSafe3(P, reqlabs, prm, Pn, fall);
    if (verbosity > 1 && fall) cout << "  -- mmg3d periodic: " << (fall == 1 ? "remeshed again with nomove" : "the mesh kept (mmg3d result not valid)") << endl;
    P = Pn;
    RestoreSideSizes3(P, plabs, Gs, ms);
    PeriodicPasses3(P, plabs, std::max(0L, arg(34, stack, 2L)), labi, reqlabs, prm, tol, nok, nfall);
    Mesh3 *Th_P = ToMesh3(P, labi);
    Th_P->BuildGTree( );
    Add2StackOfPtr2FreeRC(stack, Th_P);
    return Th_P;
  }

  MMG5_pMesh mesh;
  MMG5_pSol sol;
  MMG5_pSol met;

  mesh = nullptr;
  sol = nullptr;
  met = nullptr;

  MMG3D_Init_mesh(MMG5_ARG_start,
                  MMG5_ARG_ppMesh,&mesh,MMG5_ARG_ppMet,&sol,
                  MMG5_ARG_end);

  ffmesh_to_MMG5_pMesh(Th, mesh);

    if (pmetric && pmetric->N( ) > 0) {
      const KN< double > &metric = *pmetric;
      if (metric.N( ) == Th.nv) {
        if ( MMG3D_Set_solSize(mesh,sol,MMG5_Vertex,Th.nv,MMG5_Scalar) != 1 ) {
          printf("Unable to allocate the metric array.\n");
          exit(EXIT_FAILURE);
        }
        if ( MMG3D_Set_scalarSols(sol,metric) != 1 ) {
          printf("Unable to set metric.\n");
          exit(EXIT_FAILURE);
        }
      }
      else {
        if ( MMG3D_Set_solSize(mesh,sol,MMG5_Vertex,Th.nv,MMG5_Tensor) != 1 ) {
          printf("Unable to allocate the metric array.\n");
          exit(EXIT_FAILURE);
        }
        static const int perm[6] = {0, 1, 3, 2, 4, 5};
        for (int k=0; k<Th.nv; k++) {
          if ( MMG3D_Set_tensorSol(sol, metric[6*k+perm[0]], metric[6*k+perm[1]], metric[6*k+perm[2]],
                                  metric[6*k+perm[3]], metric[6*k+perm[4]], metric[6*k+perm[5]], k+1) != 1 ) {
            printf("Unable to set metric.\n");
            exit(EXIT_FAILURE);
          }
        }
      }
    }
    if (prequiredTriangle && prequiredTriangle->N( ) > 0) {
      // a sorted copy (the array of the user is not reordered: it can be used again, e.g. as periodic=)
      KN< long > requiredTriangle(*prequiredTriangle);
      std::sort(requiredTriangle + 0, requiredTriangle + requiredTriangle.N());
      int nt;
      if ( MMG3D_Get_meshSize(mesh,NULL,NULL,NULL,&nt,NULL,NULL) !=1 ) {
        exit(EXIT_FAILURE);
      }
      for (int k=1; k<=nt; k++) {
        int ref, dummy;
        if ( MMG3D_Get_triangle(mesh,&dummy,&dummy,&dummy,
                    &ref,NULL) != 1 ) {
          exit(EXIT_FAILURE);
        }
        if (std::binary_search(requiredTriangle + 0, requiredTriangle + requiredTriangle.N(), ref)) {
          if ( MMG3D_Set_requiredTriangle(mesh,k) != 1 ) {
            exit(EXIT_FAILURE);
          }
        }
      }
    }
    if (prequiredVertex && prequiredVertex->N( ) > 0) {
      const KN< long > &requiredVertex = *prequiredVertex;
      for (int k=0; k<requiredVertex.N( ); k++) {
        if ( MMG3D_Set_requiredVertex(mesh,requiredVertex[k]+1) != 1 ) {
          exit(EXIT_FAILURE);
        }
      }
    }
    if (plocalParameter && plocalParameter->M( ) > 0) {
      const KNM< double > &localParameter = *plocalParameter;
      ffassert(localParameter.N() == 4);
      if ( MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_numberOfLocalParam,localParameter.M()) != 1 ) {
        exit(EXIT_FAILURE);
      }
      for(int j = 0; j < localParameter.M(); ++j) {
        if ( MMG3D_Set_localParameter(mesh,sol,MMG5_Triangle,localParameter(0,j),localParameter(1,j),localParameter(2,j),localParameter(3,j)) != 1 ) {
          exit(EXIT_FAILURE);
        }
      }
    }

  int i=1;
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_verbose,       arg(i,stack,0L));    i++;   /*!< [-1..10], Tune level of verbosity */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_mem,           arg(i,stack,0L));    i++;   /*!< [n/-1], Set memory size to n Mbytes or keep the default value */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_debug,         arg(i,stack,false)); i++;   /*!< [1/0], Turn on/off debug mode */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_angle,         arg(i,stack,false)); i++;   /*!< [1/0], Turn on/off angle detection */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_iso,           arg(i,stack,false)); i++;   /*!< [1/0], Level-set meshing */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_nofem,         arg(i,stack,false)); i++;   /*!< [1/0], Generate a non finite element mesh */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_opnbdy,        arg(i,stack,false)); i++;   /*!< [1/0], Preserve triangles at interface of 2 domains with same reference */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_lag,           arg(i,stack,0L));    i++;   /*!< [-1/0/1/2], Lagrangian option */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_optim,         arg(i,stack,false)); i++;   /*!< [1/0], Optimize mesh keeping its initial edge sizes */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_optimLES,      arg(i,stack,false)); i++;   /*!< [1/0], Strong mesh optimization for Les computations */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_noinsert,      arg(i,stack,false)); i++;   /*!< [1/0], Avoid/allow point insertion */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_noswap,        arg(i,stack,false)); i++;   /*!< [1/0], Avoid/allow edge or face flipping */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_nomove,        arg(i,stack,false)); i++;   /*!< [1/0], Avoid/allow point relocation */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_nosurf,        arg(i,stack,false)); i++;   /*!< [1/0], Avoid/allow surface modifications */
  //if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_nreg,          arg(i,stack,false)); i++;   /*!< [0/1], Enable normal regularization */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_renum,         arg(i,stack,false)); i++;   /*!< [1/0], Turn on/off point relocation with Scotch */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_anisosize,     arg(i,stack,false)); i++;   /*!< [1/0], Turn on/off anisotropic metric creation when no metric is provided */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_nosizreq,      arg(i,stack,false)); i++;   /*!< [0/1], Allow/avoid overwritten of sizes at required points (advanced usage) */
  if (nargs[i]) MMG3D_Set_iparameter(mesh,sol,MMG3D_IPARAM_octree,        arg(i,stack,0L));    i++;   /*!< [n], Specify the max number of points per PROctree cell (DELAUNAY) */
  if (nargs[i]) MMG3D_Set_dparameter(mesh,sol,MMG3D_DPARAM_angleDetection,arg(i,stack,0.));    i++;   /*!< [val], Value for angle detection */
  if (nargs[i]) MMG3D_Set_dparameter(mesh,sol,MMG3D_DPARAM_hmin,          arg(i,stack,0.));    i++;   /*!< [val], Minimal mesh size */
  if (nargs[i]) MMG3D_Set_dparameter(mesh,sol,MMG3D_DPARAM_hmax,          arg(i,stack,0.));    i++;   /*!< [val], Maximal mesh size */
  if (nargs[i]) MMG3D_Set_dparameter(mesh,sol,MMG3D_DPARAM_hsiz,          arg(i,stack,0.));    i++;   /*!< [val], Constant mesh size */
  if (nargs[i]) MMG3D_Set_dparameter(mesh,sol,MMG3D_DPARAM_hausd,         arg(i,stack,0.));    i++;   /*!< [val], Control global Hausdorff distance (on all the boundary surfaces of the mesh) */
  if (nargs[i]) MMG3D_Set_dparameter(mesh,sol,MMG3D_DPARAM_hgrad,         arg(i,stack,0.));    i++;   /*!< [val], Control gradation */
  if (nargs[i]) MMG3D_Set_dparameter(mesh,sol,MMG3D_DPARAM_hgradreq,      arg(i,stack,0.));    i++;   /*!< [val], Control required gradation */
  if (nargs[i]) MMG3D_Set_dparameter(mesh,sol,MMG3D_DPARAM_ls,            arg(i,stack,0.));    i++;   /*!< [val], Value of level-set */
  //if (nargs[i]) MMG3D_Set_dparameter(mesh,sol,MMG3D_DPARAM_rmc,           arg(i,stack,0.));    i++;   /*!< [-1/val], Remove small connex componants in level-set mode */

  bool bls = MMG3D_Get_iparameter(mesh,MMG3D_IPARAM_iso);

  int ier;
  if (!bls)
    ier = MMG3D_mmg3dlib(mesh,sol);
  else
    ier = MMG3D_mmg3dls(mesh,sol,met);

  Mesh3 *Th_T = nullptr;

  MMG5_pMesh_to_ffmesh(mesh,Th_T);

  MMG3D_Free_all(MMG5_ARG_start,
                 MMG5_ARG_ppMesh,&mesh,MMG5_ARG_ppMet,&sol,
                 MMG5_ARG_end);

  Th_T->BuildGTree();

  Add2StackOfPtr2FreeRC(stack, Th_T);
  return Th_T;
}

template<>
AnyType mmg_Op<MeshS>::operator( )(Stack stack) const {
  // initialisation
  MeshPoint *mp(MeshPointStack(stack)), mps = *mp;
  MeshS *pTh = GetAny< MeshS * >((*eTh)(stack));

  ffassert(pTh);
  MeshS &Th = *pTh;
  int nv = Th.nv;
  int nt = Th.nt;
  int nbe = Th.nbe;

  KN< double > *pmetric = 0;
  KN< long > *prequiredEdge = 0;
  KN< long > *prequiredVertex = 0;

  if (nargs[0]) {
    pmetric = GetAny< KN< double > * >((*nargs[0])(stack));
  }
  if (nargs[22]) {
    prequiredEdge = GetAny< KN< long > * >((*nargs[22])(stack));
  }
  if (nargs[23]) {
    prequiredVertex = GetAny< KN< long > * >((*nargs[23])(stack));
  }
  KN< double > metsol;// mmgs(Th, u, v, ...): the metric of the solutions, as mshmet(Th, u, v, ...)
  if (this->sol.size( )) {
    if (nargs[0]) ExecError("mmgs: the solutions and metric= can not be given together");
    if (nargs[5] && arg(5, stack, false)) ExecError("mmgs: the solutions can not be given with iso=1 (level set)");
    R3 Pmin(Th(0)), Pmax(Th(0));// the default hmax: the diameter of the mesh (as adaptmesh)
    for (int i = 1; i < nv; i++) {
      R3 P(Th(i));
      Pmin = R3(min(Pmin.x, P.x), min(Pmin.y, P.y), min(Pmin.z, P.z));
      Pmax = R3(max(Pmax.x, P.x), max(Pmax.y, P.y), max(Pmax.z, P.z));
    }
    const double hmin = arg(15, stack, 1e-100), hmax = arg(16, stack, (Pmax - Pmin).norme( ));
    const bool aniso = arg(25, stack, false);
    if (aniso && this->sol.size( ) > 1) ExecError("mmgs: aniso=1 with one solution only");
    KN< double > tabsol;
    MshmetSValues(stack, Th, this->sol, tabsol);
    int nnu = arg(26, stack, true);
    if (nnu == 1) {// as adaptmesh: a scale per solution (a vector: the max of its norm)
      std::vector< double > gmax;
      MshmetGroupMax(tabsol, grp, gmax);
      MshmetGroupScale(tabsol, grp, gmax);
      nnu = 0;
    }
    MshmetSMetric(Th, tabsol, this->sol.size( ), nnu, !aniso, hmin, hmax, arg(24, stack, 0.01), metsol);
    pmetric = &metsol;
  }
  // periodic=[A1, B1, A2, B2, ...]: the periodic boundaries remeshed too (as parmmgs): mmgs on the whole mesh with
  // the periodic sides required, then for each pair the band of nblayer layers around its 2 sides unfolded (the
  // triangles near B translated onto A), remeshed by mmgs with the side A free (an edge of reference), folded back:
  // the 2 sides discretized in the same way (B: the exact translation of A); an isotropic metric (a size per vertex);
  // the options of mmgs used: hmin, hmax, hausd, hgrad, verbose, angle (the angle detection: off by default here,
  // small crumpled zones would be kept as ridges); the result of each mmgs checked (MmgsS::RemeshSafe)
  if (nargs[27]) {
    using namespace MmgsS;
    KN< long > *pp = GetAny< KN< long > * >((*nargs[27])(stack));
    std::vector< long > plabs;
    for (int i = 0; i < pp->N( ); ++i) plabs.push_back((*pp)[i]);
    if (plabs.size( ) % 2) ExecError("mmgs: periodic= must give pairs of labels [A1, B1, A2, B2, ...]");
    if (!pmetric || pmetric->N( ) != nv) ExecError("mmgs: periodic= needs an isotropic metric (solutions or metric= with a size per vertex)");
    if (nargs[5] && arg(5, stack, false)) ExecError("mmgs: periodic= can not be given with iso=1 (level set)");
    long labi = 0;
    for (int i = 0; i < Th.nbe; ++i) labi = std::max(labi, (long)Th.be(i).lab);
    std::vector< long > reqlabs;
    if (prequiredEdge) for (int i = 0; i < prequiredEdge->N( ); ++i) { reqlabs.push_back((*prequiredEdge)[i]); labi = std::max(labi, (long)(*prequiredEdge)[i]); }
    labi++;
    reqlabs.push_back(labi);
    for (long l : plabs) if (std::find(reqlabs.begin( ), reqlabs.end( ), l) == reqlabs.end( )) reqlabs.push_back(l);
    SPiece P;
    FromMeshS(Th, *pmetric, P);
    double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
    for (const XYZ &X : P.xyz) for (int d = 0; d < 3; ++d) { lo[d] = std::min(lo[d], X[d]); hi[d] = std::max(hi[d], X[d]); }
    const double ext = std::max(hi[0] - lo[0], std::max(hi[1] - lo[1], hi[2] - lo[2])), tol = 1e-9*std::max(ext, 1e-300);
    RemeshParams prm = {arg(15, stack, 0.), arg(16, stack, 0.), arg(18, stack, 0.), arg(19, stack, 0.), arg(1, stack, -1L), arg(4, stack, false) != 0};
    PointGrid Gs(tol);// the sizes of the metric at the vertices of the periodic sides (given back after each remeshing)
    std::vector< double > ms;
    SideSizesS(P, plabs, Gs, ms);
    SPiece Pn;
    int fall = 0;
    RemeshSafe(P, reqlabs, prm, Pn, fall);
    if (verbosity > 1 && fall) cout << "  -- mmgs periodic: " << (fall == 1 ? "remeshed again with nomove" : "the mesh kept (mmgs result not valid)") << endl;
    P = Pn;
    RestoreSideSizesS(P, plabs, Gs, ms);
    const long nblayer = std::max(0L, arg(28, stack, 4L));
    for (size_t ip = 0; ip + 1 < plabs.size( ); ip += 2) {
      const int la = plabs[ip], lb = plabs[ip + 1];
      std::vector< char > vm(P.nv( ), 0), act;
      for (int i = 0; i < (int)P.blab.size( ); ++i) if (P.blab[i] == la || P.blab[i] == lb) vm[P.bed[2*i]] = vm[P.bed[2*i + 1]] = 1;
      BandSeq(P, vm, nblayer, act);
      SPiece F, B, Bn;
      SplitS(P, act, F, B);
      int ok = 1;
      if (B.nt( )) { ok = PeriodicPair(B, la, lb, labi, reqlabs, prm, tol, Bn, fall); if (!ok) Bn = B; }
      P = MergeS(F, Bn, tol, labi);
      RestoreSideSizesS(P, plabs, Gs, ms);// (the sides of the other pairs were required in the pass)
      if (verbosity > 1) cout << "  -- mmgs periodic pass " << la << "-" << lb << ": " << B.nt( ) << " triangles -> " << Bn.nt( )
                              << (ok ? "" : " (not unfolded: the band touches itself, the sides stay frozen)")
                              << (fall == 1 ? ", remeshed again with nomove" : fall == 2 ? ", kept (mmgs result not valid)" : "") << endl;
    }
    MeshS *Th_P = ToMeshS(P, labi);
    Th_P->BuildGTree( );
    Add2StackOfPtr2FreeRC(stack, Th_P);
    return Th_P;
  }

  MMG5_pMesh mesh;
  MMG5_pSol sol;

  mesh = nullptr;
  sol = nullptr;

  MMGS_Init_mesh(MMG5_ARG_start,
                  MMG5_ARG_ppMesh,&mesh,MMG5_ARG_ppMet,&sol,
                  MMG5_ARG_end);

  ffmesh_to_MMG5_pMesh(Th, mesh);

    if (pmetric && pmetric->N( ) > 0) {
      const KN< double > &metric = *pmetric;
      if (metric.N( ) == Th.nv) {
        if ( MMGS_Set_solSize(mesh,sol,MMG5_Vertex,Th.nv,MMG5_Scalar) != 1 ) {
          printf("Unable to allocate the metric array.\n");
          exit(EXIT_FAILURE);
        }
        if ( MMGS_Set_scalarSols(sol,metric) != 1 ) {
          printf("Unable to set metric.\n");
          exit(EXIT_FAILURE);
        }
      }
      else {
        if ( MMGS_Set_solSize(mesh,sol,MMG5_Vertex,Th.nv,MMG5_Tensor) != 1 ) {
          printf("Unable to allocate the metric array.\n");
          exit(EXIT_FAILURE);
        }
        static const int perm[6] = {0, 1, 3, 2, 4, 5};
        for (int k=0; k<Th.nv; k++) {
          if ( MMGS_Set_tensorSol(sol, metric[6*k+perm[0]], metric[6*k+perm[1]], metric[6*k+perm[2]],
                                  metric[6*k+perm[3]], metric[6*k+perm[4]], metric[6*k+perm[5]], k+1) != 1 ) {
            printf("Unable to set metric.\n");
            exit(EXIT_FAILURE);
          }
        }
      }
    }
    if (prequiredEdge && prequiredEdge->N( ) > 0) {
      // a sorted copy (the array of the user is not reordered: it can be used again, e.g. as periodic=)
      KN< long > requiredEdge(*prequiredEdge);
      std::sort(requiredEdge + 0, requiredEdge + requiredEdge.N());
      int na;
      if ( MMGS_Get_meshSize(mesh,NULL,NULL,&na) !=1 ) {
        exit(EXIT_FAILURE);
      }
      for (int k=1; k<=na; k++) {
        int ref, dummy;
        if ( MMGS_Get_edge(mesh, &dummy, &dummy, &ref,
                                  &dummy, &dummy) != 1 ) {
          exit(EXIT_FAILURE);
        }
        if (std::binary_search(requiredEdge + 0, requiredEdge + requiredEdge.N(), ref)) {
          if ( MMGS_Set_requiredEdge(mesh,k) != 1 ) {
            exit(EXIT_FAILURE);
          }
        }
      }
    }
    if (prequiredVertex && prequiredVertex->N( ) > 0) {
      const KN< long > &requiredVertex = *prequiredVertex;
      for (int k=0; k<requiredVertex.N( ); k++) {
        if ( MMGS_Set_requiredVertex(mesh,requiredVertex[k]+1) != 1 ) {
          exit(EXIT_FAILURE);
        }
      }
    }
    if (nargs[7]) {    // localParameter= (was declared but never read for a meshS)
      const KNM< double > &localParameter = *GetAny< KNM< double > * >((*nargs[7])(stack));
      if (localParameter.M( ) > 0) {
        ffassert(localParameter.N() == 4);
        if ( MMGS_Set_iparameter(mesh,sol,MMGS_IPARAM_numberOfLocalParam,localParameter.M()) != 1 ) {
          exit(EXIT_FAILURE);
        }
        for(int j = 0; j < localParameter.M(); ++j) {
          if ( MMGS_Set_localParameter(mesh,sol,MMG5_Triangle,localParameter(0,j),localParameter(1,j),localParameter(2,j),localParameter(3,j)) != 1 ) {
            exit(EXIT_FAILURE);
          }
        }
      }
    }

  long iso=0L;

  int i=1;
  if (nargs[i]) MMGS_Set_iparameter(mesh,sol,MMGS_IPARAM_verbose,       arg(i,stack,0L));    i++;   /*!< [-1..10], Tune level of verbosity */
  if (nargs[i]) MMGS_Set_iparameter(mesh,sol,MMGS_IPARAM_mem,           arg(i,stack,0L));    i++;   /*!< [n/-1], Set memory size to n Mbytes or keep the default value */
  if (nargs[i]) MMGS_Set_iparameter(mesh,sol,MMGS_IPARAM_debug,         arg(i,stack,false)); i++;   /*!< [1/0], Turn on/off debug mode */
  if (nargs[i]) MMGS_Set_iparameter(mesh,sol,MMGS_IPARAM_angle,         arg(i,stack,false)); i++;   /*!< [1/0], Turn on/off angle detection */
  if (nargs[i]) {iso = arg(i,stack,false); MMGS_Set_iparameter(mesh,sol,MMGS_IPARAM_iso,iso);} i++; /*!< [1/0], Level-set meshing */
  if (nargs[i]) MMGS_Set_iparameter(mesh,sol,MMGS_IPARAM_keepRef,       arg(i,stack,false)); i++;   /*!< [1/0], Preserve the initial domain references in level-set mode */
                                                                                             i++;   /*!< [val], Local parameters on given surfaces */
  if (nargs[i]) MMGS_Set_iparameter(mesh,sol,MMGS_IPARAM_noinsert,      arg(i,stack,false)); i++;   /*!< [1/0], Avoid/allow point insertion */
  if (nargs[i]) MMGS_Set_iparameter(mesh,sol,MMGS_IPARAM_noswap,        arg(i,stack,false)); i++;   /*!< [1/0], Avoid/allow edge or face flipping */
  if (nargs[i]) MMGS_Set_iparameter(mesh,sol,MMGS_IPARAM_nomove,        arg(i,stack,false)); i++;   /*!< [1/0], Avoid/allow point relocation */
  if (nargs[i]) MMGS_Set_iparameter(mesh,sol,MMGS_IPARAM_nreg,          arg(i,stack,false)); i++;   /*!< [0/1], Disabled/enabled normal regularization */
  if (nargs[i]) MMGS_Set_iparameter(mesh,sol,MMGS_IPARAM_renum,         arg(i,stack,false)); i++;   /*!< [1/0], Turn on/off point relocation with Scotch */
  if (nargs[i]) MMGS_Set_iparameter(mesh,sol,MMGS_IPARAM_nosizreq,      arg(i,stack,false)); i++;   /*!< [0/1], Allow/avoid overwritten of sizes at required points (advanced usage) */
  if (nargs[i]) MMGS_Set_dparameter(mesh,sol,MMGS_DPARAM_angleDetection,arg(i,stack,0.));    i++;   /*!< [val], Value for angle detection */
  if (nargs[i]) MMGS_Set_dparameter(mesh,sol,MMGS_DPARAM_hmin,          arg(i,stack,0.));    i++;   /*!< [val], Minimal mesh size */
  if (nargs[i]) MMGS_Set_dparameter(mesh,sol,MMGS_DPARAM_hmax,          arg(i,stack,0.));    i++;   /*!< [val], Maximal mesh size */
  if (nargs[i]) MMGS_Set_dparameter(mesh,sol,MMGS_DPARAM_hsiz,          arg(i,stack,0.));    i++;   /*!< [val], Constant mesh size */
  if (nargs[i]) MMGS_Set_dparameter(mesh,sol,MMGS_DPARAM_hausd,         arg(i,stack,0.));    i++;   /*!< [val], Control global Hausdorff distance (on all the boundary surfaces of the mesh) */
  if (nargs[i]) MMGS_Set_dparameter(mesh,sol,MMGS_DPARAM_hgrad,         arg(i,stack,0.));    i++;   /*!< [val], Control gradation */
  if (nargs[i]) MMGS_Set_dparameter(mesh,sol,MMGS_DPARAM_hgradreq,      arg(i,stack,0.));    i++;   /*!< [val], Control required gradation */
  if (nargs[i]) MMGS_Set_dparameter(mesh,sol,MMGS_DPARAM_ls,            arg(i,stack,0.));    i++;   /*!< [val], Value of level-set */

  int ier;
  if (!iso)
    ier = MMGS_mmgslib(mesh,sol);
  else
    ier = MMGS_mmgsls(mesh,sol,NULL);

  MeshS *Th_T = nullptr;

  MMG5_pMesh_to_ffmesh(mesh,Th_T);

  MMGS_Free_all(MMG5_ARG_start,
                 MMG5_ARG_ppMesh,&mesh,MMG5_ARG_ppMet,&sol,
                 MMG5_ARG_end);

  Th_T->BuildGTree();

  Add2StackOfPtr2FreeRC(stack, Th_T);
  return Th_T;
}

static void Load_Init( ) {
  if (verbosity && mpirank == 0) {
    cout << " load: mmg " << endl;
  }

  Global.Add("mmg3d", "(", new mmg3d_ff);// mmg3d(Th [, u, v, ...], ...)
  Global.Add("mmg2d", "(", new mmg_ff<Mesh>);
  Global.Add("mmgs", "(", new mmgs_ff);// mmgs(Th [, u, v, ...], ...)
}

LOADFUNC(Load_Init)
