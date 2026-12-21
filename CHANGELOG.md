<!--USE THIS TEMPLATE TO COMPLETE THE CHANGELOG-->
<!--
## [Version number]
### Added
-

### Changed
-

### Deprecated
-

### Removed
-

### Fixed
-
-->

# Changelog

All notable changes to this project will be documented in this file.

## [Unreleased]
### Added
-

### Changed
- the 2D mesh (`mesh`) is now built on the generic kernel (`GenericMesh`), like `mesh3`, `meshS` and `meshL`: same language, same numbering of vertices, triangles, boundary edges and degrees of freedom, same results; the old 2D kernel (classes `Mesh`, `FESpace`, `TypeOfFE` of `fem.hpp` / `FESpace.hpp`) is removed, so a plugin written on it must be ported to `Mesh2`, `FESpace2`, `GTypeOfFE<Mesh2>` (`AddNewFE("name", &element)`)
- `mesh2` and `readmesh2` are aliases of `mesh` and `readmesh`
- `ffglut` no longer reads the plot streams of version 2 (`#!ffglutdata2..`, FreeFem++ 3.0, 2008); the current streams (versions 3 and 4) are unchanged

### Deprecated
-

### Removed
- the old 2D kernel: classes `Fem2D::Mesh`, `FESpace`, `TypeOfFE`, `FElement` (`fem.hpp`, `FESpace.hpp`), the
  language types `pmesh`, `pfes` / `v_fes`, `pfer` / `pfec`, and the files `FESpace.cpp`, `FESpace-v0.cpp`,
  `Element_RT.cpp`, `Element_P2h.cpp`, `mortar.cpp`, `glutdraw.cpp`, `glumesh2D.cpp`; the old, uncompiled plugins
  `LayerMesh.cpp`, `buildlayer.cpp`, `TransfoMesh_v2.cpp` (`buildlayers` is in the kernel). Scripts are not affected
  (`mesh` is the new 2D mesh); plugins (including external ones) written on the old classes no longer compile and
  must be ported. Migration note for plugin authors:

  | old (2D) | new (2D) |
  |---|---|
  | `Fem2D::Mesh`, `Mesh::Triangle`, `Mesh::Vertex`, `BoundaryEdge` | `Fem2D::Mesh2`, `Mesh2::Element` (`Triangle2`), `Vertex2`, `BoundaryEdge2` (generic interface, as `Mesh3` / `MeshS` / `MeshL`: `Th.nv`, `Th.nt`, `Th.nbe`, `Th[k]`, `Th(k, i)`, `Th(K[i])`, `Th.be(e)`, `Th.ElementAdj`, `K.mesure()`) |
  | `FESpace`, `TypeOfFE`, `FElement` | `FESpace2` (`GFESpace<Mesh2>`), `TypeOfFE2d` (`GTypeOfFE<Mesh2>`), `FElement2` |
  | `pmesh` | `pmesh2` (`const Mesh2 *`) |
  | `pfes`, `v_fes` | `pfes2d`, `v_fes2d` |
  | `pfer`, `pfec` | `pf2r`, `pf2c` |
  | 2D element registered with the old `TypeOfFE` | `static AddNewFE Reg("P3", &elt2d);` with `elt2d` a `TypeOfFE2d`; the 3D / surface / curve versions are bound to the 2D name: `AddNewFE3("P33d", &elt3d, "P3")` (also `AddNewFES`, `AddNewFEL`) |

  The plugins of `plugin/seq` and `plugin/mpi` (e.g. `Element_P3.cpp`, `Element_PkEdge.cpp`, `splitmesh3.cpp`,
  `mshmet.cpp`) are ported and can be used as examples.

### Fixed
- bamg: the reference numbers of the vertices on geometry vertices are initialised (`buildmesh` from a geometry file, `adaptmesh`)
- 2D mesh tools: `gluemesh` with `eps=0` keeps the boundary labels and `eps=` is read as a real (output of
  `tutorial/glumesh.edp` changed); `splitmesh` no longer loses 2 triangles next to a clockwise hole; `trunc(labels=,
  region=)` are applied; `change(rmInternalEdges=false)` keeps the internal edges; `SameMesh` no longer asserts;
  `binside=` of `intalledges` works; `ClosePoints` returns the nearest vertex (the old one was approximate)
- 2D finite elements: sign of `dx`, `dy` of `P1edge` … `P5edge`; second derivatives of `P1dc1`, `P1dcnc` (were
  `dy`), `P2pnc`, `P3nc`, `P3pnc` (were 0); no NaN in the second derivatives of `HCT`; second derivatives of `RT1`,
  `RT2`, `BDM2`, `PkEdgedc`, `P1bnc` computed (were `ffassert(0)`)
- the derivatives of the piecewise constant elements on faces, edges and vertices (`P0face3d`, `P0VF3d`, …) are 0 in
  `interpolate(…, op=)` (the array of basis functions was not cleared)
- Delaunay kernel `mshptg8_`: read past the end of an array when all the points are aligned (random result or crash)
- `buildmeshborder`: each boundary edge goes from the first to the second vertex of its edge of the border (both were the
  first vertex: edges of length 0), no triangulation (a straight line or an open border is accepted), no leak
- 2D boundary edges in no triangle (`buildmeshborder`, or an edge glued to a mesh without touching its triangles):
  `int1d` (value, linear and bilinear forms), `on()`, `change(flabel=)` and the normal `Th.be(k).N` stop with an error
  instead of a crash or a wrong value; `movemesh` and `gluemesh` use the edge and its vertices themselves
- `raxicurvature`: the tolerance of the axis test comes from the selected edges at the vertex (it came from the mean
  size of the triangles: a part of the mesh not selected changed the curvature)
- `raxicurvature`: at a vertex on the axis, the angle is taken in ]-pi, pi] (a curve reaching the axis downwards gave a
  jump of 2 pi, e.g. 1.0273 instead of -0.0334); without triangle the axis tolerance comes from the edges at the vertex
- 2D: `square(nx, ny)` with nx or ny not positive is a script error; `triangulate` sets the regions to 0; `lenEdge`
  without current edge (e.g. in `int2d`) is the length of the edge 2 of the triangle, as before, without reading out
  of bounds; with vertices in no triangle, their dof are 0 after an interpolation
- `readmesh` (read by bamg): a given edge between triangles that is the side of none no longer gives the error 888
  (the table of edges had no room for it)
- `readmesh` (read by bamg): a vertex in no triangle stops with an error instead of a crash; a boundary edge in no
  triangle is removed with a warning (it was removed silently); `mesh Th("file.msh")` keeps both
- 2D point location outside a mesh whose true boundary (sides without neighbour) is not all in the boundary edges
  (`gluemesh(..., labtodel=)`, `emptymesh(Th, ssd)`): the value at an outside point is that of its projection on the
  true boundary, independent of the search path (it depended on the path, e.g. in `examples/tutorial/shur-comp.edp`);
  no assertion failure, and the search near edges or vertices in no triangle is no longer slow
- 2D point location outside a mesh: the value is that of the orthogonal projection on the nearest side of the boundary
  (the nearest side was searched among a few sides near the nearest middle, with the distance to another side of the
  triangle: a point on another side or component could be taken); with several components, and faster
- 2D point location: a point whose nearest point of the boundary is a vertex is inside if it is in the cone of a
  triangle at this vertex (a point inside near a reflex corner was projected, a point outside near an acute corner or
  a vertex shared by several parts went through all the triangles); with two parts of the boundary at the same place
  (meshes glued with sides which do not match), a point is inside if one of the sides at the smallest distance says so;
  `searchMethod = 1` gives the same projection as the default method for a point outside (a point outside by less
  than the tolerance of the walk, 1e-6 in barycentric coordinates, can be taken inside by one method only)
- 2D point location outside a mesh: the projection is on the true boundary only, not on an internal boundary edge
  (a point inside near an internal labelled edge could be taken outside); the search box of the nearest side is
  rounded up in the integer coordinates of the tree (an assert with components far apart)
- periodic `adaptmesh` of a mesh with a given edge in no triangle: the periodic edges keep their pair after its removal,
  also when it is the first edge of its periodic class
- `raxicurvature`: no nan at a vertex of two selected edges oriented towards it
- `try`/`catch` restores the current point (`x`, `y`, label ...) when it catches an error thrown in the middle of an
  integral or an assembly
- 2D: label of the edge (not the region) in the linear form `intalledges` (B2); `interpolate` from a 2D fespace to a
  curve or surface out of the plane z=0 (B7); `vtkload*(…, fields=)` on binary files (B38); `gmshload*` on MSH 4
  files ends with a message (B54); `plot`: `aspectratio=` in file outputs (B73), `varrow=` no longer changes the
  number of isovalues (B74), heap overflows with empty `viso=`/`varrow=`, `nbiso=0`, `nbarrow=0` (B75)
- `solve` / `problem` with several unknowns in the same space (`[u, v]` in `Vh`): the product space keeps the periodic
  conditions of the space and the right number of dof per node for a discontinuous space (singular matrix with
  `P1dc`); also in 3D. Spaces with a variable number of dof per node (e.g. `P3`) still use the general sum of spaces,
  without the periodic conditions (as before)
- `uniqueBE`: 1 on the boundary and on one side only of the internal edges / faces, for all the mesh types (it was 0
  on the boundary and 1 on both sides in 3D, on surfaces and on curves); in 3D and on surfaces, a non-manifold item
  (face or edge of more than 2 elements) is 1 for each element; on a curve, a vertex shared by more than 2 segments is
  1 for one segment only
- periodic conditions between disjoint boundaries with shared or close abscissas: the border elements are matched one
  to one by their exact abscissas, whatever the order of the components (an ambiguous matching is an error); the same
  matching for `adaptmesh(periodic=)` (it aborted for close abscissas)
- 2D mesh: a point location, `dist`, `projection` on a mesh without triangle is a script error (`chi` is 0); the 2D
  importers (`gmshload`, `vtkload`) triangulate a file without triangle (boundary edges, or points only) and report a clockwise triangle as a script error
- `adaptmesh(splitin2=true)`: room for the split vertices; `nbvx=` too small is a script error

## [4.17]

### Added
- Element P1nc3d  (crouzeix Raviart)  in plugin Element_P1nc_3d in 3d and in Surface (meshS)
  and the test is testFE-P1nc3d.edp

### Changed
-

### Deprecated
-

### Removed
-

### Fixed
- correction of finite Element  P4 in 3d (Thank of A. Chabib and P-H Tournier)
   See  plugin Element_P4, test exemples/plugin/testFE-P4.edp

## [4.16]

### Added
 Add support for ChangeNumbering with array of Mat and KNM
 Add example of error indicator mesh adaptation in 3d see  examples/3d/adaptindicator3dP1.md
 Add DG laplace problem in 1d  see examples/3dCurve/LapDG2-1d.edp
### Changed
-

### Deprecated
-

### Removed
-

### Fixed
    - missing check test in examples/3d with mmg plugins
    - in meshL intallBE 
    - correct P2ncL, P3ncL memory problem (typo)

    - trunc of surface mesh, a bug can occur in case on non manifold case (memory fault)
       (Thanks to PHT) 22/Sep/25, 24/Sep/25 recorrect because the basic trunc bugs (hard bug, conseptual ).
    - in formal operation in array  (ie [1]-[1] is not [0] but [2], same for "./" and ".*" operator  ) 3/Sep/25
    - fixed the size of block sparse matrix : the size zero matrix (expression  0) could be a positive number,
    but the size of null Z,  ( `matrix Z(0,0);`) coubd be no negative :
     matrix Z(0,0); matrix A = [[Z,1],[Z,1]];// A is 2x1 matrix : the size of first column is zero.
     matrix B = [[0,1],[0,1]]; // B is 2x2 matrix

    - bug in mat_interpolation of set of point with inside=true flag ( wrong set ) in 2d,3d, surface.
    - pass LDFLAGS=@LDFLAGS@ to petsc  configure
    - correct wrong assert in ClosePoints.cpp  (k<9) => (k<=9)
    - correct  in interpolate(Vh,xx,yy,zz) du to copy past error :
         Warning ambiguity Polymorphic Find 4
    - Do not go through empty arrays to avoid false-positive assertion in: 

>  real[int] a(2), b; real[int] c = [b, a, b, b];  assert(c.n == 2); 

    - correct integer overflow in computation of nbvx in some big case in bluidmesh 
    - correct chdir on windows if mix / and \ in path
    - correct in ff-c++ the check of mpi
    - Add `bem example` in Windows distrib
    - correct windows install  (cf WindowsPackage.m4)
    - correct in scan.cpp in case empty markdown section


## [4.15]

### Added

- FreeFEM can now run Markdown (.md) files as well as .edp files. Markdown can be used to document your FreeFEM scripts (see for example the .md files in the [examples/examples](https://github.com/FreeFem/FreeFem-sources/tree/master/examples/examples) directory). When running a .md file, FreeFEM will execute the code contained in the FreeFEM code blocks, delimited by  
  ````
  ```freefem
  [freefem code]
  ```
  ````

  Documented Markdown examples in the distribution can be viewed on the [documentation website](https://doc.freefem.org) (toggle Search in examples). Markdown can be previewed with e.g Visual Studio Code, with the [FreeFEM VS Code extension](https://marketplace.visualstudio.com/items?itemName=Pierre-Marchand.vscode-freefem) providing syntax highlighting for FreeFEM code blocks.

- add command `md2edp` to extract freefem code form Markdown file.

- add read binary file with short number in bfstream plugin
- add 3d case in ClosePoints plugin : function Voisinage3, ClosePoints3

- add `real[int,int] at=A';`

- Powell Sabin `splitmesh6PowellSabin(Th)`  splitting for Scott–Vogelius lowest Stokes Element in 2D
  in plugin/seq/splitmesh6.cpp

- Worsey Farin `splitmesh12WorseyFarin(Th3)` splitting for Scott–Vogelius lowest Stokes Element in 3D
  in  plugin/seq/splitmesh12.cpp

- interface with functional interface with `fgmres` (Linear and affine) in real and complex case
  see tutorial/algo.edp
- Finite element `BDM2` and `BDM2ortho` in test, Bug in BDM2ortho corrected the 4 sept 2023 in version: v4.13-130-g1af52457
- Conversion of matrix or transpose of matrix in `int[int][int]` array to get the structure of sparse matrix.
  see tutorial/sparse-matrix.edp example at end
  ```
  matrix A = va(Ph,Vh);
  int[int][int] a = A, at= A';//  only the sparsity pattern of  matrix
  ```
- a meshL finite element function can be seen as a real function with 1, or 2 parameters:
  ```
   meshL ThL = segment(10); fespace VhL(ThL,P1); VhL u= x;
   cout << u(0.5)   << endl;
   cout << u(0.5,0) << endl;
  ```
- Example to code convolution of two functions with one with a small support
  to be not too expensive, see tutorial/Convolution-Sample.edp example
- Support for dense blocks in PETSc matrices
- GenEO for saddle-point examples with PCHPDDM in PETSc
- Distributed ParaView output on `meshS`
- Interface to `mmg2d` for two-dimensional `mesh`
- Support for Mmg parameters `-localParameter`, `-nosizreq`, `-hgradreq`

### Changed

- PETSc 3.22.2
- move the plugin msh3 in kernel , so remove all `load "msh3"` in all examples and .idp files

### Deprecated

-

### Removed

-

### Fixed
 - try to fix orientation of internal edges in 2d.
 - fix missing break and continue in for [ i,ai:a] loop 
 - line number in macro error (thank to P-H Tournier)
 - fix problem in integration of moving test or unknown function in 2d mesh:
    ```
    varf ab([u],[v]) = int2d(Th,mapu=[Xo,Yo])(u*v);
    matrix AB = ab(Zh,Rh);
    ```
   we remove code a piece of code. 

 - fix problem in mesh of a ring from a square (missing option to remove duplicate vertices)
   example: `mesh Th2=square(19,5,[(1+y)*cos(2*pi*x),(1+y)*sin(x*pi*2)],removeduplicate=1)   ;`
 - Segmentation fault problem in Write_hdf5 (problem of allocation in the stack not on the heap).
   if the mesh2 is too large.
- fix `(A'+A)` where func  `A =[[0,1],[0,0]] ;`
- correct integer overflow (in rare case) when calling INTER_SEG1d use in interpolation on Th3,ThS, ThL
     thanks to G. Sadaka for finding the bug.
- correct hidden faces on surface mesh (ffglut)
- remove optimisation flag ppm2rnm.cpp in macOS (load trap)
- correct abcisse curviline on reparametrage function (setcurveabcisse) in load "Curvature"
- correct compilation on ARM sonoma xcode 15.2
- correct mpi essai.edp MPI_ANY_SOURCE Pb.
- bug in P3pnc3d in vectorial case (thank to loic.balaziatchynillama@cea.fr )
- in `segment(10,region=1,label=ll);` region is now used.

---

## [4.14]

### Added

- Finite element BDM2 and BDM2ortho in test, Bug in BDM2ortho corrected the 4 sept 2014 in version: v4.13-130-g1af52457
- Conversion of matrix or transpose of matrix in `int[int][int]` array to get the structure of sparse matrix.
  see tutorial/sparse-matrix.edp example at end
  ```
  matrix A = va(Ph,Vh);
  int[int] a = A, at= A';
  ```
- a meshL finite function can be see as real function with 1, or 2 parameters
  ```
   meshL ThL = segment(10); fespace VhL(ThL,P1); VhL u= x;
   cout << u(0.5)   << endl;
   cout << u(0.5,0) << endl;
  ```
- Exemple to code convolution of 2 function with one with a small support
  too be not to expanxive
  see tutorial/Convolution-Sample.edp example
- Support for dense blocks in PETSc matrices
- GenEO for saddle-point examples with PCHPDDM in PETSc
- Distributed ParaView output on `meshS`
- Interface to `mmg2d` for two-dimensional `mesh`
- Support for Mmg parameters `localParameter`, `-nosizreq`, -hgradreq`

### Changed

- PETSc 3.20.2

### Deprecated

-

### Removed

-

### Fixed

- bug in P3pnc3d in vectorial case (thank to loic.balaziatchynillama@cea.fr )
- in segment(10,region=1,label=ll); region is now used..

---

## [4.13]

### Added

- Composite FE spaces and variational forms for coupled problems:

  - can now define composite FE spaces with different meshes/mesh types as
    ```
    fespace Uh(Th1,[P2,P2]);
    fespace Ph(Th2,P1);
    fespace Vh=Uh*Ph;
    ```
  - can define coupled problems using composite FE spaces, or directly with `<` `>` syntax:

    ```
    fespace Uh(Th1,[P2,P2]);
    fespace Ph(Th2,P1);
    Uh [u1,u2],[v1,v2];
    Ph p,q;

    solve Pb (<[u1,u2],[p]>, <[v1,v2],[q]>) = ...
    ```

    see `examples/examples/stokes_composite.edp` and `examples/examples/stokes_periodic_composite.edp`

  - this new type of composite problem can be used for FEM-BEM coupling and also benefits from automatic parallel assembly (in test) and can be easily solved using the distributed solver MUMPS, see `examples/bem/Helmholtz-2d-FEM-BEM-coupling-MUMPS-composite.edp`
  - composite problems can also be solved using PETSc (in test), see `examples/hpddm/Helmholtz-2d-FEM-BEM-coupling-PETSc-composite.edp`

- remove spurious cout in Curve/Line DG definition.

- add New Finite element 2d on mesh : RT0dc (discontinios RT0 ) in plugin Element_Mixte
  see example plugin/RT0dc.edp
  and P1nc (Crouziex-Raviart) + bulle : name P1bnc in plugin Element_P1ncdc
  and P1nc totaly discontinous + bulle ; name P1bdcnc in plugin Element_P1ncdc
  see example plugin/example testp1dcnc.edp
  for akram.beni-hamad@inria.fr
- add New finite element: P4S P^4 on meshS , P3pnc3d in Element_P3pnc_3d (Couziex-Raviart with P3 )
  see loic.balaziatchynillama@cea.fr for more information.
- add new interface for metis (see examples/plugin/metis.edp)
- Correct jump, mean, otherside of finite element function on mesh3, meshS, meshL
  (add missing code in method: MeshPoint::SetAdj() thanks to zuqi.tang@univ-lille.fr)
- try to build dmg install mac version
- add file script to build meshS from boundary meshL TL if the boundary is
  the graph of function from mean plane. see example in examples/3dSurf/buildmeshS.edp
  meshS Ts=buildmeshSminsurf(TL,1);// minimal surface
  meshS Tsl=buildmeshSLap(TL,1);// Laplace Surface ..
  meshS Tsl=buildmesh(TL,1,op);// op = 0 Lap and op =1 => minsurf.
- add sparse block to sparse matrix
  matrix A = va(Vh,Vh);
  matrix B(A.n*5,A.n*5);
  int i=2;
  B.add(1.+10*i,A,i*ndof,i\*ndof);

### Changed

- change isoline to do the job for meshS, see example plugin/isoline.edp
- change Curve function to be with 3 components to use the isoline data.
- change Curvature plugin to compatible with new isoline data for 3 d case.
- change some sprintf in snprint to remove warning

### Deprecated

### Removed

### Fixed

- bug in all P0face, P0edge, P0VF on mesh3,meshS, MeshL and also discontinous version (missing initialisation)
- bug in plot function and ffglut with parameter pdf="file.pdf" , because shift in plot named parameter not change in ffglut.
- genere a bug if zero size element in read MeshL from file.
- remove mistake when the border is badly defined , remove empty element in buildmeshL function.
- bug in array quadrature FE.

---

## [4.12]

### Added

- add new finite Element P2pnc3d of Stokes problem like Crouzeix-Raviard in 3d of P2 pylynome (see G. Allaire or loic.balaziatchynillama@cea.fr
  for detail )
- add pdfPLOT form fujiwara@acs.i.kyoto-u.ac.jp [http://www-an.acs.i.kyoto-u.ac.jp/~fujiwara/ff++-programs/]
  usage: plot( ..., pdf="filename.pdf", svg="filename.svg" );
- add missing code for Discontinous Galerkin in 3d for RHS
  ( see [problem-in-3d-discontinuous-galerkin-computation][https://community.freefem.org/t/problem-in-3d-discontinuous-galerkin-computation/2015/6] )
- add in examples/mpi/chamonix.edp : radiative transfer (use new plugin
  plugin/mpi/RadiativeTransfer_htool.cpp, illustrates the use of htool for compression
  of user defined matrix operator)
- transform a surface meshS in 2d mesh (warning with overloaping, no test) with movemesh:

  meshS Ths = square3(10,10,[x,y,square(2*x-1)+square(2*y-1)]);
  real[int] gzz;
  mesh Th2 = movemesh(Ths,transfo=[x,y,z],getZ=gzz);// get flat 2d mesh form meshS

- New 1d finite element P3 hermite (C1) finite element in plugin `Element_P3`
  meshL Th=segment(1,[x*L,0,0]); fespace Vh(Th,P3HL);
  see example end of example plugin/testFE-P3
- missing new 1d finite element P4 in plugin `Elemnt_P4`
- plugin `plugin/seq/MatrixMarket.cpp` to read and save matrix in MatrixMarket and add also a binary form
  (see examples/plugin/MatrixMarket.edp test)
- add ILU on complex matrix in plugin IncompleteCholesky
  remark:the IncompleteCholesky is writen but not tested
- add test of functionnal interface of complex eigen value problem in
  `examples/eigen/LapEigenValueFuncComplex.edp`

### Changed

- correct some old code with old version of K.facePermutation() function in
  plugin/seq/Element_Mixte3d.cpp and plugin/seq/Element_P2bulle3.cpp
  (not tested)

### Deprecated

-

### Removed

-

### Fixed

- fixe in A.RemoveHalf (alway return a new matrix)

---

## [4.11]

### Added

- add computation scalar product of R3 example : ( N'\*Tl)
- add tools to do compution with R3 vector see tutorial/calculus.edp
- add an example tutorial/tgv-test.edp see see what tgv do on matrix build.
- add R3 Th.be(k).N to get the normal of boundary element (in all mesh type)
- add R3 Th.be(k)[i].P to get the point (R3) of boundary vertices
- add R3 Th.be(k).measure to get the measure of the boundary elment
- add projection function to a mesh , meshL, MeshS or mesh3 with return a R3 point
- see new example dist-projection.edp example in examples
- add dxx, dyy, dzz, dxy, .. on P2L finite element
- add tools to compute solid angle : let R3 O; a given point, Th3 a mesh3 and ThS a meshS.
  solidangle(O,Th3.be(ke)) // triangular face is the boundary face
  solidangle(O,Th3[k],nuface) // triangular face is face nuface of tet Th3[k]
  solidangle(O,ThS[k]) // triangular face is ThS[k]
  solidangle(O,A,B,C) // triangular face i (A,B,C)
  Volume(O,Th3.be(ke)) // O, triangular face is the boundary face
  Volume(O,Th3[k],nuface) // O, triangular face is face nuface of tet Th3[k]
  Volume(O,ThS[k]) // O, triangular face is ThS[k]
  Volume(O,A,B,C) // (O,A,B,C) tet ..
- in bem pluging add array of HMatrix
- examples/3d/Connectivite-3d.edp or /3dSurf/Connectivite-S.edp of test.
- 3 function mapk, mapkk, mapkk to set a function in fourier space with k parametre
  R3 K; // le fourier variable allway 3d (sorry)
  int n1=16,n2=8, n3=4;
  real[int] tab1(nx,tab2(nx*ny),tab3(nx*ny\*nz);
  mapk(tab1,K,sqr(K.x));
  mapkk(tab2,ny,K,K.norm2);
  mapkkk(tab3,ny,nz,K,K.norm2);
  // Remark you can change K by P (current point)
- in SurfaceMesh.ipd fonction to build a Isocaedron and a Sphere from this Isocaedron
- new finite element on MeshS this finite element is the ortogonal of RT0 on surface, or
  Nelelec Finite Element on triangle with one DoF per mesh edge and where the DoF is the
  current on Edge in orientate edge by number of vertices.
- plugin Element_P3pnc for new 2d finite element P3pnc (P3 + 2 bulles) nonconforming (continuite of P2 mod)  
  and add 2 examples with this new finite element
  examples/plugin/cavityNewtowP3pnc.edp examples/plugin/testFE-P3pnc.edp
- plugin Element_P3nc for new 2d finite element P3pnc (P3 ) nonconforming (continuite of P2 mod)  
  and add examples with this new finite element
  examples/plugin/testFE-P3pnc.edp
- function to set dirichlet Boundary conditon on matrix A (real ou compex) trought an real[int]
  (if none zero => set BC )
  setBC(A,au1[],-2); and the example
  examples/3d/Elasticity-simple-support-BC.edp

### Changed

- the beaviour of linear solver UMFPACK, CHOLMOD in case of error , now FreeFEm exit on ExecError like in MUMPS
- PETSc 3.17.0

### Deprecated

-

### Removed

- map function in plugin dfft

### Fixed

- pow(int,int) now call int version not complex version..
- correct the normal the N implicite variable on meshL case
- correct version dump in banner FreeFem++ - version 4.10 (V ...
- correct in CPU time on big mesh due to do bad HCode in HashTable.hpp
- bug in array of finite element on meshhS, meshL (ie. `fespace Vh(ThS,[P1,P1]);` )

---

## [4.10]

### Added

- ridgeangle named parameter in ExtractMeshL in msh3 plugin
- DG formulation in 1d :
  add integral of all border of element : `intallBE(ThL)` and unified the notation by adding
  `intallBE(ThS)` , `intallBE(Th2)`, `intallBE(Th3)`
  `nuVertex` of now the vertex number of element in intallBE0d integral
  `BoundaryBE`, `InternalBE` to know if border element (BE) is on true boundary of not.
  update `nElementonB` in case on no manifold data (value greater > 2) in meshL, MeshS case ..
  add code to use jump, mean, otherside of test function on MeshL case. ( not in mesh3 ) to compute RHS.
- add getcwd() function in shell plugin to get the current working dir
- add nuVertex to get the vextex on element in some int?

### Changed

- PETSc 3.16.1

### Deprecated

- SLEPc and SLEPc-complex have been part of PETSc and PETSc-complex for multiple releases and are now deprecated

### Removed

-

### Fixed

- examples/potential.edp correct problem in times loops and BC
- tutorial/mortar-DN-4.edp correct problem of region number in meshL
- fix problem in Curve mesh and intallBE , vertex number is wrong
- portability issue on arm64-apple with `make petsc-slepc`
- fix assertion failure with `transfer` and `transferMat` with some finite elements

---

## [4.9]

### Added

- add P3 lagrange finite element on meshS and meshS
- add new plugin `meshtool`to add tool to compute the number of connected components of a all kind of mesh
  (mesh,mesh3,meshS,meshL) with 2 kind of connected components ones on interior part of the mesh (default) ans
  secondly on the closure of the mesh (see `examples/hpddm/bConnectedComponents.edp` )
  add functions int[int] In=iminP1K(Th,u) or int[int] Ix=imaxP1K(Th,u) get the array min/max of value u[i]  
  where i is vertex number on each element k, so we have u[Im[k]] = min u[i]/ i in k;
- add in plugin `bfstream` to to read binary int (4 bytes) to read fortran file and try to pull tools to share the endiannes
  in progress
- add gluemesh of array of MeshL and MeshS type
- interface to `PC_MG_GALERKIN_BOTH`
- Kronecker product of two sparse matrices `matrix C = kron(A, B)`
- add lot of finite element on Mesh3, MeshS, MeshL of Discontinous Galerling Element
  in 3d : P1dc3d, P2dc3d, P3dc3d, P4dc3d , P0edge3d ,P0edgedc3d , P0face3d ,P0facedc3d , P0VF3d ,P0VFdc3d ,
  on Surface : P1dcS, P2dcS, P3dcS, P4dcS , P0edgeS ,P0edgedcS , P0VFS ,P0VFdcS,
  on Curve : P1dcL, P2dcL, P3dcL, P4dcL , P0VFL ,P0VFdcL
  remark; the associated generic name existe of P1dc, P2dc, P0edge, P0VF and all dc finite element corresponding to
  no continuity across element.
- add code of intallfaces to do Discontinous Galerkin formulation in 3d (in test FH.)
- add dist function to a mesh , meshL, MeshS or mesh3
- signeddistfunction to a meshL or meshS
- add buildmesh functon to build a 2d mesh from a meshL (same as buildmesh see examples/3dCurve/border.edp)

### Changed

- Now the order to find MPI in configure is first if you have PETSC then take MPI from PETSc
  otherwise use previous method
- on MeshL defined with buildmeshL now the default label are 2*k-1 (resp. 2*k) for the begin (resp. end) of curve
  where k is the order of curve use in buildmeshL. So if you have one curve the labels are 1 and 2.
  And new the element label are te region number not the label.
  This element are not really test so be carfull.
- PETSc 3.15.0

### Deprecated

-

### Removed

-

### Fixed

- bug in Find triangle contening point in 2d (border case),
  `int Mesh::DataFindBoundary::Find(R2 PP,R *l,int & outside) const`
  the parameter l not correclty return due to local variable.
- set CFLAGS=-Wno-implicit-function-declaration to complie with Apple clang version 12.0.0 (clang-1200.0.32.29)
  to remove following error: implicit declaration of function
  correct `3dCurve/basicGlue.edp`and add missing test
- bugs in SLEPc `SVDSolve()` with a rectangular `Mat`
- bugs in nElementonB for DG 3d formulation.

---

## [4.8]

### Added

- Bilaplacian example using Morley FE with PETSc, see `examples/hpddm/bilaplacian-2d-PETSc.edp`
- Oseen problem preconditioned by PCD, see `examples/hpddm/oseen-2d-PETSc.edp`
- SLEPc polynomial eigenvalue solver `PEPSolve()`
- add trivial example to check periodic boundary condition on meshS , meshL , mesh3
  examples/3d/periodic3.edp examples/3dSurf/periodicS.edp
  examples/3dCurve/periodicL.edp

### Changed

- PETSc version 3.14.2
- Mmg version 5.5.2
- link of ffglut so change in configure.ac and Makefile.am LIBS -> FF_LIBS and LIBS become empty
  to remove default libs
- change number of save plot in ffglut from 10 to 20 for O. Pironneau

### Fixed

- some memory leaks
- the periodic boundary condition have wrong before first a sementic level of MeshS and MeshL case.
  the new syntexe is for example:
  meshL Tl=segment(10); fespace Vl(Tl,P1,periodic=[[1],[2]]);
  meshS Th=square3(10,10,[x*2*pi,y*2*pi]); fespace Vh2(Th,P1,periodic=[[1,x],[3,x],[2,y],[4,y]]);
- fixed '\*' keyboard trick, to keep the viewpoint in ffglut or not.

---

## [4.7-1]

### Changed

- change the language definition to use type as a construction function with named arguments for bem plugin
- PETSc version 3.14.0
- ARPACK compiled by SLEPc
- Mmg version 5.5.0
- -std=c++14 instead of -std=c++11 when possible

### Removed

- plugins thresholdings, symmetrizeCSR, and fflapack and associed example

### Fixed

- problem compilation with gfortran-10 of arpack and mumps (add -fallow-argument-mismatch flags)

---

## [4.7]

### Added

- new way to build matrix between 2d Finite element 2d and Curve finite element to do mortar (Thank to Axel ) , see first example `examples/tutorial/mortar-DN-4-v4.5.edp`
- add `Ns` normal vector in R^3 on meshS (normal of the surface) of current point (to day Ns of [x,y,0] plan is [0,0,-1]) no be compatible to exterior normal.
- add `Tl` tangent vector in R^3 on meshL (tangent vector of the line/curve) of current point
- compile ffmaster / ffslave example under windows (thanks to johann@ifado.de)
- Boolean parameter `spiltpbedge` in `buildmesh` to split in to edge with two boundary vertices
- interface to PETSc DMPlex, see `examples/hpddm/DMPlex-PETSc.edp`
- function `MatDestroy`
- function `MatPtAP` and `transferMat` for parallel interpolation between non-matching grids, see `examples/hpddm/PtAP-2d-PETSc.edp` or `examples/hpddm/diffusion-mg-2d-PETSc.edp`
- preliminary interface to `SVDSolve` from SLEPc to compute singular value decompositions, see `examples/hpddm/mf-2d-SLEPc.edp` or `examples/hpddm/helmholtz-2d-SLEPc-complex.edp`
- preliminary interface to `NEPSolve` from SLEPc to solve nonlinear eigenvalue problems, see `examples/hpddm/nonlinear-2d-SLEPc-complex.edp`
- `transpose` parameter when constructing a `Mat` for defining a matrix-free transposed operation
- interface to `PetscMemoryGetCurrentUsage`
- add P2b, RT0, RT1 surface FE (P2bS, RT0S, RT1S))
- add operator interpolate (2d->3d surface)
- add operator x = A'\*b; where x, b are array and A 2 dim array (full matrix) and generate an error in case of b'\*A or b'\*A expression
- function `MatLoad` to load a PETSc `Mat` from disk, see `examples/hpddm/MatLoad-PETSc.edp`
- possibility to assemble a symmetric `HMatrix<complex>` and to densify a `HMatrix<complex>` into a `Mat<complex>`

### Changed

- moved Htool to its new GitHub location
- ScaLAPACK and MUMPS are not compiled by PETSc anymore if there is no Fortran compiler
- MPICH is compiled by PETSc if no MPI is detected during configure, see https://community.freefem.org/t/feature-request-use-download-mpich-on-ubuntu/407
- PETSc version 3.13.5
- force `--with-cudac=0` in `make petsc-slepc`, see https://github.com/FreeFem/FreeFem-sources/issues/141
- change DSL keyword P1dc3dL->P1dcL and P1dc3dS->P1dcS
- rename `view`, `hasType`, `changeSchur` to respectively `ObjectView`, `HasType`, and `ChangeSchur`

### Deprecated

- rename `changeNumbering`, `globalNumbering`, `originalNumbering`, `changeOperator`, `destroyRecycling`, and `attachCoarseOperator` to respectively `ChangeNumbering`, `GlobalNumbering`, `OriginalNumbering`, `ChangeOperator`, `DestroyRecycling`, and `AttachCoarseOperator`
- `Nt` the normal vector of the current (wrong on meshL) use `Ns` or `Tl`

### Removed

- `augmentation` routine from the PETSc plugin
- `MPIF77` variable

### Fixed

- lot of mistake in MeshL element add a example o check lot of thing `tutomesh1d.edp`
- fixed problem of change of mesh when rebuild 2d mesh with buildmesh, .... (Thank to P. Jovilet to points this problem)
- missing METIS library when using SuiteSparse compiled by PETSc
- missing `-fno-stack-protector` when building PETSc on Windows, see https://community.freefem.org/t/error-loading-complex-petsc-slepc-library/370
- fixed ffglut for the plotting of FE array solution
- fixed ffglut bug on MacOS Catalina , draw inn only half windows screen (Apple Bug ???)
- correct P0VF finite element
- `abs` function of array

---

## [4.6]

### Added

- new search algorithm for the element containing a point (more safe) in mesh of type mesh3, meshS, or meshL.
- new function `hasType` to know if a PETSc component has been installed, e.g., `hasType("PC", "hypre")`
- eigenvalue problems on linear elements, cf. `examples/eigen/LapEigen1DBeltrami.edp` or `examples/hpddm/laplace-beltrami-3d-line-SLEPc.edp`
- `--download-cmake` in PETSc configure if there is no CMake available
- flags `--with-[slepc|slepccomplex]-include` and `--with-[slepc|slepccomplex]-ldflags` for when SLEPc has been built outside of FreeFEM or PETSc
- interface to `KSPSetResidualHistory` and `KSPGetIterationNumber`
- interface to `mpiWaitAll`
- new function extract, allows to build a curve mesh from a 2d mesh (can extract a labeled boundary, apply a geometric transformation)
- ffglut can plot a vectorial FE function in surface 3d
- distributed ParMmg interface, cf. `examples/hpddm/distributed-parmmg.edp` or `examples/hpddm/laplace-adapt-dist-3d-PETSc.edp`
- new parallel interpolator on non-matching meshes, cf. `examples/hpddm/transfer.edp`
- ability to solve problems in single precision or with 64 bit integers
- tool to read data form vtk file only in 3d (cf. plugin iovtk a first example `examples/plugin/iovtk.edp`)
- tool to read/wrile ply file of meshL, mesh3, MeshS : Polygon File Format / Stanford Triangle Format do `load "ioply"`
  see `examples//3dSurf/operatorsOnMeshS.edp`

### Changed

- new `tgv` values: -10 => zero row, -20 => zero row/column
- Windows binary now shipped with PETSc/SLEPc
- BEM examples are now in `examples/mpi`
- plot border type is now in 3d (border 2d and 3d)
- PETSc version 3.13.0

### Fixed

- `--enable-download_package` may now be used to download a single package, e.g., `--enable-download_metis`
- compilation of PETSc under Windows
- compilation of plugins when using static libraries
- correct detection problem in FE type when use a vectorial FE
- macro concatenation with spaces in arguments
- correct bug in `plugin/seq/Schur-Complement.cpp`
- correct ambiguity bug in `plugin/seq/bfstream.cpp` (reading real or integer)
- compilation of plugin libff-mmap-semaphore.c under windows

---

## [4.5]

### Added

- for windows version: rename under mpi `MUMPS` in `MUMPS_mpi` and in sequentiel in `MUMPS_seq` due to conflict between seq. and mpi version so all MUMPS load become `MUMPS_seq` or `MUMPS_mpi`in all examples
- correct link edition with fortran mpi under windows juste use the msmpi (just use `libmsmpi.dll` )
- new `mmg` and `parmmg` (parallel mmg) plugins interfacing mmg5 and parmmg libraries, to replace `mmg3d-v4.0` and `freeyams` (Thanks to P-H Tournier)
- a true 3d anisotropic mesh adaptation `examples/3d/Laplace-Adapt-aniso-3d.edp`
- an example to extract surface mesh from isovalue in `examples/3dSurf/Pinochio.edp`
- function `f.eatspace` to reach eof on istream file which return false in case of EOF.
- function `f.length` to get the istream file length
- Interface to `PetscLogStagePush()`/`PetscLogStagePop()`
- Ability to directly assemble a `Mat` using a `varf`
- New `bem` plugin for the Boundary Element Method (using htool and BemTool libraries)
- New DSL for BEM (varfbem see examples/bem)
- add int0d to apply Neumann BC (curve FE), differential operators (dx,dy,...), compute an 1d integral
- add P1dc FE for Border FEM (possible to define a new FE with plugin)
- PETSc as a subdomain solver for HPDDM

### Changed

- correct ffglut (bug in case of changing number of nb isovalue)
- PETSc version 3.12.4
- Change the point search triangle algorithm to be sure in any case (in test)
- Sline operator renamed to segment
- In square3, segment, movemesh functions: geometry transformation can now be [X] or [X,Y] or [X,Y,Z] according to the minimal shape element dim
- PETSc now download OpenBLAS if there is no BLAS found by FreeFEM configure

### Deprecated

- freeyams plugin
- mmg3d-v4.0 plugin

### Fixed

- fix plot for curve mesh

---

## [4.4-3]

### Added

- Preliminary support for symmetric distributed PETSc matrices (MATMPISBAIJ instead of MATMPIAIJ)
- Interface to AMS, Hiptmair--Xu preconditioner for problems in H(curl), see maxwell-3d-PETSc.edp
- FEM on curve 3D (in test)
- P0, P1, P2 curve 3D FE (scalar for the moment)
- i/o medit and vtk format for curve FE
- checkMesh() function, allow to remove multiple vertices, elements and border elements (argument: precisvertice(double),removeduplicate(bool))
- possible to build a curve mesh from a surface, ThS = buildBdMesh(ThS) and define this new mesh by meshL ThL= ThS.Gamma
- can extract a border part of a meshL (meshL ThL = extract(ThL,label=llabs))
- Support for optimized boundary conditions with PETSc, see helmholtz-2d-PETSc-complex.edp
- buildmeshL() function: build meshL from borders
- `mpiCommSelf` keyword

### Changed

- function buildSurface(...) renamed by buildBdMesh(...)
- line3(...) renamed by SLine(...)

### Removed

- FFTW is not compiled by PETSc anymore
- Spurious outputs in TetGen plugin
- curve3 type -> border
- hypre examples since it is not downloaded by FreeFEM for many months (use PETSc instead)
- `dscalprod` routine from HPDDM and PETSc plugins, use `A(u, v)` with `A` a `Mat` or a `schwarz` object
- `export` function for `macro_ddm.idp`, use `savevtk` as in the sequential iovtk plugin

### Fixed

- plotMPI function for plotting 3D solutions, problem with serialize
- variable mes in clean_mesh function
- correct bug verflow in plugin iohdf5
- correct problem with buffer iostream function (buffer must be out of range )
- correct i/o vtk and by defaut write at binary format
- fix an overflow in RT13d FE
- problem with auto-build of border mesh

---

## [4.4-2]

### Added

- add matrix and array tools (FH)
  ```
   matrix A=eye(10);
  real[int,int] af = eye(10,10);
   real[int,int] a(10,10);
   int[int] I=[1,3,6];
   real[int] d = a.diag ; // get the diag of full matrix (no copy)
  real[int] dI= d(I); // init a array from renumbering array
   real[int] c= a(:,1)(I); // init a array from renumbering array
   real[int] aa= a.asarray; //  view full the matrice  as an array (no copy)
  a(2:5,3:7).diag= 200;
  a.diag += 100;
  ```
- adding of a global variable `lockOrientation` to allows the building of mesh without checking the orientation elements (AF)
- add plugin tool to build matrix edge/P1 with sign `mat_edgeP1` (FH)
- new examples `diffusion-2d-mg.edp` and `helmholtz-2d-mg.edp` showing how to use user-defined coarse corrections
- support for nonzero scalars in PETSc block matrices
- simpler constructor for sequential HPDDM matrices (no need for the restriction array and the partition of unity)
- array of `Mat` and `schwarz` types
- add mpi meshS (serialize object)

### Changed

- correct mistake in mpirank in case of broadcast with comm (thank tp PHT)
- update fftw to v3.3.8 and openblas v0.3.6
- in movemesh23 correct the argument label -> region to change label
- new implementation for the moving mesh functions, new arguments: boolean cleanmesh, removemultiple, rebuildborder
- new PETSc version 3.12
- templatize movemesh, setMesh functions
- add conditional tests in make check

### Fixed

- spurious output in PARDISO
- fix problem in ffglut (AF)
- detect hdf5 and gsl if no enable-download

---

## [4.4]

### Added

- interface to `TSSolve`, DAE/ODE solvers from PETSc
- interface to `TaoSolve`, Toolkit for Advance Optimization from PETSc
- simpler constructor for sequential PETSc matrices (no need for the restriction array and the partition of unity)
- some unit tests

### Changed

- PETSc version 3.11.3
- replaced custom implementations (`RNM::real`, `RNM::norm2`, and `Fem2D::norm`) by C++11 functions
- API of the macro `plotMPI`
- switched to inexact coarse operators in HPDDM by default
- RHS and solution vectors permuted in `IterativeMethod` and `DDM`
- `.mesh` are now saved using version 2 (which stores floating-point scalars in double precision)

### Removed

- legacy linear solver interfaces using the old matrix type
- dot products using CBLAS because of errors at link time
- Newtow function (bad name)

### Fixed

- assertion failure with some 3D meshes when doing `trunc(Th, true)` (thanks to F. Feppon)
- compile error when plotting arrays of vectorial functions

---

## [4.2.1]

### Added

- nested fieldsplit example `examples/hpddm/natural-convection-2d-PETSc-fieldsplit.edp`
- `int[int][int] array;` is now supported (a size was previously needed, i.e., `array(0);`)
- check selectivity during `make check`, depending on available 3rd party librairies
- new CI/CD tools for `develop` branch
- new gestion of mesh3 - meshS coupling
- square3, buildSurface... operators for meshS

### Changed

- SLEPc is now directly downloaded by PETSc with `--download-slepc`
- HPDDM and PETSc API have been simplified, instead of an `int[int]` and an `int[int][int]`, only a single `int[int][int]` is now needed
- `build` macros for HPDDM and PETSc have been simplified to follow the above API change, two parameters have been permuted as well to match the HPDDM and PETSc constructors
- PETSc version 3.11.2 and HPDDM with multilevel GenEO

### Removed

- old interfaces that were not maintained anymore (pARMS, PaStiX, hips) and that are available through PETSc
- spurious outputs when destroying some meshes
- old surface msh3 type, replaced by meshS

### Fixed

- multiple segmentation faults when using unitialized values (thanks to G. Sadaka)
- nested fieldsplits in the PETSc interface
- memory leaks in `SNESSolve` (nonlinear PETSc solvers)
- bug fix of `Cofactor` function
- various bug fixes on surface mesh

---

## [4.1]

### Fixed

- missing conj operation is some hermitian operation on complex sparse matrix like A+c*B', A*B' thanks to P-H Tournier
- writing CheckAllEdp to be compatible with new tree
- fix eps in trunc in case of very anisotrope mesh, Thank G. Sadaka

### Added

- CMake, thanks to [https://github.com/cdoucet](https://github.com/cdoucet)
- Surface finite element, thanks to [AFourmont](https://github.com/AFourmont)
- AppImage generation, thanks to [Alexander Sashnov](https://github.com/asashnov)

### Changed

- PETSc/SLEPc version 3.11

---

## [4.0]

- correct bug in RT1Ortho and RT2Ortho 2d in the computation of derivative (2018-01-30, Thank to Bryan.Bosworth@colorado.edu)
- uniformize 2d/3d in element, method EdgeOrientation(e) now return +1/-1
- change all the sparse matrix structure
- remove all map matrix jan 2019

### Added

- surface finite element (in progress)
- nElementonB (version 2d and 3d of nTonEge)
- area ( same the lenEdge) in 3d
- add function labels to get the array of label of a mesh
- add function regions to get the array of label of a mesh
- correct big bug in toRarray,toZarray, toCarray transform [ ... ] array to int[int], real[int], complex[int]

---

## [3.62] - 2018-08-31

### Added

- add x0=true/false, add veps=eps in solver parameters to initialazed of not the the CG , GMRES algo
  with 0 or previous value and veps is to get the absolue tolerance
- A tool of solve adjoint matrix A with only one single LU decomposition with LU, UMFPACK, GMRES  
   `u[]=A'^-1*b;`
- Add plugin to save matrix in Harwell-Boeing format (see Harwell-Boeing format)

### Fixed

- Fix bug in `trunc` (2d) in case of very fine mesh (eps too small)

---

## [3.61] - 2018-06-20

### Added

- Add name parameter `kerneln=`, `kernelt=`, `kerneldim=` for dissection solver
- Add option in method `toClose` function in `fquatree` to get the nearst point (for intersect meshes)
- Add missing file `curvature.edp`
- Add `imax`, `jmax`, `imin`, `jmin` to get index of row or column of the min or max coefficient<br/>
  We have: `A(A.imin,A.jmin) = A.min`
- Add cosmetics in macro (macro name, macro line...)

### Changed

- Pass to PETSc/SLEPc version 3.8.4/3.8.3

### Fixed

- Fix launchff.exe bug under windows 64 to choose a filescrip if no parameter
- Fix the label definition in case of `intalledges` in 2d
- Fix mpi_comm with MUMPS (very rare)

---

## [3.60] - 2018-04-13

### Changed

- The main distribution is now on Github

[Unreleased]: https://github.com/FreeFem/FreeFem-sources/compare/v4.17..develop
[4.17]: https://github.com/FreeFem/FreeFem-sources/compare/v4.16..v4.17
[4.16]: https://github.com/FreeFem/FreeFem-sources/compare/v4.15..v4.16
[4.15]: https://github.com/FreeFem/FreeFem-sources/compare/v4.14..v4.15
[4.14]: https://github.com/FreeFem/FreeFem-sources/compare/v4.13..v4.14
[4.13]: https://github.com/FreeFem/FreeFem-sources/compare/v4.12..v4.13
[4.12]: https://github.com/FreeFem/FreeFem-sources/compare/v4.11..v4.12
[4.11]: https://github.com/FreeFem/FreeFem-sources/compare/v4.10..v4.11
[4.10]: https://github.com/FreeFem/FreeFem-sources/compare/v4.9..v4.10
[4.9]: https://github.com/FreeFem/FreeFem-sources/compare/v4.8..v4.9
[4.8]: https://github.com/FreeFem/FreeFem-sources/compare/v4.7-1..v4.8
[4.7-1]: https://github.com/FreeFem/FreeFem-sources/compare/v4.7...v4.7-1
[4.7]: https://github.com/FreeFem/FreeFem-sources/compare/v4.6...v4.7
[4.6]: https://github.com/FreeFem/FreeFem-sources/compare/v4.5...v4.6
[4.5]: https://github.com/FreeFem/FreeFem-sources/compare/v4.4-3...v4.5
[4.4-3]: https://github.com/FreeFem/FreeFem-sources/compare/v4.4-2...v4.4-3
[4.4-2]: https://github.com/FreeFem/FreeFem-sources/compare/v4.4...v4.4-2
[4.4]: https://github.com/FreeFem/FreeFem-sources/compare/v4.2.1...v4.4
[4.2.1]: https://github.com/FreeFem/FreeFem-sources/compare/v4.1...v4.2.1
[4.1]: https://github.com/FreeFem/FreeFem-sources/compare/v4.0...v4.1
[4.0]: https://github.com/FreeFem/FreeFem-sources/compare/3.62...v4.0
[3.62]: https://github.com/FreeFem/FreeFem-sources/compare/3.61...3.62
[3.61]: https://github.com/FreeFem/FreeFem-sources/compare/v3.60...3.61
