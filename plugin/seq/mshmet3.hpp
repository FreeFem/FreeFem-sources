// the metric of solutions on a mesh3 by the mshmet library, shared by mshmet (mshmet(Th3, u, ...)), mmg
// (mmg3d(Th3, u, ...)) and parmmg (parmmg3d(Th3, u, ...)): the conversions of the mesh, of the solutions and of the
// metric (from mshmet.cpp), and MshmetM3Metric: the same metric as mshmet(Th3, u, v, ..., hmin=, hmax=, err=, aniso=,
// normalization=) for scalar solutions
// to include after ff++.hpp (it includes mshmetlib.h, not guarded: not to include again); link with the mshmet and libMesh libraries
#ifndef MSHMET3_HPP_
#define MSHMET3_HPP_
#include <vector>
#include "mshmetlib.h"

#ifdef __cplusplus
extern "C" {
#endif

#include <stdlib.h>
#include <assert.h>

/* prototype (re)definitions */
void *M_malloc(size_t size, char *call);
void *M_calloc(size_t nelem, size_t elsize, const char *call);
void *M_realloc(void *ptr, size_t size, const char *call);
void M_free(void *ptr);

/* ptototypes : tools */
int M_memLeak( );
void M_memDump( );
size_t M_memSize( );

#ifdef __cplusplus
}
#endif

static void myMSHMET_free(MSHMET_pMesh mesh, MSHMET_pSol sol) {
  /* free mem */
  M_free(mesh->point);
  if (mesh->nt) {
    M_free(mesh->tria);
  }

  if (mesh->ne) {
    M_free(mesh->tetra);
  }

  M_free(mesh->adja);
  M_free(mesh);
  M_free(sol->sol);
  M_free(sol->met);
  M_free(sol);
}

// 3d mesh function

static MSHMET_pMesh mesh3_to_MSHMET_pMesh(const Mesh3 &Th3) {
  MSHMET_pMesh meshMSHMET;

  meshMSHMET = (MSHMET_pMesh)M_calloc(1, sizeof(MSHMET_Mesh), "Mesh3");

  meshMSHMET->dim = 3;
  meshMSHMET->np = Th3.nv;
  meshMSHMET->nt = 0;
  meshMSHMET->ne = Th3.nt;

  meshMSHMET->point = (MSHMET_pPoint)M_calloc(meshMSHMET->np + 1, sizeof(MSHMET_Point), "point3");
  meshMSHMET->tetra = (MSHMET_pTetra)M_calloc(meshMSHMET->ne + 1, sizeof(MSHMET_Tetra), "tetra");
  meshMSHMET->adja = (int *)M_calloc(4 * meshMSHMET->ne + 5, sizeof(int), "adja3");

  int k;
  MSHMET_pPoint ppt;

  for (k = 1; k <= meshMSHMET->np; k++) {
    ppt = &meshMSHMET->point[k];
    ppt->c[0] = Th3.vertices[k - 1].x;
    ppt->c[1] = Th3.vertices[k - 1].y;
    ppt->c[2] = Th3.vertices[k - 1].z;
  }

  int i;
  MSHMET_pTetra ptetra;

  for (k = 1; k <= meshMSHMET->ne; k++) {
    const Tet &K(Th3.elements[k - 1]);
    ptetra = &meshMSHMET->tetra[k];
    ptetra->v[0] = Th3.operator( )(K[0]) + 1;
    ptetra->v[1] = Th3.operator( )(K[1]) + 1;
    ptetra->v[2] = Th3.operator( )(K[2]) + 1;
    ptetra->v[3] = Th3.operator( )(K[3]) + 1;

    for (i = 0; i < 4; i++) {
      ppt = &meshMSHMET->point[ptetra->v[i]];
      if (meshMSHMET->dim == 3 && !ppt->s) {
        ppt->s = k;
      }
    }
  }

  return meshMSHMET;
}

static MSHMET_pSol sol_mshmet(const int &dim, const int &np, const int &type, const int &size, int *typtab,
                       const KN< double > &solutions) {
  static const int wrapperMetric[6] = {0, 1, 3, 2, 4, 5};
  MSHMET_pSol sol;
  int k, ia, i;

  sol = (MSHMET_pSol)M_calloc(1, sizeof(MSHMET_Sol), "sol");
  sol->ver = 0;
  sol->np = np;
  sol->dim = dim;
  sol->type = type;    // nombre de solutions differentes
  sol->size = size;

  for (i = 0; i < sol->type; i++) {
    sol->typtab[i] = typtab[i];    // types des differentes solutions
  }

  sol->sol = (double *)M_calloc(sol->np + 1, sol->size * sizeof(double), "sol->sol");
  assert(sol->sol);

  for (k = 1; k <= sol->np; k++) {
    ia = (k - 1) * sol->size + 1;

    for (i = 0; i < sol->size; i++) {
      sol->sol[ia + i] = solutions[(ia - 1) + i];
    }
  }

  return sol;
}

static void metric_mshmet_to_ff_metric(MSHMET_pSol sol, MSHMET_Info *info, KN< double > &metric) {
  static const int invwrapperMetric[6] = {0, 1, 3, 2, 4, 5};
  int k, ia, i;

  if (info->iso == 1) {
    if (verbosity > 1)
        cout << " info->iso "
             << " metric " << metric.N( ) << " " << sol->np << endl;

    // isotrope
    for (k = 1; k <= sol->np; k++) {
      metric[k - 1] = sol->met[k];
    }
  } else {
    for (k = 1; k <= sol->np; k++) {
      ia = (k - 1) * 6 + 1;

      for (i = 0; i < 6; i++) {
        metric[(ia - 1) + i] = sol->met[ia + invwrapperMetric[i]];
      }
    }
  }
}

// the values of the solutions (expressions of any finite element space) at the vertices, evaluated in the first
// tetrahedron of each vertex (as mshmet); tabsol: sol.size() values per vertex
inline void MshmetM3Values(Stack stack, const Mesh3 &Th, const std::vector< Expression > &sol, KN< double > &tabsol) {
  MeshPoint *mp(MeshPointStack(stack)), mps = *mp;
  const int nv = Th.nv, ns = sol.size( );
  tabsol.resize(ns*nv);
  tabsol = 0.;
  KN< bool > done(nv);
  done = false;
  for (int it = 0; it < Th.nt; it++)
    for (int iv = 0; iv < 4; iv++) {
      int i = Th(it, iv);
      if (done[i]) continue;
      mp->setP(&Th, it, iv);
      for (int ii = 0; ii < ns; ii++) tabsol[i*ns + ii] = GetAny< double >((*sol[ii])(stack));
      done[i] = true;
    }
  *mp = mps;
}

// the metric of nbsol scalar solutions (tabsol: nbsol values per vertex) by the mshmet library: iso: nv sizes, else
// 6 values per vertex (m11, m21, m22, m31, m32, m33); nnu: the normalization (0: none, 1: relative to max|u|)
inline void MshmetM3Metric(const Mesh3 &Th, const KN< double > &tabsol, int nbsol, int nnu, bool iso, double hmin,
                           double hmax, double eps, KN< double > &metric) {
  KN< int > intopt(7);
  intopt = 0;
  intopt[0] = nnu; intopt[1] = iso; intopt[4] = verbosity;
  KN< double > fopt(4);
  fopt[0] = hmin; fopt[1] = hmax; fopt[2] = eps; fopt[3] = 0.;
  std::vector< int > typtab(nbsol, 1);// scalar solutions
  MSHMET_pMesh mshmetmesh = mesh3_to_MSHMET_pMesh(Th);
  MSHMET_pSol mshmetsol = sol_mshmet(3, Th.nv, nbsol, nbsol, typtab.data( ), tabsol);
  mshmetmesh->info.iso = iso ? 1 : 0;
  int res = mshmet::MSHMET_mshmet(intopt, fopt, mshmetmesh, mshmetsol);
  if (res > 0) {
    myMSHMET_free(mshmetmesh, mshmetsol);
    ExecError("mshmet: error in the mshmet library");
  }
  metric.resize(iso ? Th.nv : 6*Th.nv);
  metric_mshmet_to_ff_metric(mshmetsol, &mshmetmesh->info, metric);
  myMSHMET_free(mshmetmesh, mshmetsol);
}
#endif // MSHMET3_HPP_
