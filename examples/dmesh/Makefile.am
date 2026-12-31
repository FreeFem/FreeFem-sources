.NOTPARALLEL:
LOG_DRIVER = $(SHELL) $(top_srcdir)/bin/test-driver-ff
TESTS_ENVIRONMENT = TEST_FFPP=$(TEST_FFPPMPI) FLAGS_FFPP="-np 4 -nw" LIST_CONDITIONAL="$(LIST_CONDITIONAL)"

all-local: freefem++.pref

# Tests des maillages distribues (Dmesh, fespaces distribues, Mat issues de varf).
# Le partitionneur par defaut de distribute est metis ; les listes suivent les
# partitionneurs (partmethod =) et les solveurs (LU -> MUMPS) utilises par chaque test.
# test_perfInterpolate.edp est un benchmark (comparaison avec macro_ddm) : distribue, non lance.

TESTS_MPI_METIS = test_distribute_memory.edp \
	test_plotDistributed.edp \
	test_transferCoverage.edp

TESTS_MPI_METIS_PARMETIS = test_distribute_scatter.edp \
	test_partworkers.edp

TESTS_PETSC_METIS = test_assignDistributed.edp \
	test_dfespace_update.edp \
	test_interpolateMat.edp \
	test_rectangular.edp \
	test_rectangularTwoMeshes.edp \
	test_vectorFE.edp \
	test_components.edp \
	test_vectorTransfer.edp \
	test_transferSurface.edp \
	test_pointEval.edp

TESTS_PETSC_METIS_SLEPC = test_svdRectangular.edp

TESTS_PETSC_METIS_SCOTCH = test_evalDistributed.edp \
	test_intDist.edp

TESTS_PETSC_METIS_MUMPS = multigrid-interpolate.edp \
	test_interpolationDMeshes.edp \
	test_rhs.edp \
	test_stokes_block.edp \
	test_solverParameters.edp \
	test_periodic.edp

TESTS_PETSC_METIS_SCOTCH_MUMPS = test_distributedSolver.edp

TESTS_PETSC_METIS_PARMETIS_SCOTCH_MUMPS = test_distribute_multi.edp \
	test_partition.edp \
	test_subcomm.edp


TESTS_PETSCCOMPLEX_METIS_MUMPS = test_solverParameters-complex.edp

if MPI
if METIS
CONDITIONAL_MPI_METIS = $(TESTS_MPI_METIS)
if PARMETIS
CONDITIONAL_MPI_METIS_PARMETIS = $(TESTS_MPI_METIS_PARMETIS)
endif PARMETIS
if PETSC
CONDITIONAL_PETSC_METIS = $(TESTS_PETSC_METIS)
if SCOTCH
CONDITIONAL_PETSC_METIS_SCOTCH = $(TESTS_PETSC_METIS_SCOTCH)
endif SCOTCH
if MUMPS
CONDITIONAL_PETSC_METIS_MUMPS = $(TESTS_PETSC_METIS_MUMPS)
if SCOTCH
CONDITIONAL_PETSC_METIS_SCOTCH_MUMPS = $(TESTS_PETSC_METIS_SCOTCH_MUMPS)
if PARMETIS
CONDITIONAL_PETSC_METIS_PARMETIS_SCOTCH_MUMPS = $(TESTS_PETSC_METIS_PARMETIS_SCOTCH_MUMPS)
endif PARMETIS
endif SCOTCH
endif MUMPS
if SLEPC
CONDITIONAL_PETSC_METIS_SLEPC = $(TESTS_PETSC_METIS_SLEPC)
endif SLEPC
endif PETSC
if PETSCCOMPLEX
if MUMPS
CONDITIONAL_PETSCCOMPLEX_METIS_MUMPS = $(TESTS_PETSCCOMPLEX_METIS_MUMPS)
endif MUMPS
endif PETSCCOMPLEX
endif METIS
endif MPI

TESTS = $(TESTS_MPI_METIS) \
	$(TESTS_MPI_METIS_PARMETIS) \
	$(TESTS_PETSC_METIS) \
	$(TESTS_PETSC_METIS_SCOTCH) \
	$(TESTS_PETSC_METIS_MUMPS) \
	$(TESTS_PETSC_METIS_SCOTCH_MUMPS) \
	$(TESTS_PETSC_METIS_PARMETIS_SCOTCH_MUMPS) \
	$(TESTS_PETSC_METIS_SLEPC) \
	$(TESTS_PETSCCOMPLEX_METIS_MUMPS)

LIST_CONDITIONAL = $(CONDITIONAL_MPI_METIS) \
	$(CONDITIONAL_MPI_METIS_PARMETIS) \
	$(CONDITIONAL_PETSC_METIS) \
	$(CONDITIONAL_PETSC_METIS_SCOTCH) \
	$(CONDITIONAL_PETSC_METIS_MUMPS) \
	$(CONDITIONAL_PETSC_METIS_SCOTCH_MUMPS) \
	$(CONDITIONAL_PETSC_METIS_PARMETIS_SCOTCH_MUMPS) \
	$(CONDITIONAL_PETSC_METIS_SLEPC) \
	$(CONDITIONAL_PETSCCOMPLEX_METIS_MUMPS)

EXTRA_DIST = *.edp

freefem++.pref: Makefile
	echo loadpath = \"../../plugin/mpi/\" > freefem++.pref
	echo loadpath += \"../../plugin/seq/\" >> freefem++.pref
	echo includepath = \"../../idp/\" >> freefem++.pref
