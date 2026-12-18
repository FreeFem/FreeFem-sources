.NOTPARALLEL:
LOG_DRIVER = $(SHELL) $(top_srcdir)/bin/test-driver-ff
TESTS_ENVIRONMENT = TEST_FFPP=$(TEST_FFPPMPI) FLAGS_FFPP="-np 4 -nw" LIST_CONDITIONAL="$(LIST_CONDITIONAL)"

all-local: freefem++.pref

TESTS_PETSC = test_rectangular.edp
TESTS_PETSC_MUMPS = test_stokes_block.edp

if MPI
if PETSC
CONDITIONAL_PETSC = $(TESTS_PETSC)
if MUMPS
CONDITIONAL_PETSC_MUMPS = $(TESTS_PETSC_MUMPS)
endif MUMPS
endif PETSC
endif MPI

TESTS = $(TESTS_PETSC) $(TESTS_PETSC_MUMPS)
LIST_CONDITIONAL = $(CONDITIONAL_PETSC) $(CONDITIONAL_PETSC_MUMPS)

EXTRA_DIST = *.edp

freefem++.pref: Makefile
	echo loadpath = \"../../plugin/mpi/\" > freefem++.pref
	echo loadpath += \"../../plugin/seq/\" >> freefem++.pref
	echo includepath = \"../../idp/\" >> freefem++.pref