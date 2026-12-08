############################################################################
# This file is part of FreeFEM.                                            #
#                                                                          #
# FreeFEM is free software: you can redistribute it and/or modify          #
# it under the terms of the GNU Lesser General Public License as           #
# published by the Free Software Foundation, either version 3 of           #
# the License, or (at your option) any later version.                      #
#                                                                          #
# FreeFEM is distributed in the hope that it will be useful,               #
# but WITHOUT ANY WARRANTY; without even the implied warranty of           #
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the            #
# GNU Lesser General Public License for more details.                      #
#                                                                          #
# You should have received a copy of the GNU Lesser General Public License #
# along with FreeFEM. If not, see <http://www.gnu.org/licenses/>.          #
############################################################################
# SUMMARY : Makefile for FreeFEM
# LICENSE : LGPLv3
# ORG     : LJLL Universite Pierre et Marie Curie, Paris, FRANCE
# AUTHORS : ...
# E-MAIL  : ...

LOG_DRIVER = $(SHELL) $(top_srcdir)/bin/test-driver-ff
TESTS_ENVIRONMENT = TEST_FFPP=$(TEST_FFPP) TEST_FFPPMPI=$(TEST_FFPPMPI) FLAGS_FFPP=-nw LIST_CONDITIONAL="$(LIST_CONDITIONAL)"

all-local: all.edp freefem++.pref

# the examples of FreeVol (make check), the advection and shallow water ones in freevol_advection_primal/ and
# freevol_swtopo_primal/; the parallel examples
# (a line // NBPROC n) are run by ff-mpirun (TEST_FFPPMPI) on n processes, only with MPI and PETSc (and ParMmg for
# parmmg3d, parmmgs); the long ones are shortened by a line // PARAM -Tf ... or -nadapt ... (bin/test-driver-ff)
TESTS_DDM = freevol_advection_primal/freevol_advection2d_ddm_periodic_adaptddm.edp \
	freevol_euler_primal/freevol_euler2d_with_viscosity_adapt_ddm.edp \
	freevol_euler_primal/freevol_euler2d_without_viscosity_adapt_ddm.edp \
	freevol_igd_primal/freevol_igd2d_ddm_periodic_adaptddm.edp \
	freevol_swtopo_primal/freevol_swtopo2d_ddm_periodic_adaptddm.edp

TESTS_DDM_PARMMG = freevol_advection_primal/freevol_advection3d_ddm_periodic_adaptddm.edp \
	freevol_advection_primal/freevol_advectionS_ddm_periodic_adaptddm.edp \
	freevol_igd_primal/freevol_igd3d_ddm_periodic_adaptddm.edp \
	freevol_igd_primal/freevol_igdS_ddm_periodic_adaptddm.edp \
	freevol_swtopo_primal/freevol_swtopo3d_ddm_periodic_adaptddm.edp \
	freevol_swtopo_primal/freevol_swtopoS_ddm_periodic_adaptddm.edp

TESTS_SEQ = freevol_advection_primal/freevol_advection1d.edp \
	freevol_advection_primal/freevol_advection1d_periodic_adapt.edp \
	freevol_advection_primal/freevol_advection2d.edp \
	freevol_advection_primal/freevol_advection2d_periodic_adapt.edp \
	freevol_advection_primal/freevol_advection3d.edp \
	freevol_advection_primal/freevol_advection3d_periodic_adapt.edp \
	freevol_advection_primal/freevol_advectionS.edp \
	freevol_advection_primal/freevol_advectionS_periodic_adapt.edp \
	freevol_bbm1d.edp \
	freevol_bbm2d.edp \
	freevol_bbm2d_circle.edp \
	freevol_euler1d.edp \
	freevol_euler2d.edp \
	freevol_euler3d.edp \
	freevol_euler_primal/freevol_euler1d_with_viscosity_adapt.edp \
	freevol_euler_primal/freevol_euler1d_with_viscosity_exact_adapt.edp \
	freevol_euler_primal/freevol_euler1d_without_viscosity_adapt.edp \
	freevol_euler_primal/freevol_euler2d_with_viscosity_adapt.edp \
	freevol_euler_primal/freevol_euler2d_without_viscosity_adapt.edp \
	freevol_igd_primal/freevol_igd1d.edp \
	freevol_igd_primal/freevol_igd1d_periodic_adapt.edp \
	freevol_igd_primal/freevol_igd2d.edp \
	freevol_igd_primal/freevol_igd2d_periodic_adapt.edp \
	freevol_igd_primal/freevol_igd3d.edp \
	freevol_igd_primal/freevol_igd3d_periodic_adapt.edp \
	freevol_igd_primal/freevol_igdS.edp \
	freevol_igd_primal/freevol_igdS_periodic_adapt.edp \
	freevol_swtopo_primal/freevol_swtopo1d.edp \
	freevol_swtopo_primal/freevol_swtopo1d_periodic_adapt.edp \
	freevol_swtopo_primal/freevol_swtopo2d.edp \
	freevol_swtopo_primal/freevol_swtopo2d_periodic_adapt.edp \
	freevol_swtopo_primal/freevol_swtopo3d.edp \
	freevol_swtopo_primal/freevol_swtopo3d_periodic_adapt.edp \
	freevol_swtopo_primal/freevol_swtopoS.edp \
	freevol_swtopo_primal/freevol_swtopoS_periodic_adapt.edp

TESTS = $(TESTS_SEQ) $(TESTS_DDM) $(TESTS_DDM_PARMMG)

if MPI
if PETSC
CONDITIONAL_DDM = $(TESTS_DDM)
if PARMMG
CONDITIONAL_DDM_PARMMG = $(TESTS_DDM_PARMMG)
endif PARMMG
endif PETSC
endif MPI

LIST_CONDITIONAL = $(TESTS_SEQ) $(CONDITIONAL_DDM) $(CONDITIONAL_DDM_PARMMG)

EXTRA_DIST = *.edp freevol_advection_primal/*.edp freevol_igd_primal/*.edp freevol_igd_primal/*.idp \
	freevol_euler_primal/freevol_euler1d_with_viscosity_adapt.edp freevol_euler_primal/freevol_euler1d_with_viscosity_exact_adapt.edp \
	freevol_euler_primal/freevol_euler1d_without_viscosity_adapt.edp freevol_euler_primal/euler_cases_1D.idp \
	freevol_euler_primal/freevol_euler2d_with_viscosity_adapt.edp freevol_euler_primal/freevol_euler2d_with_viscosity_adapt_ddm.edp \
	freevol_euler_primal/freevol_euler2d_without_viscosity_adapt.edp \
	freevol_euler_primal/freevol_euler2d_without_viscosity_adapt_ddm.edp freevol_euler_primal/euler_cases_2D.idp \
	freevol_swtopo_primal/*.edp freevol_swtopo_primal/*.idp all.edp

all.edp: Makefile
	(echo "NoGraphicWindow=true;NoUseOfWait=true;int verbosityy=verbosity;int MEM1234=storageused();"; \
	for i in *`ls *.edp|grep -v -E '^(all|regtests|makeref|ref)\.edp$$'` ; do \
		echo ' cout << "--------- file : '$$i' --------------------------------------------------------" << endl;' ;\
		echo "verbosity=verbosityy;searchMethod=0;" ; \
		echo \{ include \"$$i\"\;\}\; ;\
		echo ' cout << " mem leak = " <<storageused() - MEM1234 << endl << "------------------------------------------------------------------------------ " << endl;' ;\
	done) > $@


freefem++.pref:Makefile
	echo includepath = \"../../idp/\" > freefem++.pref
	echo loadpath = \"../../plugin/seq/\" >> freefem++.pref
	echo loadpath += \"../../plugin/mpi/\" >> freefem++.pref

FORCE:
