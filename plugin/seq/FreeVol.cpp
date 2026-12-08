// load "FreeVol": FreeVol (fvscheme, fluxupdate, resetfvscheme) is in the kernel of FreeFEM (src/fflib/FreeVol.cpp,
// FreeVol.hpp, FreeVolDualMesh.hpp): this plugin does nothing, it is kept so that the scripts with load "FreeVol"
// still work (as msh3); the models are the plugins FreeVol_<eq>, loaded by fvscheme (eq=...)
#include "ff++.hpp"

static void Load_Init( ) {
  if (verbosity && mpirank == 0) cout << " load: FreeVol is in the kernel of FreeFEM (load \"FreeVol\" no more needed)" << endl;
}

LOADFUNC(Load_Init)
