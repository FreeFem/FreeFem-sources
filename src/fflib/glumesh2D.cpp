// The gluing (Tha + Thb, gluemesh) and change( ) of the old 2D mesh were in this file: they are deleted.  The same
// tools on the 2D mesh are in lgmesh2tools.cpp.
// Nothing is registered here any more: this file can be deleted, with the call of init_glumesh2D( ) in lgmesh.cpp
// (init_lgmesh) and its entries in src/fflib/Makefile.am, src/bin-win32/Makefile.am and the CMake lists.

#include <iostream>
using namespace std;
extern long verbosity;

#ifndef DYNAMICS_LIBS
void init_glumesh2D( ) {
  if (verbosity > 2) cout << " glumesh2D ";    // (the message of the initialization, kept)
}
#endif
