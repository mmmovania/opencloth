// Last modified: 17 December 2026
// opencloth/real.h: the core's number type. Everything the core computes,
// stores and takes as a parameter is a Real:
//
//   double   the default. Collision (the narrow phase and continuous collision
//            detection) needs it: the cubic solved for the time of impact is
//            sensitive to rounding.
//   float    when OPENCLOTH_FLOAT is defined. The 0.1 demos (in the v0.4 tag)
//            built the core this way; in this build the solvers give the 0.1
//            demos' results to the last bit (core/tests/test_solvers.cpp).
//
// CMake builds both: opencloth_core (double, or float with
// -DOPENCLOTH_DOUBLE=OFF) and opencloth_core_float, with which every test runs
// a second time.
#pragma once

namespace opencloth {

#ifdef OPENCLOTH_FLOAT
typedef float Real;
#else
typedef double Real;
#endif

}	// namespace opencloth
