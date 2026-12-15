// Last modified: 15 December 2026
// opencloth/real.h: the core's number type. Everything the core computes,
// stores and takes as a parameter is a Real:
//
//   double   the default. Collision (the narrow phase and continuous collision
//            detection) needs it: the cubic solved for the time of impact is
//            sensitive to rounding.
//   float    when OPENCLOTH_FLOAT is defined. The 0.1 demos build the core this
//            way, since they read its arrays as glm::vec3s and the GPU demos copy
//            them into float buffers; in this build the solvers give the 0.1
//            demos' results to the last bit (core/tests/test_solvers.cpp).
//
// CMake builds both: opencloth_core (double, or float with
// -DOPENCLOTH_DOUBLE=OFF) and opencloth_core_float.
#pragma once

namespace opencloth {

#ifdef OPENCLOTH_FLOAT
typedef float Real;
#else
typedef double Real;
#endif

}	// namespace opencloth
