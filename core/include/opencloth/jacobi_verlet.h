// Last modified: 16 December 2026
// opencloth/jacobi_verlet.h: Jakobsen's position-based Verlet ("Advanced
// Character Physics", GDC 2001) as fragment shaders compute it, after Simon
// Green, "Stupid OpenGL Shader Tricks", NVIDIA, GDC 2003: every particle is
// updated on its own from the positions of the last pass (Jacobi), since a
// fragment can only write its own texel. This is the CPU version of the
// demos/pbd_glsl demo and of the apps' GPU PBD method (web/app/core.js has the
// same in JavaScript), operation for operation, to check the GPU against.
//
// The cloth is a grid of side x side particles (MakeGrid), particle j * side + i
// at column i, row j. A step of h seconds:
//   1. integrate: x' = x + damping (x - x_prev) + g h^2 for a free particle;
//      a pinned particle stays, or follows the mouse when it is dragged
//   2. constraints, 'iterations' times: each free particle moves by the mean
//      of its constraints' corrections, times the relaxation w. A neighbour on
//      the grid (structural, shear and bending, each with its stiffness k) at
//      distance l, rest length r, gives k (l - r)/l (x_j - x_i), halved unless
//      the neighbour is pinned; the mouse gives k_mouse (target - x). Then the
//      colliders push it out.
// There are no forces or masses; the velocity is (x - x_prev) / h.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/vec3.h"

#include <functional>
#include <vector>

namespace opencloth {

// neighbours on the grid: di, dj, kind (0 structural, 1 shear, 2 bending)
extern const int kGridNeighbours[12][3];

class JacobiVerlet {
public:
	Real damping = Real(0.99);			// velocity kept per step (the paper's 0.99)
	Vec3 gravity = Vec3(0, Real(-9.81), 0);
	int iterations = 20;
	Real relaxation = Real(1.5);		// w: scales the mean correction (1 to 2)
	Real stiffness[3] = { 1, 1, Real(0.5) };	// structural, shear, bending (0 to 1)
	bool enabled[3] = { true, true, true };
	Real mouse_stiffness = Real(0.5);

	// a cloth of (quads + 1)^2 particles at rest, spacing metres apart
	void Init(const ParticleData& p, int quads, Real spacing);
	// pushes positions out of the colliders (all n of them)
	typedef std::function<void(Real* x, Real* y, Real* z, std::size_t n)> Collide;
	// one step of h seconds; drag: the dragged particle (-1: none) and the mouse
	void Step(ParticleData& p, Real h, int drag, const Vec3& target, const Collide& collide);

	int side() const { return side_; }
	const Real* rest() const { return rest_; }		// structural, shear, bending

private:
	int side_ = 0;
	Real rest_[3] = { 0, 0, 0 };
	std::vector<Real> px_, py_, pz_, nx_, ny_, nz_;		// previous and next positions
};

}	// namespace opencloth
