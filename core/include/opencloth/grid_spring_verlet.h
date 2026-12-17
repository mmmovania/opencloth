// Last modified: 17 December 2026
// opencloth/grid_spring_verlet.h: mass-spring cloth with position Verlet as
// fragment shaders compute it, after the 0.1 demo OpenCloth_Verlet_GLSL(GPGPU)
// (in the v0.4 tag): every particle sums the forces of the springs to its grid
// neighbours from the positions of the last step and moves on its own, since a
// fragment can only write its own texel. This is the CPU version of the demo
// demos/spring_verlet_glsl and of the apps' GPU Mass Spring Verlet methods
// (demos/common/gpu_cloth.h, web/app/gpu_method.js), operation for operation,
// to check the GPU against; web/app/core.js has it in JavaScript.
//
// The cloth is a grid of side x side particles (MakeGrid), particle j * side + i
// at column i, row j, with the masses of ParticleData. A step of h seconds:
//   1. forces and Verlet: the velocity is v = (x - x_prev) / h; a free particle
//      gets f = m (g + damping v) + its 12 springs (structural, shear and
//      bending neighbours on the grid; ks (N/m), kd (N s/m, negative =
//      damping), as opencloth::ComputeForces) + the mouse spring, and moves to
//      x' = 2 x - x_prev + f / m h^2. A pinned particle stays, or follows the
//      mouse when it is dragged.
//   2. strain limiting (Provot, one Jacobi pass): each free particle moves
//      towards its structural and shear neighbours that are longer than
//      max_stretch times their rest length, by half the excess (all of it if
//      the neighbour is pinned), averaged over those springs; x_prev moves
//      with it, so its velocity stays. Then the colliders push it out and the
//      velocity loses its part into the surface and 'friction' of the rest
//      (opencloth::ContactVelocity).
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/interaction.h"
#include "opencloth/mass_spring.h"
#include "opencloth/vec3.h"

#include <functional>
#include <vector>

namespace opencloth {

class GridSpringVerlet {
public:
	SpringStiffness stiffness = { Real(500), -Real(0.25), Real(500), -Real(0.25), Real(600), -Real(0.25) };
	ForceParams forces = { Vec3(0, -Real(9.81), 0), -Real(1.25) };
	MouseSpring mouse;
	bool strain_limit = true;
	Real max_stretch = Real(1.1);
	Real friction = Real(0.2);			// at a contact: the part of the sliding velocity lost

	// a cloth of (quads + 1)^2 particles at rest, spacing metres apart
	void Init(const ParticleData& p, int quads, Real spacing);
	// pushes positions out of the colliders (all n of them)
	typedef std::function<void(Real* x, Real* y, Real* z, std::size_t n)> Collide;
	// one step of h seconds; drag: the dragged particle (-1: none) and the mouse
	void Step(ParticleData& p, Real h, int drag, const Vec3& target, const Collide& collide);

	int side() const { return side_; }
	const Real* rest() const { return rest_; }		// structural, shear, bending
	// ks and kd of a kind of spring (0 structural, 1 shear, 2 bending)
	Real ks(int kind) const { return kind == 0 ? stiffness.ks_struct : kind == 1 ? stiffness.ks_shear : stiffness.ks_bend; }
	Real kd(int kind) const { return kind == 0 ? stiffness.kd_struct : kind == 1 ? stiffness.kd_shear : stiffness.kd_bend; }

private:
	int side_ = 0;
	Real rest_[3] = { 0, 0, 0 };
	std::vector<Real> px_, py_, pz_, nx_, ny_, nz_, qx_, qy_, qz_;	// previous, next, next previous
};

// The largest step position Verlet with the velocity (x - x_prev) / h is
// stable at, for the rates of opencloth::MaxSpringRates: a mode x'' = -d x' -
// w^2 x steps as z^2 - (2 - h^2 w^2 - h d) z + (1 - h d) = 0, inside the unit
// circle while h^2 w^2 + 2 h d <= 4, so h = (sqrt(d^2 + 4 w^2) - d) / w^2
// (the stiffest and the most damped mode taken together: a bound from below).
Real VerletStableStep(const SpringRates& r);

}	// namespace opencloth
