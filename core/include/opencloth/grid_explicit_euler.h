// Last modified: 24 December 2026
// opencloth/grid_explicit_euler.h: the mass-spring cloth with explicit
// (forward) Euler, semi-implicit (symplectic) Euler, midpoint (RK2) or
// Runge-Kutta (RK4) as fragment shaders compute it: every particle sums the forces of its own springs (the point-centric
// layout of Georgii and Westermann, "Mass-Spring Systems on the GPU",
// Simulation Modelling Practice and Theory, 2005) and moves on its own, since a
// fragment can only write its own texel. This is the CPU version of the demos
// demos/explicit_glsl (OpenCloth_ExplicitEuler_GLSL(GPGPU),
// OpenCloth_SemiImplicit_GLSL(GPGPU), OpenCloth_Midpoint_GLSL(GPGPU) and
// OpenCloth_RK4_GLSL(GPGPU)) and of the apps' GPU Explicit Euler, GPU
// Semi-implicit Euler, GPU Midpoint and GPU Runge-Kutta
// (demos/common/gpu_explicit.h, web/app/gpu_method.js), operation for
// operation, to check the GPU against; web/app/core.js has it in
// JavaScript. The CPU methods are app/methods/explicit_euler_method.cpp
// (opencloth::ComputeForces, IntegrateExplicitEuler,
// IntegrateSemiImplicitEuler, IntegrateMidpoint, IntegrateRK4, LimitStrain).
//
// The cloth is a grid of side x side particles (MakeGrid). A step of h
// seconds:
//   1. the forces, as opencloth::ComputeForces: f = m (g + damping v) + the 12
//      springs to the structural, shear and bending neighbours on the grid
//      (ks (N/m), kd (N s/m, negative = damping)) + the mouse spring; then
//      v' = v + h f / m, and x' = x + h v (explicit) or x + h v'
//      (semi-implicit). Midpoint and RK4 evaluate the forces 2 and 4 times,
//      at the states opencloth::IntegrateMidpoint and IntegrateRK4 take (the
//      GPU: one pass a stage, shaders/explicit_euler/stage.frag). A pinned
//      particle stops, or follows the mouse.
//   2. the colliders (pushed out, the velocity loses its part into the
//      surface and 'friction' of the rest), then 'strain_passes' Jacobi passes
//      of strain limiting (Provot 1995), the velocity changed by the
//      correction / h as opencloth::LimitStrain changes it; both as
//      opencloth::GridImplicitEuler ends its step (GridEndStep below).
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/interaction.h"
#include "opencloth/mass_spring.h"
#include "opencloth/vec3.h"

#include <functional>
#include <vector>

namespace opencloth {

typedef std::function<void(Real* x, Real* y, Real* z, std::size_t n)> GridCollide;

// The end of a substep of the grid methods with velocities (GridImplicitEuler,
// GridExplicitEuler; the GPU's implicit_euler/integrate.frag's obstacles and
// strain_limit.frag): p holds the moved positions and 'vel' the velocities.
// The colliders push p out and each pushed velocity loses its part into the
// surface and 'friction' of the rest (ContactVelocity); then, if
// strain_limit, 'passes' Jacobi passes of strain limiting on the side x side
// grid (structural and shear springs longer than max_stretch times 'rest':
// each free particle moves by the mean of half the excess of each, all of it
// towards a pinned neighbour, and its velocity by that / h). 'a' and 'b' are
// scratch, p.size() long.
void GridEndStep(ParticleData& p, int side, const Real rest[3], Real h, const GridCollide& collide, Real friction,
                 bool strain_limit, Real max_stretch, int passes, std::vector<Vec3>& vel, std::vector<Vec3>& a,
                 std::vector<Vec3>& b);

class GridExplicitEuler {
public:
	// OpenCloth_ExplicitEuler's springs and air drag (OpenCloth_SemiImplicit's kd: -0.25)
	SpringStiffness stiffness;			// 500/-1, 500/-1, 600/-1
	ForceParams forces = { Vec3(0, -Real(9.81), 0), -Real(1.25) };
	MouseSpring mouse;
	enum Integrator {
		kExplicitEuler,		// x' = x + h v, v' = v + h f / m
		kSemiImplicitEuler,	// v' = v + h f / m, x' = x + h v'
		kMidpoint,			// RK2: 2 force evaluations a step
		kRK4				// classic Runge-Kutta: 4
	};
	Integrator integrator = kExplicitEuler;
	bool strain_limit = true;
	Real max_stretch = Real(1.1);
	int strain_passes = 1;				// Jacobi passes of strain limiting
	Real friction = Real(0.2);			// at a contact: the part of the sliding velocity lost

	// a cloth of (quads + 1)^2 particles at rest, spacing metres apart
	void Init(const ParticleData& p, int quads, Real spacing);
	// one step of h seconds (velocities in p.vx, p.vy, p.vz); drag: the dragged
	// particle (-1: none) and the mouse
	void Step(ParticleData& p, Real h, int drag, const Vec3& target, const GridCollide& collide);

	int side() const { return side_; }
	const Real* rest() const { return rest_; }		// structural, shear, bending
	Real ks(int kind) const { return kind == 0 ? stiffness.ks_struct : kind == 1 ? stiffness.ks_shear : stiffness.ks_bend; }
	Real kd(int kind) const { return kind == 0 ? stiffness.kd_struct : kind == 1 ? stiffness.kd_shear : stiffness.kd_bend; }
	// the force on free particle i at the positions and velocities of p
	// (mass_spring/forces.glsl); drag as Step's
	Vec3 Force(const ParticleData& p, std::size_t i, int drag, const Vec3& target) const;

private:
	int side_ = 0;
	Real rest_[3] = { 0, 0, 0 };
	std::vector<Vec3> next_, vel_, a_, b_;
	Vec3Array f_;		// midpoint, RK4: the forces
};

}	// namespace opencloth
