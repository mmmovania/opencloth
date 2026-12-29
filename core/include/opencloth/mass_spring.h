// Last modified: 29 December 2026
// opencloth/mass_spring.h: the mass-spring cloth of the explicit Euler,
// semi-implicit Euler, Verlet and implicit Euler demos. Springs along the cloth's
// edges and bending triples, forces from gravity, air drag, the springs and the
// mouse, four integrators and Provot's strain limiting.
//
// A step of the 0.1 demos, put together from these pieces:
//
//   explicit Euler (48 substeps)       ComputeForces, IntegrateExplicitEuler,
//                                      CollideGround, CollideEllipsoid (v = 0),
//                                      LimitStrain
//   semi-implicit Euler (24 substeps)  ComputeForces, IntegrateSemiImplicitEuler,
//                                      CollideGround, CollideEllipsoid (v = 0),
//                                      LimitStrain
//   Verlet (24 substeps)               VerletVelocities, ComputeForces,
//                                      IntegrateVerlet, CollideGround,
//                                      CollideEllipsoid (x_last = x),
//                                      LimitStrainPositions
//   implicit Euler (one step a frame)  ComputeForces, ImplicitEuler::Step,
//                                      CollideGround, CollideEllipsoid (v = 0),
//                                      LimitStrain
//
// Every operation is done in the same order as the demos' GLM code, so the
// results are the same to the last bit.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/interaction.h"
#include "opencloth/ogc.h"		// the self-contacts in ImplicitEuler (#96)
#include "opencloth/vec3.h"

#include <functional>
#include <vector>

namespace opencloth {

struct Spring {
	int a, b;		// particles
	Real rest;		// rest length (m)
	Real ks;		// stiffness (N/m)
	Real kd;		// damping along the spring (N s/m, negative = damping)
};

struct SpringStiffness {
	Real ks_struct = Real(500.0), kd_struct = -Real(1.0);
	Real ks_shear = Real(500.0), kd_shear = -Real(1.0);
	Real ks_bend = Real(600.0), kd_bend = -Real(1.0);
};

// The demos' springs: one per edge (structural or shear), then one between
// the two ends of every bending triple.
std::vector<Spring> MakeSprings(const Cloth& cloth, const SpringStiffness& k);

struct ForceParams {
	Vec3 gravity = Vec3(Real(0.0), -Real(9.81), Real(0.0));	// acceleration (m/s^2), on particles that can move
	Real damping = Real(0.0);						// air drag per kg (1/s, negative = drag), 0 = none
	const Vec3Array* external = nullptr;			// more forces (N) on the particles that can move, e.g. the wind (wind.h)
};

// the mouse spring on one particle (index -1: none)
struct MouseDrag {
	int index = -1;
	Vec3 target;
	MouseSpring spring;
};

// f = gravity + air drag + springs + mouse, with the velocities v (for Verlet,
// from VerletVelocities). Fixed particles (inverse mass 0) get no gravity and
// no spring forces.
void ComputeForces(const ParticleData& p, const Vec3Array& v, const std::vector<Spring>& springs,
                   const ForceParams& params, const MouseDrag& mouse, Vec3Array& f);
// the same with the particles' own velocities
void ComputeForces(const ParticleData& p, const std::vector<Spring>& springs,
                   const ForceParams& params, const MouseDrag& mouse, Vec3Array& f);

// the mouse spring's Jacobians at x: kx = df/dx, kv = df/dv (for implicit
// solvers; the force itself is MouseSpring::Force)
void MouseJacobians(const MouseDrag& mouse, const Vec3& x, Mat3& kx, Mat3& kv);

// ---------------------------------------------------------------- explicit
// x += dt v_old, v += dt f/m
void IntegrateExplicitEuler(ParticleData& p, const Vec3Array& f, Real dt);
// Semi-implicit (symplectic) Euler: v += dt f/m first, then x += dt v_new.
// The new velocity moves the particle, so v_new = (x_new - x) / dt: the same
// steps as position Verlet with v = (x - x_last) / dt, only in another form
// (the 0.1 demos of the two differ by rounding only). It keeps an undamped
// oscillation on a closed curve where explicit Euler spirals out; its stable
// step is SemiImplicitStableStep.
void IntegrateSemiImplicitEuler(ParticleData& p, const Vec3Array& f, Real dt);
// midpoint (RK2) and classic Runge-Kutta: compute_forces() must fill f for the
// particles' current positions and velocities. f holds the forces of the
// current state on entry.
void IntegrateMidpoint(ParticleData& p, Vec3Array& f, Real dt, const std::function<void()>& compute_forces);
void IntegrateRK4(ParticleData& p, Vec3Array& f, Real dt, const std::function<void()>& compute_forces);

// ---------------------------------------------------------------- Verlet
// Position Verlet: x_new = x + (x - x_last) + dt^2/m f, x_last = x
void IntegrateVerlet(ParticleData& p, Vec3Array& x_last, const Vec3Array& f, Real dt);
// v = (x - x_last) / dt
void VerletVelocities(const ParticleData& p, const Vec3Array& x_last, Real dt, Vec3Array& v);

// ---------------------------------------------------------------- implicit
// Backward Euler, linearised once per step and solved for the new velocities
// with conjugate gradients, matrix-free:
//   (M - h D - h^2 K) v_new = M v + h f - h D v
// K = df/dx and D = df/dv of the springs and the mouse spring. Fixed particles
// keep v = 0. f must hold the forces of the current state (ComputeForces).
// With self_contacts (#96, OGC's contact model) the cloth's contacts with
// itself are in the solve too (opencloth/ogc.h's implicit terms: their push
// in b, their blocks in A).
class ImplicitEuler {
public:
	Real tolerance = Real(0.001);	// stops when |r| < tolerance |b|
	int max_iterations = 50;
	const OgcContactEnergy* self_contacts = nullptr;

	void Step(ParticleData& p, const std::vector<Spring>& springs, const Vec3Array& f,
	          const MouseDrag& mouse, Real h);

	// The force derivatives of the last Step(), one 3x3 block per spring s
	// between particles a and b:
	//   SpringDfdx()[s] = df_a/dx_a = df_b/dx_b = -df_a/dx_b   (N/m)
	//   SpringDfdv()[s] = df_a/dv_a = df_b/dv_b = -df_a/dv_b   (N s/m)
	// The full 3n x 3n matrices follow: an off-diagonal block is minus its
	// spring's block, a diagonal block the sum of the blocks of the particle's
	// springs (the mouse spring adds to its particle's diagonal block too).
	// For a compressed spring df/dx keeps only its part along the spring, as
	// the solver uses it. Empty before the first step.
	const std::vector<Mat3>& SpringDfdx() const { return kx_; }
	const std::vector<Mat3>& SpringDfdv() const { return kv_; }

private:
	std::vector<Mat3> kx_, kv_, diag_;
	std::vector<Mat3> off_;		// per spring h kv + h^2 kx: A's blocks (a,b) and (b,a) (minus it on the diagonal)
	std::vector<Vec3> b_, r_, d_, q_, x_;
	std::vector<OgcImplicitTerm> terms_;		// the self-contacts' terms of this step
	Real h_ = 0;
	// y = A x, from diag_ and off_ of this step
	void MultiplyA(const ParticleData& p, const std::vector<Spring>& springs,
	               const std::vector<Vec3>& x, std::vector<Vec3>& y) const;
};

// ---------------------------------------------------------------- stable explicit steps
// The springs' largest rates per unit mass at the current positions, by power
// iteration: 'damping' is the largest eigenvalue of M^-1 D, D having |kd| n n^T
// per spring (1/s); 'stiffness' that of M^-1 K for ks n n^T (1/s^2, omega^2).
// Both grow as the particles get lighter: with more quads (as quads^2 for the
// same cloth) or a lighter fabric.
struct SpringRates {
	Real damping = 0;
	Real stiffness = 0;
};
SpringRates MaxSpringRates(const ParticleData& p, const std::vector<Spring>& springs, int iterations = 100);
// An upper bound on those rates however the cloth folds (Gershgorin's circle
// theorem on M^-1/2 C M^-1/2, C the damping or the stiffness, with each
// spring's 3 x 3 blocks |c| d d^T of norm |c| whatever its direction d): the
// largest over the particles i of the sum over i's springs to j of
// |c| (1 / m_i + 1 / sqrt(m_i m_j)). MaxSpringRates and the follower below
// estimate the top mode where the cloth is now; a corner folding between two
// estimates lines its springs up and its rate rises above the estimate (in
// the funnel scene by 12 %, while the 5 % margin was all explicit Euler and
// midpoint had: their region ends at h lambda = -2 on the real axis, and a
// corner's speed grew 14 % a substep to 850 m/s). They take their substeps
// from this bound instead, about 1.7 times as many as the flat cloth's
// estimate. Pinned particles (inverse mass 0) add nothing.
SpringRates SpringRateBound(const ParticleData& p, const std::vector<Spring>& springs);

// The springs' largest rates followed as the cloth moves. The rates depend on
// the springs' directions: when the cloth folds (a corner flat on the floor
// under its neighbours, a pile in a funnel), several springs of a particle
// line up and their rates add along one direction, above what MaxSpringRates
// gave for the cloth at the start, and a step that was stable is not any
// more. Start() is MaxSpringRates; then Tick() once a step says when to
// Update(): every 'every' steps the rates are estimated again at the current
// positions, by 'iterations' power iterations started from the last top
// modes (with some of MaxSpringRates' fixed start, so that a mode growing
// elsewhere, another corner folding, is found too). The methods with auto
// substeps from the stable step follow them (the CPU's explicit Euler,
// midpoint, RK4, semi-implicit Euler and Verlet; the GPU's, from positions
// read back when it is time).
class SpringRateFollower {
public:
	int every = 4;			// steps between estimates
	int iterations = 10;	// power iterations an estimate

	const SpringRates& Start(const ParticleData& p, const std::vector<Spring>& springs);
	bool Tick() { return ++steps_ % every == 0; }
	const SpringRates& Update(const ParticleData& p, const std::vector<Spring>& springs);
	const SpringRates& rates() const { return rates_; }

private:
	SpringRates rates_;
	std::vector<Vec3> mode_[2];		// the top modes of the damping and the stiffness
	int steps_ = 0;
};

// The stiffest mode, the roots of lambda^2 + d lambda + w^2 = 0 for d and w^2
// of MaxSpringRates (real when overdamped, else a complex pair), and the
// largest step explicit Euler is stable at for it: h |1 + h lambda| <= 1, that
// is h <= 2 / |lambda| when overdamped, h <= d / w^2 when not.
void StiffestMode(const SpringRates& r, Real& re0, Real& im0, Real& re1, Real& im1);
Real ExplicitStableStep(const SpringRates& r);
// The largest step semi-implicit Euler is stable at for the mode of
// MaxSpringRates, x'' = -d x' - w^2 x: one step is the 2 x 2 matrix
// [[1 - h^2 w^2, h (1 - h d)], [-h w^2, 1 - h d]] on (x, v), whose
// eigenvalues stay in the unit disk while h^2 w^2 + 2 h d <= 4, so
// h = (sqrt(d^2 + 4 w^2) - d) / w^2 (2 / d with no stiffness). Undamped,
// h w <= 2, where explicit Euler needs damping. The same as VerletStableStep.
// In the plane of h lambda, a complex pair a +- ib of the mode is stable
// inside the circle (a - 2)^2 + b^2 = 8.
Real SemiImplicitStableStep(const SpringRates& r);

// ---------------------------------------------------------------- strain limit
// Provot's strain limiting: a spring longer than max_stretch times its rest
// length has its ends moved back together (only the free end when the other is
// fixed), and their velocities changed by the same amount per unit time dt.
void LimitStrain(ParticleData& p, const std::vector<Spring>& springs, Real dt, Real max_stretch = Real(1.1));
// the same for Verlet: positions only (the velocity is in x - x_last)
void LimitStrainPositions(ParticleData& p, const std::vector<Spring>& springs, Real max_stretch = Real(1.1));

}	// namespace opencloth
