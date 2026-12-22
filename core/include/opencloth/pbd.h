// Last modified: 22 December 2026
// opencloth/pbd.h: position based dynamics (Mueller et al. 2007) as in the
// PositionBasedDynamics demo: distance constraints along the cloth's edges,
// triangle bending constraints (Kelager et al. 2010) on the bending triples,
// global and centre-of-mass velocity damping, the mouse as a zero-length
// constraint and the ground.
//
// One step of the 0.1 demo is
//
//   solver.Predict(p, dt);                    // damped velocities, predicted positions
//   solver.Project(p, mouse, ground);         // the constraints, 'iterations' times
//   CollideEllipsoid(..., solver.predicted)   // velocity set to 0 on a hit
//   solver.Finish(p, dt);                     // v = (predicted - x) / dt, x = predicted
//
// Every operation is done in the same order as the demo's GLM code, so the
// results are the same to the last bit.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/colliders.h"
#include "opencloth/vec3.h"

#include <functional>
#include <vector>

namespace opencloth {

struct DistanceConstraint {
	int a, b;
	Real rest;			// rest length (m)
	Real k_prime;		// stiffness per iteration (IterationStiffness)
};

// keeps the middle particle c at its rest distance from the centre of the
// triangle (a, b, c)
struct BendingConstraint {
	int a, b, c;
	Real rest;			// rest distance of c from the centre
	Real w;			// inv_mass[a] + inv_mass[b] + 2 inv_mass[c]
	Real k_prime;
};

// The mouse: a zero-length constraint pulling particle 'index' to 'target'
// (index -1: none), with stiffness k_prime per iteration.
struct PbdMouse {
	int index = -1;
	Vec3 target;
	Real k_prime = Real(0.0);
};

// a stiffness k (0..1) for one whole step turned into the stiffness per
// solver iteration that closes the same fraction after 'iterations' passes:
// 1 - (1 - k)^(1/iterations)
Real IterationStiffness(Real k, int iterations);

class PbdSolver {
public:
	Vec3 gravity = Vec3(Real(0.0), -Real(9.81), Real(0.0));
	// the damping is per damping_step (the demo's step, 1/60 s), so that
	// substeps damp as much over a frame as one step (per step, ten substeps
	// damped ten times as much: a cloth on a spinning sphere stopped going
	// round with it)
	Real velocity_damping = Real(0.98);	// every velocity is scaled by this each damping_step
	Real k_damp = Real(0.00125);		// centre-of-mass damping (0..1) each damping_step: pull towards the rigid motion
	Real damping_step = Real(1.0) / Real(60.0);
	int iterations = 10;
	// called after each iteration, with the predicted positions as they are:
	// a collision pass's predictive contacts (CollisionPass::Constrain, #34)
	std::function<void()> after_iteration;

	Real epsilon = Real(0.0000001);

	std::vector<DistanceConstraint> distance;
	std::vector<BendingConstraint> bending;
	Vec3Array predicted;			// positions during a step (the demo's tmp_X)

	// distance constraints on every edge with stiffness k_stretch, bending
	// constraints on every bending triple with k_bend (both 0..1). Set
	// 'iterations' first.
	void Init(const Cloth& cloth, Real k_stretch, Real k_bend);

	// gravity, damping and the predicted positions (fixed particles stay put);
	// external: more forces (N) on the particles, e.g. the wind (wind.h)
	void Predict(ParticleData& p, Real dt, const Vec3Array* external = nullptr);
	// distance, bending, mouse and ground, 'iterations' times
	void Project(const ParticleData& p, const PbdMouse& mouse, const Ground& ground);
	// v = (predicted - x) / dt, x = predicted
	void Finish(ParticleData& p, Real dt);

	// one constraint, on the predicted positions
	void ProjectDistance(const ParticleData& p, const DistanceConstraint& c);
	void ProjectBending(const ParticleData& p, const BendingConstraint& c);

private:
	Vec3Array r_;	// x - centre of mass
};

}	// namespace opencloth
