// Last modified: 27 December 2026
// opencloth/ipc.h: incremental potential contact (#66), after Li, Ferguson,
// Schneider, Langlois, Zorin, Panozzo, Jiang and Kaufman, "Incremental
// Potential Contact: Intersection- and Inversion-free, Large-Deformation
// Dynamics" (SIGGRAPH 2020), and its codimensional form for cloth (C-IPC,
// Li, Kaufman and Jiang, SIGGRAPH 2021).
//
// A step of implicit Euler is the minimum of the incremental potential
//
//   E(x) = sum m/(2 h^2) |x - x^|^2 + sum springs 1/2 ks (|xa - xb| - L)^2
//          + kappa sum contacts b(d),    x^ = x + h v + h^2 g,
//
// where d is the distance between a vertex and a triangle, two edges, or a
// particle and an obstacle (the ground, a sphere), and the barrier
//
//   b(d) = -(d - dhat)^2 ln(d / dhat)   for d < dhat, 0 beyond,
//
// grows without bound as d goes to 0: no minimum has two pieces of cloth
// touching. Newton's method minimises it: the gradient, a positive
// semi-definite Hessian (each spring's projected to its positive part, each
// contact's as kappa b''(d) g g^T with g the distance's gradient) solved by
// preconditioned conjugate gradients, and a line search that never lets a
// pair reach d = 0: the step along the direction p is at most 0.9 d / (the
// largest motion of the pair's two sides along p), a bound that holds
// whatever the closest points do (each side moves its points by at most its
// vertices' largest motion), so every position the search tries is free of
// intersections if the start was. Then backtracking until the energy falls.
//
// Friction is IPC's lagged friction: each contact found at the step's start
// keeps its normal force lambda = kappa |b'(d)| and its normal for the step,
// and adds mu lambda f0(|u|), u its tangential motion over the step relative
// to the obstacle's surface (a spinning sphere's), f0 a smoothed |u| that
// is quadratic below epsilon_v h (static friction as a stiff spring) and
// |u| beyond (sliding, Coulomb's force mu lambda). Its Hessian is
// mu lambda (f1'(y) along u and f1(y) / y across it, in the tangent plane):
// positive semi-definite, and 0 along a sliding contact's motion (taking
// f1(y) / y there too made Newton take twice the iterations). A step or two more of Newton.
//
// The springs are the elasticity (the mass-spring methods' and XPBD's);
// self-contact; the ground, spheres, ellipsoids and a still triangle mesh
// as obstacles. Held and pinned
// particles (inv_mass 0) stay where they are put.
#pragma once

#include "opencloth/broad_phase.h"
#include "opencloth/cloth.h"
#include "opencloth/mass_spring.h"
#include "opencloth/mesh_collider.h"
#include "opencloth/vec3.h"

#include <memory>
#include <vector>

namespace opencloth {

struct IpcSphere {
	Vec3 centre;
	Real radius = 1;
	Vec3 omega;						// spinning about its centre (rad/s): its surface moves at omega x (x - centre)
	Real friction = 0;
};

// An ellipsoid: the sphere of 'radius' in sphere space, 'inverse' world ->
// sphere space (as opencloth::Ellipsoid). Its distance is the first-order
// one, (|q| - radius) / |grad|, q the point in sphere space: exact for a
// sphere, close near the surface of any ellipsoid, where the barrier acts.
struct IpcEllipsoid {
	Mat4 inverse;
	Real radius = 1;
	Real friction = 0;
};

struct IpcStats {
	int newton = 0;					// Newton iterations
	int cg = 0;						// conjugate-gradient iterations, summed
	std::size_t contacts = 0;		// active contacts (closer than dhat) at the end
	Real min_distance = 0;			// the smallest distance of an active contact (m); 0 without one
	Real min_step = 1;				// the smallest step the line search took (a fraction of Newton's)
	bool converged = false;
};

class IpcSolver {
public:
	Vec3 gravity = Vec3(0, -Real(9.81), 0);
	Real dhat = Real(0.01);			// the barrier acts closer than this (m), beyond the thickness
	// the cloth's thickness (C-IPC's offset, m): two pieces of the cloth are
	// kept at least this far apart, the barrier acting on their distance less
	// it, and rest about thickness + dhat / 2 apart; 0: they may come as
	// close as the barrier lets them. At most the gap between the cloth's
	// non-neighbouring triangles at rest less dhat (a vertex is about 0.7
	// of the spacing from the nearest triangle not its own). The obstacles
	// have their own offsets (a sphere's radius).
	Real thickness = 0;
	Real kappa = 0;					// the barrier's stiffness; 0: from the masses (ten times a particle's weight at dhat / 2)
	Real tolerance = Real(1e-3);	// Newton stops when no particle moves faster than this (m/s) more
	int max_newton = 30;
	int max_cg = 200;
	Real cg_tolerance = Real(1e-3);	// relative residual
	// friction (lagged, see above): between the cloth's layers, and the
	// ground's (the spheres have their own); epsilon_v: the speed below which
	// a contact sticks (m/s)
	Real self_friction = Real(0.3);
	Real ground_friction = 0;
	Real epsilon_v = Real(1e-3);
	// obstacles: the ground (y = ground; far below: none) and spheres
	Real ground = -Real(1e30);
	std::vector<IpcSphere> spheres;
	std::vector<IpcEllipsoid> ellipsoids;
	// a still triangle mesh (the funnel, a table): each particle's distance to
	// each of its triangles closer than dhat; SetMesh() builds a tree over it
	// (null: none) and keeps the pointer
	void SetMesh(const TriangleMesh* mesh, Real friction);

	// the cloth's triangles and edges for its contacts, the springs for its elasticity
	void Init(const Cloth& cloth, const std::vector<Spring>& springs);
	// one implicit Euler step of h: x and v updated; 'external': more forces (N), e.g. the wind
	IpcStats Step(ParticleData& p, Real h, const Vec3Array* external = nullptr);

	// the energy at x and its gradient (for the tests)
	Real Energy(const ParticleData& p, const Vec3Array& x, Real h);

	const std::vector<Spring>& springs() const { return springs_; }
	const CollisionMesh& mesh() const { return mesh_; }

private:
	struct Pair {					// a contact closer than dhat
		int count = 0;				// 1: a particle and an obstacle; 4: cloth and cloth
		int i[4] = { -1, -1, -1, -1 };
		Real w[4] = { 0, 0, 0, 0 };
		Vec3 n;						// d = n . sum w x
		Real d = 0;
		int obstacle = -2;			// -2 the cloth itself, -1 the ground, -3 the mesh, k sphere k, spheres + k ellipsoid k
	};
	struct Friction {				// a contact found at the step's start, for the step
		int count = 0;
		int i[4] = { -1, -1, -1, -1 };
		Real w[4] = { 0, 0, 0, 0 };
		Vec3 n;						// the tangent plane's normal
		Vec3 moved;					// how far the obstacle's surface moves under it over the step
		Real k = 0;					// mu lambda
	};
	std::vector<Friction> friction_;
	const TriangleMesh* obstacle_mesh_ = nullptr;
	Real mesh_friction_ = 0;
	Bvh mesh_tree_;
	Real ObstacleFriction(int obstacle) const;
	// a particle's distance to ellipsoid k (first order) and its direction
	bool EllipsoidDistance(std::size_t k, const Vec3& x, Real& d, Vec3& n) const;
	Real eps_ = 1;					// epsilon_v h
	// a friction contact's tangential motion u and f1(|u|) / |u|
	Vec3 Slide(const Friction& f, const Vec3Array& x, Real& scale) const;
	std::vector<Spring> springs_;
	CollisionMesh mesh_;
	std::unique_ptr<BroadPhase> broad_;
	std::vector<Box> boxes_;
	Candidates candidates_;
	std::vector<Pair> pairs_;
	Vec3Array start_, hat_, x_, trial_, grad_, dir_, r_, z_, q_, s_, diag_;
	Real kappa_ = 0, h2_ = 1;

	// the contacts closer than dhat at x
	// reuse: the cloth's candidate pairs MaxStep() found over the motion (they
	// cover every point of the line search)
	void FindPairs(const ParticleData& p, const Vec3Array& x, bool reuse = false);
	// the Hessian's parts at x, once a Newton iteration, for Multiply()
	void Prepare(const Vec3Array& x);
	std::vector<Vec3> spring_u_;
	std::vector<Real> spring_across_, pair_k_, friction_k_, friction_along_;
	std::vector<Vec3> friction_dir_;
	std::vector<Real> mass_h2_, speed_;		// Solve(): m / h^2 per particle; MaxStep(): each particle's motion
	Real EnergyAt(const ParticleData& p, const Vec3Array& x);		// with pairs_ found at x
	void Gradient(const ParticleData& p, const Vec3Array& x, Vec3Array& g);
	void Multiply(const ParticleData& p, const Vec3Array& x, const Vec3Array& v, Vec3Array& out);
	void Diagonal(const ParticleData& p, const Vec3Array& x, Vec3Array& d);
	int Solve(const ParticleData& p, const Vec3Array& x, const Vec3Array& g, Vec3Array& dir);
	Real MaxStep(const ParticleData& p, const Vec3Array& x, const Vec3Array& dir);
};

}	// namespace opencloth
