// Last modified: 30 December 2026
// opencloth/fast_projection.h: inextensible cloth by fast projection, after
// R. Goldenthal, D. Harmon, R. Fattal, M. Bercovier and E. Grinspun,
// "Efficient Simulation of Inextensible Cloth", ACM Transactions on Graphics
// 26(3) (SIGGRAPH 2007). https://www.cs.columbia.edu/cg/ESIC/esic.html
//
// The yarns along the warp and the weft hardly stretch, so their edges (the
// cloth's structural edges, between grid neighbours) are not springs but
// constraints (eq. 1, 2 of the paper):
//
//   C(x_a, x_b) = |x_b - x_a|^2 / l - l = 0,   dC/dx_b = 2 (x_b - x_a) / l = -dC/dx_a
//
// Shear (both diagonals of each quad) and bending stay soft springs: a quad
// mesh with only its edges held keeps about one free direction per particle,
// where holding every edge of a triangle mesh would lock it (paper section 3).
//
// A step is a chain of velocity filters (paper section 4.4, Algorithm 1):
//
//   1. a step of the potential forces (gravity, the soft springs, air drag,
//      external forces, the mouse) to the candidate velocities v~ and the
//      unconstrained positions x_0 = x + h v~: implicit Euler (Baraff and
//      Witkin 1998, opencloth::ImplicitEuler, one linear solve) by default,
//      or explicit, v~ = v + h f / m (the paper does both: implicit for its
//      dancer, figure 7, explicit for the runway, figure 8). Explicit springs
//      need h below about 2 sqrt(m / k) and h |kd| / m below 2, so soft
//      springs or heavy particles
//   2. fast projection onto the constraints, from x_0: while some edge's
//      strain |len - l| / l is over 'tolerance', solve
//          (dC W dC^T) y = C(x_j),   W = M^-1, all at x_j          (eq. 7, y = h^2 dlambda)
//          x_j+1 = x_j - W dC^T y                                    (eq. 5)
//      each the shortest step (mass weighted) onto the constraints'
//      linearisation at x_j: Newton's method on C = 0 with the constraint
//      directions taken at the end of the step (implicit, which SHAKE's
//      directions from the start of the step are not). Where the full step
//      would raise |C|^2 (near dependent directions it can overshoot), it is
//      halved until |C|^2 falls (a backtracking line search; not in the paper)
//   3. v = (x_j - x) / h; then the caller's contacts, last (paper section 6)
//
// The m x m matrix dC W dC^T has an entry for every two edges that share a
// particle. The edges are numbered by their lower particle, so on a grid
// cloth it is banded (bandwidth about 2 (nx + 1)): each iteration assembles
// it and factors it with BandedCholesky, the sparse direct solve the paper
// does with PARDISO.
//
// 'tolerance' is the permissible strain: 0.001 (0.1 %) holds the cloth
// visibly inextensible, 0.1 (10 %) lets it sag like a mass-spring cloth. The
// iterations converge quadratically; when they do not within
// 'max_iterations' (the constraints' directions are dependent, case Q3 of
// the paper's appendix: a taut row pulled sideways), Step() starts the step
// again as two half steps, the paper's remedy, up to 'max_halvings' times.
//
// A step, all in one:
//
//   fp.Step(p, h, external, mouse, contacts);    // contacts: on fp.positions, before v is set
//
// or in pieces (without the halving):
//
//   fp.Predict(p, h, external, mouse);   // v~, and x_0 in fp.positions
//   fp.Project(p, h);                    // Algorithm 1 on fp.positions
//   ... contacts on fp.positions ...
//   fp.Finish(p, h);                     // v = (positions - x) / h, x = positions
#pragma once

#include "opencloth/banded_cholesky.h"
#include "opencloth/cloth.h"
#include "opencloth/mass_spring.h"
#include "opencloth/vec3.h"

#include <functional>
#include <vector>

namespace opencloth {

// an inextensible edge
struct FpConstraint {
	int a, b;
	Real rest;		// l (m)
};

class FastProjectionSolver {
public:
	Vec3 gravity = Vec3(Real(0.0), -Real(9.81), Real(0.0));
	Real damping = 0;			// air drag per kg (1/s, negative = drag), as ForceParams
	bool implicit = true;		// the soft springs: implicit Euler (true) or explicit
	Real tolerance = Real(0.001);	// permissible strain |len - l| / l
	// 0: the constraints hold each edge at its rest length l, to 'tolerance'.
	// Above 0, the permissible strain e as a length: each edge is held at
	// L = l (1 + e), C = |d|^2 / L - L, to max(min(tolerance, e / 10), 1e-4)
	// of l, so that a cloth allowed 10 % sits at 10 % (the paper's figure 1)
	// rather than springing back from 0 each step
	Real strain_limit = 0;
	int max_iterations = 10;	// projection steps per step
	int max_halvings = 3;		// a step that does not converge is taken again as two halves, this deep

	std::vector<FpConstraint> constraints;
	std::vector<Spring> springs;		// the soft springs, integrated explicitly
	Vec3Array positions;		// during a step

	// the constraints and springs: Clear(), then any of the Add...()
	void Clear();
	// the paper's cloth: a constraint on every structural (warp and weft)
	// edge, and the springs of MakeSprings(cloth, k) on the shear edges and
	// the bending triples (k's structural stiffness is not used)
	void AddCloth(const Cloth& cloth, const SpringStiffness& k);
	void AddConstraint(int a, int b, Real rest);
	// soft springs (ks and kd), integrated explicitly
	void AddSprings(const std::vector<Spring>& s);

	// One step of h: Predict(), Project(), and while the projection did not
	// converge (and max_halvings allows), the step again as two of h / 2;
	// then contacts(p, positions, h) if given, and Finish(). Returns how many
	// steps it took (1 when it converged at once).
	using ContactFilter = std::function<void(const ParticleData& p, Vec3Array& positions, Real h)>;
	int Step(ParticleData& p, Real h, const Vec3Array* external = nullptr, const MouseDrag& mouse = MouseDrag(),
	         const ContactFilter& contacts = ContactFilter());

	// v~ from f = gravity + drag + springs + external + the mouse
	// (ComputeForces): implicit Euler's (M - h D - h^2 K) v~ = M v + h f - h D v,
	// or v~ = v + h f / m; and positions = x + h v~ (pinned: x)
	void Predict(const ParticleData& p, Real h, const Vec3Array* external = nullptr, const MouseDrag& mouse = MouseDrag());
	// Algorithm 1 on 'positions'; true if every edge's strain is within the
	// tolerance. h only scales the constraint forces it records.
	bool Project(const ParticleData& p, Real h);
	// v = (positions - x) / h, x = positions (pinned particles: the caller's)
	void Finish(ParticleData& p, Real h);

	// the projection steps of the last Step() (all its parts) or Project(),
	// how many times the last Step() was halved, and whether the last
	// projection converged
	int Iterations() const { return iterations_; }
	int Halvings() const { return halvings_; }
	bool Converged() const { return converged_; }
	// the largest |len - l| / l of the constraints at x; at p, edges between
	// two pinned particles are left out (they are the caller's)
	Real MaxStrain(const Vec3Array& x) const;
	Real MaxStrain(const ParticleData& p) const;
	// the force (N, positive: tension) constraint c held its ends with in the
	// last projection: |dC^T lambda| with lambda = (sum y) / h^2
	Real ConstraintForce(std::size_t c) const { return c < force_.size() ? force_[c] : Real(0.0); }
	// the matrix's size and bandwidth (after the first projection)
	std::size_t MatrixSize() const { return row_.size(); }
	std::size_t MatrixBandwidth() const { return bandwidth_; }

private:
	// rows: the constraints in the order of their lower particle; pairs: two
	// rows sharing a particle (r > s), with the product of their signs at it
	struct Pair { int r, s, particle; Real sign; };
	std::vector<int> row_;			// row -> constraint
	std::vector<Pair> pairs_;
	std::size_t bandwidth_ = 0;
	std::size_t num_particles_ = 0;
	bool dirty_ = true;
	BandedCholesky matrix_;
	std::vector<Real> c_, y_, lambda_, force_;
	Real merit_ = 0;				// |C|^2 at the last Evaluate()
	Vec3Array dx_;					// a projection step
	std::vector<Vec3> grad_;		// dC/dx_b per row
	Vec3Array f_;
	ParticleData scratch_;			// the implicit step's
	ImplicitEuler implicit_;
	int iterations_ = 0, halvings_ = 0;
	bool converged_ = true;
	bool in_step_ = false;

	void Build(std::size_t num_particles);
	// C, the gradients and the largest strain at 'positions'
	Real Evaluate(const ParticleData& p);
	int StepPart(ParticleData& p, Real h, const Vec3Array* external, const MouseDrag& mouse, const ContactFilter& contacts,
	             int depth);
};

}	// namespace opencloth
