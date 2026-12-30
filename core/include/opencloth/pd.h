// Last modified: 30 December 2026
// opencloth/pd.h: projective dynamics (#33), after T. Liu, A. W. Bargteil,
// J. F. O'Brien and L. Kavan, "Fast Simulation of Mass-Spring Systems", ACM
// Transactions on Graphics 32(6) (SIGGRAPH Asia 2013), and S. Bouaziz,
// S. Martin, T. Liu, L. Kavan and M. Pauly, "Projective Dynamics: Fusing
// Constraint Projections for Fast Simulation", ACM Transactions on Graphics
// 33(4) (SIGGRAPH 2014).
//
// Implicit Euler's step is the minimum of
//
//   G(x) = sum_i m_i / (2 h^2) |x_i - y_i|^2 + E(x),   y = x_t + h v_t + h^2 a_ext
//
// Projective dynamics writes every energy as a weighted distance to a set
// (a constraint), E_c = w_c / 2 |A_c x - p_c|^2 with p_c the projection of
// A_c x onto the set, and minimises over x and the projections p in turn:
//
//   local step    each p_c = the projection of A_c x (independently, cheap)
//   global step   (M / h^2 + sum_c w_c A_c^T A_c) x = M / h^2 y + sum_c w_c A_c^T p_c
//                 (solved for x - y: (M / h^2 + L) (x - y) = sum_c w_c A_c^T (p_c - A_c y))
//
// Neither step raises G, so the iterations go downhill to implicit Euler's
// step. The global matrix depends on the masses, h and the constraints only,
// never on x: it is factored once (BandedCholesky, the same for x, y and z),
// and each iteration is one projection per constraint and three solves.
//
// The constraints:
//   springs     A x = x_a - x_b, the set: vectors of the rest length, weight
//               ks: the energy at the projection is ks/2 (|x_a - x_b| - rest)^2,
//               the mass-spring methods' spring (Liu et al. 2013)
//   elements    A x = F (a triangle's 3 x 2 or a tetrahedron's 3 x 3
//               deformation gradient), the set: rotations (the polar
//               decomposition's R, opencloth::PolarRotation), weight 2 mu
//               times the area or volume: E = mu A |F - R|^2, the shear part
//               of corotated linear elasticity (as-rigid-as-possible; there is
//               no volume term)
//
// The matrix's rows are the free particles in their order, or, when that
// narrows its band, in reverse Cuthill-McKee order (a mesh whose particles
// come in no order, as a Delaunay sheet's: #97, the paper's figure 5).
//
// Pinned particles (inverse mass 0) are taken out of the system: they stay
// where the caller has put them (their x - y is 0), and the springs and
// elements to them see them there.
// The mouse is a force on y (MouseSpring::Force). Contacts are the caller's,
// on 'positions' after Solve(), as for XPBD. There is no damping besides
// implicit Euler's own.
//
// With 'self_contacts' (#96, OGC's contact model) the cloth's contacts with
// itself are projective terms in the solve (OgcContactEnergy::Projections:
// the normal part of each pair projected to the contact radius, its
// tangential part kept where it started, with the lagged friction's
// stiffness). They change the global matrix with every local step, so it can
// no longer be the one factored: each global step then assembles the matrix
// with them (opencloth/block_sparse.h, the pattern of the springs, the
// elements and every pair the search found) and solves it by block-Jacobi
// preconditioned conjugate gradients, from the iterate. 'after_iteration' is
// called after each iteration (the caller keeps 'positions' within OGC's
// displacement bounds there).
//
// With 'rho' > 0, the iterations are Chebyshev accelerated (Wang, "A
// Chebyshev Semi-Iterative Approach for Accelerating Projective and
// Position-based Dynamics", SIGGRAPH Asia 2015), from the 'chebyshev_delay'
// th iteration on.
//
// A step:
//
//   pd.Predict(p, h, external, mouse);   // y, and the initial guess y in pd.positions
//   pd.Solve(p, h);                      // 'iterations' local and global steps
//   ... contacts on pd.positions ...
//   pd.Finish(p, h);                     // v = (positions - x) / h, x = positions
#pragma once

#include "opencloth/banded_cholesky.h"
#include "opencloth/block_sparse.h"
#include "opencloth/cloth.h"
#include "opencloth/contact.h"		// Points
#include "opencloth/mass_spring.h"
#include "opencloth/vec3.h"

#include <functional>
#include <vector>

namespace opencloth {

class OgcContactEnergy;

struct PdSpring {
	int a, b;
	Real rest;		// m
	Real weight;	// ks (N/m)
};

// a triangle (corners 3, columns 2) or a tetrahedron (4, 3): F = sum_k x_k c[k]^T
struct PdElement {
	int v[4];
	int corners;
	Real c[4][3];	// vertex k's part of F's column j
	Real weight;	// 2 mu times the area (N/m) or volume (Pa)
};

class PdSolver {
public:
	Vec3 gravity = Vec3(Real(0.0), -Real(9.81), Real(0.0));
	int iterations = 10;		// local and global steps per step
	Real rho = 0;				// Chebyshev acceleration's spectral radius (0: none)
	int chebyshev_delay = 4;	// iterations before it starts
	const OgcContactEnergy* self_contacts = nullptr;	// the self-contacts as projective terms (#96), or none
	std::function<void()> after_iteration;			// called after each iteration, with 'positions' as they are

	std::vector<PdSpring> springs;
	std::vector<PdElement> elements;
	Vec3Array positions;		// during a step

	// the constraints: Clear(), then any of the Add...(); the matrix is
	// factored again at the next Predict()
	void Clear();
	// a spring constraint per spring, weight ks (kd is not used)
	void AddSprings(const std::vector<Spring>& s);
	// the cloth's triangles (mu in N/m) or tetrahedra (mu in Pa), rest shape
	// from the particles' current positions
	void AddTriangles(const Cloth& cloth, Real mu);
	void AddTets(const Cloth& cloth, Real mu);

	// y = x + h v + h^2 (gravity + (external + the mouse's force) / m), and
	// the initial guess y; factors the global matrix if the constraints, h,
	// the masses or the pinned particles changed. False if the factoring
	// failed.
	bool Predict(const ParticleData& p, Real h, const Vec3Array* external = nullptr, const MouseDrag& mouse = MouseDrag());
	// 'iterations' local and global steps
	void Solve(const ParticleData& p, Real h);
	// v = (positions - x) / h, x = positions
	void Finish(ParticleData& p, Real h);

	// the constraints' energy at x (J): sum w/2 |A x - p|^2 with p the projections
	Real ElasticEnergy(const Vec3Array& x) const;
	// G at x (J) and its gradient (pinned particles: 0), for the tests
	Real IncrementalPotential(const ParticleData& p, const Vec3Array& x, Real h) const;
	void PotentialGradient(const ParticleData& p, const Vec3Array& x, Real h, Vec3Array& g) const;
	// the largest stretch of the springs at p
	Real MaxStretch(const ParticleData& p) const;
	const Vec3Array& Inertia() const { return y_; }
	// the global matrix's size and bandwidth, and how often it was factored
	std::size_t MatrixSize() const { return matrix_.size(); }
	std::size_t MatrixBandwidth() const { return matrix_.bandwidth(); }
	int Factorizations() const { return factorizations_; }
	// with self_contacts: the conjugate gradients' iterations in the last Solve()
	int ContactSolveIterations() const { return cg_iterations_; }

private:
	BandedCholesky matrix_;
	std::vector<int> index_;			// particle -> row (-1: pinned)
	std::vector<int> particle_;			// row -> particle
	std::vector<Real> mass_;			// the masses factored with
	Real h_ = 0;
	bool dirty_ = true;
	int factorizations_ = 0;
	Vec3Array y_, prev1_, prev2_;
	std::vector<Real> bx_, by_, bz_;		// the right-hand side, per particle
	std::vector<Real> rx_, ry_, rz_;		// and per row, solved in place
	// A y, the same in every iteration of a step: each spring's y_a - y_b, and
	// each element's F at y (three columns)
	std::vector<Vec3> spring_ay_, element_ay_;
	// the matrix's entries, (particle, particle, value) with a <= b counted
	// once, kept for the global step with the self-contacts
	struct Entry { int a, b; Real v; };
	std::vector<Entry> entries_;
	// the free particles (rows[i] >= 0) in reverse Cuthill-McKee order
	static std::vector<int> RowOrder(std::size_t n, const std::vector<Entry>& entries, const std::vector<int>& rows);
	BlockPattern pattern_;
	std::vector<Mat3> blocks_;
	std::vector<Vec3> rhs_, u_;
	PcgScratch pcg_;
	int cg_iterations_ = 0;
	// the global step with the self-contacts at x (start: x_t): the matrix
	// assembled with their terms, solved for x - y into 'positions'
	void SolveWithContacts(const ParticleData& p, const Points& start);

	bool Factor(const ParticleData& p, Real h);
	// the local step: the right-hand side sum w A^T (p - A y) for the
	// projections at x (A y from spring_ay_ and element_ay_)
	void Project(const Vec3Array& x);
	// F's columns of an element at x
	void Columns(const PdElement& e, const Vec3Array& x, Vec3 f[3]) const;
};

}	// namespace opencloth
