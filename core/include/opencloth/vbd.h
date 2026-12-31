// Last modified: 31 December 2026
// opencloth/vbd.h: vertex block descent (#32), after A. H. Chen, Z. Liu,
// Y. Yang and C. Yuksel, "Vertex Block Descent", ACM Transactions on Graphics
// 43(4) (SIGGRAPH 2024), article 116.
//
// Implicit Euler's step is the minimum of the incremental potential
//
//   G(x) = sum_i m_i / (2 h^2) |x_i - y_i|^2 + E(x),   y = x_t + h v_t + h^2 a_ext
//
// (y: where the particles would go with no elastic forces). Newton's method
// solves for every particle at once; VBD goes through the particles one at a
// time, Gauss-Seidel style, and moves each to the minimum of G with the others
// held still, by one Newton step on its own 3 x 3 block:
//
//   f_i = -m_i / h^2 (x_i - y_i) - sum_j dE_j/dx_i
//   H_i =  m_i / h^2 I           + sum_j d2E_j/dx_i^2
//   x_i += H_i^-1 f_i            (skipped when det H_i is about 0)
//
// the sums over the energies E_j that x_i is part of. The particles are
// coloured so that no energy has two of the same colour: the particles of one
// colour do not depend on each other, so their order does not matter (and on
// a GPU they would all move at once, in 0.6). A step that is cut short after
// a few iterations is still stable: every vertex update lowers G (or nearly),
// so the cloth loses energy instead of gaining it.
//
// The energies come from the energy layer (opencloth/energy.h), so VBD runs
// on the same cloth as the other methods:
//   springs     the mass-spring methods' springs (MakeSprings), ks in N/m
//   triangles   StVK membranes (Lame parameters in N/m), and the bending
//               springs for bending
//   tetrahedra  StVK (Pa), a soft body
// each with Rayleigh damping beta (s) of the relative motion this step,
//   f_i -= beta / h sum_k D_ik (x_k - x_t,k),   H_i += beta / h D_ii
// D the material part of the energy's Hessian (the stress's change from the
// strain's, without the geometric term of the stress already there): for a
// spring ks n n^T, so that beta = -kd / ks is its own damping kd along it, as
// XPBD's; for StVK, a viscous stress beta C : dG/dt. It is positive
// semidefinite and zero for a rigid motion, so it only takes energy out of
// the deformation. The paper damps each particle's own displacement,
// d2E_j/dx_i^2 (x_i - x_t,i), which also damps a rigid motion: the cloth
// falls as if through honey. A block
// d2E_j/dx_i^2 that is not positive semidefinite (a spring under compression,
// StVK squeezed) is made so (ProjectPositiveSemidefinite; a spring's is
// clamped), where the paper keeps it as it is: the step then always goes
// downhill.
//
// Contacts are penalty energies, as in the paper: an obstacle's contact
// (opencloth/contact.h, count 1: a plane through 'target' with normal n) adds
// k_c/2 d^2, d = n . (target - x_i) > 0, with friction
//   f = -mu lambda f1(|u|) u / |u|,   H += mu lambda f1(|u|) / |u| (I - n n^T)
// (lambda = k_c d, u = (I - n n^T)(x_i - x_t,i) the sliding this step, f1
// rising smoothly from 0 to 1 over |u| < eps_v h). A 'stop' contact holds its
// particle in place along the surface with k_c instead. The caller finds the
// contacts after Predict() (at Inertia(), y) and may push out what is
// still inside after Solve(); the mouse is a zero-length spring whose force
// stays below max_force.
//
// With 'rho' > 0, each iteration is Chebyshev accelerated:
//   x^(n) = omega_n (xbar^(n) - x^(n-2)) + x^(n-2),
//   omega_1 = 1, omega_2 = 2 / (2 - rho^2), omega_n = 4 / (4 - rho^2 omega_(n-1))
// (xbar: after the iteration's vertex updates). It gets nearer the minimum in
// the same iterations, but a step cut short after a few overshoots, and the
// cloth gains energy (10 substeps of 4 iterations, rho 0.9: a cloth swinging
// from two corners ends 28 J above the energy it started with, where without
// it, it loses 1 J): it is for many iterations a step. The apps leave it off.
//
// Augmented VBD (AVBD, 'augmented'), after C. Giles, E. Diaz and C. Yuksel,
// "Augmented Vertex Block Descent", ACM Transactions on Graphics 44(4)
// (SIGGRAPH 2025), article 90. Each constraint C gets a penalty stiffness k
// and a Lagrange multiplier lambda, its energy k/2 C^2 + lambda C, and after
// each iteration (the dual step)
//   lambda = k C + lambda,   k += beta |C|   (up to k_max)
// so that k grows only where the error stays, and lambda carries the force
// the constraint needs whatever k is. beta is the paper's 10: a ramp much
// faster makes k thousands of times the particles' m/h^2 within a step,
// where an overloaded cloth (the mouse pulling 500 N against its pins) then
// gains energy. That gives:
//   hard springs     a VbdSpring with 'hard': |x_a - x_b| <= rest, an
//                    inequality (lambda >= 0, tension only), so the cloth is
//                    inextensible but buckles freely: an inextensible
//                    cloth cannot follow a doubly curved surface without
//                    folding, and as an equality the constraints would fight
//                    the contacts. Its Hessian is k n n^T plus the geometric
//                    term's column norms |lambda+| / l (eq. 17)
//   ramped springs   a finite spring's k starts at k_start m/h^2 and ramps
//                    up to its ks (eq. 16): with springs of 10^7 N/m on 7 g
//                    particles VBD's steps do not converge and its cloth
//                    gains energy; AVBD's never does
//   hard contacts    C = n . (x - target) >= 0 with lambda <= 0, and Coulomb
//                    friction as a constraint on the sliding with |lambda_t|
//                    <= mu |lambda_n| (the friction cone): a particle on a
//                    slope with tan(angle) < mu holds still, with no creep
// Each step warm starts from the last (eq. 19): lambda = alpha gamma lambda
// (with gamma alone a hard spring's tension builds up step after step, and
// an overloaded cloth gains energy),
// k = max(gamma k, k_start m / h^2), so a constraint starts as stiff as its
// particles' inertia (the paper leaves k_start open; in N/m, one value would
// not suit a 7 g particle of cloth and a 1 kg one); a hard constraint's
// error at the start of the step is corrected by 1 - alpha of it (C - alpha
// C_start, eq. 18; alpha 0.9: with 0.5 or 0.8, when the mouse let go of a
// cloth it had pulled with 500 N, correcting the stretch left gave the cloth
// up to 18 J). A contact keeps its state from the step before while it
// touches the same particle, its lambda warm started with gamma alone (it has
// no error from before the step to leave; with alpha a resting particle
// would lose part of its support every step and sink). In a slide, the
// friction's Hessian takes the secant stiffness |lambda_t| / |u| (eq. 14).
// Chebyshev acceleration is not used with it.
//
// A step:
//
//   vbd.Predict(p, h, external);   // y, and the initial guess in vbd.positions
//   vbd.contacts = ...;            // the obstacles' contacts at vbd.Inertia()
//   vbd.Solve(p, mouse, h);        // 'iterations' sweeps over the colours
//   ... push out of the obstacles, self-collision, on vbd.positions ...
//   vbd.Finish(p, h);              // v = (positions - x) / h, x = positions
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/contact.h"
#include "opencloth/ogc.h"
#include "opencloth/energy.h"
#include "opencloth/mass_spring.h"
#include "opencloth/vec3.h"

#include <vector>

namespace opencloth {

struct VbdSpring {
	int a, b;
	Real rest;		// m
	Real ks;		// N/m
	Real beta;		// Rayleigh damping (s)
	bool hard = false;	// AVBD: a hard constraint |x_a - x_b| <= rest (ks and beta unused)
	bool equality = false;	// with hard: |x_a - x_b| = rest, pushing too (an attachment or a joint: AVBD's figure 5's flag)
};

// the augmented Lagrangian of AVBD (Giles, Diaz and Yuksel 2025), see below
struct AvbdParams {
	Real alpha = Real(0.9);		// the part of a hard constraint's error at the start of a step left for later (1: none corrected now)
	Real beta = Real(10);		// stiffness ramp: k += beta |C| an iteration (N/m per m), the paper's
	Real gamma = Real(0.99);	// warm start: lambda = alpha gamma lambda, k = max(gamma k, k_start m / h^2)
	Real k_start = Real(1.0);	// the penalty a constraint starts with, times its particles' m / h^2
	Real k_max = Real(1e9);		// and the most it grows to
};

struct VbdTriangle {
	int v[3];
	TriangleRest rest;
	Lame lame;		// N/m
	Real beta;
};

struct VbdTet {
	int v[4];
	TetRest rest;
	Lame lame;		// Pa
	Real beta;
};

// where a step starts from (the paper's section 3.7)
enum class VbdInit {
	Previous,		// x_t
	Inertia,		// x_t + h v_t
	InertiaAcceleration,	// y = x_t + h v_t + h^2 a_ext
	Adaptive		// x_t + h v_t + h^2 a~: a_ext scaled by how much of it the last step's acceleration had (0..1)
};

class VbdSolver {
public:
	Vec3 gravity = Vec3(Real(0.0), -Real(9.81), Real(0.0));
	int iterations = 10;			// per step
	Real rho = 0;					// Chebyshev acceleration's spectral radius (0: none)
	VbdInit init = VbdInit::Adaptive;
	bool project_hessians = true;	// each block made positive semidefinite
	Real contact_stiffness = Real(1e4);	// k_c (N/m)
	Real friction_epsilon = Real(0.01);	// eps_v (m/s): slower sliding is (smoothly) static
	bool augmented = false;			// AVBD: hard springs, ramped stiffness, contacts as hard constraints
	AvbdParams avbd;

	std::vector<VbdSpring> springs;
	std::vector<VbdTriangle> triangles;
	std::vector<VbdTet> tets;
	std::vector<Contact> contacts;	// the obstacles' contacts this step (count 1 only)
	// the cloth's contacts with itself as Offset Geometric Contact's energy
	// in each vertex's step (#96; opencloth/ogc.h), at the positions as they
	// are (Gauss-Seidel), the normal's side from x_t; none: the caller's
	// collision pass after the step
	const OgcContactEnergy* self_contacts = nullptr;
	Vec3Array positions;			// during a step

	// the energies: Clear(), then any of the Add...(), then Build()
	void Clear();
	// a VbdSpring per spring (beta = -kd / ks)
	void AddSprings(const std::vector<Spring>& s);
	// the cloth's triangles, rest shape from its current positions
	void AddTriangles(const Cloth& cloth, const Lame& lame, Real beta);
	// the cloth's tetrahedra (a soft body)
	void AddTets(const Cloth& cloth, const Lame& lame, Real beta);
	// each particle's energies, and the colours; n the number of particles
	// (Predict() builds them if n has changed; after changing the energies
	// call it again)
	void Build(std::size_t n);

	// y, and the initial guess in 'positions'
	void Predict(const ParticleData& p, Real h, const Vec3Array* external = nullptr);
	// 'iterations' sweeps over the colours
	void Solve(const ParticleData& p, const MouseDrag& mouse, Real h);
	// v = (positions - x) / h, x = positions
	void Finish(ParticleData& p, Real h);

	// the colours: particle i's colour, and the particles of each colour in
	// the order they are moved (the pinned ones are skipped)
	const std::vector<int>& Colour() const { return colour_; }
	std::vector<std::vector<int>> colours;
	int NumColours() const { return int(colours.size()); }

	// G at x (J), without the contacts and the mouse, and its gradient
	// (the forces with their sign changed): for the tests
	Real IncrementalPotential(const ParticleData& p, const Vec3Array& x, Real h) const;
	void PotentialGradient(const ParticleData& p, const Vec3Array& x, Real h, Vec3Array& g) const;
	// the largest stretch of the springs at p, (l - rest) / rest
	Real MaxStretch(const ParticleData& p) const;
	// AVBD: a spring's penalty stiffness k and multiplier lambda now (N/m, N)
	Real SpringPenalty(std::size_t s) const { return s < spring_k_.size() ? spring_k_[s] : Real(0.0); }
	Real SpringLambda(std::size_t s) const { return s < spring_lambda_.size() ? spring_lambda_[s] : Real(0.0); }
	// AVBD: the force each obstacle contact of the last step pushed with (N),
	// in the order of 'contacts' (0 for a contact that let go)
	Real ContactForce(std::size_t c) const;
	const Vec3Array& Inertia() const { return y_; }

private:
	// particle i's energies: kind (0 spring, 1 triangle, 2 tetrahedron), index
	// and corner, from start_[i] to start_[i + 1]
	struct Ref { int kind, index, corner; };
	std::vector<Ref> refs_;
	std::vector<int> start_, colour_;
	Vec3Array y_, last_v_, prev1_, prev2_;
	std::vector<int> contact_start_, contact_list_;	// each particle's contacts
	bool has_last_v_ = false;
	std::size_t n_ = 0;

	// AVBD's state: per spring, its penalty k, multiplier lambda and error at
	// the start of the step; per contact (in the order of contact_list_), the
	// normal's and the friction's, and the start-of-step error; and the last
	// step's, to warm start from
	std::vector<Real> spring_k_, spring_lambda_, spring_c0_;
	struct ContactState { Real k_n = 0, lambda_n = 0, k_t = 0, c0 = 0; Vec3 lambda_t; };
	std::vector<ContactState> contact_state_, last_contact_state_;
	std::vector<int> last_contact_start_;

	void UpdateVertex(const ParticleData& p, const MouseDrag& mouse, Real h, int i);
	// AVBD: the multipliers and penalties after an iteration
	void DualUpdate(const ParticleData& p, Real h);
};

}	// namespace opencloth
