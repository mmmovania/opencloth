// Last modified: 24 December 2026
// opencloth/xpbd.h: extended position based dynamics (#31), after Macklin,
// Mueller and Chentanez, "XPBD: Position-Based Simulation of Compliant
// Constrained Dynamics" (Motion in Games 2016), and Macklin, Storey, Lu,
// Terdiman, Chentanez, Jeschke and Mueller, "Small Steps in Physics
// Simulation" (SCA 2019).
//
// PBD moves the particles to satisfy each constraint C(x) = 0 a fraction k at
// a time, so how stiff the cloth is depends on the number of iterations and
// the time step. XPBD gives each constraint a compliance alpha = 1/k, the
// inverse of a real stiffness (N/m for a spring), and a Lagrange multiplier
// lambda that adds up over the iterations of a step. Per constraint and
// iteration, with alpha~ = alpha / h^2 and the inverse masses w_i:
//
//   dlambda = (-C - alpha~ lambda - gamma grad C . (x - x_n)) / ((1 + gamma) sum_i w_i |grad_i C|^2 + alpha~)
//   x_i += w_i grad_i C dlambda,   lambda += dlambda
//
// gamma = beta / h is the damping (beta = kd / ks, in s: a spring's damping
// along itself, -kd dC/dt, as the mass-spring methods have it), x_n the
// positions at the start of the step. The constraint force is
// lambda grad C / h^2 (lambda < 0 for a stretched spring). With enough iterations a step solves the same
// equations as implicit Euler on the energies k/2 C^2, so the stiffness no
// longer depends on the iterations; with one iteration and many small steps
// ("small steps") it converges as well, faster.
//
// The constraints come from the energy layer (opencloth/energy.h): springs
// (EvalDistance), so that XPBD runs on the same springs as the mass-spring
// methods (MakeSprings: the edges and the bending springs), and optionally
// the triangle bending of PBD (EvalBendingConstraint) as an energy with its
// own stiffness. The mouse is a zero-length spring constraint whose force is
// limited to the mouse spring's max_force.
//
// A step, with the caller's collisions on 'predicted' as for PBD:
//
//   xpbd.Predict(p, h, external);          // v += h (g + f/m), predicted = x + h v
//   xpbd.Project(p, mouse, ground, h);     // the constraints, 'iterations' times
//   ... contacts on xpbd.predicted ...
//   xpbd.Finish(p, h);                     // v = (predicted - x) / h, x = predicted
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/colliders.h"
#include "opencloth/mass_spring.h"
#include "opencloth/vec3.h"

#include <functional>
#include <vector>

namespace opencloth {

// a spring as a constraint: C = |x_a - x_b| - rest
struct XpbdDistance {
	int a, b;
	Real rest;			// m
	Real compliance;	// 1/k (m/N); 0: rigid
	Real damping;		// beta (s)
};

// PBD's triangle bending on (a, b, c), c the middle particle:
// C = |c - (a + b + c)/3| - rest
struct XpbdBending {
	int a, b, c;
	Real rest;
	Real compliance;
	Real damping;
};

class XpbdSolver {
public:
	Vec3 gravity = Vec3(Real(0.0), -Real(9.81), Real(0.0));
	int iterations = 1;				// per step
	// called after each iteration, with the predicted positions as they are:
	// a collision pass's predictive contacts (CollisionPass::Constrain, #34)
	std::function<void()> after_iteration;

	std::vector<XpbdDistance> distance;
	std::vector<XpbdBending> bending;
	Vec3Array predicted;			// positions during a step

	// a distance constraint per spring of some stiffness (compliance 1/ks,
	// damping -kd/ks; a spring of ks 0, as the bending springs when the
	// triangle bending takes their place, none); no bending constraints
	void Init(const std::vector<Spring>& springs);
	// adds the triangle bending of each bending triple, with stiffness k (N/m,
	// on the middle particle's distance from the triangle's centre) and
	// damping beta (s)
	void AddTriangleBending(const Cloth& cloth, Real k, Real beta);

	// v += h (gravity + external / m) on the free particles, predicted = x + h v;
	// the multipliers start at 0
	void Predict(ParticleData& p, Real h, const Vec3Array* external = nullptr);
	// the constraints, the mouse and the ground, 'iterations' times
	void Project(const ParticleData& p, const MouseDrag& mouse, const Ground& ground, Real h);
	// v = (predicted - x) / h, x = predicted
	void Finish(ParticleData& p, Real h);

	// the largest stretch of the distance constraints at p, (l - rest) / rest
	Real MaxStretch(const ParticleData& p) const;
	// the multiplier of a distance constraint after the last Project(): the
	// spring's tension is -lambda / h^2 (N)
	Real DistanceLambda(std::size_t i) const { return lambda_distance_[i]; }

private:
	std::vector<Real> lambda_distance_, lambda_bending_;
	Real lambda_mouse_ = 0;
};

}	// namespace opencloth
