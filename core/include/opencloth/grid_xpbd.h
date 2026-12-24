// Last modified: 24 December 2026
// opencloth/grid_xpbd.h: extended position based dynamics (Macklin, Mueller
// and Chentanez, "XPBD: Position-Based Simulation of Compliant Constrained
// Dynamics", Motion in Games 2016; Macklin, Storey, Lu, Terdiman, Chentanez,
// Jeschke and Mueller, "Small Steps in Physics Simulation", SCA 2019) on the
// grid's springs as fragment shaders compute it: the CPU version of the demo
// demos/xpbd_glsl (OpenCloth_XPBD_GLSL(GPGPU)) and of the apps' GPU XPBD
// (demos/common/gpu_xpbd.h, web/app/gpu_method.js), operation for operation,
// to check the GPU against; web/app/core.js has it in JavaScript. The CPU
// method is app/methods/xpbd_method.cpp (opencloth::XpbdSolver), which solves
// the same constraints one after another.
//
// The cloth is a grid of side x side particles (MakeGrid); its springs are
// the structural, shear and bending springs of each particle to its
// neighbours on the grid, each a distance constraint C = |x_a - x_b| - rest
// with compliance 1/ks and damping beta = -kd/ks (a kind of ks 0: none). A
// step of h seconds:
//   1. predict, as position Verlet: x' = x + (h / h_last) (x - x_prev) + g h^2
//      (that is, v += h g, x' = x + h v with v = (x - x_prev) / h_last) for a
//      free particle; a pinned one stays, or follows the mouse. The
//      positions before are the step's start x_n, and every multiplier
//      starts at 0
//   2. 'iterations' times, either
//      - in order (Gauss-Seidel, the default): the springs in 12 groups that
//        share no particle (each of the grid's 6 spring directions split by
//        column or row, as kGridSpringDirections and GridDampingGroup have
//        them), one group after another; within a group every spring at once,
//        so the GPU solves a group in one pass and the result is XpbdSolver's
//        sweep in another order of the springs. Per spring a -> b, n = (x_a -
//        x_b) / |x_a - x_b|, alpha~ = 1 / (ks h^2), gamma = beta / h:
//          dlambda = (-C - alpha~ lambda - gamma n . ((x_a - x_n,a) - (x_b - x_n,b)))
//                    / ((1 + gamma) (w_a + w_b) + alpha~)
//          x_a += w_a dlambda n,  x_b -= w_b dlambda n,  lambda += dlambda
//      - or all at once (Jacobi, 'jacobi'): every spring's dlambda from the
//        positions and multipliers at the iteration's start, each particle
//        moved by 'relaxation' times the sum of its springs' corrections and
//        each multiplier changed by 'relaxation' dlambda
//      then the mouse, a zero-length spring constraint on the dragged free
//      particle whose force stays below max_force (XpbdSolver's), and the
//      colliders
// The velocity is (x - x_prev) / h.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/grid_explicit_euler.h"		// GridCollide
#include "opencloth/interaction.h"
#include "opencloth/mass_spring.h"
#include "opencloth/vec3.h"

#include <vector>

namespace opencloth {

class GridXpbd {
public:
	// the springs of XPBD (xpbd_method.cpp): those of Verlet, kd -0.25
	SpringStiffness stiffness = { Real(500), -Real(0.25), Real(500), -Real(0.25), Real(600), -Real(0.25) };
	Vec3 gravity = Vec3(0, -Real(9.81), 0);
	MouseSpring mouse;					// ks and max_force
	int iterations = 2;					// per step (substep)
	bool jacobi = false;				// all springs at once, instead of group by group
	Real relaxation = Real(0.25);		// Jacobi's: of each correction

	// a cloth of (quads + 1)^2 particles at rest, spacing metres apart
	void Init(const ParticleData& p, int quads, Real spacing);
	// one step of h seconds; drag: the dragged particle (-1: none) and the mouse
	void Step(ParticleData& p, Real h, int drag, const Vec3& target, const GridCollide& collide);

	int side() const { return side_; }
	const Real* rest() const { return rest_; }
	Real ks(int kind) const { return kind == 0 ? stiffness.ks_struct : kind == 1 ? stiffness.ks_shear : stiffness.ks_bend; }
	Real kd(int kind) const { return kind == 0 ? stiffness.kd_struct : kind == 1 ? stiffness.kd_shear : stiffness.kd_bend; }
	// a kind's alpha~ = 1 / (ks h^2) and gamma = beta / h = -kd / (ks h)
	Real Alpha(int kind, Real h) const { return Real(1) / (ks(kind) * h * h); }
	Real Gamma(int kind, Real h) const { return -kd(kind) / (ks(kind) * h); }
	// the largest stretch of the structural and shear springs, (l - rest) / rest
	Real MaxStretch(const ParticleData& p) const;

private:
	int side_ = 0;
	Real rest_[3] = { 0, 0, 0 };
	Real last_h_ = 0;					// the last step's (0: none yet)
	std::vector<Vec3> start_, sum_;		// x_n; Jacobi's corrections
	std::vector<Real> lambda_;			// 6 a particle: the springs it starts, by direction
	Real lambda_mouse_ = 0;
	// spring a -> b of 'kind': its dlambda from the positions q, x_n and the
	// multiplier 'lambda', and n; 0 if it has no length or no free end
	Real Solve(const ParticleData& p, std::size_t a, std::size_t b, int kind, Real h, Real lambda, Vec3& n) const;
};

}	// namespace opencloth
