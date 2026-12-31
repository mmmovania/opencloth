// Last modified: 31 December 2026
// opencloth/grid_imex.h: implicit-explicit (IMEX) integration of the
// mass-spring cloth (Desbrun, Schröder and Barr, "Interactive Animation of
// Structured Deformable Objects", Graphics Interface 1999; opencloth::Imex,
// the 0.1 demo OpenCloth_IMEX) as fragment shaders compute it: the CPU
// version of the demo demos/imex_glsl (glsl_imex) and of the
// apps' GPU IMEX (demos/common/gpu_imex.h, web/app/gpu_method.js), operation
// for operation, to check the GPU against; web/app/core.js has it in
// JavaScript.
//
// opencloth::Imex factors the filter A = M + h^2 L once (BandedCholesky) and
// solves with it every step. A fragment shader cannot run a Cholesky
// back-substitution (each unknown waits for the last), so here the same
// system is solved by conjugate gradients, A never stored (A w sums each
// particle's 12 springs: m w + h^2 sum ks (w - w_j)), as GPU Implicit Euler
// solves its own (Bolz et al. 2003; Rodriguez-Navarro and Susin 2006), from
// the last step's solution. The rest is opencloth::Imex's. A step of h seconds:
//   1. the forces without the springs' damping (implicit_damping; with it
//      otherwise, as the 0.1 demo): f = m (g + damping v) + the 12 springs'
//      -ks (l - rest) + the mouse spring; 0 for a pinned particle
//   2. implicit_damping: each spring's ends' relative velocity along it
//      decays by exp(-kd h (w_a + w_b)), shared by the inverse masses, as
//      opencloth::Imex does one spring after another. Here in 12 groups of
//      springs that share no particle (each of the 6 directions on the grid,
//      (1,0), (0,1), (1,1), (1,-1), (2,0), (0,2), split in two by the
//      column or row: kGridDampingGroups), so each group is one pass on the
//      GPU and the result is the CPU's sweep in another order of the springs
//   3. A y = f by 'iterations' conjugate gradients (no change once
//      |r| <= tolerance |f|), from the last step's y; v += h y (the filtered
//      force per kg; 0 for a pinned particle)
//   4. correct_rotation: the angular momentum the filter added, about the
//      centre of mass x_g, dL = sum (x_i - x_g) x h (m y - f) over the free
//      particles, removed as the rigid rotation w = I^-1 dL (I their inertia
//      tensor about x_g; w 0 if I is singular): v -= w x (x - x_g). With
//      rotation_about_held, about the held particles as found at Init
//      (opencloth::HeldPivot, imex.h): x_g their point, w about their line
//      only if they are in one, none if they are not
//   5. x += h v (a pinned particle stays, or follows the mouse); then the
//      colliders and strain limiting (GridEndStep)
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/grid_explicit_euler.h"	// GridEndStep, GridCollide
#include "opencloth/imex.h"					// HeldPivot
#include "opencloth/interaction.h"
#include "opencloth/mass_spring.h"
#include "opencloth/vec3.h"

#include <vector>

namespace opencloth {

// the springs' directions on the grid, (di, dj, kind), and how each splits
// into two groups that share no particle: the spring from (i, j) to
// (i + di, j + dj) is in group (c / step) % 2, c = i if di != 0 else j, step 2
// for the bending springs (2 apart) and 1 for the others
extern const int kGridSpringDirections[6][3];
inline int GridDampingGroup(int dir, int i, int j) {
	const int* d = kGridSpringDirections[dir];
	const int c = d[0] != 0 ? i : j;
	return (d[2] == 2 ? c / 2 : c) % 2;
}

class GridImex {
public:
	// OpenCloth_IMEX's springs (kd -2) and air drag
	SpringStiffness stiffness = { Real(500), -Real(2), Real(500), -Real(2), Real(600), -Real(2) };
	ForceParams forces = { Vec3(0, -Real(9.81), 0), -Real(1.25) };
	MouseSpring mouse;
	bool correct_rotation = true;		// the corrector (off in the contact scenes, as opencloth::Imex's method)
	bool rotation_about_held = true;	// about the held particles (HeldPivot), as opencloth::Imex
	bool implicit_damping = true;		// the springs' damping per spring, exactly (else in f, explicitly)
	int iterations = 20;				// conjugate gradients a step, always all of them
	Real tolerance = Real(0.001);		// an iteration changes nothing once |r| <= tolerance |f|
	bool strain_limit = true;
	Real max_stretch = Real(1.1);
	int strain_passes = 1;
	Real friction = Real(0.2);

	// a cloth of (quads + 1)^2 particles at rest, spacing metres apart
	void Init(const ParticleData& p, int quads, Real spacing);
	// one step of h seconds (velocities in p.vx, p.vy, p.vz); drag: the dragged
	// particle (-1: none) and the mouse
	void Step(ParticleData& p, Real h, int drag, const Vec3& target, const GridCollide& collide);

	int side() const { return side_; }
	const Real* rest() const { return rest_; }
	Real ks(int kind) const { return kind == 0 ? stiffness.ks_struct : kind == 1 ? stiffness.ks_shear : stiffness.ks_bend; }
	Real kd(int kind) const { return kind == 0 ? stiffness.kd_struct : kind == 1 ? stiffness.kd_shear : stiffness.kd_bend; }
	Real residual() const { return residual_; }			// |r| / |f| after the last step
	Vec3 last_rotation() const { return last_w_; }		// the w the corrector removed (rad/s)
	// where the corrector measures (the held particles at Init, or the centre of mass)
	HeldPivot pivot() const { return rotation_about_held ? pivot_ : HeldPivot(); }

private:
	int side_ = 0;
	Real rest_[3] = { 0, 0, 0 };
	Real residual_ = 0;
	Vec3 last_w_;
	HeldPivot pivot_;
	std::vector<Vec3> b_, y_, r_, d_, u_, vel_, a_, b2_;
	// u = A w = m w + h^2 sum ks (w - w_j); 0 for a pinned particle
	void MultiplyA(const ParticleData& p, Real h, const std::vector<Vec3>& w, std::vector<Vec3>& u) const;
};

}	// namespace opencloth
