// Last modified: 29 December 2026
// opencloth/grid_vbd.h: vertex block descent (Chen, Liu, Yang and Yuksel,
// "Vertex Block Descent", SIGGRAPH 2024) on the grid as fragment shaders
// compute it: the CPU version of the demo demos/vbd_glsl
// (OpenCloth_VBD_GLSL(GPGPU)) and of the apps' GPU VBD (demos/common/gpu_vbd.h,
// web/app/gpu_method.js), operation for operation, to check the GPU against;
// web/app/core.js has it in JavaScript. The CPU method is
// app/methods/vbd_method.cpp (opencloth::VbdSolver), whose vertex update
// (VbdSolver::UpdateVertex) this is, on the same energies.
//
// The cloth is one or more grids of 'columns' x 'rows' particles one above
// the other (a particle's texel (i, j)). Its energies are VbdSolver's, either
// material:
//   springs   the grid's springs (structural, shear, bending; ks, a kind of
//             ks 0 none), each with Rayleigh damping beta = -kd / ks
//   StVK      each of MakeGrid's triangles a StVK membrane (Lame parameters,
//             damping beta), and the bending springs
// The particles are coloured (i + 2 j) mod 5 (j within its grid): no spring or
// triangle has two particles of a colour (the offsets (1,0), (0,1), (1,1),
// (1,-1), (2,0), (0,2) are 1, 2, 3, 4, 2, 4 mod 5), so the particles of one
// colour move at once, one pass a colour. A step of h seconds:
//   1. y = x + (h / h_last)(x - x_prev) + g h^2 for a free particle (a pinned
//      one stays, or follows the mouse), and the initial guess y
//      (VbdInit::InertiaAcceleration)
//   2. each particle's contact at y: y pushed out of the colliders, if it
//      moved, the plane through where it went, its normal along the push, the
//      friction 'friction' (and the surface's velocity, 0 here)
//   3. 'iterations' times, the colours 0 to 4 in turn: each free particle of
//      the colour moves by one Newton step on its 3 x 3 block,
//        f_i = -m/h^2 (x_i - y_i) - its energies' gradients - their damping,
//        H_i =  m/h^2 I + their Hessian blocks (springs clamped, StVK's made
//              positive semidefinite) + their damping blocks,
//      the mouse (a zero-length spring whose force stays below max_force) and
//      its contact (a penalty k_c/2 d^2 with smoothed friction):
//        x_i += H_i^-1 f_i  (skipped when det H_i is about 0)
//   4. the colliders
// The velocity is (x - x_prev) / h.
//
// With 'augmented', AVBD (Giles, Diaz and Yuksel, "Augmented Vertex Block
// Descent", SIGGRAPH 2025), as VbdSolver's: each spring belongs to the
// particle at its start (slots: to (1,0), (0,1), (1,1), (1,-1), (2,0), (0,2)),
// with a penalty k and, the structural and shear ones when 'hard', a
// multiplier lambda and its error at the step's start; each particle's
// contact a hard inequality with k_n, lambda_n, the friction's k_t and
// lambda_t in the cone, and its error at the start. After 2., the warm start
// (shaders/vbd/avbd_springs.frag and avbd_contacts.frag with 'warm'); in 3.,
// the springs' stiffness the ramped k, a hard spring pulling with
// k C + lambda (no damping), the contact as VbdSolver's; after each
// iteration the dual step (the same shaders); and the push out of 4. after
// the last.
//
// With 'self_contacts' (#96), the cloth's contacts with itself in each
// particle's Newton step as Offset Geometric Contact's energy (opencloth/
// ogc.h's OgcContactEnergy, the caller's pairs), as vbd/solve.frag with
// SELF_CONTACTS: at the positions of the colour's pass's start (a pass moves
// its colour's particles at once on the GPU, and a contact may join two of
// a colour), the normal's side from x_t.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/energy.h"
#include "opencloth/grid_explicit_euler.h"		// GridCollide
#include "opencloth/interaction.h"
#include "opencloth/mass_spring.h"
#include "opencloth/ogc.h"
#include "opencloth/vbd.h"		// AvbdParams
#include "opencloth/vec3.h"

#include <vector>

namespace opencloth {

class GridVbd {
public:
	static const int kColours = 5;
	int material = 0;					// 0 the springs, 1 StVK (triangles and the bending springs)
	SpringStiffness stiffness;			// VBD's: Verlet's springs with kd -0.25 (set in the constructor)
	Lame lame = { 0, 0 };				// StVK's (N/m); Init() sets VBD's, from Young's modulus 1000 N/m and Poisson's ratio 0.3
	Real triangle_beta = Real(0.0005);	// StVK's Rayleigh damping (s)
	Vec3 gravity = Vec3(0, -Real(9.81), 0);
	MouseSpring mouse;
	int iterations = 2;					// per step (substep): sweeps over the colours
	Real contact_stiffness = Real(1e4);	// k_c (N/m)
	Real friction_epsilon = Real(0.01);	// eps_v (m/s)
	Real friction = 0;					// the contacts' (2.)
	bool project_hessians = true;		// StVK's blocks made positive semidefinite
	bool augmented = false;				// AVBD
	bool hard = true;					// AVBD: the structural and shear springs hard (an inextensible cloth)
	AvbdParams avbd;
	const OgcContactEnergy* self_contacts = nullptr;	// the self-contacts' energy (#96), or none
	static const int kSlots = 6;		// AVBD: the springs a particle owns

	GridVbd();
	// the grids at rest (columns x rows a grid, 'layers' grids), spacing
	// metres between neighbours: the springs' rest lengths, each quad's two
	// triangles' Dm^-1 and areas from the positions
	void Init(const ParticleData& p, int columns, int rows, int layers, Real spacing);
	// one step of h seconds; drag: the dragged particle (-1: none) and the mouse
	void Step(ParticleData& p, Real h, int drag, const Vec3& target, const GridCollide& collide);

	// a particle's colour, (i + 2 j) mod 5, j within its grid
	static int Colour(int i, int j) { return (i + 2 * j) % kColours; }
	// the springs' stiffness and damping of each kind (structural, shear,
	// bending): the material's (StVK: the bending springs alone)
	Real SpringKs(int kind) const;
	Real SpringBeta(int kind) const;
	// what the GPU's textures hold: as GridPd's (opencloth/grid_triangles.h)
	const Real* Triangle(std::size_t k, int t) const { return &tri_[8 * k + 4 * std::size_t(t)]; }
	Real Area(std::size_t k, int t) const { return area_[2 * k + std::size_t(t)]; }
	const Real* Rest() const { return rest_; }
	int columns() const { return columns_; }
	int rows() const { return rows_; }

private:
	int columns_ = 0, rows_ = 0, layers_ = 1;
	Real rest_[3] = { 0, 0, 0 };
	Real last_h_ = 0;
	std::vector<Real> tri_, area_;
	std::vector<Vec3> start_, y_, x_;
	std::vector<Real> pass_x_, pass_y_, pass_z_, start_x_, start_y_, start_z_;		// the self-contacts': the pass's start, x_t
	struct Contact { bool on = false; Vec3 target, n; };
	std::vector<Contact> contacts_;
	// AVBD's state: per particle and slot, k, lambda, the error at the start;
	// per particle, its contact's (k_n, lambda_n, k_t, error at the start) and lambda_t
	std::vector<Real> spring_k_, spring_lambda_, spring_c0_;
	struct ContactState { Real k_n = 0, lambda_n = 0, k_t = 0, c0 = 0; Vec3 lambda_t; };
	std::vector<ContactState> contact_state_;
	// AVBD: the warm start (warm) or the dual step, as avbd_springs.frag and avbd_contacts.frag
	void SpringState(const ParticleData& p, const std::vector<Vec3>& x, Real h, bool warm);
	void ContactStates(const ParticleData& p, Real h, bool warm);
	// particle (ci, cj) of grid 'layer' moved by its Newton step (vbd/solve.frag)
	void Update(const ParticleData& p, int ci, int cj, int layer, Real h, int drag, const Vec3& target);
};

}	// namespace opencloth
