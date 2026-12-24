// Last modified: 24 December 2026
// opencloth/grid_sbd.h: strain based dynamics (Mueller, Chentanez, Kim and
// Macklin, "Strain Based Dynamics", SCA 2014; M. M. Movania, "Simulating
// Soft Bodies Using Strain Based Dynamics", Game Engine Gems 3, 2016) on the
// grid's triangles as fragment shaders compute it: the CPU version of the
// demo demos/sbd_glsl (OpenCloth_SBD_GLSL(GPGPU)) and of the apps' GPU SBD
// (demos/common/gpu_sbd.h, web/app/gpu_method.js), operation for operation,
// to check the GPU against; web/app/core.js has it in JavaScript. The CPU
// method is app/methods/sbd_method.cpp (opencloth::SbdSolver), whose element
// projection (stretch along the warp and the weft, shear, area) this is, on
// the same triangles.
//
// The cloth is one or more grids of 'columns' x 'rows' particles one above
// the other (MakeGrid; a particle's texel (i, j)), each quad split along
// alternating diagonals (MakeGrid's triangles). A step of h seconds:
//   1. predict, as position Verlet: x' = x + d (h / h_last) (x - x_prev) + g h^2
//      for a free particle, d = velocity_damping^(h / damping_step) (PBD's
//      velocity damping, without its pull towards the rigid motion); a
//      pinned particle stays, or follows the mouse
//   2. 'iterations' times, either
//      - in order (Gauss-Seidel, the default): the triangles in 8 groups that
//        share no particle (the quads whose first corner has one column
//        parity and one row parity, then one of the quad's two triangles),
//        each triangle's constraints one after another as
//        SbdSolver::ProjectElement has them; then PBD's triangle bending on
//        the row and column triples in 6 groups that share no particle (the
//        triples along a column starting at a row of one remainder mod 3,
//        then along a row): 14 groups, one pass each on the GPU
//      - or all at once (Jacobi, 'jacobi'): every triangle and every triple
//        from the iteration's start, each particle moved by 'relaxation'
//        times the mean of its corrections (Macklin et al. 2014's averaging)
//      then the mouse (PBD's: a fraction of the way to the target) and the
//      colliders
// The velocity is (x - x_prev) / h.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/grid_explicit_euler.h"		// GridCollide
#include "opencloth/sbd.h"						// SbdStiffness
#include "opencloth/vec3.h"

#include <vector>

namespace opencloth {

class GridSbd {
public:
	SbdStiffness stiffness;				// per step (0..1), as SBD's: stretch 1, 1, shear 1, area 0, bending 0.5
	Vec3 gravity = Vec3(0, -Real(9.81), 0);
	Real velocity_damping = Real(0.98);	// kept each damping_step
	Real damping_step = Real(1) / 60;
	Real mouse_stiffness = Real(0.5);	// per step
	int iterations = 10;
	bool modified_stretch = true;		// C = |f_i| - 1 (else S_ii - 1)
	bool normalized_shear = true;		// C = S_ij / (|f_i| |f_j|) (else S_ij)
	bool jacobi = false;				// all constraints at once, instead of group by group
	Real relaxation = Real(1);			// Jacobi's: of the mean correction

	// the grids at rest (columns x rows a grid, 'layers' grids) and their
	// material frames' warp: each quad's two triangles' Q^-1 and each triple's
	// rest distance, from the positions
	void Init(const ParticleData& p, int columns, int rows, int layers = 1, const Vec3& warp = Vec3(1, 0, 0));
	// one step of h seconds; drag: the dragged particle (-1: none) and the mouse
	void Step(ParticleData& p, Real h, int drag, const Vec3& target, const GridCollide& collide);

	// what the GPU's textures hold, a particle (texel) each:
	// triangle(k, t): the columns of Q^-1 of the quad whose first corner is k,
	// its triangle t (c0.x, c0.y, c1.x, c1.y; 0 if none); bend_rest(k, a): the
	// rest distance of the triple starting at k along a row (a 0) or a column (1)
	const Real* Triangle(std::size_t k, int t) const { return &tri_[8 * k + 4 * std::size_t(t)]; }
	Real BendRest(std::size_t k, int axis) const { return bend_rest_[2 * k + std::size_t(axis)]; }
	int columns() const { return columns_; }
	int rows() const { return rows_; }
	// a mode's stiffness per iteration (IterationStiffness)
	Real KStretch(int axis) const;
	Real KShear() const;
	Real KArea() const;
	Real KBend() const;
	Real KMouse() const;

	// the quad of particle (i, j) (j within its grid) whose first corner has
	// parities (pi, pj), and its triangle t's corners (MakeGrid's order);
	// false if there is none or it lacks the particle
	bool GroupTriangle(int i, int j, int layer, int pi, int pj, int t, int corners[3]) const;
	// the triple along 'axis' (0 a row, 1 a column) of phase f (its start's
	// coordinate mod 3) that holds particle (i, j): its start, end and middle
	bool GroupTriple(int i, int j, int layer, int axis, int f, int triple[3]) const;

private:
	int columns_ = 0, rows_ = 0, layers_ = 1;
	Real last_h_ = 0;
	std::vector<Real> tri_, bend_rest_;
	std::vector<Vec3> start_, sum_;
	std::vector<Real> count_;
	// one triangle's constraints on the positions q of its corners (in order),
	// inverse masses w, Q^-1 columns c: as SbdSolver::ProjectElement
	void ProjectTriangle(Vec3 q[3], const Real w[3], const Real* c) const;
	// one triple's bending (PbdSolver::ProjectBending): the moves of a, b, c
	void Bend(const Vec3 q[3], const Real w[3], Real rest, Vec3 d[3]) const;
};

}	// namespace opencloth
