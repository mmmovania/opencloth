// Last modified: 31 December 2026
// opencloth/meshless_cloth.h: meshless cloth (#90), after W. Yuan, Y. Chen
// and A. Gagalowicz, "Meshless Virtual Cloth", MIRAGE 2009 (LNCS 5496,
// pp. 308-320), and W. Yuan, Y. Chen, A. Gagalowicz and K. Liu, "Application
// of Meshless Local Petrov-Galerkin (MLPG) Method in Cloth Simulation", CMES
// 35(2), 2008, pp. 133-156: the cloth a Kirchhoff-Love thin shell, its
// displacement interpolated by meshless shape functions in the cloth's own
// parameter plane, corotated, with implicit Euler.
//
// Meshless FEM (opencloth/meshless_fem.h) fits a 3D deformation gradient to
// each particle's neighbours, which a flat cloth cannot give it (the moment
// matrix of points in a plane has rank 2). Here the shape functions live in
// the cloth's 2D parameter space xi = (u, v), the rest grid's columns and
// rows times the spacing, and the shell's mid-surface is x(xi) = sum_J
// Phi_J(xi) x_J:
//
//   Shape functions. Radial point interpolation augmented with a quadratic
//   polynomial (the papers' "RBF with a polynomial basis, quadratic or
//   higher"): for a point xi and its support nodes J (n of them),
//   Phi^T = [r^T p^T] G with G = [[R0, P0], [P0^T, 0]]^-1, r_J = R(|xi - xi_J|)
//   and R0_IJ = R(|xi_I - xi_J|), the multiquadric R(r) = sqrt(r^2 + c^2),
//   p = (1, u, v, u^2, u v, v^2). It interpolates (Phi_J(xi_I) = delta_IJ)
//   and reproduces quadratics exactly, with their first and second
//   derivatives (the patch test). The papers leave the kernel, c and the
//   support open; here c = 'shape' spacings and the support every node of the
//   cloth's layer within 'support' spacings (21 inside the cloth at 2.5).
//
//   The shell. Linear Kirchhoff-Love strains (Cirak, Ortiz and Schroeder,
//   2000, the papers' model) from the rest surface's a_1, a_2 (x's first
//   derivatives), a_3 (their normal) and a_alpha,beta (second derivatives):
//     membrane  alpha_ab = 1/2 (a_a . u,b + u,a . a_b)
//     bending   beta_ab  = u,ab . a_3 + (u,1 . (a_2 x a_ab) + u,2 . (a_ab x a_1)) / j
//                          - (a_ab . a_3) (u,1 . (a_2 x a_3) + u,2 . (a_3 x a_1)) / j
//   with j = |a_1 x a_2|, and the plane-stress material
//   H^abcd = nu a^ab a^cd + (1 - nu)/2 (a^ac a^bd + a^ad a^bc) (a^ab the
//   inverse metric) times D_m = E t / (1 - nu^2) for the membrane and
//   D_b = E t^3 / (12 (1 - nu^2)) for bending ('young' is E t in N/m,
//   'thickness' t sets D_b). So bending is part of the shell, not a
//   separate angle term.
//
//   Stiffness. The papers' MLPG integration over each node's sub-domain:
//   node I's cell, the grid square around it clipped to the cloth (the cells
//   tile the cloth), with 'gauss' x 'gauss' Gauss points and the shape
//   functions of I's support. K_IJ = sum over the cells and their points of
//   w j (B_m^I^T C_m B_m^J + B_b^I^T C_b B_b^J), 3 x 3 blocks, assembled
//   once.
//
//   Large deformation, corotated as the papers: each node's rotation R_I is
//   the polar decomposition of its deformation gradient F_I = [a_1 a_2 a_3]
//   [abar_1 abar_2 abar_3]^-1 at the node (now and at rest), by Higham's
//   iteration R <- (R + R^-T) / 2 (the papers'); then
//     f_I = -R_I sum_J K_IJ (R_I^T (x_J - x_I) - (X_J - X_I))
//   (no force for a rigid motion; sum_J K_IJ = 0 as the shape functions sum
//   to 1). The step is implicit Euler as opencloth::CorotatedFem's,
//     (M (1 + h alpha) + (h beta + h^2) R K R^T - h D_mouse - h^2 J_mouse) v' = M v + h f - h D v
//   with R = diag(R_I), the papers' R K R^T: blocks R_I K_IJ R_J^T, symmetric
//   positive semidefinite, solved by block-Jacobi preconditioned conjugate
//   gradients (opencloth/block_sparse.h) rather than the papers' direct solver.
//
// GPU Meshless Cloth (demos/common/gpu_implicit.h's CreateCells) computes
// the same step in GLSL, matrix-free: StepGpu() is its CPU twin, operation for
// operation. Each particle J gathers from the cells I that hold it (Cells(J):
// (I, J's place in I's support), in increasing I)
//   f_J     = m g - sum_I R_I sum_q K^I_Jq (R_I^T (x_q - x_I) - (X_q - X_I)) + the mouse
//   (A w)_J = m (1 + h alpha) w_J + (h beta + h^2) sum_I R_I sum_q K^I_Jq R_I^T w_q - the mouse's block
// and the step is GPU Implicit Euler's: plain conjugate gradients, always
// 'iterations' of them (GpuConjugateGradients), x' = x + h v', the obstacles.
//
// The cloth is one or more grids of 'columns' x 'rows' particles (particle
// (layer, j, i) at index (layer rows + j) columns + i), as the contact scenes'
// ribbon and layers, or with wrap_columns a sleeve; the rest shape is the
// positions at Init.
#pragma once

#include "opencloth/block_sparse.h"
#include "opencloth/cloth.h"
#include "opencloth/mass_spring.h"
#include "opencloth/ogc.h"
#include "opencloth/vec3.h"

#include <cstdint>
#include <functional>
#include <vector>

namespace opencloth {

class MeshlessCloth {
public:
	Real young = Real(1000.0);			// E t (N/m): the membrane's stiffness, the Corotated FEM cloth's
	Real poisson = Real(0.3);			// the papers'
	Real thickness = Real(0.001);		// t (m): bending D_b = young t^2 / (12 (1 - nu^2))
	Real mass_damping = Real(0.5);		// alpha (1/s): -alpha m v
	Real stiffness_damping = Real(0.0);	// beta (s): -beta K' v
	bool corotated = true;				// false: linear (R = I)
	// with self_contacts (#96, OGC's contact model) the cloth's contacts with
	// itself are in the implicit step too (opencloth/ogc.h's implicit terms:
	// their push in b, their blocks in A beside the pattern's, OgcImplicitExtra)
	const OgcContactEnergy* self_contacts = nullptr;
	Real tolerance = Real(0.001);		// conjugate gradients stop when |r| < tolerance |b|
	int max_iterations = 200;
	// the shape functions: the support radius and the multiquadric's c, in
	// spacings, and the Gauss points per side of a cell (set before Init)
	Real support = Real(2.5), shape = Real(1.0);
	int gauss = 3;
	// a sleeve (the meshless cloth paper's twisted sleeves): the grid's columns
	// go round, the last next to the first, a spacing apart. A node's support
	// then reaches across the seam, its neighbours there at their parameter
	// coordinates measured the short way, and the cells by the seam are
	// whole: no cut (set before Init)
	bool wrap_columns = false;
	int iterations = 50;				// StepGpu: the GPU's conjugate gradient iterations, always all of them
	Real friction = Real(0.2);			// StepGpu: the obstacles' (collision/respond.glsl's 0.1 scene model)

	// the rest shape (the positions now) of the grids of columns x rows
	// particles, 'spacing' apart (their parameter coordinates)
	void Init(const ParticleData& p, int columns, int rows, Real spacing);
	// one implicit step of h: gravity on the free particles, the mouse spring,
	// external forces (N, e.g. wind); fixed particles (inverse mass 0) stay
	void Step(ParticleData& p, const Vec3& gravity, const MouseDrag& mouse, Real h, const Vec3Array* external = nullptr);
	// the elastic forces at the positions of p (rotations measured now)
	void ElasticForces(const ParticleData& p, std::vector<Vec3>& f);
	// GPU Meshless Cloth's step, its CPU twin (see above): gravity, the mouse
	// spring pulling particle 'drag' (-1: none; a pinned one is moved to
	// 'target') towards 'target', the obstacles after (as GridImplicitEuler's)
	void StepGpu(ParticleData& p, const Vec3& gravity, const MouseSpring& mouse, Real h, int drag, const Vec3& target,
	             const std::function<void(Real*, Real*, Real*, std::size_t)>& collide);
	Real Residual() const { return residual_; }		// StepGpu's |r| / |b|

	// The shape functions at 'at' of the nodes 'nodes' (2D, xi), the
	// multiquadric's c: phi[J], their derivatives d1[J] (d/du, d/dv) and
	// second derivatives d2[J] (uu, uv, vv). False if the system is singular.
	static bool ShapeFunctions(const std::vector<Real>& nodes_uv, const Real at[2], Real c, std::vector<Real>& phi,
	                           std::vector<Real>& d1, std::vector<Real>& d2);

	int LastIterations() const { return iterations_; }
	std::size_t NumBlocks() const { return pattern_.Blocks(); }
	const Mat3& Rotation(std::size_t i) const { return rot_[i]; }
	// what the GPU's textures hold: node i's support (its cell's nodes), the
	// shape functions' gradients there (2 per support node), its rest frame
	// [abar_1 abar_2 abar_3]^-1, its rest position, its cell's K (support x
	// support blocks, row-major; a copy, out of the packets below) and the
	// cells that hold it
	const std::vector<std::uint32_t>& Support(std::size_t i) const { return support_[i]; }
	const std::vector<Real>& Gradients(std::size_t i) const { return grad_[i]; }
	const Mat3& RestFrameInverse(std::size_t i) const { return rest_frame_inv_[i]; }
	const Vec3& Rest(std::size_t i) const { return rest_[i]; }
	std::vector<Mat3> CellStiffness(std::size_t i) const;
	struct Holder { std::uint32_t cell, place; };
	const std::vector<Holder>& Cells(std::size_t i) const { return cells_[i]; }

private:
	int columns_ = 0, rows_ = 0;
	Real spacing_ = 0;
	std::vector<std::vector<std::uint32_t>> support_;		// each node's support
	std::vector<std::vector<Real>> grad_;					// d Phi_J / d u, d v at the node, 2 per support node
	std::vector<Mat3> rest_frame_inv_;						// [abar_1 abar_2 abar_3]^-1 at each node
	std::vector<Vec3> rest_;
	std::vector<Mat3> rot_;
	BlockPattern pattern_;
	// Each cell's K (its support's ns x ns blocks, rest frame), all cells in
	// one array, cell i's from 9 cell_start_[i] on. Block (a, q) is block
	// number k = q nsp + a, nsp = ns rounded up to a multiple of 4 (the
	// blocks a >= ns are zero padding); the blocks go in packets of four,
	// element e (3 column + row, as Mat3's c[column].row) of block k at
	// 36 (k / 4) + 4 e + k % 4. So the loops over a cell's blocks (the step's
	// R K R^T, ElasticForces' rows a) run four blocks at a time over
	// contiguous values, which the compiler vectorises; the arithmetic per
	// block is unchanged.
	std::vector<Real> cell_k_;
	std::vector<std::size_t> cell_start_;			// cell i's first block, padding included (n + 1 of them)
	std::vector<std::uint32_t> cell_slot_;			// each block's place in the pattern, in the same order
	std::vector<Real> turned_;			// Step: a cell's c R K R^T, in its packets
	std::vector<Real> sum_;				// ElasticForces: a cell's K u, its x, y and z (nsp each)
	std::vector<Mat3> a_;			// the step's A
	std::vector<Vec3> f_, b_, v_, dv_, u_, r_, p_, w_, vel_, x0_;
	std::vector<std::vector<Holder>> cells_;
	Real residual_ = 0;
	// StepGpu's gathered sum for particle j: -sum_I R_I sum_q K (R^T (x_q - x_I) - (X_q - X_I)) (w null) or sum_I R_I sum_q K R^T w_q
	Vec3 Gather(const ParticleData& p, std::size_t j, const std::vector<Vec3>* w) const;
	PcgScratch pcg_;
	int iterations_ = 0;
	std::vector<OgcImplicitTerm> terms_;		// the self-contacts' terms of this step (#96)

	void UpdateRotations(const ParticleData& p);
};

}	// namespace opencloth
