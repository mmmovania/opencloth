// Last modified: 31 December 2026
// opencloth/grid_implicit_euler.h: implicit (backward) Euler for the
// mass-spring cloth as fragment shaders compute it, after J. Rodriguez-Navarro
// and A. Susin, "Non structured meshes for Cloth GPU simulation using FEM",
// VRIPHYS 2006 (their GPU implicit Euler and conjugate gradients, here with
// Baraff and Witkin's springs instead of their finite elements). This is the
// CPU version of the demo demos/implicit_glsl and of the apps' GPU Implicit
// Euler methods (demos/common/gpu_implicit.h, web/app/gpu_method.js),
// operation for operation, to check the GPU against; web/app/core.js has it
// in JavaScript.
//
// The cloth is a grid of side x side particles (MakeGrid), particle j * side + i
// at column i, row j, with the 12 springs of each particle to its structural,
// shear and bending neighbours on the grid (the springs of MakeSprings). A
// step of h seconds solves, as opencloth::ImplicitEuler does,
//   A v' = b,  A = M - h df/dv - h^2 df/dx,  b = M v + h f - h (df/dv) v
// with the force derivatives of each spring (df/dx keeps only its part along
// the spring when it is compressed) and of the mouse spring. A is never
// stored: every product A p sums the 3x3 blocks of a particle's springs,
// computed again from the positions, as a fragment shader would.
//
// The conjugate gradients are the paper's (section 4.1): one product u = A p,
// then the four dot products r.r, p.u, r.u and u.u together (one reduction on
// the GPU), alpha = r.r / p.u, the new r.r = r.r - 2 alpha r.u + alpha^2 u.u,
// beta = new r.r / r.r, and x, r and p updated together (one pass writing
// three textures). A fixed number of iterations, as the GPU cannot stop
// without reading back; once r.r <= tolerance^2 b.b an iteration changes
// nothing, so the result is that of the usual early stop.
//
// Then x' = x + h v'; a pinned particle stays, or follows the mouse when it is
// dragged. The colliders follow, in the same pass on the GPU (pushed out, the
// velocity loses its part into the surface and 'friction' of the rest), then
// strain limiting: 'strain_passes' Jacobi passes as in
// opencloth::GridSpringVerlet, with the velocity changed by the correction / h
// as in opencloth::LimitStrain. With 2 substeps the cloth lands hard on the
// ellipsoid; one Jacobi pass leaves the springs stretched by it and gained the
// cloth 5 J in the stability test, 4 passes about 1 J, like the Gauss-Seidel
// sweep of the CPU implicit Euler.
//
// With 'fem', GPU Corotated FEM (#52): the cloth's triangles (MakeGrid's
// alternating diagonals) are corotated linear membranes as
// opencloth::CorotatedFem's (Etzmuss, Keckeisen and Strasser, Pacific
// Graphics 2003; on the GPU as Rodriguez-Navarro and Susin 2006), and of the
// springs only the bending ones remain. Each triangle's rotation R (3 x 2,
// the polar decomposition of F, opencloth::PolarRotation) is found once a
// step from the positions at its start, at the quad's first corner; then
// with K_ij = area (lambda b_i b_j^T + mu b_j b_i^T + mu (b_i . b_j) I) (2 x 2,
// b the shape functions' gradients from Dm^-1, xr the rest corners in the
// triangle's own frame) a particle o gets from each of its triangles
//   f_o   = -R sum_j K_oj (R^T (x_j - x_0) - xr_j)
//   (A w)_o += (h beta + h^2) R sum_j K_oj R^T w_j
// and A's diagonal M (1 + h alpha) (alpha 'mass_damping', beta
// 'stiffness_damping'), as CorotatedFem's step; no strain limiting. The
// solver is the plain conjugate gradients above (CorotatedFem's are
// preconditioned).
//
// With 'esic', GPU ESIC (#99): inextensible cloth by fast projection, as
// opencloth::FastProjectionSolver (Goldenthal et al., "Efficient Simulation
// of Inextensible Cloth", SIGGRAPH 2007). The structural springs are
// constraints, C = |x_b - x_a|^2 / L - L (L = l (1 + esic_strain)); the
// shear and bending springs take the implicit step above (its ks and kd of
// the structural kind 0), giving v~ and x_0 = x + h v~ (a pinned particle
// stays, or follows the mouse). Then 'newton_iterations' times, at x_j:
//   (dC W dC^T + r D) y = C(x_j)   by 'projection_iterations' conjugate gradients
//                             (no change once |r| <= projection_tolerance |C|;
//                             r D esic_regularization times the diagonal)
//   x_j+1 = x_j - W dC^T y    (W = M^-1, 0 for a pinned particle)
// each edge's unknown at its lower corner, (the right edge's, the edge up's)
// in a particle's x and y, and the product (dC W dC^T) w as two gathers (g =
// W dC^T w at each particle from its four edges; then each edge's
// dC . (g_b - g_a)), the matrix never stored. Then v = (x_j - x) / h, x +=
// h v, the colliders; no strain limiting. Where the CPU's solver halves a
// step that does not converge and backtracks within an iteration, the GPU
// cannot (it reads nothing back): a fixed number of each, and
// MaxEsicStrain() says how far the last step got.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/energy.h"
#include "opencloth/interaction.h"
#include "opencloth/mass_spring.h"
#include "opencloth/vec3.h"

#include <functional>
#include <vector>

namespace opencloth {

// The GPU's conjugate gradients (shaders/linear_algebra/cg_start.frag and
// cg_update.frag, demos/common/gpu_implicit.h), operation for operation, for
// the GPU's CPU twins: from x (the starting guess), r = b - A x, p = r, then
// 'iterations' times u = A p, the four dot products r.r, p.u, r.u, u.u in one
// reduction, alpha = r.r / p.u, the next r.r from them (no second reduction),
// x += alpha p, r -= alpha u, p = r + beta p; an iteration once r.r <=
// tolerance^2 b.b (or p.u <= 0) changes nothing, as the GPU's passes. Returns
// |r| / |b|; multiply(w, y) puts A w into y.
Real GpuConjugateGradients(const std::vector<Vec3>& b, std::vector<Vec3>& x, std::vector<Vec3>& r, std::vector<Vec3>& p,
                           std::vector<Vec3>& u, int iterations, Real tolerance,
                           const std::function<void(const std::vector<Vec3>&, std::vector<Vec3>&)>& multiply);
// The GPU's mouse spring block (implicit_euler/springs.glsl's
// MouseBlockTimes): (h kv + h^2 kx) w at x, kv and kx MouseJacobians'.
Vec3 MouseBlockTimes(const MouseSpring& s, const Vec3& x, const Vec3& target, Real h, const Vec3& w);

class GridImplicitEuler {
public:
	SpringStiffness stiffness = { Real(500), -Real(2), Real(500), -Real(2), Real(600), -Real(2) };
	ForceParams forces = { Vec3(0, -Real(9.81), 0), Real(0) };
	MouseSpring mouse;
	int iterations = 50;				// conjugate gradient iterations, always all of them
	Real tolerance = Real(0.001);		// an iteration changes nothing once |r| <= tolerance |b|
	bool strain_limit = true;
	Real max_stretch = Real(1.1);
	int strain_passes = 4;				// Jacobi passes of strain limiting
	Real friction = Real(0.2);
	// GPU Corotated FEM (#52): the triangles corotated membranes, the bending springs alone
	bool fem = false;
	Real young = Real(1000), poisson = Real(0.3);		// Young's modulus x thickness (N/m), Poisson's ratio (plane stress)
	Real mass_damping = Real(0.5), stiffness_damping = Real(0);		// alpha (1/s), beta (s)
	// GPU ESIC (#99): the structural edges as fast projection's constraints
	bool esic = false;
	Real esic_strain = 0;					// the permissible strain e: each edge held at l (1 + e)
	int newton_iterations = 4;				// projections a step, always all of them
	int projection_iterations = 30;			// conjugate gradients a projection, always all of them
	Real projection_tolerance = Real(1e-4);	// an iteration changes nothing once |r| <= this |C|
	// the system's regularisation, a fraction of its diagonal added to it
	// (dC W dC^T + r diag) y = C: the taut row between the 0.1 scene's
	// corners makes it singular (the paper's case Q3), and in float the GPU's
	// solve then drifted from the CPU's
	Real esic_regularization = Real(1e-2);

	// a cloth of (quads + 1)^2 particles at rest, spacing metres apart
	void Init(const ParticleData& p, int quads, Real spacing);
	typedef std::function<void(Real* x, Real* y, Real* z, std::size_t n)> Collide;
	// one step of h seconds (velocities in p.vx, p.vy, p.vz); drag: the dragged
	// particle (-1: none) and the mouse
	void Step(ParticleData& p, Real h, int drag, const Vec3& target, const Collide& collide);

	int side() const { return side_; }
	const Real* rest() const { return rest_; }
	// a kind of spring's stiffness and damping (with 'fem', the bending springs alone)
	// ('esic': the structural edges are constraints, not springs)
	Real ks(int kind) const { return (fem && kind < 2) || (esic && kind == 0) ? Real(0) : kind == 0 ? stiffness.ks_struct : kind == 1 ? stiffness.ks_shear : stiffness.ks_bend; }
	Real kd(int kind) const { return (fem && kind < 2) || (esic && kind == 0) ? Real(0) : kind == 0 ? stiffness.kd_struct : kind == 1 ? stiffness.kd_shear : stiffness.kd_bend; }
	// 'esic': the edges' held length L = l (1 + esic_strain), and the largest
	// strain |len - L| / L of a structural edge after the last step
	Real EsicLength() const { return rest_[0] * (1 + esic_strain); }
	Real MaxEsicStrain() const { return esic_worst_; }
	// 'fem': the membranes' Lame parameters (MembraneLameFromYoung), and what
	// the GPU's textures hold (as GridPd's: opencloth/grid_triangles.h)
	Lame lame() const { return MembraneLameFromYoung(young, poisson); }
	const Real* Triangle(std::size_t k, int t) const { return &tri_[8 * k + 4 * std::size_t(t)]; }
	Real Area(std::size_t k, int t) const { return area_[2 * k + std::size_t(t)]; }
	// the residual |r| / |b| after the last step's iterations
	Real residual() const { return residual_; }

private:
	int side_ = 0;
	Real rest_[3] = { 0, 0, 0 };
	Real residual_ = 0, esic_worst_ = 0;
	std::vector<Vec3> b_, x_, r_, p_, u_, next_, vel_, g_;
	// 'fem': each quad's triangles' rest shape, and their rotations this step (2 columns each)
	std::vector<Real> tri_, area_;
	std::vector<Vec3> rot_;		// rot_[4 k + 2 t + c]: column c of triangle t of the quad at first corner k
	// 'fem': particle i's membrane force (wanted 0: the product (A w)_i's
	// membrane part, of w)
	Vec3 Membranes(const ParticleData& p, std::size_t i, const std::vector<Vec3>* w) const;
	// y = A w, from the positions of p and the step h
	void MultiplyA(const ParticleData& p, Real h, int drag, const Vec3& target, const std::vector<Vec3>& w,
	               std::vector<Vec3>& y) const;
	// 'esic' at positions x: each edge's C into c (esic/constraints.frag); g =
	// W dC^T w at each particle (esic/gather.frag); y = dC g per edge
	// (esic/multiply.frag); the projection of x (in place)
	void EsicConstraints(const std::vector<Vec3>& x, std::vector<Vec3>& c) const;
	void EsicGather(const ParticleData& p, const std::vector<Vec3>& x, const std::vector<Vec3>& w, std::vector<Vec3>& g) const;
	void EsicMultiply(const std::vector<Vec3>& x, const std::vector<Vec3>& g, const std::vector<Vec3>& w, std::vector<Vec3>& y) const;
	std::vector<Real> inv_mass_;
	void EsicProject(const ParticleData& p, std::vector<Vec3>& x);
};

}	// namespace opencloth
