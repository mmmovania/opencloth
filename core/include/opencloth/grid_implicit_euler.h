// Last modified: 16 December 2026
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
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/interaction.h"
#include "opencloth/mass_spring.h"
#include "opencloth/vec3.h"

#include <functional>
#include <vector>

namespace opencloth {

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

	// a cloth of (quads + 1)^2 particles at rest, spacing metres apart
	void Init(const ParticleData& p, int quads, Real spacing);
	typedef std::function<void(Real* x, Real* y, Real* z, std::size_t n)> Collide;
	// one step of h seconds (velocities in p.vx, p.vy, p.vz); drag: the dragged
	// particle (-1: none) and the mouse
	void Step(ParticleData& p, Real h, int drag, const Vec3& target, const Collide& collide);

	int side() const { return side_; }
	const Real* rest() const { return rest_; }
	Real ks(int kind) const { return kind == 0 ? stiffness.ks_struct : kind == 1 ? stiffness.ks_shear : stiffness.ks_bend; }
	Real kd(int kind) const { return kind == 0 ? stiffness.kd_struct : kind == 1 ? stiffness.kd_shear : stiffness.kd_bend; }
	// the residual |r| / |b| after the last step's iterations
	Real residual() const { return residual_; }

private:
	int side_ = 0;
	Real rest_[3] = { 0, 0, 0 };
	Real residual_ = 0;
	std::vector<Vec3> b_, x_, r_, p_, u_, next_, vel_;
	// y = A w, from the positions of p and the step h
	void MultiplyA(const ParticleData& p, Real h, int drag, const Vec3& target, const std::vector<Vec3>& w,
	               std::vector<Vec3>& y) const;
};

}	// namespace opencloth
