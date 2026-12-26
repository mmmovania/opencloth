// Last modified: 26 December 2026
// opencloth/list_corotated_fem.h: corotated linear FEM on a soft body's
// tetrahedra (opencloth/corotated_fem.h's InitTets, after Mueller et al.,
// "Stable Real-Time Deformations", SCA 2002, and Erleben et al.,
// "Physics-Based Animation", chapter 10) as the GPU computes it (#81,
// demos/common/gpu_implicit.h's CreateTets): its CPU twin, operation for
// operation, for the checks.
//
// The GPU adds nothing into another particle's texel, so each particle
// gathers its tetrahedra from an index list (demos/common/gpu_cloth.h's
// IndexLists): items (tet, corner), in increasing tet. A step of h solves
// CorotatedFem's system
//   (M (1 + h alpha) + (h beta + h^2) K') v' = M v + h f - h (df/dv) v
// with GPU Implicit Euler's passes (opencloth/grid_implicit_euler.h): the
// tets' rotations once a step (fem/tet_rotation.frag: R the nearest rotation
// of F = Ds Dm^-1, PolarRotation), then with
// K_oj = V (lambda b_o b_j^T + mu b_j b_o^T + mu (b_o . b_j) I)
//   f_o     = m g - R sum_j K_oj (R^T (x_j - x_0) - (X_j - X_0)) + the mouse
//   (A w)_o = m (1 + h alpha) w_o + (h beta + h^2) R sum_j K_oj R^T w_j - the mouse's block
// (fem/tetrahedra.glsl, in implicit_euler/b.frag and multiply.frag compiled
// with TETS), the GPU's plain conjugate gradients (GpuConjugateGradients: a
// fixed number of iterations), x' = x + h v' and the obstacles
// (implicit_euler/integrate.frag). CorotatedFem's sums are the same forces
// and blocks (sum_j K_oj = 0, so subtracting x_0 and X_0 changes nothing but
// the rounding); its conjugate gradients are preconditioned and stop early,
// so the two agree to the solver's tolerance.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/grid_explicit_euler.h"		// GridCollide
#include "opencloth/interaction.h"
#include "opencloth/vec3.h"

#include <cstdint>
#include <vector>

namespace opencloth {

class ListCorotatedFem {
public:
	// a list's item: tetrahedron 'tet', the particle its corner 'corner'
	struct Item { std::uint32_t tet; int corner; };
	Real young = Real(3e4), poisson = Real(0.33);		// the CPU Corotated FEM's soft beam
	Real mass_damping = Real(1.0);			// alpha (1/s)
	Real stiffness_damping = Real(0.0);		// beta (s)
	int iterations = 50;					// conjugate gradient iterations, always all of them
	Real tolerance = Real(0.001);			// an iteration changes nothing once |r| <= tolerance |b|
	Real friction = Real(0.2);				// the obstacles' (collision/respond.glsl's 0.1 scene model)
	MouseSpring mouse;

	// the tetrahedra of 'body' at its current positions as rest shape
	void Init(const Cloth& body);
	// one step of h: gravity on the free particles, the mouse spring pulling
	// particle 'drag' (-1: none) towards 'target', the obstacles after
	void Step(ParticleData& p, const Vec3& gravity, Real h, int drag, const Vec3& target, const GridCollide& collide);

	// what the GPU's textures hold
	std::size_t NumTets() const { return corners_.size() / 4; }
	const std::uint32_t* Corners(std::size_t t) const { return &corners_[4 * t]; }
	const Mat3& DmInverse(std::size_t t) const { return dm_inv_[t]; }
	Real Volume(std::size_t t) const { return volume_[t]; }
	const Vec3& Rest(std::size_t i) const { return rest_[i]; }
	const std::vector<std::vector<Item>>& Lists() const { return lists_; }
	Real Residual() const { return residual_; }		// |r| / |b| after the last step's iterations

private:
	std::vector<std::uint32_t> corners_;
	std::vector<Mat3> dm_inv_, rot_;
	std::vector<Real> volume_;
	std::vector<Vec3> rest_, b_, x_, r_, p_, u_, vel_, scratch_;
	std::vector<std::vector<Item>> lists_;
	Real residual_ = 0;
	// particle o's sum over its tets: -R sum_j K_oj (R^T (x_j - x_0) - (X_j - X_0))
	// (w null), or R sum_j K_oj R^T w_j
	Vec3 Tetrahedra(const ParticleData& p, std::size_t o, const std::vector<Vec3>* w) const;
};

}	// namespace opencloth
