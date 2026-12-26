// Last modified: 26 December 2026
// opencloth/list_meshless_fem.h: meshless FEM (opencloth/meshless_fem.h, #58)
// as the GPU computes it (#81, demos/common/gpu_meshless.h), operation for
// operation: its CPU twin, for the checks.
//
// The GPU has no mesh to walk and adds nothing into another particle's
// texel, so the phyxels' forces are gathered: each particle i keeps two
// index lists (demos/common/gpu_cloth.h's IndexLists),
//   neighbours(i)  its k nearest at rest, each (j, d_j) of its moving least
//                  squares (MeshlessFem::D), for its deformation gradient
//   holders(i)     the phyxels that have i among their neighbours, each
//                  (k, d_i of phyxel k's fit), in increasing k
// and a substep is MeshlessFem::Step's leapfrog, each force evaluation two
// passes (meshless/stress.frag, meshless/forces.frag):
//   1. each phyxel k: J_k = I + sum_neighbours (u_j - u_k) d_j^T, the
//      strain e = J^T J - I, sigma = C e, F_k = -2 V_k J_k sigma_k
//      - V_k k_v (det J_k - 1) cof J_k
//   2. each particle i: f_i = m_i g - (damping + mass_damping m_i) v_i
//      + F_i d_i + sum_holders F_k d_i(k) + the mouse; a_i = f_i / m_i
// then x' = x + h v + h^2/2 a0 (meshless/move.frag), the forces again at x',
// v' = v + h/2 (a0 + a1) and the obstacles (meshless/velocity.frag:
// collision/respond.glsl's push and velocity, the 0.1 scene's friction).
// The sums are the GPU's, in its order; MeshlessFem scatters each phyxel's
// forces into its neighbours instead, so the two differ by rounding only.
#pragma once

#include "opencloth/grid_explicit_euler.h"		// GridCollide
#include "opencloth/mass_spring.h"
#include "opencloth/meshless_fem.h"

#include <cstdint>
#include <vector>

namespace opencloth {

class ListMeshlessFem {
public:
	// a list's item: a particle and a vector
	struct Item { std::uint32_t index; Vec3 d; };
	// the material, as MeshlessFem's (Init copies them)
	Real young = Real(1.5e6), poisson = Real(0.4), volume_stiffness = Real(100.0), damping = Real(500.0), mass_damping = Real(0.0);
	Real friction = Real(0.2);		// the obstacles' (collision/respond.glsl's 0.1 scene model)

	// the lists and the rest shape of an initialised MeshlessFem (its particles p)
	void Init(const MeshlessFem& fem, const ParticleData& p);
	// one leapfrog substep of h, the obstacles after
	void Step(ParticleData& p, const Vec3& gravity, const MouseDrag& mouse, Real h, const GridCollide& collide);

	// what the GPU's textures hold
	const std::vector<std::vector<Item>>& Neighbours() const { return neighbours_; }
	const std::vector<std::vector<Item>>& Holders() const { return holders_; }
	const Vec3& Rest(std::size_t i) const { return rest_[i]; }
	Real Volume(std::size_t i) const { return volume_[i]; }
	const Vec3& Di(std::size_t i) const { return di_[i]; }

private:
	std::vector<std::vector<Item>> neighbours_, holders_;
	std::vector<Vec3> rest_, di_, a0_, a1_, x0_;
	std::vector<Real> volume_;
	std::vector<Mat3> stress_;		// F_k of pass 1
	// passes 1 and 2: the accelerations at the particles' positions and velocities now
	void Accelerations(const ParticleData& p, const Vec3& gravity, const MouseDrag& mouse, std::vector<Vec3>& a);
};

}	// namespace opencloth
