// Last modified: 26 December 2026
// opencloth/meshless_fem.h: meshless finite elements (#58), after Mueller,
// Keiser, Nealen, Pauly, Gross and Alexa, "Point Based Animation of Elastic,
// Plastic and Melting Objects", Symposium on Computer Animation 2004, and
// Gross and Pfister (eds.), "Point-Based Graphics", chapter 7, as in the 0.1
// demo OpenCloth_MeshlessFEM.
//
// The body is a cloud of points ("phyxels") with no mesh. Each phyxel i takes
// its k nearest neighbours j at rest (k = 10), with x_ij = X_j - X_i:
//
//   r_i     the mean distance to them, h_i = 3 r_i the kernel's support
//   w_ij    = 315 / (64 pi h_i^9) (h_i^2 - |x_ij|^2)^3      (the poly6 kernel)
//   m_i     = s r_i^3 rho, s = the mean of 1 / sum_j r_j^3 w_ij (so that the
//             density estimate below comes out near rho)
//   rho_i   = sum_j m_j w_ij,   V_i = m_i / rho_i
//   A_i     = sum_j x_ij x_ij^T w_ij  (the moment matrix), d_j = A_i^-1 x_ij w_ij,
//             d_i = -sum_j d_j
//
// The displacements u = x - X are fitted by moving least squares around each
// phyxel, which gives its deformation gradient
//
//   J_i = I + sum_j (u_j - u_i) d_j^T
//
// the strain e = J^T J - I (Green's, doubled, as the paper writes it), the
// stress sigma = C e (isotropic, Young's modulus and Poisson's ratio), and
// the forces on the phyxel and its neighbours
//
//   F_e = -2 V_i J_i sigma_i,   F_v = -V_i k_v (det J_i - 1) cof J_i
//   f_j += (F_e + F_v) d_j,     f_i += (F_e + F_v) d_i
//
// F_v pushes the volume back (k_v, "volume conservation"); cof J is the
// gradient of det J (the 0.1 demo used its transpose, which is wrong once a
// phyxel turns; in its scene both stay within 4 micrometres of it). Time stepping is
// leapfrog (velocity Verlet) with the forces evaluated before and after the
// position update, as the 0.1 demo does.
//
// The masses and volumes: with ten neighbours the density estimate rho_i
// comes out near rho, but the masses do not add up to the body's: the 0.1
// demo's block of 4 m^3 at 1000 kg/m^3 weighs 34 t, not 4 t, and its
// phyxels' volumes add up to 36 m^3. It sags as a block of the right weight
// would (its weight and its stiffness are too large by the same factor), but
// it is too heavy to push around. total_mass > 0 scales the masses and the
// volumes by the same factor, so that the body weighs what it should and
// still sags the same.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/mass_spring.h"
#include "opencloth/vec3.h"

#include <cstdint>
#include <vector>

namespace opencloth {

// The k nearest particles to each (by brute force, O(n^2)), nearest first.
// Particles at the same distance are taken in the order of their indices.
// On a lattice many are at the same distance, so which ones are taken is a
// choice: the 0.1 demo took them in whatever order std::sort left them.
std::vector<std::vector<std::uint32_t>> NearestNeighbours(const ParticleData& p, int k);

// sigma = C e for an isotropic material (Young's modulus, Poisson's ratio),
// e symmetric, as the 0.1 demo's D: shared with the GPU's twin
// (opencloth/list_meshless_fem.h)
Mat3 IsotropicStress(const Mat3& e, Real young, Real poisson);

class MeshlessFem {
public:
	Real young = Real(1.5e6);		// Pa
	Real poisson = Real(0.4);
	Real volume_stiffness = Real(100.0);	// k_v
	Real damping = Real(500.0);		// N s/m on every phyxel (the 0.1 demo's)
	Real mass_damping = Real(0.0);	// 1/s: a force -mass_damping m v

	// The phyxels at the particles' current positions (the rest shape), with
	// the k nearest each (NearestNeighbours) and the material density
	// (kg/m^3). Sets the particles' masses (fixed particles keep inverse mass
	// 0); total_mass > 0 scales them to that total.
	void Init(ParticleData& p, Real density, int k = 10, Real total_mass = 0);
	// the same with each phyxel's neighbours given
	void Init(ParticleData& p, Real density, const std::vector<std::vector<std::uint32_t>>& neighbours, Real total_mass = 0);

	// One leapfrog step of h: gravity (an acceleration) on the free particles,
	// the mouse spring and external forces (N, e.g. the wind of wind.h; the
	// same at both force evaluations); fixed particles do not move.
	void Step(ParticleData& p, const Vec3& gravity, const MouseDrag& mouse, Real h, const Vec3Array* external = nullptr);

	// The fastest rates of the body at p, for its stable step: the largest
	// damping rate per kg (damping / m + mass_damping) and the largest
	// eigenvalue w^2 of M^-1 K, K the Jacobian of the elastic and volume
	// forces, found by power iteration with K v from a forward difference of
	// the forces (the phyxels have no explicit Jacobian). Leapfrog is stable
	// below the step SemiImplicitStableStep(rates) gives (mass_spring.h),
	// h w <= 2 without damping. The forces are nonlinear: a deformed or
	// squeezed body is stiffer than at rest, so the apps keep a margin and
	// take it again when the material changes.
	SpringRates Rates(const ParticleData& p, int iterations = 40);

	// What a debug view draws for each phyxel: its deformation gradient J, its
	// rotation (polar decomposition of J), the size of its Green strain
	// (J^T J - I)/2, the von Mises stress of sigma = C (J^T J - I) (Pa), det J
	// (its volume over its rest volume), and how far it has turned (radians).
	struct PhyxelState {
		Mat3 jacobian, rotation;
		Real strain, stress, volume_ratio, angle;
	};
	void PhyxelStates(const ParticleData& p, std::vector<PhyxelState>& out) const;

	// each phyxel's neighbours, for drawing them
	const std::vector<std::uint32_t>& Neighbours(std::size_t i) const { return neighbours_[i]; }
	// the rest shape and the moving least squares' vectors, for the GPU's
	// twin: phyxel i's rest position, d_j of its m-th neighbour, its own d_i
	const Vec3& Rest(std::size_t i) const { return rest_[i]; }
	const Vec3& D(std::size_t i, std::size_t m) const { return d_[i][m]; }
	const Vec3& Di(std::size_t i) const { return di_[i]; }
	std::size_t NumPhyxels() const { return rest_.size(); }
	Real Volume(std::size_t i) const { return volume_[i]; }

private:
	std::vector<Vec3> rest_;
	std::vector<std::vector<std::uint32_t>> neighbours_;
	std::vector<std::vector<Real>> weight_;
	std::vector<std::vector<Vec3>> d_;		// d_j per neighbour
	std::vector<Vec3> di_;
	std::vector<Real> volume_;
	std::vector<Vec3> force_, acc0_;
	Real spacing_ = 1;					// the mean distance to the neighbours, for Rates()

	Mat3 Jacobian(const ParticleData& p, std::size_t i) const;
	void Forces(const ParticleData& p, const Vec3& gravity, const MouseDrag& mouse, const Vec3Array* external);
};

}	// namespace opencloth
