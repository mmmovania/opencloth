// Last modified: 29 December 2026
// opencloth/corotated_fem.h: corotated linear finite elements (#57), for
// soft bodies of tetrahedra (the 0.1 demo OpenCloth_CoRotated_Linear_FEM,
// after Erleben et al., "Physics-Based Animation", chapter 10) and for cloth
// of triangles (Etzmuss, Keckeisen and Strasser, "A Fast Finite Element
// Solution for Cloth Modelling", Pacific Graphics 2003), with one solver.
//
// Linear elasticity gives each element a constant stiffness K (3x3 blocks
// K_ij for its corners i, j) from Young's modulus and Poisson's ratio:
//
//     K_ij = A (lambda b_i b_j^T + mu b_j b_i^T + mu (b_i . b_j) I)
//
// with b_i the gradient of corner i's shape function in the element's rest
// frame and A its rest volume (area for a triangle). It is only right for
// small displacements: a rotated element looks deformed to it and fights the
// rotation. Corotation takes the element's rotation R out first: R from the
// polar decomposition of the deformation gradient F = Ds Dm^-1
// (PolarRotation, opencloth/energy.h), and the elastic force on corner i is
//
//     f_i = -R sum_j K_ij (R^T x_j - xr_j)      (xr: rest positions, own frame)
//         = -sum_j K'_ij x_j - f0_i,   K'_ij = R K_ij R^T,  f0_i = -R sum_j K_ij xr_j
//
// so a rigid rotation costs nothing ("stiffness warping", Mueller et al.
// 2002). A triangle's rest frame is its own plane: its K_ij are 2x2 (plane
// stress), R is 3x2, and K'_ij has no stiffness out of the plane; a cloth
// also gets springs between the ends of its bending triples (their clamped
// Hessians, opencloth/energy.h), as in the mass-spring methods.
//
// Each step is implicit Euler, linearised with K' held for the step, as in the
// 0.1 demo:
//
//     (M (1 + h alpha) + (h beta + h^2) K' - h D - h^2 J) v_new
//         = M v + h (f_ext - K' x - f0 + f_bend + f_plastic)
//
// alpha the mass damping (1/s), beta the stiffness damping (s), J and D the
// bending springs' and the mouse spring's Jacobians; solved with conjugate
// gradients (block Jacobi preconditioner) over the free particles; then
// x += h v. The tetrahedra can also be plastic (O'Brien et al. 2002, Mueller
// and Gross 2004, as the 0.1 demo): strain beyond 'yield' creeps into a
// plastic strain, at most 'max_plastic', that the element then keeps.
#pragma once

#include "opencloth/block_sparse.h"
#include "opencloth/cloth.h"
#include "opencloth/energy.h"
#include "opencloth/mass_spring.h"
#include "opencloth/ogc.h"
#include "opencloth/vec3.h"

#include <cstdint>
#include <vector>

namespace opencloth {

class CorotatedFem {
public:
	Real mass_damping = Real(1.0);			// alpha (1/s): a force -alpha m v
	Real stiffness_damping = Real(0.0);		// beta (s): a force -beta K' v
	bool stiffness_warping = true;			// false: plain linear elasticity (R = I)
	// with self_contacts (#96, OGC's contact model) the cloth's contacts with
	// itself are in the implicit step too (opencloth/ogc.h's implicit terms:
	// their push in b, their blocks in A beside the pattern's, OgcImplicitExtra)
	const OgcContactEnergy* self_contacts = nullptr;
	Real tolerance = Real(0.001);			// conjugate gradients stop when |r| < tolerance |b|
	int max_iterations = 100;
	// plasticity of tetrahedra (off by default; the 0.1 demo has it on)
	bool plasticity = false;
	Real yield = Real(0.04), creep = Real(0.2), max_plastic = Real(0.2);

	// A soft body: the tetrahedra of 'body' with Young's modulus (Pa) and
	// Poisson's ratio, at its current positions as rest shape.
	void InitTets(const Cloth& body, Real young, Real poisson);
	// A cloth: its triangles as membranes, Young's modulus times the thickness
	// (N/m) and Poisson's ratio (plane stress); bending springs of stiffness
	// ks_bend (N/m) and damping kd_bend (N s/m, negative) between the ends of
	// its bending triples. Rest shape: the current positions.
	void InitTriangles(const Cloth& cloth, Real young_thickness, Real poisson, Real ks_bend, Real kd_bend);

	// one implicit step of h: gravity (an acceleration) on the free particles,
	// the mouse spring and external forces (N, e.g. the wind of wind.h, taken
	// explicitly); fixed particles (inverse mass 0) do not move
	void Step(ParticleData& p, const Vec3& gravity, const MouseDrag& mouse, Real h, const Vec3Array* external = nullptr);

	// the elastic forces -K'x - f0 at the current positions (rotations
	// measured now), for tests and drawing
	void ElasticForces(const ParticleData& p, Vec3Array& f);
	// the corotated elastic energy 1/2 sum (R^T x - xr)^T K (R^T x - xr)
	Real ElasticEnergy(const ParticleData& p);

	// What a debug view draws for each element (#57): its corners, its
	// rotation R (from the polar decomposition, also with stiffness warping
	// off; a triangle's third column is zero), the size of its corotated strain
	// e = sym(R^T F) - I (Frobenius norm), the von Mises stress of the linear
	// stress lambda tr(e) I + 2 mu e (Pa; N/m for a membrane, in plane stress),
	// its plastic strain's size, its volume (area) over its rest volume (det F
	// for a tetrahedron, negative when it is inside out), and how far it has
	// turned from its rest orientation (radians).
	struct ElementState {
		int corners;
		std::uint32_t v[4];
		Mat3 rotation;
		Real strain, stress, plastic, volume_ratio, angle;
	};
	void ElementStates(const ParticleData& p, std::vector<ElementState>& out) const;

	int LastIterations() const { return iterations_; }
	std::size_t NumElements() const { return elements_.size(); }

private:
	struct Element {
		int n;						// corners: 3 (triangle) or 4 (tetrahedron)
		std::uint32_t v[4];
		Mat3 dm_inv;				// Dm^-1 (top-left 2x2 for a triangle)
		Vec3 rest[4];				// rest positions in the element's frame (z = 0 for a triangle)
		Mat3 k[4][4];				// K_ij (top-left 2x2 for a triangle)
		Vec3 krest[4];				// sum_j K_ij rest_j (constant: for f0)
		Vec3 b[4];					// shape function gradients
		Real size;					// rest volume or area
		Mat3 r;						// the rotation (two columns for a triangle)
		Mat3 frame;					// R without stiffness warping: I, or the triangle's rest frame
		Real plastic[6];
		std::uint32_t slot[4][4];	// K'_ij's place in the block matrix
	};
	std::vector<Element> elements_;
	Lame lame_;
	bool tets_ = true;
	// bending springs (cloth)
	std::vector<Spring> bend_;
	std::vector<std::uint32_t> bend_slot_;		// 4 per spring: (a,a), (a,b), (b,a), (b,b)
	// the block matrix, rows by particle (opencloth/block_sparse.h)
	BlockPattern pattern_;
	std::vector<Mat3> kmat_;		// K' of the elements
	std::vector<Mat3> dmat_;		// the system matrix A of the step
	std::vector<Vec3> f0_, rhs_, dv_, v_;
	PcgScratch pcg_;
	int iterations_ = 0;
	std::vector<OgcImplicitTerm> terms_;		// the self-contacts' terms of this step (#96)

	void AddElement(const std::uint32_t* v, int n, const ParticleData& p, Real young, Real poisson);
	void BuildPattern(std::size_t n);
	void UpdateRotations(const ParticleData& p);
	void Assemble(const ParticleData& p);
	void AddPlasticity(const ParticleData& p, Real h, std::vector<Vec3>& f);
};

}	// namespace opencloth
