// Last modified: 22 December 2026
// opencloth/sbd.h: strain based dynamics (#61), after Mueller, Chentanez, Kim
// and Macklin, "Strain Based Dynamics" (SCA 2014), and M. M. Movania,
// "Simulating Soft Bodies Using Strain Based Dynamics", Game Engine Gems 3
// (2016), chapter 12.
//
// PBD keeps the cloth's edges at their rest lengths, so it controls stretch
// only along the edges. SBD constrains the entries of each element's strain
// tensor instead, in directions of the material's own: for a triangle (cloth)
// or a tetrahedron (soft body) with rest edges Q = [q1 - q0, ...] in its
// material frame and current edges P = [p1 - p0, ...],
//
//   F = P Q^-1 = [f_1 .. f_d],   S = F^T F   (S_ij = f_i . f_j),   d = 2 or 3
//
// and, with c_i the columns of Q^-1, dS_ij/dp_k = f_j c_i[k] + f_i c_j[k]
// (k = 1..d; p_0 gets minus their sum). The constraints, each projected as
// in PBD, dp_k = -k' C / (sum w |grad C|^2) w_k grad_k C:
//
//   stretch   C = |f_i| - s_i   (the paper's modification of S_ii - s_i^2,
//                                 solved in a single projection; s_i the rest
//                                 stretch, 1)
//   shear     C = S_ij / (|f_i| |f_j|)   (normalised: the cosine of the angle
//                                 between the material axes, so shear does not
//                                 fight stretch), or S_ij as first proposed
//   area      C = |f_1 x f_2| - 1   (triangles), volume C = det F - 1 (tetrahedra)
//
// each with its own stiffness k (0..1 a step, as PBD's), so a cloth can stretch
// more along its weft than its warp, or keep its area while it shears. A
// cloth's material frame has its first axis along 'warp' (projected into each
// triangle), the second across it in the triangle's plane; a tetrahedron's is
// the world's. Bending is PBD's triangle bending; the prediction, damping, the
// mouse and the ground are PBD's (opencloth/pbd.h).
//
// The Game Engine Gems 3 code used the first forms (S_ii - 1, S_ij) with a
// stiffness per iteration; 'normalized_shear = false' and 'modified_stretch =
// false' give them.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/pbd.h"
#include "opencloth/vec3.h"

#include <vector>

namespace opencloth {

// stiffness per step (0..1) of each strain mode: u, v, w the material axes
// (a cloth's warp and weft; w only for tetrahedra)
struct SbdStiffness {
	Real stretch_u = Real(1.0), stretch_v = Real(1.0), stretch_w = Real(1.0);
	Real shear_uv = Real(1.0), shear_uw = Real(1.0), shear_vw = Real(1.0);
	Real area = Real(0.0);			// triangles: area; tetrahedra: volume
	Real bend = Real(0.5);			// PBD's triangle bending
};

// one element: a triangle (corners = 3) or a tetrahedron (4)
struct SbdElement {
	int v[4];
	int corners;
	Vec3 c[3];		// the columns of Q^-1 (for a triangle, c[i].z = 0)
};

class SbdSolver {
public:
	int iterations = 10;
	// called after each iteration (not pbd's), with the predicted positions as they are:
	// a collision pass's predictive contacts (CollisionPass::Constrain, #34)
	std::function<void()> after_iteration;

	bool modified_stretch = true;	// C = |f_i| - 1 (else S_ii - 1)
	bool normalized_shear = true;	// C = S_ij / (|f_i| |f_j|) (else S_ij)
	PbdSolver pbd;					// the prediction, damping, bending, mouse and ground
	std::vector<SbdElement> elements;

	// the cloth's triangles (material frame along 'warp'), or with tetrahedra
	// the soft body's tetrahedra; PBD's triangle bending on the bending triples
	void Init(const Cloth& cloth, const SbdStiffness& k, const Vec3& warp = Vec3(1, 0, 0));
	// the stiffness of each mode per iteration, after a change of k or of the iterations
	void SetStiffness(const SbdStiffness& k);

	// gravity, damping and the predicted positions (PbdSolver::Predict)
	void Predict(ParticleData& p, Real dt, const Vec3Array* external = nullptr) { pbd.Predict(p, dt, external); }
	// the strain constraints, the bending, the mouse and the ground, 'iterations' times
	void Project(const ParticleData& p, const PbdMouse& mouse, const Ground& ground);
	// v = (predicted - x) / dt, x = predicted
	void Finish(ParticleData& p, Real dt) { pbd.Finish(p, dt); }
	Vec3Array& predicted() { return pbd.predicted; }

	// one element's constraints on the predicted positions (for the tests)
	void ProjectElement(const ParticleData& p, const SbdElement& e);
	// one element's F columns at positions x (x, y, z arrays), f[0..corners-2]
	static void Columns(const SbdElement& e, const Real* x, const Real* y, const Real* z, Vec3 f[3]);

private:
	Real k_stretch_[3] = { 0, 0, 0 }, k_shear_[3] = { 0, 0, 0 }, k_area_ = 0;	// per iteration
	void Solve(const ParticleData& p, const SbdElement& e, Real c, const Vec3* grad, Real k);
};

}	// namespace opencloth
