// Last modified: 27 December 2026
// opencloth/energy.h: the elastic energies of the cloth (and of soft bodies),
// written once for every solver. Each energy E(x) of a few particles gives
//
//   E         the energy (J)
//   gradient  dE/dx_i for each of its particles (N; the force is -dE/dx_i)
//   Hessian   d2E/dx_i dx_j as 3x3 blocks (N/m), for implicit Euler, Newton
//             steps and Vertex Block Descent
//   C, dC/dx  a constraint form, for position based solvers (PBD, XPBD)
//
// so that a material written here works with every solver, and comparing two
// solvers compares the solvers, not two versions of the same spring.
//
// Distance energies. A spring and the triangle bending of PBD (Kelager et
// al. 2010) are the same energy on different combinations of points:
//
//   E = k/2 (|u| - rest)^2,   u = sum alpha_i x_i
//
//   spring            u = x_a - x_b                  alpha = (1, -1)
//   triangle bending  u = x_c - (x_a + x_b + x_c)/3  alpha = (-1/3, -1/3, 2/3)
//                     (keeps c at its rest distance from the triangle's centre)
//
// With n = u/|u| and C = |u| - rest, dE/dx_i = alpha_i k C n, and
// d2E/dx_i dx_j = alpha_i alpha_j K with
//
//   K = k (n n^T + (1 - rest/|u|) (I - n n^T)).
//
// Under compression (|u| < rest) the second term is negative and K is not
// positive definite; "clamped" drops it, as implicit Euler does, so that its
// matrix stays positive definite. The constraint form is C itself, with
// dC/dx_i = alpha_i n and compliance 1/k.
//
// Elements. A triangle (membrane) or a tetrahedron (volume) keeps its rest
// shape as Dm^-1, the inverse of its rest edge vectors in its own frame, and
// its rest area or volume A. The deformation gradient F = Ds Dm^-1 (Ds: the
// current edge vectors, 3 x 2 or 3 x 3) maps rest to current shape, and a
// material is an energy density Psi(F) per unit area or volume: E = A Psi(F).
// Here the material is St. Venant-Kirchhoff (StVK), with the Green strain
// G = (F^T F - I)/2:
//
//   Psi = mu G:G + lambda/2 tr(G)^2,   P = dPsi/dF = F (2 mu G + lambda tr(G) I)
//
// and the gradient for vertices 1.. is the columns of A P Dm^-T, for vertex 0
// minus their sum. The Hessian is exact (not positive definite under
// compression either). Corotated linear elasticity comes with #57, Neo-Hookean
// in 0.7. Any energy can also be used as a constraint, C = sqrt(2 E) with
// compliance 1 (EnergyConstraint), as XPBD does for finite elements.
//
// Damping is not an energy: each solver keeps its own (spring damping kd,
// air drag, PBD's velocity damping).
//
// References
//  [1] D. Baraff and A. Witkin, "Large Steps in Cloth Simulation", SIGGRAPH
//      1998, pp. 43-54: implicit Euler with the forces' Jacobian df/dx, the
//      Hessian of the energy with its sign changed.
//  [2] K.-J. Choi and H.-S. Ko, "Stable but Responsive Cloth", ACM
//      Transactions on Graphics 21(3) (SIGGRAPH 2002), pp. 604-611: a
//      spring's Jacobian; its term (1 - rest/|u|)(I - n n^T) makes the
//      implicit system indefinite under compression, and dropping it there
//      (the clamped Hessian) keeps it stable.
//  [3] M. Mueller, B. Heidelberger, M. Hennix and J. Ratcliff, "Position
//      Based Dynamics", Journal of Visual Communication and Image
//      Representation 18(2), 2007, pp. 109-118: constraints C(x) and their
//      gradients; the distance constraint C = |x_a - x_b| - rest.
//  [4] M. Kelager, S. Niebe and K. Erleben, "A Triangle Bending Constraint
//      Model for Position-Based Dynamics", VRIPHYS 2010, pp. 31-37: the
//      triangle bending constraint, u = x_c - (x_a + x_b + x_c)/3.
//  [5] E. Sifakis and J. Barbic, "FEM Simulation of 3D Deformable Solids: A
//      Practitioner's Guide to Theory, Discretization and Model Reduction",
//      SIGGRAPH 2012 Course, part one (Sifakis), sections 3 and 4: the
//      deformation gradient F = Ds Dm^-1, the Green strain, the StVK energy
//      density and its stress P, the forces -A P Dm^-T of a linear
//      tetrahedron (section 4.2), and the force differentials from dF that
//      give the Hessian.
//  [6] J. Bonet and R. D. Wood, "Nonlinear Continuum Mechanics for Finite
//      Element Analysis", 2nd edition, Cambridge University Press, 2008: the
//      St. Venant-Kirchhoff material and the Lame parameters from Young's
//      modulus and Poisson's ratio.
//  [7] P. Volino, N. Magnenat-Thalmann and F. Faure, "A Simple Approach to
//      Nonlinear Tensile Stiffness for Accurate Cloth Simulation", ACM
//      Transactions on Graphics 28(4), 2009, article 105: StVK membrane
//      elements for cloth, each triangle measured in its own plane.
//  [8] S. Timoshenko and J. N. Goodier, "Theory of Elasticity", 3rd edition,
//      McGraw-Hill, 1970: plane stress, from which the membrane's lambda
//      E nu / (1 - nu^2) = 2 mu lambda / (lambda + 2 mu).
//  [9] M. Macklin, M. Mueller and N. Chentanez, "XPBD: Position-Based
//      Simulation of Compliant Constrained Dynamics", Motion in Games (MIG)
//      2016: an energy U = 1/2 C^T alpha^-1 C as constraints with compliance
//      alpha, so C = sqrt(2 E) with alpha = 1 for any E >= 0.
// [10] M. Servin, C. Lacoursiere and N. Melin, "Interactive Simulation of
//      Elastic Deformable Materials", SIGRAD 2006, pp. 22-32: continuum
//      elasticity written as constraints with compliance.
// [11] M. Mueller, J. Dorsey, L. McMillan, R. Jagnow and B. Cutler, "Stable
//      Real-Time Deformations", Symposium on Computer Animation (SCA) 2002,
//      pp. 49-54: the element's rotation, and stiffness warping.
// [12] G. Irving, J. Teran and R. Fedkiw, "Invertible Finite Elements for
//      Robust Simulation of Large Deformation", SCA 2004, pp. 131-140: the
//      rotation of an inverted element from the singular value decomposition,
//      its smallest direction flipped.
// [13] A. H. Chen, Z. Liu, Y. Yang and C. Yuksel, "Vertex Block Descent",
//      ACM Transactions on Graphics 43(4) (SIGGRAPH 2024), article 116: one
//      vertex at a time, a Newton step on its own 3 x 3 Hessian block, made
//      positive semidefinite where the energy's is not.
#pragma once

#include "opencloth/real.h"
#include "opencloth/vec3.h"

namespace opencloth {

// ---------------------------------------------------------------- distance energies
// [1], [2], [3], [4] above.
// |u|, C = |u| - rest and n = u/|u|, for E = k/2 C^2 (n is not finite when u = 0)
struct DistanceTerm {
	Real length;
	Real c;
	Vec3 n;
};
inline DistanceTerm EvalDistance(const Vec3& u, Real rest) {
	DistanceTerm t;
	t.length = Length(u);
	t.c = t.length - rest;
	t.n = u / t.length;
	return t;
}
inline Real DistanceEnergy(const Vec3& u, Real rest, Real k) {
	const Real c = Length(u) - rest;
	return Real(0.5) * k * c * c;
}
// d2E/du2 = k (n n^T + (1 - rest/|u|) (I - n n^T)) [1]; clamped: the second
// term only when stretched [2]. Zero when |u| < 1e-6. Inline: VBD calls it
// for every spring of every vertex it updates (#89).
inline Mat3 DistanceHessian(const Vec3& u, Real rest, Real k, bool clamped) {
	const Real l = Length(u);
	if (l < Real(1e-6))
		return Mat3(Real(0.0));
	const Vec3 nrm = u / l;
	const Mat3 nnt = OuterProduct(nrm, nrm);
	Real t = Real(1.0) - rest / l;
	if (clamped && t < Real(0.0))
		t = Real(0.0);
	return k * (nnt + t * (Mat3(Real(1.0)) - nnt));
}

// a spring between a and b: E = ks/2 (|a - b| - rest)^2
inline Real SpringEnergy(const Vec3& a, const Vec3& b, Real rest, Real ks) { return DistanceEnergy(a - b, rest, ks); }
void SpringGradient(const Vec3& a, const Vec3& b, Real rest, Real ks, Vec3 g[2]);
// h[i][j] = d2E/dx_i dx_j: h[0][0] = h[1][1] = K, h[0][1] = h[1][0] = -K
void SpringHessian(const Vec3& a, const Vec3& b, Real rest, Real ks, bool clamped, Mat3 h[2][2]);

// triangle bending [4] on the triple (a, b, c), c the middle
// particle: u = c - (a + b + c)/3, E = k/2 (|u| - rest)^2
inline Vec3 BendingVector(const Vec3& a, const Vec3& b, const Vec3& c) { return c - (a + b + c) / Real(3.0); }
inline Real BendingEnergy(const Vec3& a, const Vec3& b, const Vec3& c, Real rest, Real k) {
	return DistanceEnergy(BendingVector(a, b, c), rest, k);
}
void BendingGradient(const Vec3& a, const Vec3& b, const Vec3& c, Real rest, Real k, Vec3 g[3]);
void BendingHessian(const Vec3& a, const Vec3& b, const Vec3& c, Real rest, Real k, bool clamped, Mat3 h[3][3]);
// the constraint C = |u| - rest and dC/da, dC/db, dC/dc; false if u = 0
bool EvalBendingConstraint(const Vec3& a, const Vec3& b, const Vec3& c, Real rest, Real& value, Vec3 g[3]);

// ---------------------------------------------------------------- elements
// [5], [6], [7], [8] above.
// Lame parameters (Pa for a volume, N/m for a membrane)
struct Lame {
	Real mu, lambda;
};
// from Young's modulus (Pa) and Poisson's ratio, for a volume [6]:
// mu = E / (2 (1 + nu)), lambda = E nu / ((1 + nu)(1 - 2 nu))
Lame LameFromYoung(Real young, Real poisson);
// for a membrane in plane stress: 'young' is Young's modulus times the
// thickness (N/m); lambda becomes 2 mu lambda / (lambda + 2 mu) = E nu / (1 - nu^2) [8]
Lame MembraneLameFromYoung(Real young, Real poisson);

// a triangle's rest shape in its own plane [7]: Dm = [[|e1|, e2.t], [0, e2.b]]
// (e1 = x1 - x0, e2 = x2 - x0, t along e1, b normal to it in the plane)
struct TriangleRest {
	Real dm_inv[2][2];	// [row][column]
	Real area;
};
// false for a degenerate triangle
bool MakeTriangleRest(const Vec3& x0, const Vec3& x1, const Vec3& x2, TriangleRest& rest);
// F = Ds Dm^-1 [5], 3 x 2, as its two columns
void DeformationGradient(const TriangleRest& rest, const Vec3 x[3], Vec3 f[2]);

// a tetrahedron's rest shape: Dm = [x1 - x0, x2 - x0, x3 - x0]
struct TetRest {
	Mat3 dm_inv;
	Real volume;
};
// false unless the volume is positive (x3 on the side of the triangle
// x0 x1 x2 that its normal (x1 - x0) x (x2 - x0) points to)
bool MakeTetRest(const Vec3& x0, const Vec3& x1, const Vec3& x2, const Vec3& x3, TetRest& rest);
Mat3 DeformationGradient(const TetRest& rest, const Vec3 x[4]);

// St. Venant-Kirchhoff [5], [6]: E = A (mu G:G + lambda/2 tr(G)^2)
Real StvkEnergy(const TriangleRest& rest, const Lame& m, const Vec3 x[3]);
void StvkGradient(const TriangleRest& rest, const Lame& m, const Vec3 x[3], Vec3 g[3]);
void StvkHessian(const TriangleRest& rest, const Lame& m, const Vec3 x[3], Mat3 h[3][3]);
Real StvkEnergy(const TetRest& rest, const Lame& m, const Vec3 x[4]);
void StvkGradient(const TetRest& rest, const Lame& m, const Vec3 x[4], Vec3 g[4]);
void StvkHessian(const TetRest& rest, const Lame& m, const Vec3 x[4], Mat3 h[4][4]);
// one vertex v's gradient g and its own Hessian block h = d2E/dx_v^2, without
// the other blocks: what Vertex Block Descent [13] needs for each vertex. With
// dx (a displacement of each vertex) and the two outputs, also the damping of
// [13]'s Rayleigh form on the relative motion: the material part of the
// Hessian (the stress's change from the strain's, without the term of the
// stress already there; positive semidefinite), its row times dx (damp_dx)
// and its own block (damp_block). It damps the element's deformation only:
// a rigid motion has no strain rate.
void StvkVertex(const TriangleRest& rest, const Lame& m, const Vec3 x[3], int v, Vec3& g, Mat3& h, const Vec3* dx = nullptr,
                Vec3* damp_dx = nullptr, Mat3* damp_block = nullptr);
void StvkVertex(const TetRest& rest, const Lame& m, const Vec3 x[4], int v, Vec3& g, Mat3& h, const Vec3* dx = nullptr,
                Vec3* damp_dx = nullptr, Mat3* damp_block = nullptr);

// ---------------------------------------------------------------- rotations
// [11], [12]: the rotation R of the polar decomposition F = R S (S symmetric),
// from the eigenvectors V of F^T F and the singular values: R = U V^T with
// U's columns F v_i / sigma_i. Always a proper rotation (det R = +1): for an
// inverted element (det F < 0) the direction of the smallest singular value
// is flipped, as Irving et al. do, so the element is pushed back out instead
// of being kept inside out. A degenerate F (a flat element) still gives a
// rotation. Used by the corotated finite elements (opencloth/corotated_fem.h).
Mat3 PolarRotation(const Mat3& f);
// the same for a triangle's 3 x 2 F (as its two columns): R is 3 x 2 with
// orthonormal columns, F = R S with S 2 x 2 symmetric
void PolarRotation(const Vec3 f[2], Vec3 r[2]);

// the nearest positive semidefinite matrix to a 3 x 3 Hessian block (made
// symmetric): its negative eigenvalues set to 0 [13]. A positive definite
// block is returned as it is.
Mat3 ProjectPositiveSemidefinite(const Mat3& h);

// ---------------------------------------------------------------- energies as constraints
// [9], [10]: C = sqrt(2 E), dC/dx_i = (dE/dx_i) / C, so that k/2 C^2 with k = 1 is E;
// false when E is 0 (C is then 0 and its gradient undefined)
bool EnergyConstraint(Real energy, const Vec3* gradient, int count, Real& value, Vec3* c_gradient);

}	// namespace opencloth
