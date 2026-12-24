// Last modified: 24 December 2026
// opencloth/grid_pd.h: projective dynamics (Liu, Bargteil, O'Brien and
// Kavan, "Fast Simulation of Mass-Spring Systems", SIGGRAPH Asia 2013;
// Bouaziz, Martin, Liu, Kavan and Pauly, "Projective Dynamics", SIGGRAPH
// 2014) on the grid as fragment shaders compute it, the global step by one
// Jacobi sweep an iteration with Chebyshev acceleration (Wang, "A Chebyshev
// Semi-Iterative Approach for Accelerating Projective and Position-based
// Dynamics", SIGGRAPH Asia 2015): the CPU version of the demo demos/pd_glsl
// (OpenCloth_PD_GLSL(GPGPU)) and of the apps' GPU PD (demos/common/gpu_pd.h,
// web/app/gpu_method.js), operation for operation, to check the GPU against;
// web/app/core.js has it in JavaScript. The CPU method is
// app/methods/pd_method.cpp (opencloth::PdSolver), which solves the global
// step exactly with a matrix factored once; both go to implicit Euler's step.
//
// The cloth is one or more grids of 'columns' x 'rows' particles one above
// the other (a particle's texel (i, j)). Its constraints are PdSolver's,
// either material:
//   springs   the grid's springs (structural, shear, bending; weight ks, a
//             kind of ks 0 none), projected to their rest lengths
//   strain    each triangle's deformation gradient projected to its nearest
//             rotation (weight 2 mu A; MakeGrid's triangles), and the bending
//             springs
// A step of h seconds:
//   1. y = x + (h / h_last) (x - x_prev) + h^2 (g + f_mouse / m) for a free
//      particle (the mouse a spring force, MouseSpring::Force, with the
//      velocity (x - x_prev) / h_last); a pinned particle stays, or follows
//      the mouse. x^0 = x^-1 = y
//   2. 'iterations' times, for each free particle i at once (pinned ones stay
//      at y), from the iterate x^k:
//        b_i   = sum over its springs   w (rest (x_i - x_l) / |x_i - x_l| - (y_i - y_l))
//              + sum over its triangles w sum_j c_i[j] (R_j - F(y)_j)
//        A_ii  = m_i / h^2 + sum over its springs w + sum over its triangles w |c_i|^2
//        x^_i  = y_i + (b_i - sum_{l != i} A_il (x^k_l - y_l)) / A_ii
//      (one Jacobi sweep of PdSolver's global step (M / h^2 + L)(x - y) = b, b
//      from the local step's projections at x^k; A_il = -w for a spring,
//      w c_i . c_l for a triangle), then from the 'chebyshev_delay'th
//      iteration on x^(k+1) = omega (x^ - x^(k-1)) + x^(k-1), PdSolver's omega
//      with the spectral radius rho (JacobiRadius(): a bound on the Jacobi
//      sweep's, from the masses, h and the weights, unless set)
//   3. the colliders
// The velocity is (x - x_prev) / h.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/grid_explicit_euler.h"		// GridCollide
#include "opencloth/interaction.h"
#include "opencloth/mass_spring.h"
#include "opencloth/vec3.h"

#include <vector>

namespace opencloth {

class GridPd {
public:
	int material = 0;					// 0 the springs, 1 the strain (triangles and the bending springs)
	SpringStiffness stiffness;			// the springs' ks (N/m; kd not used), as PD's: 500, 500, 600
	Real mu = 0;						// the strain's (N/m); Init() sets PD's, from Young's modulus 1000 N/m and Poisson's ratio 0.3
	Vec3 gravity = Vec3(0, -Real(9.81), 0);
	MouseSpring mouse;
	int iterations = 10;				// per step (substep): one local step and one Jacobi sweep each
	Real rho = 0;						// Chebyshev's spectral radius: 0 JacobiRadius(), < 0 none
	int chebyshev_delay = 4;			// iterations before it starts (PdSolver's)

	// the grids at rest (columns x rows a grid, 'layers' grids), spacing
	// metres between neighbours: the springs' rest lengths, each quad's two
	// triangles' Dm^-1 and areas from the positions
	void Init(const ParticleData& p, int columns, int rows, int layers, Real spacing);
	// go on from the particles' positions and velocities, as if the last step
	// had been h long (Init starts at rest)
	void Restart(const ParticleData& p, Real h);
	// one step of h seconds; drag: the dragged particle (-1: none) and the mouse
	void Step(ParticleData& p, Real h, int drag, const Vec3& target, const GridCollide& collide);

	// the springs' weight of each kind (structural, shear, bending): the
	// material's (the strain: the bending springs alone)
	Real SpringWeight(int kind) const;
	// the triangles' weight per area, 2 mu (0 for the springs)
	Real TriangleWeight() const { return material == 1 ? 2 * mu : Real(0); }
	// a bound on the Jacobi sweep's spectral radius (Gershgorin's: the largest
	// sum over a free particle's row of |A_il| / A_ii, at most 0.99) for a step of h
	Real JacobiRadius(const ParticleData& p, Real h) const;
	// the spectral radius used for a step of h (rho, or JacobiRadius if rho is 0)
	Real Radius(const ParticleData& p, Real h) const { return rho > 0 ? rho : rho < 0 ? Real(0) : JacobiRadius(p, h); }
	// Chebyshev's omega at iteration 'it' (k = it - delay), the last omega given
	static Real Omega(int it, int delay, Real rho, Real last);

	// what the GPU's textures hold, a particle (texel) each: Triangle(k, t):
	// Dm^-1 of the quad whose first corner is k, its triangle t
	// (dm[0][0], dm[0][1], dm[1][0], dm[1][1]; 0 if none); Area(k, t) its area
	const Real* Triangle(std::size_t k, int t) const { return &tri_[8 * k + 4 * std::size_t(t)]; }
	Real Area(std::size_t k, int t) const { return area_[2 * k + std::size_t(t)]; }
	const Real* Rest() const { return rest_; }
	int columns() const { return columns_; }
	int rows() const { return rows_; }

private:
	int columns_ = 0, rows_ = 0, layers_ = 1;
	Real rest_[3] = { 0, 0, 0 };
	Real last_h_ = 0;
	std::vector<Real> tri_, area_;
	std::vector<Vec3> start_, y_, prev_, next_;
	// particle i's Jacobi update x^_i from the iterate x (grid position ci, cj, layer)
	Vec3 Sweep(const ParticleData& p, const std::vector<Vec3>& x, int ci, int cj, int layer, Real h) const;
};

}	// namespace opencloth
