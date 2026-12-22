// Last modified: 22 December 2026
// opencloth/sbd.cpp: see opencloth/sbd.h. Equation numbers are those of
// Mueller et al. 2014.
#include "opencloth/sbd.h"

#include <cmath>

namespace opencloth {

namespace {
inline Vec3 At(const Real* x, const Real* y, const Real* z, int i) { return Vec3(x[i], y[i], z[i]); }
inline Real Comp(const Vec3& v, int k) { return k == 0 ? v.x : (k == 1 ? v.y : v.z); }
const Real kTiny = Real(1e-12);
}	// namespace

void SbdSolver::Init(const Cloth& cloth, const SbdStiffness& k, const Vec3& warp) {
	const ParticleData& p = cloth.particles;
	pbd.iterations = 1;			// Project() runs the iterations itself
	pbd.Init(cloth, Real(1.0), k.bend);
	pbd.distance.clear();		// the strain constraints take the edges' place
	elements.clear();
	const Real* x = p.x.data();
	const Real* y = p.y.data();
	const Real* z = p.z.data();
	if (cloth.num_tets() > 0) {
		// tetrahedra: the material frame is the world's, Q the rest edges (Eq. 6)
		for (std::size_t t = 0; t < cloth.num_tets(); t++) {
			SbdElement e;
			e.corners = 4;
			for (int c = 0; c < 4; c++) e.v[c] = int(cloth.tets[4 * t + std::size_t(c)]);
			const Vec3 p0 = At(x, y, z, e.v[0]);
			const Mat3 q(At(x, y, z, e.v[1]) - p0, At(x, y, z, e.v[2]) - p0, At(x, y, z, e.v[3]) - p0);
			if (!(std::fabs(Determinant(q)) > kTiny)) continue;
			const Mat3 qi = Inverse(q);
			for (int i = 0; i < 3; i++) e.c[i] = qi.c[i];		// column i of Q^-1
			elements.push_back(e);
		}
	} else {
		// triangles: a 2D material frame in each triangle's plane, its first axis
		// along the warp (the paper's appendix, Eqs. 37 and 38, with the warp in
		// place of the texture's u direction)
		for (std::size_t t = 0; t < cloth.num_triangles(); t++) {
			SbdElement e;
			e.corners = 3;
			e.v[3] = -1;
			for (int c = 0; c < 3; c++) e.v[c] = int(cloth.triangles[3 * t + std::size_t(c)]);
			const Vec3 p0 = At(x, y, z, e.v[0]);
			const Vec3 e1 = At(x, y, z, e.v[1]) - p0, e2 = At(x, y, z, e.v[2]) - p0;
			const Vec3 m = Cross(e1, e2);
			if (!(Length(m) > kTiny)) continue;
			const Vec3 n = Normalize(m);
			Vec3 u = warp - Dot(warp, n) * n;
			if (!(Length(u) > Real(1e-6))) u = e1;		// the warp across the triangle: its first edge
			u = Normalize(u);
			const Vec3 v = Cross(n, u);
			// Q = [q1 q2] in (u, v) coordinates, and its inverse
			const Real a = Dot(e1, u), b = Dot(e2, u), c = Dot(e1, v), d = Dot(e2, v);
			const Real det = a * d - b * c;
			if (!(std::fabs(det) > kTiny)) continue;
			// Q = [[a, b], [c, d]] (columns q1 = (a, c), q2 = (b, d)); Q^-1 = [[d, -b], [-c, a]] / det
			e.c[0] = Vec3(d / det, -c / det, 0);		// column 0 of Q^-1
			e.c[1] = Vec3(-b / det, a / det, 0);		// column 1
			e.c[2] = Vec3(0, 0, 0);
			elements.push_back(e);
		}
	}
	SetStiffness(k);
}

void SbdSolver::SetStiffness(const SbdStiffness& k) {
	k_stretch_[0] = IterationStiffness(k.stretch_u, iterations);
	k_stretch_[1] = IterationStiffness(k.stretch_v, iterations);
	k_stretch_[2] = IterationStiffness(k.stretch_w, iterations);
	k_shear_[0] = IterationStiffness(k.shear_uv, iterations);
	k_shear_[1] = IterationStiffness(k.shear_uw, iterations);
	k_shear_[2] = IterationStiffness(k.shear_vw, iterations);
	k_area_ = IterationStiffness(k.area, iterations);
	const Real kb = IterationStiffness(k.bend, iterations);
	for (BendingConstraint& c : pbd.bending) c.k_prime = kb;
}

void SbdSolver::Columns(const SbdElement& e, const Real* x, const Real* y, const Real* z, Vec3 f[3]) {
	const int d = e.corners - 1;
	const Vec3 p0 = At(x, y, z, e.v[0]);
	Vec3 edge[3];
	for (int k = 0; k < d; k++) edge[k] = At(x, y, z, e.v[k + 1]) - p0;
	// f_i = P c_i = sum_k (p_k - p_0) c_i[k] (Eq. 7)
	for (int i = 0; i < d; i++) {
		f[i] = Vec3(0, 0, 0);
		for (int k = 0; k < d; k++) f[i] += Comp(e.c[i], k) * edge[k];
	}
}

// dp_k = -k C / (sum_j w_j |grad_j C|^2) w_k grad_k C (Eqs. 32 to 35)
void SbdSolver::Solve(const ParticleData& p, const SbdElement& e, Real c, const Vec3* grad, Real k) {
	if (k <= 0) return;
	Real sum = 0;
	for (int j = 0; j < e.corners; j++) sum += p.inv_mass[std::size_t(e.v[j])] * Dot(grad[j], grad[j]);
	if (!(sum > kTiny)) return;
	const Real s = -k * c / sum;
	Vec3Array& q = pbd.predicted;
	for (int j = 0; j < e.corners; j++) {
		const std::size_t i = std::size_t(e.v[j]);
		const Real w = p.inv_mass[i];
		if (w <= 0) continue;
		q.x[i] += s * w * grad[j].x; q.y[i] += s * w * grad[j].y; q.z[i] += s * w * grad[j].z;
	}
}

void SbdSolver::ProjectElement(const ParticleData& p, const SbdElement& e) {
	const Vec3Array& q = pbd.predicted;
	const int d = e.corners - 1;
	Vec3 f[3], grad[4];
	// the gradient of a function of the columns, dC/df_a = ga, dC/df_b = gb:
	// grad_k C = ga c_a[k] + gb c_b[k], grad_0 = -sum
	auto gradient = [&](int a, const Vec3& ga, int b, const Vec3& gb) {
		grad[0] = Vec3(0, 0, 0);
		for (int k = 0; k < d; k++) {
			grad[k + 1] = Comp(e.c[a], k) * ga + Comp(e.c[b], k) * gb;
			grad[0] -= grad[k + 1];
		}
	};
	// stretch along each material axis (Eqs. 9, 14)
	for (int i = 0; i < d; i++) {
		Columns(e, q.x.data(), q.y.data(), q.z.data(), f);
		const Real len = Length(f[i]);
		if (!(len > kTiny)) continue;
		if (modified_stretch) {
			gradient(i, f[i] / len, i, Vec3(0, 0, 0));
			Solve(p, e, len - 1, grad, k_stretch_[i]);
		} else {
			gradient(i, 2 * f[i], i, Vec3(0, 0, 0));
			Solve(p, e, len * len - 1, grad, k_stretch_[i]);
		}
	}
	// shear between each pair of axes (Eqs. 10, 15)
	const int pairs[3][2] = { { 0, 1 }, { 0, 2 }, { 1, 2 } };
	for (int s = 0; s < (d == 3 ? 3 : 1); s++) {
		const int a = pairs[s][0], b = pairs[s][1];
		Columns(e, q.x.data(), q.y.data(), q.z.data(), f);
		const Real sab = Dot(f[a], f[b]);
		if (normalized_shear) {
			const Real la = Length(f[a]), lb = Length(f[b]);
			if (!(la > kTiny && lb > kTiny)) continue;
			const Real c = sab / (la * lb);
			// dC/df_a = f_b / (|f_a||f_b|) - C f_a / |f_a|^2, and the same for b
			gradient(a, f[b] / (la * lb) - (c / (la * la)) * f[a], b, f[a] / (la * lb) - (c / (lb * lb)) * f[b]);
			Solve(p, e, c, grad, k_shear_[s]);
		} else {
			gradient(a, f[b], b, f[a]);
			Solve(p, e, sab, grad, k_shear_[s]);
		}
	}
	// area (triangles) or volume (tetrahedra): Eqs. 16, 17
	if (k_area_ > 0) {
		Columns(e, q.x.data(), q.y.data(), q.z.data(), f);
		if (d == 2) {
			const Vec3 m = Cross(f[0], f[1]);
			const Real len = Length(m);
			if (len > kTiny) {
				const Vec3 n = m / len;
				// d|f_1 x f_2|/df_1 = f_2 x n, /df_2 = n x f_1
				gradient(0, Cross(f[1], n), 1, Cross(n, f[0]));
				Solve(p, e, len - 1, grad, k_area_);
			}
		} else {
			// det F = f_1 . (f_2 x f_3): d/df_1 = f_2 x f_3, d/df_2 = f_3 x f_1, d/df_3 = f_1 x f_2
			const Real det = Dot(f[0], Cross(f[1], f[2]));
			const Vec3 g1 = Cross(f[1], f[2]), g2 = Cross(f[2], f[0]), g3 = Cross(f[0], f[1]);
			grad[0] = Vec3(0, 0, 0);
			for (int k = 0; k < 3; k++) {
				grad[k + 1] = Comp(e.c[0], k) * g1 + Comp(e.c[1], k) * g2 + Comp(e.c[2], k) * g3;
				grad[0] -= grad[k + 1];
			}
			Solve(p, e, det - 1, grad, k_area_);
		}
	}
}

void SbdSolver::Project(const ParticleData& p, const PbdMouse& mouse, const Ground& ground) {
	pbd.iterations = 1;
	for (int it = 0; it < iterations; it++) {
		for (const SbdElement& e : elements) ProjectElement(p, e);
		pbd.Project(p, mouse, ground);		// the bending, the mouse and the ground, once
		if (after_iteration) after_iteration();
	}
}

}	// namespace opencloth
