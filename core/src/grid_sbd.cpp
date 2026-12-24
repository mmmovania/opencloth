// Last modified: 24 December 2026
// src/grid_sbd.cpp: see opencloth/grid_sbd.h
#include "opencloth/grid_sbd.h"

#include "opencloth/pbd.h"		// IterationStiffness

#include <algorithm>
#include <cmath>

namespace opencloth {

namespace {
const Real kTiny = Real(1e-12);
const Real kEpsilon = Real(0.0000001);		// PbdSolver::epsilon
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
inline void SetPos(ParticleData& p, std::size_t i, const Vec3& v) { p.x[i] = v.x; p.y[i] = v.y; p.z[i] = v.z; }
}	// namespace

Real GridSbd::KStretch(int axis) const { return IterationStiffness(axis == 0 ? stiffness.stretch_u : stiffness.stretch_v, iterations); }
Real GridSbd::KShear() const { return IterationStiffness(stiffness.shear_uv, iterations); }
Real GridSbd::KArea() const { return IterationStiffness(stiffness.area, iterations); }
Real GridSbd::KBend() const { return IterationStiffness(stiffness.bend, iterations); }
Real GridSbd::KMouse() const { return IterationStiffness(mouse_stiffness, iterations); }

bool GridSbd::GroupTriangle(int i, int j, int layer, int pi, int pj, int t, int corners[3]) const {
	const int qi = i % 2 == pi ? i : i - 1, qj = j % 2 == pj ? j : j - 1;
	if (qi < 0 || qj < 0 || qi + 1 >= columns_ || qj + 1 >= rows_)
		return false;
	const int k = (layer * rows_ + qj) * columns_ + qi, i0 = k, i1 = k + 1, i2 = k + columns_, i3 = i2 + 1;
	// MakeGrid's alternating diagonals (shaders/collision/cloth_mesh.glsl's quad())
	const int tri[2][3] = { { i0, i2, i1 }, { i1, i2, i3 } }, other[2][3] = { { i0, i2, i3 }, { i0, i3, i1 } };
	const int* c = (qi + qj) % 2 != 0 ? tri[t] : other[t];
	const int me = (layer * rows_ + j) * columns_ + i;
	for (int m = 0; m < 3; m++) corners[m] = c[m];
	return c[0] == me || c[1] == me || c[2] == me;
}

bool GridSbd::GroupTriple(int i, int j, int layer, int axis, int f, int triple[3]) const {
	const int c = axis == 0 ? i : j, extent = axis == 0 ? columns_ : rows_;
	const int s = c - (c + 3 - f) % 3;		// as the shader (no % of a negative)
	if (s < 0 || s + 2 >= extent)
		return false;
	auto index = [&](int at) { return axis == 0 ? (layer * rows_ + j) * columns_ + at : (layer * rows_ + at) * columns_ + i; };
	triple[0] = index(s);
	triple[1] = index(s + 2);
	triple[2] = index(s + 1);		// the middle
	return true;
}

void GridSbd::Init(const ParticleData& p, int columns, int rows, int layers, const Vec3& warp) {
	columns_ = columns;
	rows_ = rows;
	layers_ = layers;
	const std::size_t n = p.size();
	tri_.assign(8 * n, 0);
	bend_rest_.assign(2 * n, 0);
	start_.resize(n);
	for (std::size_t i = 0; i < n; i++) start_[i] = Pos(p, i);		// at rest: x_prev = x
	sum_.assign(n, Vec3(0, 0, 0));
	count_.assign(n, 0);
	last_h_ = 0;
	for (int layer = 0; layer < layers; layer++)
		for (int j = 0; j < rows; j++)
			for (int i = 0; i < columns; i++) {
				const std::size_t k = std::size_t((layer * rows + j) * columns + i);
				// the quad's triangles (SbdSolver::Init: a 2D material frame in each
				// triangle's plane, its first axis along the warp)
				for (int t = 0; t < 2 && i + 1 < columns && j + 1 < rows; t++) {
					int c[3];
					GroupTriangle(i, j, layer, i % 2, j % 2, t, c);		// the corners of the quad's triangle t
					const Vec3 p0 = Pos(p, std::size_t(c[0]));
					const Vec3 e1 = Pos(p, std::size_t(c[1])) - p0, e2 = Pos(p, std::size_t(c[2])) - p0;
					const Vec3 m = Cross(e1, e2);
					if (!(Length(m) > kTiny)) continue;
					const Vec3 nrm = Normalize(m);
					Vec3 u = warp - Dot(warp, nrm) * nrm;
					if (!(Length(u) > Real(1e-6))) u = e1;
					u = Normalize(u);
					const Vec3 v = Cross(nrm, u);
					const Real a = Dot(e1, u), b = Dot(e2, u), cc = Dot(e1, v), d = Dot(e2, v);
					const Real det = a * d - b * cc;
					if (!(std::fabs(det) > kTiny)) continue;
					Real* q = &tri_[8 * k + 4 * std::size_t(t)];
					q[0] = d / det; q[1] = -cc / det;		// column 0 of Q^-1
					q[2] = -b / det; q[3] = a / det;		// column 1
				}
				// the triples starting here (PbdSolver::Init: c's rest distance from the centre)
				for (int axis = 0; axis < 2; axis++) {
					int tr[3];
					if (!GroupTriple(i, j, layer, axis, axis == 0 ? i % 3 : j % 3, tr) || std::size_t(tr[0]) != k) continue;
					const Vec3 centre = (Pos(p, std::size_t(tr[0])) + Pos(p, std::size_t(tr[1])) + Pos(p, std::size_t(tr[2]))) / Real(3.0);
					bend_rest_[2 * k + std::size_t(axis)] = Length(Pos(p, std::size_t(tr[2])) - centre);
				}
			}
}

void GridSbd::ProjectTriangle(Vec3 q[3], const Real w[3], const Real* c) const {
	// grad_1 = c_a[0] ga + c_b[0] gb, grad_2 = c_a[1] ga + c_b[1] gb, grad_0 = -grad_1 - grad_2
	Vec3 g[3];
	auto gradient = [&](int a, const Vec3& ga, int b, const Vec3& gb) {
		g[1] = c[2 * a] * ga + c[2 * b] * gb;
		g[2] = c[2 * a + 1] * ga + c[2 * b + 1] * gb;
		g[0] = Vec3(0, 0, 0) - g[1] - g[2];
	};
	auto solve = [&](Real C, Real k) {
		if (k <= 0) return;
		const Real sum = w[0] * Dot(g[0], g[0]) + w[1] * Dot(g[1], g[1]) + w[2] * Dot(g[2], g[2]);
		if (!(sum > kTiny)) return;
		const Real s = -k * C / sum;
		for (int j = 0; j < 3; j++) q[j] += (s * w[j]) * g[j];
	};
	auto columns = [&](Vec3& f0, Vec3& f1) {
		const Vec3 e1 = q[1] - q[0], e2 = q[2] - q[0];
		f0 = c[0] * e1 + c[1] * e2;
		f1 = c[2] * e1 + c[3] * e2;
	};
	Vec3 f[2];
	for (int i = 0; i < 2; i++) {		// stretch along each material axis
		columns(f[0], f[1]);
		const Real len = Length(f[i]);
		if (!(len > kTiny)) continue;
		if (modified_stretch) {
			gradient(i, f[i] / len, i, Vec3(0, 0, 0));
			solve(len - 1, KStretch(i));
		} else {
			gradient(i, 2 * f[i], i, Vec3(0, 0, 0));
			solve(len * len - 1, KStretch(i));
		}
	}
	{		// shear
		columns(f[0], f[1]);
		const Real sab = Dot(f[0], f[1]);
		if (normalized_shear) {
			const Real la = Length(f[0]), lb = Length(f[1]);
			if (la > kTiny && lb > kTiny) {
				const Real C = sab / (la * lb);
				gradient(0, f[1] / (la * lb) - (C / (la * la)) * f[0], 1, f[0] / (la * lb) - (C / (lb * lb)) * f[1]);
				solve(C, KShear());
			}
		} else {
			gradient(0, f[1], 1, f[0]);
			solve(sab, KShear());
		}
	}
	if (KArea() > 0) {		// area
		columns(f[0], f[1]);
		const Vec3 m = Cross(f[0], f[1]);
		const Real len = Length(m);
		if (len > kTiny) {
			const Vec3 nrm = m / len;
			gradient(0, Cross(f[1], nrm), 1, Cross(nrm, f[0]));
			solve(len - 1, KArea());
		}
	}
}

void GridSbd::Bend(const Vec3 q[3], const Real w[3], Real rest, Vec3 d[3]) const {
	d[0] = d[1] = d[2] = Vec3(0, 0, 0);
	const Real k = KBend(), W = w[0] + w[1] + 2 * w[2];
	const Vec3 centre = (q[0] + q[1] + q[2]) / Real(3.0);
	const Vec3 dir = q[2] - centre;
	const Real dist = Length(dir);
	if (dist < kEpsilon || !(W > 0))
		return;
	const Vec3 force = dir * (Real(1.0) - rest / dist);
	d[0] = k * ((Real(2.0) * w[0]) / W) * force;
	d[1] = k * ((Real(2.0) * w[1]) / W) * force;
	d[2] = -k * ((Real(4.0) * w[2]) / W) * force;
}

void GridSbd::Step(ParticleData& p, Real h, int drag, const Vec3& target, const GridCollide& collide) {
	const std::size_t n = p.size();
	// 1. predict (pbd/integrate.frag with damping d h / h_last)
	const Real ratio = last_h_ > 0 ? h / last_h_ : Real(1);
	const Real damping = Real(std::pow(double(velocity_damping), double(h / damping_step))) * ratio;
	for (std::size_t i = 0; i < n; i++) {
		const Vec3 x = Pos(p, i);
		Vec3 q = x;
		if (p.inv_mass[i] != 0)
			q = x + damping * (x - start_[i]) + gravity * (h * h);
		else if ((int)i == drag)
			q = target;
		start_[i] = x;
		SetPos(p, i, q);
	}
	last_h_ = h;
	auto corners = [&](const int c[3], Vec3 q[3], Real w[3]) {
		for (int m = 0; m < 3; m++) { q[m] = Pos(p, std::size_t(c[m])); w[m] = p.inv_mass[std::size_t(c[m])]; }
	};
	for (int it = 0; it < iterations; it++) {
		if (!jacobi) {
			// 2. the triangles group by group (sbd/triangles.frag), then the
			// triples (sbd/bending.frag): one pass each
			for (int g = 0; g < 8; g++) {
				const int pi = (g / 2) % 2, pj = g / 4, t = g % 2;
				for (int layer = 0; layer < layers_; layer++)
					for (int qj = pj; qj + 1 < rows_; qj += 2)
						for (int qi = pi; qi + 1 < columns_; qi += 2) {
							int c[3];
							GroupTriangle(qi, qj, layer, pi, pj, t, c);
							Vec3 q[3];
							Real w[3];
							corners(c, q, w);
							ProjectTriangle(q, w, Triangle(std::size_t((layer * rows_ + qj) * columns_ + qi), t));
							for (int m = 0; m < 3; m++) SetPos(p, std::size_t(c[m]), q[m]);
						}
			}
			for (int g = 0; g < 6; g++) {
				const int axis = g < 3 ? 1 : 0, f = g % 3;		// along the columns first, as MakeGrid's triples
				for (int layer = 0; layer < layers_; layer++)
					for (int j = 0; j < rows_; j++)
						for (int i = 0; i < columns_; i++) {
							int c[3];
							if ((axis == 0 ? i : j) % 3 != f || !GroupTriple(i, j, layer, axis, f, c)) continue;
							Vec3 q[3], d[3];
							Real w[3];
							corners(c, q, w);
							Bend(q, w, BendRest(std::size_t(c[0]), axis), d);
							for (int m = 0; m < 3; m++) SetPos(p, std::size_t(c[m]), q[m] + d[m]);
						}
			}
		} else {
			// 2. all at once (sbd/jacobi.frag): the mean of each particle's corrections
			std::fill(sum_.begin(), sum_.end(), Vec3(0, 0, 0));
			std::fill(count_.begin(), count_.end(), Real(0));
			for (int layer = 0; layer < layers_; layer++)
				for (int qj = 0; qj + 1 < rows_; qj++)
					for (int qi = 0; qi + 1 < columns_; qi++)
						for (int t = 0; t < 2; t++) {
							int c[3];
							GroupTriangle(qi, qj, layer, qi % 2, qj % 2, t, c);
							Vec3 q[3], q0[3];
							Real w[3];
							corners(c, q, w);
							for (int m = 0; m < 3; m++) q0[m] = q[m];
							ProjectTriangle(q, w, Triangle(std::size_t((layer * rows_ + qj) * columns_ + qi), t));
							for (int m = 0; m < 3; m++) { sum_[std::size_t(c[m])] += q[m] - q0[m]; count_[std::size_t(c[m])] += 1; }
						}
			for (int layer = 0; layer < layers_; layer++)
				for (int j = 0; j < rows_; j++)
					for (int i = 0; i < columns_; i++)
						for (int axis = 0; axis < 2; axis++) {
							int c[3];
							if (!GroupTriple(i, j, layer, axis, axis == 0 ? i % 3 : j % 3, c)) continue;
							if (c[0] != (layer * rows_ + j) * columns_ + i) continue;		// each triple once, from its start
							Vec3 q[3], d[3];
							Real w[3];
							corners(c, q, w);
							Bend(q, w, BendRest(std::size_t(c[0]), axis), d);
							for (int m = 0; m < 3; m++) { sum_[std::size_t(c[m])] += d[m]; count_[std::size_t(c[m])] += 1; }
						}
			for (std::size_t i = 0; i < n; i++)
				if (count_[i] > 0 && p.inv_mass[i] != 0)
					SetPos(p, i, Pos(p, i) + (relaxation / count_[i]) * sum_[i]);
		}
		// the mouse (PBD's): a fraction of the way to the target
		if (drag >= 0 && std::size_t(drag) < n && p.inv_mass[std::size_t(drag)] > 0) {
			Vec3 x = Pos(p, std::size_t(drag));
			const Vec3 d = x - target;
			const Real len = Length(d);
			if (len > kEpsilon) {
				x -= (len * (d / len)) * KMouse();
				SetPos(p, std::size_t(drag), x);
			}
		}
		collide(p.x.data(), p.y.data(), p.z.data(), n);
	}
	for (std::size_t i = 0; i < n; i++) {
		p.vx[i] = (p.x[i] - start_[i].x) / h;
		p.vy[i] = (p.y[i] - start_[i].y) / h;
		p.vz[i] = (p.z[i] - start_[i].z) / h;
	}
}

}	// namespace opencloth
