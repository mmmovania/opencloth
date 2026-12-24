// Last modified: 24 December 2026
// src/grid_pd.cpp: see opencloth/grid_pd.h
#include "opencloth/grid_pd.h"

#include "opencloth/energy.h"			// MakeTriangleRest, PolarRotation, MembraneLameFromYoung
#include "opencloth/grid_triangles.h"
#include "opencloth/jacobi_verlet.h"	// kGridNeighbours

#include <algorithm>
#include <cmath>

namespace opencloth {

namespace {
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
}	// namespace

Real GridPd::SpringWeight(int kind) const {
	const Real ks = kind == 0 ? stiffness.ks_struct : kind == 1 ? stiffness.ks_shear : stiffness.ks_bend;
	if (material == 1 && kind != 2) return 0;		// the strain: the bending springs alone
	return ks > 0 ? ks : Real(0);
}

Real GridPd::Omega(int it, int delay, Real rho, Real last) {
	const int k = it - delay;		// Wang 2015: from the delay on (PdSolver::Solve)
	if (!(rho > 0) || k < 0) return 1;
	return k == 0 ? Real(2.0) / (Real(2.0) - rho * rho) : Real(4.0) / (Real(4.0) - rho * rho * last);
}

void GridPd::Init(const ParticleData& p, int columns, int rows, int layers, Real spacing) {
	columns_ = columns;
	rows_ = rows;
	layers_ = layers;
	rest_[0] = spacing;
	rest_[1] = spacing * std::sqrt(Real(2));
	rest_[2] = 2 * spacing;
	if (!(mu > 0)) mu = MembraneLameFromYoung(Real(1000), Real(0.3)).mu;		// PD's cloth (pd_method.cpp)
	const std::size_t n = p.size();
	tri_.assign(8 * n, 0);
	area_.assign(2 * n, 0);
	start_.resize(n);
	for (std::size_t i = 0; i < n; i++) start_[i] = Pos(p, i);		// at rest: x_prev = x
	y_.assign(n, Vec3(0, 0, 0));
	prev_ = next_ = y_;
	last_h_ = 0;
	for (int layer = 0; layer < layers; layer++)
		for (int j = 0; j + 1 < rows; j++)
			for (int i = 0; i + 1 < columns; i++)
				for (int t = 0; t < 2; t++) {
					int c[3];
					GridGroupTriangle(columns, rows, i, j, layer, i % 2, j % 2, t, c);		// the quad's triangle t
					TriangleRest rest;
					if (!MakeTriangleRest(Pos(p, std::size_t(c[0])), Pos(p, std::size_t(c[1])), Pos(p, std::size_t(c[2])), rest))
						continue;
					const std::size_t k = std::size_t((layer * rows + j) * columns + i);
					Real* d = &tri_[8 * k + 4 * std::size_t(t)];
					d[0] = rest.dm_inv[0][0]; d[1] = rest.dm_inv[0][1]; d[2] = rest.dm_inv[1][0]; d[3] = rest.dm_inv[1][1];
					area_[2 * k + std::size_t(t)] = rest.area;
				}
}

void GridPd::Restart(const ParticleData& p, Real h) {
	for (std::size_t i = 0; i < p.size(); i++) start_[i] = Pos(p, i) - h * Vec3(p.vx[i], p.vy[i], p.vz[i]);
	last_h_ = h;
}

Vec3 GridPd::Sweep(const ParticleData& p, const std::vector<Vec3>& x, int ci, int cj, int layer, Real h) const {
	const int C = columns_, R = rows_;
	const std::size_t i = std::size_t((layer * R + cj) * C + ci);
	const Vec3 xi = x[i], yi = y_[i];
	Real diag = p.mass[i] / (h * h);
	Vec3 b(0, 0, 0), off(0, 0, 0);
	// the springs (pd/iterate.frag's loop over kNeighbours)
	for (int k = 0; k < 12; k++) {
		const int ni = ci + kGridNeighbours[k][0], nj = cj + kGridNeighbours[k][1];
		const Real w = SpringWeight(kGridNeighbours[k][2]);
		if (!(w > 0) || ni < 0 || nj < 0 || ni >= C || nj >= R)
			continue;
		const std::size_t l = std::size_t((layer * R + nj) * C + ni);
		const Vec3 d = xi - x[l];
		const Real len = Length(d);
		const Vec3 target = len > Real(1e-12) ? (rest_[kGridNeighbours[k][2]] / len) * d : Vec3(0, 0, 0);
		b += w * (target - (yi - y_[l]));
		diag += w;
		if (p.inv_mass[l] > 0)
			off -= w * (x[l] - y_[l]);
	}
	// the triangles (one in each of the 8 groups that holds the particle)
	const Real wa = TriangleWeight();
	if (wa > 0)
		for (int g = 0; g < 8; g++) {
			const int pi = (g / 2) % 2, pj = g / 4, t = g % 2;
			int c[3];
			if (!GridGroupTriangle(C, R, ci, cj, layer, pi, pj, t, c))
				continue;
			const int qi = ci % 2 == pi ? ci : ci - 1, qj = cj % 2 == pj ? cj : cj - 1;
			const std::size_t qk = std::size_t((layer * R + qj) * C + qi);
			const Real w = wa * Area(qk, t);
			if (!(w > 0))
				continue;
			const Real* dm = Triangle(qk, t);
			// vertex k's part of F's column j (PdSolver::AddTriangles)
			const Real cc[3][2] = { { -(dm[0] + dm[2]), -(dm[1] + dm[3]) }, { dm[0], dm[1] }, { dm[2], dm[3] } };
			Vec3 f[2], fy[2], r[2];
			for (int j = 0; j < 2; j++) {
				f[j] = Vec3(0, 0, 0);
				fy[j] = Vec3(0, 0, 0);
				for (int m = 0; m < 3; m++) {
					f[j] += cc[m][j] * x[std::size_t(c[m])];
					fy[j] += cc[m][j] * y_[std::size_t(c[m])];
				}
			}
			PolarRotation(f, r);
			const int o = std::size_t(c[0]) == i ? 0 : std::size_t(c[1]) == i ? 1 : 2;
			Vec3 sum(0, 0, 0);
			for (int j = 0; j < 2; j++) sum += cc[o][j] * (r[j] - fy[j]);
			b += w * sum;
			diag += w * (cc[o][0] * cc[o][0] + cc[o][1] * cc[o][1]);
			for (int m = 0; m < 3; m++) {
				const std::size_t l = std::size_t(c[m]);
				if (m == o || !(p.inv_mass[l] > 0)) continue;
				off += (w * (cc[o][0] * cc[m][0] + cc[o][1] * cc[m][1])) * (x[l] - y_[l]);
			}
		}
	return yi + (b - off) / diag;
}

Real GridPd::JacobiRadius(const ParticleData& p, Real h) const {
	const int C = columns_, R = rows_;
	Real most = 0;
	const Real wa = TriangleWeight();
	for (int layer = 0; layer < layers_; layer++)
		for (int cj = 0; cj < R; cj++)
			for (int ci = 0; ci < C; ci++) {
				const std::size_t i = std::size_t((layer * R + cj) * C + ci);
				if (!(p.inv_mass[i] > 0)) continue;
				Real diag = p.mass[i] / (h * h), sum = 0;
				for (int k = 0; k < 12; k++) {
					const int ni = ci + kGridNeighbours[k][0], nj = cj + kGridNeighbours[k][1];
					const Real w = SpringWeight(kGridNeighbours[k][2]);
					if (!(w > 0) || ni < 0 || nj < 0 || ni >= C || nj >= R) continue;
					diag += w;
					if (p.inv_mass[std::size_t((layer * R + nj) * C + ni)] > 0) sum += w;
				}
				if (wa > 0)
					for (int g = 0; g < 8; g++) {
						const int pi = (g / 2) % 2, pj = g / 4, t = g % 2;
						int c[3];
						if (!GridGroupTriangle(C, R, ci, cj, layer, pi, pj, t, c)) continue;
						const int qi = ci % 2 == pi ? ci : ci - 1, qj = cj % 2 == pj ? cj : cj - 1;
						const std::size_t qk = std::size_t((layer * R + qj) * C + qi);
						const Real w = wa * Area(qk, t);
						const Real* dm = Triangle(qk, t);
						const Real cc[3][2] = { { -(dm[0] + dm[2]), -(dm[1] + dm[3]) }, { dm[0], dm[1] }, { dm[2], dm[3] } };
						const int o = std::size_t(c[0]) == i ? 0 : std::size_t(c[1]) == i ? 1 : 2;
						diag += w * (cc[o][0] * cc[o][0] + cc[o][1] * cc[o][1]);
						for (int m = 0; m < 3; m++)
							if (m != o && p.inv_mass[std::size_t(c[m])] > 0)
								sum += std::fabs(w * (cc[o][0] * cc[m][0] + cc[o][1] * cc[m][1]));
					}
				most = std::max(most, sum / diag);
			}
	return std::min(most, Real(0.99));
}

void GridPd::Step(ParticleData& p, Real h, int drag, const Vec3& target, const GridCollide& collide) {
	const std::size_t n = p.size();
	// 1. y (pd/predict.frag): Verlet's x + (h / h_last)(x - x_prev), gravity and the mouse's force
	const Real ratio = last_h_ > 0 ? h / last_h_ : Real(1);
	for (std::size_t i = 0; i < n; i++) {
		const Vec3 x = Pos(p, i);
		Vec3 y = x;
		if (p.inv_mass[i] != 0) {
			Vec3 a = gravity;
			if ((int)i == drag)		// the velocity (x - x_prev) / h_last, as (x - x_prev) (h / h_last) / h
				a += mouse.Force(x, (x - start_[i]) * (ratio / h), target) * p.inv_mass[i];
			y = x + (ratio * (x - start_[i]) + (h * h) * a);
		} else if ((int)i == drag) {
			y = target;		// a pinned particle follows the mouse
		}
		start_[i] = x;
		y_[i] = y;
	}
	last_h_ = h;
	// 2. the iterations from x^0 = x^-1 = y (pd/iterate.frag): a Jacobi sweep, then Chebyshev's blend
	std::vector<Vec3> x = y_;
	prev_ = y_;
	const Real rho_used = Radius(p, h);
	Real omega = 1;
	for (int it = 0, count = std::max(1, iterations); it < count; it++) {		// at least one (as the GPU)
		omega = Omega(it, chebyshev_delay, rho_used, omega);
		for (int layer = 0; layer < layers_; layer++)
			for (int cj = 0; cj < rows_; cj++)
				for (int ci = 0; ci < columns_; ci++) {
					const std::size_t i = std::size_t((layer * rows_ + cj) * columns_ + ci);
					if (!(p.inv_mass[i] > 0)) { next_[i] = y_[i]; continue; }
					const Vec3 xh = Sweep(p, x, ci, cj, layer, h);
					next_[i] = omega * (xh - prev_[i]) + prev_[i];
				}
		prev_.swap(x);		// x^(k-1) = x^k
		x.swap(next_);		// x^k = x^(k+1)
	}
	for (std::size_t i = 0; i < n; i++) { p.x[i] = x[i].x; p.y[i] = x[i].y; p.z[i] = x[i].z; }
	// 3. the colliders (in the last pass on the GPU)
	collide(p.x.data(), p.y.data(), p.z.data(), n);
	for (std::size_t i = 0; i < n; i++) {
		p.vx[i] = (p.x[i] - start_[i].x) / h;
		p.vy[i] = (p.y[i] - start_[i].y) / h;
		p.vz[i] = (p.z[i] - start_[i].z) / h;
	}
}

}	// namespace opencloth
