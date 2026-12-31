// Last modified: 31 December 2026
// src/grid_implicit_euler.cpp: see opencloth/grid_implicit_euler.h
#include "opencloth/grid_implicit_euler.h"
#include "opencloth/grid_explicit_euler.h"		// GridEndStep

#include "opencloth/colliders.h"
#include "opencloth/grid_triangles.h"
#include "opencloth/jacobi_verlet.h"		// kGridNeighbours

#include <cmath>

namespace opencloth {

namespace {
// the spring between x_i and x_j (rest length r, ks, kd) times w:
// (h df/dv + h^2 df/dx) w, df/dx = -ks (n n^T + t (I - n n^T)), t = max(0, 1 - r/l),
// df/dv = kd n n^T
inline Vec3 BlockTimes(const Vec3& d, Real rest, Real ks, Real kd, Real h, const Vec3& w) {
	const Real l = Length(d);
	if (l < Real(1e-6))
		return Vec3(0, 0, 0);
	const Vec3 n = d / l;
	Real t = 1 - rest / l;
	if (t < 0)
		t = 0;
	const Vec3 along = Dot(n, w) * n;
	return (h * kd - h * h * ks) * along - (h * h * ks * t) * (w - along);
}
}	// namespace

// the mouse spring at x times w: (h kv + h^2 kx) w (MouseJacobians in mass_spring.cpp)
Vec3 MouseBlockTimes(const MouseSpring& s, const Vec3& x, const Vec3& target, Real h, const Vec3& w) {
	const Vec3 d = x - target;
	const Real len = Length(d);
	if (len < Real(1e-6))
		return (-h * h * s.ks) * w;
	const Vec3 n = d / len;
	const Vec3 along = Dot(n, w) * n;
	const Vec3 kx = len * s.ks <= s.max_force ? -s.ks * w : -(s.max_force / len) * (w - along);
	return h * s.kd * along + h * h * kx;
}

// the GPU's conjugate gradients (shaders/linear_algebra/), see the header
Real GpuConjugateGradients(const std::vector<Vec3>& b, std::vector<Vec3>& x, std::vector<Vec3>& r, std::vector<Vec3>& p,
                           std::vector<Vec3>& u, int iterations, Real tolerance,
                           const std::function<void(const std::vector<Vec3>&, std::vector<Vec3>&)>& multiply) {
	const std::size_t n = b.size();
	multiply(x, u);
	Real bb = 0;
	for (std::size_t i = 0; i < n; i++) {
		r[i] = b[i] - u[i];
		p[i] = r[i];
		bb += Dot(b[i], b[i]);
	}
	const Real stop = tolerance * tolerance * bb;
	Real rr = 0;
	for (int it = 0; it < iterations; it++) {
		multiply(p, u);
		Real dr = 0, dg = 0, db = 0, da = 0;		// r.r, p.u, r.u, u.u
		for (std::size_t i = 0; i < n; i++) {
			dr += Dot(r[i], r[i]); dg += Dot(p[i], u[i]);
			db += Dot(r[i], u[i]); da += Dot(u[i], u[i]);
		}
		rr = dr;
		if (dr <= stop || dg <= 0)
			continue;		// converged: the GPU's passes change nothing either
		const Real alpha = dr / dg;
		const Real next = dr - 2 * alpha * db + alpha * alpha * da;
		const Real beta = next / dr;
		for (std::size_t i = 0; i < n; i++) {
			x[i] += alpha * p[i];
			r[i] -= alpha * u[i];
			p[i] = r[i] + beta * p[i];
		}
		rr = next;
	}
	return bb > 0 ? std::sqrt(rr / bb) : Real(0);
}

void GridImplicitEuler::Init(const ParticleData& p, int quads, Real spacing) {
	side_ = quads + 1;
	rest_[0] = spacing;
	rest_[1] = spacing * std::sqrt(Real(2));
	rest_[2] = 2 * spacing;
	const std::size_t n = p.size();
	for (auto* v : { &b_, &x_, &r_, &p_, &u_, &next_, &vel_, &g_ })
		v->assign(n, Vec3(0, 0, 0));
	GridTriangleRests(p, side_, side_, 1, tri_, area_);
	rot_.assign(4 * n, Vec3(0, 0, 0));
}

// particle i's membrane force (w null), or the membrane part of (A w)_i
// without its factor h beta + h^2: one triangle of each of the 8 groups
// (shaders/fem/membrane.glsl)
Vec3 GridImplicitEuler::Membranes(const ParticleData& p, std::size_t i, const std::vector<Vec3>* w) const {
	const Lame m = lame();
	const int ci = int(i) % side_, cj = int(i) / side_;
	Vec3 sum(0, 0, 0);
	for (int g = 0; g < 8; g++) {
		const int t = g % 2;
		int c[3], first = 0;
		if (!GridGroupTriangle(side_, side_, ci, cj, 0, (g / 2) % 2, g / 4, t, c, &first))
			continue;
		const std::size_t k = std::size_t(first);
		const Real area = Area(k, t);
		if (!(area > 0))
			continue;
		const Real* d = Triangle(k, t);
		// b_m (the shape functions' gradients) and xr_m (the rest corners) in the triangle's frame
		const Real bx[3] = { -(d[0] + d[2]), d[0], d[2] }, by[3] = { -(d[1] + d[3]), d[1], d[3] };
		const Real det = d[0] * d[3] - d[1] * d[2];
		const Real xx[3] = { 0, d[3] / det, -d[1] / det }, xy[3] = { 0, -d[2] / det, d[0] / det };
		const Vec3 r0 = rot_[4 * k + 2 * std::size_t(t)], r1 = rot_[4 * k + 2 * std::size_t(t) + 1];
		const int o = std::size_t(c[0]) == i ? 0 : std::size_t(c[1]) == i ? 1 : 2;
		const Vec3 x0(p.x[std::size_t(c[0])], p.y[std::size_t(c[0])], p.z[std::size_t(c[0])]);
		Real sx = 0, sy = 0;		// sum_j K_oj u_j
		for (int j = 0; j < 3; j++) {
			const std::size_t cj3 = std::size_t(c[j]);
			Real ux, uy;
			if (w) {
				ux = Dot(r0, (*w)[cj3]);
				uy = Dot(r1, (*w)[cj3]);
			} else {
				const Vec3 dj = Vec3(p.x[cj3], p.y[cj3], p.z[cj3]) - x0;
				ux = Dot(r0, dj) - xx[j];
				uy = Dot(r1, dj) - xy[j];
			}
			// K_oj u = area (lambda b_o (b_j . u) + mu b_j (b_o . u) + mu (b_o . b_j) u)
			const Real bju = bx[j] * ux + by[j] * uy, bou = bx[o] * ux + by[o] * uy, bob = bx[o] * bx[j] + by[o] * by[j];
			sx += area * (m.lambda * bx[o] * bju + m.mu * bx[j] * bou + m.mu * bob * ux);
			sy += area * (m.lambda * by[o] * bju + m.mu * by[j] * bou + m.mu * bob * uy);
		}
		sum += sx * r0 + sy * r1;
	}
	return w ? sum : -sum;
}

void GridImplicitEuler::MultiplyA(const ParticleData& p, Real h, int drag, const Vec3& target,
                                  const std::vector<Vec3>& w, std::vector<Vec3>& y) const {
	const std::size_t n = p.size();
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) {
			y[i] = Vec3(0, 0, 0);
			continue;
		}
		const Vec3 xi(p.x[i], p.y[i], p.z[i]);
		Vec3 sum = (fem ? p.mass[i] * (1 + h * mass_damping) : p.mass[i]) * w[i];
		if (fem)
			sum += (h * stiffness_damping + h * h) * Membranes(p, i, &w);
		const int ci = int(i) % side_, cj = int(i) / side_;
		for (const auto& nb : kGridNeighbours) {
			const int ni = ci + nb[0], nj = cj + nb[1], kind = nb[2];
			if (ni < 0 || nj < 0 || ni >= side_ || nj >= side_)
				continue;
			if (ks(kind) == 0 && kd(kind) == 0)
				continue;		// ('fem': the bending springs alone)
			const std::size_t j = std::size_t(nj) * side_ + ni;
			const Vec3 d = xi - Vec3(p.x[j], p.y[j], p.z[j]);
			sum -= BlockTimes(d, rest_[kind], ks(kind), kd(kind), h, w[i] - w[j]);
		}
		if ((int)i == drag)
			sum -= MouseBlockTimes(mouse, xi, target, h, w[i]);
		y[i] = sum;
	}
}

// 'esic': an edge (a lower corner, a = 0 the edge right, 1 the edge up) and
// its other end, or false past the grid
static bool EdgeEnd(int side, std::size_t i, int a, std::size_t& j) {
	const int ci = int(i) % side, cj = int(i) / side;
	if (a == 0 ? ci + 1 >= side : cj + 1 >= side) return false;
	j = a == 0 ? i + 1 : i + std::size_t(side);
	return true;
}
static Real& Component(Vec3& v, int a) { return a == 0 ? v.x : v.y; }
static Real Component(const Vec3& v, int a) { return a == 0 ? v.x : v.y; }

void GridImplicitEuler::EsicConstraints(const std::vector<Vec3>& x, std::vector<Vec3>& c) const {
	const Real L = EsicLength();
	for (std::size_t i = 0; i < x.size(); i++) {
		c[i] = Vec3(0, 0, 0);
		for (int a = 0; a < 2; a++) {
			std::size_t j;
			if (EdgeEnd(side_, i, a, j)) Component(c[i], a) = Dot(x[j] - x[i], x[j] - x[i]) / L - L;
		}
	}
}

void GridImplicitEuler::EsicGather(const ParticleData& p, const std::vector<Vec3>& x, const std::vector<Vec3>& w, std::vector<Vec3>& g) const {
	const Real L = EsicLength();
	for (std::size_t i = 0; i < x.size(); i++) {
		if (p.inv_mass[i] == 0) { g[i] = Vec3(0, 0, 0); continue; }
		const int ci = int(i) % side_, cj = int(i) / side_;
		Vec3 sum(0, 0, 0);
		std::size_t j;
		// its own edges (it is their a: dC/dx_a = -2 (x_b - x_a) / L), then
		// those of the particles left and below (it is their b: +2 (x_b - x_a) / L)
		for (int a = 0; a < 2; a++)
			if (EdgeEnd(side_, i, a, j)) sum -= (2 / L) * (x[j] - x[i]) * Component(w[i], a);
		if (ci > 0) sum += (2 / L) * (x[i] - x[i - 1]) * w[i - 1].x;
		if (cj > 0) sum += (2 / L) * (x[i] - x[i - std::size_t(side_)]) * w[i - std::size_t(side_)].y;
		g[i] = p.inv_mass[i] * sum;
	}
}

void GridImplicitEuler::EsicMultiply(const std::vector<Vec3>& x, const std::vector<Vec3>& g, const std::vector<Vec3>& w, std::vector<Vec3>& y) const {
	const Real L = EsicLength();
	for (std::size_t i = 0; i < x.size(); i++) {
		y[i] = Vec3(0, 0, 0);
		for (int a = 0; a < 2; a++) {
			std::size_t j;
			if (EdgeEnd(side_, i, a, j))		// plus the regularisation, a fraction of the diagonal 4 (w_a + w_b)
				Component(y[i], a) = Dot((2 / L) * (x[j] - x[i]), g[j] - g[i]) + esic_regularization * 4 * (inv_mass_[i] + inv_mass_[j]) * Component(w[i], a);
		}
	}
}

void GridImplicitEuler::EsicProject(const ParticleData& p, std::vector<Vec3>& x) {
	const std::size_t n = x.size();
	inv_mass_.assign(p.inv_mass.begin(), p.inv_mass.end());
	for (int it = 0; it < newton_iterations; it++) {
		// (dC W dC^T) y = C, from y = 0; then x -= W dC^T y
		EsicConstraints(x, b_);
		for (std::size_t i = 0; i < n; i++) x_[i] = Vec3(0, 0, 0);
		GpuConjugateGradients(b_, x_, r_, p_, u_, projection_iterations, projection_tolerance,
		                      [&](const std::vector<Vec3>& w, std::vector<Vec3>& y) {
			                      EsicGather(p, x, w, g_);
			                      EsicMultiply(x, g_, w, y);
		                      });
		EsicGather(p, x, x_, g_);
		for (std::size_t i = 0; i < n; i++) x[i] -= g_[i];
	}
	// how far it got: the largest strain of an edge
	const Real L = EsicLength();
	esic_worst_ = 0;
	for (std::size_t i = 0; i < n; i++)
		for (int a = 0; a < 2; a++) {
			std::size_t j;
			if (EdgeEnd(side_, i, a, j)) esic_worst_ = std::max(esic_worst_, std::fabs(Length(x[j] - x[i]) - L) / L);
		}
}

void GridImplicitEuler::Step(ParticleData& p, Real h, int drag, const Vec3& target, const Collide& collide) {
	const std::size_t n = p.size();
	auto pos = [&](std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); };
	auto vel = [&](std::size_t i) { return Vec3(p.vx[i], p.vy[i], p.vz[i]); };
	// 'fem': each triangle's rotation, from the positions now (shaders/fem/rotation.frag)
	if (fem)
		for (int j = 0; j + 1 < side_; j++)
			for (int i = 0; i + 1 < side_; i++)
				for (int t = 0; t < 2; t++) {
					const std::size_t k = std::size_t(j * side_ + i);
					int c[3];
					GridGroupTriangle(side_, side_, i, j, 0, i % 2, j % 2, t, c);		// the quad's triangle t
					const Real* d = Triangle(k, t);
					const Vec3 d1 = pos(std::size_t(c[1])) - pos(std::size_t(c[0])), d2 = pos(std::size_t(c[2])) - pos(std::size_t(c[0]));
					const Vec3 f[2] = { d1 * d[0] + d2 * d[2], d1 * d[1] + d2 * d[3] };		// F = Ds Dm^-1
					PolarRotation(f, &rot_[4 * k + 2 * std::size_t(t)]);
				}

	// b = M v + h f - h (df/dv) v, 0 for a pinned particle
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) {
			b_[i] = Vec3(0, 0, 0);
			continue;
		}
		const Vec3 xi = pos(i), vi = vel(i);
		const Real m = p.mass[i];
		Vec3 f = m * (forces.gravity + forces.damping * vi), dv(0, 0, 0);
		const int ci = int(i) % side_, cj = int(i) / side_;
		for (const auto& nb : kGridNeighbours) {
			const int ni = ci + nb[0], nj = cj + nb[1], kind = nb[2];
			if (ni < 0 || nj < 0 || ni >= side_ || nj >= side_)
				continue;
			if (ks(kind) == 0 && kd(kind) == 0)
				continue;		// ('fem': the bending springs alone)
			const std::size_t j = std::size_t(nj) * side_ + ni;
			const Vec3 d = xi - pos(j), w = vi - vel(j);
			const Real l = Length(d);
			if (l < Real(1e-6))
				continue;
			const Vec3 nrm = d / l;
			f += (-ks(kind) * (l - rest_[kind]) + kd(kind) * Dot(w, nrm)) * nrm;
			dv += (kd(kind) * Dot(nrm, w)) * nrm;		// (df/dv) v of this spring
		}
		if (fem)
			f += Membranes(p, i, nullptr);
		if ((int)i == drag) {
			f += mouse.Force(xi, vi, target);
			const Vec3 dm = xi - target;
			const Real len = Length(dm);
			if (len >= Real(1e-6))
				dv += (mouse.kd * Dot(dm / len, vi)) * (dm / len);
		}
		b_[i] = m * vi + h * f - h * dv;
	}

	// conjugate gradients from the current velocities (the paper's form)
	for (std::size_t i = 0; i < n; i++)
		x_[i] = p.inv_mass[i] == 0 ? Vec3(0, 0, 0) : vel(i);
	residual_ = GpuConjugateGradients(b_, x_, r_, p_, u_, iterations, tolerance,
	                                  [&](const std::vector<Vec3>& w, std::vector<Vec3>& y) { MultiplyA(p, h, drag, target, w, y); });

	// 'esic': x_0 = x + h v~ (esic/predict.frag), projected onto the
	// constraints, and v' = (x_j - x) / h (esic/velocity.frag)
	if (esic) {
		for (std::size_t i = 0; i < n; i++)
			next_[i] = p.inv_mass[i] != 0 ? pos(i) + h * x_[i] : (int)i == drag ? target : pos(i);
		EsicProject(p, next_);
		for (std::size_t i = 0; i < n; i++) x_[i] = p.inv_mass[i] != 0 ? (next_[i] - pos(i)) / h : Vec3(0, 0, 0);
	}
	// x' = x + h v'; a pinned particle stays or follows the mouse
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] != 0) {
			next_[i] = pos(i) + h * x_[i];
			vel_[i] = x_[i];
		} else {
			next_[i] = (int)i == drag ? target : pos(i);
			vel_[i] = Vec3(0, 0, 0);
		}
	}
	for (std::size_t i = 0; i < n; i++) { p.x[i] = next_[i].x; p.y[i] = next_[i].y; p.z[i] = next_[i].z; }
	// the colliders and strain limiting (GridEndStep; next_ and b_ its scratch)
	GridEndStep(p, side_, rest_, h, collide, friction, strain_limit && !fem && !esic, max_stretch, strain_passes, vel_, next_, b_);
	for (std::size_t i = 0; i < n; i++) { p.vx[i] = vel_[i].x; p.vy[i] = vel_[i].y; p.vz[i] = vel_[i].z; }
}

}	// namespace opencloth
