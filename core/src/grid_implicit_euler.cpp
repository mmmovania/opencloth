// Last modified: 16 December 2026
// src/grid_implicit_euler.cpp: see opencloth/grid_implicit_euler.h
#include "opencloth/grid_implicit_euler.h"

#include "opencloth/colliders.h"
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
// the mouse spring at x times w: (h kv + h^2 kx) w (MouseJacobians in mass_spring.cpp)
inline Vec3 MouseBlockTimes(const MouseSpring& s, const Vec3& x, const Vec3& target, Real h, const Vec3& w) {
	const Vec3 d = x - target;
	const Real len = Length(d);
	if (len < Real(1e-6))
		return (-h * h * s.ks) * w;
	const Vec3 n = d / len;
	const Vec3 along = Dot(n, w) * n;
	const Vec3 kx = len * s.ks <= s.max_force ? -s.ks * w : -(s.max_force / len) * (w - along);
	return h * s.kd * along + h * h * kx;
}
}	// namespace

void GridImplicitEuler::Init(const ParticleData& p, int quads, Real spacing) {
	side_ = quads + 1;
	rest_[0] = spacing;
	rest_[1] = spacing * std::sqrt(Real(2));
	rest_[2] = 2 * spacing;
	const std::size_t n = p.size();
	for (auto* v : { &b_, &x_, &r_, &p_, &u_, &next_, &vel_ })
		v->assign(n, Vec3(0, 0, 0));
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
		Vec3 sum = p.mass[i] * w[i];
		const int ci = int(i) % side_, cj = int(i) / side_;
		for (const auto& nb : kGridNeighbours) {
			const int ni = ci + nb[0], nj = cj + nb[1], kind = nb[2];
			if (ni < 0 || nj < 0 || ni >= side_ || nj >= side_)
				continue;
			const std::size_t j = std::size_t(nj) * side_ + ni;
			const Vec3 d = xi - Vec3(p.x[j], p.y[j], p.z[j]);
			sum -= BlockTimes(d, rest_[kind], ks(kind), kd(kind), h, w[i] - w[j]);
		}
		if ((int)i == drag)
			sum -= MouseBlockTimes(mouse, xi, target, h, w[i]);
		y[i] = sum;
	}
}

void GridImplicitEuler::Step(ParticleData& p, Real h, int drag, const Vec3& target, const Collide& collide) {
	const std::size_t n = p.size();
	auto pos = [&](std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); };
	auto vel = [&](std::size_t i) { return Vec3(p.vx[i], p.vy[i], p.vz[i]); };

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
			const std::size_t j = std::size_t(nj) * side_ + ni;
			const Vec3 d = xi - pos(j), w = vi - vel(j);
			const Real l = Length(d);
			if (l < Real(1e-6))
				continue;
			const Vec3 nrm = d / l;
			f += (-ks(kind) * (l - rest_[kind]) + kd(kind) * Dot(w, nrm)) * nrm;
			dv += (kd(kind) * Dot(nrm, w)) * nrm;		// (df/dv) v of this spring
		}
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
	MultiplyA(p, h, drag, target, x_, u_);
	Real bb = 0;
	for (std::size_t i = 0; i < n; i++) {
		r_[i] = b_[i] - u_[i];
		p_[i] = r_[i];
		bb += Dot(b_[i], b_[i]);
	}
	const Real stop = tolerance * tolerance * bb;
	Real rr = 0;
	for (int it = 0; it < iterations; it++) {
		MultiplyA(p, h, drag, target, p_, u_);
		Real dr = 0, dg = 0, db = 0, da = 0;		// r.r, p.u, r.u, u.u
		for (std::size_t i = 0; i < n; i++) {
			dr += Dot(r_[i], r_[i]); dg += Dot(p_[i], u_[i]);
			db += Dot(r_[i], u_[i]); da += Dot(u_[i], u_[i]);
		}
		rr = dr;
		if (dr <= stop || dg <= 0)
			continue;		// converged: the GPU's passes change nothing either
		const Real alpha = dr / dg;
		const Real next = dr - 2 * alpha * db + alpha * alpha * da;
		const Real beta = next / dr;
		for (std::size_t i = 0; i < n; i++) {
			x_[i] += alpha * p_[i];
			r_[i] -= alpha * u_[i];
			p_[i] = r_[i] + beta * p_[i];
		}
		rr = next;
	}
	residual_ = bb > 0 ? std::sqrt(rr / bb) : Real(0);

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
	// the colliders: pushed out, the velocity loses its part into the surface
	collide(p.x.data(), p.y.data(), p.z.data(), n);
	for (std::size_t i = 0; i < n; i++) {
		const Vec3 push = pos(i) - next_[i];
		const Real len = Length(push);
		if (len > 0)
			vel_[i] = ContactVelocity(vel_[i], push / len, friction);
	}

	// strain limiting, 'strain_passes' Jacobi passes from the positions of the
	// last; as in Provot's (and opencloth::LimitStrain), the velocity changes by
	// the correction / h
	for (int pass = 0; strain_limit && pass < strain_passes; pass++) {
		for (std::size_t i = 0; i < n; i++) {
			Vec3 x = pos(i), v = vel_[i];
			if (p.inv_mass[i] != 0) {
				const int ci = int(i) % side_, cj = int(i) / side_;
				Vec3 correction(0, 0, 0);
				Real stretched = 0;
				for (int k = 0; k < 8; k++) {		// structural and shear
					const int ni = ci + kGridNeighbours[k][0], nj = cj + kGridNeighbours[k][1], kind = kGridNeighbours[k][2];
					if (ni < 0 || nj < 0 || ni >= side_ || nj >= side_)
						continue;
					const std::size_t j = std::size_t(nj) * side_ + ni;
					const Vec3 d = pos(j) - x;
					const Real l = Length(d), limit = max_stretch * rest_[kind];
					if (l > limit) {
						correction += ((p.inv_mass[j] == 0 ? Real(1) : Real(0.5)) * (l - limit) / l) * d;
						stretched += 1;
					}
				}
				if (stretched > 0) {
					x += correction / stretched;
					v += correction / (stretched * h);
				}
			}
			next_[i] = x;
			b_[i] = v;		// b is free now: the new velocities
		}
		for (std::size_t i = 0; i < n; i++) {
			p.x[i] = next_[i].x; p.y[i] = next_[i].y; p.z[i] = next_[i].z;
			vel_[i] = b_[i];
		}
	}
	for (std::size_t i = 0; i < n; i++) { p.vx[i] = vel_[i].x; p.vy[i] = vel_[i].y; p.vz[i] = vel_[i].z; }
}

}	// namespace opencloth
