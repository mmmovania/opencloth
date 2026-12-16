// Last modified: 16 December 2026
// src/grid_spring_verlet.cpp: see opencloth/grid_spring_verlet.h
#include "opencloth/grid_spring_verlet.h"

#include "opencloth/colliders.h"
#include "opencloth/jacobi_verlet.h"		// kGridNeighbours

#include <cmath>

namespace opencloth {

void GridSpringVerlet::Init(const ParticleData& p, int quads, Real spacing) {
	side_ = quads + 1;
	rest_[0] = spacing;
	rest_[1] = spacing * std::sqrt(Real(2));
	rest_[2] = 2 * spacing;
	px_ = p.x; py_ = p.y; pz_ = p.z;
	nx_.assign(p.size(), 0); ny_.assign(p.size(), 0); nz_.assign(p.size(), 0);
	qx_.assign(p.size(), 0); qy_.assign(p.size(), 0); qz_.assign(p.size(), 0);
}

void GridSpringVerlet::Step(ParticleData& p, Real h, int drag, const Vec3& target, const Collide& collide) {
	const std::size_t n = p.size();
	auto pos = [&](std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); };
	auto vel = [&](std::size_t i) { return Vec3(p.x[i] - px_[i], p.y[i] - py_[i], p.z[i] - pz_[i]) / h; };
	// 1. forces and Verlet: next positions in n*, the current ones become the previous
	for (std::size_t i = 0; i < n; i++) {
		Vec3 x = pos(i);
		if (p.inv_mass[i] != 0) {
			const Vec3 v = vel(i);
			Vec3 f = p.mass[i] * (forces.gravity + forces.damping * v);
			const int ci = int(i) % side_, cj = int(i) / side_;
			for (const auto& nb : kGridNeighbours) {
				const int ni = ci + nb[0], nj = cj + nb[1], kind = nb[2];
				if (ni < 0 || nj < 0 || ni >= side_ || nj >= side_)
					continue;
				const std::size_t j = std::size_t(nj) * side_ + ni;
				const Vec3 d = x - pos(j);
				const Real l = Length(d);
				if (l == 0)
					continue;
				const Real s = -ks(kind) * (l - rest_[kind]) + kd(kind) * (Dot(v - vel(j), d) / l);
				f += (s / l) * d;
			}
			if ((int)i == drag)
				f += mouse.Force(x, v, target);
			x += (x - Vec3(px_[i], py_[i], pz_[i])) + (h * h * p.inv_mass[i]) * f;
		} else if ((int)i == drag) {
			x = target;		// a pinned particle follows the mouse
		}
		nx_[i] = x.x; ny_[i] = x.y; nz_[i] = x.z;
	}
	px_ = p.x; py_ = p.y; pz_ = p.z;
	p.x = nx_; p.y = ny_; p.z = nz_;

	// 2. strain limiting, from the positions of pass 1; x_prev moves with x
	for (std::size_t i = 0; i < n; i++) {
		Vec3 x = pos(i), prev(px_[i], py_[i], pz_[i]);
		if (strain_limit && p.inv_mass[i] != 0) {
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
				const Vec3 moved = correction / stretched;
				x += moved;
				prev += moved;
			}
		}
		nx_[i] = x.x; ny_[i] = x.y; nz_[i] = x.z;
		qx_[i] = prev.x; qy_[i] = prev.y; qz_[i] = prev.z;
	}
	// the colliders: pushed out, the velocity loses its part into the surface
	p.x = nx_; p.y = ny_; p.z = nz_;
	collide(p.x.data(), p.y.data(), p.z.data(), n);
	for (std::size_t i = 0; i < n; i++) {
		const Vec3 push(p.x[i] - nx_[i], p.y[i] - ny_[i], p.z[i] - nz_[i]);
		const Real len = Length(push);
		if (len > 0) {
			const Vec3 x(nx_[i], ny_[i], nz_[i]), v = x - Vec3(qx_[i], qy_[i], qz_[i]);
			const Vec3 kept = ContactVelocity(v, push / len, friction);
			qx_[i] = p.x[i] - kept.x; qy_[i] = p.y[i] - kept.y; qz_[i] = p.z[i] - kept.z;
		}
	}
	px_ = qx_; py_ = qy_; pz_ = qz_;
	for (std::size_t i = 0; i < n; i++) {
		p.vx[i] = (p.x[i] - px_[i]) / h;
		p.vy[i] = (p.y[i] - py_[i]) / h;
		p.vz[i] = (p.z[i] - pz_[i]) / h;
	}
}

Real VerletStableStep(const SpringRates& r) {
	const Real d = r.damping, w2 = r.stiffness;
	if (w2 <= 0)
		return d > 0 ? 2 / d : Real(1e30);
	return (std::sqrt(d * d + 4 * w2) - d) / w2;
}

}	// namespace opencloth
