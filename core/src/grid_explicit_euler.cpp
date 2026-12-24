// Last modified: 24 December 2026
// src/grid_explicit_euler.cpp: see opencloth/grid_explicit_euler.h
#include "opencloth/grid_explicit_euler.h"

#include "opencloth/colliders.h"
#include "opencloth/jacobi_verlet.h"		// kGridNeighbours

#include <cmath>

namespace opencloth {

void GridEndStep(ParticleData& p, int side, const Real rest[3], Real h, const GridCollide& collide, Real friction,
                 bool strain_limit, Real max_stretch, int passes, std::vector<Vec3>& vel, std::vector<Vec3>& a,
                 std::vector<Vec3>& b) {
	const std::size_t n = p.size();
	auto pos = [&](std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); };
	// the colliders: pushed out, the velocity loses its part into the surface
	for (std::size_t i = 0; i < n; i++) a[i] = pos(i);
	collide(p.x.data(), p.y.data(), p.z.data(), n);
	for (std::size_t i = 0; i < n; i++) {
		const Vec3 push = pos(i) - a[i];
		const Real len = Length(push);
		if (len > 0)
			vel[i] = ContactVelocity(vel[i], push / len, friction);
	}
	// strain limiting, Jacobi passes from the positions of the last; as in
	// Provot's (and opencloth::LimitStrain), the velocity changes by the
	// correction / h
	for (int pass = 0; strain_limit && pass < passes; pass++) {
		for (std::size_t i = 0; i < n; i++) {
			Vec3 x = pos(i), v = vel[i];
			if (p.inv_mass[i] != 0) {
				const int ci = int(i) % side, cj = int(i) / side;
				Vec3 correction(0, 0, 0);
				Real stretched = 0;
				for (int k = 0; k < 8; k++) {		// structural and shear
					const int ni = ci + kGridNeighbours[k][0], nj = cj + kGridNeighbours[k][1], kind = kGridNeighbours[k][2];
					if (ni < 0 || nj < 0 || ni >= side || nj >= side)
						continue;
					const std::size_t j = std::size_t(nj) * side + ni;
					const Vec3 d = pos(j) - x;
					const Real l = Length(d), limit = max_stretch * rest[kind];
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
			a[i] = x;
			b[i] = v;
		}
		for (std::size_t i = 0; i < n; i++) {
			p.x[i] = a[i].x; p.y[i] = a[i].y; p.z[i] = a[i].z;
			vel[i] = b[i];
		}
	}
}

void GridExplicitEuler::Init(const ParticleData& p, int quads, Real spacing) {
	side_ = quads + 1;
	rest_[0] = spacing;
	rest_[1] = spacing * std::sqrt(Real(2));
	rest_[2] = 2 * spacing;
	for (auto* v : { &next_, &vel_, &a_, &b_ })
		v->assign(p.size(), Vec3(0, 0, 0));
}

Vec3 GridExplicitEuler::Force(const ParticleData& p, std::size_t i, int drag, const Vec3& target) const {
	auto pos = [&](std::size_t k) { return Vec3(p.x[k], p.y[k], p.z[k]); };
	auto vel = [&](std::size_t k) { return Vec3(p.vx[k], p.vy[k], p.vz[k]); };
	const Vec3 xi = pos(i), vi = vel(i);
	Vec3 f = p.mass[i] * (forces.gravity + forces.damping * vi);
	const int ci = int(i) % side_, cj = int(i) / side_;
	for (const auto& nb : kGridNeighbours) {
		const int ni = ci + nb[0], nj = cj + nb[1], kind = nb[2];
		if (ni < 0 || nj < 0 || ni >= side_ || nj >= side_)
			continue;
		const std::size_t j = std::size_t(nj) * side_ + ni;
		const Vec3 d = xi - pos(j);
		const Real l = Length(d);
		if (l == 0)
			continue;
		const Real s = -ks(kind) * (l - rest_[kind]) + kd(kind) * (Dot(vi - vel(j), d) / l);
		f += (s / l) * d;
	}
	if ((int)i == drag)
		f += mouse.Force(xi, vi, target);
	return f;
}

void GridExplicitEuler::Step(ParticleData& p, Real h, int drag, const Vec3& target, const GridCollide& collide) {
	const std::size_t n = p.size();
	auto pos = [&](std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); };
	auto vel = [&](std::size_t i) { return Vec3(p.vx[i], p.vy[i], p.vz[i]); };
	if (integrator == kMidpoint || integrator == kRK4) {
		// 1. the stages of opencloth::IntegrateMidpoint or IntegrateRK4 with
		// the grid's forces; a pinned particle's force is 0 and it is at rest,
		// so it stays where it was, then follows the mouse
		// (explicit_euler/stage.frag)
		if (f_.size() != n)
			f_.resize(n);
		for (std::size_t i = 0; i < n; i++)
			if (p.inv_mass[i] == 0) p.vx[i] = p.vy[i] = p.vz[i] = 0;
		auto compute_forces = [&]() {
			for (std::size_t i = 0; i < n; i++) {
				const Vec3 f = p.inv_mass[i] == 0 ? Vec3(0, 0, 0) : Force(p, i, drag, target);
				f_.set(i, f.x, f.y, f.z);
			}
		};
		compute_forces();
		if (integrator == kMidpoint)
			IntegrateMidpoint(p, f_, h, compute_forces);
		else
			IntegrateRK4(p, f_, h, compute_forces);
		for (std::size_t i = 0; i < n; i++) {
			if ((int)i == drag && p.inv_mass[i] == 0) { p.x[i] = target.x; p.y[i] = target.y; p.z[i] = target.z; }
			vel_[i] = vel(i);
		}
	} else {
		// 1. each particle's force from the positions and velocities before
		// the step (mass_spring/forces.glsl), then its velocity and position
		for (std::size_t i = 0; i < n; i++) {
			if (p.inv_mass[i] == 0) {
				next_[i] = (int)i == drag ? target : pos(i);
				vel_[i] = Vec3(0, 0, 0);
				continue;
			}
			const Vec3 xi = pos(i), vi = vel(i);
			const Vec3 f = Force(p, i, drag, target);
			vel_[i] = vi + f * (h / p.mass[i]);
			next_[i] = xi + h * (integrator == kSemiImplicitEuler ? vel_[i] : vi);
		}
		for (std::size_t i = 0; i < n; i++) { p.x[i] = next_[i].x; p.y[i] = next_[i].y; p.z[i] = next_[i].z; }
	}
	// 2. the colliders and strain limiting
	GridEndStep(p, side_, rest_, h, collide, friction, strain_limit, max_stretch, strain_passes, vel_, a_, b_);
	for (std::size_t i = 0; i < n; i++) { p.vx[i] = vel_[i].x; p.vy[i] = vel_[i].y; p.vz[i] = vel_[i].z; }
}

}	// namespace opencloth
