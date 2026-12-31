// Last modified: 31 December 2026
// src/grid_imex.cpp: see opencloth/grid_imex.h
#include "opencloth/grid_imex.h"

#include "opencloth/jacobi_verlet.h"		// kGridNeighbours

#include <cmath>

namespace opencloth {

const int kGridSpringDirections[6][3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 1, 1, 1 }, { 1, -1, 1 }, { 2, 0, 2 }, { 0, 2, 2 } };

void GridImex::Init(const ParticleData& p, int quads, Real spacing) {
	side_ = quads + 1;
	rest_[0] = spacing;
	rest_[1] = spacing * std::sqrt(Real(2));
	rest_[2] = 2 * spacing;
	for (auto* v : { &b_, &y_, &r_, &d_, &u_, &vel_, &a_, &b2_ })
		v->assign(p.size(), Vec3(0, 0, 0));
	residual_ = 0;
	last_w_ = Vec3(0, 0, 0);
	pivot_ = FindHeldPivot(p);
}

void GridImex::MultiplyA(const ParticleData& p, Real h, const std::vector<Vec3>& w, std::vector<Vec3>& u) const {
	const Real h2 = h * h;
	for (std::size_t i = 0; i < p.size(); i++) {
		if (p.inv_mass[i] == 0) {
			u[i] = Vec3(0, 0, 0);
			continue;
		}
		Vec3 sum = p.mass[i] * w[i];
		const int ci = int(i) % side_, cj = int(i) / side_;
		for (const auto& nb : kGridNeighbours) {
			const int ni = ci + nb[0], nj = cj + nb[1];
			if (ni < 0 || nj < 0 || ni >= side_ || nj >= side_)
				continue;
			sum += (h2 * ks(nb[2])) * (w[i] - w[std::size_t(nj) * side_ + ni]);
		}
		u[i] = sum;
	}
}

void GridImex::Step(ParticleData& p, Real h, int drag, const Vec3& target, const GridCollide& collide) {
	const std::size_t n = p.size();
	auto pos = [&](std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); };
	auto vel = [&](std::size_t i) { return Vec3(p.vx[i], p.vy[i], p.vz[i]); };

	// 1. the forces at the start (imex/forces.frag: mass_spring/forces.glsl,
	// kd 0 with implicit damping); 0 for a pinned particle
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) {
			b_[i] = Vec3(0, 0, 0);
			continue;
		}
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
			const Real kdk = implicit_damping ? Real(0) : kd(kind);
			const Real s = -ks(kind) * (l - rest_[kind]) + kdk * (Dot(vi - vel(j), d) / l);
			f += (s / l) * d;
		}
		if ((int)i == drag)
			f += mouse.Force(xi, vi, target);
		b_[i] = f;
	}
	for (std::size_t i = 0; i < n; i++) vel_[i] = vel(i);

	// 2. the springs' damping, exactly, group by group (imex/damping.frag)
	for (int dir = 0; implicit_damping && dir < 6; dir++) {
		const int di = kGridSpringDirections[dir][0], dj = kGridSpringDirections[dir][1];
		const Real k = -kd(kGridSpringDirections[dir][2]);		// kd negative = damping
		if (k <= 0)
			continue;
		for (int group = 0; group < 2; group++)
			for (int cj = 0; cj < side_; cj++)
				for (int ci = 0; ci < side_; ci++) {
					const int ni = ci + di, nj = cj + dj;
					if (GridDampingGroup(dir, ci, cj) != group || ni < 0 || nj < 0 || ni >= side_ || nj >= side_)
						continue;
					const std::size_t a = std::size_t(cj) * side_ + ci, b = std::size_t(nj) * side_ + ni;
					const Real wa = p.inv_mass[a], wb = p.inv_mass[b], w = wa + wb;
					if (w <= 0)
						continue;
					const Vec3 d = pos(a) - pos(b);
					const Real len = Length(d);
					if (len < Real(1e-12))
						continue;
					const Vec3 u = d / len;
					const Real change = Dot(vel_[a] - vel_[b], u) * (std::exp(-k * h * w) - Real(1));
					vel_[a] += ((wa / w) * change) * u;
					vel_[b] -= ((wb / w) * change) * u;
				}
	}

	// 3. A y = f by conjugate gradients from the last y (linear_algebra/cg_*.frag)
	MultiplyA(p, h, y_, u_);
	Real bb = 0;
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) y_[i] = Vec3(0, 0, 0);
		r_[i] = b_[i] - u_[i];
		d_[i] = r_[i];
		bb += Dot(b_[i], b_[i]);
	}
	const Real stop = tolerance * tolerance * bb;
	Real rr = 0;
	for (std::size_t i = 0; i < n; i++) rr += Dot(r_[i], r_[i]);
	for (int it = 0; it < iterations; it++) {
		MultiplyA(p, h, d_, u_);
		Real dr = 0, dg = 0, db = 0, da = 0;		// r.r, p.u, r.u, u.u
		for (std::size_t i = 0; i < n; i++) {
			dr += Dot(r_[i], r_[i]); dg += Dot(d_[i], u_[i]);
			db += Dot(r_[i], u_[i]); da += Dot(u_[i], u_[i]);
		}
		rr = dr;
		if (dr <= stop || dg <= 0)
			continue;		// converged: the GPU's passes change nothing either
		const Real alpha = dr / dg;
		const Real next = dr - 2 * alpha * db + alpha * alpha * da;
		const Real beta = next / dr;
		for (std::size_t i = 0; i < n; i++) {
			y_[i] += alpha * d_[i];
			r_[i] -= alpha * u_[i];
			d_[i] = r_[i] + beta * d_[i];
		}
		rr = next;
	}
	residual_ = bb > 0 ? std::sqrt(rr / bb) : Real(0);

	// 4. the corrector (imex/moments.frag, the reductions, imex/rotation.frag),
	// about the centre of mass or the held particles
	Vec3 xg(0, 0, 0), w(0, 0, 0);
	if (correct_rotation) {
		Vec3 mx(0, 0, 0);
		Real total = 0;
		for (std::size_t i = 0; i < n; i++) {
			mx += p.mass[i] * pos(i);
			total += p.mass[i];
		}
		xg = mx / total;
		const HeldPivot held = pivot();
		if (held.mode != HeldPivot::kFree) xg = held.point;
		Vec3 dl(0, 0, 0), diag(0, 0, 0), off(0, 0, 0);		// inertia: xx, yy, zz; xy, xz, yz
		for (std::size_t i = 0; i < n; i++) {
			if (p.inv_mass[i] == 0) continue;
			const Vec3 r = pos(i) - xg;
			const Real m = p.mass[i];
			dl += Cross(r, h * (m * y_[i] - b_[i]));
			const Real rr2 = Dot(r, r);
			diag += m * Vec3(rr2 - r.x * r.x, rr2 - r.y * r.y, rr2 - r.z * r.z);
			off += m * Vec3(-r.x * r.y, -r.x * r.z, -r.y * r.z);
		}
		Mat3 inertia;
		inertia.c[0] = Vec3(diag.x, off.x, off.y);
		inertia.c[1] = Vec3(off.x, diag.y, off.z);
		inertia.c[2] = Vec3(off.y, off.z, diag.z);
		w = CorrectorRotation(held, inertia, dl);
	}
	last_w_ = w;

	// 5. the velocities and positions (imex/integrate.frag)
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) {
			vel_[i] = Vec3(0, 0, 0);
			if ((int)i == drag) { p.x[i] = target.x; p.y[i] = target.y; p.z[i] = target.z; }
			continue;
		}
		const Vec3 x = pos(i);
		const Vec3 v = vel_[i] + h * y_[i] - Cross(w, x - xg);
		vel_[i] = v;
		p.x[i] = x.x + h * v.x; p.y[i] = x.y + h * v.y; p.z[i] = x.z + h * v.z;
	}
	GridEndStep(p, side_, rest_, h, collide, friction, strain_limit, max_stretch, strain_passes, vel_, a_, b2_);
	for (std::size_t i = 0; i < n; i++) { p.vx[i] = vel_[i].x; p.vy[i] = vel_[i].y; p.vz[i] = vel_[i].z; }
}

}	// namespace opencloth
