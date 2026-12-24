// Last modified: 24 December 2026
// src/grid_xpbd.cpp: see opencloth/grid_xpbd.h
#include "opencloth/grid_xpbd.h"

#include "opencloth/grid_imex.h"		// kGridSpringDirections, GridDampingGroup

#include <algorithm>
#include <cmath>

namespace opencloth {

namespace {
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
inline void Move(ParticleData& p, std::size_t i, const Vec3& d) { p.x[i] += d.x; p.y[i] += d.y; p.z[i] += d.z; }
}	// namespace

void GridXpbd::Init(const ParticleData& p, int quads, Real spacing) {
	side_ = quads + 1;
	rest_[0] = spacing;
	rest_[1] = spacing * std::sqrt(Real(2));
	rest_[2] = 2 * spacing;
	start_.resize(p.size());
	for (std::size_t i = 0; i < p.size(); i++) start_[i] = Pos(p, i);		// at rest: x_prev = x
	sum_.assign(p.size(), Vec3(0, 0, 0));
	lambda_.assign(6 * p.size(), 0);
	last_h_ = 0;
}

Real GridXpbd::Solve(const ParticleData& p, std::size_t a, std::size_t b, int kind, Real h, Real lambda, Vec3& n) const {
	const Real wa = p.inv_mass[a], wb = p.inv_mass[b];
	const Vec3 d = Pos(p, a) - Pos(p, b);
	const Real l = Length(d);
	if (!(l > Real(1e-9)) || wa + wb <= 0)
		return 0;
	n = d / l;
	const Real alpha = Alpha(kind, h), gamma = Gamma(kind, h);
	const Real drift = Dot(n, (Pos(p, a) - start_[a]) - (Pos(p, b) - start_[b]));
	return (-(l - rest_[kind]) - alpha * lambda - gamma * drift) / ((1 + gamma) * (wa + wb) + alpha);
}

void GridXpbd::Step(ParticleData& p, Real h, int drag, const Vec3& target, const GridCollide& collide) {
	const std::size_t n = p.size();
	const int side = side_;
	// 1. predict (pbd/integrate.frag with damping h / h_last); x_n the positions before
	const Real ratio = last_h_ > 0 ? h / last_h_ : Real(1);
	for (std::size_t i = 0; i < n; i++) {
		const Vec3 x = Pos(p, i);
		Vec3 q = x;
		if (p.inv_mass[i] != 0)
			q = x + ratio * (x - start_[i]) + gravity * (h * h);
		else if ((int)i == drag)
			q = target;		// a pinned particle follows the mouse
		start_[i] = x;
		p.x[i] = q.x; p.y[i] = q.y; p.z[i] = q.z;
	}
	last_h_ = h;
	std::fill(lambda_.begin(), lambda_.end(), Real(0));
	lambda_mouse_ = 0;
	bool on[3];
	for (int k = 0; k < 3; k++) on[k] = ks(k) > 0;

	for (int it = 0; it < iterations; it++) {
		if (!jacobi) {
			// 2. group by group (xpbd/group.frag, one pass each)
			for (int dir = 0; dir < 6; dir++) {
				const int di = kGridSpringDirections[dir][0], dj = kGridSpringDirections[dir][1], kind = kGridSpringDirections[dir][2];
				if (!on[kind])
					continue;
				for (int group = 0; group < 2; group++)
					for (int cj = 0; cj < side; cj++)
						for (int ci = 0; ci < side; ci++) {
							const int ni = ci + di, nj = cj + dj;
							if (GridDampingGroup(dir, ci, cj) != group || ni < 0 || nj < 0 || ni >= side || nj >= side)
								continue;
							const std::size_t a = std::size_t(cj) * side + ci, b = std::size_t(nj) * side + ni;
							Vec3 u;
							Real& lambda = lambda_[6 * a + std::size_t(dir)];
							const Real dl = Solve(p, a, b, kind, h, lambda, u);
							if (dl == 0) continue;
							Move(p, a, (p.inv_mass[a] * dl) * u);
							Move(p, b, (-p.inv_mass[b] * dl) * u);
							lambda += dl;
						}
			}
		} else {
			// 2. all at once (xpbd/jacobi.frag): every dlambda from the
			// iteration's start, the corrections summed
			std::fill(sum_.begin(), sum_.end(), Vec3(0, 0, 0));
			std::vector<Real> next = lambda_;
			for (int cj = 0; cj < side; cj++)
				for (int ci = 0; ci < side; ci++)
					for (int dir = 0; dir < 6; dir++) {
						const int ni = ci + kGridSpringDirections[dir][0], nj = cj + kGridSpringDirections[dir][1], kind = kGridSpringDirections[dir][2];
						if (!on[kind] || ni < 0 || nj < 0 || ni >= side || nj >= side)
							continue;
						const std::size_t a = std::size_t(cj) * side + ci, b = std::size_t(nj) * side + ni;
						Vec3 u;
						const Real dl = Solve(p, a, b, kind, h, lambda_[6 * a + std::size_t(dir)], u);
						if (dl == 0) continue;
						sum_[a] += (p.inv_mass[a] * dl) * u;
						sum_[b] -= (p.inv_mass[b] * dl) * u;
						next[6 * a + std::size_t(dir)] += relaxation * dl;
					}
			lambda_.swap(next);
			for (std::size_t i = 0; i < n; i++) Move(p, i, relaxation * sum_[i]);
		}
		// the mouse (XpbdSolver's): a zero-length spring, |lambda| / h^2 <= max_force
		if (drag >= 0 && std::size_t(drag) < n && p.inv_mass[std::size_t(drag)] > 0) {
			const std::size_t m = std::size_t(drag);
			const Vec3 d = Pos(p, m) - target;
			const Real len = Length(d);
			if (len > Real(1e-9)) {
				const Real alpha = (mouse.ks > 0 ? Real(1) / mouse.ks : Real(0)) / (h * h), w = p.inv_mass[m];
				Real next = lambda_mouse_ + (-len - alpha * lambda_mouse_) / (w + alpha);
				const Real limit = mouse.max_force * h * h;
				next = std::fmax(-limit, std::fmin(limit, next));
				Move(p, m, (w * (next - lambda_mouse_)) * (d / len));
				lambda_mouse_ = next;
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

Real GridXpbd::MaxStretch(const ParticleData& p) const {
	Real most = 0;
	for (int cj = 0; cj < side_; cj++)
		for (int ci = 0; ci < side_; ci++)
			for (int dir = 0; dir < 4; dir++) {
				const int ni = ci + kGridSpringDirections[dir][0], nj = cj + kGridSpringDirections[dir][1], kind = kGridSpringDirections[dir][2];
				if (ni < 0 || nj < 0 || ni >= side_ || nj >= side_)
					continue;
				const Real l = Length(Pos(p, std::size_t(cj) * side_ + ci) - Pos(p, std::size_t(nj) * side_ + ni));
				most = std::fmax(most, (l - rest_[kind]) / rest_[kind]);
			}
	return most;
}

}	// namespace opencloth
