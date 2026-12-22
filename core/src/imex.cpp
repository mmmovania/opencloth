// Last modified: 22 December 2026
// opencloth/imex.cpp: see opencloth/imex.h.
#include "opencloth/imex.h"

#include <algorithm>
#include <cstdlib>

namespace opencloth {

void Imex::Init(const ParticleData& p, const std::vector<Spring>& springs, Real h) {
	links_.clear();
	for (const Spring& s : springs)
		links_.push_back(Link{ s.a, s.b, s.ks, s.kd < 0 ? -s.kd : Real(0) });
	mass_ = p.mass;
	fixed_.assign(p.size(), 0);
	for (std::size_t i = 0; i < p.size(); i++) fixed_[i] = p.inv_mass[i] == 0;
	h_ = h;
	Build();
}

void Imex::Build() {
	const std::size_t n = mass_.size();
	std::size_t bandwidth = 0;
	for (const Link& l : links_)
		bandwidth = std::max(bandwidth, std::size_t(std::abs(l.a - l.b)));
	filter_.Init(n, bandwidth);
	for (std::size_t i = 0; i < n; i++)
		filter_.Add(i, i, mass_[i]);
	const Real c = h_ * h_;
	for (const Link& l : links_) {
		const Real k = c * l.ks + (filter_damping ? h_ * l.kd : Real(0));
		const bool fa = fixed_[std::size_t(l.a)] != 0, fb = fixed_[std::size_t(l.b)] != 0;
		// a fixed particle does not move: its spring holds the free one in
		// full (on its diagonal), and nothing reaches the fixed one
		if (!fa) filter_.Add(l.a, l.a, k);
		if (!fb) filter_.Add(l.b, l.b, k);
		if (!fa && !fb) filter_.Add(l.a, l.b, -k);
	}
	ready_ = filter_.Factor();
	bx_.resize(n); by_.resize(n); bz_.resize(n);
}

void Imex::Step(ParticleData& p, const Vec3Array& f, Real h) {
	const std::size_t n = p.size();
	bool pins = fixed_.size() != n;
	for (std::size_t i = 0; !pins && i < n; i++) pins = fixed_[i] != (p.inv_mass[i] == 0);
	if (h != h_ || mass_.size() != n || !ready_ || pins) {
		mass_ = p.mass;
		fixed_.assign(n, 0);
		for (std::size_t i = 0; i < n; i++) fixed_[i] = p.inv_mass[i] == 0;
		h_ = h;
		Build();
	}
	// predictor: the forces filtered over the cloth, f' = M A^-1 f
	bx_ = f.x; by_ = f.y; bz_ = f.z;
	filter_.Solve(bx_.data());
	filter_.Solve(by_.data());
	filter_.Solve(bz_.data());
	for (std::size_t i = 0; i < n; i++) {
		const bool fixed = p.inv_mass[i] == 0;
		bx_[i] = fixed ? Real(0.0) : p.mass[i] * bx_[i];
		by_[i] = fixed ? Real(0.0) : p.mass[i] * by_[i];
		bz_[i] = fixed ? Real(0.0) : p.mass[i] * bz_[i];
	}
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) continue;
		const Real s = h / p.mass[i];
		p.vx[i] += bx_[i] * s;
		p.vy[i] += by_[i] * s;
		p.vz[i] += bz_[i] * s;
	}
	// corrector: remove the angular momentum the filter added, about the centre of mass
	Vec3 xg(0, 0, 0);
	Real total = 0;
	for (std::size_t i = 0; i < n; i++) {
		xg += p.mass[i] * Vec3(p.x[i], p.y[i], p.z[i]);
		total += p.mass[i];
	}
	xg = xg / total;
	Vec3 w(0, 0, 0);
	if (correct_rotation) {
		Vec3 dl(0, 0, 0);
		Mat3 inertia;
		for (std::size_t i = 0; i < n; i++) {
			if (p.inv_mass[i] == 0) continue;
			const Vec3 r = Vec3(p.x[i], p.y[i], p.z[i]) - xg;
			dl += Cross(r, (Vec3(bx_[i], by_[i], bz_[i]) - Vec3(f.x[i], f.y[i], f.z[i])) * h);
			inertia += p.mass[i] * (Mat3(Dot(r, r)) - OuterProduct(r, r));
		}
		w = Inverse(inertia) * dl;
	}
	last_w_ = w;
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) continue;
		const Vec3 v = Vec3(p.vx[i], p.vy[i], p.vz[i]) - Cross(w, Vec3(p.x[i], p.y[i], p.z[i]) - xg);
		p.vx[i] = v.x; p.vy[i] = v.y; p.vz[i] = v.z;
		p.x[i] += h * v.x;
		p.y[i] += h * v.y;
		p.z[i] += h * v.z;
	}
}

}	// namespace opencloth
