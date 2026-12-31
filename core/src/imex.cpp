// Last modified: 31 December 2026
// opencloth/imex.cpp: see opencloth/imex.h.
#include "opencloth/imex.h"
#include "opencloth/profile.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>

namespace opencloth {

void Imex::Init(const ParticleData& p, const std::vector<Spring>& springs, Real h) {
	links_.clear();
	damp_.clear();		// the cached decays are for the old springs' kd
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
		const Real k = c * l.ks;
		const bool fa = !pins_in_filter && fixed_[std::size_t(l.a)] != 0, fb = !pins_in_filter && fixed_[std::size_t(l.b)] != 0;
		// a fixed particle does not move: its spring holds the free one in
		// full (on its diagonal), and nothing reaches the fixed one (with
		// pins_in_filter, as the 0.1 demo, it is in the filter as a free one)
		if (!fa) filter_.Add(l.a, l.a, k);
		if (!fb) filter_.Add(l.b, l.b, k);
		if (!fa && !fb) filter_.Add(l.a, l.b, -k);
	}
	ready_ = filter_.Factor();
	bx_.resize(n); by_.resize(n); bz_.resize(n);
}

void Imex::Step(ParticleData& p, const Vec3Array& f, Real h) {
	OPENCLOTH_PROFILE("Imex::Step");
	const std::size_t n = p.size();
	if (self_contacts) { v0x_ = p.vx; v0y_ = p.vy; v0z_ = p.vz; }		// the velocities before the step
	bool pins = fixed_.size() != n;
	for (std::size_t i = 0; !pins && i < n; i++) pins = fixed_[i] != (p.inv_mass[i] == 0);
	if (h != h_ || mass_.size() != n || !ready_ || pins) {
		mass_ = p.mass;
		fixed_.assign(n, 0);
		for (std::size_t i = 0; i < n; i++) fixed_[i] = p.inv_mass[i] == 0;
		h_ = h;
		Build();
	}
	// the springs' damping out of f (ComputeForces put kd (dv . u) u on a,
	// minus that on b, the free ends): applied exactly below instead
	const Vec3Array* forces = &f;
	if (implicit_damping) {
		force_ = f;
		damp_.resize(links_.size());
		for (std::size_t k = 0; k < links_.size(); k++) {
			const Link& l = links_[k];
			Damp& dk = damp_[k];
			dk.on = false;
			if (l.kd == 0) continue;
			const Vec3 d = Vec3(p.x[l.a] - p.x[l.b], p.y[l.a] - p.y[l.b], p.z[l.a] - p.z[l.b]);
			const Real len = Length(d);
			if (len < Real(1e-12)) continue;
			const Vec3 u = d / len;
			dk.on = true;
			dk.u = u;		// the positions do not change before the loop below
			const Vec3 dv(p.vx[l.a] - p.vx[l.b], p.vy[l.a] - p.vy[l.b], p.vz[l.a] - p.vz[l.b]);
			const Vec3 damp = -l.kd * Dot(dv, u) * u;		// the force ComputeForces put on a
			if (p.inv_mass[l.a] > 0) { force_.x[l.a] -= damp.x; force_.y[l.a] -= damp.y; force_.z[l.a] -= damp.z; }
			if (p.inv_mass[l.b] > 0) { force_.x[l.b] += damp.x; force_.y[l.b] += damp.y; force_.z[l.b] += damp.z; }
		}
		forces = &force_;
	}
	// the springs' damping, exactly, on the step's start velocities, one
	// spring after another: the relative velocity along the spring decays by
	// exp(-kd h (w_a + w_b)), shared in proportion to the inverse masses. Before
	// the filtered step, so that it damps the motion the cloth has, not the
	// spring forces' impulse of this step (after it, it took the springs'
	// pull back too, and a light cloth stretched without bound)
	if (implicit_damping)
		for (std::size_t k = 0; k < links_.size(); k++) {
			const Link& l = links_[k];
			Damp& dk = damp_[k];
			const Real wa = p.inv_mass[l.a], wb = p.inv_mass[l.b], w = wa + wb;
			if (!dk.on || w <= 0) continue;		// dk.on: kd and the length not 0
			const Vec3 u = dk.u;
			// exp(-kd h w), kept while h and w stay the same
			if (dk.h != h || dk.w != w) {
				dk.h = h;
				dk.w = w;
				dk.decay = std::exp(-l.kd * h * w) - Real(1.0);
			}
			const Real along = (p.vx[l.a] - p.vx[l.b]) * u.x + (p.vy[l.a] - p.vy[l.b]) * u.y + (p.vz[l.a] - p.vz[l.b]) * u.z;
			const Real change = along * dk.decay;
			const Vec3 ca = (wa / w) * change * u, cb = (wb / w) * change * u;
			p.vx[l.a] += ca.x; p.vy[l.a] += ca.y; p.vz[l.a] += ca.z;
			p.vx[l.b] -= cb.x; p.vy[l.b] -= cb.y; p.vz[l.b] -= cb.z;
		}
	const Vec3Array& g = *forces;
	// predictor: the forces filtered over the cloth, f' = M A^-1 f
	bx_ = g.x; by_ = g.y; bz_ = g.z;
	filter_.Solve(bx_.data(), by_.data(), bz_.data());		// x, y and z in one pass over the factor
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
	// corrector: remove the angular momentum the filter added, about the
	// centre of mass or the held particles (HeldPivot)
	Vec3 xg(0, 0, 0);
	Real total = 0;
	for (std::size_t i = 0; i < n; i++) {
		xg += p.mass[i] * Vec3(p.x[i], p.y[i], p.z[i]);
		total += p.mass[i];
	}
	xg = xg / total;
	Vec3 w(0, 0, 0);
	if (correct_rotation) {
		const HeldPivot pivot = rotation_about_held ? FindHeldPivot(p) : HeldPivot();
		if (pivot.mode != HeldPivot::kFree) xg = pivot.point;
		Vec3 dl(0, 0, 0);
		Mat3 inertia;
		for (std::size_t i = 0; i < n; i++) {
			if (p.inv_mass[i] == 0) continue;
			const Vec3 r = Vec3(p.x[i], p.y[i], p.z[i]) - xg;
			dl += Cross(r, (Vec3(bx_[i], by_[i], bz_[i]) - Vec3(g.x[i], g.y[i], g.z[i])) * h);
			inertia += p.mass[i] * (Mat3(Dot(r, r)) - OuterProduct(r, r));
		}
		w = CorrectorRotation(pivot, inertia, dl);
	}
	last_w_ = w;
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) continue;
		const Vec3 v = Vec3(p.vx[i], p.vy[i], p.vz[i]) - Cross(w, Vec3(p.x[i], p.y[i], p.z[i]) - xg);
		p.vx[i] = v.x; p.vy[i] = v.y; p.vz[i] = v.z;
	}
	// the self-contacts (#96), each particle on its own block, at the positions before the step
	if (self_contacts && self_contacts->size() > 0) {
		const Points x{ p.x.data(), p.y.data(), p.z.data() }, v0{ v0x_.data(), v0y_.data(), v0z_.data() };
		std::vector<Vec3> next(n);
		for (std::size_t i = 0; i < n; i++) {
			next[i] = Vec3(p.vx[i], p.vy[i], p.vz[i]);
			if (p.inv_mass[i] == 0) continue;
			Vec3 fc(0, 0, 0), off(0, 0, 0);
			Mat3 d;
			if (self_contacts->AddLocalImplicit(int(i), x, v0, h, fc, d, off) == 0) continue;
			next[i] = SolveSpd3(Mat3(p.mass[i]) + (h * h) * d, p.mass[i] * next[i] + h * fc - (h * h) * off, next[i]);		// #98: as the GPU's
		}
		for (std::size_t i = 0; i < n; i++) { p.vx[i] = next[i].x; p.vy[i] = next[i].y; p.vz[i] = next[i].z; }
	}
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) continue;
		const Vec3 v(p.vx[i], p.vy[i], p.vz[i]);
		p.x[i] += h * v.x;
		p.y[i] += h * v.y;
		p.z[i] += h * v.z;
	}
}

HeldPivot FindHeldPivot(const ParticleData& p) {
	HeldPivot pivot;
	std::vector<Vec3> held;
	for (std::size_t i = 0; i < p.size(); i++)
		if (p.inv_mass[i] == 0) held.push_back(Vec3(p.x[i], p.y[i], p.z[i]));
	if (held.empty()) return pivot;
	pivot.point = held[0];
	// the held point farthest from the first: none past 1e-9 m, all at one place
	Real far = 0;
	Vec3 other = held[0];
	for (const Vec3& x : held)
		if (Length(x - held[0]) > far) { far = Length(x - held[0]); other = x; }
	if (far <= Real(1e-9)) { pivot.mode = HeldPivot::kPoint; return pivot; }
	pivot.axis = (other - held[0]) / far;
	for (const Vec3& x : held) {
		const Vec3 r = x - held[0];
		if (Length(r - pivot.axis * Dot(r, pivot.axis)) > Real(1e-6) * far) { pivot.mode = HeldPivot::kNone; return pivot; }
	}
	pivot.mode = HeldPivot::kAxis;
	return pivot;
}

Vec3 CorrectorRotation(const HeldPivot& pivot, const Mat3& inertia, const Vec3& dl) {
	switch (pivot.mode) {
	case HeldPivot::kNone: return Vec3(0, 0, 0);
	case HeldPivot::kAxis: {
		const Real ia = Dot(pivot.axis, inertia * pivot.axis);		// the moment of inertia about the line
		return ia > 0 ? pivot.axis * (Dot(pivot.axis, dl) / ia) : Vec3(0, 0, 0);
	}
	default: return Determinant(inertia) != 0 ? Inverse(inertia) * dl : Vec3(0, 0, 0);
	}
}

}	// namespace opencloth
