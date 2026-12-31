// Last modified: 31 December 2026
// opencloth/xpbd.cpp: see opencloth/xpbd.h.
#include "opencloth/xpbd.h"
#include "opencloth/profile.h"

#include "opencloth/energy.h"

#include <cmath>

namespace opencloth {

namespace {
inline Vec3 Get(const Vec3Array& a, std::size_t i) { return Vec3(a.x[i], a.y[i], a.z[i]); }
inline void Set(Vec3Array& a, std::size_t i, const Vec3& v) { a.x[i] = v.x; a.y[i] = v.y; a.z[i] = v.z; }
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
}	// namespace

void XpbdSolver::Init(const std::vector<Spring>& springs) {
	distance.clear();
	bending.clear();
	for (const Spring& s : springs) {
		if (!(s.ks > 0)) continue;		// no stiffness: no constraint (compliance 0 would make it rigid)
		XpbdDistance c;
		c.a = s.a;
		c.b = s.b;
		c.rest = s.rest;
		c.compliance = s.ks > 0 ? Real(1.0) / s.ks : Real(0.0);
		c.damping = s.ks > 0 ? -s.kd / s.ks : Real(0.0);
		distance.push_back(c);
	}
}

void XpbdSolver::AddTriangleBending(const Cloth& cloth, Real k, Real beta) {
	const ParticleData& p = cloth.particles;
	for (std::size_t t = 0; t < cloth.num_bending(); t++) {
		XpbdBending c;
		c.a = int(cloth.bending[3 * t]);
		c.b = int(cloth.bending[3 * t + 1]);
		c.c = int(cloth.bending[3 * t + 2]);
		c.rest = Length(BendingVector(Pos(p, std::size_t(c.a)), Pos(p, std::size_t(c.b)), Pos(p, std::size_t(c.c))));
		c.compliance = k > 0 ? Real(1.0) / k : Real(0.0);
		c.damping = beta;
		bending.push_back(c);
	}
}

void XpbdSolver::Predict(ParticleData& p, Real h, const Vec3Array* external) {
	OPENCLOTH_PROFILE("XpbdSolver::Predict");
	const std::size_t n = p.size();
	predicted.resize(n);
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] > 0) {
			Vec3 a = gravity;
			if (external) a += Get(*external, i) * p.inv_mass[i];
			p.vx[i] += h * a.x; p.vy[i] += h * a.y; p.vz[i] += h * a.z;
			Set(predicted, i, Pos(p, i) + h * Vec3(p.vx[i], p.vy[i], p.vz[i]));
		} else {
			Set(predicted, i, Pos(p, i));
		}
	}
	lambda_distance_.assign(distance.size(), Real(0.0));
	lambda_bending_.assign(bending.size(), Real(0.0));
	lambda_mouse_ = 0;
}

void XpbdSolver::Project(const ParticleData& p, const MouseDrag& mouse, const Ground& ground, Real h) {
	OPENCLOTH_PROFILE("XpbdSolver::Project");
	const Real h2 = h * h;
	// one constraint on 'count' particles with gradients g: the XPBD update
	auto solve = [&](const int* idx, const Vec3* g, int count, Real c, Real compliance, Real beta, Real& lambda) {
		const Real alpha = compliance / h2, gamma = beta / h;
		Real wsum = 0, drift = 0;
		for (int k = 0; k < count; k++) {
			const std::size_t i = std::size_t(idx[k]);
			wsum += p.inv_mass[i] * Dot(g[k], g[k]);
			drift += Dot(g[k], Get(predicted, i) - Pos(p, i));
		}
		const Real denom = (1 + gamma) * wsum + alpha;
		if (!(denom > 0)) return;
		const Real dlambda = (-c - alpha * lambda - gamma * drift) / denom;
		lambda += dlambda;
		for (int k = 0; k < count; k++) {
			const std::size_t i = std::size_t(idx[k]);
			if (p.inv_mass[i] > 0) Set(predicted, i, Get(predicted, i) + (p.inv_mass[i] * dlambda) * g[k]);
		}
	};
	for (int it = 0; it < iterations; it++) {
		for (std::size_t s = 0; s < distance.size(); s++) {
			const XpbdDistance& d = distance[s];
			const DistanceTerm t = EvalDistance(Get(predicted, std::size_t(d.a)) - Get(predicted, std::size_t(d.b)), d.rest);
			if (!(t.length > Real(1e-9))) continue;
			const int idx[2] = { d.a, d.b };
			const Vec3 g[2] = { t.n, -t.n };
			solve(idx, g, 2, t.c, d.compliance, d.damping, lambda_distance_[s]);
		}
		for (std::size_t s = 0; s < bending.size(); s++) {
			const XpbdBending& b = bending[s];
			Real c;
			Vec3 g[3];
			if (!EvalBendingConstraint(Get(predicted, std::size_t(b.a)), Get(predicted, std::size_t(b.b)), Get(predicted, std::size_t(b.c)),
			                           b.rest, c, g))
				continue;
			const int idx[3] = { b.a, b.b, b.c };
			solve(idx, g, 3, c, b.compliance, b.damping, lambda_bending_[s]);
		}
		// the mouse: a zero-length spring of stiffness ks whose force stays
		// below max_force (|lambda| / h^2 <= max_force)
		if (mouse.index != -1 && p.inv_mass[std::size_t(mouse.index)] > 0) {
			const std::size_t m = std::size_t(mouse.index);
			const Vec3 d = Get(predicted, m) - mouse.target;
			const Real len = Length(d);
			if (len > Real(1e-9)) {
				const Real alpha = (mouse.spring.ks > 0 ? Real(1.0) / mouse.spring.ks : Real(0.0)) / h2;
				const Vec3 n = d / len;
				Real next = lambda_mouse_ + (-len - alpha * lambda_mouse_) / (p.inv_mass[m] + alpha);
				const Real limit = mouse.spring.max_force * h2;
				next = std::fmax(-limit, std::fmin(limit, next));
				Set(predicted, m, Get(predicted, m) + (p.inv_mass[m] * (next - lambda_mouse_)) * n);
				lambda_mouse_ = next;
			}
		}
		CollideGround(ground, predicted.x.data(), predicted.y.data(), predicted.z.data(), nullptr, nullptr, nullptr, predicted.size(),
		              [](std::size_t) {});
		if (after_iteration) after_iteration();
	}
}

void XpbdSolver::Finish(ParticleData& p, Real h) {
	OPENCLOTH_PROFILE("XpbdSolver::Finish");
	const Real inv_h = Real(1.0) / h;
	for (std::size_t i = 0; i < p.size(); i++) {
		if (p.inv_mass[i] > 0) {
			p.vx[i] = (predicted.x[i] - p.x[i]) * inv_h;
			p.vy[i] = (predicted.y[i] - p.y[i]) * inv_h;
			p.vz[i] = (predicted.z[i] - p.z[i]) * inv_h;
		}
		p.x[i] = predicted.x[i]; p.y[i] = predicted.y[i]; p.z[i] = predicted.z[i];
	}
}

Real XpbdSolver::MaxStretch(const ParticleData& p) const {
	Real most = 0;
	for (const XpbdDistance& d : distance)
		if (d.rest > 0) most = std::fmax(most, (Length(Pos(p, std::size_t(d.a)) - Pos(p, std::size_t(d.b))) - d.rest) / d.rest);
	return most;
}

}	// namespace opencloth
