// Last modified: 17 December 2026
// opencloth/wind.cpp: see opencloth/wind.h.
#include "opencloth/wind.h"

#include <cmath>

namespace opencloth {

namespace {
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
inline Vec3 Vel(const ParticleData& p, const Vec3Array* v, std::size_t i) {
	return v ? Vec3(v->x[i], v->y[i], v->z[i]) : Vec3(p.vx[i], p.vy[i], p.vz[i]);
}
}	// namespace

void AddWindForces(const std::vector<std::uint32_t>& triangles, const ParticleData& p, const Vec3Array* v,
                   const Vec3& air_velocity, const Wind& wind, Vec3Array& f) {
	const Real half_rho = Real(0.5) * wind.air_density;
	for (std::size_t t = 0; t + 2 < triangles.size(); t += 3) {
		const std::uint32_t a = triangles[t], b = triangles[t + 1], c = triangles[t + 2];
		const Vec3 cross = Cross(Pos(p, b) - Pos(p, a), Pos(p, c) - Pos(p, a));
		const Real twice_area = Length(cross);
		if (!(twice_area > 0)) continue;
		const Vec3 n = cross / twice_area;
		const Real area = Real(0.5) * twice_area;
		const Vec3 u = air_velocity - (Vel(p, v, a) + Vel(p, v, b) + Vel(p, v, c)) / Real(3.0);
		const Real un = Dot(u, n);
		const Vec3 ut = u - un * n;
		const Vec3 force = half_rho * area * (wind.normal_drag * std::fabs(un) * un * n + wind.tangential_drag * Length(ut) * ut);
		const Vec3 share = force / Real(3.0);
		for (std::uint32_t i : { a, b, c })
			if (p.inv_mass[i] > 0) {
				f.x[i] += share.x; f.y[i] += share.y; f.z[i] += share.z;
			}
	}
}

void ComputeWindForces(const std::vector<std::uint32_t>& triangles, const ParticleData& p, const Vec3Array* v,
                       const Vec3& air_velocity, const Wind& wind, Vec3Array& f) {
	f.resize(p.size());
	AddWindForces(triangles, p, v, air_velocity, wind, f);
}

void Gusts::Reset(std::uint32_t seed) {
	state_ = seed ? seed : 1;
	offset_ = Vec3(0, 0, 0);
}

// four uniform numbers from xorshift32 summed (Irwin-Hall): mean 2, variance 1/3
Real Gusts::Normal() {
	Real sum = 0;
	for (int k = 0; k < 4; k++) {
		state_ ^= state_ << 13;
		state_ ^= state_ >> 17;
		state_ ^= state_ << 5;
		sum += Real(double(state_) / 4294967296.0);
	}
	return (sum - 2) * Real(1.7320508075688772);
}

// Ornstein-Uhlenbeck, stepped exactly: o = o e^(-dt/T) + s sqrt(1 - e^(-2 dt/T)) xi
Vec3 Gusts::Advance(const Wind& wind, Real dt) {
	if (wind.gust_strength > 0 && wind.gust_time > 0 && dt > 0) {
		const Real decay = std::exp(-dt / wind.gust_time);
		const Real spread = wind.gust_strength * std::sqrt(std::fmax(Real(0.0), 1 - decay * decay));
		const Real x = Normal(), y = Normal(), z = Normal();
		offset_ = decay * offset_ + spread * Vec3(x, Real(0.5) * y, z);
	} else if (!(wind.gust_strength > 0)) {
		offset_ = Vec3(0, 0, 0);
	}
	return wind.velocity + offset_;
}

}	// namespace opencloth
