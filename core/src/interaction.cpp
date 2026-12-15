// Last modified: 15 December 2026
// opencloth/interaction.cpp: see opencloth/interaction.h
#include "opencloth/interaction.h"

namespace opencloth {

int PickParticle(const ParticleData& particles, const Vec3& point, Real radius) {
	int best = -1;
	Real best_distance = radius;
	for (std::size_t i = 0; i < particles.size(); i++) {
		const Real d = Length(point - Vec3(particles.x[i], particles.y[i], particles.z[i]));
		if (d < best_distance) {
			best = (int)i;
			best_distance = d;
		}
	}
	return best;
}

int PickParticle(const Real* positions, std::size_t stride, std::size_t n, const Vec3& point, Real radius) {
	int best = -1;
	Real best_distance = radius;
	for (std::size_t i = 0; i < n; i++) {
		const Real* p = positions + i * stride;
		const Real d = Length(point - Vec3(p[0], p[1], p[2]));
		if (d < best_distance) {
			best = (int)i;
			best_distance = d;
		}
	}
	return best;
}

int PickParticleOnRay(const ParticleData& particles, const Vec3& origin, const Vec3& direction,
                      Real radius, Real* depth) {
	int best = -1;
	Real best_t = 0;
	for (std::size_t i = 0; i < particles.size(); i++) {
		const Vec3 d = Vec3(particles.x[i], particles.y[i], particles.z[i]) - origin;
		const Real t = Dot(d, direction);		// distance along the ray
		if (t <= 0)
			continue;							// behind the camera
		const Vec3 off = d - t * direction;		// from the ray to the particle
		if (Dot(off, off) >= radius * radius)
			continue;
		if (best == -1 || t < best_t) {
			best = (int)i;
			best_t = t;
		}
	}
	if (depth && best != -1)
		*depth = best_t;
	return best;
}

}	// namespace opencloth
