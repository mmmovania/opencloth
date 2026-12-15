// Last modified: 15 December 2026
// opencloth/interaction.cpp: see opencloth/interaction.h
#include "opencloth/interaction.h"

namespace opencloth {

int PickParticle(const ParticleData& particles, const Vec3& point, float radius) {
	int best = -1;
	float best_distance = radius;
	for (std::size_t i = 0; i < particles.size(); i++) {
		const float d = Length(point - Vec3(particles.x[i], particles.y[i], particles.z[i]));
		if (d < best_distance) {
			best = (int)i;
			best_distance = d;
		}
	}
	return best;
}

int PickParticle(const float* positions, std::size_t stride, std::size_t n, const Vec3& point, float radius) {
	int best = -1;
	float best_distance = radius;
	for (std::size_t i = 0; i < n; i++) {
		const float* p = positions + i * stride;
		const float d = Length(point - Vec3(p[0], p[1], p[2]));
		if (d < best_distance) {
			best = (int)i;
			best_distance = d;
		}
	}
	return best;
}

}	// namespace opencloth
