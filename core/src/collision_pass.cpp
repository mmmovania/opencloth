// Last modified: 21 December 2026
// opencloth/collision_pass.cpp: see collision_pass.h
#include "opencloth/collision_pass.h"

#include <utility>

namespace opencloth {

void CollisionPass::Init(const Cloth& cloth, Real spacing, std::unique_ptr<BroadPhase> broad) {
	self_.Init(cloth, std::move(broad));
	self_.max_correction = Real(0.5) * spacing;
	frozen_.assign(cloth.particles.size(), 0);
}

std::size_t CollisionPass::Reproject(const Points& x0, Real* x, Real* y, Real* z, const Real* inv_mass, const Obstacles& obstacles) {
	if (!obstacles) return 0;
	more_.clear();
	obstacles(Points{ x, y, z }, ccd ? &x0 : nullptr, more_);
	for (const Contact& c : more_) ApplyContactPosition(c, x, y, z, inv_mass);
	return more_.size();
}

CollisionPassStats CollisionPass::Apply(const Points& x0, Real* x, Real* y, Real* z, const Real* inv_mass, Real h,
                                        const Obstacles& obstacles) {
	CollisionPassStats stats;
	const Points end{ x, y, z };
	// 1. the obstacles, with friction on the sliding since x0
	contacts_.clear();
	if (obstacles) obstacles(end, ccd ? &x0 : nullptr, contacts_);
	stats.obstacles = contacts_.size();
	for (const Contact& c : contacts_) {
		ApplyContactPosition(c, x, y, z, inv_mass);
		if (obstacle_friction) ApplyContactPositionFriction(c, x0, h, x, y, z);
	}
	// 2. the cloth's own layers apart, the obstacles kept after each push,
	// then friction between the layers
	if (self_collision) {
		self_.thickness = thickness;
		stats.gathered = self_.Gather(x0, end, thickness);
		if (stats.gathered) {
			for (int k = 0; k < iterations; k++) {
				self_.ApplyGathered(x, y, z, inv_mass);
				for (const Contact& c : contacts_) ApplyContactPosition(c, x, y, z, inv_mass);
			}
			self_.ApplyGatheredFriction(x0, self_friction, x, y, z, inv_mass);
			// the pushes and the friction along a fold standing on an obstacle
			// can move particles into it that were clear of it: found again
			Reproject(x0, x, y, z, inv_mass, obstacles);
		}
	}
	// 3. the motion checked: nothing passes through
	if (ccd) {
		self_.thickness = thickness;
		self_.passes = passes;
		stats.ccd = self_.Resolve(x0, x, y, z, inv_mass, &frozen_);
		// the same for its pushes; if that moved anything, the motion is
		// checked once more, so that nothing crosses at the end
		if (stats.ccd.contacts > 0 && Reproject(x0, x, y, z, inv_mass, obstacles) > 0) {
			const SelfCollisionStats again = self_.Resolve(x0, x, y, z, inv_mass, &again_);
			stats.ccd.frozen += again.frozen;
			for (std::size_t i = 0; i < again_.size(); i++) frozen_[i] |= again_[i];
		}
	}
	return stats;
}

}	// namespace opencloth
