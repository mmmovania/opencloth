// Last modified: 31 December 2026
// opencloth/collision_pass.cpp: see collision_pass.h
#include "opencloth/collision_pass.h"
#include "opencloth/profile.h"

#include <algorithm>

#include "opencloth/proximity.h"
#include <utility>

namespace opencloth {

void CollisionPass::Init(const Cloth& cloth, Real spacing, std::unique_ptr<BroadPhase> broad) {
	self_.Init(cloth, std::move(broad));
	self_.max_correction = Real(0.5) * spacing;
	spacing_ = spacing;
	frozen_.assign(cloth.particles.size(), 0);
	clean_ = false;		// looked at on the first step (untangle)
}

void CollisionPass::KeepOut(const Contact& c, Real* x, Real* y, Real* z, const Real* inv_mass, Real* push) {
	if (!push || c.count != 1) { ApplyContactPosition(c, x, y, z, inv_mass); return; }
	const int i = c.i[0];
	const Vec3 before(x[i], y[i], z[i]);
	ApplyContactPosition(c, x, y, z, inv_mass);
	push[i] += Dot(Vec3(x[i], y[i], z[i]) - before, c.n);
}

std::size_t CollisionPass::Reproject(const Points& x0, Real* x, Real* y, Real* z, const Real* inv_mass, const Obstacles& obstacles, Real* push) {
	if (!obstacles) return 0;
	more_.clear();
	obstacles(Points{ x, y, z }, ccd ? &x0 : nullptr, more_);
	for (const Contact& c : more_) KeepOut(c, x, y, z, inv_mass, push);
	return more_.size();
}

Real CollisionPass::Thickness() const { return std::min(thickness, max_thickness * spacing_); }

std::size_t CollisionPass::Predict(const Points& x0, const Points& x1, const Obstacles& obstacles) {
	OPENCLOTH_PROFILE("CollisionPass::Predict");
	predicted_.clear();
	if (obstacles) obstacles(x1, &x0, predicted_);
	std::size_t pairs = 0;
	if (self_collision) {
		self_.thickness = Thickness();
		pairs = self_.Gather(x0, x1, self_.thickness);
	}
	pressed_.assign(frozen_.size(), Real(0));
	predicted_ready_ = true;
	return predicted_.size() + pairs;
}

void CollisionPass::Constrain(Real* x, Real* y, Real* z, const Real* inv_mass) {
	// an obstacle's contact as an inequality: the particle kept on the
	// outside of the plane through its target (putting it at the target
	// would pin it there for the step)
	for (const Contact& c : predicted_) {
		if (c.count != 1) { ApplyContactPosition(c, x, y, z, inv_mass); continue; }
		const int i = c.i[0];
		if (inv_mass[i] <= 0) continue;
		const Real d = Dot(c.n, Vec3(x[i], y[i], z[i]) - c.target);
		if (d >= 0) continue;
		x[i] -= d * c.n.x; y[i] -= d * c.n.y; z[i] -= d * c.n.z;
		pressed_[std::size_t(i)] -= d;
	}
	if (self_collision) self_.ApplyGathered(x, y, z, inv_mass);
}

std::size_t CollisionPass::GatherAhead(const Points& x0, const Points& x1) {
	self_.thickness = Thickness();
	// a margin of a thickness and gather_margin x the spacing: the forces
	// within the step take the particles some way off the straight line
	return self_.Gather(x0, x1, self_.thickness + gather_margin * spacing_);
}

void CollisionPass::ApplyVelocities(Real* x, Real* y, Real* z, Real* vx, Real* vy, Real* vz, const Real* inv_mass, Real h,
                                    const Points* from) {
	const Real t = Thickness();
	const std::vector<Contact>& pairs = self_.gathered();
	const std::size_t n = frozen_.size();
	if (pairs.empty())
		return;
	if (!from) {		// the substep's start: x - h v
		start_.resize(n);
		for (std::size_t i = 0; i < n; i++) {
			start_.x[i] = x[i] - h * vx[i]; start_.y[i] = y[i] - h * vy[i]; start_.z[i] = z[i] - h * vz[i];
		}
	}
	const Points x0 = from ? *from : Points{ start_.x.data(), start_.y.data(), start_.z.data() };
	const Points x1{ x, y, z };
	const Real far = Real(1e30);
	dv_.resize(n); dx_.resize(n);
	hits_.assign(n, 0);
	Contact c;
	// Jacobi sweeps: each pair's change from the same velocities, a particle
	// in several pairs taking their average; one pair after another (Gauss-
	// Seidel), the pairs of two touching sheets push each other's particles
	// on and the sheets part faster than they met
	for (int sweep = 0; sweep < velocity_sweeps; sweep++) {
		std::fill(dv_.x.begin(), dv_.x.end(), Real(0)); std::fill(dv_.y.begin(), dv_.y.end(), Real(0)); std::fill(dv_.z.begin(), dv_.z.end(), Real(0));
		std::fill(dx_.x.begin(), dx_.x.end(), Real(0)); std::fill(dx_.y.begin(), dx_.y.end(), Real(0)); std::fill(dx_.z.begin(), dx_.z.end(), Real(0));
		std::fill(hits_.begin(), hits_.end(), 0);
		bool any = false;
		for (const Contact& g : pairs) {
			// the pair where it is now: its closest points and normal (the
			// ones gathered were where it might be at the step's end)
			if (self_.ogc)		// on the piece gathered (ogc.h)
				OgcEvaluate(g, x1, c, &x0);
			else if (g.w[0] == 1)		// a vertex and a triangle (proximity.h)
				VertexTriangleProximity(g.i[0], g.i[1], g.i[2], g.i[3], x1, far, c, &x0);
			else
				EdgeEdgeProximity(g.i[0], g.i[1], g.i[2], g.i[3], x1, far, c, &x0);
			const Real end = c.distance;
			if (end >= t)
				continue;
			// where it was along the normal at the substep's start, its
			// relative velocity
			Vec3 rel0(0, 0, 0), u(0, 0, 0);
			Real denom = 0;
			for (int m = 0; m < c.count; m++) {
				const int i = c.i[m];
				rel0 += c.w[m] * x0(i);
				u += c.w[m] * Vec3(vx[i], vy[i], vz[i]);
				denom += c.w[m] * c.w[m] * inv_mass[i];
			}
			if (denom <= Real(1e-12))
				continue;
			const Real start = Dot(c.n, rel0), un = Dot(c.n, u);
			// it ends at the thickness, no closer; one that started inside
			// approaches no further and comes out over separation_time (not
			// over a number of substeps: an explicit method's tiny substeps
			// would make that a kick of metres a second)
			const Real goal = start >= t ? t : start + (t - start) * std::min(Real(1), h / separation_time);
			if (end >= goal)
				continue;
			// the velocity it should have had over the substep, and the
			// positions moved to match: the same for an integrator whose x moved
			// by h v (semi-implicit, implicit); an explicit one moved x by its
			// old velocity, and its new one may already separate the pair
			// (adding to it then would pump the pair apart while its springs
			// hold it together)
			const Real dun = std::max(Real(0), (goal - start) / h - un);
			Vec3 dv = dun * c.n;
			// Coulomb friction: the sliding slowed by up to friction x the change
			const Vec3 slide = u - un * c.n;
			const Real s = Length(slide), most = self_friction * dun;
			if (s > 0 && most > 0) dv -= (s <= most ? Real(1) : most / s) * slide;
			const Vec3 impulse = dv / denom, push = ((goal - end) / denom) * c.n;
			for (int m = 0; m < c.count; m++) {
				const int i = c.i[m];
				const Real k = c.w[m] * inv_mass[i];
				if (k == 0) continue;
				dv_.x[i] += k * impulse.x; dv_.y[i] += k * impulse.y; dv_.z[i] += k * impulse.z;
				dx_.x[i] += k * push.x; dx_.y[i] += k * push.y; dx_.z[i] += k * push.z;
				hits_[i]++;
			}
			any = true;
		}
		if (!any)
			break;
		for (std::size_t i = 0; i < n; i++) {
			if (!hits_[i]) continue;
			const Real a = Real(1) / Real(hits_[i]);
			vx[i] += a * dv_.x[i]; vy[i] += a * dv_.y[i]; vz[i] += a * dv_.z[i];
			x[i] += a * dx_.x[i]; y[i] += a * dx_.y[i]; z[i] += a * dx_.z[i];
		}
	}
}

CollisionPassStats CollisionPass::Apply(const Points& x0, Real* x, Real* y, Real* z, const Real* inv_mass, Real h,
                                        const Obstacles& obstacles) {
	CollisionPassStats stats;
	const Points end{ x, y, z };
	const Real thickness = Thickness();
	// 1. the obstacles, with friction on the sliding since x0
	contacts_.clear();
	if (obstacles) obstacles(end, ccd ? &x0 : nullptr, contacts_);
	stats.obstacles = contacts_.size();
	// with predictive contacts the iterations kept the particles out, so
	// they are hardly inside now: their friction goes with how far inside
	// the prediction was (the normal force), and these contacts' own is left
	// out for them
	const bool predicted = predicted_ready_ && !predicted_.empty();
	if (predicted) {
		touched_.assign(frozen_.size(), 0);
		for (const Contact& c : predicted_)
			if (c.count == 1) touched_[std::size_t(c.i[0])] = 1;
	}
	for (const Contact& c : contacts_) {
		ApplyContactPosition(c, x, y, z, inv_mass);
		if (obstacle_friction && !(predicted && c.count == 1 && touched_[std::size_t(c.i[0])]))
			ApplyContactPositionFriction(c, x0, h, x, y, z);
	}
	// the normal force: the deeper of the prediction's depth and all the
	// iterations' pushes out of the obstacle (with the cloth or the layers
	// above pressing a particle on, more than the prediction's alone)
	if (predicted && obstacle_friction)
		for (const Contact& c : predicted_) {
			if (c.count != 1) { ApplyContactPositionFriction(c, x0, h, x, y, z); continue; }
			Contact pressed = c;
			const Real depth = c.distance < 0 ? -c.distance : 0, pushes = pressed_[std::size_t(c.i[0])];
			pressed.distance = -(pushes > depth ? pushes : depth);
			ApplyContactPositionFriction(pressed, x0, h, x, y, z);
		}
	// a tangled start (#37): untangled instead of the self-collision and the CCD
	bool tangled = false;
	if (untangle && (self_collision || ccd)) {
		if (!clean_ || !ccd)
			tangled = CountIntersections(self_.mesh(), x0) > 0;
		if (tangled) {
			stats.untangle = Untangle(self_.mesh(), x, y, z, inv_mass, thickness, &untangle_debug_);
			Reproject(x0, x, y, z, inv_mass, obstacles);
			clean_ = CountIntersections(self_.mesh(), end) == 0;
			predicted_ready_ = false;
			std::fill(frozen_.begin(), frozen_.end(), char(0));
			return stats;
		}
	}
	untangle_debug_.clear();
	clean_ = ccd;		// CCD from a clean start ends clean
	// 2. the cloth's own layers apart, the obstacles kept after each push,
	// then friction between the layers
	if (self_collision) {
		self_.thickness = thickness;
		// with predictive contacts the solver's iterations kept the pairs
		// Predict() gathered: one more push for what the last iteration's
		// constraints moved, then their friction
		const bool kept = predicted_ready_;		// (Predict() gathered them: self_collision was on)
		stats.gathered = kept ? self_.gathered().size() : self_.Gather(x0, end, thickness);
		if (stats.gathered) {
			// how far the obstacles pushed each particle back out while the
			// layers were pushed apart: the weight of the layers above pressing
			// the lowest onto the obstacle, which its friction goes with
			push_.assign(frozen_.size(), Real(0));
			Real* push = obstacle_friction ? push_.data() : nullptr;
			for (int k = 0; k < (kept ? 1 : iterations); k++) {
				self_.ApplyGathered(x, y, z, inv_mass);
				for (const Contact& c : contacts_) KeepOut(c, x, y, z, inv_mass, push);
			}
			self_.ApplyGatheredFriction(x0, self_friction, x, y, z, inv_mass);
			// the pushes and the friction along a fold standing on an obstacle
			// can move particles into it that were clear of it: found again
			Reproject(x0, x, y, z, inv_mass, obstacles, push);
			// the obstacles' friction on those pushes too (the step's own
			// contacts had it on their depth alone: a stack's lowest layer slid
			// off the spinning sphere under the two above it)
			if (push) {
				rubbed_.assign(frozen_.size(), 0);
				auto rub = [&](const Contact& c) {
					if (c.count != 1 || rubbed_[c.i[0]] || push_[c.i[0]] <= 0) return;
					rubbed_[c.i[0]] = 1;
					Contact pressed = c;
					pressed.distance = -push_[c.i[0]];
					ApplyContactPositionFriction(pressed, x0, h, x, y, z);
				};
				for (const Contact& c : more_) rub(c);
				for (const Contact& c : contacts_) rub(c);
			}
		}
	}
	predicted_ready_ = false;
	// 3. the motion checked: nothing passes through
	if (ccd) {
		self_.thickness = thickness;
		self_.passes = passes;
		self_.impact_zones = impact_zones;
		stats.ccd = self_.Resolve(x0, x, y, z, inv_mass, &frozen_);
		// the same for its pushes; if that moved anything, the motion is
		// checked once more, so that nothing crosses at the end
		if (stats.ccd.contacts > 0 && Reproject(x0, x, y, z, inv_mass, obstacles) > 0) {
			const SelfCollisionStats again = self_.Resolve(x0, x, y, z, inv_mass, &again_);
			stats.ccd.frozen += again.frozen;
			stats.ccd.zones += again.zones;
			stats.ccd.zone_particles += again.zone_particles;
			for (std::size_t i = 0; i < again_.size(); i++) frozen_[i] |= again_[i];
		}
	}
	return stats;
}

}	// namespace opencloth
