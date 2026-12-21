// Last modified: 21 December 2026
// opencloth/collision_pass.h: one collision pass for any integrator. Given
// where the particles were at the start of a step (x0) and where the
// integrator put them (x), it moves x so that the cloth
//
//   1. is off the obstacles (the caller's contacts: the ground, a sphere, a
//      mesh), with Coulomb friction on how far a particle slid along them;
//   2. self-collision: keeps its own layers apart: the pairs closer than the
//      thickness (SelfCollision::Gather) pushed apart a few times, the
//      obstacles' contacts applied again after each time, so that the layers
//      settle without pushing the bottom one into the ground, then Coulomb
//      friction between the layers (ApplyGatheredFriction);
//   3. CCD: never passes through itself: continuous collision detection of
//      the motion from x0 to x (SelfCollision::Resolve, with its fail-safe),
//      and the obstacles' contacts found along the path too (a mesh's
//      triangle crossed in the step), not only at the end. If its pushes
//      moved particles into an obstacle, they go back onto it and the motion
//      is checked once more.
//
// Position-based solvers (PBD, XPBD, VBD, PD, ESIC, SBD) run it on their end
// positions in each substep, before their velocities come from the
// positions. Force-based ones (explicit, implicit, IMEX, FEM) run it once a
// frame on the frame's motion and add the correction over the frame to their
// velocities (the apps' ClothMethod).
#pragma once

#include "opencloth/ccd.h"
#include "opencloth/cloth.h"
#include "opencloth/contact.h"

#include <cstddef>
#include <functional>
#include <memory>
#include <vector>

namespace opencloth {

struct CollisionPassStats {
	std::size_t obstacles = 0;		// obstacle contacts
	std::size_t gathered = 0;		// close pairs of the cloth kept apart (self-collision)
	SelfCollisionStats ccd;			// the continuous check (contacts, passes, frozen)
};

class CollisionPass {
public:
	bool self_collision = true;		// keep the cloth's layers apart, with friction between them
	bool ccd = true;				// check the motion continuously; obstacles along the path
	bool obstacle_friction = true;	// Coulomb friction on the obstacles (off for a solver that has its own)
	Real thickness = Real(0.01);	// kept between layers of cloth (m)
	int iterations = 4;				// times the close pairs are pushed apart
	Real self_friction = Real(0.3);	// Coulomb friction between layers
	int passes = 2;					// CCD resolve passes before the fail-safe

	// the obstacles' contacts of the particles at x, also along their paths
	// from 'start' when it is given (opencloth/contact.h's contacts)
	using Obstacles = std::function<void(const Points& x, const Points* start, std::vector<Contact>& out)>;

	// 'spacing': the cloth's rest spacing; a contact moves a particle at most
	// half of it in one CCD pass. The broad phase: a refitted BVH unless another is given.
	void Init(const Cloth& cloth, Real spacing, std::unique_ptr<BroadPhase> broad = nullptr);

	// x0: the positions at the step's start (free of crossings); x, y, z: the
	// step's end, moved in place; h: the step (for friction)
	CollisionPassStats Apply(const Points& x0, Real* x, Real* y, Real* z, const Real* inv_mass, Real h, const Obstacles& obstacles);

	SelfCollision& self() { return self_; }
	const std::vector<char>& frozen() const { return frozen_; }		// per particle, by the last fail-safe

private:
	SelfCollision self_;
	std::vector<Contact> contacts_, more_;
	std::vector<char> frozen_, again_;
	// the obstacles' contacts found again where the particles are now, and
	// applied (positions only); how many
	std::size_t Reproject(const Points& x0, Real* x, Real* y, Real* z, const Real* inv_mass, const Obstacles& obstacles);
};

}	// namespace opencloth
