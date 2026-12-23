// Last modified: 23 December 2026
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
// positions.
//
// Force-based ones (explicit, implicit, IMEX, FEM) take many small substeps
// for stability, and position pushes once a frame tore a tightly twisted
// cloth. For them the self-collision is on the velocities, as Bridson,
// Fedkiw and Anderson (2002) do it: at the step's start GatherAhead() finds
// the pairs that may come within the thickness over the step (from where
// the particles are to where their velocities take them); in each substep
// ApplyVelocities() stops those pairs' approach at the thickness, inelastic,
// with Coulomb friction on their sliding; at the step's end Apply(), with
// self_collision off, runs the obstacles and CCD on the step's motion as the
// fail-safe, and the correction goes into the velocities (the apps'
// ClothMethod).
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
	UntangleStats untangle;			// a step that started tangled (#37)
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
	bool impact_zones = true;		// rigid impact zones (#36) before the last fail-safe (SelfCollision)
	// Untangling (#37): a step that starts with the cloth through itself
	// (dragged through, a method that tore it, self-collision turned on
	// late) cannot be checked continuously, as its start is not free of
	// intersections, and the self-collision's normals point the wrong way
	// where it is: such a step skips both and moves the particles that went
	// through back (Untangle(), ccd.h), round after round, until the cloth is
	// free; then the checks resume. The start is looked at only when the
	// last step's end was not checked (the first step, CCD off).
	bool untangle = true;
	// the thickness is at most this times the cloth's spacing: thicker,
	// neighbouring particles of a flat cloth (a ribbon of 2.5 cm quads) are
	// "within the thickness" of each other's triangles, and pushing them
	// apart tears it
	Real max_thickness = Real(0.2);
	// ApplyVelocities(): a pair found inside the thickness comes out over this time (s)
	Real separation_time = Real(0.02);
	int velocity_sweeps = 4;		// ApplyVelocities(): Jacobi sweeps over the pairs
	// GatherAhead(): pairs within the thickness and this times the spacing of
	// the straight paths are gathered
	Real gather_margin = Real(0);

	// the obstacles' contacts of the particles at x, also along their paths
	// from 'start' when it is given (opencloth/contact.h's contacts)
	using Obstacles = std::function<void(const Points& x, const Points* start, std::vector<Contact>& out)>;

	// 'spacing': the cloth's rest spacing; a contact moves a particle at most
	// half of it in one CCD pass. The broad phase: a refitted BVH unless another is given.
	void Init(const Cloth& cloth, Real spacing, std::unique_ptr<BroadPhase> broad = nullptr);

	// x0: the positions at the step's start (free of crossings); x, y, z: the
	// step's end, moved in place; h: the step (for friction)
	CollisionPassStats Apply(const Points& x0, Real* x, Real* y, Real* z, const Real* inv_mass, Real h, const Obstacles& obstacles);

	// Predictive contacts (#34) for solvers that iterate (PBD, XPBD, SBD):
	// after predicting x1 from x0, Predict() finds the obstacles' contacts
	// and the cloth's pairs within twice the thickness at x1 (normals from
	// x0); Constrain(), called after each of the solver's iterations, keeps
	// them (positions only, inequalities), so that the solver finds positions
	// where its constraints and the contacts hold together instead of the
	// pass pushing its result apart afterwards. Apply() still runs after the
	// iterations: the obstacles with friction, one more push of the gathered
	// pairs (instead of gathering and pushing 'iterations' times), the
	// friction between them, and the CCD. How many contacts and pairs.
	std::size_t Predict(const Points& x0, const Points& x1, const Obstacles& obstacles);
	void Constrain(Real* x, Real* y, Real* z, const Real* inv_mass);

	// Velocity-level self-collision (force-based integrators): the pairs
	// that may come within the thickness between x0 and x1 (where the
	// velocities take the particles over the step); how many
	std::size_t GatherAhead(const Points& x0, const Points& x1);
	// after a substep of h that took the particles to x with velocities v
	// (x = the substep's start + h v): each gathered pair, its closest points
	// and normal found again where it is, that ends inside
	// the thickness has its relative normal velocity raised so that it ends
	// at it (no bounce; one that started inside comes out over
	// separation_time), and its sliding slowed by Coulomb friction (self_friction);
	// x moves with it; velocity_sweeps Jacobi sweeps. 'from': where the
	// particles were at the substep's start, if kept (otherwise x - h v, true
	// of the semi-implicit and implicit integrators). Verlet passes its
	// implied velocities in a scratch array.
	void ApplyVelocities(Real* x, Real* y, Real* z, Real* vx, Real* vy, Real* vz, const Real* inv_mass, Real h,
	                     const Points* from = nullptr);
	Real Thickness() const;		// the thickness used: thickness, at most max_thickness x spacing

	SelfCollision& self() { return self_; }
	// the last tangled step's untangling (empty after a step that was not), for drawing it
	const UntangleDebug& untangle_debug() const { return untangle_debug_; }
	const std::vector<char>& frozen() const { return frozen_; }		// per particle, by the last fail-safe

private:
	SelfCollision self_;
	Real spacing_ = 1;
	std::vector<Contact> contacts_, more_, predicted_;		// predicted_: Predict()'s obstacle contacts
	bool predicted_ready_ = false;
	bool clean_ = false;
	UntangleDebug untangle_debug_;		// the last step ended free of intersections (CCD ran on a clean start, or none were found)		// Predict() gathered the pairs Apply() is to finish
	std::vector<Real> pressed_;			// Constrain(): each particle's pushes out of the obstacles over the iterations
	std::vector<char> touched_;			// Apply(): the particles with a predicted obstacle contact
	Vec3Array start_;		// ApplyVelocities() without 'from'
	Vec3Array dv_, dx_;		// ApplyVelocities()' changes, summed over a particle's pairs
	std::vector<int> hits_;
	std::vector<char> frozen_, again_;
	// the obstacles' contacts found again where the particles are now, and
	// applied (positions only); how many. push (or null): each particle's
	// push out of an obstacle along its normal added to it
	std::size_t Reproject(const Points& x0, Real* x, Real* y, Real* z, const Real* inv_mass, const Obstacles& obstacles, Real* push = nullptr);
	// an obstacle contact applied, its push along the normal added to push
	static void KeepOut(const Contact& c, Real* x, Real* y, Real* z, const Real* inv_mass, Real* push);
	std::vector<Real> push_;			// Apply(): the obstacles' pushes during the self-collision
	std::vector<char> rubbed_;
};

}	// namespace opencloth
