// Last modified: 16 December 2026
// opencloth/contact.h: one contact representation for every solver (#29).
//
// A contact is up to four particles i[k] with weights w[k] and a unit normal n,
// such that the separation of the two sides along n is
//     s = n . sum_k w[k] x[i[k]]
// and the contact is resolved when s reaches the thickness (positions), or
// when n . sum_k w[k] v[i[k]] is no longer negative (velocities).
//   particle - obstacle (count 1):      w = { 1 }, n the obstacle's outward
//       normal; 'target' is where the obstacle puts the particle, and
//       'velocity' the obstacle's own velocity there (0 for a still one)
//   vertex p - triangle (a, b, c) (4):  w = { 1, -u, -v, -t }, with u a + v b
//       + t c the point of the triangle closest to p
//   edge (p1, p2) - edge (q1, q2) (4):  w = { -(1 - s), -s, 1 - t, t }, with
//       p1 + s (p2 - p1) and q1 + t (q2 - q1) the closest points
// The vertex-triangle and edge-edge contacts come from opencloth/proximity.h.
//
// The responses work on structure-of-arrays positions and velocities, as the
// solvers keep them:
//   ApplyContactPosition: moves the particles along n (obstacle: to 'target');
//       for position-based solvers, and after any step to push out
//   ApplyContactVelocity: removes the velocity into the contact and reduces
//       the sliding by the friction (or stops it all, for the 0.1 demos' contact)
//   ApplyContactVerlet: the same for Verlet, whose velocity is x - x_last
// A pinned particle (inverse mass 0) does not move in a cloth-cloth contact;
// an obstacle moves any particle, as the colliders always have.
#pragma once

#include "opencloth/colliders.h"
#include "opencloth/vec3.h"

#include <cstddef>
#include <vector>

namespace opencloth {

struct Contact {
	int count = 0;					// 1: a particle and an obstacle; 4: two pieces of cloth
	int i[4] = { -1, -1, -1, -1 };	// particles
	Real w[4] = { 0, 0, 0, 0 };		// weights: separation = n . sum w[k] x[i[k]]
	Vec3 n;							// unit normal: the separation grows along it
	Real distance = 0;				// the separation when the contact was found
	Vec3 target;					// count 1: where the obstacle puts the particle
	Vec3 velocity;					// count 1: the obstacle's velocity (m/s)
	Real friction = 0;				// 0: frictionless; 1: no sliding
	bool stop = false;				// the 0.1 demos' contact: the velocity becomes 0
};

// Three arrays of coordinates, read only (positions, or positions at the
// start of a step).
struct Points {
	const Real* x;
	const Real* y;
	const Real* z;
	Vec3 operator()(int i) const { return Vec3(x[i], y[i], z[i]); }
};

// ---------------------------------------------------------------- obstacles
// The ground and the ellipsoid of the demos as contacts: true if particle i at
// x is inside. The target is exactly what Ground::Collide and Ellipsoid::Collide
// give; the ellipsoid's normal is its surface normal at the target.
bool GroundContact(const Ground& g, int i, const Vec3& x, Contact& c);
bool EllipsoidContact(const Ellipsoid& e, int i, const Vec3& x, Real friction, bool stop, Contact& c);

// A capsule: the points within 'radius' of the segment a-b (a cylinder with
// round ends). CapsuleContact: true if x is inside; the normal points from the
// segment's closest point to x (any direction across the segment if x is on
// it), and the target is on the surface along it. The caller sets 'velocity'
// for a moving capsule.
struct Capsule {
	Vec3 a, b;
	Real radius = 1;
};
bool CapsuleContact(const Capsule& capsule, int i, const Vec3& x, Real friction, Contact& c);

// Every particle against the ground and, if not null, the ellipsoid: appends a
// contact for each particle inside. A particle under the ground and in the
// ellipsoid gets two, the ellipsoid's from the position the ground gave it, as
// CollideGround followed by CollideEllipsoid does.
void FindObstacleContacts(const Ground& ground, const Ellipsoid* ellipsoid, Real friction, bool stop,
                          const Points& x, std::size_t n, std::vector<Contact>& out);

// ---------------------------------------------------------------- responses
// Positions: an obstacle puts its particle at the target. A cloth-cloth
// contact moves its particles along n, in proportion to w[k] / m, until the
// separation is 'thickness' (a little more, so that rounding does not report
// it again); no particle moves further than 'max_correction'.
void ApplyContactPosition(const Contact& c, Real* x, Real* y, Real* z, const Real* inv_mass, Real thickness = 0,
                          Real max_correction = Real(1e30));

// Coulomb friction for the position-based solvers, after ApplyContactPosition
// on an obstacle's contact: how far the particle slid over the surface in a
// step of h seconds (from 'start', relative to the obstacle moving at
// 'velocity') shrinks by up to 'friction' times how far the contact pushed it
// out (-distance): all of it while it is short of that (sticking), so cloth
// rests on a slope and a spinning obstacle drags the cloth along with it.
void ApplyContactPositionFriction(const Contact& c, const Points& start, Real h, Real* x, Real* y, Real* z);

// Velocities: the relative velocity into the contact is removed (an
// inelastic impulse), and the relative sliding is reduced by 'friction', at
// most to zero (Coulomb's law for a cloth-cloth contact, a fraction of the
// sliding for an obstacle, as opencloth::ContactVelocity). 'stop' sets an
// obstacle's particle to the obstacle's velocity.
void ApplyContactVelocity(const Contact& c, Real* vx, Real* vy, Real* vz, const Real* inv_mass);

// The same for Verlet: the velocity over a step of h seconds is x - x_last,
// so x_last changes and the positions stay.
void ApplyContactVerlet(const Contact& c, const Points& x, Real* lx, Real* ly, Real* lz, const Real* inv_mass, Real h);

}	// namespace opencloth
