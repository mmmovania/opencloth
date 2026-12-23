// Last modified: 23 December 2026
// opencloth/contact_scenes.h: the standard contact benchmark scenes (#64),
// the same for every method, so that their contact handling can be compared:
//
//   1 drape on a sphere: a 2 m square cloth dropped flat onto a sphere of
//     0.5 m radius, 1 m above the ground; it settles in folds round it
//   2 cloth on a rotating sphere: a 2 m cloth dropped onto a sphere of 0.5 m
//     radius resting on the ground, which spins up about the vertical after
//     1.5 s; the sphere's friction (0.8) winds the cloth round it while the
//     ground's (0.3) holds back the hem that lies on it (Bridson, Fedkiw
//     and Anderson 2002, figure 2)
//   3 twisted cloth: a ribbon 1 m long and 25 cm wide held at its two ends,
//     which turn the opposite ways about its length where they are, a full
//     turn between them over the run; the twisted ribbon narrows in the middle
//     and folds onto itself (Selle et al. 2009 twist a cloth with a rotating
//     cylinder). It has twice the quads along and half across.
//   4 cloth through a funnel: a 1 m square cloth falls flat into a funnel
//     (an open cone, a triangle mesh, 1.6 m across at the top, 50 cm at the
//     neck), nothing held: it slides down the wall, takes the funnel's shape
//     and crumples through the neck in layers (Harmon et al. 2008 shove
//     cloth through a narrow funnel)
//   5 layers on a rotating sphere: three 2 m cloths, each turned 15 degrees
//     from the one below and 6 cm above it, fall onto scene 2's sphere,
//     which spins up after 1.5 s; the layers drag on each other and on the
//     ground, so the cloth's own contacts carry the friction too
//
// Gravity is the solver's own (9.81 m/s^2 down). A scene gives the cloth (its
// held particles pinned), how long to run it, where the held particles are at
// any time (HeldPosition; MoveHeld, HoldAt) and the obstacles' contacts at any time (FindContacts,
// the ground included), as the contacts of opencloth/contact.h, so every
// solver takes them as it takes the demos' ellipsoid. The cloth's own
// contacts are the solver's self-collision (opencloth/ccd.h); the benchmark
// counts what crosses at the end with CountIntersections.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/colliders.h"
#include "opencloth/contact.h"
#include "opencloth/mass_spring.h"
#include "opencloth/mesh_collider.h"
#include "opencloth/vec3.h"

#include <cstddef>
#include <vector>

namespace opencloth {

enum class ContactSceneKind { Drape = 1, RotatingSphere = 2, Twist = 3, Funnel = 4, Layers = 5 };
constexpr int kNumContactScenes = 5;

// "drape on a sphere", ...; 'kind' 1 to 5
const char* ContactSceneName(int kind);

struct ContactScene {
	int kind = 1;
	Cloth cloth;					// the held particles are pinned
	int layers = 1;					// scene 5: the cloth is this many grids, one after another
	// each grid's particles along a row and its rows (particle j * columns + i,
	// each layer after the one before): quads + 1 each, the ribbon 2 quads + 1
	// along and quads / 2 + 1 across (the GPU methods' textures)
	int columns = 0, rows = 0;
	Real duration = 5;				// how long the benchmark runs it (s)
	Real friction = Real(0.3);		// with the obstacles (and the ground, unless ground_friction is given)
	Real ground_friction = -1;		// the ground's, if not 'friction' (scenes 2 and 5: 0.3, the sphere 0.8)
	Real offset = Real(0.02);		// the cloth keeps this far off the obstacles (m)

	// The cloth here is softer than the 0.1 demos': the methods' bending times
	// bend_scale and their shear springs times shear_scale. The demos' bending
	// springs are as stiff as their stretch springs (600 against 500 N/m), so
	// on these smaller, lighter cloths they stood like rubber sheets: the
	// drape's cloth balanced on the sphere as a board instead of falling round
	// it. At a tenth of that they still slid off it to one side; at these
	// scales the cloth drapes round it. Every method softens the same way (Soften(); the apps and
	// bench_solvers), so they still compare.
	Real bend_scale = Real(0.001), shear_scale = Real(0.01);
	void Soften(SpringStiffness& k) const {
		k.ks_bend *= bend_scale; k.kd_bend *= bend_scale;
		k.ks_shear *= shear_scale; k.kd_shear *= shear_scale;
	}
	Ground ground;					// at y = 0, with the friction

	// the sphere (scenes 1, 2 and 5), spinning about the vertical through its
	// centre at 'spin' rad/s (counter-clockwise seen from above) from time
	// 'spin_from' on, reaching it over one second
	bool sphere = false;
	Vec3 centre;
	Real radius = 0;
	Real spin = 0, spin_from = 0;

	// the funnel (scene 4): an open cone, both sides solid, its neck at height 'neck'
	TriangleMesh funnel;
	Real neck = 0;
	MeshCollider funnel_collider;

	// the held particles (the cloth's pinned ones: the ribbon's ends) and
	// where they start; they turn about 'axis_point' + s 'axis' at 'twist'
	// rad/s, those on the side of axis_point - 'axis' one way, the others the
	// other way, and come closer along the axis at 'squeeze' m/s each
	std::vector<std::uint32_t> held;
	std::vector<Vec3> held_start;
	Vec3 axis_point, axis = Vec3(1, 0, 0);
	Real twist = 0, squeeze = 0;

	// where to look from: the point, the distance, yaw and pitch (degrees),
	// for the apps' cameras
	Vec3 look_at;
	Real view_distance = 4, view_yaw = 30, view_pitch = 25;

	// the sphere's angle about the vertical (rad) and its angular velocity at 'time'
	Real SphereAngle(Real time) const;
	Real SphereSpin(Real time) const;
	// the velocity of the sphere's surface at point x
	Vec3 SphereVelocity(const Vec3& x, Real time) const;

	// where held particle k is at 'time'
	Vec3 HeldPosition(std::size_t k, Real time) const;
	// moves the held particles there (their velocity: the rate they move at),
	// at the start of a frame, for a solver that does not use HoldAt()
	void MoveHeld(Real time, ParticleData& p) const;
	// within a step: the held particles where they are at 'time' (the step's
	// end), written into x, y, z (a solver's end positions) before the
	// self-collision, so that its CCD sees their motion too. Moved all at once
	// at the start of a frame instead, a held edge could cross the cloth
	// unseen; and where the self-collision's fail-safe put a held particle
	// back, it catches up in the next step, again seen.
	void HoldAt(Real time, Real* x, Real* y, Real* z) const;


	// the ground's, the sphere's (with its surface's velocity) and the funnel's
	// contacts of the particles at x, at 'time'; 'start' (optional): where they
	// were at the start of the step, so that the funnel also catches a particle
	// whose path crossed it. Appended to 'out'.
	void FindContacts(const Points& x, const Points* start, std::size_t n, Real time, std::vector<Contact>& out) const;

};

// Scene 'kind' (1 to 5) with 'quads' quads along each side of the cloth (the
// ribbon: 2 x quads along, quads / 2 across; the benchmark uses 20, as the
// apps' default) and the fabric's weight (g/m^2).
ContactScene MakeContactScene(int kind, int quads = 20, Real gsm = Real(200.0));

// The funnel's mesh: an open cone from radius r_top at height y_top down to
// r_neck at y_neck, round the vertical through (0, 0), 'around' segments.
TriangleMesh FunnelMesh(Real r_top, Real y_top, Real r_neck, Real y_neck, int around = 48, int rings = 6);

}	// namespace opencloth
