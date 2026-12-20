// Last modified: 20 December 2026
// test_stability: every method run without a window, checked for NaNs and
// bounded energy (issue #24).
//
// The scene is the apps': the 4 m cloth held at two corners falls onto the
// ellipsoid and is left to settle. Each method runs 10 simulated seconds in
// fixed 1/60 s steps:
//
//   0 - 2 s     falls onto the ellipsoid
//   2 - 5 s     its free corner is dragged around and under the ellipsoid
//   5 - 10 s    let go, settles
//
// After every step:
//   * every position and velocity is finite (no NaN, no infinity)
//   * no particle is below the ground or inside the ellipsoid
//   * the energy (kinetic + gravitational + spring) is bounded: while nothing
//     pulls the cloth it may only lose energy, so it never exceeds the energy
//     at the start, or at the moment the mouse let go, by more than 2 % of the
//     initial energy
// At the end:
//   * with the default sliding contact, the cloth has settled: its kinetic
//     energy is below 1 % of the initial energy ('stop' can glue it to the
//     ellipsoid). A cloth that is still moving at 10 s gets up to 10 s more,
//     with the same checks after every step: a folded, lightly damped cloth
//     can slip off the ellipsoid late, and when it does is chaotic (XPBD with
//     self-collision: moving the start by 1 nm changes its kinetic energy at
//     10 s from 0.8 J to 4.7 J, and other compilers round differently). The
//     table then says when it settled.
//
// Each method runs with both ellipsoid contacts of the apps ('slide' with a
// margin, and 'stop' as in the 0.1 demos); the midpoint and RK4 options of
// explicit Euler, which cost two and four times as much, with 'slide' only.
// The parameters are the apps' defaults.
//
// The no-intersection check (#48): after every step, the edges that properly
// cross a triangle of the cloth (opencloth::CountIntersections). A method
// with self-collision (PBD and XPBD + self-collision) must have none at any step; for
// the others the table shows the most at any step, for information: nothing
// keeps their cloth from passing through itself.
//
// Prints a table, and each failed check; returns 1 if any failed.
#include "opencloth/cloth.h"
#include "opencloth/ccd.h"
#include "opencloth/colliders.h"
#include "opencloth/contact.h"
#include "opencloth/sbd.h"
#include "opencloth/vbd.h"
#include "opencloth/pd.h"
#include "opencloth/fast_projection.h"
#include "opencloth/xpbd.h"
#include "opencloth/corotated_fem.h"
#include "opencloth/imex.h"
#include "opencloth/interaction.h"
#include "opencloth/grid_implicit_euler.h"
#include "opencloth/grid_spring_verlet.h"
#include "opencloth/jacobi_verlet.h"
#include "opencloth/mass_spring.h"
#include "opencloth/pbd.h"
#include "opencloth/vec3.h"

#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

using namespace opencloth;

static int failures = 0;

// the limits of the checks
const double kEnergySlack = 0.02;		// growth allowed without a pull, as a fraction of the initial energy
const double kSettled = 0.01;			// kinetic energy at the end, as a fraction of the initial energy
// how far a particle may end up inside the ellipsoid (sphere space, radius 1):
// strain limiting runs after the collision, as in the 0.1 demos, and can pull a
// particle back in a little
const Real kMaxPenetration = Real(0.1);

// ---------------------------------------------------------------- the scene

const Real kStep = Real(1.0) / Real(60.0);
const int kSteps = 600;					// 10 s
const int kMaxSteps = 1200;				// 20 s: the most a sliding cloth gets to settle
const int kDragStart = 120, kDragEnd = 300;
const int kCorner = 420;				// the free corner (20, 20)
const Real kGravity = Real(9.81);

static Cloth MakeCloth() {
	GridDesc g;		// 20 x 20 quads, 4 m, 200 g/m^2, at y = 5
	Cloth c = MakeGrid(g);
	c.Pin(0);
	c.Pin(20);
	return c;
}

// the apps' ellipsoid: translate (0, 2, 0), rotate 45 degrees about x, scale (1, 1, 0.5)
static Ellipsoid MakeEllipsoid(Real radius) {
	const Real c = std::cos(Real(3.14159265) / 4), s = std::sin(Real(3.14159265) / 4);
	Ellipsoid e;
	const Real t[16] = { 1, 0, 0, 0, 0, c, s, 0, 0, -s * Real(0.5), c * Real(0.5), 0, 0, 2, 0, 1 };
	const Real i[16] = { 1, 0, 0, 0, 0, c, -2 * s, 0, 0, s, 2 * c, 0, 0, -2 * c, 4 * s, 1 };
	for (int k = 0; k < 16; k++) { e.transform.m[k] = t[k]; e.inverse.m[k] = i[k]; }
	e.radius = radius;
	return e;
}

// where the mouse pulls the corner at step k of the drag
static Vec3 DragTarget(int k) {
	const Vec3 path[4] = { Vec3(Real(1.5), Real(1.0), Real(2.0)), Vec3(Real(0.5), Real(0.3), Real(1.2)), Vec3(-Real(0.5), Real(0.4), -Real(0.8)), Vec3(-Real(1.5), Real(1.2), -Real(1.5)) };
	const int per = (kDragEnd - kDragStart) / 4;
	return path[(k - kDragStart) / per];
}

struct ContactMode {
	const char* name;
	bool slide;
	Real margin;
	Real friction;
};
const ContactMode kContacts[2] = { { "slide", true, Real(0.05), Real(0.2) }, { "stop", false, Real(0.0), Real(0.0) } };

// ---------------------------------------------------------------- the methods

// one method in the scene: its step, and the velocity of particle i (Verlet
// keeps it as x - x_last)
struct Method {
	std::string name;
	Cloth cloth;
	std::function<void(int k)> step;		// step number k
	std::function<Vec3(std::size_t)> velocity;
	const std::vector<Spring>* springs = nullptr;	// for the spring energy, if it has springs
};

// the mass-spring methods share their set-up; 'integrator' 0 explicit Euler,
// 1 midpoint, 2 RK4, 3 Verlet, 4 implicit Euler, 5 semi-implicit Euler, 6 IMEX
struct MassSpringRun {
	Cloth cloth = MakeCloth();
	std::vector<Spring> springs;
	ForceParams forces;
	MouseDrag mouse;
	Vec3Array f, v, x_last;
	ImplicitEuler implicit;
	Imex imex;
	Ellipsoid ellipsoid;
	Ground ground;
	ContactMode contact;
	std::vector<Contact> contacts;		// opencloth/contact.h
	int integrator, substeps;

	MassSpringRun(int integrator_, const ContactMode& contact_) : contact(contact_), integrator(integrator_) {
		SpringStiffness k;		// the apps' defaults per method
		if (integrator == 3 || integrator == 5) { k.kd_struct = k.kd_shear = k.kd_bend = -Real(0.25); }
		if (integrator == 4 || integrator == 6) { k.kd_struct = k.kd_shear = k.kd_bend = -Real(2.0); }
		springs = MakeSprings(cloth, k);
		forces.damping = (integrator == 4) ? Real(0.0) : -Real(1.25);
		// implicit Euler: 2 substeps, the apps' default (with one step a frame, as
		// in the 0.1 demo, the falling cloth lands 0.15 m deep in the ellipsoid
		// and gains energy when it is pushed out)
		substeps = (integrator == 4) ? 2 : (integrator == 6) ? 8 : (integrator == 3 || integrator == 5) ? 24 : 48;
		ellipsoid = MakeEllipsoid(Real(1.0) + contact.margin);
		const ParticleData& p = cloth.particles;
		if (integrator == 6) imex.Init(p, springs, kStep / Real(substeps));
		x_last.x = p.x; x_last.y = p.y; x_last.z = p.z;
	}

	void Step(int k) {
		ParticleData& p = cloth.particles;
		mouse.index = (k >= kDragStart && k < kDragEnd) ? kCorner : -1;
		if (mouse.index != -1) mouse.target = DragTarget(k);
		mouse.spring.max_force = Real(500.0);	// a hard pull
		const Real h = kStep / Real(substeps);
		auto compute = [&]() { ComputeForces(p, springs, forces, mouse, f); };
		for (int s = 0; s < substeps; s++) {
			switch (integrator) {
			case 0: compute(); IntegrateExplicitEuler(p, f, h); break;
			case 1: compute(); IntegrateMidpoint(p, f, h, compute); break;
			case 2: compute(); IntegrateRK4(p, f, h, compute); break;
			case 3:
				VerletVelocities(p, x_last, h, v);
				ComputeForces(p, v, springs, forces, mouse, f);
				IntegrateVerlet(p, x_last, f, h);
				break;
			case 4: compute(); implicit.Step(p, springs, f, mouse, h); break;
			case 5: compute(); IntegrateSemiImplicitEuler(p, f, h); break;
			case 6: compute(); imex.Step(p, f, h); break;
			}
			// the ground and the ellipsoid as contacts (opencloth/contact.h): pushed
			// out, then the velocity (Verlet: x - x_last) slides or stops
			contacts.clear();
			FindObstacleContacts(ground, &ellipsoid, contact.friction, !contact.slide, Points{ p.x.data(), p.y.data(), p.z.data() },
			                     p.size(), contacts);
			for (const Contact& c : contacts) {
				ApplyContactPosition(c, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data());
				if (integrator == 3)
					ApplyContactVerlet(c, Points{ p.x.data(), p.y.data(), p.z.data() }, x_last.x.data(), x_last.y.data(),
					                   x_last.z.data(), p.inv_mass.data(), h);
				else
					ApplyContactVelocity(c, p.vx.data(), p.vy.data(), p.vz.data(), p.inv_mass.data());
			}
			if (integrator == 3) LimitStrainPositions(p, springs);
			else LimitStrain(p, springs, h);
		}
	}

	Vec3 Velocity(std::size_t i) const {
		const ParticleData& p = cloth.particles;
		if (integrator != 3)
			return Vec3(p.vx[i], p.vy[i], p.vz[i]);
		const Real h = kStep / Real(substeps);
		return Vec3(p.x[i] - x_last.x[i], p.y[i] - x_last.y[i], p.z[i] - x_last.z[i]) / h;
	}
};

struct PbdRun {
	Cloth cloth = MakeCloth();
	PbdSolver solver;
	Ellipsoid ellipsoid;
	Ground ground;
	bool self_collision = false;
	SelfCollision self;		// opencloth/ccd.h, with self_collision
	explicit PbdRun(const ContactMode& contact, bool self_collision_ = false) : self_collision(self_collision_) {
		if (self_collision) self.Init(cloth);
		solver.Init(cloth, Real(1.0), Real(0.5));
		ellipsoid = MakeEllipsoid(Real(1.0) + contact.margin);
	}
	void Step(int k) {
		ParticleData& p = cloth.particles;
		PbdMouse mouse;
		mouse.index = (k >= kDragStart && k < kDragEnd) ? kCorner : -1;
		if (mouse.index != -1) mouse.target = DragTarget(k);
		mouse.k_prime = IterationStiffness(Real(0.5), solver.iterations);
		solver.Predict(p, kStep);
		solver.Project(p, mouse, ground);
		Vec3Array& q = solver.predicted;
		// velocities come from the positions in Finish(): the contacts slide either way
		std::vector<Contact> contacts;
		FindObstacleContacts(Ground(-Real(1e30)), &ellipsoid, 0, false, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(), contacts);
		for (const Contact& c : contacts)		// the ground is one of Project's constraints
			ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
		// self-collision: from the positions at the start of the step to q
		if (self_collision)
			self.Resolve(Points{ p.x.data(), p.y.data(), p.z.data() }, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
		solver.Finish(p, kStep);
	}
};

// strain based dynamics (opencloth/sbd.h) with the apps' defaults: 10
// iterations, every strain mode at 1, bending 0.5; contacts as PBD's
struct SbdRun {
	Cloth cloth = MakeCloth();
	SbdSolver solver;
	Ellipsoid ellipsoid;
	Ground ground;
	explicit SbdRun(const ContactMode& contact) {
		solver.Init(cloth, SbdStiffness());
		ellipsoid = MakeEllipsoid(Real(1.0) + contact.margin);
	}
	void Step(int k) {
		ParticleData& p = cloth.particles;
		PbdMouse mouse;
		mouse.index = (k >= kDragStart && k < kDragEnd) ? kCorner : -1;
		if (mouse.index != -1) mouse.target = DragTarget(k);
		mouse.k_prime = IterationStiffness(Real(0.5), solver.iterations);
		solver.Predict(p, kStep);
		solver.Project(p, mouse, ground);
		Vec3Array& q = solver.predicted();
		std::vector<Contact> contacts;
		FindObstacleContacts(Ground(-Real(1e30)), &ellipsoid, 0, false, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(), contacts);
		for (const Contact& c : contacts)
			ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
		solver.Finish(p, kStep);
	}
	Vec3 Velocity(std::size_t i) const {
		const ParticleData& p = cloth.particles;
		return Vec3(p.vx[i], p.vy[i], p.vz[i]);
	}
};

// XPBD (opencloth/xpbd.h) on the mass-spring methods' springs, with the
// apps' defaults: 10 substeps of 2 iterations; contacts on the predicted
// positions as for PBD, with Coulomb position friction, and self-collision as
// PBD + self-collision has it
struct XpbdRun {
	Cloth cloth = MakeCloth();
	XpbdSolver solver;
	std::vector<Spring> springs;		// for the energy
	Ellipsoid ellipsoid;
	Ground ground;
	bool self_collision = false;
	SelfCollision self;
	ContactMode contact;
	explicit XpbdRun(const ContactMode& contact_, bool self_collision_ = false) : self_collision(self_collision_), contact(contact_) {
		SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = -Real(0.25);
		springs = MakeSprings(cloth, k);
		solver.iterations = 2;
		solver.Init(springs);
		if (self_collision) self.Init(cloth);
		ellipsoid = MakeEllipsoid(Real(1.0) + contact.margin);
	}
	void Step(int k) {
		ParticleData& p = cloth.particles;
		MouseDrag mouse;
		mouse.index = (k >= kDragStart && k < kDragEnd) ? kCorner : -1;
		if (mouse.index != -1) mouse.target = DragTarget(k);
		mouse.spring.max_force = Real(500.0);
		const Real h = kStep / 10;
		for (int sub = 0; sub < 10; sub++) {
			solver.Predict(p, h);
			solver.Project(p, mouse, ground, h);
			Vec3Array& q = solver.predicted;
			std::vector<Contact> contacts;
			FindObstacleContacts(Ground(-Real(1e30)), &ellipsoid, contact.friction, false, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(),
			                     contacts);
			const Points start{ p.x.data(), p.y.data(), p.z.data() };
			for (const Contact& c : contacts) {
				ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
				ApplyContactPositionFriction(c, start, h, q.x.data(), q.y.data(), q.z.data());
			}
			if (self_collision)
				self.Resolve(Points{ p.x.data(), p.y.data(), p.z.data() }, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
			solver.Finish(p, h);
		}
	}
	Vec3 Velocity(std::size_t i) const {
		const ParticleData& p = cloth.particles;
		return Vec3(p.vx[i], p.vy[i], p.vz[i]);
	}
};

// vertex block descent (opencloth/vbd.h) with the apps' defaults: the
// mass-spring methods' springs (kd -0.25: beta 0.0005 s), or StVK triangles of
// 1000 N/m with the bending springs; 10 substeps of 2 iterations, no
// Chebyshev acceleration. The obstacles' contacts are found at the inertia
// target y before the solve, as penalty energies with friction, and
// what is still inside after it is pushed out, found where it is then.
struct VbdRun {
	Cloth cloth = MakeCloth();
	VbdSolver solver;
	std::vector<Spring> springs;		// for the energy
	Ellipsoid ellipsoid;
	Ground ground;
	ContactMode contact;
	VbdRun(const ContactMode& contact_, bool stvk) : contact(contact_) {
		SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = -Real(0.25);
		if (stvk) {
			solver.AddTriangles(cloth, MembraneLameFromYoung(1000, Real(0.3)), Real(0.0005));
			k.ks_struct = k.ks_shear = 0;
			for (const Spring& s : MakeSprings(cloth, k))
				if (s.ks > 0) springs.push_back(s);
		} else {
			springs = MakeSprings(cloth, k);
		}
		solver.AddSprings(springs);
		solver.Build(cloth.particles.size());
		solver.iterations = 2;
		ellipsoid = MakeEllipsoid(Real(1.0) + contact.margin);
	}
	void Step(int k) {
		ParticleData& p = cloth.particles;
		MouseDrag mouse;
		mouse.index = (k >= kDragStart && k < kDragEnd) ? kCorner : -1;
		if (mouse.index != -1) mouse.target = DragTarget(k);
		mouse.spring.max_force = Real(500.0);
		const Real h = kStep / 10;
		for (int sub = 0; sub < 10; sub++) {
			solver.Predict(p, h);
			const Vec3Array& y = solver.Inertia();
			solver.contacts.clear();
			FindObstacleContacts(ground, &ellipsoid, contact.friction, !contact.slide, Points{ y.x.data(), y.y.data(), y.z.data() }, y.size(),
			                     solver.contacts);
			solver.Solve(p, mouse, h);
			Vec3Array& q = solver.positions;
			std::vector<Contact> inside;
			FindObstacleContacts(ground, &ellipsoid, contact.friction, !contact.slide, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(),
			                     inside);
			for (const Contact& c : inside)
				ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
			solver.Finish(p, h);
		}
	}
	Vec3 Velocity(std::size_t i) const {
		const ParticleData& p = cloth.particles;
		return Vec3(p.vx[i], p.vy[i], p.vz[i]);
	}
};

// augmented vertex block descent (VbdSolver with 'augmented', #62) with the
// apps' defaults: the structural and shear springs hard (an inextensible
// cloth), the bending springs ramped up to their ks; 20 substeps of 2
// iterations; the obstacles' contacts hard, with friction, found at y, and
// what is still inside after the solve pushed out
struct AvbdRun {
	Cloth cloth = MakeCloth();
	VbdSolver solver;
	std::vector<Spring> springs;		// for the energy (the hard ones at rest have none)
	Ellipsoid ellipsoid;
	Ground ground;
	ContactMode contact;
	explicit AvbdRun(const ContactMode& contact_) : contact(contact_) {
		SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = -Real(0.25);
		springs = MakeSprings(cloth, k);
		solver.augmented = true;
		solver.AddSprings(springs);
		for (std::size_t e = 0; e < cloth.num_edges(); e++) solver.springs[e].hard = true;
		solver.Build(cloth.particles.size());
		solver.iterations = 2;
		ellipsoid = MakeEllipsoid(Real(1.0) + contact.margin);
	}
	void Step(int k) {
		ParticleData& p = cloth.particles;
		MouseDrag mouse;
		mouse.index = (k >= kDragStart && k < kDragEnd) ? kCorner : -1;
		if (mouse.index != -1) mouse.target = DragTarget(k);
		mouse.spring.max_force = Real(500.0);
		const Real h = kStep / 20;
		for (int sub = 0; sub < 20; sub++) {
			solver.Predict(p, h);
			const Vec3Array& y = solver.Inertia();
			solver.contacts.clear();
			FindObstacleContacts(ground, &ellipsoid, contact.friction, !contact.slide, Points{ y.x.data(), y.y.data(), y.z.data() }, y.size(),
			                     solver.contacts);
			solver.Solve(p, mouse, h);
			Vec3Array& q = solver.positions;
			std::vector<Contact> inside;
			FindObstacleContacts(ground, &ellipsoid, contact.friction, !contact.slide, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(),
			                     inside);
			for (const Contact& c : inside)
				ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
			solver.Finish(p, h);
		}
	}
	Vec3 Velocity(std::size_t i) const {
		const ParticleData& p = cloth.particles;
		return Vec3(p.vx[i], p.vy[i], p.vz[i]);
	}
};

// projective dynamics (opencloth/pd.h) with the apps' defaults: the
// mass-spring methods' springs, or strain constraints on the triangles (1000
// N/m) with the bending springs; 10 substeps of 2 iterations; contacts on the
// solved positions with Coulomb friction, as XPBD's
struct PdRun {
	Cloth cloth = MakeCloth();
	PdSolver solver;
	std::vector<Spring> springs;		// for the energy
	Ellipsoid ellipsoid;
	Ground ground;
	ContactMode contact;
	PdRun(const ContactMode& contact_, bool strain) : contact(contact_) {
		SpringStiffness k;
		if (strain) {
			solver.AddTriangles(cloth, MembraneLameFromYoung(1000, Real(0.3)).mu);
			k.ks_struct = k.ks_shear = 0;
			for (const Spring& s : MakeSprings(cloth, k))
				if (s.ks > 0) springs.push_back(s);
		} else {
			springs = MakeSprings(cloth, k);
		}
		solver.AddSprings(springs);
		solver.iterations = 2;
		ellipsoid = MakeEllipsoid(Real(1.0) + contact.margin);
	}
	void Step(int k) {
		ParticleData& p = cloth.particles;
		MouseDrag mouse;
		mouse.index = (k >= kDragStart && k < kDragEnd) ? kCorner : -1;
		if (mouse.index != -1) mouse.target = DragTarget(k);
		mouse.spring.max_force = Real(500.0);
		const Real h = kStep / 10;
		for (int sub = 0; sub < 10; sub++) {
			solver.Predict(p, h, nullptr, mouse);
			solver.Solve(p, h);
			Vec3Array& q = solver.positions;
			std::vector<Contact> contacts;
			FindObstacleContacts(ground, &ellipsoid, contact.friction, false, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(), contacts);
			const Points start{ p.x.data(), p.y.data(), p.z.data() };
			for (const Contact& c : contacts) {
				ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
				ApplyContactPositionFriction(c, start, h, q.x.data(), q.y.data(), q.z.data());
			}
			solver.Finish(p, h);
		}
	}
	Vec3 Velocity(std::size_t i) const {
		const ParticleData& p = cloth.particles;
		return Vec3(p.vx[i], p.vy[i], p.vz[i]);
	}
};

// fast projection (opencloth/fast_projection.h) with the apps' defaults:
// the structural edges inextensible (strain within 0.1 %), the mass-spring
// methods' shear and bending springs integrated implicitly, 10 substeps;
// contacts on the projected positions with Coulomb friction, as XPBD's
struct EsicRun {
	Cloth cloth = MakeCloth();
	FastProjectionSolver solver;
	Ellipsoid ellipsoid;
	Ground ground;
	ContactMode contact;
	explicit EsicRun(const ContactMode& contact_) : contact(contact_) {
		solver.AddCloth(cloth, SpringStiffness());
		ellipsoid = MakeEllipsoid(Real(1.0) + contact.margin);
	}
	void Step(int k) {
		ParticleData& p = cloth.particles;
		MouseDrag mouse;
		mouse.index = (k >= kDragStart && k < kDragEnd) ? kCorner : -1;
		if (mouse.index != -1) mouse.target = DragTarget(k);
		mouse.spring.max_force = Real(500.0);
		std::vector<Contact> contacts;
		for (int sub = 0; sub < 10; sub++)
			solver.Step(p, kStep / 10, nullptr, mouse, [&](const ParticleData& q0, Vec3Array& q, Real h) {
				contacts.clear();
				FindObstacleContacts(ground, &ellipsoid, contact.friction, false, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(), contacts);
				const Points start{ q0.x.data(), q0.y.data(), q0.z.data() };
				for (const Contact& c : contacts) {
					ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), q0.inv_mass.data());
					ApplyContactPositionFriction(c, start, h, q.x.data(), q.y.data(), q.z.data());
				}
			});
	}
	Vec3 Velocity(std::size_t i) const {
		const ParticleData& p = cloth.particles;
		return Vec3(p.vx[i], p.vy[i], p.vz[i]);
	}
};

// GPU PBD's CPU version (opencloth/jacobi_verlet.h): the demos/pbd_glsl
// defaults, 4 substeps of 20 Jacobi passes. Its contacts are positions only, so
// it runs once.
struct JacobiVerletRun {
	Cloth cloth = MakeCloth();
	JacobiVerlet solver;
	Ellipsoid ellipsoid = MakeEllipsoid(Real(1.05));
	Ground ground;
	JacobiVerletRun() { solver.Init(cloth.particles, 20, Real(4.0) / 20); }
	void Step(int k) {
		const bool dragging = k >= kDragStart && k < kDragEnd;
		const Vec3 target = dragging ? DragTarget(k) : Vec3();
		for (int s = 0; s < 4; s++)
			solver.Step(cloth.particles, kStep / 4, dragging ? kCorner : -1, target,
			            [&](Real* x, Real* y, Real* z, std::size_t n) {
				            CollideGround(ground, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {});
				            CollideEllipsoid(ellipsoid, x, y, z, n, [](std::size_t) {});
			            });
	}
	Vec3 Velocity(std::size_t i) const {
		const ParticleData& p = cloth.particles;
		return Vec3(p.vx[i], p.vy[i], p.vz[i]);
	}
};

// GPU Mass Spring Verlet's CPU version (opencloth/grid_spring_verlet.h): the
// apps' defaults, 24 substeps, strain limiting, contact with friction 0.2.
struct GridSpringVerletRun {
	Cloth cloth = MakeCloth();
	GridSpringVerlet solver;
	Ellipsoid ellipsoid = MakeEllipsoid(Real(1.05));
	Ground ground;
	GridSpringVerletRun() { solver.Init(cloth.particles, 20, Real(4.0) / 20); }
	void Step(int k) {
		const bool dragging = k >= kDragStart && k < kDragEnd;
		const Vec3 target = dragging ? DragTarget(k) : Vec3();
		for (int s = 0; s < 24; s++)
			solver.Step(cloth.particles, kStep / 24, dragging ? kCorner : -1, target,
			            [&](Real* x, Real* y, Real* z, std::size_t n) {
				            CollideGround(ground, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {});
				            CollideEllipsoid(ellipsoid, x, y, z, n, [](std::size_t) {});
			            });
	}
	Vec3 Velocity(std::size_t i) const {
		const ParticleData& p = cloth.particles;
		return Vec3(p.vx[i], p.vy[i], p.vz[i]);
	}
};

// GPU Implicit Euler's CPU version (opencloth/grid_implicit_euler.h): the
// apps' defaults, 2 substeps of 50 conjugate gradient iterations.
struct GridImplicitRun {
	Cloth cloth = MakeCloth();
	GridImplicitEuler solver;
	Ellipsoid ellipsoid = MakeEllipsoid(Real(1.05));
	Ground ground;
	GridImplicitRun() { solver.Init(cloth.particles, 20, Real(4.0) / 20); }
	void Step(int k) {
		const bool dragging = k >= kDragStart && k < kDragEnd;
		const Vec3 target = dragging ? DragTarget(k) : Vec3();
		for (int s = 0; s < 2; s++)
			solver.Step(cloth.particles, kStep / 2, dragging ? kCorner : -1, target,
			            [&](Real* x, Real* y, Real* z, std::size_t n) {
				            CollideGround(ground, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {});
				            CollideEllipsoid(ellipsoid, x, y, z, n, [](std::size_t) {});
			            });
	}
	Vec3 Velocity(std::size_t i) const {
		const ParticleData& p = cloth.particles;
		return Vec3(p.vx[i], p.vy[i], p.vz[i]);
	}
};

// corotated FEM's cloth (opencloth/corotated_fem.h): the apps' defaults, 800
// triangle membranes of 1000 N/m and bending springs, 4 implicit substeps a
// frame (with one, the cloth lands deep in the ellipsoid and gains energy when
// the contact pushes it out, as implicit Euler with one: it has no strain
// limiting to take up the push)
struct FemRun {
	Cloth cloth = MakeCloth();
	CorotatedFem fem;
	Ellipsoid ellipsoid;
	Ground ground;
	ContactMode contact;
	std::vector<Contact> contacts;
	std::vector<Spring> bending;		// for the energy
	explicit FemRun(const ContactMode& contact_) : contact(contact_) {
		fem.mass_damping = Real(0.5);
		fem.InitTriangles(cloth, Real(1000.0), Real(0.3), Real(600.0), -Real(2.0));
		ellipsoid = MakeEllipsoid(Real(1.0) + contact.margin);
		for (std::size_t b = 0; b < cloth.num_bending(); b++) {
			Spring s;
			s.a = int(cloth.bending[3 * b]); s.b = int(cloth.bending[3 * b + 1]);
			s.rest = cloth.bending_rest[b]; s.ks = Real(600.0); s.kd = 0;
			bending.push_back(s);
		}
	}
	void Step(int k) {
		ParticleData& p = cloth.particles;
		MouseDrag mouse;
		mouse.index = (k >= kDragStart && k < kDragEnd) ? kCorner : -1;
		if (mouse.index != -1) mouse.target = DragTarget(k);
		mouse.spring.max_force = Real(500.0);
		for (int sub = 0; sub < 4; sub++) {
			fem.Step(p, Vec3(0, -kGravity, 0), mouse, kStep / 4);
			contacts.clear();
			FindObstacleContacts(ground, &ellipsoid, contact.friction, !contact.slide, Points{ p.x.data(), p.y.data(), p.z.data() },
			                     p.size(), contacts);
			for (const Contact& c : contacts) {
				ApplyContactPosition(c, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data());
				ApplyContactVelocity(c, p.vx.data(), p.vy.data(), p.vz.data(), p.inv_mass.data());
			}
		}
	}
	Vec3 Velocity(std::size_t i) const {
		const ParticleData& p = cloth.particles;
		return Vec3(p.vx[i], p.vy[i], p.vz[i]);
	}
};

// ---------------------------------------------------------------- the checks

struct Energy { double kinetic, gravity, spring; double total() const { return kinetic + gravity + spring; } };

template <class Run>
static Energy MeasureEnergy(const Run& run, const std::vector<Spring>* springs) {
	const ParticleData& p = run.cloth.particles;
	Energy e = { 0, 0, 0 };
	for (std::size_t i = 0; i < p.size(); i++) {
		const Vec3 v = run.Velocity(i);
		e.kinetic += 0.5 * p.mass[i] * Dot(v, v);
		e.gravity += double(p.mass[i]) * kGravity * p.y[i];
	}
	if (springs)
		for (const Spring& s : *springs) {
			const double stretch = p.distance(s.a, s.b) - s.rest;
			e.spring += 0.5 * s.ks * stretch * stretch;
		}
	return e;
}

struct PbdVelocity {		// PbdRun's velocities are the particles' own
	const PbdRun& run;
	const Cloth& cloth;
	Vec3 Velocity(std::size_t i) const {
		const ParticleData& p = cloth.particles;
		return Vec3(p.vx[i], p.vy[i], p.vz[i]);
	}
};

// runs and checks one method
template <class StepFn, class EnergyFn>
static void Check(const std::string& name, bool slide, const Cloth& cloth, const Ellipsoid& ellipsoid, StepFn step, EnergyFn energy,
                  bool self_collision = false) {
	const ParticleData& p = cloth.particles;
	const double e0 = energy().total();
	const double slack = kEnergySlack * e0;
	double bound = e0, e_release = 0, worst_excess = 0;
	Real deepest = 0;		// furthest into the ellipsoid, in sphere space (radius 1)
	Real lowest = 0;		// furthest below the ground (m)
	int nan_step = -1;
	const CollisionMesh mesh = MakeCollisionMesh(cloth);
	std::size_t crossings = 0;		// the most edges through a triangle at any step
	int first_crossing = -1;
	int steps = 0;
	for (int k = 0; k < kMaxSteps && nan_step < 0; k++) {
		step(k);
		const std::size_t c = CountIntersections(mesh, Points{ p.x.data(), p.y.data(), p.z.data() });
		if (c > crossings) crossings = c;
		if (c > 0 && first_crossing < 0) first_crossing = k;
		for (std::size_t i = 0; i < p.size(); i++) {
			if (!std::isfinite(p.x[i]) || !std::isfinite(p.y[i]) || !std::isfinite(p.z[i]) ||
			    !std::isfinite(p.vx[i]) || !std::isfinite(p.vy[i]) || !std::isfinite(p.vz[i])) {
				nan_step = k;
				break;
			}
			const Real r = Length(ellipsoid.inverse.Transform(Vec3(p.x[i], p.y[i], p.z[i]), Real(1.0)));
			if (ellipsoid.radius - r > deepest) deepest = ellipsoid.radius - r;
			if (-p.y[i] > lowest) lowest = -p.y[i];
		}
		// bounded energy: without a pull it may not grow
		const Energy now = energy();
		const double e = now.total();
		if (k == kDragEnd - 1)
			bound = e_release = e;			// the mouse lets go here
		else if (k < kDragStart || k >= kDragEnd)
			if (e - bound > worst_excess) worst_excess = e - bound;
		steps = k + 1;
		if (steps >= kSteps && !(slide && !(now.kinetic < kSettled * e0)))
			break;		// 10 s, or settled after them
	}
	const Energy end = energy();
	bool ok = true;
	auto fail = [&](const char* what) { std::printf("FAILED %s: %s\n", name.c_str(), what); failures++; ok = false; };
	if (nan_step >= 0) {
		char what[80];
		std::snprintf(what, sizeof(what), "NaN or infinity at step %d", nan_step);
		fail(what);
	} else {
		if (worst_excess > slack) fail("the energy grew while nothing pulled the cloth");
		// 'stop' can glue the cloth to the ellipsoid (the reason the apps slide),
		// so only the default contact has to settle
		if (slide && !(end.kinetic < kSettled * e0)) fail("the cloth has not settled");
		if (deepest > kMaxPenetration) fail("particles went into the ellipsoid");
		if (lowest > Real(1e-4)) fail("particles went below the ground");
		if (self_collision && crossings > 0) {
			char what[80];
			std::snprintf(what, sizeof(what), "the cloth passed through itself, first at step %d", first_crossing);
			fail(what);
		}
	}
	char settled[40] = "";
	if (steps > kSteps) std::snprintf(settled, sizeof(settled), ", settled at %.1f s", double(steps) / 60);
	std::printf("%-30s %7.1f %8.1f %7.1f %10.5f %9.4f %8.4f %9zu  %s%s\n", name.c_str(), e0, e_release, end.total(), end.kinetic,
	            worst_excess, deepest, crossings, ok ? "ok" : "FAILED", settled);
}

int main() {
	std::printf("%d steps of 1/60 s per run (up to twice as many while a sliding cloth settles); energy = kinetic + gravitational + spring (J); depth into the ellipsoid in its sphere space\n", kSteps);
	std::printf("%-30s %7s %8s %7s %10s %9s %8s %9s\n", "method, contact", "start", "release", "end", "kinetic", "growth", "depth",
	            "crossings");
	const char* names[7] = { "explicit Euler", "midpoint (RK2)", "Runge-Kutta (RK4)", "Verlet", "implicit Euler", "semi-implicit Euler", "IMEX" };
	for (const ContactMode& contact : kContacts) {
		for (int integrator = 0; integrator < 7; integrator++) {
			if ((integrator == 1 || integrator == 2) && !contact.slide)
				continue;
			MassSpringRun run(integrator, contact);
			const std::string name = std::string(names[integrator]) + ", contact " + contact.name;
			Check(name, contact.slide, run.cloth, run.ellipsoid, [&](int k) { run.Step(k); },
			      [&]() { return MeasureEnergy(run, &run.springs); });
		}
		PbdRun run(contact);
		const PbdVelocity pv = { run, run.cloth };
		Check(std::string("PBD, contact ") + contact.name, contact.slide, run.cloth, run.ellipsoid, [&](int k) { run.Step(k); },
		      [&]() { return MeasureEnergy(pv, nullptr); });
		PbdRun self_run(contact, true);
		const PbdVelocity spv = { self_run, self_run.cloth };
		Check(std::string("PBD + self-collision, contact ") + contact.name, contact.slide, self_run.cloth, self_run.ellipsoid,
		      [&](int k) { self_run.Step(k); }, [&]() { return MeasureEnergy(spv, nullptr); }, true);
	}
	for (const ContactMode& contact : kContacts) {
		SbdRun run(contact);
		Check(std::string("SBD, contact ") + contact.name, contact.slide, run.cloth, run.ellipsoid, [&](int k) { run.Step(k); },
		      [&]() { return MeasureEnergy(run, nullptr); });
	}
	for (const ContactMode& contact : kContacts) {
		XpbdRun run(contact);
		Check(std::string("XPBD, contact ") + contact.name, contact.slide, run.cloth, run.ellipsoid, [&](int k) { run.Step(k); },
		      [&]() { return MeasureEnergy(run, &run.springs); });
		XpbdRun self_run(contact, true);
		Check(std::string("XPBD + self-collision, contact ") + contact.name, contact.slide, self_run.cloth, self_run.ellipsoid,
		      [&](int k) { self_run.Step(k); }, [&]() { return MeasureEnergy(self_run, &self_run.springs); }, true);
	}
	for (const ContactMode& contact : kContacts) {
		VbdRun run(contact, false);
		Check(std::string("VBD, contact ") + contact.name, contact.slide, run.cloth, run.ellipsoid, [&](int k) { run.Step(k); },
		      [&]() { return MeasureEnergy(run, &run.springs); });
		VbdRun stvk_run(contact, true);
		Check(std::string("VBD (StVK), contact ") + contact.name, contact.slide, stvk_run.cloth, stvk_run.ellipsoid,
		      [&](int k) { stvk_run.Step(k); }, [&]() {
			      Energy e = MeasureEnergy(stvk_run, &stvk_run.springs);
			      for (const VbdTriangle& t : stvk_run.solver.triangles) {
				      const ParticleData& q = stvk_run.cloth.particles;
				      const Vec3 xs[3] = { Vec3(q.x[std::size_t(t.v[0])], q.y[std::size_t(t.v[0])], q.z[std::size_t(t.v[0])]),
				                           Vec3(q.x[std::size_t(t.v[1])], q.y[std::size_t(t.v[1])], q.z[std::size_t(t.v[1])]),
				                           Vec3(q.x[std::size_t(t.v[2])], q.y[std::size_t(t.v[2])], q.z[std::size_t(t.v[2])]) };
				      e.spring += double(StvkEnergy(t.rest, t.lame, xs));
			      }
			      return e;
		      });
	}
	for (const ContactMode& contact : kContacts) {
		AvbdRun run(contact);
		Check(std::string("AVBD (inextensible), contact ") + contact.name, contact.slide, run.cloth, run.ellipsoid, [&](int k) { run.Step(k); },
		      [&]() { return MeasureEnergy(run, &run.springs); });
	}
	for (const ContactMode& contact : kContacts) {
		PdRun run(contact, false);
		Check(std::string("PD, contact ") + contact.name, contact.slide, run.cloth, run.ellipsoid, [&](int k) { run.Step(k); },
		      [&]() { return MeasureEnergy(run, &run.springs); });
		PdRun strain_run(contact, true);
		Check(std::string("PD (strain), contact ") + contact.name, contact.slide, strain_run.cloth, strain_run.ellipsoid,
		      [&](int k) { strain_run.Step(k); }, [&]() {
			      Energy e = MeasureEnergy(strain_run, &strain_run.springs);
			      const ParticleData& q = strain_run.cloth.particles;
			      Vec3Array x;
			      x.resize(q.size());
			      for (std::size_t i = 0; i < q.size(); i++) x.set(i, q.x[i], q.y[i], q.z[i]);
			      PdSolver only = strain_run.solver;		// the strain constraints' energy alone
			      only.springs.clear();
			      e.spring += double(only.ElasticEnergy(x));
			      return e;
		      });
	}
	for (const ContactMode& contact : kContacts) {
		EsicRun run(contact);
		Check(std::string("ESIC, contact ") + contact.name, contact.slide, run.cloth, run.ellipsoid,
		      [&](int k) { run.Step(k); }, [&]() { return MeasureEnergy(run, &run.solver.springs); });
	}
	for (const ContactMode& contact : kContacts) {
		FemRun run(contact);
		Check(std::string("corotated FEM (cloth), contact ") + contact.name, contact.slide, run.cloth, run.ellipsoid,
		      [&](int k) { run.Step(k); }, [&]() {
			      Energy e = MeasureEnergy(run, &run.bending);
			      e.spring += double(run.fem.ElasticEnergy(run.cloth.particles));
			      return e;
		      });
	}
	{
		JacobiVerletRun run;
		Check("GPU PBD (CPU), contact slide", true, run.cloth, run.ellipsoid, [&](int k) { run.Step(k); },
		      [&]() { return MeasureEnergy(run, nullptr); });
	}
	{
		GridSpringVerletRun run;
		const std::vector<Spring> springs = MakeSprings(run.cloth, run.solver.stiffness);
		Check("GPU Mass Spring Verlet (CPU), contact slide", true, run.cloth, run.ellipsoid, [&](int k) { run.Step(k); },
		      [&]() { return MeasureEnergy(run, &springs); });
	}
	{
		GridImplicitRun run;
		const std::vector<Spring> springs = MakeSprings(run.cloth, run.solver.stiffness);
		Check("GPU Implicit Euler (CPU), contact slide", true, run.cloth, run.ellipsoid, [&](int k) { run.Step(k); },
		      [&]() { return MeasureEnergy(run, &springs); });
	}
	if (failures)
		std::printf("%d check(s) failed\n", failures);
	else
		std::printf("all checks passed\n");
	return failures ? 1 : 0;
}
