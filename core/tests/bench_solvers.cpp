// Last modified: 28 December 2026
// bench_solvers: the solver comparison (#60). Not a test: run it by hand in a
// Release build,
//
//   bench_solvers [--csv directory] [--quick] [--part A-E] [--scene N] [--skip-scene N] [--method name]
//
// It prints five parts of tables (Markdown) and, with --csv, writes them as CSV files
// for tools/plot_solver_comparison.py. Every method is run as its own short
// loop over the core's solvers, as in test_stability and the apps.
//
// A. The apps' defaults. Every CPU cloth method with the settings the apps
//    start with, on their scene (the 4 m cloth of 20 x 20 quads held at two
//    corners falls onto the ellipsoid, 10 s): the time per 1/60 s frame, the
//    largest stretch of a warp or weft edge at the end, and the kinetic
//    energy at the end (has it settled?). The methods do not simulate the
//    same material: each has its own springs, damping, stiffness or
//    constraints, as the apps have them.
//
// B. Same springs, same equation. The methods built on the mass-spring
//    springs (ks 500/500/600 N/m) all given the same undamped springs, no air
//    drag and no strain limiting, so that they all solve one ordinary
//    differential equation. The cloth hangs from two corners with no
//    ellipsoid; after 1 s of its fall the positions are compared with RK4 at
//    a step of 1/24 000 s (the reference: converged to about 1e-9 m). Each
//    method runs at several substeps (and iterations): the error against the
//    time per frame shows what accuracy a time budget buys. Explicit Euler
//    is unstable on undamped springs at any step, and says so.
//
// C. Stretch against time. The methods that hold the cloth (nearly)
//    inextensible, PBD, SBD, AVBD and ESIC, on the hanging cloth for 3 s:
//    the largest stretch of a warp or weft edge over the last second against
//    the time per frame, as their iterations or tolerance change.
//
// D. Resolution. The hanging cloth at 10, 20 and 40 quads per side (the
//    same 4 m and 200 g/m^2, so lighter particles) with the apps' defaults,
//    2 s: the time per frame. The explicit methods take the substeps their
//    springs need to be stable, as the apps' auto substeps do.
//
// E. The contact benchmark scenes (#64, opencloth/contact_scenes.h): every
//    method with self-collision where the apps have it. The time per frame,
//    the cloth's crossings at the end and the most at any frame, the
//    particles the fail-safe put back, the stretch, the deepest any particle
//    went into the ground or the sphere; how far the cloth's
//    corners turned with the spinning sphere (scenes 2 and 5) and how much
//    of the cloth got below the funnel's neck (scene 4). --scene N runs one
//    scene, --skip-scene N leaves one out (scene 5, the three layers, is
//    about 45 minutes of the part's two hours), --method name the methods
//    whose names contain it.
#include "opencloth/cloth.h"
#include "opencloth/colliders.h"
#include "opencloth/ccd.h"
#include "opencloth/collision_pass.h"
#include "opencloth/contact.h"
#include "opencloth/contact_scenes.h"
#include "opencloth/corotated_fem.h"
#include "opencloth/energy.h"
#include "opencloth/fast_projection.h"
#include "opencloth/imex.h"
#include "opencloth/ipc.h"
#include "opencloth/mass_spring.h"
#include "opencloth/pbd.h"
#include "opencloth/pd.h"
#include "opencloth/sbd.h"
#include "opencloth/vbd.h"
#include "opencloth/xpbd.h"

#include <algorithm>
#include <chrono>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <memory>
#include <string>
#include <vector>

using namespace opencloth;

const Real kFrame = Real(1.0) / Real(60.0);

// ---------------------------------------------------------------- the scene

struct Setup {
	int quads = 20;
	bool ellipsoid = true;
	bool fair = false;		// B: undamped springs, no drag, no strain limiting
	int substeps = 0;		// 0: the method's default
	int iterations = 0;		// 0: the method's default
	Real tolerance = 0;		// ESIC's permissible strain (0: its default)
	Real cg_tolerance = 0;		// implicit Euler's conjugate gradients (0: the apps' 0.001)
	int scene = 0;			// E: a contact scene (#64), 1 to 4; 0: the cloth and the ellipsoid
	bool self = false;		// E: self-collision, for the methods that have it in the apps
};

static Cloth MakeCloth(int quads) {
	GridDesc g;		// 4 m, 200 g/m^2, horizontal at y = 5
	g.nx = g.ny = quads;
	Cloth c = MakeGrid(g);
	c.Pin(GridIndex(quads, 0, 0));
	c.Pin(GridIndex(quads, quads, 0));
	return c;
}

static Ellipsoid MakeEllipsoid() {
	const Real c = std::cos(Real(3.14159265) / 4), s = std::sin(Real(3.14159265) / 4);
	Ellipsoid e;
	const Real t[16] = { 1, 0, 0, 0, 0, c, s, 0, 0, -s * Real(0.5), c * Real(0.5), 0, 0, 2, 0, 1 };
	const Real i[16] = { 1, 0, 0, 0, 0, c, -2 * s, 0, 0, s, 2 * c, 0, 0, -2 * c, 4 * s, 1 };
	for (int k = 0; k < 16; k++) { e.transform.m[k] = t[k]; e.inverse.m[k] = i[k]; }
	e.radius = Real(1.05);		// the apps' margin of 0.05
	return e;
}

const Real kFriction = Real(0.2);

// one method on one scene; Frame() advances it by 1/60 s
struct Sim {
	ContactScene scene;		// E
	bool has_scene;
	Real time = 0;
	Cloth cloth;
	Ellipsoid ellipsoid = MakeEllipsoid();
	bool has_ellipsoid;
	Ground ground;
	std::vector<Contact> contacts;
	// E: the apps' collision pass (opencloth/collision_pass.h, their
	// defaults: self-collision and CCD on, as the contact scenes turn them)
	bool self_on;
	CollisionPass pass;
	std::size_t frozen = 0;		// particles the fail-safe put back, summed over the run
	std::size_t zoned = 0;		// particles moved in rigid impact zones, summed over the run
	explicit Sim(const Setup& s)
		: scene(s.scene ? MakeContactScene(s.scene, s.quads) : ContactScene()), has_scene(s.scene > 0),
		  cloth(has_scene ? scene.cloth : MakeCloth(s.quads)), has_ellipsoid(s.ellipsoid && !has_scene), self_on(s.self) {
		if (has_scene) ground = scene.ground;
		pass.Init(cloth, cloth.particles.distance(0, 1));
		pass.self_collision = pass.ccd = self_on;
	}
	const SelfCollision& self() { return pass.self(); }
	// the ground for a position-based solver's own projection: none in a
	// scene, where the collision pass's ground (with friction) acts, as in the apps
	Ground SolverGround() const { return has_scene ? Ground(-Real(1e30)) : ground; }
	const Ellipsoid* obstacle() const { return has_ellipsoid ? &ellipsoid : nullptr; }
	// E: a scene's softer cloth (ContactScene::Soften), as the apps make it
	SpringStiffness Soft(SpringStiffness k) const {
		if (has_scene) scene.Soften(k);
		return k;
	}
	Real Bend(Real k) const { return has_scene ? k * scene.bend_scale : k; }
	virtual ~Sim() {}
	virtual void Frame() = 0;
	ParticleData& p() { return cloth.particles; }
	// a frame of the scene: the held particles where they are now (unless the
	// method moves them within its steps, HoldAt), the step
	bool holds = false;		// position-based: the collision pass in each substep
	Vec3Array frame_start, corrected, delta;
	Vec3Array ahead, scratch;
	void Advance() {
		ParticleData& q = p();
		if (has_scene && !holds) {
			scene.MoveHeld(time, q);
			frame_start.x = q.x; frame_start.y = q.y; frame_start.z = q.z;
			// the velocity-level self-collision's pairs: those that may come
			// within the thickness over the frame (as the app's BeforeStep)
			if (self_on) {
				ahead.resize(q.size());
				const Real fall = Real(0.5 * 9.81) * kFrame * kFrame;
				for (std::size_t i = 0; i < q.size(); i++) {
					ahead.x[i] = q.x[i] + kFrame * q.vx[i];
					ahead.y[i] = q.y[i] + kFrame * q.vy[i] - fall;
					ahead.z[i] = q.z[i] + kFrame * q.vz[i];
				}
				pass.GatherAhead(Points{ q.x.data(), q.y.data(), q.z.data() }, Points{ ahead.x.data(), ahead.y.data(), ahead.z.data() });
				substep_count = 0;
			}
		}
		Frame();
		if (has_scene && !holds) {
			// a force-based method: the collision pass on the frame's motion (the
			// obstacles' friction is the integrator's), the correction into the velocities
			corrected.x = q.x; corrected.y = q.y; corrected.z = q.z;
			// the fail-safe: the self-collision was on the velocities
			pass.self_collision = false;
			Pass(Points{ frame_start.x.data(), frame_start.y.data(), frame_start.z.data() }, corrected, kFrame, false);
			pass.self_collision = self_on;
			delta.resize(q.size());
			for (std::size_t i = 0; i < q.size(); i++) {
				delta.x[i] = corrected.x[i] - q.x[i]; delta.y[i] = corrected.y[i] - q.y[i]; delta.z[i] = corrected.z[i] - q.z[i];
			}
			Correct(delta);
		}
		time += kFrame;
	}
	// the positions moved by delta over a frame: the velocities change by delta / frame
	virtual void Correct(const Vec3Array& d) {
		ParticleData& q = p();
		for (std::size_t i = 0; i < q.size(); i++) {
			q.x[i] += d.x[i]; q.y[i] += d.y[i]; q.z[i] += d.z[i];
			if (q.inv_mass[i] > 0) { q.vx[i] += d.x[i] / kFrame; q.vy[i] += d.y[i] / kFrame; q.vz[i] += d.z[i] / kFrame; }
		}
	}
	void Pass(const Points& start, Vec3Array& x, Real h, bool obstacle_friction) {
		pass.obstacle_friction = obstacle_friction;
		const SelfCollisionStats st = pass.Apply(start, x.x.data(), x.y.data(), x.z.data(), p().inv_mass.data(), h,
		                                         [&](const Points& at, const Points* from, std::vector<Contact>& out) {
			                                         scene.FindContacts(at, from, p().size(), time, out);
		                                         }).ccd;
		frozen += st.frozen;
		zoned += st.zone_particles;
	}

	// the obstacles' contacts at x: the scene's, or the ground's and the
	// ellipsoid's (without the ground if the solver keeps it itself)
	void Obstacles(const Points& x, const Points* start, bool ground_too = true) {
		contacts.clear();
		if (has_scene) scene.FindContacts(x, start, p().size(), time, contacts);
		else FindObstacleContacts(ground_too ? ground : Ground(-Real(1e30)), obstacle(), kFriction, false, x, p().size(), contacts);
	}
	// E: a position-based method's substep, as the app's CollideStep: the
	// held particles where they are at the step's end 'until', then the
	// collision pass from the particles ('from', or where they are) to x: the
	// obstacles (with friction unless the solver has its own), self-collision, CCD
	// E: predictive contacts (#34) for PBD, XPBD and SBD: after predicting x,
	// the obstacles' contacts and the close pairs, kept inside the solver's
	// iterations (CollisionPass::Predict and Constrain), as the app's
	bool predictive = true;
	void PredictContacts(Vec3Array& x, Real until, std::function<void()>& hook) {
		hook = nullptr;
		if (!has_scene || !predictive) return;
		const ParticleData& q = p();
		scene.HoldAt(until, x.x.data(), x.y.data(), x.z.data());
		pass.Predict(Points{ q.x.data(), q.y.data(), q.z.data() }, Points{ x.x.data(), x.y.data(), x.z.data() },
		             [&](const Points& at, const Points* from, std::vector<Contact>& out) { scene.FindContacts(at, from, q.size(), time, out); });
		hook = [this, &x]() { pass.Constrain(x.x.data(), x.y.data(), x.z.data(), p().inv_mass.data()); };
	}
	void SelfCollide(Vec3Array& x, Real until, Real h, const ParticleData* from = nullptr, bool obstacle_friction = true) {
		if (!has_scene) return;
		const ParticleData& q = from ? *from : p();
		scene.HoldAt(until, x.x.data(), x.y.data(), x.z.data());
		Pass(Points{ q.x.data(), q.y.data(), q.z.data() }, x, h, obstacle_friction);
	}

	// the obstacles on the particles themselves, then the velocities slide;
	// the self-collision on the velocities
	void CollideVelocities(Real h) {
		ParticleData& q = p();
		Obstacles(Points{ q.x.data(), q.y.data(), q.z.data() }, nullptr);
		for (const Contact& c : contacts) {
			ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), q.inv_mass.data());
			ApplyContactVelocity(c, q.vx.data(), q.vy.data(), q.vz.data(), q.inv_mass.data());
		}
		SelfVelocities(h);
	}
	// E: a force-based method's held particles, after a substep ending
	// 'until' seconds into the frame: where they are then, as the app's
	// HoldSubstep (not all at once at the frame's start, which tore a
	// twisted ribbon's ends from their neighbours in the explicit methods)
	void HoldSubstep(Real until, Real h, Vec3Array* x_last = nullptr) {
		if (!has_scene || holds) return;
		ParticleData& q = p();
		if (x_last)		// Verlet: where they were, at rest relative to it
			for (std::uint32_t i : scene.held) { x_last->x[i] = q.x[i]; x_last->y[i] = q.y[i]; x_last->z[i] = q.z[i]; }
		scene.HoldAt(time + until, q.x.data(), q.y.data(), q.z.data());
		for (std::size_t k = 0; k < scene.held.size(); k++) {
			const std::uint32_t i = scene.held[k];
			const Vec3 v = (scene.HeldPosition(k, time + until + h) - scene.HeldPosition(k, time + until)) / h;
			q.vx[i] = v.x; q.vy[i] = v.y; q.vz[i] = v.z;
		}
	}
	// E: a force-based method's substep: where the particles start it, then
	// after it the gathered pairs kept apart by impulses on the velocities
	// (CollisionPass::ApplyVelocities)
	// (and every 'regather' substeps the close pairs gathered again, as the
	// app's ClothMethod::SubstepStart)
	Vec3Array sub_start;
	int substep_count = 0, regather = 8;
	void SubstepStart(Real h) {
		if (!has_scene || holds || !self_on) return;
		const ParticleData& q = p();
		sub_start.x = q.x; sub_start.y = q.y; sub_start.z = q.z;
		const int every = std::min(regather, std::max(1, int(std::lround(double(kFrame / h))) / 8));
		if (regather > 0 && ++substep_count % every == 0) {
			const Real span = 2 * Real(every) * h, fall = Real(0.5 * 9.81) * span * span;
			ahead.resize(q.size());
			for (std::size_t i = 0; i < q.size(); i++) {
				ahead.x[i] = q.x[i] + span * q.vx[i];
				ahead.y[i] = q.y[i] + span * q.vy[i] - fall;
				ahead.z[i] = q.z[i] + span * q.vz[i];
			}
			pass.GatherAhead(Points{ q.x.data(), q.y.data(), q.z.data() }, Points{ ahead.x.data(), ahead.y.data(), ahead.z.data() });
		}
	}
	void SelfVelocities(Real h, const Vec3Array* x_last = nullptr) {
		if (!has_scene || holds || !self_on) return;
		ParticleData& q = p();
		const Points from{ sub_start.x.data(), sub_start.y.data(), sub_start.z.data() };
		if (!x_last) {
			pass.ApplyVelocities(q.x.data(), q.y.data(), q.z.data(), q.vx.data(), q.vy.data(), q.vz.data(), q.inv_mass.data(), h, &from);
			return;
		}
		// Verlet: its velocity is (x - x_last) / h; moving x changes it
		scratch.resize(q.size());
		for (std::size_t i = 0; i < q.size(); i++) {
			scratch.x[i] = (q.x[i] - x_last->x[i]) / h; scratch.y[i] = (q.y[i] - x_last->y[i]) / h; scratch.z[i] = (q.z[i] - x_last->z[i]) / h;
		}
		pass.ApplyVelocities(q.x.data(), q.y.data(), q.z.data(), scratch.x.data(), scratch.y.data(), scratch.z.data(), q.inv_mass.data(), h, &from);
	}
	// the obstacles on solved positions x, with Coulomb friction on the slide
	// from the particles' positions (XPBD, PD, ESIC)
	void CollidePositions(Vec3Array& x, Real h, bool ground_too = true) {
		if (has_scene) return;		// the collision pass has the obstacles (SelfCollide)
		ParticleData& q = p();
		const Points start{ q.x.data(), q.y.data(), q.z.data() };
		Obstacles(Points{ x.x.data(), x.y.data(), x.z.data() }, &start, ground_too);
		for (const Contact& c : contacts) {
			ApplyContactPosition(c, x.x.data(), x.y.data(), x.z.data(), q.inv_mass.data());
			ApplyContactPositionFriction(c, start, h, x.x.data(), x.y.data(), x.z.data());
		}
	}
};

// the substeps that keep h 5 % below a stable step (the apps' auto substeps)
static int Required(Real stable) { return std::max(1, int(std::ceil(double(kFrame) / (0.95 * double(stable))))); }

// ---------------------------------------------------------------- the methods

// the mass-spring integrators: 0 explicit Euler, 1 midpoint, 2 RK4,
// 3 semi-implicit Euler, 4 Verlet, 5 implicit Euler, 6 IMEX
struct MassSpring : Sim {
	int integrator, substeps;
	bool fair;
	std::vector<Spring> springs;
	ForceParams forces;
	Vec3Array f, v, x_last;
	ImplicitEuler implicit;
	Imex imex;
	MassSpring(const Setup& s, int integrator_) : Sim(s), integrator(integrator_), fair(s.fair) {
		SpringStiffness k;		// the apps' defaults
		const Real kd = integrator <= 2 ? -Real(1.0) : integrator <= 4 ? -Real(0.25) : -Real(2.0);
		k.kd_struct = k.kd_shear = k.kd_bend = fair ? Real(0.0) : kd;
		springs = MakeSprings(cloth, Soft(k));
		forces.damping = (fair || integrator >= 5) ? Real(0.0) : -Real(1.25);
		const int defaults[7] = { 48, 48, 48, 24, 24, 2, 8 };
		substeps = s.substeps ? s.substeps : defaults[integrator];
		// implicit Euler in the contact scenes: 16 substeps, as the app (its
		// contacts are outside its solve; with 2 the twisted ribbon's folds were
		// left to the CCD and the impact zones, which tore it)
		if (!s.substeps && integrator == 5 && has_scene) substeps = 16;
		// IMEX too, and without its corrector there (as the app: the scenes
		// hold the cloth or let it lie on obstacles); its filter treats folding
		// like stretching, and with eight substeps it held the light cloth stiff
		if (!s.substeps && integrator == 6 && has_scene) substeps = 16;
		if (integrator == 6 && has_scene) imex.correct_rotation = false;
		if (!s.substeps && integrator <= 4) {		// auto substeps (explicit Euler and midpoint: from the bound that holds however the cloth folds)
			const SpringRates r = integrator <= 1 ? SpringRateBound(cloth.particles, springs) : MaxSpringRates(cloth.particles, springs);
			substeps = std::max(substeps, Required(integrator <= 2 ? ExplicitStableStep(r) : SemiImplicitStableStep(r)));
		}
		const ParticleData& q = cloth.particles;
		if (integrator == 6) imex.Init(q, springs, kFrame / Real(substeps));
		if (s.cg_tolerance > 0) {
			implicit.tolerance = s.cg_tolerance;
			implicit.max_iterations = 1000;
		}
		x_last.x = q.x; x_last.y = q.y; x_last.z = q.z;
	}
	// Verlet's velocity over a substep h is (x - x_last) / h: x_last moves by
	// delta (1 - h / frame) for it to change by delta / frame, as the app's
	void Correct(const Vec3Array& d) override {
		if (integrator != 4) return Sim::Correct(d);
		ParticleData& q = p();
		const Real keep = Real(1.0) - Real(1.0) / Real(substeps);
		for (std::size_t i = 0; i < q.size(); i++) {
			q.x[i] += d.x[i]; q.y[i] += d.y[i]; q.z[i] += d.z[i];
			x_last.x[i] += keep * d.x[i]; x_last.y[i] += keep * d.y[i]; x_last.z[i] += keep * d.z[i];
		}
	}
	void Frame() override {
		ParticleData& q = p();
		const MouseDrag mouse;
		const Real h = kFrame / Real(substeps);
		for (std::uint32_t i : scene.held) {		// Verlet: the held particles moved, at rest
			x_last.x[i] = q.x[i]; x_last.y[i] = q.y[i]; x_last.z[i] = q.z[i];
		}
		auto compute = [&]() { ComputeForces(q, springs, forces, mouse, f); };
		for (int s = 0; s < substeps; s++) {
			SubstepStart(h);
			switch (integrator) {
			case 0: compute(); IntegrateExplicitEuler(q, f, h); break;
			case 1: compute(); IntegrateMidpoint(q, f, h, compute); break;
			case 2: compute(); IntegrateRK4(q, f, h, compute); break;
			case 3: compute(); IntegrateSemiImplicitEuler(q, f, h); break;
			case 4:
				VerletVelocities(q, x_last, h, v);
				ComputeForces(q, v, springs, forces, mouse, f);
				IntegrateVerlet(q, x_last, f, h);
				break;
			case 5: compute(); implicit.Step(q, springs, f, mouse, h); break;
			case 6: compute(); imex.Step(q, f, h); break;
			}
			HoldSubstep(Real(s + 1) * h, h, integrator == 4 ? &x_last : nullptr);
			Obstacles(Points{ q.x.data(), q.y.data(), q.z.data() }, nullptr);
			for (const Contact& c : contacts) {
				ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), q.inv_mass.data());
				if (integrator == 4)
					ApplyContactVerlet(c, Points{ q.x.data(), q.y.data(), q.z.data() }, x_last.x.data(), x_last.y.data(), x_last.z.data(),
					                   q.inv_mass.data(), h);
				else
					ApplyContactVelocity(c, q.vx.data(), q.vy.data(), q.vz.data(), q.inv_mass.data());
			}
			if (!fair) {
				if (integrator == 4) LimitStrainPositions(q, springs);
				else LimitStrain(q, springs, h);
			}
			SelfVelocities(h, integrator == 4 ? &x_last : nullptr);
		}
	}
};

struct CorotatedFemSim : Sim {
	CorotatedFem fem;
	int substeps;		// 4, as the app; 16 in the contact scenes (its contacts are outside its solve)
	explicit CorotatedFemSim(const Setup& s) : Sim(s), substeps(s.substeps ? s.substeps : has_scene ? 16 : 4) {
		fem.mass_damping = Real(0.5);
		fem.InitTriangles(cloth, Real(1000.0), Real(0.3), Bend(Real(600.0)), Bend(-Real(2.0)));
	}
	void Frame() override {
		const Real h = kFrame / Real(substeps);
		for (int s = 0; s < substeps; s++) {
			SubstepStart(h);
			fem.Step(p(), Vec3(0, -Real(9.81), 0), MouseDrag(), h);
			HoldSubstep(Real(s + 1) * h, h);
			CollideVelocities(h);
		}
	}
};

// PBD and SBD: one step a frame, as their demos; ten substeps in the contact
// scenes (E), as the apps (one step a frame stretched them 20-55 % and let
// them sink 2 cm into the sphere)
struct PbdSim : Sim {
	PbdSolver solver;
	int substeps;
	explicit PbdSim(const Setup& s) : Sim(s), substeps(s.substeps ? s.substeps : has_scene ? 10 : 1) {
		holds = true;
		if (s.iterations) solver.iterations = s.iterations;
		// the contact scenes: XPBD's springs, as the app (as soft as XPBD's cloth)
		if (has_scene) solver.InitSprings(cloth, MakeSprings(cloth, Soft(SpringStiffness())), kFrame / Real(substeps));
		else solver.Init(cloth, Real(1.0), Bend(Real(0.5)));
		// no velocity damping in the contact scenes, as the app (#38): it slowed
		// the cloth's motion with the spinning sphere, which it slid off
		if (has_scene) solver.velocity_damping = Real(1.0);
	}
	void Frame() override {
		const Real h = kFrame / Real(substeps);
		for (int k = 0; k < substeps; k++) {
			solver.Predict(p(), h);
			PredictContacts(solver.predicted, time + Real(k + 1) * h, solver.after_iteration);
			solver.Project(p(), PbdMouse(), SolverGround());
			CollidePositions(solver.predicted, h, false);
			SelfCollide(solver.predicted, time + Real(k + 1) * h, h);
			solver.Finish(p(), h);
		}
	}
};

struct SbdSim : Sim {
	SbdSolver solver;
	int substeps;
	explicit SbdSim(const Setup& s) : Sim(s), substeps(s.substeps ? s.substeps : has_scene ? 10 : 1) {
		holds = true;
		if (s.iterations) solver.iterations = s.iterations;
		SbdStiffness k;
		k.bend = Bend(k.bend);
		if (has_scene) k.shear_uv *= scene.shear_scale;
		solver.Init(cloth, k);
		if (has_scene) solver.pbd.velocity_damping = Real(1.0);		// as PBD (#38)
	}
	void Frame() override {
		const Real h = kFrame / Real(substeps);
		for (int k = 0; k < substeps; k++) {
			solver.Predict(p(), h);
			PredictContacts(solver.predicted(), time + Real(k + 1) * h, solver.after_iteration);
			solver.Project(p(), PbdMouse(), SolverGround());
			CollidePositions(solver.predicted(), h, false);
			SelfCollide(solver.predicted(), time + Real(k + 1) * h, h);
			solver.Finish(p(), h);
		}
	}
};

struct XpbdSim : Sim {
	XpbdSolver solver;
	int substeps;
	explicit XpbdSim(const Setup& s) : Sim(s), substeps(s.substeps ? s.substeps : 10) {
		holds = true;
		SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = s.fair ? Real(0.0) : -Real(0.25);
		solver.iterations = s.iterations ? s.iterations : 2;
		solver.Init(MakeSprings(cloth, Soft(k)));
	}
	void Frame() override {
		const Real h = kFrame / Real(substeps);
		for (int sub = 0; sub < substeps; sub++) {
			solver.Predict(p(), h);
			PredictContacts(solver.predicted, time + Real(sub + 1) * h, solver.after_iteration);
			solver.Project(p(), MouseDrag(), SolverGround(), h);
			CollidePositions(solver.predicted, h, false);
			SelfCollide(solver.predicted, time + Real(sub + 1) * h, h);
			solver.Finish(p(), h);
		}
	}
};

// VBD on the springs or StVK triangles; with 'augmented', AVBD with the
// structural and shear springs hard
struct VbdSim : Sim {
	VbdSolver solver;
	int substeps;
	VbdSim(const Setup& s, bool stvk, bool augmented) : Sim(s), substeps(s.substeps ? s.substeps : augmented ? 20 : 10) {
		holds = true;
		SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = s.fair ? Real(0.0) : -Real(0.25);
		solver.augmented = augmented;
		k = Soft(k);
		if (stvk) {
			solver.AddTriangles(cloth, MembraneLameFromYoung(1000, Real(0.3)), Real(0.0005));
			k.ks_struct = k.ks_shear = 0;
			std::vector<Spring> bend;
			for (const Spring& sp : MakeSprings(cloth, k))
				if (sp.ks > 0) bend.push_back(sp);
			solver.AddSprings(bend);
		} else {
			solver.AddSprings(MakeSprings(cloth, k));
			if (augmented)
				for (std::size_t e = 0; e < cloth.num_edges(); e++) solver.springs[e].hard = true;
		}
		solver.Build(cloth.particles.size());
		solver.iterations = s.iterations ? s.iterations : 2;
	}
	void Frame() override {
		ParticleData& q = p();
		const Real h = kFrame / Real(substeps);
		for (int sub = 0; sub < substeps; sub++) {
			solver.Predict(q, h);
			const Vec3Array& y = solver.Inertia();
			const Points start{ q.x.data(), q.y.data(), q.z.data() };
			Obstacles(Points{ y.x.data(), y.y.data(), y.z.data() }, &start);
			solver.contacts = contacts;
			solver.Solve(q, MouseDrag(), h);
			Vec3Array& x = solver.positions;
			if (!has_scene) {
				Obstacles(Points{ x.x.data(), x.y.data(), x.z.data() }, &start);
				for (const Contact& c : contacts)
					ApplyContactPosition(c, x.x.data(), x.y.data(), x.z.data(), q.inv_mass.data());
			}
			SelfCollide(x, time + Real(sub + 1) * h, h, nullptr, false);		// the solve had the friction
			solver.Finish(q, h);
		}
	}
};

struct PdSim : Sim {
	PdSolver solver;
	int substeps;
	PdSim(const Setup& s, bool strain) : Sim(s), substeps(s.substeps ? s.substeps : 10) {
		holds = true;
		SpringStiffness k;
		if (strain) {
			solver.AddTriangles(cloth, MembraneLameFromYoung(1000, Real(0.3)).mu);
			k.ks_struct = k.ks_shear = 0;
		}
		solver.AddSprings(MakeSprings(cloth, Soft(k)));
		solver.iterations = s.iterations ? s.iterations : 2;
	}
	void Frame() override {
		const Real h = kFrame / Real(substeps);
		for (int sub = 0; sub < substeps; sub++) {
			solver.Predict(p(), h);
			solver.Solve(p(), h);
			CollidePositions(solver.positions, h);
			SelfCollide(solver.positions, time + Real(sub + 1) * h, h);
			solver.Finish(p(), h);
		}
	}
};

struct EsicSim : Sim {
	FastProjectionSolver solver;
	int substeps;
	explicit EsicSim(const Setup& s) : Sim(s), substeps(s.substeps ? s.substeps : 10) {
		holds = true;
		solver.AddCloth(cloth, Soft(SpringStiffness()));
		if (s.tolerance > 0) solver.tolerance = s.tolerance;
	}
	void Frame() override {
		const Real h = kFrame / Real(substeps);
		Real until = time;		// the end of each part the solver takes (it halves steps that do not converge)
		for (int sub = 0; sub < substeps; sub++)
			solver.Step(p(), h, nullptr, MouseDrag(), [&](const ParticleData& q0, Vec3Array& x, Real hh) {
				CollidePositions(x, hh);
				until += hh;
				SelfCollide(x, until, hh, &q0);
			});
	}
};

// ---------------------------------------------------------------- the methods by name

// IPC (#66): its contacts are its own barrier's (the collision pass is not
// run), 2 substeps, the springs' stiffness and the obstacles as the app's
struct IpcSim : Sim {
	IpcSolver solver;
	int substeps;
	explicit IpcSim(const Setup& s) : Sim(s), substeps(s.substeps ? s.substeps : 2) {
		holds = true;
		SpringStiffness k;
		if (has_scene) {
			solver.ground = scene.ground.height;
			solver.ground_friction = scene.ground.friction;
			if (scene.sphere) {
				IpcSphere sp;
				sp.centre = scene.centre;
				sp.radius = scene.radius + scene.offset;
				sp.friction = scene.friction;
				solver.spheres.push_back(sp);
			}
			if (!scene.funnel.triangles.empty()) solver.SetMesh(&scene.funnel, scene.friction);
		} else {
			solver.ground = ground.height;
			solver.ground_friction = kFriction;
			if (has_ellipsoid) {
				IpcEllipsoid e;
				e.inverse = ellipsoid.inverse;
				e.radius = ellipsoid.radius;
				e.friction = kFriction;
				solver.ellipsoids.push_back(e);
			}
		}
		solver.Init(cloth, MakeSprings(cloth, Soft(k)));
	}
	void Frame() override {
		const Real h = kFrame / Real(substeps);
		ParticleData& q = p();
		for (int sub = 0; sub < substeps; sub++) {
			const Real until = time + Real(sub + 1) * h;
			if (!solver.spheres.empty()) solver.spheres[0].omega = Vec3(0, scene.SphereSpin(until - h / 2), 0);
			if (has_scene) scene.HoldAt(until, q.x.data(), q.y.data(), q.z.data());
			solver.Step(q, h);
		}
	}
};

struct MethodInfo {
	const char* name;
	std::function<std::unique_ptr<Sim>(const Setup&)> make;
};

static std::vector<MethodInfo> Methods() {
	std::vector<MethodInfo> m;
	const char* ms_names[7] = { "explicit Euler", "midpoint (RK2)", "Runge-Kutta (RK4)", "semi-implicit Euler", "Verlet", "implicit Euler", "IMEX" };
	for (int i = 0; i < 7; i++)
		m.push_back({ ms_names[i], [i](const Setup& s) { return std::unique_ptr<Sim>(new MassSpring(s, i)); } });
	m.push_back({ "corotated FEM", [](const Setup& s) { return std::unique_ptr<Sim>(new CorotatedFemSim(s)); } });
	m.push_back({ "PBD", [](const Setup& s) { return std::unique_ptr<Sim>(new PbdSim(s)); } });
	m.push_back({ "XPBD", [](const Setup& s) { return std::unique_ptr<Sim>(new XpbdSim(s)); } });
	m.push_back({ "SBD", [](const Setup& s) { return std::unique_ptr<Sim>(new SbdSim(s)); } });
	m.push_back({ "VBD", [](const Setup& s) { return std::unique_ptr<Sim>(new VbdSim(s, false, false)); } });
	m.push_back({ "VBD (StVK)", [](const Setup& s) { return std::unique_ptr<Sim>(new VbdSim(s, true, false)); } });
	m.push_back({ "AVBD", [](const Setup& s) { return std::unique_ptr<Sim>(new VbdSim(s, false, true)); } });
	m.push_back({ "PD", [](const Setup& s) { return std::unique_ptr<Sim>(new PdSim(s, false)); } });
	m.push_back({ "PD (strain)", [](const Setup& s) { return std::unique_ptr<Sim>(new PdSim(s, true)); } });
	m.push_back({ "ESIC", [](const Setup& s) { return std::unique_ptr<Sim>(new EsicSim(s)); } });
	m.push_back({ "IPC", [](const Setup& s) { return std::unique_ptr<Sim>(new IpcSim(s)); } });
	return m;
}

static const MethodInfo& Find(const std::vector<MethodInfo>& all, const char* name) {
	for (const MethodInfo& m : all)
		if (!std::strcmp(m.name, name)) return m;
	std::printf("no method %s\n", name);
	return all[0];
}

// ---------------------------------------------------------------- measurements

// the largest stretch of a warp or weft (structural) edge, (len - rest) / rest
static double Stretch(const Cloth& c) {
	double most = 0;
	for (std::size_t e = 0; e < c.num_edges(); e++)
		if (c.edge_kind[e] == EdgeKind::Structural)
			most = std::max(most, double((c.particles.distance(c.edges[2 * e], c.edges[2 * e + 1]) - c.edge_rest[e]) / c.edge_rest[e]));
	return most;
}

static double Kinetic(const ParticleData& p) {
	double e = 0;
	for (std::size_t i = 0; i < p.size(); i++)
		e += 0.5 * double(p.mass[i]) * double(p.vx[i] * p.vx[i] + p.vy[i] * p.vy[i] + p.vz[i] * p.vz[i]);
	return e;
}

static bool Finite(const ParticleData& p) {
	for (std::size_t i = 0; i < p.size(); i++)
		if (!std::isfinite(p.x[i]) || !std::isfinite(p.y[i]) || !std::isfinite(p.z[i])) return false;
	return true;
}

// the RMS distance between the particles of two cloths (m)
static double Rms(const ParticleData& a, const ParticleData& b) {
	double sum = 0;
	for (std::size_t i = 0; i < a.size(); i++) {
		const double dx = double(a.x[i] - b.x[i]), dy = double(a.y[i] - b.y[i]), dz = double(a.z[i] - b.z[i]);
		sum += dx * dx + dy * dy + dz * dz;
	}
	return std::sqrt(sum / double(a.size()));
}

struct Run {
	double ms = 0;			// per frame
	bool finite = true;
};

// 'frames' frames of sim; each frame's time, and 'each' after it
static Run Simulate(Sim& sim, int frames, const std::function<void(int)>& each = nullptr) {
	Run r;
	double total = 0;
	for (int k = 0; k < frames; k++) {
		const auto t0 = std::chrono::steady_clock::now();
		sim.Advance();
		total += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
		if (!Finite(sim.p())) { r.finite = false; break; }
		if (each) each(k);
	}
	r.ms = total / frames;
	return r;
}

// a CSV file in the directory given with --csv, or none
struct Csv {
	FILE* f = nullptr;
	Csv(const char* dir, const char* name, const char* header) {
		if (!dir) return;
		const std::string path = std::string(dir) + "/" + name;
		f = std::fopen(path.c_str(), "w");
		if (f) std::fprintf(f, "%s\n", header);
	}
	~Csv() { if (f) std::fclose(f); }
};

// ---------------------------------------------------------------- A, B, C, D

static void Defaults(const std::vector<MethodInfo>& all, const char* dir, int frames) {
	std::printf("\n## A. The apps' defaults: the cloth onto the ellipsoid, %.0f s\n\n", double(frames) / 60);
	std::printf("| Method | ms per frame | largest warp/weft stretch at the end | kinetic energy at the end (J) |\n|---|---|---|---|\n");
	Csv csv(dir, "a_defaults.csv", "method,ms,stretch,kinetic");
	for (const MethodInfo& m : all) {
		std::unique_ptr<Sim> sim = m.make(Setup());
		const Run r = Simulate(*sim, frames);
		const double stretch = Stretch(sim->cloth), ke = Kinetic(sim->p());
		std::printf("| %s | %.2f | %.2f %% | %.3f |\n", m.name, r.ms, stretch * 100, ke);
		if (csv.f) std::fprintf(csv.f, "%s,%.4f,%.6f,%.5f\n", m.name, r.ms, stretch, ke);
		std::fflush(stdout);
	}
}

static void SameSprings(const std::vector<MethodInfo>& all, const char* dir, bool quick) {
	const int frames = 60;		// 1 s
	Setup s;
	s.ellipsoid = false;
	s.fair = true;
	// the reference: RK4 at 400 substeps
	Setup ref_setup = s;
	ref_setup.substeps = 400;
	std::unique_ptr<Sim> ref = Find(all, "Runge-Kutta (RK4)").make(ref_setup);
	Simulate(*ref, frames);
	{
		Setup check = s;
		check.substeps = 200;
		std::unique_ptr<Sim> half = Find(all, "Runge-Kutta (RK4)").make(check);
		Simulate(*half, frames);
		std::printf("\n## B. Same springs, same equation: the hanging cloth after 1 s against RK4 at 400 substeps\n\n");
		std::printf("(RK4 at 200 substeps is %.1e m from it.) Undamped springs ks 500/500/600 N/m, no air drag, no strain limiting.\n\n",
		            Rms(half->p(), ref->p()));
	}
	std::printf("| Method | substeps x iterations | ms per frame | RMS error (m) |\n|---|---|---|---|\n");
	Csv csv(dir, "b_same_springs.csv", "method,substeps,iterations,ms,error");
	struct Sweep { const char* name; std::vector<int> substeps; int iterations; Real cg = 0; const char* label = nullptr; };
	std::vector<Sweep> sweeps = {
		{ "explicit Euler", { 400, 1600, 6400 }, 0 },
		{ "midpoint (RK2)", { 25, 50, 100, 200 }, 0 },
		{ "Runge-Kutta (RK4)", { 10, 20, 40, 80 }, 0 },
		{ "semi-implicit Euler", { 10, 20, 40, 80, 160 }, 0 },
		{ "Verlet", { 10, 20, 40, 80, 160 }, 0 },
		{ "implicit Euler", { 1, 2, 4, 8, 16, 32 }, 0 },
		// the apps' CG tolerance (0.001) leaves an error that more substeps do not remove
		{ "implicit Euler", { 1, 2, 4, 8, 16, 32 }, 0, Real(1e-8), "implicit Euler (CG to 1e-8)" },
		{ "IMEX", { 2, 4, 8, 16, 32 }, 0 },
		{ "XPBD", { 5, 10, 20, 40, 80 }, 2 },
		{ "VBD", { 5, 10, 20, 40, 80 }, 2 },
		{ "PD", { 5, 10, 20, 40, 80 }, 2 },
	};
	if (quick)
		for (Sweep& w : sweeps) w.substeps.resize(std::min<std::size_t>(w.substeps.size(), 2));
	for (const Sweep& w : sweeps)
		for (int n : w.substeps) {
			Setup t = s;
			t.substeps = n;
			t.iterations = w.iterations;
			t.cg_tolerance = w.cg;
			std::unique_ptr<Sim> sim = Find(all, w.name).make(t);
			const char* label = w.label ? w.label : w.name;
			const Run r = Simulate(*sim, frames);
			// over a metre after 1 s is a blow-up that has not reached infinity yet
			const double error = r.finite ? Rms(sim->p(), ref->p()) : -1;
			const bool stable = r.finite && error < 1;
			char it[32];
			if (w.iterations) std::snprintf(it, sizeof(it), "%d x %d", n, w.iterations);
			else std::snprintf(it, sizeof(it), "%d", n);
			if (stable) std::printf("| %s | %s | %.2f | %.2e |\n", label, it, r.ms, error);
			else std::printf("| %s | %s | %.2f | blew up |\n", label, it, r.ms);
			if (csv.f) std::fprintf(csv.f, "%s,%d,%d,%.4f,%.6e\n", label, n, w.iterations, r.ms, stable ? error : -1.0);
			std::fflush(stdout);
		}
}

static void StretchAgainstTime(const std::vector<MethodInfo>& all, const char* dir, bool quick) {
	const int frames = 180;		// 3 s
	std::printf("\n## C. Stretch against time: the hanging cloth, the largest warp/weft stretch over the third second\n\n");
	std::printf("| Method | setting | ms per frame | largest stretch |\n|---|---|---|---|\n");
	Csv csv(dir, "c_stretch.csv", "method,setting,ms,stretch");
	struct Point { const char* name; Setup s; std::string label; };
	std::vector<Point> points;
	Setup base;
	base.ellipsoid = false;
	for (int it : { 5, 10, 20, 50, 100 }) {
		Setup s = base;
		s.iterations = it;
		points.push_back({ "PBD", s, std::to_string(it) + " iterations" });
		points.push_back({ "SBD", s, std::to_string(it) + " iterations" });
	}
	for (int sub : { 10, 20, 40 }) {
		Setup s = base;
		s.substeps = sub;
		points.push_back({ "AVBD", s, std::to_string(sub) + " x 2" });
	}
	for (Real tol : { Real(0.1), Real(0.01), Real(0.001), Real(0.0001) }) {
		Setup s = base;
		s.tolerance = tol;
		char label[32];
		std::snprintf(label, sizeof(label), "tolerance %g %%", double(tol) * 100);
		points.push_back({ "ESIC", s, label });
	}
	for (int sub : { 10, 40 }) {		// XPBD's springs, for scale: they stretch as much as they are soft
		Setup s = base;
		s.substeps = sub;
		points.push_back({ "XPBD", s, std::to_string(sub) + " x 2" });
	}
	if (quick) points.resize(4);
	for (const Point& pt : points) {
		std::unique_ptr<Sim> sim = Find(all, pt.name).make(pt.s);
		double most = 0;
		const Run r = Simulate(*sim, frames, [&](int k) { if (k >= frames - 60) most = std::max(most, Stretch(sim->cloth)); });
		std::printf("| %s | %s | %.2f | %.3f %% |\n", pt.name, pt.label.c_str(), r.ms, most * 100);
		if (csv.f) std::fprintf(csv.f, "%s,%s,%.4f,%.6f\n", pt.name, pt.label.c_str(), r.ms, most);
		std::fflush(stdout);
	}
}

static void Resolution(const std::vector<MethodInfo>& all, const char* dir, bool quick) {
	const int frames = 120;		// 2 s
	const std::vector<int> sizes = quick ? std::vector<int>{ 10, 20 } : std::vector<int>{ 10, 20, 40 };
	std::printf("\n## D. Resolution: the hanging cloth, ms per frame with the apps' defaults\n\n| Method |");
	for (int q : sizes) std::printf(" %d x %d |", q, q);
	std::printf("\n|---|");
	for (std::size_t i = 0; i < sizes.size(); i++) std::printf("---|");
	std::printf("\n");
	Csv csv(dir, "d_resolution.csv", "method,quads,ms");
	for (const MethodInfo& m : all) {
		std::printf("| %s |", m.name);
		for (int q : sizes) {
			Setup s;
			s.quads = q;
			s.ellipsoid = false;
			std::unique_ptr<Sim> sim = m.make(s);
			const Run r = Simulate(*sim, frames);
			if (r.finite) std::printf(" %.2f |", r.ms);
			else std::printf(" blew up |");
			if (csv.f) std::fprintf(csv.f, "%s,%d,%.4f\n", m.name, q, r.finite ? r.ms : -1.0);
			std::fflush(stdout);
		}
		std::printf("\n");
	}
}

// E. the contact benchmark scenes (#64)
static void ContactScenes(const std::vector<MethodInfo>& all, const char* dir, bool quick, const char* only, int only_scene, const std::vector<int>& skip) {
	std::printf("\n## E. The contact benchmark scenes (opencloth/contact_scenes.h)\n\n");
	std::printf("Every method with the apps' collision pass (opencloth/collision_pass.h) on, as the contact scenes turn it: "
	            "self-collision (thickness 1 cm, at most a fifth of the spacing; friction 0.3 between layers) and CCD (2 passes, rigid impact zones and the fail-safe). "
	            "The position-based methods push close pairs apart in each substep; the force-based ones stop their approach with impulses "
	            "on the velocities in each substep (Bridson et al. 2002) and run the CCD once a frame. IPC has no collision pass: its barrier and line search keep the cloth apart. Crossings: the edge-triangle pairs of the cloth that cross (CountIntersections), at the "
	            "end and the most at any frame; in zones: particles moved in rigid impact zones (#36), and frozen: particles the "
	            "last fail-safe put back, each summed over the run's substeps.\n");
	Csv csv(dir, "e_contact.csv", "scene,method,self,ms,crossings_end,crossings_most,zoned,frozen,stretch,deepest,extra");
	const double pi = 3.14159265358979;
	for (int k = 1; k <= kNumContactScenes; k++) {
		if (only_scene && k != only_scene) continue;
		if (std::find(skip.begin(), skip.end(), k) != skip.end()) continue;
		const ContactScene probe = MakeContactScene(k);
		const int frames = int(std::lround(double(probe.duration) * 60)) / (quick ? 4 : 1);
		const double seconds = double(frames) / 60;
		std::printf("\n### %d. %s, %.0f s\n\n", k, ContactSceneName(k), seconds);
		// scenes 2 and 5: how far the cloth's corners (every layer's) turned
		// about the sphere's axis (degrees, the way the sphere turns); scene 4:
		// how much of the cloth is below the funnel's neck
		const bool spinning = probe.spin > 0;
		const char* extra = spinning ? " corners turned |" : k == 4 ? " below the neck |" : "";
		if (spinning) std::printf("The sphere turns %.0f degrees.\n\n", double(probe.SphereAngle(Real(seconds))) * 180 / pi);
		std::printf("| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |%s\n", extra);
		std::printf("|---|---|---|---|---|---|---|---|%s\n", *extra ? "---|" : "");
		for (const MethodInfo& m : all) {
			if (only && !std::strstr(m.name, only)) continue;
			Setup s;
			s.scene = k;
			s.self = true;		// self-collision and CCD, for every method
			std::unique_ptr<Sim> sim = m.make(s);
			const CollisionMesh& mesh = sim->self().mesh();
			auto crossings = [&]() { const ParticleData& q = sim->p(); return CountIntersections(mesh, Points{ q.x.data(), q.y.data(), q.z.data() }); };
			const int nq = s.quads;
			const std::uint32_t layer = std::uint32_t((nq + 1) * (nq + 1));
			std::vector<std::uint32_t> corners;
			for (int l = 0; l < probe.layers; l++)
				for (std::uint32_t c : { GridIndex(nq, 0, 0), GridIndex(nq, nq, 0), GridIndex(nq, 0, nq), GridIndex(nq, nq, nq) })
					corners.push_back(std::uint32_t(l) * layer + c);
			const int nc = int(corners.size());
			auto azimuth = [&](int c) { const ParticleData& q = sim->p(); return std::atan2(-double(q.z[corners[c]]), double(q.x[corners[c]])); };
			std::vector<double> last(corners.size());
			double turned = 0;
			for (int c = 0; c < nc; c++) last[c] = azimuth(c);
			std::size_t most = 0;
			double deepest = 0;		// the furthest a particle went into the ground or the sphere (m)
			const Run r = Simulate(*sim, frames, [&](int) {
				most = std::max(most, crossings());
				const ParticleData& q = sim->p();
				for (std::size_t i = 0; i < q.size(); i++) {
					deepest = std::max(deepest, -double(q.y[i]));
					if (probe.sphere)
						deepest = std::max(deepest, double(probe.radius) - double(Length(Vec3(q.x[i], q.y[i], q.z[i]) - probe.centre)));
				}
				if (!spinning) return;
				for (int c = 0; c < nc; c++) {		// followed frame by frame, so whole turns count
					const double now = azimuth(c);
					double d = now - last[c];
					if (d > pi) d -= 2 * pi;
					if (d < -pi) d += 2 * pi;
					turned += d / nc * 180 / pi;
					last[c] = now;
				}
			});
			if (!r.finite) {
				std::printf("| %s | %.2f | blew up | | | | | |%s\n", m.name, r.ms, *extra ? " |" : "");
				if (csv.f) std::fprintf(csv.f, "%d,%s,%d,%.4f,-1,-1,-1,-1,-1,-1\n", k, m.name, int(s.self), r.ms);
				continue;
			}
			const ParticleData& q = sim->p();
			std::size_t below = 0;
			for (std::size_t i = 0; i < q.size(); i++) below += q.y[i] < probe.neck ? 1 : 0;
			const double value = spinning ? turned : double(below) / double(q.size());
			const std::size_t end = crossings();
			const double stretch = Stretch(sim->cloth);
			std::printf("| %s | %.2f | %zu | %zu | %zu | %zu | %.1f %% | %.1f cm |", m.name, r.ms, end, most, sim->zoned, sim->frozen, stretch * 100, deepest * 100);
			if (spinning) std::printf(" %.0f |", value);
			if (k == 4) std::printf(" %.0f %% |", value * 100);
			std::printf("\n");
			if (csv.f) std::fprintf(csv.f, "%d,%s,%d,%.4f,%zu,%zu,%zu,%zu,%.6f,%.5f,%.4f\n", k, m.name, int(s.self), r.ms, end, most, sim->zoned, sim->frozen, stretch, deepest, value);
			std::fflush(stdout);
		}
	}
}

int main(int argc, char** argv) {
	const char* dir = nullptr;
	bool quick = false;
	const char* part = nullptr;		// only this part (A to E)
	const char* only = nullptr;		// E: only the methods whose names contain this
	int only_scene = 0;				// E: only this scene
	std::vector<int> skip;			// E: scenes left out
	for (int i = 1; i < argc; i++) {
		if (!std::strcmp(argv[i], "--csv") && i + 1 < argc) dir = argv[++i];
		else if (!std::strcmp(argv[i], "--quick")) quick = true;
		else if (!std::strcmp(argv[i], "--part") && i + 1 < argc) part = argv[++i];
		else if (!std::strcmp(argv[i], "--method") && i + 1 < argc) only = argv[++i];
		else if (!std::strcmp(argv[i], "--scene") && i + 1 < argc) only_scene = std::atoi(argv[++i]);
		else if (!std::strcmp(argv[i], "--skip-scene") && i + 1 < argc) skip.push_back(std::atoi(argv[++i]));
		else {
			std::printf("usage: %s [--csv directory] [--quick] [--part A|B|C|D|E] [--method name] [--scene 1-5] [--skip-scene 1-5]\n", argv[0]);
			return 1;
		}
	}
	const std::vector<MethodInfo> all = Methods();
	auto run = [&](char p) { return !part || std::toupper((unsigned char)part[0]) == p; };
	std::printf("# OpenCloth solver comparison (bench_solvers%s)\n", quick ? ", quick" : "");
	if (run('A')) Defaults(all, dir, quick ? 120 : 600);
	if (run('B')) SameSprings(all, dir, quick);
	if (run('C')) StretchAgainstTime(all, dir, quick);
	if (run('D')) Resolution(all, dir, quick);
	if (run('E')) ContactScenes(all, dir, quick, only, only_scene, skip);
	return 0;
}
