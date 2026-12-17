// Last modified: 17 December 2026
// test_xpbd: extended position based dynamics (#31).
//   * a mass on a spring settles at the stretch m g / k, the spring's real
//     stiffness, with 1 iteration or 50, as a spring force would put it
//   * a hanging cloth settles to the shape the springs' forces give: the same
//     as implicit Euler on the same springs, with 20 iterations a step or with
//     20 small steps of 1 iteration ("small steps"), and about the same with
//     100 iterations: its stiffness does not grow with the iterations
//   * one step from a stretched cloth, solved to convergence, is within 10 %
//     of implicit Euler's step on the same springs
//   * a cloth moving rigidly with no gravity keeps its shape and its momentum
//   * damping (beta = kd/ks) takes the energy out of an oscillating spring;
//     without it, it keeps swinging
//   * the mouse's force stays below max_force; triangle bending holds a cloth
//     flat against gravity
//
// Prints each failed check; returns 1 if any failed.
#include "opencloth/xpbd.h"
#include "opencloth/mass_spring.h"

#include <cmath>
#include <cstdio>
#include <functional>

using namespace opencloth;

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond); failures++; } } while (0)

#ifdef OPENCLOTH_FLOAT
const Real kEps = Real(2e-4);
#else
const Real kEps = Real(1e-9);
#endif

static Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }

// particle 0 fixed at the origin, particle 1 of mass m hanging 1 m below it
static ParticleData Pendulum(Real m) {
	ParticleData p;
	p.resize(2);
	p.set_position(0, 0, 0, 0);
	p.set_position(1, 0, -1, 0);
	for (std::size_t i = 0; i < 2; i++) { p.set_velocity(i, 0, 0, 0); p.set_mass(i, m); }
	p.inv_mass[0] = 0;
	return p;
}

static void TestSpringStretch() {
	const Real m = Real(0.1), k = 50;
	for (int iterations : { 1, 50 }) {
		ParticleData p = Pendulum(m);
		std::vector<Spring> springs(1);
		springs[0].a = 0; springs[0].b = 1; springs[0].rest = 1; springs[0].ks = k; springs[0].kd = -Real(0.5);
		XpbdSolver x;
		x.iterations = iterations;
		x.Init(springs);
		const Real h = Real(1.0) / 60;
		for (int s = 0; s < 600; s++) {
			x.Predict(p, h);
			x.Project(p, MouseDrag(), Ground(-100), h);
			x.Finish(p, h);
		}
		const Real stretch = -p.y[1] - 1, expected = m * Real(9.81) / k;
		if (!(std::fabs(stretch / expected - 1) < Real(0.01)))
			std::printf("spring, %d iterations: stretch %g, m g / k %g\n", iterations, double(stretch), double(expected));
		CHECK(std::fabs(stretch / expected - 1) < Real(0.01));
		// the multiplier is the tension: lambda / h^2 = -m g
		CHECK(std::fabs(-x.DistanceLambda(0) / (h * h) / (m * Real(9.81)) - 1) < Real(0.02));
	}
}

// ---------------------------------------------------------------- a hanging cloth

static Cloth HangingCloth() {
	GridDesc g;
	g.nx = g.ny = 10;
	g.size_u = g.size_v = 2;
	g.origin[0] = -1; g.origin[1] = 3; g.origin[2] = 0;
	g.axis_v[0] = 0; g.axis_v[1] = -1; g.axis_v[2] = 0;		// hanging down from y = 3
	Cloth c = MakeGrid(g);
	c.Pin(0);
	c.Pin(10);
	return c;
}
static SpringStiffness Stiffness() {
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = -Real(1.0);
	return k;
}
static Real MaxDistance(const ParticleData& a, const ParticleData& b) {
	Real d = 0;
	for (std::size_t i = 0; i < a.size(); i++) d = std::fmax(d, Length(Pos(a, i) - Pos(b, i)));
	return d;
}

static ParticleData SettleXpbd(int iterations, int substeps) {
	Cloth c = HangingCloth();
	XpbdSolver x;
	x.iterations = iterations;
	x.Init(MakeSprings(c, Stiffness()));
	const Real h = Real(1.0) / 60 / Real(substeps);
	for (int s = 0; s < 600 * substeps; s++) {
		x.Predict(c.particles, h);
		x.Project(c.particles, MouseDrag(), Ground(-100), h);
		x.Finish(c.particles, h);
	}
	return c.particles;
}

static ParticleData SettleImplicit() {
	Cloth c = HangingCloth();
	const std::vector<Spring> springs = MakeSprings(c, Stiffness());
	ImplicitEuler implicit;
	implicit.tolerance = Real(1e-9);
	implicit.max_iterations = 1000;
	ForceParams params;
	Vec3Array f;
	for (int s = 0; s < 1200; s++) {
		ComputeForces(c.particles, springs, params, MouseDrag(), f);
		implicit.Step(c.particles, springs, f, MouseDrag(), Real(1.0) / 120);
	}
	return c.particles;
}

static void TestSettledCloth() {
	const ParticleData implicit = SettleImplicit();
	const ParticleData x20 = SettleXpbd(20, 1), x100 = SettleXpbd(100, 1), small = SettleXpbd(1, 20);
	const Real d20 = MaxDistance(x20, implicit), d100 = MaxDistance(x100, implicit), dsmall = MaxDistance(small, implicit);
	if (!(d20 < Real(0.01) && d100 < Real(0.01) && dsmall < Real(0.01)))
		std::printf("settled cloth from implicit Euler's: 20 iterations %g m, 100 iterations %g m, 20 small steps %g m\n", double(d20),
		            double(d100), double(dsmall));
	CHECK(d20 < Real(0.01));
	CHECK(d100 < Real(0.01));
	CHECK(dsmall < Real(0.01));
	// it did hang down under its weight: the springs stretched
	CHECK(implicit.y[115] < Real(1.0) - Real(0.005));
}

// one step of h from the cloth stretched 10 % sideways, at rest, no damping
static void TestOneStep() {
	const Real h = Real(1.0) / 60;
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = 0;
	auto stretched = [&]() {
		Cloth c = HangingCloth();
		for (std::size_t i = 0; i < c.particles.size(); i++) c.particles.x[i] *= Real(1.1);
		return c;
	};
	Cloth a = stretched(), b = stretched();
	const ParticleData start = a.particles;
	XpbdSolver x;
	x.iterations = 2000;
	x.Init(MakeSprings(a, k));
	x.Predict(a.particles, h);
	x.Project(a.particles, MouseDrag(), Ground(-100), h);
	x.Finish(a.particles, h);
	const std::vector<Spring> springs = MakeSprings(b, k);
	ImplicitEuler implicit;
	implicit.tolerance = Real(1e-10);
	implicit.max_iterations = 2000;
	ForceParams params;
	Vec3Array f;
	ComputeForces(b.particles, springs, params, MouseDrag(), f);
	implicit.Step(b.particles, springs, f, MouseDrag(), h);
	const Real moved = MaxDistance(b.particles, start), apart = MaxDistance(a.particles, b.particles);
	// implicit Euler linearises the springs once; XPBD solves them as they are
	// but moves each particle along the constraints' gradients of the moment
	// (Macklin et al. drop the change of the gradients), so they agree to
	// about 5 %
	if (!(apart < Real(0.1) * moved)) std::printf("one step: moved %g m, XPBD and implicit Euler %g m apart\n", double(moved), double(apart));
	CHECK(moved > Real(0.01));
	CHECK(apart < Real(0.1) * moved);
}

static void TestRigidMotion() {
	Cloth c = HangingCloth();
	ParticleData& p = c.particles;
	for (std::size_t i = 0; i < p.size(); i++) { p.inv_mass[i] = 1 / p.mass[i]; p.set_velocity(i, 1, 2, -3); }
	const ParticleData start = p;
	XpbdSolver x;
	x.iterations = 10;
	x.gravity = Vec3(0, 0, 0);
	x.Init(MakeSprings(c, Stiffness()));
	for (int s = 0; s < 60; s++) {
		x.Predict(p, Real(1.0) / 60);
		x.Project(p, MouseDrag(), Ground(-100), Real(1.0) / 60);
		x.Finish(p, Real(1.0) / 60);
	}
	Real worst = 0, vworst = 0;
	for (std::size_t i = 0; i < p.size(); i++) {
		worst = std::fmax(worst, Length(Pos(p, i) - Pos(start, i) - Vec3(1, 2, -3)));
		vworst = std::fmax(vworst, Length(Vec3(p.vx[i], p.vy[i], p.vz[i]) - Vec3(1, 2, -3)));
	}
	CHECK(worst < kEps && vworst < kEps);
	CHECK(x.MaxStretch(p) < kEps);
}

// the pendulum's spring pulled 10 cm and let go, no gravity: its amplitude
// after 2 s, in steps of 1/6000 s (XPBD is implicit: with longer steps it
// damps the swing by itself, as implicit Euler does)
static Real Amplitude(Real kd) {
	ParticleData p = Pendulum(Real(0.1));
	p.y[1] = -Real(1.1);
	std::vector<Spring> springs(1);
	springs[0].a = 0; springs[0].b = 1; springs[0].rest = 1; springs[0].ks = 50; springs[0].kd = kd;
	XpbdSolver x;
	x.iterations = 1;
	x.gravity = Vec3(0, 0, 0);
	x.Init(springs);
	const Real h = Real(1.0) / 6000;
	Real most = 0;
	for (int s = 0; s < 12000; s++) {
		x.Predict(p, h);
		x.Project(p, MouseDrag(), Ground(-100), h);
		x.Finish(p, h);
		if (s >= 10800) most = std::fmax(most, std::fabs(-p.y[1] - 1));
	}
	return most;
}

static void TestDamping() {
	const Real undamped = Amplitude(0), damped = Amplitude(-Real(0.5));
	if (!(undamped > Real(0.08) && damped < Real(0.01))) std::printf("amplitude after 2 s: %g undamped, %g damped\n", double(undamped), double(damped));
	CHECK(undamped > Real(0.08));		// small steps: XPBD loses little energy of its own
	CHECK(damped < Real(0.01));
}

static void TestMouseAndBending() {
	// the mouse pulls a free particle 1 m away with at most max_force
	ParticleData p = Pendulum(Real(0.1));
	p.inv_mass[0] = 1 / p.mass[0];
	XpbdSolver x;
	x.gravity = Vec3(0, 0, 0);
	x.iterations = 1;
	x.Init(std::vector<Spring>());
	MouseDrag mouse;
	mouse.index = 1;
	mouse.target = Vec3(0, 0, 0);
	mouse.spring.ks = 1e6;
	mouse.spring.max_force = 2;
	const Real h = Real(1.0) / 60;
	x.Predict(p, h);
	x.Project(p, mouse, Ground(-100), h);
	x.Finish(p, h);
	// v = F/m h at most: 2 N on 0.1 kg for 1/60 s
	CHECK(std::fabs(p.vy[1] - 2 / Real(0.1) * h) < Real(1e-4));
	// a weaker mouse is a spring: 1 iteration of a stiff, unlimited one gets there
	mouse.spring.max_force = 1e9;
	p = Pendulum(Real(0.1));
	x.Predict(p, h);
	x.Project(p, mouse, Ground(-100), h);
	CHECK(Length(Vec3(x.predicted.x[1], x.predicted.y[1], x.predicted.z[1])) < Real(0.01));

	// a horizontal cloth clamped along one edge (its first two rows held): with
	// triangle bending it droops less than with the springs alone
	auto droop = [](bool bending) {
		GridDesc g;
		g.nx = g.ny = 10;
		g.size_u = g.size_v = 1;
		Cloth c = MakeGrid(g);
		for (int i = 0; i <= 21; i++) c.Pin(std::size_t(i));
		XpbdSolver s;
		s.iterations = 20;
		SpringStiffness k;
		k.ks_bend = 0;
		s.Init(MakeSprings(c, k));
		if (bending) s.AddTriangleBending(c, Real(5000.0), Real(0.01));
		for (int n = 0; n < 300; n++) {
			s.Predict(c.particles, Real(1.0) / 60);
			s.Project(c.particles, MouseDrag(), Ground(-100), Real(1.0) / 60);
			s.Finish(c.particles, Real(1.0) / 60);
		}
		return Real(5.0) - c.particles.y[120];
	};
	const Real limp = droop(false), stiff = droop(true);
	if (!(stiff < Real(0.5) * limp)) std::printf("droop: %g m with springs only, %g m with triangle bending\n", double(limp), double(stiff));
	CHECK(stiff < Real(0.5) * limp);
}

int main() {
	TestSpringStretch();
	TestSettledCloth();
	TestOneStep();
	TestRigidMotion();
	TestDamping();
	TestMouseAndBending();
	if (failures == 0) std::printf("test_xpbd: all passed\n");
	return failures ? 1 : 0;
}
