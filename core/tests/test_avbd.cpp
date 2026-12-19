// Last modified: 19 December 2026
// test_avbd: augmented vertex block descent (#62), VbdSolver with 'augmented'.
//   * without hard constraints or contacts, and with every spring's ks below
//     k_start, AVBD's steps are VBD's to the last bit
//   * a pendulum on a hard rod keeps its length and never gains energy; a
//     chain of ten hard links holds its length within 2 % with four
//     iterations
//   * springs of 10^7 N/m, 2 iterations a step: VBD's cloth gains energy,
//     AVBD's ramped stiffness never lets it
//   * an inextensible hanging cloth (hard structural and shear springs, 20
//     substeps of 2 iterations) stretches less than 1 %
//   * a 1 kg particle rests on the ground with no penetration (a penalty of
//     10^4 N/m lets it sink a millimetre)
//   * friction: a particle on a slope steeper than mu slides with
//     g (sin - mu cos); on a gentler one it holds still; sliding on the ground
//     at 2 m/s it stops after v^2 / (2 mu g)
//
// Prints each failed check; returns 1 if any failed.
#include "opencloth/vbd.h"
#include "opencloth/mass_spring.h"

#include <cmath>
#include <cstdio>

using namespace opencloth;

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond); failures++; } } while (0)

#ifdef OPENCLOTH_FLOAT
const bool kFloat = true;
#else
const bool kFloat = false;
#endif

static Cloth HangingCloth(int n) {
	GridDesc g;
	g.nx = g.ny = n;
	g.size_u = g.size_v = 4;
	Cloth c = MakeGrid(g);		// horizontal, at y = 5
	for (std::size_t i = 0; i < c.particles.size(); i++) c.particles.set_mass(i, Real(3.2) / Real(c.particles.size()));
	c.Pin(0);
	c.Pin(std::uint32_t(n));
	return c;
}
static Real MaxStretch(const Cloth& c) {
	Real m = 0;
	for (std::size_t e = 0; e < c.num_edges(); e++)
		m = std::fmax(m, (c.particles.distance(c.edges[2 * e], c.edges[2 * e + 1]) - c.edge_rest[e]) / c.edge_rest[e]);
	return m;
}
static void Step(VbdSolver& v, ParticleData& p, Real h) {
	v.Predict(p, h);
	v.Solve(p, MouseDrag(), h);
	v.Finish(p, h);
}

// AVBD with nothing to augment is VBD
static void TestSameAsVbd() {
	Cloth a = HangingCloth(10), b = HangingCloth(10);
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = -Real(0.25);
	VbdSolver va, vb;
	va.AddSprings(MakeSprings(a, k));
	vb.AddSprings(MakeSprings(b, k));
	va.Build(a.particles.size());
	vb.Build(b.particles.size());
	vb.augmented = true;		// k_start 1e4 > every ks: the springs start at their ks
	for (int s = 0; s < 60; s++) {
		Step(va, a.particles, Real(1.0) / 600);
		Step(vb, b.particles, Real(1.0) / 600);
	}
	Real apart = 0;
	for (std::size_t i = 0; i < a.particles.size(); i++)
		apart = std::fmax(apart, std::fabs(a.particles.y[i] - b.particles.y[i]) + std::fabs(a.particles.x[i] - b.particles.x[i]));
	CHECK(apart == 0);
}

// particle 0 fixed, n links of 10 cm along x, let go
static void TestChain() {
	for (int n : { 1, 10 }) {
		ParticleData p;
		p.resize(std::size_t(n) + 1);
		for (int i = 0; i <= n; i++) {
			p.set_position(std::size_t(i), Real(0.1) * Real(i), 0, 0);
			p.set_velocity(std::size_t(i), 0, 0, 0);
			p.set_mass(std::size_t(i), Real(0.01));
		}
		p.inv_mass[0] = 0;
		VbdSolver v;
		v.augmented = true;
		v.iterations = 4;
		for (int i = 0; i < n; i++) {
			VbdSpring s = { i, i + 1, Real(0.1), 0, 0 };
			s.hard = true;
			v.springs.push_back(s);
		}
		v.Build(p.size());
		auto energy = [&]() {
			Real e = 0;
			for (std::size_t i = 1; i < p.size(); i++)
				e += Real(0.5) * p.mass[i] * (p.vx[i] * p.vx[i] + p.vy[i] * p.vy[i]) + p.mass[i] * Real(9.81) * p.y[i];
			return e;
		};
		const Real e0 = energy();
		Real gain = 0, error = 0;
		for (int s = 0; s < 6000; s++) {
			Step(v, p, Real(1.0) / 600);
			gain = std::fmax(gain, energy() - e0);
			for (int i = 0; i < n; i++) error = std::fmax(error, std::fabs(p.distance(std::size_t(i), std::size_t(i) + 1) - Real(0.1)) / Real(0.1));
		}
		std::printf("%d hard link(s), 10 s: length within %g %%, energy gained at most %g J\n", n, double(error) * 100, double(gain));
		CHECK(error < (n == 1 ? Real(1e-4) : Real(0.02)));
		CHECK(gain < (kFloat ? Real(1e-4) : Real(1e-9)));
	}
}

// springs of 10^7 N/m on particles of 7 g, 20 substeps of 2 iterations:
// VBD's cloth gains energy (the steps do not converge), AVBD's ramp keeps it
// from ever gaining any
static void TestStiffSprings() {
	Real gain[2], stretch[2];
	for (int augmented = 0; augmented < 2; augmented++) {
		Cloth c = HangingCloth(20);
		SpringStiffness k;
		k.ks_struct = k.ks_shear = Real(1e7);
		k.kd_struct = k.kd_shear = k.kd_bend = 0;
		VbdSolver v;
		v.augmented = augmented == 1;
		v.iterations = 2;
		v.AddSprings(MakeSprings(c, k));
		v.Build(c.particles.size());
		const ParticleData& p = c.particles;
		auto energy = [&]() {
			Real e = 0;
			for (std::size_t i = 0; i < p.size(); i++)
				e += Real(0.5) * p.mass[i] * (p.vx[i] * p.vx[i] + p.vy[i] * p.vy[i] + p.vz[i] * p.vz[i]) + p.mass[i] * Real(9.81) * p.y[i];
			return e;
		};
		const Real e0 = energy();
		gain[augmented] = 0;
		stretch[augmented] = 0;
		for (int s = 0; s < 6000; s++) {
			Step(v, c.particles, Real(1.0) / 1200);
			if (s % 20 != 19) continue;
			gain[augmented] = std::fmax(gain[augmented], energy() - e0);
			if (s >= 600) stretch[augmented] = std::fmax(stretch[augmented], MaxStretch(c));
		}
	}
	std::printf("springs of 10^7 N/m, 5 s: VBD gains up to %g J and stretches %g %%; AVBD gains %g J, stretches %g %%\n", double(gain[0]),
	            double(stretch[0]) * 100, double(gain[1]), double(stretch[1]) * 100);
	CHECK(gain[0] > Real(10.0));
	CHECK(gain[1] < Real(0.01));
	CHECK(stretch[1] < Real(0.05));
}

// structural and shear springs hard, bending springs of 600 N/m
static void TestInextensibleCloth() {
	Cloth c = HangingCloth(20);
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = -Real(0.25);
	VbdSolver v;
	v.augmented = true;
	v.iterations = 2;
	v.AddSprings(MakeSprings(c, k));
	for (std::size_t e = 0; e < c.num_edges(); e++) v.springs[e].hard = true;
	v.Build(c.particles.size());
	for (int s = 0; s < 6000; s++) Step(v, c.particles, Real(1.0) / 1200);
	const Real stretch = MaxStretch(c);
	std::printf("inextensible cloth, 20 substeps of 2 iterations, 5 s: stretched %g %%\n", double(stretch) * 100);
	CHECK(stretch < Real(0.01));
	CHECK(std::isfinite(c.particles.y[440]));
}

// one particle and a plane through 'point' with normal n, a contact when y is behind it
static void PlaneContact(VbdSolver& v, const Vec3& point, const Vec3& n, Real mu) {
	v.contacts.clear();
	const Vec3 y(v.Inertia().x[0], v.Inertia().y[0], v.Inertia().z[0]);
	const Real d = Dot(n, y - point);
	if (!(d < 0)) return;
	Contact c;
	c.count = 1;
	c.i[0] = 0;
	c.w[0] = 1;
	c.n = n;
	c.target = y - d * n;
	c.friction = mu;
	v.contacts.push_back(c);
}

static void TestRestingContact() {
	Real depth[2];
	for (int augmented = 0; augmented < 2; augmented++) {
		ParticleData p;
		p.resize(1);
		p.set_position(0, 0, Real(0.1), 0);
		p.set_velocity(0, 0, 0, 0);
		p.set_mass(0, 1);
		VbdSolver v;
		v.augmented = augmented == 1;
		v.iterations = 4;
		v.Build(1);
		depth[augmented] = 0;
		for (int s = 0; s < 600; s++) {
			v.Predict(p, Real(1.0) / 600);
			PlaneContact(v, Vec3(0, 0, 0), Vec3(0, 1, 0), 0);
			v.Solve(p, MouseDrag(), Real(1.0) / 600);
			if (s > 300) depth[augmented] = std::fmax(depth[augmented], -v.positions.y[0]);
			v.Finish(p, Real(1.0) / 600);
		}
		if (augmented) {
			std::printf("1 kg resting on the ground: the contact pushes %g N\n", double(v.ContactForce(0)));
			CHECK(std::fabs(v.ContactForce(0) - Real(9.81)) < Real(0.01));
		}
	}
	std::printf("1 kg resting on the ground: %g m deep with a penalty of 10^4 N/m, %g m with AVBD\n", double(depth[0]), double(depth[1]));
	CHECK(depth[0] > Real(5e-4));
	CHECK(depth[1] < (kFloat ? Real(1e-5) : Real(1e-6)));
}

// a particle on a slope of angle theta with friction mu, from rest: how far it
// slides in 1 s
static Real SlideOnSlope(Real theta, Real mu) {
	const Vec3 n(-std::sin(theta), std::cos(theta), 0);
	ParticleData p;
	p.resize(1);
	p.set_position(0, 0, 0, 0);
	p.set_velocity(0, 0, 0, 0);
	p.set_mass(0, Real(0.01));
	VbdSolver v;
	v.augmented = true;
	v.iterations = 4;
	v.Build(1);
	for (int s = 0; s < 600; s++) {
		v.Predict(p, Real(1.0) / 600);
		PlaneContact(v, Vec3(0, 0, 0), n, mu);
		v.Solve(p, MouseDrag(), Real(1.0) / 600);
		v.Finish(p, Real(1.0) / 600);
	}
	return Length(Vec3(p.x[0], p.y[0], p.z[0]));
}

static void TestFriction() {
	const Real theta = Real(0.35), g = Real(9.81);		// 20 degrees: tan 0.365
	const Real held = SlideOnSlope(theta, Real(0.5)), slid = SlideOnSlope(theta, Real(0.2));
	const Real expected = Real(0.5) * g * (std::sin(theta) - Real(0.2) * std::cos(theta));		// s = a t^2 / 2, t = 1 s
	std::printf("20 degree slope, 1 s: mu 0.5 moved %g m; mu 0.2 slid %g m (g (sin - mu cos) / 2 = %g m)\n", double(held), double(slid),
	            double(expected));
	CHECK(held < Real(1e-4));
	CHECK(std::fabs(slid / expected - 1) < Real(0.05));
	// sliding on the ground at 2 m/s with mu 0.5
	ParticleData p;
	p.resize(1);
	p.set_position(0, 0, 0, 0);
	p.set_velocity(0, 2, 0, 0);
	p.set_mass(0, Real(0.01));
	VbdSolver v;
	v.augmented = true;
	v.iterations = 4;
	v.Build(1);
	for (int s = 0; s < 1200; s++) {
		v.Predict(p, Real(1.0) / 600);
		PlaneContact(v, Vec3(0, 0, 0), Vec3(0, 1, 0), Real(0.5));
		v.Solve(p, MouseDrag(), Real(1.0) / 600);
		v.Finish(p, Real(1.0) / 600);
	}
	const Real stop = 4 / (2 * Real(0.5) * g);
	std::printf("2 m/s on the ground, mu 0.5: stopped after %g m (v^2 / (2 mu g) = %g m)\n", double(p.x[0]), double(stop));
	CHECK(std::fabs(p.x[0] / stop - 1) < Real(0.03));
	CHECK(std::fabs(p.vx[0]) < Real(1e-6));
}

int main() {
	TestSameAsVbd();
	TestChain();
	TestStiffSprings();
	TestInextensibleCloth();
	TestRestingContact();
	TestFriction();
	if (failures)
		std::printf("%d check(s) failed\n", failures);
	else
		std::printf("all checks passed\n");
	return failures ? 1 : 0;
}
