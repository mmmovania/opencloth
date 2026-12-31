// Last modified: 31 December 2026
// test_fast_projection: inextensible cloth by fast projection (Goldenthal et
// al. 2007, opencloth/fast_projection.h).
//   * a pendulum: the projection lands on the closest point of the circle
//     (fast projection is exact for one constraint), the rod keeps its
//     length, and the pendulum never gains energy
//   * the iterations converge quadratically (Newton's method on C = 0)
//   * a chain hanging at rest: each link's constraint force is the weight it
//     holds
//   * a hanging cloth keeps every warp and weft edge within the permissible
//     strain at every step, for 10 %, 1 %, 0.1 % and 0.01 %; a smaller
//     tolerance costs few more iterations, and the cloth sags less
//   * a cloth flying with no gravity keeps its momentum to rounding
//   * a taut row pushed sideways (near the paper's case Q3, where the
//     constraint directions are dependent) stays finite and goes back to
//     its line, in half steps where a step does not converge
//   * the contacts run once per (half) step, after the projection: a cloth
//     dropped onto the ground comes to rest on it
//   * GPU ESIC's CPU twin (#99, opencloth::GridImplicitEuler with 'esic': a
//     fixed number of projections, each by matrix-free conjugate gradients):
//     the 0.1 scene's cloth (its two held corners a taut row, the paper's case
//     Q3) and the cloth held by one corner within 1 % for 2 s (about 0.55 %
//     while swinging fastest); its first step within 2 mm of
//     FastProjectionSolver's (1 um: their soft springs' solves differ, GPU
//     Implicit Euler's conjugate gradients and ImplicitEuler's)
//
// Prints each failed check; returns 1 if any failed.
#include "opencloth/fast_projection.h"
#include "opencloth/grid_implicit_euler.h"
#include "opencloth/mass_spring.h"

#include <algorithm>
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

static Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
static Vec3 Vel(const ParticleData& p, std::size_t i) { return Vec3(p.vx[i], p.vy[i], p.vz[i]); }
static Vec3 Pos(const Vec3Array& a, std::size_t i) { return Vec3(a.x[i], a.y[i], a.z[i]); }

static ParticleData Particles(std::size_t n, Real mass) {
	ParticleData p;
	p.resize(n);
	for (std::size_t i = 0; i < n; i++) p.set_mass(i, mass);
	return p;
}

static double Energy(const ParticleData& p, const std::vector<Spring>& springs, Real g = Real(9.81)) {
	double e = 0;
	for (std::size_t i = 0; i < p.size(); i++) {
		if (!(p.inv_mass[i] > 0)) continue;
		const Vec3 v = Vel(p, i);
		e += 0.5 * double(p.mass[i]) * double(Dot(v, v)) + double(p.mass[i]) * double(g) * double(p.y[i]);
	}
	for (const Spring& s : springs) {
		const double c = double(p.distance(std::size_t(s.a), std::size_t(s.b)) - s.rest);
		e += 0.5 * double(s.ks) * c * c;
	}
	return e;
}

// a 2 m cloth of 10 x 10 quads hanging from its two top corners 1.6 m
// apart: its columns stand on an arc in the xz plane, 0.2 m apart (so every
// warp and weft edge starts at its rest length), with the arc's ends 1.6 m
// apart. With the corners as far apart as the cloth is wide, the top row
// would be taut: see TautRow().
static Cloth HangingCloth() {
	GridDesc g;
	g.nx = g.ny = 10;
	g.size_u = g.size_v = 2;
	g.origin[0] = -1; g.origin[1] = 3; g.origin[2] = 0;
	g.axis_v[0] = 0; g.axis_v[1] = -1; g.axis_v[2] = 0;
	Cloth c = MakeGrid(g);
	// the radius whose chords of 0.2 m make an arc of ten with ends 1.6 m apart
	double lo = 0.33, hi = 100;
	for (int it = 0; it < 200; it++) {
		const double r = 0.5 * (lo + hi), phi = 2 * std::asin(0.1 / r);
		(2 * r * std::sin(5 * phi) < 1.6 ? lo : hi) = r;
	}
	const double r = lo, phi = 2 * std::asin(0.1 / r);
	for (int i = 0; i <= 10; i++)
		for (int j = 0; j <= 10; j++) {
			const double a = (i - 5) * phi;
			c.particles.x[GridIndex(10, i, j)] = Real(r * std::sin(a));
			c.particles.z[GridIndex(10, i, j)] = Real(r * (std::cos(a) - std::cos(5 * phi)));
		}
	c.Pin(0);
	c.Pin(10);
	return c;
}

static void Pendulum() {
	// a 1 kg bob on a 1 m rod from the origin, released horizontal
	ParticleData p = Particles(2, 1);
	p.inv_mass[0] = 0;
	p.set_position(1, 1, 0, 0);
	FastProjectionSolver fp;
	fp.AddConstraint(0, 1, 1);
	fp.tolerance = kFloat ? Real(1e-5) : Real(1e-10);
	const Real h = Real(1.0) / 600;
	const double e0 = Energy(p, {});
	double most = 0, highest = e0;
	bool closest = true;
	for (int k = 0; k < 1200; k++) {
		fp.Predict(p, h);
		const Vec3 x0 = Pos(fp.positions, 1);
		fp.Project(p, h);
		// one constraint: every correction is along the rod at x_j, so the
		// bob stays on the line from the pivot through x_0, the closest point
		// of the circle to x_0
		const Vec3 x = Pos(fp.positions, 1);
		closest &= Length(Cross(x, x0)) <= (kFloat ? Real(1e-5) : Real(1e-12)) * Length(x0) && Dot(x, x0) > 0;
		fp.Finish(p, h);
		most = std::max(most, std::fabs(double(Length(Pos(p, 1))) - 1));
		highest = std::max(highest, Energy(p, {}));
	}
	const double e1 = Energy(p, {});
	std::printf("pendulum: length error %.2e m, energy %.4f -> %.4f J (highest %.4f)\n", most, e0, e1, highest);
	CHECK(closest);
	CHECK(most <= (kFloat ? 2e-5 : 1e-9));
	CHECK(highest <= e0 + (kFloat ? 1e-3 : 1e-9));		// never gains energy
	CHECK(e1 > e0 - 1.0);								// the projection takes some (as PBD's)
}

static void Quadratic() {
	// a hanging cloth one step after a big push: the strain after each
	// projection step falls about as its square
	Cloth c = HangingCloth();
	ParticleData& p = c.particles;
	for (std::size_t i = 0; i < p.size(); i++)
		if (p.inv_mass[i] > 0) p.set_velocity(i, Real(0.3) * std::sin(Real(i)), -1, Real(2.0) * std::cos(Real(3 * i)));
	FastProjectionSolver fp;
	fp.AddCloth(c, SpringStiffness());
	fp.tolerance = 0;
	fp.max_iterations = 1;
	fp.Predict(p, Real(1.0) / 60);
	Real s[6];
	s[0] = fp.MaxStrain(fp.positions);
	for (int j = 1; j < 6; j++) {
		fp.Project(p, Real(1.0) / 60);
		s[j] = fp.MaxStrain(fp.positions);
	}
	std::printf("strain after each projection step: %.1e %.1e %.1e %.1e %.1e %.1e\n", double(s[0]), double(s[1]), double(s[2]),
	            double(s[3]), double(s[4]), double(s[5]));
	CHECK(s[0] > Real(0.01));
	for (int j = 1; j < 4; j++)
		CHECK(s[j] <= std::max(Real(10.0) * s[j - 1] * s[j - 1], kFloat ? Real(1e-5) : Real(1e-14)));
	CHECK(s[4] <= (kFloat ? Real(1e-5) : Real(1e-13)));
}

static void ChainForces() {
	// ten 0.1 kg particles hanging at rest below a pin, 0.1 m apart: the
	// edge above particle k holds the weight of particle k and those below
	const int n = 11;
	ParticleData p = Particles(n, Real(0.1));
	p.inv_mass[0] = 0;
	FastProjectionSolver fp;
	for (int i = 0; i < n; i++) p.set_position(std::size_t(i), 0, -Real(0.1) * Real(i), 0);
	for (int i = 0; i + 1 < n; i++) fp.AddConstraint(i, i + 1, Real(0.1));
	fp.tolerance = kFloat ? Real(1e-6) : Real(1e-12);
	const Real h = Real(1.0) / 600;
	fp.Predict(p, h);
	fp.Project(p, h);
	double worst = 0;
	for (int e = 0; e + 1 < n; e++) {
		const double holds = double(n - 1 - e) * 0.1 * 9.81;
		worst = std::max(worst, std::fabs(double(fp.ConstraintForce(std::size_t(e))) - holds) / holds);
	}
	std::printf("hanging chain: top link %.4f N (holds 9.81 N), bottom %.4f N (0.981 N), worst error %.1e\n",
	            double(fp.ConstraintForce(0)), double(fp.ConstraintForce(n - 2)), worst);
	CHECK(worst < (kFloat ? 3e-3 : 1e-3));		// to first order: the error is about g h^2 / l
	// and nothing moved
	fp.Finish(p, h);
	CHECK(std::fabs(double(p.y[n - 1]) + 1.0) < (kFloat ? 1e-5 : 1e-12));
}

static void Tolerances() {
	const Real tolerances[4] = { Real(0.1), Real(0.01), Real(0.001), Real(0.0001) };
	double iterations[4], lowest[4];
	for (int t = 0; t < 4; t++) {
		Cloth c = HangingCloth();
		ParticleData& p = c.particles;
		FastProjectionSolver fp;
		fp.AddCloth(c, SpringStiffness());
		fp.tolerance = tolerances[t];
		Real most = 0;
		int total = 0, steps = 0;
		for (int k = 0; k < 120; k++)		// 2 s, 10 substeps
			for (int s = 0; s < 10; s++) {
				fp.Predict(p, Real(1.0) / 600);
				fp.Project(p, Real(1.0) / 600);
				most = std::max(most, fp.MaxStrain(fp.positions));
				total += fp.Iterations();
				steps++;
				fp.Finish(p, Real(1.0) / 600);
			}
		iterations[t] = double(total) / steps;
		lowest[t] = 1e9;
		for (std::size_t i = 0; i < p.size(); i++) lowest[t] = std::min(lowest[t], double(p.y[i]));
		std::printf("tolerance %5.2f %%: largest strain %.4f %%, %.2f projection steps a step, lowest point %.3f m\n",
		            double(tolerances[t]) * 100, double(most) * 100, iterations[t], lowest[t]);
		CHECK(most <= tolerances[t]);
	}
	CHECK(iterations[3] <= 2 * iterations[1] + 1);		// ten times tighter, hardly dearer
	CHECK(lowest[0] < lowest[2] - 0.01);				// 10 % sags more than 0.1 %
}

static void Momentum() {
	GridDesc g;
	g.nx = g.ny = 8;
	g.size_u = g.size_v = 1;
	Cloth c = MakeGrid(g);
	ParticleData& p = c.particles;
	for (std::size_t i = 0; i < p.size(); i++) p.set_velocity(i, Real(0.5) * std::sin(Real(i)), 1, Real(0.5) * std::cos(Real(2 * i)));
	// soft springs, explicit: every force is between two particles
	SpringStiffness k;
	k.ks_shear = k.ks_bend = 5;
	k.kd_shear = k.kd_bend = -Real(0.001);
	FastProjectionSolver fp;
	fp.AddCloth(c, k);
	fp.implicit = false;
	fp.gravity = Vec3(0, 0, 0);
	auto momentum = [&]() {
		Vec3 m(0, 0, 0);
		for (std::size_t i = 0; i < p.size(); i++) m += p.mass[i] * Vel(p, i);
		return m;
	};
	const Vec3 m0 = momentum();
	Real most = 0;
	for (int k = 0; k < 600; k++) {
		fp.Step(p, Real(1.0) / 600);
		most = std::max(most, fp.MaxStrain(p));
	}
	const Real drift = Length(momentum() - m0) / Length(m0);
	std::printf("free cloth: momentum drift %.1e, largest strain %.4f %%\n", double(drift), double(most) * 100);
	CHECK(drift < (kFloat ? Real(1e-4) : Real(1e-12)));
	CHECK(most <= fp.tolerance);
}

static void TautRow() {
	// three particles in a row, the ends pinned exactly two rest lengths
	// apart: the middle one can only be where it is. Pushed sideways at
	// 5 m/s, its constraint directions become dependent near the line
	ParticleData p = Particles(3, Real(0.1));
	p.inv_mass[0] = p.inv_mass[2] = 0;
	p.set_position(1, 1, 0, 0);
	p.set_position(2, 2, 0, 0);
	p.set_velocity(1, 0, 0, 5);
	FastProjectionSolver fp;
	fp.AddConstraint(0, 1, 1);
	fp.AddConstraint(1, 2, 1);
	fp.gravity = Vec3(0, 0, 0);
	fp.tolerance = kFloat ? Real(1e-6) : Real(1e-9);
	int halved = 0, steps = 0;
	bool finite = true;
	Real most = 0;
	for (int k = 0; k < 60; k++) {
		steps += fp.Step(p, Real(1.0) / 60);
		halved += fp.Halvings();
		finite &= std::isfinite(p.z[1]) && std::isfinite(p.vz[1]);
		most = std::max(most, fp.MaxStrain(p));
	}
	std::printf("taut row: %d steps for 60 (%d halvings), largest strain %.4f %%, offset %.2e m\n", steps, halved,
	            double(most) * 100, double(std::fabs(p.z[1])));
	CHECK(finite);
	CHECK(most <= fp.tolerance || !fp.Converged());
	CHECK(std::fabs(p.z[1]) < Real(0.05));
}

static void Contacts() {
	// a cloth dropped flat from 0.5 m onto the ground at y = 0
	GridDesc g;
	g.nx = g.ny = 10;
	g.size_u = g.size_v = 1;
	g.origin[0] = -Real(0.5); g.origin[1] = Real(0.5); g.origin[2] = -Real(0.5);
	Cloth c = MakeGrid(g);
	ParticleData& p = c.particles;
	FastProjectionSolver fp;
	fp.AddCloth(c, SpringStiffness());
	int calls = 0, steps = 0;
	bool after = true;
	auto ground = [&](const ParticleData&, Vec3Array& q, Real) {
		calls++;
		after &= fp.MaxStrain(q) <= fp.tolerance;		// the projection ran first
		for (std::size_t i = 0; i < q.size(); i++) q.y[i] = std::max(q.y[i], Real(0.0));
	};
	for (int k = 0; k < 1800; k++) steps += fp.Step(p, Real(1.0) / 600, nullptr, MouseDrag(), ground);
	Real low = 1, speed = 0;
	for (std::size_t i = 0; i < p.size(); i++) {
		low = std::min(low, p.y[i]);
		speed = std::max(speed, Length(Vel(p, i)));
	}
	std::printf("dropped cloth: %d contact passes for %d steps, lowest %.2e m, fastest %.2e m/s\n", calls, steps, double(low),
	            double(speed));
	CHECK(calls == steps);
	CHECK(after);
	CHECK(low >= 0);
	CHECK(speed < Real(0.05));
}

static Cloth GpuEsicCloth(bool two_corners) {
	GridDesc g;
	g.nx = g.ny = 20;
	g.size_u = g.size_v = 4;
	g.origin[0] = -2; g.origin[1] = 5; g.origin[2] = 0;
	g.gsm = 200;
	Cloth c = MakeGrid(g);
	c.Pin(0);
	if (two_corners) c.Pin(20);
	return c;
}
static void GpuEsicTwin() {
	for (int two = 1; two >= 0; two--) {
		Cloth c = GpuEsicCloth(two == 1);
		GridImplicitEuler e;
		e.esic = true;
		e.iterations = 20;
		e.projection_iterations = 20;
		e.Init(c.particles, 20, Real(0.2));
		Real worst = 0;
		for (int frame = 0; frame < 120; frame++) {
			for (int s = 0; s < 2; s++) e.Step(c.particles, Real(1) / 120, -1, Vec3(), [](Real*, Real*, Real*, std::size_t) {});
			worst = std::max(worst, e.MaxEsicStrain());
		}
		bool finite = true;
		for (std::size_t i = 0; i < c.particles.size(); i++) finite = finite && std::isfinite(double(c.particles.y[i]));
		CHECK(finite);
		std::printf("GPU ESIC's twin, %s: the largest edge strain over 2 s %.5f\n", two ? "two corners held" : "one corner held", double(worst));
		CHECK(worst < Real(0.01));		// about 0.55 % at worst, while it swings fastest
	}
	// one step against FastProjectionSolver (the soft springs alike: shear and bending, kd -2)
	Cloth a = GpuEsicCloth(true), b = GpuEsicCloth(true);
	GridImplicitEuler e;
	e.esic = true;
	e.forces.damping = 0;
	e.Init(a.particles, 20, Real(0.2));
	e.Step(a.particles, Real(1) / 120, -1, Vec3(), [](Real*, Real*, Real*, std::size_t) {});
	FastProjectionSolver fp;
	fp.tolerance = Real(1e-5);
	fp.AddCloth(b, e.stiffness);
	fp.Step(b.particles, Real(1) / 120);
	Real apart = 0;
	for (std::size_t i = 0; i < a.particles.size(); i++)
		apart = std::max(apart, Length(Vec3(a.particles.x[i] - b.particles.x[i], a.particles.y[i] - b.particles.y[i], a.particles.z[i] - b.particles.z[i])));
	std::printf("GPU ESIC's twin and FastProjectionSolver after a step: %.2e m apart\n", double(apart));
	CHECK(apart < Real(0.002));
}

int main() {
	Pendulum();
	Quadratic();
	ChainForces();
	Tolerances();
	Momentum();
	TautRow();
	Contacts();
	GpuEsicTwin();
	if (failures)
		std::printf("%d check(s) failed\n", failures);
	else
		std::printf("test_fast_projection: all checks passed\n");
	return failures ? 1 : 0;
}
