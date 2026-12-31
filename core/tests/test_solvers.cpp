// Last modified: 31 December 2026
// test_solvers: the core's explicit Euler, semi-implicit Euler, Verlet,
// implicit Euler, IMEX and PBD solvers against the 0.1 demos. Each demo's scene (the hanging cloth falling
// onto the ellipsoid) runs for one second with the same steps as the demo, and
// the positions are compared with reference_0_1.h, recorded from the demos.
// The demos compute in float. In the float build (test_solvers_float) the
// results are the same to the last bit on the compiler the reference was made
// with; elsewhere (other rounding, fused multiply-adds) they may drift a
// little, so the test allows 1 mm. In double (test_solvers) the demos' float
// rounding is gone, and contact with the ellipsoid amplifies the difference to
// about 2 mm after a second, so the test allows 1 cm. IMEX solves its filter
// with a banded Cholesky factorization where the demo inverted the matrix, so
// it matches to rounding, not to the last bit. Also checks the 3x3 matrix
// helpers, the banded Cholesky factorization and IMEX's corrector.
//
// Run by ctest, or on its own; prints the largest difference of each solver
// and each failed check, and returns 1 if any failed.
#include "opencloth/cloth.h"
#include "opencloth/banded_cholesky.h"
#include "opencloth/colliders.h"
#include "opencloth/imex.h"
#include "opencloth/mass_spring.h"
#include "opencloth/pbd.h"
#include "opencloth/vec3.h"
#include "reference_0_1.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

using namespace opencloth;

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond); failures++; } } while (0)

static bool Near(Real a, Real b, Real eps = Real(1e-5)) { return std::fabs(a - b) <= eps; }

// ---------------------------------------------------------------- Mat3

static void TestMat3() {
	const Mat3 m(2, 1, 0,
	             0, 3, 1,
	             1, 0, 4);	// columns
	const Mat3 i = m * Inverse(m);
	for (int c = 0; c < 3; c++) {
		CHECK(Near(i.c[c].x, c == 0 ? Real(1.0) : Real(0.0)));
		CHECK(Near(i.c[c].y, c == 1 ? Real(1.0) : Real(0.0)));
		CHECK(Near(i.c[c].z, c == 2 ? Real(1.0) : Real(0.0)));
	}
	CHECK(Near(Determinant(m), Real(25.0)));
	const Vec3 v = m * Vec3(1, 2, 3);		// 1*col0 + 2*col1 + 3*col2
	CHECK(Near(v.x, 5) && Near(v.y, 7) && Near(v.z, 14));
	const Mat3 t = Transpose(m);
	CHECK(t.c[0].y == m.c[1].x && t.c[2].x == m.c[0].z);
	const Mat3 o = OuterProduct(Vec3(1, 2, 3), Vec3(4, 5, 6));
	CHECK(o.c[1].z == 15 && o.c[2].x == 6);
	const Vec3 x = Cross(Vec3(1, 0, 0), Vec3(0, 1, 0));
	CHECK(x.x == 0 && x.y == 0 && x.z == 1);
	CHECK(Near(Length(Normalize(Vec3(3, 4, 12))), Real(1.0)));
}

// ---------------------------------------------------------------- the demos' scene

static Cloth DemoCloth() {
	GridDesc g;
	g.nx = 20; g.ny = 20;
	g.size_u = Real(4.0); g.size_v = Real(4.0);
	g.origin[0] = -Real(2.0); g.origin[1] = Real(5.0); g.origin[2] = Real(0.0);
	g.gsm = Real(200.0);
	Cloth c = MakeGrid(g);
	c.Pin(0);
	c.Pin(20);
	return c;
}

static Ellipsoid DemoEllipsoid() {
	Ellipsoid e;
	for (int k = 0; k < 16; k++) {
		e.transform.m[k] = reference_0_1::kEllipsoid[k];
		e.inverse.m[k] = reference_0_1::kInverseEllipsoid[k];
	}
	return e;
}

const int kFrames = 60;
const Real kFrame = Real(1.0) / Real(60.0);

static void ZeroVelocity(ParticleData& p, std::size_t i) { p.vx[i] = p.vy[i] = p.vz[i] = 0; }

static void OnGround(const Ground& ground, ParticleData& p) {
	CollideGround(ground, p.x.data(), p.y.data(), p.z.data(), nullptr, nullptr, nullptr, p.size(), [](std::size_t) {});
}

// OpenCloth_ExplicitEuler: 48 substeps
static Cloth RunExplicitEuler() {
	Cloth c = DemoCloth();
	ParticleData& p = c.particles;
	SpringStiffness k;	// 500/-1, 500/-1, 600/-1
	const std::vector<Spring> springs = MakeSprings(c, k);
	ForceParams fp;
	fp.damping = -Real(1.25);
	const MouseDrag mouse;
	const Ground ground;
	const Ellipsoid ellipsoid = DemoEllipsoid();
	Vec3Array f;
	const Real h = kFrame / 48;
	for (int frame = 0; frame < kFrames; frame++)
		for (int s = 0; s < 48; s++) {
			ComputeForces(p, springs, fp, mouse, f);
			IntegrateExplicitEuler(p, f, h);
			OnGround(ground, p);
			CollideEllipsoid(ellipsoid, p.x.data(), p.y.data(), p.z.data(), p.size(),
			                 [&](std::size_t i) { ZeroVelocity(p, i); });
			LimitStrain(p, springs, h);
		}
	return c;
}

// OpenCloth_SemiImplicit: 24 substeps
static Cloth RunSemiImplicitEuler() {
	Cloth c = DemoCloth();
	ParticleData& p = c.particles;
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = -Real(0.25);
	const std::vector<Spring> springs = MakeSprings(c, k);
	ForceParams fp;
	fp.damping = -Real(1.25);
	const MouseDrag mouse;
	const Ground ground;
	const Ellipsoid ellipsoid = DemoEllipsoid();
	Vec3Array f;
	const Real h = kFrame / 24;
	for (int frame = 0; frame < kFrames; frame++)
		for (int s = 0; s < 24; s++) {
			ComputeForces(p, springs, fp, mouse, f);
			IntegrateSemiImplicitEuler(p, f, h);
			OnGround(ground, p);
			CollideEllipsoid(ellipsoid, p.x.data(), p.y.data(), p.z.data(), p.size(),
			                 [&](std::size_t i) { ZeroVelocity(p, i); });
			LimitStrain(p, springs, h);
		}
	return c;
}

// OpenCloth_Verlet: 24 substeps
static Cloth RunVerlet() {
	Cloth c = DemoCloth();
	ParticleData& p = c.particles;
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = -Real(0.25);
	const std::vector<Spring> springs = MakeSprings(c, k);
	ForceParams fp;
	fp.damping = -Real(1.25);
	const MouseDrag mouse;
	const Ground ground;
	const Ellipsoid ellipsoid = DemoEllipsoid();
	Vec3Array f, v, x_last;
	x_last.x = p.x; x_last.y = p.y; x_last.z = p.z;	// at rest
	const Real h = kFrame / 24;
	for (int frame = 0; frame < kFrames; frame++)
		for (int s = 0; s < 24; s++) {
			VerletVelocities(p, x_last, h, v);
			ComputeForces(p, v, springs, fp, mouse, f);
			IntegrateVerlet(p, x_last, f, h);
			OnGround(ground, p);
			CollideEllipsoid(ellipsoid, p.x.data(), p.y.data(), p.z.data(), p.size(), [&](std::size_t i) {
				x_last.x[i] = p.x[i]; x_last.y[i] = p.y[i]; x_last.z[i] = p.z[i];
			});
			LimitStrainPositions(p, springs);
		}
	return c;
}

// OpenCloth_ImplicitEuler: one step a frame
static Cloth RunImplicitEuler() {
	Cloth c = DemoCloth();
	ParticleData& p = c.particles;
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = -Real(2.0);
	const std::vector<Spring> springs = MakeSprings(c, k);
	const ForceParams fp;	// no air drag
	const MouseDrag mouse;
	const Ground ground;
	const Ellipsoid ellipsoid = DemoEllipsoid();
	ImplicitEuler solver;
	Vec3Array f;
	for (int frame = 0; frame < kFrames; frame++) {
		ComputeForces(p, springs, fp, mouse, f);
		solver.Step(p, springs, f, mouse, kFrame);
		OnGround(ground, p);
		CollideEllipsoid(ellipsoid, p.x.data(), p.y.data(), p.z.data(), p.size(),
		                 [&](std::size_t i) { ZeroVelocity(p, i); });
		LimitStrain(p, springs, kFrame);
	}
	return c;
}

// OpenCloth_IMEX: 8 substeps
static Cloth RunImex() {
	Cloth c = DemoCloth();
	ParticleData& p = c.particles;
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = -Real(2.0);
	const std::vector<Spring> springs = MakeSprings(c, k);
	ForceParams fp;
	fp.damping = -Real(1.25);
	const MouseDrag mouse;
	const Ground ground;
	const Ellipsoid ellipsoid = DemoEllipsoid();
	Vec3Array f;
	const Real h = kFrame / 8;
	Imex imex;
	imex.implicit_damping = false;		// the 0.1 demo: the springs' damping explicit
	imex.pins_in_filter = true;			// and its pinned corners in the filter as free particles
	imex.rotation_about_held = false;	// and its corrector about the centre of mass
	imex.Init(p, springs, h);
	for (int frame = 0; frame < kFrames; frame++)
		for (int s = 0; s < 8; s++) {
			ComputeForces(p, springs, fp, mouse, f);
			imex.Step(p, f, h);
			OnGround(ground, p);
			CollideEllipsoid(ellipsoid, p.x.data(), p.y.data(), p.z.data(), p.size(),
			                 [&](std::size_t i) { ZeroVelocity(p, i); });
			LimitStrain(p, springs, h);
		}
	return c;
}

// OpenCloth_PositionBasedDynamics: one step a frame, 10 iterations
static Cloth RunPbd() {
	Cloth c = DemoCloth();
	ParticleData& p = c.particles;
	PbdSolver solver;	// gravity, damping 0.98 and 0.00125, 10 iterations
	solver.Init(c, Real(1.0), Real(0.5));
	const PbdMouse mouse;
	const Ground ground;
	const Ellipsoid ellipsoid = DemoEllipsoid();
	Vec3Array& q = solver.predicted;
	for (int frame = 0; frame < kFrames; frame++) {
		solver.Predict(p, kFrame);
		solver.Project(p, mouse, ground);
		CollideEllipsoid(ellipsoid, q.x.data(), q.y.data(), q.z.data(), q.size(),
		                 [&](std::size_t i) { ZeroVelocity(p, i); });
		solver.Finish(p, kFrame);
	}
	return c;
}

static void Compare(const char* name, const Cloth& c, const float (*ref)[3]) {
	const ParticleData& p = c.particles;
	Real worst = 0;
	bool finite = true;
	for (int s = 0; s < 25; s++) {
		const int i = reference_0_1::kSamples[s];
		const Real d[3] = { p.x[i] - ref[s][0], p.y[i] - ref[s][1], p.z[i] - ref[s][2] };
		for (int k = 0; k < 3; k++) {
			if (!std::isfinite(d[k]))
				finite = false;
			else if (std::fabs(d[k]) > worst)
				worst = std::fabs(d[k]);
		}
	}
	std::printf("%-20s largest difference from the 0.1 demo: %g m\n", name, worst);
	CHECK(finite);
#ifdef OPENCLOTH_FLOAT
	CHECK(worst <= Real(1e-3));
#else
	CHECK(worst <= Real(1e-2));
#endif
	// the pinned corners stay where they are
	CHECK(p.x[0] == -Real(2.0) && p.y[0] == Real(5.0) && p.z[0] == Real(0.0));
	CHECK(p.x[20] == Real(2.0) && p.y[20] == Real(5.0) && p.z[20] == Real(0.0));
	// nothing below the ground
	for (std::size_t i = 0; i < p.size(); i++)
		if (p.y[i] < Real(0.0)) { CHECK(p.y[i] >= Real(0.0)); break; }
}

// Semi-implicit Euler and position Verlet take the same steps in another
// form (opencloth/mass_spring.h): the two demos' cloths differ by rounding only
static void TestSemiImplicitIsVerlet() {
	const Cloth a = RunSemiImplicitEuler(), b = RunVerlet();
	Real worst = 0;
	for (std::size_t i = 0; i < a.particles.size(); i++) {
		worst = std::fmax(worst, std::fabs(a.particles.x[i] - b.particles.x[i]));
		worst = std::fmax(worst, std::fabs(a.particles.y[i] - b.particles.y[i]));
		worst = std::fmax(worst, std::fabs(a.particles.z[i] - b.particles.z[i]));
	}
	std::printf("semi-implicit Euler against Verlet: largest difference %g m\n", worst);
	CHECK(worst <= Real(1e-2));
}

// A particle of 1 kg on a spring w^2 = 100 (1/s^2) with damping d (1/s),
// stepped 2000 times at h; returns the largest |x| after starting at x = 1.
static Real Oscillate(Real h, Real d, bool semi_implicit) {
	ParticleData p;
	p.resize(1);
	p.set_mass(0, 1);
	p.set_position(0, 1, 0, 0);
	Vec3Array f;
	f.resize(1);
	Real most = 0;
	for (int s = 0; s < 2000 && most < 1e6; s++) {
		f.x[0] = -Real(100.0) * p.x[0] - d * p.vx[0];
		if (semi_implicit) IntegrateSemiImplicitEuler(p, f, h);
		else IntegrateExplicitEuler(p, f, h);
		most = std::fmax(most, std::fabs(p.x[0]));
	}
	return most;
}

static void TestSemiImplicitStableStep() {
	SpringRates r;
	r.stiffness = Real(100.0);		// w = 10 rad/s
	r.damping = 0;
	CHECK(Near(SemiImplicitStableStep(r), Real(0.2)));		// h w = 2
	// undamped: bounded just below the step, blows up just above; explicit
	// Euler grows at any step
	CHECK(Oscillate(Real(0.19), 0, true) < Real(10.0));
	CHECK(Oscillate(Real(0.21), 0, true) > Real(1e3));
	CHECK(Oscillate(Real(0.01), 0, false) > Real(1.5));
	// damped: h^2 w^2 + 2 h d = 4
	r.damping = Real(5.0);
	const Real h = SemiImplicitStableStep(r);
	CHECK(Near(h * h * 100 + 2 * h * 5, Real(4.0), Real(1e-4)));
	CHECK(h < Real(0.2) && h > ExplicitStableStep(r));
	CHECK(Oscillate(h * Real(0.95), Real(5.0), true) < Real(2.0));
	CHECK(Oscillate(h * Real(1.05), Real(5.0), true) > Real(1e3));
}

// ---------------------------------------------------------------- IMEX

// a banded matrix against the same matrix solved densely (Gauss-Jordan)
static void TestBandedCholesky() {
	const int n = 30, bw = 4;
	std::vector<Real> dense(n * n, 0);
	BandedCholesky m;
	m.Init(n, bw);
	unsigned seed = 7;
	auto rnd = [&]() { seed = seed * 1103515245u + 12345u; return Real((seed >> 8) % 1000) / Real(1000.0); };
	for (int i = 0; i < n; i++) {
		m.Add(i, i, Real(10.0));
		dense[i * n + i] += Real(10.0);
		for (int j = std::max(0, i - bw); j < i; j++) {
			const Real v = rnd() - Real(0.5);
			m.Add(i, j, v);
			dense[i * n + j] += v;
			dense[j * n + i] += v;
		}
	}
	CHECK(m.Factor());
	std::vector<Real> b(n), x(n);
	for (int i = 0; i < n; i++) b[i] = x[i] = rnd();
	m.Solve(x.data());
	Real worst = 0;
	for (int i = 0; i < n; i++) {		// A x = b
		Real s = 0;
		for (int j = 0; j < n; j++) s += dense[i * n + j] * x[j];
		worst = std::fmax(worst, std::fabs(s - b[i]));
	}
	CHECK(worst < Real(1e-4));
	BandedCholesky bad;		// not positive definite
	bad.Init(2, 1);
	bad.Add(0, 0, 1); bad.Add(1, 1, 1); bad.Add(0, 1, 2);
	CHECK(!bad.Factor());
}

// IMEX's corrector: the cloth's angular momentum changes by h times the torque
// of the true forces, whatever the filter added; without it, it does not.
// About the centre of mass for the free cloth's corrector, and about the line
// of the two held corners for the corrector about them (rotation_about_held)
static Vec3 AngularMomentum(const ParticleData& p, const Vec3& about) {
	Vec3 l(0, 0, 0);
	for (std::size_t i = 0; i < p.size(); i++)
		if (p.inv_mass[i] > 0)
			l += p.mass[i] * Cross(Vec3(p.x[i], p.y[i], p.z[i]) - about, Vec3(p.vx[i], p.vy[i], p.vz[i]));
	return l;
}
static void TestImexCorrector() {
	for (int correct = 0; correct < 2; correct++) {
		Cloth c = DemoCloth();
		ParticleData& p = c.particles;
		// a crumpled, stretched state, so that the springs pull every way
		for (std::size_t i = 0; i < p.size(); i++) {
			p.x[i] *= Real(1.3);
			p.y[i] += Real(0.3) * std::sin(Real(i));
			p.z[i] += Real(0.2) * std::cos(Real(3 * i));
		}
		const std::vector<Spring> springs = MakeSprings(c, SpringStiffness());
		ForceParams fp;
		fp.gravity = Vec3(0, 0, 0);
		Vec3Array f;
		ComputeForces(p, springs, fp, MouseDrag(), f);
		Vec3 xg(0, 0, 0), torque(0, 0, 0);
		Real total = 0;
		for (std::size_t i = 0; i < p.size(); i++) { xg += p.mass[i] * Vec3(p.x[i], p.y[i], p.z[i]); total += p.mass[i]; }
		xg = xg / total;
		for (std::size_t i = 0; i < p.size(); i++)
			if (p.inv_mass[i] > 0)
				torque += Cross(Vec3(p.x[i], p.y[i], p.z[i]) - xg, Vec3(f.x[i], f.y[i], f.z[i]));
		const Real h = Real(0.01);
		Imex imex;
		imex.correct_rotation = correct == 1;
		imex.rotation_about_held = false;		// the free cloth's corrector, about the centre of mass
		// the springs' damping, applied after the filtered step, pulls on the
		// pinned corners too: an outside impulse the forces' torque does not
		// count, so the corrector is checked without it
		imex.implicit_damping = false;
		imex.Init(p, springs, h);
		const Vec3 before = AngularMomentum(p, xg);
		imex.Step(p, f, h);
		// the positions moved by h v: measure about the same centre, with the old positions
		for (std::size_t i = 0; i < p.size(); i++) { p.x[i] -= h * p.vx[i]; p.y[i] -= h * p.vy[i]; p.z[i] -= h * p.vz[i]; }
		const Vec3 change = AngularMomentum(p, xg) - before - h * torque;
		const Real error = Length(change) / (h * Length(torque) + Real(1e-12));
		std::printf("IMEX %s the corrector: angular momentum off by %g of h * torque\n", correct ? "with" : "without", error);
		if (correct) CHECK(error < Real(1e-3));
		else CHECK(error > Real(1e-2));
	}
	// about the held corners (rotation_about_held): the two corners are a
	// line, about which their holds have no moment, so the angular momentum
	// about that line changes as the forces' torque about it says
	Cloth c = DemoCloth();
	ParticleData& p = c.particles;
	for (std::size_t i = 0; i < p.size(); i++) {
		p.x[i] *= Real(1.3);
		p.y[i] += Real(0.3) * std::sin(Real(i));
		p.z[i] += Real(0.2) * std::cos(Real(3 * i));
	}
	const std::vector<Spring> springs = MakeSprings(c, SpringStiffness());
	ForceParams fp;
	fp.gravity = Vec3(0, 0, 0);
	Vec3Array f;
	ComputeForces(p, springs, fp, MouseDrag(), f);
	const HeldPivot pivot = FindHeldPivot(p);
	CHECK(pivot.mode == HeldPivot::kAxis);
	Vec3 torque(0, 0, 0);
	for (std::size_t i = 0; i < p.size(); i++)
		if (p.inv_mass[i] > 0) torque += Cross(Vec3(p.x[i], p.y[i], p.z[i]) - pivot.point, Vec3(f.x[i], f.y[i], f.z[i]));
	const Real h = Real(0.01);
	Imex imex;
	imex.implicit_damping = false;
	imex.Init(p, springs, h);
	const Real before = Dot(AngularMomentum(p, pivot.point), pivot.axis);
	imex.Step(p, f, h);
	for (std::size_t i = 0; i < p.size(); i++) { p.x[i] -= h * p.vx[i]; p.y[i] -= h * p.vy[i]; p.z[i] -= h * p.vz[i]; }
	const Real error = std::fabs(Dot(AngularMomentum(p, pivot.point), pivot.axis) - before - h * Dot(torque, pivot.axis)) /
	                   (h * Length(torque) + Real(1e-12));		// of the whole torque: about the line it is nearly 0
	std::printf("IMEX with the corrector about the held corners: angular momentum about their line off by %g of h * torque\n", error);
	CHECK(error < Real(1e-3));
}

// ---------------------------------------------------------------- strain limit

static void TestLimitStrain() {
	ParticleData p;
	p.resize(2);
	p.set_mass(0, 1); p.set_mass(1, 1);
	p.set_position(1, Real(2.0), 0, 0);	// spring of rest 1 stretched to 2
	std::vector<Spring> s(1);
	s[0].a = 0; s[0].b = 1; s[0].rest = Real(1.0); s[0].ks = 1; s[0].kd = 0;
	LimitStrain(p, s, Real(0.5));
	CHECK(Near(p.x[1] - p.x[0], Real(1.1)));		// both ends moved: back to 110 %
	CHECK(Near(p.x[0], Real(0.45)) && Near(p.vx[0], Real(0.9)) && Near(p.vx[1], -Real(0.9)));
	p.inv_mass[0] = 0;	// fixed: only the other end moves
	p.set_position(0, 0, 0, 0);
	p.set_position(1, Real(2.0), 0, 0);
	LimitStrainPositions(p, s);
	CHECK(p.x[0] == Real(0.0) && Near(p.x[1], Real(1.1)));
}

int main() {
	TestMat3();
	TestLimitStrain();
	TestSemiImplicitStableStep();
	TestSemiImplicitIsVerlet();
	TestBandedCholesky();
	TestImexCorrector();
	Compare("explicit Euler", RunExplicitEuler(), reference_0_1::kExplicitEuler);
	Compare("semi-implicit Euler", RunSemiImplicitEuler(), reference_0_1::kSemiImplicitEuler);
	Compare("Verlet", RunVerlet(), reference_0_1::kVerlet);
	Compare("implicit Euler", RunImplicitEuler(), reference_0_1::kImplicitEuler);
	Compare("IMEX", RunImex(), reference_0_1::kImex);
	Compare("PBD", RunPbd(), reference_0_1::kPbd);
	if (failures)
		std::printf("%d check(s) failed\n", failures);
	else
		std::printf("all checks passed\n");
	return failures ? 1 : 0;
}
