// Last modified: 15 December 2026
// test_solvers: the core's explicit Euler, Verlet, implicit Euler and PBD
// solvers against the 0.1 demos. Each demo's scene (the hanging cloth falling
// onto the ellipsoid) runs for one second with the same steps as the demo, and
// the positions are compared with reference_0_1.h, recorded from the demos.
// On the compiler the reference was made with the results are the same to the
// last bit; elsewhere (other rounding, fused multiply-adds) they may drift a
// little, so the test allows 1 mm. Also checks the 3x3 matrix helpers.
//
// Run by ctest, or on its own; prints the largest difference of each solver
// and each failed check, and returns 1 if any failed.
#include "opencloth/cloth.h"
#include "opencloth/colliders.h"
#include "opencloth/mass_spring.h"
#include "opencloth/pbd.h"
#include "opencloth/vec3.h"
#include "reference_0_1.h"

#include <cmath>
#include <cstdio>
#include <vector>

using namespace opencloth;

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond); failures++; } } while (0)

static bool Near(float a, float b, float eps = 1e-5f) { return std::fabs(a - b) <= eps; }

// ---------------------------------------------------------------- Mat3

static void TestMat3() {
	const Mat3 m(2, 1, 0,
	             0, 3, 1,
	             1, 0, 4);	// columns
	const Mat3 i = m * Inverse(m);
	for (int c = 0; c < 3; c++) {
		CHECK(Near(i.c[c].x, c == 0 ? 1.0f : 0.0f));
		CHECK(Near(i.c[c].y, c == 1 ? 1.0f : 0.0f));
		CHECK(Near(i.c[c].z, c == 2 ? 1.0f : 0.0f));
	}
	CHECK(Near(Determinant(m), 25.0f));
	const Vec3 v = m * Vec3(1, 2, 3);		// 1*col0 + 2*col1 + 3*col2
	CHECK(Near(v.x, 5) && Near(v.y, 7) && Near(v.z, 14));
	const Mat3 t = Transpose(m);
	CHECK(t.c[0].y == m.c[1].x && t.c[2].x == m.c[0].z);
	const Mat3 o = OuterProduct(Vec3(1, 2, 3), Vec3(4, 5, 6));
	CHECK(o.c[1].z == 15 && o.c[2].x == 6);
	const Vec3 x = Cross(Vec3(1, 0, 0), Vec3(0, 1, 0));
	CHECK(x.x == 0 && x.y == 0 && x.z == 1);
	CHECK(Near(Length(Normalize(Vec3(3, 4, 12))), 1.0f));
}

// ---------------------------------------------------------------- the demos' scene

static Cloth DemoCloth() {
	GridDesc g;
	g.nx = 20; g.ny = 20;
	g.size_u = 4.0f; g.size_v = 4.0f;
	g.origin[0] = -2.0f; g.origin[1] = 5.0f; g.origin[2] = 0.0f;
	g.gsm = 200.0f;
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
const float kFrame = 1.0f / 60.0f;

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
	fp.damping = -1.25f;
	const MouseDrag mouse;
	const Ground ground;
	const Ellipsoid ellipsoid = DemoEllipsoid();
	Vec3Array f;
	const float h = kFrame / 48;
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

// OpenCloth_Verlet: 24 substeps
static Cloth RunVerlet() {
	Cloth c = DemoCloth();
	ParticleData& p = c.particles;
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = -0.25f;
	const std::vector<Spring> springs = MakeSprings(c, k);
	ForceParams fp;
	fp.damping = -1.25f;
	const MouseDrag mouse;
	const Ground ground;
	const Ellipsoid ellipsoid = DemoEllipsoid();
	Vec3Array f, v, x_last;
	x_last.x = p.x; x_last.y = p.y; x_last.z = p.z;	// at rest
	const float h = kFrame / 24;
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
	k.kd_struct = k.kd_shear = k.kd_bend = -2.0f;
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

// OpenCloth_PositionBasedDynamics: one step a frame, 10 iterations
static Cloth RunPbd() {
	Cloth c = DemoCloth();
	ParticleData& p = c.particles;
	PbdSolver solver;	// gravity, damping 0.98 and 0.00125, 10 iterations
	solver.Init(c, 1.0f, 0.5f);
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
	float worst = 0;
	bool finite = true;
	for (int s = 0; s < 25; s++) {
		const int i = reference_0_1::kSamples[s];
		const float d[3] = { p.x[i] - ref[s][0], p.y[i] - ref[s][1], p.z[i] - ref[s][2] };
		for (int k = 0; k < 3; k++) {
			if (!std::isfinite(d[k]))
				finite = false;
			else if (std::fabs(d[k]) > worst)
				worst = std::fabs(d[k]);
		}
	}
	std::printf("%-16s largest difference from the 0.1 demo: %g m\n", name, worst);
	CHECK(finite);
	CHECK(worst <= 1e-3f);
	// the pinned corners stay where they are
	CHECK(p.x[0] == -2.0f && p.y[0] == 5.0f && p.z[0] == 0.0f);
	CHECK(p.x[20] == 2.0f && p.y[20] == 5.0f && p.z[20] == 0.0f);
	// nothing below the ground
	for (std::size_t i = 0; i < p.size(); i++)
		if (p.y[i] < 0.0f) { CHECK(p.y[i] >= 0.0f); break; }
}

// ---------------------------------------------------------------- strain limit

static void TestLimitStrain() {
	ParticleData p;
	p.resize(2);
	p.set_mass(0, 1); p.set_mass(1, 1);
	p.set_position(1, 2.0f, 0, 0);	// spring of rest 1 stretched to 2
	std::vector<Spring> s(1);
	s[0].a = 0; s[0].b = 1; s[0].rest = 1.0f; s[0].ks = 1; s[0].kd = 0;
	LimitStrain(p, s, 0.5f);
	CHECK(Near(p.x[1] - p.x[0], 1.1f));		// both ends moved: back to 110 %
	CHECK(Near(p.x[0], 0.45f) && Near(p.vx[0], 0.9f) && Near(p.vx[1], -0.9f));
	p.inv_mass[0] = 0;	// fixed: only the other end moves
	p.set_position(0, 0, 0, 0);
	p.set_position(1, 2.0f, 0, 0);
	LimitStrainPositions(p, s);
	CHECK(p.x[0] == 0.0f && Near(p.x[1], 1.1f));
}

int main() {
	TestMat3();
	TestLimitStrain();
	Compare("explicit Euler", RunExplicitEuler(), reference_0_1::kExplicitEuler);
	Compare("Verlet", RunVerlet(), reference_0_1::kVerlet);
	Compare("implicit Euler", RunImplicitEuler(), reference_0_1::kImplicitEuler);
	Compare("PBD", RunPbd(), reference_0_1::kPbd);
	if (failures)
		std::printf("%d check(s) failed\n", failures);
	else
		std::printf("all checks passed\n");
	return failures ? 1 : 0;
}
