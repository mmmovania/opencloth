// Last modified: 16 December 2026
// test_interaction: the colliders, picking, the mouse spring and fixed time
// stepping. Run by ctest, or on its own; prints each failed check and returns 1
// if any failed.
#include "opencloth/cloth.h"
#include "opencloth/colliders.h"
#include "opencloth/grid_implicit_euler.h"
#include "opencloth/grid_spring_verlet.h"
#include "opencloth/interaction.h"
#include "opencloth/mass_spring.h"
#include "opencloth/stepping.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

using namespace opencloth;

static int failures = 0, checks = 0;
#define CHECK(cond) do { checks++; if (!(cond)) { failures++; \
	std::printf("%s:%d: check failed: %s\n", __FILE__, __LINE__, #cond); } } while (0)
static bool near(Real a, Real b, Real tol = Real(1e-5)) { return std::fabs(a - b) <= tol * (Real(1.0) + std::fabs(b)); }
static bool near(const Vec3& a, const Vec3& b, Real tol = Real(1e-5)) { return near(a.x, b.x, tol) && near(a.y, b.y, tol) && near(a.z, b.z, tol); }

// translation, then rotation by 90 degrees about x, then scale: the order of
// glm::translate / rotate / scale in the demos
static Mat4 TRS(Real tx, Real ty, Real tz, Real sx, Real sy, Real sz) {
	Mat4 m;	// rotation about x by 90 degrees: y -> z, z -> -y
	const Real r[16] = { sx,0,0,0,  0,0,sy,0,  0,-sz,0,0,  tx,ty,tz,1 };
	for (int i = 0; i < 16; i++) m.m[i] = r[i];
	return m;
}
static Mat4 InverseTRS(Real tx, Real ty, Real tz, Real sx, Real sy, Real sz) {
	// inverse: scale^-1 * rotation^T * translate^-1
	Mat4 m;
	const Real r[16] = { 1/sx,0,0,0,  0,0,-1/sz,0,  0,1/sy,0,0,  0,0,0,1 };
	for (int i = 0; i < 16; i++) m.m[i] = r[i];
	// translation part: -(R S)^-1 t
	const Vec3 t = m.Transform(Vec3(-tx, -ty, -tz), Real(0.0));
	m.m[12] = t.x; m.m[13] = t.y; m.m[14] = t.z;
	return m;
}

static void TestMat4() {
	const Mat4 m = TRS(1, 2, 3, 2, 2, 1);
	const Mat4 inv = InverseTRS(1, 2, 3, 2, 2, 1);
	const Vec3 p(Real(0.3), -Real(0.4), Real(0.7));
	CHECK(near(inv.Transform(m.Transform(p, Real(1.0)), Real(1.0)), p));
	CHECK(near(m.Transform(Vec3(0, 0, 0), Real(1.0)), Vec3(1, 2, 3)));	// points move
	CHECK(near(m.Transform(Vec3(0, 0, 0), Real(0.0)), Vec3(0, 0, 0)));	// directions do not
	CHECK(near(m.Transform(Vec3(0, 1, 0), Real(0.0)), Vec3(0, 0, 2)));	// y -> z, scaled by 2
}

static void TestGround() {
	Ground g;
	Vec3 p(1, -Real(0.5), 2);
	CHECK(g.Collide(p) && near(p, Vec3(1, 0, 2)));
	Vec3 q(1, Real(0.5), 2);
	CHECK(!g.Collide(q) && near(q, Vec3(1, Real(0.5), 2)));
	g.height = Real(1.0);
	g.friction = Real(0.25);
	Vec3 r(4, Real(0.5), -2);					// moved from (0, 2, 0) to (4, 0.5, -2)
	CHECK(g.Collide(r, Vec3(0, 2, 0)));
	CHECK(near(r, Vec3(3, 1, -Real(1.5))));		// 3/4 of the sideways motion is left
	// arrays
	std::vector<Real> x = { 0, 1, 2 }, y = { -1, 1, -Real(0.1) }, z = { 0, 0, 0 };
	std::vector<int> hit;
	CollideGround(Ground(), x.data(), y.data(), z.data(), nullptr, nullptr, nullptr, 3, [&](std::size_t i) { hit.push_back((int)i); });
	CHECK(hit.size() == 2 && hit[0] == 0 && hit[1] == 2);
	CHECK(y[0] == 0 && y[1] == 1 && y[2] == 0);
}

static void TestEllipsoid() {
	Ellipsoid e;	// unit sphere at the origin
	Vec3 p(Real(0.5), 0, 0);
	CHECK(e.Collide(p) && near(p, Vec3(1, 0, 0)));
	Vec3 q(0, 2, 0);
	CHECK(!e.Collide(q) && near(q, Vec3(0, 2, 0)));
	// an ellipsoid like the demos': at (0, 2, 0), turned, flattened along one axis
	e.transform = TRS(0, 2, 0, 1, 1, Real(0.5));
	e.inverse = InverseTRS(0, 2, 0, 1, 1, Real(0.5));
	Vec3 r(Real(0.1), Real(2.2), Real(0.05));
	CHECK(e.Collide(r));
	CHECK(near(Length(e.inverse.Transform(r, Real(1.0))), Real(1.0)));	// on the surface now
	std::vector<Real> x = { 0, 0 }, y = { 2, 5 }, z = { Real(0.01), 0 };
	int hits = 0;
	CollideEllipsoid(e, x.data(), y.data(), z.data(), 2, [&](std::size_t i) { hits++; CHECK(i == 0); });
	CHECK(hits == 1 && y[1] == 5);
}

static void TestPick() {
	GridDesc d;
	d.nx = 4; d.ny = 4; d.size_u = 4; d.size_v = 4;
	d.origin[0] = 0; d.origin[1] = 0; d.origin[2] = 0;
	const Cloth c = MakeGrid(d);	// particles 1 m apart
	CHECK(PickParticle(c.particles, Vec3(Real(1.1), 0, Real(2.05)), Real(0.5)) == (int)GridIndex(4, 1, 2));
	CHECK(PickParticle(c.particles, Vec3(Real(1.5), 0, Real(1.5)), Real(0.5)) == -1);		// nothing within 0.5
	CHECK(PickParticle(c.particles, Vec3(Real(1.45), 0, Real(1.0)), Real(1.0)) == (int)GridIndex(4, 1, 1));	// the nearer of two
	CHECK(PickParticle(c.particles, Vec3(Real(1.55), 0, Real(1.0)), Real(1.0)) == (int)GridIndex(4, 2, 1));

	// the same particles as x, y, z, w (a GPU buffer)
	std::vector<Real> xyzw;
	for (std::size_t i = 0; i < c.particles.size(); i++) {
		xyzw.push_back(c.particles.x[i]); xyzw.push_back(c.particles.y[i]);
		xyzw.push_back(c.particles.z[i]); xyzw.push_back(Real(1.0));
	}
	const std::size_t n = c.particles.size();
	CHECK(PickParticle(xyzw.data(), 4, n, Vec3(Real(1.1), 0, Real(2.05)), Real(0.5)) == (int)GridIndex(4, 1, 2));
	CHECK(PickParticle(xyzw.data(), 4, n, Vec3(Real(1.5), 0, Real(1.5)), Real(0.5)) == -1);
	CHECK(PickParticle(xyzw.data(), 4, n, Vec3(Real(1.55), 0, Real(1.0)), Real(1.0)) == (int)GridIndex(4, 2, 1));

	// along a ray: the grid lies in y = 0, the camera looks straight down
	Real depth = 0;
	CHECK(PickParticleOnRay(c.particles, Vec3(Real(1.05), 5, Real(2.0)), Vec3(0, -1, 0), Real(0.2), &depth) == (int)GridIndex(4, 1, 2));
	CHECK(depth == Real(5.0));
	CHECK(PickParticleOnRay(c.particles, Vec3(Real(1.5), 5, Real(1.5)), Vec3(0, -1, 0), Real(0.2)) == -1);	// between particles
	CHECK(PickParticleOnRay(c.particles, Vec3(1, -5, 2), Vec3(0, -1, 0), Real(0.2)) == -1);		// grid behind the camera
	// a sliding contact: the part into the surface goes, the part along it
	// is reduced by the friction, the part away from it stays
	{
		const Vec3 up(0, 1, 0);
		const Vec3 a = ContactVelocity(Vec3(2, -3, 0), up, Real(0.25));
		CHECK(near(a.x, Real(1.5)) && a.y == 0 && a.z == 0);
		const Vec3 b = ContactVelocity(Vec3(0, 2, 1), up, Real(0.0));
		CHECK(b.y == 2 && b.z == 1);
		Ellipsoid e;	// the unit sphere, stretched to 2 along x
		e.transform.m[0] = Real(2.0);
		e.inverse.m[0] = Real(0.5);
		const Vec3 top = e.Normal(Vec3(0, 1, 0)), side = e.Normal(Vec3(2, 0, 0));
		CHECK(near(top.y, 1) && near(side.x, 1));
		const Vec3 slope = e.Normal(Vec3(std::sqrt(Real(2.0)), std::sqrt(Real(0.5)), 0));	// x^2/4 + y^2 = 1
		CHECK(near(slope.x, 1 / std::sqrt(Real(5.0))) && near(slope.y, 2 / std::sqrt(Real(5.0))));
	}
	// two particles on the ray: the nearer one
	ParticleData two;
	two.resize(2);
	two.set_position(0, 0, 0, -3); two.set_position(1, 0, 0, -1);
	CHECK(PickParticleOnRay(two, Vec3(0, 0, 0), Vec3(0, 0, -1), Real(0.1)) == 1);
}

static void TestMouse() {
	MouseSpring s;	// ks 200, kd -1, max 100 N
	const Vec3 target(0, 0, 0);
	CHECK(near(s.Force(Vec3(Real(0.1), 0, 0), Vec3(0, 0, 0), target), Vec3(-20, 0, 0)));	// ks * 0.1 towards the mouse
	CHECK(near(s.Force(Vec3(0, 3, 0), Vec3(0, 0, 0), target), Vec3(0, -100, 0)));	// limited to max_force
	CHECK(near(s.Force(Vec3(Real(0.1), 0, 0), Vec3(2, 5, 0), target), Vec3(-22, 0, 0)));	// damping along the spring only
	CHECK(near(s.Force(target, Vec3(1, 1, 1), target), Vec3(0, 0, 0)));
	Vec3 x(3, 0, 4);
	CHECK(ProjectToTarget(x, Vec3(0, 0, 0), 0, 1) && near(x, Vec3(0, 0, 0)));
	x = Vec3(3, 0, 4);
	CHECK(ProjectToTarget(x, Vec3(0, 0, 0), 1, 1) && near(Length(x), 1));
	x = Vec3(3, 0, 4);
	CHECK(ProjectToTarget(x, Vec3(0, 0, 0), 0, Real(0.5)) && near(Length(x), Real(2.5)));
	CHECK(!ProjectToTarget(x = Vec3(0, 0, 0), Vec3(0, 0, 0), 0, 1));
	CHECK(near(MoveTowards(Vec3(0, 0, 0), Vec3(3, 4, 0), 1), Vec3(Real(0.6), Real(0.8), 0)));
	CHECK(near(MoveTowards(Vec3(0, 0, 0), Vec3(Real(0.3), Real(0.4), 0), 1), Vec3(Real(0.3), Real(0.4), 0)));
}

static void TestStepping() {
	FixedTimeStep t(Real(1.0) / 64, 5);	// a step that is exact in binary, so the counts below are exact
	int n = 0;
	while (t.TakeStep()) n++;
	CHECK(n == 1);					// the first frame takes one step
	t.AddTime(2.5 / 64);
	n = 0; while (t.TakeStep()) n++;
	CHECK(n == 2);					// two and a half steps' worth: two steps, half a step left over
	t.AddTime(0.5 / 64);
	n = 0; while (t.TakeStep()) n++;
	CHECK(n == 1);					// the left-over time counts
	t.AddTime(10.0);
	n = 0; while (t.TakeStep()) n++;
	CHECK(n == 5);					// a very slow frame: at most max_steps
	t.Reset();
	n = 0; while (t.TakeStep()) n++;
	CHECK(n == 1);
}

// The springs' rates and explicit Euler's stable step: with the apps' explicit
// Euler (ks 500/500/600, kd -1, 48 substeps of 1/60 s) the cloth of 36 quads
// is stable and that of 37 is not, as the apps show (it blows up within 4
// steps). The rates are those of an independent power iteration (4000 steps).
static void TestStableStep() {
	SpringStiffness k;
	auto rates = [&](int quads) {
		GridDesc g;
		g.nx = g.ny = quads;
		Cloth c = MakeGrid(g);
		c.Pin(0);
		c.Pin(quads);
		return MaxSpringRates(c.particles, MakeSprings(c, k));
	};
	const SpringRates r20 = rates(20), r36 = rates(36), r37 = rates(37);
	CHECK(std::fabs(r20.damping / 1920 - 1) < 0.01);
	CHECK(std::fabs(std::sqrt(r20.stiffness) / 1022 - 1) < 0.01);
	const Real h = Real(1) / 60 / 48;
	CHECK(h < ExplicitStableStep(r36));
	CHECK(h > ExplicitStableStep(r37));
	// Verlet: 2 / w undamped, 2 / d without stiffness, in between both
	SpringRates spring = { 0, 100 }, drag = { 50, 0 };
	CHECK(std::fabs(VerletStableStep(spring) - Real(0.2)) < Real(1e-6));
	CHECK(std::fabs(VerletStableStep(drag) - Real(0.04)) < Real(1e-6));
	SpringRates both = { 50, 100 };
	CHECK(VerletStableStep(both) < VerletStableStep(drag) && VerletStableStep(both) > 0);
}

// GridImplicitEuler (the GPU's form: grid neighbours, matrix-free, the
// paper's conjugate gradients) solves the same system as ImplicitEuler: one
// step from a stretched, moving cloth, both converged, same velocities
static void TestGridImplicit() {
	GridDesc g;
	g.nx = g.ny = 10;
	Cloth a = MakeGrid(g), b = MakeGrid(g);
	for (Cloth* c : { &a, &b }) {
		c->Pin(0);
		c->Pin(10);
		ParticleData& p = c->particles;
		for (std::size_t i = 0; i < p.size(); i++) {		// stretched and moving
			p.x[i] *= Real(1.05);
			p.y[i] += Real(0.02) * std::sin(Real(i));
			if (p.inv_mass[i] != 0) p.set_velocity(i, std::cos(Real(i)), 0, std::sin(Real(2 * i)));
		}
	}
	GridImplicitEuler grid;
	grid.Init(a.particles, 10, Real(0.4));		// GridDesc: 4 m, 10 quads
	grid.iterations = 300;
	grid.tolerance = Real(1e-7);
	grid.strain_limit = false;
	MouseDrag mouse;
	mouse.index = 60;
	mouse.target = Vec3(1, 6, 1);
	mouse.spring = grid.mouse;
	const Real h = Real(1) / 120;
	grid.Step(a.particles, h, mouse.index, mouse.target, [](Real*, Real*, Real*, std::size_t) {});
	const std::vector<Spring> springs = MakeSprings(MakeGrid(g), grid.stiffness);		// at rest
	Vec3Array f;
	ComputeForces(b.particles, springs, grid.forces, mouse, f);
	ImplicitEuler ie;
	ie.tolerance = Real(1e-7);
	ie.max_iterations = 300;
	ie.Step(b.particles, springs, f, mouse, h);
	Real worst = 0, size = 0;
	for (std::size_t i = 0; i < a.particles.size(); i++) {
		const Vec3 va(a.particles.vx[i], a.particles.vy[i], a.particles.vz[i]);
		const Vec3 vb(b.particles.vx[i], b.particles.vy[i], b.particles.vz[i]);
		worst = std::max(worst, Length(va - vb));
		size = std::max(size, Length(vb));
	}
	CHECK(worst < (sizeof(Real) == 4 ? Real(1e-3) : Real(1e-9)) * size);		// 1e-14 in double
}

int main() {
	TestMat4();
	TestGround();
	TestEllipsoid();
	TestPick();
	TestMouse();
	TestStepping();
	TestStableStep();
	TestGridImplicit();
	std::printf("test_interaction: %d checks, %d failed\n", checks, failures);
	return failures ? 1 : 0;
}
