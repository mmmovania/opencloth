// Last modified: 15 December 2026
// test_interaction: the colliders, picking, the mouse spring and fixed time
// stepping. Run by ctest, or on its own; prints each failed check and returns 1
// if any failed.
#include "opencloth/cloth.h"
#include "opencloth/colliders.h"
#include "opencloth/interaction.h"
#include "opencloth/stepping.h"

#include <cmath>
#include <cstdio>
#include <vector>

using namespace opencloth;

static int failures = 0, checks = 0;
#define CHECK(cond) do { checks++; if (!(cond)) { failures++; \
	std::printf("%s:%d: check failed: %s\n", __FILE__, __LINE__, #cond); } } while (0)
static bool near(float a, float b, float tol = 1e-5f) { return std::fabs(a - b) <= tol * (1.0f + std::fabs(b)); }
static bool near(const Vec3& a, const Vec3& b, float tol = 1e-5f) { return near(a.x, b.x, tol) && near(a.y, b.y, tol) && near(a.z, b.z, tol); }

// translation, then rotation by 90 degrees about x, then scale: the order of
// glm::translate / rotate / scale in the demos
static Mat4 TRS(float tx, float ty, float tz, float sx, float sy, float sz) {
	Mat4 m;	// rotation about x by 90 degrees: y -> z, z -> -y
	const float r[16] = { sx,0,0,0,  0,0,sy,0,  0,-sz,0,0,  tx,ty,tz,1 };
	for (int i = 0; i < 16; i++) m.m[i] = r[i];
	return m;
}
static Mat4 InverseTRS(float tx, float ty, float tz, float sx, float sy, float sz) {
	// inverse: scale^-1 * rotation^T * translate^-1
	Mat4 m;
	const float r[16] = { 1/sx,0,0,0,  0,0,-1/sz,0,  0,1/sy,0,0,  0,0,0,1 };
	for (int i = 0; i < 16; i++) m.m[i] = r[i];
	// translation part: -(R S)^-1 t
	const Vec3 t = m.Transform(Vec3(-tx, -ty, -tz), 0.0f);
	m.m[12] = t.x; m.m[13] = t.y; m.m[14] = t.z;
	return m;
}

static void TestMat4() {
	const Mat4 m = TRS(1, 2, 3, 2, 2, 1);
	const Mat4 inv = InverseTRS(1, 2, 3, 2, 2, 1);
	const Vec3 p(0.3f, -0.4f, 0.7f);
	CHECK(near(inv.Transform(m.Transform(p, 1.0f), 1.0f), p));
	CHECK(near(m.Transform(Vec3(0, 0, 0), 1.0f), Vec3(1, 2, 3)));	// points move
	CHECK(near(m.Transform(Vec3(0, 0, 0), 0.0f), Vec3(0, 0, 0)));	// directions do not
	CHECK(near(m.Transform(Vec3(0, 1, 0), 0.0f), Vec3(0, 0, 2)));	// y -> z, scaled by 2
}

static void TestGround() {
	Ground g;
	Vec3 p(1, -0.5f, 2);
	CHECK(g.Collide(p) && near(p, Vec3(1, 0, 2)));
	Vec3 q(1, 0.5f, 2);
	CHECK(!g.Collide(q) && near(q, Vec3(1, 0.5f, 2)));
	g.height = 1.0f;
	g.friction = 0.25f;
	Vec3 r(4, 0.5f, -2);					// moved from (0, 2, 0) to (4, 0.5, -2)
	CHECK(g.Collide(r, Vec3(0, 2, 0)));
	CHECK(near(r, Vec3(3, 1, -1.5f)));		// 3/4 of the sideways motion is left
	// arrays
	std::vector<float> x = { 0, 1, 2 }, y = { -1, 1, -0.1f }, z = { 0, 0, 0 };
	std::vector<int> hit;
	CollideGround(Ground(), x.data(), y.data(), z.data(), nullptr, nullptr, nullptr, 3, [&](std::size_t i) { hit.push_back((int)i); });
	CHECK(hit.size() == 2 && hit[0] == 0 && hit[1] == 2);
	CHECK(y[0] == 0 && y[1] == 1 && y[2] == 0);
}

static void TestEllipsoid() {
	Ellipsoid e;	// unit sphere at the origin
	Vec3 p(0.5f, 0, 0);
	CHECK(e.Collide(p) && near(p, Vec3(1, 0, 0)));
	Vec3 q(0, 2, 0);
	CHECK(!e.Collide(q) && near(q, Vec3(0, 2, 0)));
	// an ellipsoid like the demos': at (0, 2, 0), turned, flattened along one axis
	e.transform = TRS(0, 2, 0, 1, 1, 0.5f);
	e.inverse = InverseTRS(0, 2, 0, 1, 1, 0.5f);
	Vec3 r(0.1f, 2.2f, 0.05f);
	CHECK(e.Collide(r));
	CHECK(near(Length(e.inverse.Transform(r, 1.0f)), 1.0f));	// on the surface now
	std::vector<float> x = { 0, 0 }, y = { 2, 5 }, z = { 0.01f, 0 };
	int hits = 0;
	CollideEllipsoid(e, x.data(), y.data(), z.data(), 2, [&](std::size_t i) { hits++; CHECK(i == 0); });
	CHECK(hits == 1 && y[1] == 5);
}

static void TestPick() {
	GridDesc d;
	d.nx = 4; d.ny = 4; d.size_u = 4; d.size_v = 4;
	d.origin[0] = 0; d.origin[1] = 0; d.origin[2] = 0;
	const Cloth c = MakeGrid(d);	// particles 1 m apart
	CHECK(PickParticle(c.particles, Vec3(1.1f, 0, 2.05f), 0.5f) == (int)GridIndex(4, 1, 2));
	CHECK(PickParticle(c.particles, Vec3(1.5f, 0, 1.5f), 0.5f) == -1);		// nothing within 0.5
	CHECK(PickParticle(c.particles, Vec3(1.45f, 0, 1.0f), 1.0f) == (int)GridIndex(4, 1, 1));	// the nearer of two
	CHECK(PickParticle(c.particles, Vec3(1.55f, 0, 1.0f), 1.0f) == (int)GridIndex(4, 2, 1));

	// the same particles as x, y, z, w (a GPU buffer)
	std::vector<float> xyzw;
	for (std::size_t i = 0; i < c.particles.size(); i++) {
		xyzw.push_back(c.particles.x[i]); xyzw.push_back(c.particles.y[i]);
		xyzw.push_back(c.particles.z[i]); xyzw.push_back(1.0f);
	}
	const std::size_t n = c.particles.size();
	CHECK(PickParticle(xyzw.data(), 4, n, Vec3(1.1f, 0, 2.05f), 0.5f) == (int)GridIndex(4, 1, 2));
	CHECK(PickParticle(xyzw.data(), 4, n, Vec3(1.5f, 0, 1.5f), 0.5f) == -1);
	CHECK(PickParticle(xyzw.data(), 4, n, Vec3(1.55f, 0, 1.0f), 1.0f) == (int)GridIndex(4, 2, 1));

	// along a ray: the grid lies in y = 0, the camera looks straight down
	float depth = 0;
	CHECK(PickParticleOnRay(c.particles, Vec3(1.05f, 5, 2.0f), Vec3(0, -1, 0), 0.2f, &depth) == (int)GridIndex(4, 1, 2));
	CHECK(depth == 5.0f);
	CHECK(PickParticleOnRay(c.particles, Vec3(1.5f, 5, 1.5f), Vec3(0, -1, 0), 0.2f) == -1);	// between particles
	CHECK(PickParticleOnRay(c.particles, Vec3(1, -5, 2), Vec3(0, -1, 0), 0.2f) == -1);		// grid behind the camera
	// a sliding contact: the part into the surface goes, the part along it
	// is reduced by the friction, the part away from it stays
	{
		const Vec3 up(0, 1, 0);
		const Vec3 a = ContactVelocity(Vec3(2, -3, 0), up, 0.25f);
		CHECK(near(a.x, 1.5f) && a.y == 0 && a.z == 0);
		const Vec3 b = ContactVelocity(Vec3(0, 2, 1), up, 0.0f);
		CHECK(b.y == 2 && b.z == 1);
		Ellipsoid e;	// the unit sphere, stretched to 2 along x
		e.transform.m[0] = 2.0f;
		e.inverse.m[0] = 0.5f;
		const Vec3 top = e.Normal(Vec3(0, 1, 0)), side = e.Normal(Vec3(2, 0, 0));
		CHECK(near(top.y, 1) && near(side.x, 1));
		const Vec3 slope = e.Normal(Vec3(std::sqrt(2.0f), std::sqrt(0.5f), 0));	// x^2/4 + y^2 = 1
		CHECK(near(slope.x, 1 / std::sqrt(5.0f)) && near(slope.y, 2 / std::sqrt(5.0f)));
	}
	// two particles on the ray: the nearer one
	ParticleData two;
	two.resize(2);
	two.set_position(0, 0, 0, -3); two.set_position(1, 0, 0, -1);
	CHECK(PickParticleOnRay(two, Vec3(0, 0, 0), Vec3(0, 0, -1), 0.1f) == 1);
}

static void TestMouse() {
	MouseSpring s;	// ks 200, kd -1, max 100 N
	const Vec3 target(0, 0, 0);
	CHECK(near(s.Force(Vec3(0.1f, 0, 0), Vec3(0, 0, 0), target), Vec3(-20, 0, 0)));	// ks * 0.1 towards the mouse
	CHECK(near(s.Force(Vec3(0, 3, 0), Vec3(0, 0, 0), target), Vec3(0, -100, 0)));	// limited to max_force
	CHECK(near(s.Force(Vec3(0.1f, 0, 0), Vec3(2, 5, 0), target), Vec3(-22, 0, 0)));	// damping along the spring only
	CHECK(near(s.Force(target, Vec3(1, 1, 1), target), Vec3(0, 0, 0)));
	Vec3 x(3, 0, 4);
	CHECK(ProjectToTarget(x, Vec3(0, 0, 0), 0, 1) && near(x, Vec3(0, 0, 0)));
	x = Vec3(3, 0, 4);
	CHECK(ProjectToTarget(x, Vec3(0, 0, 0), 1, 1) && near(Length(x), 1));
	x = Vec3(3, 0, 4);
	CHECK(ProjectToTarget(x, Vec3(0, 0, 0), 0, 0.5f) && near(Length(x), 2.5f));
	CHECK(!ProjectToTarget(x = Vec3(0, 0, 0), Vec3(0, 0, 0), 0, 1));
	CHECK(near(MoveTowards(Vec3(0, 0, 0), Vec3(3, 4, 0), 1), Vec3(0.6f, 0.8f, 0)));
	CHECK(near(MoveTowards(Vec3(0, 0, 0), Vec3(0.3f, 0.4f, 0), 1), Vec3(0.3f, 0.4f, 0)));
}

static void TestStepping() {
	FixedTimeStep t(1.0f / 64, 5);	// a step that is exact in binary, so the counts below are exact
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

int main() {
	TestMat4();
	TestGround();
	TestEllipsoid();
	TestPick();
	TestMouse();
	TestStepping();
	std::printf("test_interaction: %d checks, %d failed\n", checks, failures);
	return failures ? 1 : 0;
}
