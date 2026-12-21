// Last modified: 21 December 2026
// test_contact_scenes: the contact benchmark scenes (opencloth/contact_scenes.h,
// #64): how they are built, the sphere's spin, the held edges' twist, their
// contacts, and a short run of each with PBD and self-collision. Run by
// ctest, or on its own; prints each failed check and returns 1 if any failed.
#include "opencloth/ccd.h"
#include "opencloth/contact_scenes.h"
#include "opencloth/pbd.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

using namespace opencloth;

static int failures = 0, checks = 0;
#define CHECK(cond) do { checks++; if (!(cond)) { failures++; \
	std::printf("%s:%d: check failed: %s\n", __FILE__, __LINE__, #cond); } } while (0)
static bool near(Real a, Real b, Real tol) { return std::fabs(a - b) <= tol; }
static bool near(const Vec3& a, const Vec3& b, Real tol) { return near(a.x, b.x, tol) && near(a.y, b.y, tol) && near(a.z, b.z, tol); }

static Points At(const ParticleData& p) { return Points{ p.x.data(), p.y.data(), p.z.data() }; }

// every scene: the cloth, the obstacles, nothing touching or crossing at the start
static void TestBuild() {
	for (int k = 1; k <= kNumContactScenes; k++) {
		const ContactScene s = MakeContactScene(k, 20);
		const ParticleData& p = s.cloth.particles;
		CHECK(s.kind == k && p.size() == (k == 3 ? 41u * 11u : k == 5 ? 3u * 21u * 21u : 21u * 21u));		// the ribbon: 40 x 10 quads; three layers
		CHECK(s.layers == (k == 5 ? 3 : 1));
		CHECK(s.duration > 0 && s.friction > 0 && s.ground.friction == s.friction);
		CHECK(s.sphere == (k <= 2 || k == 5));
		CHECK(s.funnel.triangles.empty() == (k != 4));
		std::size_t pinned = 0;
		for (std::size_t i = 0; i < p.size(); i++) pinned += p.inv_mass[i] == 0 ? 1 : 0;
		CHECK(pinned == (k == 3 ? 22u : k == 4 ? 1u : 0u));		// the ribbon's ends, the funnel's middle
		CHECK(s.held.size() == pinned);
		std::vector<Contact> c;
		s.FindContacts(At(p), nullptr, p.size(), 0, c);
		CHECK(c.empty());
		CHECK(CountIntersections(MakeCollisionMesh(s.cloth), At(p)) == 0);
	}
	CHECK(MakeContactScene(0).kind == 1 && MakeContactScene(9).kind == kNumContactScenes);
	// the softer cloth: bending and shear scaled, stretch kept
	{
		const ContactScene s = MakeContactScene(1);
		SpringStiffness k;
		s.Soften(k);
		const SpringStiffness d;
		CHECK(near(k.ks_bend, d.ks_bend * s.bend_scale, Real(1e-4)) && near(k.kd_bend, d.kd_bend * s.bend_scale, Real(1e-6)));
		CHECK(near(k.ks_shear, d.ks_shear * s.shear_scale, Real(1e-4)) && k.ks_struct == d.ks_struct && k.kd_struct == d.kd_struct);
		CHECK(s.bend_scale < 1 && s.shear_scale < 1);
	}
	// the layers: each 6 cm above the one below and turned 15 degrees from it
	{
		const ContactScene s = MakeContactScene(5, 20);
		const ParticleData& p = s.cloth.particles;
		for (int l = 0; l < 3; l++) {
			const std::size_t a = std::size_t(l) * 441, b = a + 1;		// the first two particles of the layer's first row
			const Real angle = std::atan2(p.z[b] - p.z[a], p.x[b] - p.x[a]);
			CHECK(near(angle, Real(l) * Real(3.14159265358979) / 12, Real(1e-5)));
			CHECK(near(p.y[a], Real(0.9) + Real(0.06) * Real(l), Real(1e-5)));
			Real cx = 0, cz = 0;		// centred over the sphere
			for (std::size_t i = a; i < a + 441; i++) { cx += p.x[i]; cz += p.z[i]; }
			CHECK(near(cx / 441, 0, Real(1e-4)) && near(cz / 441, 0, Real(1e-4)));
		}
		CHECK(s.cloth.num_triangles() == 3 * 800u && s.spin_from == Real(1.5));
	}
	// the funnel: rings of 'around' vertices, two triangles per quad
	const TriangleMesh f = FunnelMesh(1, 2, Real(0.2), 1, 16, 3);
	CHECK(f.vertices.size() == 64 && f.num_triangles() == 96);
	CHECK(near(f.vertices[0], Vec3(1, 2, 0), Real(1e-5)) && near(Length(Vec3(f.vertices[63].x, 0, f.vertices[63].z)), Real(0.2), Real(1e-5)));
	// its triangles face out of the cone (away from the axis)
	for (std::size_t t = 0; t < f.num_triangles(); t++) {
		const Vec3 a = f.vertices[f.triangles[3 * t]], b = f.vertices[f.triangles[3 * t + 1]], c = f.vertices[f.triangles[3 * t + 2]];
		const Vec3 n = Cross(b - a, c - a), mid = (a + b + c) / Real(3.0);
		CHECK(Dot(n, Vec3(mid.x, 0, mid.z)) > 0);
	}
}

// the sphere spins up over a second from spin_from; its angle is the integral
// of its spin, and its surface moves counter-clockwise seen from above
static void TestSpin() {
	const ContactScene s = MakeContactScene(2);
	CHECK(s.SphereSpin(s.spin_from) == 0 && s.SphereAngle(s.spin_from) == 0);
	CHECK(near(s.SphereSpin(s.spin_from + Real(0.5)), s.spin / 2, Real(1e-5)));
	CHECK(near(s.SphereSpin(s.spin_from + 3), s.spin, Real(1e-5)));
	const Real dt = Real(1e-3);
	for (Real t : { Real(0.5), Real(1.3), Real(1.9), Real(2.5), Real(6.0) })
		CHECK(near((s.SphereAngle(t + dt) - s.SphereAngle(t - dt)) / (2 * dt), s.SphereSpin(t), Real(2e-3)));
	const Vec3 east = s.centre + Vec3(s.radius, 0, 0), north = s.centre + Vec3(0, 0, -s.radius);
	CHECK(near(s.SphereVelocity(east, 5), Vec3(0, 0, -s.spin * s.radius), Real(1e-5)));
	CHECK(near(s.SphereVelocity(north, 5), Vec3(-s.spin * s.radius, 0, 0), Real(1e-5)));
	CHECK(near(s.SphereVelocity(s.centre + Vec3(0, s.radius, 0), 5), Vec3(0, 0, 0), Real(1e-6)));
}

// the held edges: where they start at time 0, turned the opposite ways about
// the axis, where they are; the velocity MoveHeld gives is their rate
static void TestTwist() {
	const ContactScene s = MakeContactScene(3, 10);
	for (std::size_t k = 0; k < s.held.size(); k++)
		CHECK(near(s.HeldPosition(k, 0), s.held_start[k], Real(1e-5)));
	// at the end each end has turned half a turn: mirrored across the axis
	const Real half = s.duration;
	for (std::size_t k = 0; k < s.held.size(); k++) {
		const Vec3 a = s.held_start[k] - s.axis_point, b = s.HeldPosition(k, half) - s.axis_point;
		const Real side = a.x < 0 ? -1 : 1;
		CHECK(near(b, Vec3(a.x - side * s.squeeze * half, -a.y, -a.z), Real(1e-4)));
	}
	// the ends stay 1 m apart: they turn where they are
	CHECK(s.squeeze == 0 && near(s.HeldPosition(1, s.duration).x - s.HeldPosition(0, s.duration).x, Real(1.0), Real(1e-4)));
	// the two ends turn opposite ways: a quarter turn in 4 s, up on one side, down on the other
	const Vec3 left = s.HeldPosition(0, 4) - s.axis_point, right = s.HeldPosition(1, 4) - s.axis_point;
	CHECK(near(left.y, -right.y, Real(1e-4)) && std::fabs(left.y) > Real(0.1));
	ContactScene moved = s;
	const Real t = Real(3.0), dt = Real(1e-3);
	moved.MoveHeld(t, moved.cloth.particles);
	const ParticleData& p = moved.cloth.particles;
	for (std::size_t k = 0; k < s.held.size(); k++) {
		const std::uint32_t i = s.held[k];
		CHECK(near(Vec3(p.x[i], p.y[i], p.z[i]), s.HeldPosition(k, t), Real(1e-6)));
		const Vec3 v = (s.HeldPosition(k, t + dt) - s.HeldPosition(k, t - dt)) / (2 * dt);
		CHECK(near(Vec3(p.vx[i], p.vy[i], p.vz[i]), v, Real(1e-3)));
	}
	// HoldAt: the held particles where they are at 3.5 s, the others untouched
	std::vector<Real> x(p.x), y(p.y), z(p.z);
	s.HoldAt(Real(3.5), x.data(), y.data(), z.data());
	for (std::size_t k = 0; k < s.held.size(); k++) {
		const std::uint32_t i = s.held[k];
		CHECK(near(Vec3(x[i], y[i], z[i]), s.HeldPosition(k, Real(3.5)), Real(1e-6)));
	}
	CHECK(x[2] == p.x[2] && y[2] == p.y[2] && z[2] == p.z[2]);
}

// the obstacles' contacts: the ground, the sphere (off by the offset, moving
// with its surface), the funnel (also a path that crossed its wall)
static void TestContacts() {
	const ContactScene s = MakeContactScene(2);
	const Real x[3] = { Real(0.3), 0, Real(0.1) }, y[3] = { Real(0.35), -Real(0.1), Real(-0.05) }, z[3] = { 0, 2, 0 };
	std::vector<Contact> c;
	s.FindContacts(Points{ x, y, z }, nullptr, 3, 4, c);
	// particle 0 inside the sphere; 1 under the ground; 2 under the ground, then
	// the sphere's from where the ground put it (it is on the sphere's surface)
	CHECK(c.size() == 4);
	CHECK(c[0].i[0] == 0 && near(c[0].target, s.centre + (s.radius + s.offset) * Vec3(1, 0, 0), Real(1e-5)));
	CHECK(near(c[0].n, Vec3(1, 0, 0), Real(1e-5)) && near(c[0].friction, s.friction, Real(1e-6)));
	CHECK(near(c[0].velocity, s.SphereVelocity(c[0].target, 4), Real(1e-5)) && Length(c[0].velocity) > 0);
	CHECK(c[1].i[0] == 1 && near(c[1].target, Vec3(0, 0, 2), Real(1e-6)) && near(c[1].n, Vec3(0, 1, 0), Real(1e-6)));
	CHECK(c[2].i[0] == 2 && near(c[2].target.y, 0, Real(1e-6)) && c[3].i[0] == 2);
	CHECK(near(Length(c[3].target - s.centre), s.radius + s.offset, Real(1e-5)));

	const ContactScene f = MakeContactScene(4);
	// a point on the funnel's wall halfway down, at angle 0: radius 0.525 at y 1.15
	const Real r = Real(0.525), wall_y = Real(1.15);
	const Real x0[1] = { r - Real(0.05) }, y0[1] = { wall_y }, z0[1] = { 0 };		// inside the funnel
	const Real x1[1] = { r + Real(0.015) }, y1[1] = { wall_y }, z1[1] = { 0 };		// through the wall in one step
	c.clear();
	f.FindContacts(Points{ x1, y1, z1 }, nullptr, 1, 0, c);
	CHECK(c.size() == 1);		// within the offset of the wall, from either side
	c.clear();
	const Real x2[1] = { r + Real(0.06) };
	f.FindContacts(Points{ x2, y1, z1 }, nullptr, 1, 0, c);
	CHECK(c.empty());
	c.clear();
	const Points start{ x0, y0, z0 };
	f.FindContacts(Points{ x1, y1, z1 }, &start, 1, 0, c);
	CHECK(c.size() == 1 && c[0].n.x < 0);		// back to the inside it came from
	const Real xf[1] = { 0 }, yf[1] = { Real(1.15) }, zf[1] = { 0 };
	c.clear();
	f.FindContacts(Points{ xf, yf, zf }, nullptr, 1, 0, c);
	CHECK(c.empty());		// the funnel's axis is free

	// the funnel's middle particle: pulled down at 0.3 m/s, 1.65 m in all
	const std::uint32_t mid = f.held[0];
	CHECK(f.held.size() == 1 && near(f.held_start[0], Vec3(0, 2, 0), Real(1e-5)));
	CHECK(near(f.HeldPosition(0, 1), Vec3(0, Real(1.7), 0), Real(1e-5)));
	CHECK(near(f.HeldPosition(0, 6), Vec3(0, Real(0.35), 0), Real(1e-5)) && near(f.HeldPosition(0, 7), Vec3(0, Real(0.35), 0), Real(1e-5)));
	ContactScene g = f;
	g.MoveHeld(Real(5.4), g.cloth.particles);
	ParticleData& q = g.cloth.particles;
	CHECK(near(q.vy[mid], -Real(0.3), Real(1e-6)));
	CHECK(near(f.Pulled(Real(5.4)), Real(1.62), Real(1e-5)) && near(f.Pulled(Real(5.6)), Real(1.65), Real(1e-6)));
	g.MoveHeld(Real(6.5), q);
	CHECK(q.vy[mid] == 0 && near(q.y[mid], Real(0.35), Real(1e-5)));
}

// two seconds of each scene with PBD and self-collision, as the apps step it:
// finite, no crossings, off the obstacles
static void TestRun() {
	const Real h = Real(1.0) / Real(60.0);
	for (int k = 1; k <= kNumContactScenes; k++) {
		ContactScene s = MakeContactScene(k, 12);
		Cloth& cloth = s.cloth;
		ParticleData& p = cloth.particles;
		PbdSolver solver;
		solver.Init(cloth, 1, Real(0.5) * s.bend_scale);		// the scene's softer cloth
		SelfCollision self;
		self.Init(cloth);
		self.max_correction = Real(0.5) * p.distance(0, 1);
		std::vector<Contact> contacts;
		Real time = 0;
		std::size_t crossings = 0;
		for (int frame = 0; frame < 120; frame++, time += h) {
			solver.Predict(p, h);
			solver.Project(p, PbdMouse(), s.ground);
			Vec3Array& q = solver.predicted;
			const Points start = At(p);
			s.HoldAt(time + h, q.x.data(), q.y.data(), q.z.data());
			contacts.clear();
			s.FindContacts(Points{ q.x.data(), q.y.data(), q.z.data() }, &start, p.size(), time, contacts);
			for (const Contact& c : contacts) {
				ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
				ApplyContactPositionFriction(c, start, h, q.x.data(), q.y.data(), q.z.data());
			}
			self.Resolve(start, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
			solver.Finish(p, h);
			crossings += CountIntersections(self.mesh(), At(p));
		}
		const ContactScene fresh = MakeContactScene(k, 12);
		Real moved = 0;
		bool finite = true;
		Real lowest = 1, nearest = 1;
		for (std::size_t i = 0; i < p.size(); i++) {
			finite &= std::isfinite(p.x[i]) && std::isfinite(p.y[i]) && std::isfinite(p.z[i]);
			lowest = std::min(lowest, p.y[i]);
			if (s.sphere) nearest = std::min(nearest, Length(Vec3(p.x[i], p.y[i], p.z[i]) - s.centre) - s.radius);
			const ParticleData& p0 = fresh.cloth.particles;
			moved = std::max(moved, Length(Vec3(p.x[i] - p0.x[i], p.y[i] - p0.y[i], p.z[i] - p0.z[i])));
		}
		std::printf("scene %d (%s): %zu crossings over 2 s, lowest %.4f m, nearest the sphere %.4f m\n", k, ContactSceneName(k), crossings,
		            double(lowest), double(nearest));
		// the self-collision, which pushes folds and layers apart after the
		// obstacles' contacts, can push the cloth back into the obstacles: up
		// to 6 mm into the ground where the rotating sphere's cloth folds onto
		// itself, up to 4 cm under the three layers (bench_solvers part E
		// measures how deep; for #34 and #36)
		const Real into = k == 5 ? Real(0.05) : Real(0.01);
		CHECK(finite && lowest > -into && nearest > -into);
		CHECK(crossings == 0);
		CHECK(moved > Real(0.15));		// it fell, or (the ribbon) turned
	}
}

int main() {
	TestBuild();
	TestSpin();
	TestTwist();
	TestContacts();
	TestRun();
	std::printf("test_contact_scenes: %d checks, %d failed\n", checks, failures);
	return failures ? 1 : 0;
}
