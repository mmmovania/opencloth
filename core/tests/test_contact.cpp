// Last modified: 16 December 2026
// test_contact: the common contact representation (opencloth/contact.h, #29)
// and the narrow phase (opencloth/proximity.h, #27). Run by ctest, or on its
// own; prints each failed check and returns 1 if any failed.
#include "opencloth/colliders.h"
#include "opencloth/contact.h"
#include "opencloth/proximity.h"

#include <cmath>
#include <cstdio>
#include <vector>

using namespace opencloth;

static int failures = 0, checks = 0;
#define CHECK(cond) do { checks++; if (!(cond)) { failures++; \
	std::printf("%s:%d: check failed: %s\n", __FILE__, __LINE__, #cond); } } while (0)
static const Real kTol = sizeof(Real) == 4 ? Real(1e-5) : Real(1e-12);
static bool near(Real a, Real b, Real tol = kTol) { return std::fabs(a - b) <= tol * (Real(1.0) + std::fabs(b)); }
static bool near(const Vec3& a, const Vec3& b, Real tol = kTol) { return near(a.x, b.x, tol) && near(a.y, b.y, tol) && near(a.z, b.z, tol); }

// a few particles in structure-of-arrays form
struct Particles {
	std::vector<Real> x, y, z, vx, vy, vz, inv_mass;
	int Add(const Vec3& p, Real inv_m = 1, const Vec3& v = Vec3(0, 0, 0)) {
		x.push_back(p.x); y.push_back(p.y); z.push_back(p.z);
		vx.push_back(v.x); vy.push_back(v.y); vz.push_back(v.z);
		inv_mass.push_back(inv_m);
		return int(x.size()) - 1;
	}
	Points P() const { return Points{ x.data(), y.data(), z.data() }; }
	Vec3 X(int i) const { return Vec3(x[i], y[i], z[i]); }
	Vec3 V(int i) const { return Vec3(vx[i], vy[i], vz[i]); }
	Real Separation(const Contact& c) const {
		Vec3 s(0, 0, 0);
		for (int k = 0; k < c.count; k++) s += c.w[k] * X(c.i[k]);
		return Dot(c.n, s);
	}
	Vec3 Momentum(const Contact& c) const {
		Vec3 m(0, 0, 0);
		for (int k = 0; k < c.count; k++) m += V(c.i[k]) / inv_mass[c.i[k]];
		return m;
	}
};

static Ellipsoid UnitSphereAt(const Vec3& centre, Real radius) {
	Ellipsoid e;
	for (int k = 0; k < 16; k++) e.transform.m[k] = e.inverse.m[k] = (k % 5 == 0) ? Real(1) : Real(0);
	e.transform.m[12] = centre.x; e.transform.m[13] = centre.y; e.transform.m[14] = centre.z;
	e.inverse.m[12] = -centre.x; e.inverse.m[13] = -centre.y; e.inverse.m[14] = -centre.z;
	e.radius = radius;
	return e;
}

// obstacles: the same positions as the colliders, the velocity of ContactVelocity
static void TestObstacles() {
	const Ellipsoid e = UnitSphereAt(Vec3(0, 2, 0), Real(1.05));
	Particles p;
	p.Add(Vec3(Real(0.3), Real(2.5), Real(0.1)), 1, Vec3(0, -2, 1));		// inside the sphere
	p.Add(Vec3(Real(3), Real(-0.2), 0), 1, Vec3(1, -3, 0));					// under the ground
	p.Add(Vec3(Real(3), 5, 0));												// free
	std::vector<Contact> contacts;
	FindObstacleContacts(Ground(), &e, Real(0.2), false, p.P(), 3, contacts);
	CHECK(contacts.size() == 2);
	if (contacts.size() != 2) return;
	Vec3 pushed = p.X(0);
	e.Collide(pushed);
	CHECK(contacts[0].i[0] == 0 && contacts[1].i[0] == 1);		// in particle order
	CHECK(contacts[0].target.x == pushed.x && contacts[0].target.y == pushed.y && contacts[0].target.z == pushed.z);
	CHECK(near(contacts[0].n, e.Normal(pushed)));
	CHECK(contacts[0].distance < 0);
	CHECK(near(contacts[1].target, Vec3(3, 0, 0)) && near(contacts[1].n, Vec3(0, 1, 0)));
	for (const Contact& c : contacts) {
		ApplyContactPosition(c, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data());
		ApplyContactVelocity(c, p.vx.data(), p.vy.data(), p.vz.data(), p.inv_mass.data());
	}
	CHECK(near(p.X(0), pushed) && near(p.y[1], 0));
	CHECK(near(p.V(0), ContactVelocity(Vec3(0, -2, 1), e.Normal(pushed), Real(0.2))));
	CHECK(near(p.V(1), Vec3(1, 0, 0)));		// the ground: no velocity into it, frictionless
	// 'stop' (the 0.1 demos): the velocity becomes the obstacle's
	Contact c = contacts[0];
	c.stop = true;
	c.velocity = Vec3(0, 1, 0);
	ApplyContactVelocity(c, p.vx.data(), p.vy.data(), p.vz.data(), p.inv_mass.data());
	CHECK(near(p.V(0), Vec3(0, 1, 0)));
	// Verlet, in displacements: x_last = x - ContactVelocity(x - x_last, n, friction)
	std::vector<Real> lx = { p.x[0] - Real(0.1) }, ly = { p.y[0] + Real(0.2) }, lz = { p.z[0] };
	Contact v = contacts[0];
	const Vec3 d = ContactVelocity(Vec3(Real(0.1), Real(-0.2), 0), v.n, v.friction);
	ApplyContactVerlet(v, p.P(), lx.data(), ly.data(), lz.data(), p.inv_mass.data(), Real(0.01));
	CHECK(near(Vec3(lx[0], ly[0], lz[0]), p.X(0) - d));
}

// position friction: a particle on a spinning obstacle is carried along
static void TestPositionFriction() {
	const Ellipsoid e = UnitSphereAt(Vec3(0, 0, 0), 1);
	// pushed out by 1 cm, it slid 5 mm against the surface (moving along z at
	// 0.2 m/s): less than friction x 1 cm, so it sticks and moves with the surface
	Particles p;
	p.Add(Vec3(0, Real(0.99), 0));
	std::vector<Real> sx = { Real(0.005) }, sy = { Real(1.0) }, sz = { 0 };
	Contact c;
	CHECK(EllipsoidContact(e, 0, p.X(0), Real(1), false, c));
	CHECK(near(c.distance, -Real(0.01), Real(1e-6)));
	c.velocity = Vec3(0, 0, Real(0.2));
	ApplyContactPosition(c, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data());
	ApplyContactPositionFriction(c, Points{ sx.data(), sy.data(), sz.data() }, Real(0.01), p.x.data(), p.y.data(), p.z.data());
	CHECK(near(p.X(0), Vec3(Real(0.005), 1, Real(0.002)), Real(1e-6)));
	// it slid 10 cm: friction 0.5 takes back 0.5 x 1 cm of it
	Particles q;
	q.Add(Vec3(0, Real(0.99), 0));
	sx[0] = Real(0.1);
	CHECK(EllipsoidContact(e, 0, q.X(0), Real(0.5), false, c));
	ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), q.inv_mass.data());
	ApplyContactPositionFriction(c, Points{ sx.data(), sy.data(), sz.data() }, Real(0.01), q.x.data(), q.y.data(), q.z.data());
	CHECK(near(q.X(0), Vec3(Real(0.005), 1, 0), Real(1e-6)));
}

// vertex - triangle: weights, normal, separation; the response separates
// the pair to the thickness and keeps the momentum
// a capsule along x from -1 to 1, radius 0.5: inside its side, inside a
// round end, on its segment, and outside
static void TestCapsule() {
	const Capsule cap{ Vec3(-1, 0, 0), Vec3(1, 0, 0), Real(0.5) };
	Contact c;
	CHECK(CapsuleContact(cap, 3, Vec3(Real(0.2), Real(0.3), 0), Real(0.4), c));
	CHECK(c.count == 1 && c.i[0] == 3 && near(c.friction, Real(0.4), Real(1e-5)));
	CHECK(near(c.n, Vec3(0, 1, 0), Real(1e-5)));
	CHECK(near(c.target, Vec3(Real(0.2), Real(0.5), 0), Real(1e-5)));
	CHECK(near(c.distance, -Real(0.2), Real(1e-5)));
	CHECK(CapsuleContact(cap, 0, Vec3(Real(1.3), 0, 0), 0, c));		// the round end
	CHECK(near(c.n, Vec3(1, 0, 0), Real(1e-5)));
	CHECK(near(c.target, Vec3(Real(1.5), 0, 0), Real(1e-5)));
	CHECK(CapsuleContact(cap, 0, Vec3(Real(0.1), 0, 0), 0, c));		// on the segment
	CHECK(near(Length(c.n), Real(1), Real(1e-5)) && near(Dot(c.n, Vec3(1, 0, 0)), Real(0), Real(1e-5)));
	CHECK(near(Length(c.target - Vec3(Real(0.1), 0, 0)), Real(0.5), Real(1e-5)));
	CHECK(!CapsuleContact(cap, 0, Vec3(0, Real(0.6), 0), 0, c));
	CHECK(!CapsuleContact(cap, 0, Vec3(Real(1.6), 0, 0), 0, c));
}

static void TestVertexTriangle() {
	Particles p;
	const int a = p.Add(Vec3(0, 0, 0)), b = p.Add(Vec3(1, 0, 0)), c = p.Add(Vec3(0, 0, 1), Real(0.5));
	const int v = p.Add(Vec3(Real(0.25), Real(0.01), Real(0.25)), 1, Vec3(0, -1, 0));
	Contact con;
	CHECK(!VertexTriangleProximity(v, a, b, c, p.P(), Real(0.005), con));
	CHECK(VertexTriangleProximity(v, a, b, c, p.P(), Real(0.02), con));
	CHECK(con.count == 4 && con.i[0] == v);
	CHECK(near(con.w[0], 1) && near(con.w[1], Real(-0.5)) && near(con.w[2], Real(-0.25)) && near(con.w[3], Real(-0.25)));
	CHECK(near(con.n, Vec3(0, 1, 0)) && near(con.distance, Real(0.01)) && near(p.Separation(con), Real(0.01)));
	// velocities: the approach stops, the momentum stays
	const Vec3 m0 = p.Momentum(con);
	ApplyContactVelocity(con, p.vx.data(), p.vy.data(), p.vz.data(), p.inv_mass.data());
	Vec3 rel(0, 0, 0);
	for (int k = 0; k < 4; k++) rel += con.w[k] * p.V(con.i[k]);
	CHECK(near(Dot(rel, con.n), 0, Real(1e-6)));
	CHECK(near(p.Momentum(con), m0, Real(1e-6)));
	// positions: separated to (a little over) the thickness, the centre of mass kept
	Vec3 cm0(0, 0, 0);
	for (int k = 0; k < 4; k++) cm0 += p.X(k) / p.inv_mass[k];
	ApplyContactPosition(con, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data(), Real(0.02));
	CHECK(near(p.Separation(con), Real(0.0202), Real(1e-6)));
	Vec3 cm1(0, 0, 0);
	for (int k = 0; k < 4; k++) cm1 += p.X(k) / p.inv_mass[k];
	CHECK(near(cm1, cm0, Real(1e-6)));
	// touching: the triangle's normal, turned to the side the vertex started on
	Particles q;
	q.Add(Vec3(0, 0, 0)); q.Add(Vec3(1, 0, 0)); q.Add(Vec3(0, 0, 1)); q.Add(Vec3(Real(0.2), 0, Real(0.2)));
	Particles s = q;
	s.y[3] = Real(-0.1);		// it started below
	CHECK(VertexTriangleProximity(3, 0, 1, 2, q.P(), Real(0.01), con));
	CHECK(near(Length(con.n), 1));
	const Points start = s.P();
	CHECK(VertexTriangleProximity(3, 0, 1, 2, q.P(), Real(0.01), con, &start));
	CHECK(near(con.n, Vec3(0, -1, 0)));
	// a pinned triangle: only the vertex moves
	Particles r;
	r.Add(Vec3(0, 0, 0), 0); r.Add(Vec3(1, 0, 0), 0); r.Add(Vec3(0, 0, 1), 0); r.Add(Vec3(Real(0.2), Real(0.001), Real(0.2)));
	CHECK(VertexTriangleProximity(3, 0, 1, 2, r.P(), Real(0.01), con));
	ApplyContactPosition(con, r.x.data(), r.y.data(), r.z.data(), r.inv_mass.data(), Real(0.01));
	CHECK(near(r.y[3], Real(0.0101), Real(1e-6)) && r.y[0] == 0 && r.y[1] == 0 && r.y[2] == 0);
}

// edge - edge: crossing edges, parallel edges, the closest points' weights
static void TestEdgeEdge() {
	Particles p;
	p.Add(Vec3(-1, 0, 0)); p.Add(Vec3(1, 0, 0));							// along x at y = 0
	p.Add(Vec3(Real(0.5), Real(0.01), -1)); p.Add(Vec3(Real(0.5), Real(0.01), 1));		// along z, 1 cm above
	Contact c;
	CHECK(!EdgeEdgeProximity(0, 1, 2, 3, p.P(), Real(0.005), c));
	CHECK(EdgeEdgeProximity(0, 1, 2, 3, p.P(), Real(0.02), c));
	// closest points: s = 0.75 on the first, t = 0.5 on the second
	CHECK(near(c.w[0], Real(-0.25)) && near(c.w[1], Real(-0.75)) && near(c.w[2], Real(0.5)) && near(c.w[3], Real(0.5)));
	CHECK(near(c.n, Vec3(0, 1, 0)) && near(c.distance, Real(0.01)));
	ApplyContactPosition(c, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data(), Real(0.02));
	CHECK(near(p.Separation(c), Real(0.0202), Real(1e-6)));
	// parallel edges: still the right distance
	Particles q;
	q.Add(Vec3(0, 0, 0)); q.Add(Vec3(1, 0, 0)); q.Add(Vec3(Real(0.5), Real(0.003), 0)); q.Add(Vec3(Real(1.5), Real(0.003), 0));
	CHECK(EdgeEdgeProximity(0, 1, 2, 3, q.P(), Real(0.01), c));
	CHECK(near(c.distance, Real(0.003), Real(1e-6)) && near(c.n, Vec3(0, 1, 0)));
	// friction: sliding edges slow down, not more than to a stop
	Particles f;
	f.Add(Vec3(-1, 0, 0), 1, Vec3(0, 0, 0)); f.Add(Vec3(1, 0, 0), 1, Vec3(0, 0, 0));
	f.Add(Vec3(0, Real(0.005), -1), 1, Vec3(1, -1, 0)); f.Add(Vec3(0, Real(0.005), 1), 1, Vec3(1, -1, 0));
	CHECK(EdgeEdgeProximity(0, 1, 2, 3, f.P(), Real(0.01), c));
	c.friction = Real(0.5);
	ApplyContactVelocity(c, f.vx.data(), f.vy.data(), f.vz.data(), f.inv_mass.data());
	Vec3 rel(0, 0, 0);
	for (int k = 0; k < 4; k++) rel += c.w[k] * f.V(c.i[k]);
	CHECK(near(rel.y, 0, Real(1e-6)));		// no more approach
	CHECK(near(rel.x, Real(0.5), Real(1e-6)));	// sliding 1 m/s, reduced by 0.5 x 1 m/s
}

// the closest point functions on their corner cases
static void TestClosest() {
	const Vec3 a(0, 0, 0), b(1, 0, 0), c(0, 1, 0);
	CHECK(near(ClosestOnTriangle(Vec3(-1, -1, 0), a, b, c), Vec3(1, 0, 0)));
	CHECK(near(ClosestOnTriangle(Vec3(2, -1, 3), a, b, c), Vec3(0, 1, 0)));
	CHECK(near(ClosestOnTriangle(Vec3(Real(0.5), -1, 0), a, b, c), Vec3(Real(0.5), Real(0.5), 0)));
	CHECK(near(ClosestOnTriangle(Vec3(1, 1, 5), a, b, c), Vec3(0, Real(0.5), Real(0.5))));
	CHECK(near(ClosestOnTriangle(Vec3(Real(0.2), Real(0.3), 5), a, b, c), Vec3(Real(0.5), Real(0.2), Real(0.3))));
	Real s, t;
	ClosestOnSegments(Vec3(0, 0, 0), Vec3(1, 0, 0), Vec3(2, 1, 0), Vec3(3, 1, 0), s, t);		// beyond the ends
	CHECK(near(s, 1) && near(t, 0));
	ClosestOnSegments(Vec3(0, 0, 0), Vec3(0, 0, 0), Vec3(-1, 1, 0), Vec3(1, 1, 0), s, t);		// a point
	CHECK(near(s, 0) && near(t, Real(0.5)));
}

int main() {
	TestObstacles();
	TestPositionFriction();
	TestCapsule();
	TestVertexTriangle();
	TestEdgeEdge();
	TestClosest();
	std::printf("test_contact: %d checks, %d failed\n", checks, failures);
	return failures ? 1 : 0;
}
