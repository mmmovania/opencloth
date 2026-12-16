// Last modified: 16 December 2026
// test_mesh_collider: triangle-mesh and signed distance field colliders
// (opencloth/mesh_collider.h, #30). Run by ctest, or on its own; prints each
// failed check and returns 1 if any failed.
#include "opencloth/mesh_collider.h"

#include <cmath>
#include <cstdio>
#include <sstream>
#include <vector>

using namespace opencloth;

static int failures = 0, checks = 0;
#define CHECK(cond) do { checks++; if (!(cond)) { failures++; \
	std::printf("%s:%d: check failed: %s\n", __FILE__, __LINE__, #cond); } } while (0)
static bool near(Real a, Real b, Real tol) { return std::fabs(a - b) <= tol; }
static bool near(const Vec3& a, const Vec3& b, Real tol) { return near(a.x, b.x, tol) && near(a.y, b.y, tol) && near(a.z, b.z, tol); }

// OBJ: vertices, a quad split into two triangles, 'a/t/n' and negative indices
static void TestObj() {
	std::istringstream in("# a square and a triangle\nv 0 0 0\nv 1 0 0\nv 1 0 1\nv 0 0 1\nvt 0 0\n"
	                      "f 1/1 2/1 3/1 4/1\nv 0 1 0\nf -1 1 2\n");
	TriangleMesh m;
	CHECK(ReadObj(in, m));
	CHECK(m.vertices.size() == 5 && m.num_triangles() == 3);
	CHECK(m.triangles[0] == 0 && m.triangles[1] == 1 && m.triangles[2] == 2);
	CHECK(m.triangles[3] == 0 && m.triangles[4] == 2 && m.triangles[5] == 3);
	CHECK(m.triangles[6] == 4 && m.triangles[7] == 0 && m.triangles[8] == 1);
	std::istringstream bad("v 0 0 0\nf 1 2 3\n");
	CHECK(!ReadObj(bad, m));
	CHECK(!LoadObj("no such file.obj", m));
}

static void TestShapes() {
	const TriangleMesh box = BoxMesh(Vec3(-1, -1, -1), Vec3(1, 1, 1));
	CHECK(box.vertices.size() == 8 && box.num_triangles() == 12);
	// every face's normal points out of the box
	for (std::size_t t = 0; t < box.num_triangles(); t++) {
		const Vec3 a = box.vertices[box.triangles[3 * t]], b = box.vertices[box.triangles[3 * t + 1]], c = box.vertices[box.triangles[3 * t + 2]];
		CHECK(Dot(Cross(b - a, c - a), (a + b + c) / 3) > 0);
	}
	const TriangleMesh torus = TorusMesh(Vec3(0, 0, 0), 1, Real(0.25), 16, 8);
	CHECK(torus.vertices.size() == 128 && torus.num_triangles() == 256);
	TriangleMesh both = box;
	both.Append(torus);
	CHECK(both.vertices.size() == 136 && both.num_triangles() == 268 && both.triangles[36] == 8);
	Real t = 0;
	CHECK(SegmentTriangle(Vec3(Real(0.2), 1, Real(0.2)), Vec3(Real(0.2), -1, Real(0.2)), Vec3(0, 0, 0), Vec3(1, 0, 0), Vec3(0, 0, 1), t));
	CHECK(near(t, Real(0.5), Real(1e-6)));
	CHECK(!SegmentTriangle(Vec3(2, 1, 0), Vec3(2, -1, 0), Vec3(0, 0, 0), Vec3(1, 0, 0), Vec3(0, 0, 1), t));
	CHECK(near(ClosestPointOnTriangle(Vec3(2, 1, -1), Vec3(0, 0, 0), Vec3(1, 0, 0), Vec3(0, 0, 1)), Vec3(1, 0, 0), Real(1e-6)));
}

// a table top (a thin box) and particles above, resting, passing through and beside it
static void TestMeshCollider() {
	MeshCollider table;
	table.Build(BoxMesh(Vec3(-1, Real(0.7), -1), Vec3(1, Real(0.75), 1)));
	const Real h = Real(0.01);
	Contact c;
	// resting 5 mm above the top: pushed to 1 cm, up
	CHECK(table.Collide(3, Vec3(Real(0.2), Real(0.76), 0), Vec3(Real(0.2), Real(0.755), 0), h, Real(0.5), c));
	CHECK(c.count == 1 && c.i[0] == 3 && near(c.n, Vec3(0, 1, 0), Real(1e-4)));
	CHECK(near(c.target, Vec3(Real(0.2), Real(0.76), 0), Real(1e-4)) && near(c.distance, -Real(0.005), Real(1e-4)));
	CHECK(near(c.friction, Real(0.5), Real(1e-4)));
	// falling fast, right through the 5 cm top in one step: back on top
	CHECK(table.Collide(0, Vec3(Real(0.3), Real(0.9), Real(0.1)), Vec3(Real(0.3), Real(0.6), Real(0.1)), h, 0, c));
	CHECK(near(c.n, Vec3(0, 1, 0), Real(1e-4)) && c.target.y > Real(0.75));
	// from below, through it upwards: back under it
	CHECK(table.Collide(0, Vec3(0, Real(0.6), 0), Vec3(0, Real(0.9), 0), h, 0, c));
	CHECK(near(c.n, Vec3(0, -1, 0), Real(1e-4)) && c.target.y < Real(0.7));
	// beside the edge, 5 mm off its side: pushed out sideways
	CHECK(table.Collide(0, Vec3(Real(1.005), Real(0.72), 0), Vec3(Real(1.005), Real(0.72), 0), h, 0, c));
	CHECK(near(c.n, Vec3(1, 0, 0), Real(1e-4)) && near(c.target.x, Real(1.01), Real(1e-4)));
	// far away: nothing
	CHECK(!table.Collide(0, Vec3(0, 2, 0), Vec3(0, Real(1.9), 0), h, 0, c));
	CHECK(!table.Collide(0, Vec3(3, Real(0.72), 0), Vec3(3, Real(0.72), 0), h, 0, c));
	// FindContacts: the two particles near the top, one far
	std::vector<Real> x0 = { 0, 0, 5 }, y0 = { Real(0.9), Real(0.76), 0 }, z0 = { 0, Real(0.5), 0 };
	std::vector<Real> x1 = { 0, 0, 5 }, y1 = { Real(0.5), Real(0.755), 0 }, z1 = { 0, Real(0.5), 0 };
	std::vector<Contact> out;
	table.FindContacts(Points{ x0.data(), y0.data(), z0.data() }, Points{ x1.data(), y1.data(), z1.data() }, 3, h, 0, out);
	CHECK(out.size() == 2 && out[0].i[0] == 0 && out[1].i[0] == 1);
}

// the SDF of a torus, sampled from its formula and built from its mesh,
// against the formula; and the contacts
static void TestSdf() {
	const Vec3 centre(0, Real(0.3), 0);
	const Real R = Real(0.5), r = Real(0.2);
	Box bounds;
	bounds.Add(Vec3(-1, 0, -1));
	bounds.Add(Vec3(1, Real(0.6), 1));
	SdfCollider exact;
	exact.Build([&](const Vec3& p) { return TorusSdf(p, centre, R, r); }, bounds, Real(0.02));
	SdfCollider meshed;
	meshed.BuildFromMesh(TorusMesh(centre, R, r, 96, 48), Real(0.02), Real(0.1));
	const Vec3 probes[] = { Vec3(0, Real(0.3), 0), Vec3(Real(0.5), Real(0.3), 0), Vec3(0, Real(0.55), Real(0.5)), Vec3(Real(0.3), Real(0.4), Real(-0.3)),
	                        Vec3(Real(-0.75), Real(0.3), 0), Vec3(Real(0.1), Real(0.1), Real(0.6)) };
	for (const Vec3& p : probes) {
		const Real d = TorusSdf(p, centre, R, r);
		CHECK(near(exact.Distance(p), d, Real(0.003)));		// trilinear between samples
		CHECK(near(meshed.Distance(p), d, Real(0.01)));		// and the mesh's flat facets
	}
	CHECK(meshed.Distance(Vec3(Real(0.5), Real(0.3), 0)) < 0);	// inside the tube
	CHECK(meshed.Distance(Vec3(0, Real(0.3), 0)) > 0);			// in the hole
	CHECK(exact.Distance(Vec3(5, 5, 5)) > 1);					// far outside the grid
	CHECK(near(exact.Normal(Vec3(Real(0.5), Real(0.55), 0)), Vec3(0, 1, 0), Real(0.02)));
	// a particle 5 mm above the tube's top: pushed up to 1 cm
	Contact c;
	CHECK(exact.Collide(2, Vec3(Real(0.5), Real(0.505), 0), Real(0.01), Real(0.3), c));
	CHECK(c.i[0] == 2 && near(c.n, Vec3(0, 1, 0), Real(0.02)) && near(c.target.y, Real(0.51), Real(0.002)) && c.distance < 0);
	CHECK(!exact.Collide(0, Vec3(Real(0.5), Real(0.6), 0), Real(0.01), 0, c));
	// a box
	SdfCollider box;
	Box bb;
	bb.Add(Vec3(-1, -1, -1));
	bb.Add(Vec3(1, 1, 1));
	box.Build([](const Vec3& p) { return BoxSdf(p, Vec3(0, 0, 0), Vec3(Real(0.5), Real(0.25), Real(0.5))); }, bb, Real(0.05));
	CHECK(near(box.Distance(Vec3(0, Real(0.5), 0)), Real(0.25), Real(1e-4)));
	CHECK(near(box.Distance(Vec3(0, 0, 0)), -Real(0.25), Real(1e-4)));
	CHECK(near(SphereSdf(Vec3(0, 2, 0), Vec3(0, 0, 0), 1), Real(1), Real(1e-6)));
}

int main() {
	TestObj();
	TestShapes();
	TestMeshCollider();
	TestSdf();
	std::printf("test_mesh_collider: %d checks, %d failed\n", checks, failures);
	return failures ? 1 : 0;
}
