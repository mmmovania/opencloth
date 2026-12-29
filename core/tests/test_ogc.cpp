// Last modified: 29 December 2026
// test_ogc: Offset Geometric Contact's contact sets (opencloth/ogc.h, #96), its energy, constraints and projective terms,
// and SelfCollision gathering through them. Run by ctest, or on its own;
// prints each failed check and returns 1 if any failed.
#include "opencloth/ccd.h"
#include "opencloth/cloth.h"
#include "opencloth/contact_scenes.h"
#include "opencloth/ogc.h"
#include "opencloth/proximity.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <set>
#include <tuple>
#include <vector>

using namespace opencloth;

static int failures = 0, checks = 0;
#define CHECK(cond) do { checks++; if (!(cond)) { failures++; \
	std::printf("%s:%d: check failed: %s\n", __FILE__, __LINE__, #cond); } } while (0)
static bool near(double a, double b, double tol = 1e-6) { return std::fabs(a - b) <= tol; }

struct Positions {
	std::vector<Real> x, y, z;
	int Add(const Vec3& p) { x.push_back(p.x); y.push_back(p.y); z.push_back(p.z); return int(x.size()) - 1; }
	Points P() const { return Points{ x.data(), y.data(), z.data() }; }
};

// a mesh of the given triangles over 'n' particles
static CollisionMesh Mesh(std::size_t n, const std::vector<std::uint32_t>& triangles) {
	Cloth cloth;
	cloth.particles.resize(n);
	cloth.triangles = triangles;
	return MakeCollisionMesh(cloth);
}

// the contacts of vertex p with every triangle of 'mesh' (proximity or OGC)
static int Count(const CollisionMesh& mesh, const OgcTopology& topology, int p, const Points& x, Real r, bool ogc,
                 std::vector<Contact>* out = nullptr) {
	int count = 0;
	for (std::size_t t = 0; t < mesh.num_triangles(); t++) {
		const int a = int(mesh.triangles[3 * t]), b = int(mesh.triangles[3 * t + 1]), c = int(mesh.triangles[3 * t + 2]);
		if (p == a || p == b || p == c) continue;
		Contact k;
		if (ogc ? OgcVertexTriangle(topology, p, int(t), a, b, c, x, r, k) : VertexTriangleProximity(p, a, b, c, x, r, k)) {
			count++;
			if (out) out->push_back(k);
		}
	}
	return count;
}

// a square of two triangles sharing the diagonal (0, 2), and a vertex 5 mm
// over its diagonal, over a corner both share, and over one triangle's inside
static void TestSharedPieces() {
	const Real r = Real(0.01);
	Positions s;
	s.Add(Vec3(0, 0, 0)); s.Add(Vec3(1, 0, 0)); s.Add(Vec3(1, 0, 1)); s.Add(Vec3(0, 0, 1));
	const int p = s.Add(Vec3(Real(0.5), Real(0.005), Real(0.5)));
	const CollisionMesh mesh = Mesh(5, { 0, 1, 2, 0, 2, 3 });
	OgcTopology topology;
	topology.Build(mesh);
	CHECK(topology.Edge(0, 2) >= 0 && topology.edge_owner[std::size_t(topology.Edge(0, 2))] == 0);
	CHECK(topology.vertex_owner[2] == 0 && topology.vertex_owner[3] == 1);
	// over the diagonal: two contacts by proximity, one by OGC, on the edge
	std::vector<Contact> found;
	CHECK(Count(mesh, topology, p, s.P(), r, false) == 2);
	CHECK(Count(mesh, topology, p, s.P(), r, true, &found) == 1);
	CHECK(found.size() == 1 && near(found[0].distance, 0.005, 1e-6) && found[0].n.y > Real(0.999));
	Real on_diagonal = 0;
	for (int k = 1; k < 4; k++)
		if (found[0].i[k] == 0 || found[0].i[k] == 2) on_diagonal += -found[0].w[k];
	CHECK(near(on_diagonal, 1, 1e-6));
	// over corner 0, both triangles': two and one
	s.x[std::size_t(p)] = 0; s.z[std::size_t(p)] = 0;
	found.clear();
	CHECK(Count(mesh, topology, p, s.P(), r, false) == 2);
	CHECK(Count(mesh, topology, p, s.P(), r, true, &found) == 1);
	CHECK(found.size() == 1 && found[0].w[1] == -1 && found[0].i[1] == 0);
	// beside the corner, outside the square: in the corner's block
	s.x[std::size_t(p)] = Real(-0.004); s.z[std::size_t(p)] = Real(-0.004);
	CHECK(Count(mesh, topology, p, s.P(), r, true) == 1);
	// over the inside of triangle (0, 1, 2): one either way
	s.x[std::size_t(p)] = Real(0.7); s.z[std::size_t(p)] = Real(0.2);
	CHECK(Count(mesh, topology, p, s.P(), r, false) == 1);
	CHECK(Count(mesh, topology, p, s.P(), r, true) == 1);
	// too far: none
	s.y[std::size_t(p)] = Real(0.02);
	CHECK(Count(mesh, topology, p, s.P(), r, true) == 0);
}

// a saddle vertex (its neighbours up, down, up, down round it) has an empty
// block: no point near it but itself is in it
static void TestSaddle() {
	Positions s;
	const int u = s.Add(Vec3(0, 0, 0));
	s.Add(Vec3(1, Real(0.3), 0)); s.Add(Vec3(0, Real(-0.3), 1)); s.Add(Vec3(-1, Real(0.3), 0)); s.Add(Vec3(0, Real(-0.3), -1));
	const CollisionMesh mesh = Mesh(5, { 0, 1, 2, 0, 2, 3, 0, 3, 4, 0, 4, 1 });
	OgcTopology topology;
	topology.Build(mesh);
	std::mt19937 rng(3);
	std::uniform_real_distribution<double> d(-1, 1);
	int inside = 0;
	for (int k = 0; k < 1000; k++) {
		const Vec3 q(Real(0.005 * d(rng)), Real(0.005 * d(rng)), Real(0.005 * d(rng)));
		if (InVertexBlock(topology, u, s.P(), q)) inside++;
	}
	CHECK(inside == 0);
	// a flat vertex's block holds the points over and under it
	Positions f = s;
	for (int k = 1; k < 5; k++) f.y[std::size_t(k)] = 0;
	CHECK(InVertexBlock(topology, u, f.P(), Vec3(0, Real(0.005), 0)) && InVertexBlock(topology, u, f.P(), Vec3(0, Real(-0.005), 0)));
	CHECK(!InVertexBlock(topology, u, f.P(), Vec3(Real(0.001), Real(0.005), 0)));		// over the triangles round it instead
}

// two edges: crossing 5 mm apart in the middle, a contact; one's end near
// the other's middle, a proximity contact but not an OGC one (the vertex
// sets hold it)
static void TestEdges() {
	Positions s;
	s.Add(Vec3(-1, 0, 0)); s.Add(Vec3(1, 0, 0)); s.Add(Vec3(0, Real(0.005), -1)); s.Add(Vec3(0, Real(0.005), 1));
	Contact c;
	CHECK(OgcEdgeEdge(0, 1, 2, 3, s.P(), Real(0.01), c) && near(c.distance, 0.005, 1e-6));
	s.z[3] = 0;		// the second edge ends over the first's middle
	CHECK(EdgeEdgeProximity(0, 1, 2, 3, s.P(), Real(0.01), c));
	CHECK(!OgcEdgeEdge(0, 1, 2, 3, s.P(), Real(0.01), c));
	// with a slack of 0.5 mm (#91, the in-solver search): kept while the lines'
	// closest point is within it of the end, 0.2 mm short of the middle; not 1 mm short
	const Real slack = Real(0.0005);
	CHECK(OgcEdgeEdge(0, 1, 2, 3, s.P(), Real(0.01), c, nullptr, slack));
	s.z[3] = Real(-0.0002);
	CHECK(OgcEdgeEdge(0, 1, 2, 3, s.P(), Real(0.01), c, nullptr, slack));
	s.z[3] = Real(-0.001);
	CHECK(!OgcEdgeEdge(0, 1, 2, 3, s.P(), Real(0.01), c, nullptr, slack));
}

// scene 5's layers jittered: SelfCollision's OGC gather against a brute
// force over every piece of the cloth with the block tests; every OGC
// contact once, and one of the proximity contacts
static void TestLayers() {
	const ContactScene scene = MakeContactScene(int(ContactSceneKind::Layers));
	const Cloth& cloth = scene.cloth;
	const std::size_t n = cloth.num_particles();
	std::mt19937 rng(7);
	std::uniform_real_distribution<double> u(-1, 1);
	std::vector<Real> x(n), y(n), z(n);
	for (std::size_t i = 0; i < n; i++) {
		x[i] = cloth.particles.x[i] + Real(0.01 * u(rng));
		y[i] = cloth.particles.y[i] + Real(0.04 * u(rng));
		z[i] = cloth.particles.z[i] + Real(0.01 * u(rng));
	}
	const Points X{ x.data(), y.data(), z.data() };
	const Real r = Real(0.01);
	SelfCollision self;
	self.Init(cloth);
	self.thickness = r;
	self.jacobi = true;
	const std::size_t proximity = self.Gather(X, X, 0);
	const std::vector<Contact> before = self.gathered();
	self.ogc = true;
	const std::size_t ogc = self.Gather(X, X, 0);
	const CollisionMesh& mesh = self.mesh();
	const OgcTopology& topology = self.ogc_topology();
	// each contact as (vertex, the piece's particles sorted, 4 when none), or
	// the two edges' particles
	using Key = std::tuple<int, int, int, int>;
	auto key = [](const Contact& c) {
		if (c.w[0] != 1) {
			int e[2] = { std::min(c.i[0], c.i[1]), std::max(c.i[0], c.i[1]) }, f[2] = { std::min(c.i[2], c.i[3]), std::max(c.i[2], c.i[3]) };
			if (std::make_pair(f[0], f[1]) < std::make_pair(e[0], e[1])) { std::swap(e[0], f[0]); std::swap(e[1], f[1]); }
			return Key(-1 - e[0], e[1], f[0], f[1]);
		}
		std::vector<int> piece;
		for (int k = 1; k < 4; k++)
			if (c.w[k] != 0) piece.push_back(c.i[k]);
		std::sort(piece.begin(), piece.end());
		while (piece.size() < 3) piece.push_back(-1);
		return Key(c.i[0], piece[0], piece[1], piece[2]);
	};
	std::multiset<Key> got;
	for (const Contact& c : self.gathered()) got.insert(key(c));
	std::set<Key> unique(got.begin(), got.end()), all;
	for (const Contact& c : before) all.insert(key(c));
	// the brute force: every vertex against every piece not its own
	std::set<Key> want;
	for (std::size_t v = 0; v < n; v++) {
		const Vec3 xv = X(int(v));
		for (std::size_t w = 0; w < n; w++)		// the corners
			if (w != v && Length(xv - X(int(w))) < r && topology.vertex_owner[w] >= 0 && InVertexBlock(topology, int(w), X, xv))
				want.insert(Key(int(v), int(w), -1, -1));
		for (std::size_t e = 0; e < mesh.num_edges(); e++) {		// the edges' insides
			const int a = int(mesh.edges[2 * e]), b = int(mesh.edges[2 * e + 1]);
			if (a == int(v) || b == int(v)) continue;
			const Vec3 xa = X(a), ab = X(b) - xa;
			const Real s = Dot(xv - xa, ab) / Dot(ab, ab);
			if (!(s > 0 && s < 1)) continue;
			const Vec3 foot = xa + s * ab;
			if (Length(xv - foot) < r && InEdgeBlock(topology, int(e), X, xv, foot))
				want.insert(Key(int(v), std::min(a, b), std::max(a, b), -1));
		}
		for (std::size_t t = 0; t < mesh.num_triangles(); t++) {		// the triangles' insides
			int c[3] = { int(mesh.triangles[3 * t]), int(mesh.triangles[3 * t + 1]), int(mesh.triangles[3 * t + 2]) };
			if (c[0] == int(v) || c[1] == int(v) || c[2] == int(v)) continue;
			const Vec3 w = ClosestOnTriangle(xv, X(c[0]), X(c[1]), X(c[2]));
			if (!(w.x > 0 && w.y > 0 && w.z > 0)) continue;
			if (Length(xv - (w.x * X(c[0]) + w.y * X(c[1]) + w.z * X(c[2]))) < r) {
				std::sort(c, c + 3);
				want.insert(Key(int(v), c[0], c[1], c[2]));
			}
		}
	}
	for (const Contact& c : before)		// the edge pairs: those of the proximity tests with both closest points inside
		if (c.w[0] != 1 && c.w[0] != 0 && c.w[1] != 0 && c.w[2] != 0 && c.w[3] != 0) want.insert(key(c));
	std::size_t vertex_contacts = 0;
	for (const Key& k : unique) vertex_contacts += std::get<0>(k) >= 0 ? 1 : 0;
	std::printf("layers: %zu proximity contacts, %zu OGC (%zu a vertex and a piece), the brute force %zu\n", proximity, ogc, vertex_contacts,
	            want.size());
	CHECK(got.size() == unique.size());		// none twice
	CHECK(unique == want);
	CHECK(ogc < proximity && vertex_contacts > 0);
	bool subset = true;		// every OGC contact a proximity contact on the same triangle or edges
	for (const Contact& c : self.gathered()) {
		bool same = false;
		for (const Contact& b : before)
			if (b.i[0] == c.i[0] && b.i[1] == c.i[1] && b.i[2] == c.i[2] && b.i[3] == c.i[3]) same = true;
		subset = subset && same;
	}
	CHECK(subset);
	// OgcEvaluate where they were gathered: the same contacts (the force-
	// based methods' sweeps take them on the same piece where they are now)
	double worst = 0;
	for (const Contact& c : self.gathered()) {
		Contact e;
		OgcEvaluate(c, X, e, &X);
		worst = std::max(worst, std::fabs(double(e.distance - c.distance)) + double(Length(e.n - c.n)));
		for (int k = 0; k < 4; k++) worst = std::max(worst, std::fabs(double(e.w[k] - c.w[k])));
	}
	std::printf("OgcEvaluate where gathered: the same to %.2g\n", worst);
	CHECK(worst < 1e-3);		// float: the closest point on a corner or an edge computed otherwise than in the triangle
	// a Jacobi push apart moves the pairs towards the thickness
	std::vector<Real> inv_mass(n, Real(1));
	std::vector<Real> px = x, py = y, pz = z;
	self.ApplyGathered(px.data(), py.data(), pz.data(), inv_mass.data());
	int closer = 0;
	const Points P{ px.data(), py.data(), pz.data() };
	for (const Contact& c : self.gathered()) {
		Real s0 = 0, s1 = 0;
		for (int k = 0; k < 4; k++) { s0 += c.w[k] * Dot(c.n, X(c.i[k])); s1 += c.w[k] * Dot(c.n, P(c.i[k])); }
		if (s1 > s0) closer++;
	}
	CHECK(closer > int(ogc) / 2);
}

// OGC's energy (#96): g' and g'' continuous at tau = r/2, g' = 0 at r; and
// OgcContactEnergy's forces minus the gradient of the energy of the contacts
// OGC has (by central differences), on scene 5's layers jittered
static Real G(Real d, Real k, Real r) {		// Eqs. 18 and 20
	const Real tau = r / 2, kp = tau * k * (r - tau);
	if (d >= r) return 0;
	return d >= tau ? k / 2 * (r - d) * (r - d) : -kp * std::log(d) + k / 2 * (r - tau) * (r - tau) + kp * std::log(tau);
}
static void TestEnergy() {
	const Real k = 1e4, r = Real(0.01);
	Real a1, a2, b1, b2;
	OgcEnergyDerivatives(Real(0.005) - Real(1e-9), k, r, a1, a2);
	OgcEnergyDerivatives(Real(0.005) + Real(1e-9), k, r, b1, b2);
	CHECK(near(a1, b1, 1e-3) && near(a2, b2, 1e-1 * k));		// C2 at tau (g'' = k on both sides)
	OgcEnergyDerivatives(r, k, r, a1, a2);
	CHECK(near(a1, 0, 1e-9));
	const ContactScene scene = MakeContactScene(int(ContactSceneKind::Layers));
	const Cloth& cloth = scene.cloth;
	const std::size_t n = cloth.num_particles();
	std::mt19937 rng(11);
	std::uniform_real_distribution<double> u(-1, 1);
	std::vector<Real> x(n), y(n), z(n);
	for (std::size_t i = 0; i < n; i++) {
		x[i] = cloth.particles.x[i] + Real(0.005 * u(rng));
		y[i] = cloth.particles.y[i] + Real(0.03 * u(rng));
		z[i] = cloth.particles.z[i] + Real(0.005 * u(rng));
	}
	const Points X{ x.data(), y.data(), z.data() };
	SelfCollision self;
	self.Init(cloth);
	self.thickness = r;
	self.Gather(X, X, r);		// the pairs within 2r
	OgcContactEnergy energy;
	energy.stiffness = k;
	energy.radius = r;
	energy.Build(self.mesh(), self.ogc_topology(), self.gathered());
	// the energy of the contacts OGC has at x
	auto total = [&](const Points& P) {
		self.ogc = true;
		self.Gather(P, P, 0);
		Real e = 0;
		for (const Contact& c : self.gathered()) e += G(std::max(c.distance, Real(0.001) * r), k, r);
		self.ogc = false;
		return e;
	};
	double worst = 0, largest = 0;
	int tested = 0;
	for (std::size_t i = 0; i < n && tested < 40; i++) {
		Vec3 f(0, 0, 0);
		Mat3 H;
		if (energy.Add(int(i), X, X, f, H) == 0) continue;
		tested++;
		const Real step = sizeof(Real) == 4 ? Real(2e-5) : Real(1e-7);		// float: the energy's own rounding over a wider step
		Real* coord[3] = { &x[i], &y[i], &z[i] };
		Vec3 grad;
		for (int a = 0; a < 3; a++) {
			const Real keep = *coord[a];
			*coord[a] = keep + step; const Real ep = total(X);
			*coord[a] = keep - step; const Real em = total(X);
			*coord[a] = keep;
			(a == 0 ? grad.x : a == 1 ? grad.y : grad.z) = (ep - em) / (2 * step);
		}
		worst = std::max(worst, double(Length(f + grad)));
		largest = std::max(largest, double(Length(f)));
	}
	std::printf("OGC's energy: %d particles in contact, the forces as minus the energy's gradient to %.2g N (the largest %.2g N)\n", tested, worst, largest);
	CHECK(tested > 5 && worst < (sizeof(Real) == 4 ? 0.05 : 1e-3) * largest + 1e-6);
}

// OGC's contacts as constraints (OgcContactEnergy::Correct, XPBD's, #96): a
// vertex 4 mm over a triangle's inside, r 1 cm, every particle free and of
// mass 1. One Jacobi correction puts the pair at r (each particle has the one
// contact); with friction the pair's sliding since the start is taken back,
// all of it when it is less than mu times the normal correction, mu times
// that when more
static void TestConstraint() {
	const Real r = Real(0.01);
	Positions s, start;
	for (Positions* q : { &s, &start }) {
		q->Add(Vec3(0, 0, 0)); q->Add(Vec3(1, 0, 0)); q->Add(Vec3(0, 0, 1));
		q->Add(Vec3(Real(0.3), Real(0.004), Real(0.3)));
	}
	const CollisionMesh mesh = Mesh(4, { 0, 1, 2 });
	OgcTopology topology;
	topology.Build(mesh);
	Contact pair;
	CHECK(VertexTriangleProximity(3, 0, 1, 2, s.P(), 2 * r, pair));
	OgcContactEnergy constraints;
	constraints.radius = r;
	constraints.Build(mesh, topology, { pair });
	const std::vector<Real> inv_mass(4, Real(1));
	auto apply = [&](Positions& q) {
		std::vector<Vec3> dx;
		constraints.Project(q.P(), start.P(), inv_mass.data(), dx);
		CHECK(dx.size() == 4);
		for (std::size_t i = 0; i < dx.size(); i++) { q.x[i] += dx[i].x; q.y[i] += dx[i].y; q.z[i] += dx[i].z; }
	};
	// the pair's sliding since the start (weights of the pair now)
	auto sliding = [&](const Positions& q) {
		Contact c;
		VertexTriangleProximity(3, 0, 1, 2, q.P(), 2 * r, c);
		Vec3 rel(0, 0, 0);
		for (int m = 0; m < 4; m++) rel += c.w[m] * (q.P()(c.i[m]) - start.P()(c.i[m]));
		return Length(rel - Dot(rel, c.n) * c.n);
	};
	Positions q = s;
	apply(q);
	Contact after;
	CHECK(VertexTriangleProximity(3, 0, 1, 2, q.P(), 2 * r, after) && near(after.distance, r, 1e-5));
	Vec3 dx;
	constraints.Correct(3, q.P(), start.P(), inv_mass.data(), dx);
	CHECK(Length(dx) < 1e-6);		// at r: nothing more
	// 1 mm of sliding: below mu dlambda (6 mm / S) with mu 1, so it is taken back
	start.x[3] = Real(0.299);
	constraints.friction = 1;
	q = s;
	apply(q);
	CHECK(sliding(q) < 1e-5);
	// with mu 0.1, 0.6 mm of it
	constraints.friction = Real(0.1);
	q = s;
	apply(q);
	std::printf("OGC's constraints: the pair at %.5f m (r %.3f), the sliding left %.2g m (static) and %.2g m (mu 0.1)\n",
	            double(after.distance), double(r), 0.0, double(sliding(q)));
	CHECK(near(sliding(q), 0.0004, 2e-5));
}

// OGC's contacts as projective terms (AddProjection, Projections; PD's, #96):
// the vertex of TestConstraint free (mass 1), the triangle pinned, k 10^6 N/m
// against m/h^2 = 1: one global step for the vertex alone, (m/h^2 I + A) u =
// b - off with y where it is, puts it at r to within m/h^2 / k of the gap;
// Projections' term has its target's normal part at r
static void TestProjection() {
	const Real r = Real(0.01), k = Real(1e6);
	Positions s;
	s.Add(Vec3(0, 0, 0)); s.Add(Vec3(1, 0, 0)); s.Add(Vec3(0, 0, 1));
	s.Add(Vec3(Real(0.3), Real(0.004), Real(0.3)));
	const CollisionMesh mesh = Mesh(4, { 0, 1, 2 });
	OgcTopology topology;
	topology.Build(mesh);
	Contact pair;
	CHECK(VertexTriangleProximity(3, 0, 1, 2, s.P(), 2 * r, pair));
	OgcContactEnergy terms;
	terms.radius = r;
	terms.stiffness = k;
	terms.Build(mesh, topology, { pair });
	const Real inv_mass[4] = { 0, 0, 0, 1 };
	Mat3 A;
	Vec3 b(0, 0, 0), off(0, 0, 0);
	CHECK(terms.AddProjection(3, s.P(), s.P(), s.P(), inv_mass, A, b, off) == 1);
	std::vector<OgcProjection> all;
	terms.Projections(s.P(), s.P(), all);
	CHECK(all.size() == 1 && near(all[0].target.y, r, 1e-9));
	// u = (I + A)^-1 (b - off): A = k n n^T along y here
	const Vec3 rhs = b - off;
	const Real uy = rhs.y / (1 + A.c[1].y);
	std::printf("OGC's projective terms: one global step moves the vertex %.6f m (the gap %.6f m)\n", double(uy), double(r - Real(0.004)));
	CHECK(near(uy, r - Real(0.004), 1e-5) && near(rhs.x, 0, 1e-9) && near(rhs.z, 0, 1e-9));
}

// OGC's contacts in an implicit step (ImplicitTerms, AddImplicit; implicit
// Euler's, #96): the vertex 4 mm over a pinned triangle, mass 1, k 10^4, h
// 0.01 s, at rest: one step (m I + h^2 M) v' = h f_c moves it out, to
// between where it was and r; with a sliding velocity, friction slows it
static void TestImplicit() {
	const Real r = Real(0.01), h = Real(0.01);
	Positions s, vel;
	s.Add(Vec3(0, 0, 0)); s.Add(Vec3(1, 0, 0)); s.Add(Vec3(0, 0, 1));
	s.Add(Vec3(Real(0.3), Real(0.004), Real(0.3)));
	for (int k = 0; k < 4; k++) vel.Add(Vec3(0, 0, 0));
	const CollisionMesh mesh = Mesh(4, { 0, 1, 2 });
	OgcTopology topology;
	topology.Build(mesh);
	Contact pair;
	CHECK(VertexTriangleProximity(3, 0, 1, 2, s.P(), 2 * r, pair));
	OgcContactEnergy terms;
	terms.radius = r;
	terms.stiffness = Real(1e4);
	terms.friction_epsilon = Real(0.01) * h;
	terms.Build(mesh, topology, { pair });
	std::vector<OgcImplicitTerm> t;
	terms.ImplicitTerms(s.P(), vel.P(), h, t);
	CHECK(t.size() == 1);
	Vec3 push(0, 0, 0);
	CHECK(terms.AddImplicit(3, s.P(), vel.P(), h, nullptr, push) == 1 && t.size() == 1 && near(push.y, t[0].force.y, 1e-9));
	// the vertex alone free: (1 + h^2 M_yy) v'_y = h f_y
	const Real vy = h * push.y / (1 + h * h * t[0].m.c[1].y), d1 = Real(0.004) + h * vy;
	std::printf("OGC's contacts in an implicit step: the vertex from 4 mm to %.2f mm (r 10 mm)\n", double(d1) * 1000);
	CHECK(vy > 0 && d1 > Real(0.004) && d1 < r);
	// IMEX's own block (AddLocalImplicit): the same here, the triangle pinned and at rest
	Vec3 f(0, 0, 0), off(0, 0, 0);
	Mat3 d;
	CHECK(terms.AddLocalImplicit(3, s.P(), vel.P(), h, f, d, off) == 1 && near(f.y, push.y, 1e-9) && Length(off) < 1e-12 && near(d.c[1].y, t[0].m.c[1].y, 1e-6));
	// sliding at 1 m/s along x with mu 0.5: the tangential stiffness c > 0
	terms.friction = Real(0.5);
	vel.x[3] = 1;
	terms.ImplicitTerms(s.P(), vel.P(), h, t);
	const Real c = t[0].m.c[0].x, vx = 1 / (1 + h * h * c);		// (1 + h^2 c) v'_x = 1 (m v)
	CHECK(c > 0 && vx < 1 && vx > 0);
}

// the explicit methods' capped forces (AddExplicit): a 2 g vertex dropped
// onto a pinned triangle from 15 mm (5 mm above r) with gravity,
// semi-implicit Euler at the contact scenes' substep (1/960 s); uncapped,
// h sqrt(k / m) = 2.3 > 2 and the barrier stiffer: unstable. Capped and
// damped, it bounces lower each time, comes to rest within r and never
// reaches the triangle; friction slows a slide, resting on it, without
// reversing it.
static void TestExplicit() {
	const Real r = Real(0.01), h = Real(1.0 / 960), m = Real(0.002);
	Positions s, vel;
	s.Add(Vec3(0, 0, 0)); s.Add(Vec3(1, 0, 0)); s.Add(Vec3(0, 0, 1));
	s.Add(Vec3(Real(0.3), Real(0.015), Real(0.3)));
	for (int k = 0; k < 4; k++) vel.Add(Vec3(0, 0, 0));
	const CollisionMesh mesh = Mesh(4, { 0, 1, 2 });
	OgcTopology topology;
	topology.Build(mesh);
	Contact pair;
	CHECK(VertexTriangleProximity(3, 0, 1, 2, s.P(), 2 * r, pair));
	OgcContactEnergy e;
	e.radius = r;
	e.stiffness = Real(1e4);
	e.friction_epsilon = Real(0.01) * h;
	e.Build(mesh, topology, { pair });
	Real lowest = 1, highest = 0, late_high = 0;
	bool finite = true;
	for (int step = 0; step < 4000; step++) {
		Vec3 f(0, -Real(9.81) * m, 0);
		e.AddExplicit(3, s.P(), vel.P(), h, m, f);
		vel.y[3] += h * f.y / m;
		s.y[3] += h * vel.y[3];
		finite = finite && std::isfinite(s.y[3]);
		lowest = std::min(lowest, s.y[3]);
		highest = std::max(highest, s.y[3]);
		if (step >= 3000) late_high = std::max(late_high, s.y[3]);
	}
	std::printf("OGC's capped forces in an explicit step: a 2 g vertex dropped from 15 mm (r 10 mm) comes no nearer than %.2f mm, "
	            "at most %.2f mm in the last quarter\n", double(lowest) * 1000, double(late_high) * 1000);
	CHECK(finite && lowest > Real(0.5) * r && highest <= Real(0.015) && late_high < r);
	// resting where the capped force holds its weight: r - g h^2 / kappa
	s.y[3] = r - Real(9.81) * h * h / Real(kOgcExplicitCap);
	vel.y[3] = 0;
	// sliding at 1 m/s along x with mu 0.5, resting on it: the friction slows it, never reverses it
	e.friction = Real(0.5);
	vel.x[3] = 1;
	Real vx = 1;
	bool slowing = true;
	for (int step = 0; step < 400; step++) {
		Vec3 f(0, -Real(9.81) * m, 0);
		e.AddExplicit(3, s.P(), vel.P(), h, m, f);
		vel.x[3] += h * f.x / m;
		vel.y[3] += h * f.y / m;
		s.y[3] += h * vel.y[3];
		slowing = slowing && vel.x[3] >= -1e-9 && vel.x[3] <= vx + 1e-9;
		vx = vel.x[3];
	}
	std::printf("  sliding at 1 m/s with friction 0.5: %.3f m/s after 400 substeps\n", double(vx));
	CHECK(slowing && vx < 1);
}

int main() {
	TestEnergy();
	TestConstraint();
	TestProjection();
	TestImplicit();
	TestExplicit();
	TestSharedPieces();
	TestSaddle();
	TestEdges();
	TestLayers();
	std::printf("%d checks, %d failed\n", checks, failures);
	return failures ? 1 : 0;
}
