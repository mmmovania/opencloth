// Last modified: 22 December 2026
// test_ccd: continuous collision detection and the self-collision step
// (opencloth/ccd.h, #28). Run by ctest, or on its own; prints each failed
// check and returns 1 if any failed.
#include "opencloth/ccd.h"
#include "opencloth/cloth.h"

#include <cmath>
#include <cstdio>
#include <vector>

using namespace opencloth;

static int failures = 0, checks = 0;
#define CHECK(cond) do { checks++; if (!(cond)) { failures++; \
	std::printf("%s:%d: check failed: %s\n", __FILE__, __LINE__, #cond); } } while (0)
static bool near(double a, double b, double tol = 1e-6) { return std::fabs(a - b) <= tol; }

// positions as arrays, start and end
struct Motion {
	std::vector<Real> x0, y0, z0, x1, y1, z1;
	int Add(const Vec3& a, const Vec3& b) {
		x0.push_back(a.x); y0.push_back(a.y); z0.push_back(a.z);
		x1.push_back(b.x); y1.push_back(b.y); z1.push_back(b.z);
		return int(x0.size()) - 1;
	}
	int Still(const Vec3& a) { return Add(a, a); }
	Points P0() const { return Points{ x0.data(), y0.data(), z0.data() }; }
	Points P1() const { return Points{ x1.data(), y1.data(), z1.data() }; }
};

static void TestCubic() {
	double r[3];
	// (t - 0.2)(t - 0.5)(t - 0.9) = t^3 - 1.6 t^2 + 0.73 t - 0.09
	CHECK(CubicRoots(1, -1.6, 0.73, -0.09, r) == 3 && near(r[0], 0.2) && near(r[1], 0.5) && near(r[2], 0.9));
	CHECK(CubicRoots(1, 0, 0, 1, r) == 0);		// t^3 + 1 > 0 on [0, 1]
	CHECK(CubicRoots(0, 0, 2, -1, r) == 1 && near(r[0], 0.5));		// linear
	CHECK(CubicRoots(0, 0, 0, 0, r) == 3);		// coplanar all along: three samples
}

static void TestVertexTriangle() {
	Contact c;
	// a vertex falling through a still triangle in one step
	Motion m;
	const int a = m.Still(Vec3(0, 0, 0)), b = m.Still(Vec3(1, 0, 0)), t = m.Still(Vec3(0, 0, 1));
	const int p = m.Add(Vec3(Real(0.25), Real(0.1), Real(0.25)), Vec3(Real(0.25), Real(-0.1), Real(0.25)));
	CHECK(VertexTriangleCcd(p, a, b, t, m.P0(), m.P1(), Real(0.01), false, c));
	CHECK(c.n.y > Real(0.99));		// to the side it came from
	CHECK(near(c.w[1], -0.5, 1e-5) && near(c.w[2], -0.25, 1e-5) && near(c.w[3], -0.25, 1e-5));
	// beside the triangle: nothing
	Motion n = m;
	n.x0[3] = n.x1[3] = Real(1.5);
	CHECK(!VertexTriangleCcd(p, a, b, t, n.P0(), n.P1(), Real(0.01), true, c));
	// the triangle moving through a still vertex, from below
	Motion u;
	const int ua = u.Add(Vec3(0, -1, 0), Vec3(0, 1, 0)), ub = u.Add(Vec3(1, -1, 0), Vec3(1, 1, 0)), uc = u.Add(Vec3(0, -1, 1), Vec3(0, 1, 1));
	const int up = u.Still(Vec3(Real(0.2), 0, Real(0.2)));
	CHECK(VertexTriangleCcd(up, ua, ub, uc, u.P0(), u.P1(), Real(0.01), false, c));
	CHECK(c.n.y > Real(0.99));		// the vertex started above
	// ending close: only with proximity
	Motion e = m;
	e.y1[3] = Real(0.005);
	CHECK(!VertexTriangleCcd(p, a, b, t, e.P0(), e.P1(), Real(0.01), false, c));
	CHECK(VertexTriangleCcd(p, a, b, t, e.P0(), e.P1(), Real(0.01), true, c));
	// a tiny motion through the plane (nearly coplanar all along): the backup
	Motion tiny = m;
	tiny.y0[3] = Real(1e-7); tiny.y1[3] = Real(-1e-7);
	CHECK(VertexTriangleCcd(p, a, b, t, tiny.P0(), tiny.P1(), Real(0.01), false, c));
}

static void TestEdgeEdge() {
	Contact c;
	Motion m;
	const int p1 = m.Add(Vec3(-1, Real(0.1), Real(0.3)), Vec3(-1, Real(-0.1), Real(0.3)));
	const int p2 = m.Add(Vec3(1, Real(0.1), Real(0.3)), Vec3(1, Real(-0.1), Real(0.3)));
	const int q1 = m.Still(Vec3(Real(0.5), 0, -1)), q2 = m.Still(Vec3(Real(0.5), 0, 1));
	CHECK(EdgeEdgeCcd(p1, p2, q1, q2, m.P0(), m.P1(), Real(0.01), false, c));
	CHECK(near(c.w[0], -0.25, 1e-5) && near(c.w[1], -0.75, 1e-5) && near(c.w[2], 0.35, 1e-5) && near(c.w[3], 0.65, 1e-5));
	// separation n . sum w x at the start: positive (the side it started on)
	Real s0 = 0;
	for (int k = 0; k < 4; k++) s0 += c.w[k] * (m.P0())(c.i[k]).y * c.n.y;
	CHECK(s0 > 0);
	// passing the end of the other edge: nothing
	Motion n = m;
	n.z0[0] = n.z1[0] = n.z0[1] = n.z1[1] = Real(1.5);
	CHECK(!EdgeEdgeCcd(p1, p2, q1, q2, n.P0(), n.P1(), Real(0.01), true, c));
}

// two sheets, the upper one falling through the lower one in a step
static Cloth TwoSheets(int quads, Real gap) {
	GridDesc g;
	g.nx = g.ny = quads;
	g.size_u = g.size_v = 1;
	g.origin[0] = 0; g.origin[1] = 0; g.origin[2] = 0;
	Cloth a = MakeGrid(g);
	g.origin[0] = Real(0.013); g.origin[1] = gap; g.origin[2] = Real(0.017);
	const Cloth b = MakeGrid(g);
	const std::uint32_t n = std::uint32_t(a.num_particles());
	ParticleData& p = a.particles;
	for (std::size_t i = 0; i < b.num_particles(); i++) {
		p.x.push_back(b.particles.x[i]); p.y.push_back(b.particles.y[i]); p.z.push_back(b.particles.z[i]);
		p.vx.push_back(0); p.vy.push_back(0); p.vz.push_back(0);
		p.mass.push_back(b.particles.mass[i]); p.inv_mass.push_back(b.particles.inv_mass[i]);
	}
	for (std::uint32_t t : b.triangles) a.triangles.push_back(t + n);
	for (std::size_t i = 0; i < n; i++) p.set_mass(i, p.mass[i]);
	return a;
}

static void TestSelfCollision() {
	for (int lower_pinned = 0; lower_pinned < 2; lower_pinned++) {
		Cloth cloth = TwoSheets(8, Real(0.05));
		ParticleData& p = cloth.particles;
		const std::size_t half = p.size() / 2;
		if (lower_pinned)
			for (std::size_t i = 0; i < half; i++) cloth.Pin(std::uint32_t(i));
		const std::vector<Real> x0 = p.x, y0 = p.y, z0 = p.z;
		// the upper sheet tilts down through the lower one: one side ends 5 cm
		// below it, so the end positions intersect
		for (std::size_t i = half; i < p.size(); i++) p.y[i] -= Real(0.1) * p.x[i];
		SelfCollision self;
		self.Init(cloth);
		const Points start{ x0.data(), y0.data(), z0.data() }, end{ p.x.data(), p.y.data(), p.z.data() };
		CHECK(CountIntersections(self.mesh(), start) == 0);
		CHECK(CountIntersections(self.mesh(), end) > 0);
		std::vector<char> frozen;
		const SelfCollisionStats st = self.Resolve(start, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data(), &frozen);
		CHECK(st.contacts > 0);
		CHECK(CountIntersections(self.mesh(), end) == 0);
		// the upper sheet stays above the lower one: at every particle of the
		// upper sheet, above the lower sheet's particles around it
		bool above = true;
		for (std::size_t i = half; i < p.size(); i++)
			for (std::size_t j = 0; j < half; j++)
				if (std::fabs(p.x[i] - p.x[j]) < Real(0.07) && std::fabs(p.z[i] - p.z[j]) < Real(0.07) && !(p.y[i] > p.y[j]))
					above = false;
		CHECK(above);
		if (lower_pinned) for (std::size_t j = 0; j < half; j++) CHECK(p.y[j] == 0);
		std::printf("  two sheets (lower %s): %zu contacts, %d passes, %zu frozen\n", lower_pinned ? "pinned" : "free",
		            st.contacts, st.passes, st.frozen);
	}
	// rigid impact zones (#36): no resolve passes, so the crossings go
	// straight to the zones. The upper sheet tilting through the lower: free,
	// both sheets' particles in the crossing pairs move as rigid bodies, and
	// nothing crosses, nothing is put back, the momentum of the motion is
	// kept; the lower sheet pinned, the upper's zones stay where they started
	for (int lower_pinned = 0; lower_pinned < 2; lower_pinned++) {
		Cloth cloth = TwoSheets(8, Real(0.05));
		ParticleData& p = cloth.particles;
		const std::size_t half = p.size() / 2;
		if (lower_pinned)
			for (std::size_t i = 0; i < half; i++) cloth.Pin(std::uint32_t(i));
		const std::vector<Real> x0 = p.x, y0 = p.y, z0 = p.z;
		for (std::size_t i = half; i < p.size(); i++) { p.y[i] -= Real(0.1) * p.x[i]; p.x[i] += Real(0.02); }
		Vec3 momentum0(0, 0, 0);
		for (std::size_t i = 0; i < p.size(); i++)
			if (p.inv_mass[i] > 0) momentum0 += p.mass[i] * Vec3(p.x[i] - x0[i], p.y[i] - y0[i], p.z[i] - z0[i]);
		SelfCollision self;
		self.Init(cloth);
		self.passes = 0;
		const Points start{ x0.data(), y0.data(), z0.data() }, end{ p.x.data(), p.y.data(), p.z.data() };
		CHECK(CountIntersections(self.mesh(), end) > 0);
		std::vector<char> frozen;
		const SelfCollisionStats st = self.Resolve(start, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data(), &frozen);
		Vec3 momentum(0, 0, 0);
		for (std::size_t i = 0; i < p.size(); i++)
			if (p.inv_mass[i] > 0) momentum += p.mass[i] * Vec3(p.x[i] - x0[i], p.y[i] - y0[i], p.z[i] - z0[i]);
		std::printf("  impact zones (lower %s): %zu zones of %zu particles, %d iterations, %zu frozen; momentum (%.4f %.4f) -> (%.4f %.4f)\n",
		            lower_pinned ? "pinned" : "free", st.zones, st.zone_particles, st.zone_iterations, st.frozen,
		            double(momentum0.x), double(momentum0.y), double(momentum.x), double(momentum.y));
		CHECK(st.zones > 0 && st.zone_iterations > 0 && st.frozen == 0);
		CHECK(CountIntersections(self.mesh(), end) == 0);
		if (lower_pinned) {
			for (std::size_t j = 0; j < half; j++) CHECK(p.y[j] == 0);
		} else {
			CHECK(Length(momentum - momentum0) < Real(1e-4) * Length(momentum0));
		}
		// without the zones the last fail-safe puts the same particles back
		Cloth again = TwoSheets(8, Real(0.05));
		ParticleData& q = again.particles;
		if (lower_pinned)
			for (std::size_t i = 0; i < half; i++) again.Pin(std::uint32_t(i));
		for (std::size_t i = half; i < q.size(); i++) { q.y[i] -= Real(0.1) * q.x[i]; q.x[i] += Real(0.02); }
		SelfCollision plain;
		plain.Init(again);
		plain.passes = 0;
		plain.impact_zones = false;
		const SelfCollisionStats st2 = plain.Resolve(start, q.x.data(), q.y.data(), q.z.data(), q.inv_mass.data());
		CHECK(st2.frozen > 0 && st2.zones == 0);
		CHECK(CountIntersections(plain.mesh(), Points{ q.x.data(), q.y.data(), q.z.data() }) == 0);
	}

	// a cloth folded onto itself: each step moves one half towards the other;
	// it never passes through
	GridDesc g;
	g.nx = g.ny = 10;
	g.size_u = g.size_v = 1;
	Cloth fold = MakeGrid(g);
	ParticleData& p = fold.particles;
	SelfCollision self;
	self.Init(fold);
	self.thickness = Real(0.01);
	std::vector<char> far(p.size());
	for (std::size_t i = 0; i < p.size(); i++) far[i] = p.x[i] > g.origin[0] + Real(0.5) + Real(1e-6);
	std::size_t touched = 0;
	for (int step = 0; step < 40; step++) {		// 4 rad: the far half would pass through the near half
		const std::vector<Real> x0 = p.x, y0 = p.y, z0 = p.z;
		const Real angle = Real(0.1);		// the far half turns about the line half way across
		for (std::size_t i = 0; i < p.size(); i++) {
			const Real u = p.x[i] - (g.origin[0] + Real(0.5));
			if (far[i]) {
				const Real y = p.y[i] - g.origin[1];
				p.x[i] = g.origin[0] + Real(0.5) + u * std::cos(angle) - y * std::sin(angle);
				p.y[i] = g.origin[1] + u * std::sin(angle) + y * std::cos(angle);
			}
		}
		const Points start{ x0.data(), y0.data(), z0.data() };
		touched += self.Resolve(start, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data()).contacts;
		CHECK(CountIntersections(self.mesh(), Points{ p.x.data(), p.y.data(), p.z.data() }) == 0);
	}
	CHECK(touched > 0);
}

// two level sheets, 6 mm apart (thickness 1 cm): Gather() finds the pairs,
// ApplyGathered() moves the sheets apart to the thickness keeping their centre
// of mass, and ApplyGatheredFriction() takes back most of the upper sheet's sliding
static void TestGathered() {
	GridDesc g;
	g.nx = g.ny = 4;
	g.size_u = g.size_v = 1;
	g.axis_u[0] = 1; g.axis_u[1] = 0; g.axis_u[2] = 0;		// level, in x and z
	g.axis_v[0] = 0; g.axis_v[1] = 0; g.axis_v[2] = 1;
	g.origin[0] = 0; g.origin[1] = 0; g.origin[2] = 0;
	Cloth cloth = MakeGrid(g);
	g.origin[1] = Real(0.006);
	cloth.Append(MakeGrid(g));
	ParticleData& p = cloth.particles;
	const std::size_t half = p.size() / 2;
	std::vector<Real> x0(p.x.begin(), p.x.end()), y0(p.y.begin(), p.y.end()), z0(p.z.begin(), p.z.end());
	const Points start{ x0.data(), y0.data(), z0.data() };
	for (std::size_t i = half; i < p.size(); i++) p.x[i] += Real(0.001);		// the upper sheet slid 1 mm
	SelfCollision self;
	self.Init(cloth);
	self.thickness = Real(0.01);
	CHECK(self.Gather(start, Points{ p.x.data(), p.y.data(), p.z.data() }, 0) > 0);
	for (const Contact& c : self.gathered()) {
		bool lower = false, upper = false;		// every pair: one sheet against the other
		for (int k = 0; k < c.count; k++) (std::size_t(c.i[k]) < half ? lower : upper) = true;
		CHECK(lower && upper);
	}
	auto mean_y = [&](std::size_t from, std::size_t to) { Real m = 0; for (std::size_t i = from; i < to; i++) m += p.y[i]; return m / Real(to - from); };
	const Real centre = mean_y(0, p.size());
	for (int it = 0; it < 20; it++)
		self.ApplyGathered(p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data());
	CHECK(mean_y(half, p.size()) - mean_y(0, half) > Real(0.0099));
	CHECK(near(mean_y(0, p.size()), centre, Real(1e-6)));
	// 4 mm inside the thickness, friction 1 could take back more than the 1 mm
	// slide: the sheets (nearly) stick; a few sweeps, so not quite all of it
	self.ApplyGatheredFriction(start, 1, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data());
	Real slide = 0;
	for (std::size_t i = 0; i < half; i++) slide += (p.x[half + i] - x0[half + i]) - (p.x[i] - x0[i]);
	CHECK(std::fabs(slide / Real(half)) < Real(2e-4));
}

int main() {
	TestCubic();
	TestVertexTriangle();
	TestEdgeEdge();
	TestSelfCollision();
	TestGathered();
	std::printf("test_ccd: %d checks, %d failed\n", checks, failures);
	return failures ? 1 : 0;
}
