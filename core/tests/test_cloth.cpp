// Last modified: 15 December 2026
// test_cloth: checks MakeGrid() and the Cloth helpers. Run by ctest, or on its
// own; it prints each failed check and returns 1 if any failed.
//
// Besides general properties (counts, masses, rest lengths, mesh topology), it
// compares the grid with a copy of the loops the demos use to build their cloth
// (OpenCloth_PBD_SelfCollision_CCD, OpenCloth_PositionBasedDynamics and the
// mass-spring demos), so a demo moving to the core keeps the same data.
#include "opencloth/cloth.h"

#include <cmath>
#include <cstdio>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace opencloth;

static int failures = 0;
static int checks = 0;

#define CHECK(cond) do { checks++; if (!(cond)) { failures++; \
	std::printf("%s:%d: check failed: %s\n", __FILE__, __LINE__, #cond); } } while (0)

static bool near(float a, float b, float tol = 1e-5f) { return std::fabs(a - b) <= tol * (1.0f + std::fabs(b)); }

// ---------------------------------------------------------------- the demos' loops
// copied from standalone_demos/OpenCloth_PBD_SelfCollision_CCD/main.cpp (InitScene, ComputeMasses)
struct DemoGrid {
	std::vector<float> px, py, pz, mass;
	std::vector<std::pair<int, int>> links;		// distance constraints / springs
	std::vector<int> tris;
	std::vector<int> bend;						// (p1, p2, p3) as in AddBendingConstraint
};

static DemoGrid DemoLoops(int numX, int numY, float sizeX, float sizeY, float gsm) {
	DemoGrid g;
	const int u = numX + 1, v = numY + 1;
	auto getIndex = [&](int i, int j) { return j*(numX+1) + i; };
	for (int j = 0; j <= numY; j++)
		for (int i = 0; i <= numX; i++) {
			float fx = float(i)/(u-1), fy = float(j)/(v-1);
			g.px.push_back((fx*2-1)*sizeX/2);
			g.py.push_back(sizeY + 1);
			g.pz.push_back(fy*sizeY);
		}
	const float density = gsm / 1000.0f;
	const float quad_mass = density * (sizeX / numX) * (sizeY / numY);
	g.mass.assign(u*v, 0.0f);
	for (int j = 0; j < numY; j++)
		for (int i = 0; i < numX; i++) {
			int i0 = j * (numX + 1) + i, i1 = i0 + 1, i2 = i0 + (numX + 1), i3 = i2 + 1;
			g.mass[i0] += 0.25f * quad_mass; g.mass[i1] += 0.25f * quad_mass;
			g.mass[i2] += 0.25f * quad_mass; g.mass[i3] += 0.25f * quad_mass;
		}
	for (int l1 = 0; l1 < v; l1++)
		for (int l2 = 0; l2 < (u - 1); l2++)
			g.links.push_back({(l1 * u) + l2, (l1 * u) + l2 + 1});
	for (int l1 = 0; l1 < u; l1++)
		for (int l2 = 0; l2 < (v - 1); l2++)
			g.links.push_back({(l2 * u) + l1, ((l2 + 1) * u) + l1});
	for (int l1 = 0; l1 < (v - 1); l1++)
		for (int l2 = 0; l2 < (u - 1); l2++) {
			g.links.push_back({(l1 * u) + l2, ((l1 + 1) * u) + l2 + 1});
			g.links.push_back({((l1 + 1) * u) + l2, (l1 * u) + l2 + 1});
		}
	for (int i = 0; i <= numX; i++)
		for (int j = 0; j < numY-1; j++)
			g.bend.insert(g.bend.end(), {getIndex(i,j), getIndex(i,(j+2)), getIndex(i,j+1)});
	for (int i = 0; i < numX-1; i++)
		for (int j = 0; j <= numY; j++)
			g.bend.insert(g.bend.end(), {getIndex(i,j), getIndex(i+2,j), getIndex(i+1,j)});
	for (int i = 0; i < numY; i++)
		for (int j = 0; j < numX; j++) {
			int i0 = i * (numX+1) + j, i1 = i0 + 1, i2 = i0 + (numX+1), i3 = i2 + 1;
			if ((j+i)%2) g.tris.insert(g.tris.end(), {i0, i2, i1, i1, i2, i3});
			else         g.tris.insert(g.tris.end(), {i0, i2, i3, i0, i3, i1});
		}
	return g;
}

// the cloth of the hanging-cloth scenes, built the way the demos place it
static GridDesc DemoDesc(int nx, int ny, float sx, float sy) {
	GridDesc d;
	d.nx = nx; d.ny = ny; d.size_u = sx; d.size_v = sy;
	d.origin[0] = -sx / 2; d.origin[1] = sy + 1; d.origin[2] = 0;
	return d;
}

static void TestMatchesDemos(int nx, int ny, float sx, float sy) {
	const DemoGrid g = DemoLoops(nx, ny, sx, sy, 200.0f);
	const Cloth c = MakeGrid(DemoDesc(nx, ny, sx, sy));
	const ParticleData& p = c.particles;

	CHECK(p.size() == g.px.size());
	bool pos_ok = true, mass_ok = true;
	for (std::size_t i = 0; i < p.size() && i < g.px.size(); i++) {
		pos_ok = pos_ok && near(p.x[i], g.px[i]) && near(p.y[i], g.py[i]) && near(p.z[i], g.pz[i]);
		mass_ok = mass_ok && near(p.mass[i], g.mass[i]) && near(p.inv_mass[i], 1.0f / g.mass[i]);
	}
	CHECK(pos_ok);
	CHECK(mass_ok);

	CHECK(c.num_edges() == g.links.size());
	bool edges_ok = c.num_edges() == g.links.size();
	for (std::size_t e = 0; edges_ok && e < g.links.size(); e++)
		edges_ok = int(c.edges[2*e]) == g.links[e].first && int(c.edges[2*e+1]) == g.links[e].second;
	CHECK(edges_ok);

	CHECK(c.triangles.size() == g.tris.size());
	bool tris_ok = c.triangles.size() == g.tris.size();
	for (std::size_t k = 0; tris_ok && k < g.tris.size(); k++)
		tris_ok = int(c.triangles[k]) == g.tris[k];
	CHECK(tris_ok);

	CHECK(c.bending.size() == g.bend.size());
	bool bend_ok = c.bending.size() == g.bend.size();
	for (std::size_t k = 0; bend_ok && k < g.bend.size(); k++)
		bend_ok = int(c.bending[k]) == g.bend[k];
	CHECK(bend_ok);
}

// ---------------------------------------------------------------- general properties
static void TestGrid(int nx, int ny, float su, float sv, Diagonal diag) {
	GridDesc d;
	d.nx = nx; d.ny = ny; d.size_u = su; d.size_v = sv; d.diagonal = diag;
	// a tilted plane: u along (0.6, 0.8, 0), v along z
	d.axis_u[0] = 0.6f; d.axis_u[1] = 0.8f; d.axis_u[2] = 0.0f;
	d.origin[0] = 1; d.origin[1] = 2; d.origin[2] = 3;
	const Cloth c = MakeGrid(d);
	const ParticleData& p = c.particles;
	const std::size_t n = std::size_t(nx + 1) * (ny + 1);

	// counts
	CHECK(c.num_particles() == n);
	CHECK(p.x.size() == n && p.y.size() == n && p.z.size() == n);
	CHECK(p.vx.size() == n && p.vy.size() == n && p.vz.size() == n);
	CHECK(p.mass.size() == n && p.inv_mass.size() == n);
	const std::size_t structural = std::size_t(nx) * (ny + 1) + std::size_t(ny) * (nx + 1);
	const std::size_t shear = 2 * std::size_t(nx) * ny;
	CHECK(c.num_edges() == structural + shear);
	CHECK(c.edges.size() == 2 * c.num_edges() && c.edge_rest.size() == c.num_edges());
	std::size_t n_struct = 0;
	for (EdgeKind k : c.edge_kind) n_struct += (k == EdgeKind::Structural);
	CHECK(n_struct == structural);
	CHECK(c.num_triangles() == 2 * std::size_t(nx) * ny);
	const std::size_t bends = std::size_t(nx + 1) * (ny > 1 ? ny - 1 : 0) + std::size_t(nx > 1 ? nx - 1 : 0) * (ny + 1);
	CHECK(c.num_bending() == bends);
	CHECK(c.bending.size() == 3 * bends);
	CHECK(c.pinned.empty());

	// every index in range
	bool range_ok = true;
	for (auto i : c.edges) range_ok = range_ok && i < n;
	for (auto i : c.triangles) range_ok = range_ok && i < n;
	for (auto i : c.bending) range_ok = range_ok && i < n;
	CHECK(range_ok);

	// positions: corners where GridDesc says
	const std::uint32_t last = GridIndex(nx, nx, ny);
	CHECK(near(p.x[0], 1) && near(p.y[0], 2) && near(p.z[0], 3));
	CHECK(near(p.x[last], 1 + 0.6f*su) && near(p.y[last], 2 + 0.8f*su) && near(p.z[last], 3 + sv));

	// velocities zero; total mass = gsm * area; inverse masses match
	bool vel_ok = true, inv_ok = true;
	double total = 0;
	for (std::size_t i = 0; i < n; i++) {
		vel_ok = vel_ok && p.vx[i] == 0 && p.vy[i] == 0 && p.vz[i] == 0;
		inv_ok = inv_ok && p.mass[i] > 0 && near(p.inv_mass[i] * p.mass[i], 1.0f);
		total += p.mass[i];
	}
	CHECK(vel_ok);
	CHECK(inv_ok);
	CHECK(near(float(total), d.gsm / 1000.0f * su * sv, 1e-4f));
	// interior particle = 4 corner particles' worth, corner = a quarter quad
	const float quad = d.gsm / 1000.0f * (su / nx) * (sv / ny);
	CHECK(near(p.mass[0], 0.25f * quad));
	if (nx > 1 && ny > 1)
		CHECK(near(p.mass[GridIndex(nx, 1, 1)], quad));

	// rest lengths: structural = grid spacing, shear = quad diagonal, bending = 2 spacings
	const float du = su / nx, dv = sv / ny, diag_len = std::sqrt(du*du + dv*dv);
	bool rest_ok = true;
	for (std::size_t e = 0; e < c.num_edges(); e++) {
		const std::uint32_t a = c.edges[2*e], b = c.edges[2*e+1];
		const bool along_u = (b - a == 1u);
		const float want = (c.edge_kind[e] == EdgeKind::Shear) ? diag_len : (along_u ? du : dv);
		rest_ok = rest_ok && near(c.edge_rest[e], want, 1e-4f) && near(c.edge_rest[e], p.distance(a, b));
	}
	CHECK(rest_ok);
	bool bend_ok = true;
	for (std::size_t b = 0; b < c.num_bending(); b++) {
		const std::uint32_t pa = c.bending[3*b], pb = c.bending[3*b+1], pm = c.bending[3*b+2];
		const bool along_u = (pb - pa == 2u);
		bend_ok = bend_ok && pm * 2 == pa + pb		// the middle particle
			&& near(c.bending_rest[b], along_u ? 2*du : 2*dv, 1e-4f);
	}
	CHECK(bend_ok);

	// triangles: non-degenerate, all facing the same way (along axis_v x axis_u),
	// covering the cloth's area exactly
	const float nrm[3] = { d.axis_v[1]*d.axis_u[2] - d.axis_v[2]*d.axis_u[1],
	                       d.axis_v[2]*d.axis_u[0] - d.axis_v[0]*d.axis_u[2],
	                       d.axis_v[0]*d.axis_u[1] - d.axis_v[1]*d.axis_u[0] };
	bool facing_ok = true;
	double area = 0;
	for (std::size_t t = 0; t < c.num_triangles(); t++) {
		const std::uint32_t a = c.triangles[3*t], b = c.triangles[3*t+1], e = c.triangles[3*t+2];
		const float ux = p.x[b]-p.x[a], uy = p.y[b]-p.y[a], uz = p.z[b]-p.z[a];
		const float wx = p.x[e]-p.x[a], wy = p.y[e]-p.y[a], wz = p.z[e]-p.z[a];
		const float cx = uy*wz - uz*wy, cy = uz*wx - ux*wz, cz = ux*wy - uy*wx;
		facing_ok = facing_ok && (cx*nrm[0] + cy*nrm[1] + cz*nrm[2]) > 0 && a != b && b != e && a != e;
		area += 0.5 * std::sqrt(double(cx)*cx + double(cy)*cy + double(cz)*cz);
	}
	CHECK(facing_ok);
	CHECK(near(float(area), su * sv, 1e-4f));

	// mesh edges: V - E + F = 1 for a disc; border edges belong to one triangle
	const std::vector<std::uint32_t> me = UniqueTriangleEdges(c.triangles);
	const std::size_t E = me.size() / 2;
	CHECK(E == 3 * std::size_t(nx) * ny + nx + ny);
	CHECK(long(n) - long(E) + long(c.num_triangles()) == 1);
	std::set<std::pair<std::uint32_t, std::uint32_t>> unique;
	bool ordered = true;
	for (std::size_t e = 0; e < E; e++) {
		ordered = ordered && me[2*e] < me[2*e+1];
		unique.insert({me[2*e], me[2*e+1]});
	}
	CHECK(ordered);
	CHECK(unique.size() == E);

	// options: no shear edges, no bending
	GridDesc d2 = d;
	d2.shear = false; d2.bend = false;
	const Cloth c2 = MakeGrid(d2);
	CHECK(c2.num_edges() == structural);
	CHECK(c2.num_bending() == 0 && c2.bending.empty() && c2.bending_rest.empty());
}

static void TestUniformDiagonal() {
	GridDesc d;
	d.nx = 3; d.ny = 2; d.diagonal = Diagonal::Uniform;
	const Cloth c = MakeGrid(d);
	// every quad split along i0-i3: its first triangle is (i0, i2, i3)
	bool ok = true;
	for (int j = 0; j < d.ny; j++)
		for (int i = 0; i < d.nx; i++) {
			const std::size_t q = std::size_t(j * d.nx + i) * 6;
			ok = ok && c.triangles[q] == GridIndex(d.nx, i, j) && c.triangles[q+2] == GridIndex(d.nx, i+1, j+1);
		}
	CHECK(ok);
}

static void TestPin() {
	GridDesc d;
	d.nx = 4; d.ny = 3;
	Cloth c = MakeGrid(d);
	const float m = c.particles.mass[4];
	c.Pin(0);
	c.Pin(4);
	c.Pin(4);	// twice: still once in the list
	CHECK(c.pinned.size() == 2);
	CHECK(c.IsPinned(0) && c.IsPinned(4) && !c.IsPinned(1));
	CHECK(c.particles.inv_mass[0] == 0.0f && c.particles.inv_mass[4] == 0.0f);
	CHECK(c.particles.mass[4] == m);		// the mass is kept
	c.Unpin(4);
	CHECK(c.pinned.size() == 1 && !c.IsPinned(4));
	CHECK(near(c.particles.inv_mass[4], 1.0f / m));
	c.Unpin(4);	// not pinned: nothing happens
	CHECK(c.pinned.size() == 1);
}

static void TestRestLengths() {
	GridDesc d;
	d.nx = 2; d.ny = 2;
	Cloth c = MakeGrid(d);
	// stretch the cloth to twice its size along x: rest lengths follow on request
	for (std::size_t i = 0; i < c.num_particles(); i++)
		c.particles.x[i] *= 2.0f;
	CHECK(near(c.edge_rest[0], 2.0f));		// unchanged until recomputed
	c.ComputeRestLengths();
	CHECK(near(c.edge_rest[0], 4.0f));
	CHECK(near(c.bending_rest[c.num_bending() - 1], 8.0f));	// the last triple runs along u
}

static void TestVec3Array() {
	Vec3Array a;
	a.resize(3);
	CHECK(a.size() == 3 && a.x.size() == 3 && a.y.size() == 3 && a.z.size() == 3);
	CHECK(a.x[2] == 0.0f && a.y[2] == 0.0f && a.z[2] == 0.0f);
	a.set(1, 1.0f, 2.0f, 3.0f);
	CHECK(a.x[1] == 1.0f && a.y[1] == 2.0f && a.z[1] == 3.0f);
	a.resize(2);	// resizing clears
	CHECK(a.size() == 2 && a.x[1] == 0.0f);
}

static void TestInvalid() {
	GridDesc d;
	d.nx = 0;
	bool threw = false;
	try { MakeGrid(d); } catch (const std::exception&) { threw = true; }
	CHECK(threw);
}

int main() {
	// the demos' cloth sizes: hanging cloth, ribbons, the sphere scene's cloth
	TestMatchesDemos(20, 20, 4.0f, 4.0f);
	TestMatchesDemos(30, 30, 4.0f, 4.0f);
	TestMatchesDemos(4, 78, 0.4f, 7.8f);
	TestMatchesDemos(40, 40, 3.2f, 3.2f);
	TestMatchesDemos(2, 500, 0.4f, 50.05f);

	TestGrid(1, 1, 1.0f, 1.0f, Diagonal::Alternating);
	TestGrid(1, 5, 0.5f, 3.0f, Diagonal::Alternating);
	TestGrid(7, 3, 2.0f, 1.5f, Diagonal::Alternating);
	TestGrid(20, 20, 4.0f, 4.0f, Diagonal::Uniform);
	TestGrid(64, 48, 3.0f, 2.0f, Diagonal::Alternating);
	TestUniformDiagonal();
	TestPin();
	TestRestLengths();
	TestVec3Array();
	TestInvalid();

	std::printf("test_cloth: %d checks, %d failed\n", checks, failures);
	return failures ? 1 : 0;
}
