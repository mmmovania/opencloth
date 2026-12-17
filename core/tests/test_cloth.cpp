// Last modified: 17 December 2026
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

static bool near(Real a, Real b, Real tol = Real(1e-5)) { return std::fabs(a - b) <= tol * (Real(1.0) + std::fabs(b)); }

// ---------------------------------------------------------------- the demos' loops
// copied from the 0.1 demo OpenCloth_PBD_SelfCollision_CCD (InitScene, ComputeMasses; in the v0.4 tag)
struct DemoGrid {
	std::vector<Real> px, py, pz, mass;
	std::vector<std::pair<int, int>> links;		// distance constraints / springs
	std::vector<int> tris;
	std::vector<int> bend;						// (p1, p2, p3) as in AddBendingConstraint
};

static DemoGrid DemoLoops(int numX, int numY, Real sizeX, Real sizeY, Real gsm) {
	DemoGrid g;
	const int u = numX + 1, v = numY + 1;
	auto getIndex = [&](int i, int j) { return j*(numX+1) + i; };
	for (int j = 0; j <= numY; j++)
		for (int i = 0; i <= numX; i++) {
			Real fx = Real(i)/(u-1), fy = Real(j)/(v-1);
			g.px.push_back((fx*2-1)*sizeX/2);
			g.py.push_back(sizeY + 1);
			g.pz.push_back(fy*sizeY);
		}
	const Real density = gsm / Real(1000.0);
	const Real quad_mass = density * (sizeX / numX) * (sizeY / numY);
	g.mass.assign(u*v, Real(0.0));
	for (int j = 0; j < numY; j++)
		for (int i = 0; i < numX; i++) {
			int i0 = j * (numX + 1) + i, i1 = i0 + 1, i2 = i0 + (numX + 1), i3 = i2 + 1;
			g.mass[i0] += Real(0.25) * quad_mass; g.mass[i1] += Real(0.25) * quad_mass;
			g.mass[i2] += Real(0.25) * quad_mass; g.mass[i3] += Real(0.25) * quad_mass;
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
static GridDesc DemoDesc(int nx, int ny, Real sx, Real sy) {
	GridDesc d;
	d.nx = nx; d.ny = ny; d.size_u = sx; d.size_v = sy;
	d.origin[0] = -sx / 2; d.origin[1] = sy + 1; d.origin[2] = 0;
	return d;
}

static void TestMatchesDemos(int nx, int ny, Real sx, Real sy) {
	const DemoGrid g = DemoLoops(nx, ny, sx, sy, Real(200.0));
	const Cloth c = MakeGrid(DemoDesc(nx, ny, sx, sy));
	const ParticleData& p = c.particles;

	CHECK(p.size() == g.px.size());
	bool pos_ok = true, mass_ok = true;
	for (std::size_t i = 0; i < p.size() && i < g.px.size(); i++) {
		pos_ok = pos_ok && near(p.x[i], g.px[i]) && near(p.y[i], g.py[i]) && near(p.z[i], g.pz[i]);
		mass_ok = mass_ok && near(p.mass[i], g.mass[i]) && near(p.inv_mass[i], Real(1.0) / g.mass[i]);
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
static void TestGrid(int nx, int ny, Real su, Real sv, Diagonal diag) {
	GridDesc d;
	d.nx = nx; d.ny = ny; d.size_u = su; d.size_v = sv; d.diagonal = diag;
	// a tilted plane: u along (0.6, 0.8, 0), v along z
	d.axis_u[0] = Real(0.6); d.axis_u[1] = Real(0.8); d.axis_u[2] = Real(0.0);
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
	CHECK(near(p.x[last], 1 + Real(0.6)*su) && near(p.y[last], 2 + Real(0.8)*su) && near(p.z[last], 3 + sv));

	// velocities zero; total mass = gsm * area; inverse masses match
	bool vel_ok = true, inv_ok = true;
	double total = 0;
	for (std::size_t i = 0; i < n; i++) {
		vel_ok = vel_ok && p.vx[i] == 0 && p.vy[i] == 0 && p.vz[i] == 0;
		inv_ok = inv_ok && p.mass[i] > 0 && near(p.inv_mass[i] * p.mass[i], Real(1.0));
		total += p.mass[i];
	}
	CHECK(vel_ok);
	CHECK(inv_ok);
	CHECK(near(Real(total), d.gsm / Real(1000.0) * su * sv, Real(1e-4)));
	// interior particle = 4 corner particles' worth, corner = a quarter quad
	const Real quad = d.gsm / Real(1000.0) * (su / nx) * (sv / ny);
	CHECK(near(p.mass[0], Real(0.25) * quad));
	if (nx > 1 && ny > 1)
		CHECK(near(p.mass[GridIndex(nx, 1, 1)], quad));

	// rest lengths: structural = grid spacing, shear = quad diagonal, bending = 2 spacings
	const Real du = su / nx, dv = sv / ny, diag_len = std::sqrt(du*du + dv*dv);
	bool rest_ok = true;
	for (std::size_t e = 0; e < c.num_edges(); e++) {
		const std::uint32_t a = c.edges[2*e], b = c.edges[2*e+1];
		const bool along_u = (b - a == 1u);
		const Real want = (c.edge_kind[e] == EdgeKind::Shear) ? diag_len : (along_u ? du : dv);
		rest_ok = rest_ok && near(c.edge_rest[e], want, Real(1e-4)) && near(c.edge_rest[e], p.distance(a, b));
	}
	CHECK(rest_ok);
	bool bend_ok = true;
	for (std::size_t b = 0; b < c.num_bending(); b++) {
		const std::uint32_t pa = c.bending[3*b], pb = c.bending[3*b+1], pm = c.bending[3*b+2];
		const bool along_u = (pb - pa == 2u);
		bend_ok = bend_ok && pm * 2 == pa + pb		// the middle particle
			&& near(c.bending_rest[b], along_u ? 2*du : 2*dv, Real(1e-4));
	}
	CHECK(bend_ok);

	// triangles: non-degenerate, all facing the same way (along axis_v x axis_u),
	// covering the cloth's area exactly
	const Real nrm[3] = { d.axis_v[1]*d.axis_u[2] - d.axis_v[2]*d.axis_u[1],
	                       d.axis_v[2]*d.axis_u[0] - d.axis_v[0]*d.axis_u[2],
	                       d.axis_v[0]*d.axis_u[1] - d.axis_v[1]*d.axis_u[0] };
	bool facing_ok = true;
	double area = 0;
	for (std::size_t t = 0; t < c.num_triangles(); t++) {
		const std::uint32_t a = c.triangles[3*t], b = c.triangles[3*t+1], e = c.triangles[3*t+2];
		const Real ux = p.x[b]-p.x[a], uy = p.y[b]-p.y[a], uz = p.z[b]-p.z[a];
		const Real wx = p.x[e]-p.x[a], wy = p.y[e]-p.y[a], wz = p.z[e]-p.z[a];
		const Real cx = uy*wz - uz*wy, cy = uz*wx - ux*wz, cz = ux*wy - uy*wx;
		facing_ok = facing_ok && (cx*nrm[0] + cy*nrm[1] + cz*nrm[2]) > 0 && a != b && b != e && a != e;
		area += 0.5 * std::sqrt(double(cx)*cx + double(cy)*cy + double(cz)*cz);
	}
	CHECK(facing_ok);
	CHECK(near(Real(area), su * sv, Real(1e-4)));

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
	const Real m = c.particles.mass[4];
	c.Pin(0);
	c.Pin(4);
	c.Pin(4);	// twice: still once in the list
	CHECK(c.pinned.size() == 2);
	CHECK(c.IsPinned(0) && c.IsPinned(4) && !c.IsPinned(1));
	CHECK(c.particles.inv_mass[0] == Real(0.0) && c.particles.inv_mass[4] == Real(0.0));
	CHECK(c.particles.mass[4] == m);		// the mass is kept
	c.Unpin(4);
	CHECK(c.pinned.size() == 1 && !c.IsPinned(4));
	CHECK(near(c.particles.inv_mass[4], Real(1.0) / m));
	c.Unpin(4);	// not pinned: nothing happens
	CHECK(c.pinned.size() == 1);
}

static void TestRestLengths() {
	GridDesc d;
	d.nx = 2; d.ny = 2;
	Cloth c = MakeGrid(d);
	// stretch the cloth to twice its size along x: rest lengths follow on request
	for (std::size_t i = 0; i < c.num_particles(); i++)
		c.particles.x[i] *= Real(2.0);
	CHECK(near(c.edge_rest[0], Real(2.0)));		// unchanged until recomputed
	c.ComputeRestLengths();
	CHECK(near(c.edge_rest[0], Real(4.0)));
	CHECK(near(c.bending_rest[c.num_bending() - 1], Real(8.0)));	// the last triple runs along u
}

static void TestVec3Array() {
	Vec3Array a;
	a.resize(3);
	CHECK(a.size() == 3 && a.x.size() == 3 && a.y.size() == 3 && a.z.size() == 3);
	CHECK(a.x[2] == Real(0.0) && a.y[2] == Real(0.0) && a.z[2] == Real(0.0));
	a.set(1, Real(1.0), Real(2.0), Real(3.0));
	CHECK(a.x[1] == Real(1.0) && a.y[1] == Real(2.0) && a.z[1] == Real(3.0));
	a.resize(2);	// resizing clears
	CHECK(a.size() == 2 && a.x[1] == Real(0.0));
}

static void TestAppend() {
	GridDesc g;
	g.nx = 3; g.ny = 2;
	Cloth a = MakeGrid(g);
	a.Pin(0);
	g.nx = g.ny = 2;
	Cloth b = MakeGrid(g);
	b.Pin(4);
	const std::size_t na = a.num_particles(), ea = a.num_edges(), ta = a.num_triangles(), ba = a.num_bending();
	a.Append(b);
	CHECK(a.num_particles() == na + b.num_particles());
	CHECK(a.num_edges() == ea + b.num_edges() && a.num_triangles() == ta + b.num_triangles() && a.num_bending() == ba + b.num_bending());
	CHECK(a.edges[2 * ea] == b.edges[0] + na && a.triangles[3 * ta + 2] == b.triangles[2] + na && a.bending[3 * ba] == b.bending[0] + na);
	CHECK(a.IsPinned(0) && a.IsPinned(std::uint32_t(na + 4)) && !a.IsPinned(std::uint32_t(na)));
	CHECK(a.particles.inv_mass[na + 4] == 0 && a.particles.x[na + 1] == b.particles.x[1]);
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
	TestMatchesDemos(20, 20, Real(4.0), Real(4.0));
	TestMatchesDemos(30, 30, Real(4.0), Real(4.0));
	TestMatchesDemos(4, 78, Real(0.4), Real(7.8));
	TestMatchesDemos(40, 40, Real(3.2), Real(3.2));
	TestMatchesDemos(2, 500, Real(0.4), Real(50.05));

	TestGrid(1, 1, Real(1.0), Real(1.0), Diagonal::Alternating);
	TestGrid(1, 5, Real(0.5), Real(3.0), Diagonal::Alternating);
	TestGrid(7, 3, Real(2.0), Real(1.5), Diagonal::Alternating);
	TestGrid(20, 20, Real(4.0), Real(4.0), Diagonal::Uniform);
	TestGrid(64, 48, Real(3.0), Real(2.0), Diagonal::Alternating);
	TestUniformDiagonal();
	TestPin();
	TestRestLengths();
	TestVec3Array();
	TestAppend();
	TestInvalid();

	std::printf("test_cloth: %d checks, %d failed\n", checks, failures);
	return failures ? 1 : 0;
}
