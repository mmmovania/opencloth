// Last modified: 17 December 2026
// test_tet_mesh: volumetric bodies (#56). The block of the 0.1 demo and a
// lopsided one:
//   * the counts of particles, tetrahedra, surface triangles and edges
//   * every tetrahedron has positive volume, and together they fill the box
//   * the lumped masses add up to density x volume, and pinned particles keep
//     inverse mass 0
//   * the surface is closed and consistently oriented: every surface edge is
//     used by exactly two triangles, once in each direction; the volume it
//     encloses (divergence theorem) is the box's, so the normals point out
//   * no surface triangle lies inside the box
//   * the indices of the 0.1 demo's particles and tetrahedra
//   * Cloth::Append shifts the tetrahedra
//
// Prints each failed check; returns 1 if any failed.
#include "opencloth/tet_mesh.h"
#include "opencloth/vec3.h"

#include <cmath>
#include <cstdio>
#include <map>

using namespace opencloth;

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond); failures++; } } while (0)

static bool Near(Real a, Real b, Real eps) { return std::fabs(a - b) <= eps; }
static Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }

static void CheckBlock(const TetBlockDesc& d) {
	const Cloth b = MakeTetBlock(d);
	const ParticleData& p = b.particles;
	const int cubes = d.nx * d.ny * d.nz;
	CHECK(p.size() == std::size_t((d.nx + 1) * (d.ny + 1) * (d.nz + 1)));
	CHECK(b.num_tets() == std::size_t(5 * cubes));
	// each face of the box: 2 triangles per square
	CHECK(b.num_triangles() == std::size_t(4 * (d.nx * d.ny + d.ny * d.nz + d.nz * d.nx)));
	CHECK(b.num_bending() == 0);
	CHECK(b.num_edges() == b.edges.size() / 2 && b.edge_rest.size() == b.num_edges());

	// volumes
	const Real box = d.nx * d.cell[0] * d.ny * d.cell[1] * d.nz * d.cell[2];
	Real smallest = 1e30;
	for (std::size_t t = 0; t < b.num_tets(); t++)
		smallest = std::fmin(smallest, TetVolume(p, b.tets, t));
	CHECK(smallest > 0);
	CHECK(Near(TotalVolume(b), box, Real(1e-5) * box));
	Real mass = 0;
	for (std::size_t i = 0; i < p.size(); i++) mass += p.mass[i];
	CHECK(Near(mass, d.density * box, Real(1e-4) * d.density * box));

	// the surface: every directed edge once, its reverse once
	std::map<std::pair<std::uint32_t, std::uint32_t>, int> directed;
	for (std::size_t t = 0; t < b.num_triangles(); t++)
		for (int k = 0; k < 3; k++)
			directed[std::make_pair(b.triangles[3 * t + k], b.triangles[3 * t + (k + 1) % 3])]++;
	bool closed = true;
	for (const auto& kv : directed) {
		auto rev = directed.find(std::make_pair(kv.first.second, kv.first.first));
		if (kv.second != 1 || rev == directed.end() || rev->second != 1)
			closed = false;
	}
	CHECK(closed);
	// enclosed volume: sum over triangles of x0 . (x1 x x2) / 6
	Real enclosed = 0;
	for (std::size_t t = 0; t < b.num_triangles(); t++)
		enclosed += Dot(Pos(p, b.triangles[3 * t]), Cross(Pos(p, b.triangles[3 * t + 1]), Pos(p, b.triangles[3 * t + 2]))) / 6;
	CHECK(Near(enclosed, box, Real(1e-5) * box));
	// every surface triangle lies on the box's boundary
	const Real lo[3] = { d.origin[0], d.origin[1], d.origin[2] };
	const Real hi[3] = { d.origin[0] + d.nx * d.cell[0], d.origin[1] + d.ny * d.cell[1], d.origin[2] + d.nz * d.cell[2] };
	bool on_boundary = true;
	for (std::size_t t = 0; t < b.num_triangles(); t++) {
		const Vec3 c = (Pos(p, b.triangles[3 * t]) + Pos(p, b.triangles[3 * t + 1]) + Pos(p, b.triangles[3 * t + 2])) / Real(3.0);
		const Real cc[3] = { c.x, c.y, c.z };
		bool any = false;
		for (int a = 0; a < 3; a++)
			any = any || Near(cc[a], lo[a], Real(1e-5)) || Near(cc[a], hi[a], Real(1e-5));
		on_boundary = on_boundary && any;
	}
	CHECK(on_boundary);
	std::printf("block %d x %d x %d: %zu particles, %zu tetrahedra, %zu surface triangles, %zu edges\n", d.nx, d.ny, d.nz,
	            p.size(), b.num_tets(), b.num_triangles(), b.num_edges());
}

int main() {
	CheckBlock(TetBlockDesc());		// the 0.1 demo's
	TetBlockDesc lopsided;
	lopsided.nx = 3; lopsided.ny = 4; lopsided.nz = 2;
	lopsided.cell[0] = Real(0.3); lopsided.cell[1] = Real(0.05); lopsided.cell[2] = Real(0.2);
	lopsided.origin[0] = -Real(1.0); lopsided.origin[1] = Real(2.0); lopsided.origin[2] = Real(0.5);
	lopsided.density = Real(30.0);
	CheckBlock(lopsided);

	// the 0.1 demo's order: particle (i, j, k) at (0.1 i, 0.5 + 0.1 k, -0.15 + 0.1 j),
	// and the first cube's first tetrahedron (p2, p0, p5, p1)
	const TetBlockDesc d;
	Cloth b = MakeTetBlock(d);
	const std::uint32_t q = TetBlockIndex(d, 2, 1, 3);
	CHECK(q == std::uint32_t((2 * 4 + 1) * 4 + 3));
	CHECK(Near(b.particles.x[q], Real(0.2), Real(1e-6)) && Near(b.particles.y[q], Real(0.8), Real(1e-6)) &&
	      Near(b.particles.z[q], -Real(0.05), Real(1e-6)));
	CHECK(b.tets[0] == TetBlockIndex(d, 1, 0, 0) + 1 && b.tets[1] == 0 && b.tets[2] == TetBlockIndex(d, 0, 1, 0) + 1 && b.tets[3] == 1);

	// pinning keeps inverse mass 0 when the masses are set again
	b.Pin(0);
	SetMassesFromDensity(b, Real(500.0));
	CHECK(b.particles.inv_mass[0] == 0 && b.particles.mass[0] > 0 && b.particles.inv_mass[1] > 0);

	// Append shifts the tetrahedra
	Cloth two = MakeTetBlock(d);
	const std::size_t n = two.particles.size(), nt = two.num_tets();
	two.Append(MakeTetBlock(d));
	CHECK(two.num_tets() == 2 * nt && two.tets[4 * nt] == two.tets[0] + n);

	if (failures)
		std::printf("%d check(s) failed\n", failures);
	else
		std::printf("all checks passed\n");
	return failures ? 1 : 0;
}
