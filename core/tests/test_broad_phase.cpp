// Last modified: 21 December 2026
// test_broad_phase: the BVH (also refitted) and the spatial hash find exactly
// the pairs whose boxes overlap, as testing all pairs does, on a flat, a
// folded and a crumpled cloth (#25, #26); a refitted tree grown loose is
// built again (#64). Run by ctest, or on its own; prints
// each failed check and returns 1 if any failed.
#include "opencloth/broad_phase.h"
#include "opencloth/cloth.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

using namespace opencloth;

static int failures = 0, checks = 0;
#define CHECK(cond) do { checks++; if (!(cond)) { failures++; \
	std::printf("%s:%d: check failed: %s\n", __FILE__, __LINE__, #cond); } } while (0)

// the pairs as a sorted list
static std::vector<std::pair<int, int>> Pairs(const std::vector<int>& v) {
	std::vector<std::pair<int, int>> p;
	for (std::size_t k = 0; k + 1 < v.size(); k += 2) p.push_back(std::make_pair(v[k], v[k + 1]));
	std::sort(p.begin(), p.end());
	return p;
}
static bool Same(const Candidates& a, const Candidates& b) { return Pairs(a.vt) == Pairs(b.vt) && Pairs(a.ee) == Pairs(b.ee); }

// a 4 m cloth of 'quads' quads; shape 0 flat, 1 folded like an accordion, 2 crumpled
static Cloth Shaped(int quads, int shape, Real phase) {
	GridDesc g;
	g.nx = g.ny = quads;
	Cloth c = MakeGrid(g);
	ParticleData& p = c.particles;
	for (std::size_t i = 0; i < p.size(); i++) {
		const Real u = (p.x[i] + 2) / 4, v = p.z[i] / 4;
		if (shape == 1) {			// folds of 0.3 m, the cloth pushed together to a third
			p.x[i] = -2 + Real(4.0 / 3) * u;
			p.y[i] = 5 + Real(0.3) * std::sin(Real(40) * u + phase);
		} else if (shape == 2) {	// a crumpled ball
			const Real a = Real(6.283) * u * 3 + phase, b = Real(3.1416) * v * 3;
			const Real r = Real(0.5) + Real(0.1) * std::sin(Real(7) * u + Real(5) * v);
			p.x[i] = r * std::cos(a) * std::sin(b) + Real(0.02) * std::sin(Real(97) * u);
			p.y[i] = 1 + r * std::cos(b);
			p.z[i] = r * std::sin(a) * std::sin(b) + Real(0.02) * std::cos(Real(89) * v);
		}
	}
	return c;
}

int main() {
	for (int shape = 0; shape < 3; shape++)
		for (int quads : { 6, 16 }) {
			Cloth c = Shaped(quads, shape, 0);
			const CollisionMesh mesh = MakeCollisionMesh(c);
			CHECK(mesh.num_edges() == std::size_t(3 * quads * quads + 2 * quads));		// a grid's triangle edges
			const Real spacing = Real(4.0) / quads, margin = Real(0.01);
			std::vector<Box> boxes;
			ParticleBoxes(Points{ c.particles.x.data(), c.particles.y.data(), c.particles.z.data() }, nullptr,
			              c.num_particles(), margin, boxes);
			Candidates all, bvh, hash;
			FindCandidatesBruteForce(mesh, boxes, all);
			BvhBroadPhase tree;
			tree.Find(mesh, boxes, bvh);
			CHECK(Same(all, bvh));
			HashBroadPhase grid(2 * spacing);
			grid.Find(mesh, boxes, hash);
			CHECK(Same(all, hash));
			grid.set_cell(spacing / 3);		// cells much smaller than the boxes
			grid.Find(mesh, boxes, hash);
			CHECK(Same(all, hash));
			// the same cloth moved on: the refitted tree, a tree built anew, the hash
			Cloth moved = Shaped(quads, shape, Real(0.7));
			const Points x0{ c.particles.x.data(), c.particles.y.data(), c.particles.z.data() };
			const Points x1{ moved.particles.x.data(), moved.particles.y.data(), moved.particles.z.data() };
			ParticleBoxes(x0, &x1, c.num_particles(), margin, boxes);
			FindCandidatesBruteForce(mesh, boxes, all);
			tree.Find(mesh, boxes, bvh);		// refitted
			CHECK(Same(all, bvh));
			tree.Rebuild();
			tree.Find(mesh, boxes, bvh);
			CHECK(Same(all, bvh));
			grid.set_cell(2 * spacing);
			grid.Find(mesh, boxes, hash);
			CHECK(Same(all, hash));
			if (shape > 0) CHECK(!all.vt.empty() && !all.ee.empty());		// the folds and the ball touch themselves
		}
	// a balanced tree: depth about log2 of the triangles
	Cloth c = Shaped(32, 0, 0);
	const CollisionMesh mesh = MakeCollisionMesh(c);
	std::vector<Box> boxes;
	ParticleBoxes(Points{ c.particles.x.data(), c.particles.y.data(), c.particles.z.data() }, nullptr, c.num_particles(), Real(0.01), boxes);
	BvhBroadPhase tree;
	Candidates out;
	tree.Find(mesh, boxes, out);
	CHECK(tree.triangle_tree().num_nodes() == 2 * mesh.num_triangles() - 1);
	CHECK(tree.triangle_tree().depth() <= 12);		// 2048 triangles: 11 levels

	// three cloths stacked 6 cm apart, as the benchmark's layers: the tree is
	// built over all three; a small motion keeps it (refitted), the top cloth
	// sliding 3 m away makes it loose, and it is built again
	{
		Cloth layers = Shaped(12, 0, 0);
		for (int k = 1; k < 3; k++) {
			Cloth more = Shaped(12, 0, 0);
			for (std::size_t i = 0; i < more.particles.size(); i++) more.particles.y[i] += Real(0.06) * Real(k);
			layers.Append(more);
		}
		const CollisionMesh m = MakeCollisionMesh(layers);
		ParticleData& p = layers.particles;
		BvhBroadPhase t;
		Candidates found, every;
		auto find = [&]() {
			ParticleBoxes(Points{ p.x.data(), p.y.data(), p.z.data() }, nullptr, p.size(), Real(0.01), boxes);
			t.Find(m, boxes, found);
			FindCandidatesBruteForce(m, boxes, every);
			return Same(found, every);
		};
		CHECK(find() && t.rebuilds() == 0);
		const Real built = t.triangle_tree().Looseness();
		for (std::size_t i = 0; i < p.size(); i++) p.x[i] += Real(0.01) * std::sin(Real(i));
		CHECK(find() && t.rebuilds() == 0);
		const std::size_t top = 2 * 169;
		for (std::size_t i = top; i < p.size(); i++) p.x[i] += 3;
		CHECK(find() && t.rebuilds() == 1);
		CHECK(t.triangle_tree().Looseness() < t.rebuild_looseness * built);
	}
	std::printf("test_broad_phase: %d checks, %d failed\n", checks, failures);
	return failures ? 1 : 0;
}
