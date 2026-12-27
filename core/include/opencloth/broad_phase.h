// Last modified: 27 December 2026
// opencloth/broad_phase.h: the broad phase of self-collision (#25, #26). Out
// of all vertex-triangle and edge-edge pairs of a cloth, it finds the few
// whose boxes overlap; the narrow phase (opencloth/proximity.h, and the CCD of
// #28) tests only those.
//
// Every particle gets a box: where it is at the start and at the end of the
// step, grown by a margin (the thickness, and how far a response may move it).
// A triangle's or an edge's box covers its particles' boxes. Two broad phases
// find the same pairs from the same boxes:
//   Bvh / BvhBroadPhase: a bounding volume hierarchy over the triangles and
//       one over the edges, built once (median split on the longest axis) and
//       then refitted every step: the cloth's topology never changes, so only
//       the boxes move (Teschner et al., "Collision Detection for Deformable
//       Objects", Eurographics STAR 2004)
//   SpatialHash / HashBroadPhase: every box is entered into the cells of a
//       uniform grid it overlaps, the cells hashed into a table and sorted by
//       a counting sort (Teschner et al., "Optimized Spatial Hashing for
//       Collision Detection of Deformable Objects", VMV 2003); from the 0.1
//       demo OpenCloth_PBD_SelfCollision_CCD
// core/tests/bench_broad_phase.cpp compares them.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/contact.h"
#include "opencloth/vec3.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace opencloth {

// an axis-aligned box
struct Box {
	Vec3 lo = Vec3(Real(1e30), Real(1e30), Real(1e30));
	Vec3 hi = Vec3(-Real(1e30), -Real(1e30), -Real(1e30));
	void Add(const Vec3& p) {
		lo = Vec3(p.x < lo.x ? p.x : lo.x, p.y < lo.y ? p.y : lo.y, p.z < lo.z ? p.z : lo.z);
		hi = Vec3(p.x > hi.x ? p.x : hi.x, p.y > hi.y ? p.y : hi.y, p.z > hi.z ? p.z : hi.z);
	}
	void Add(const Box& b) {
		Add(b.lo);
		Add(b.hi);
	}
	void Grow(Real d) { lo = lo - Vec3(d, d, d); hi = hi + Vec3(d, d, d); }
	bool Overlaps(const Box& b) const {
		return lo.x <= b.hi.x && b.lo.x <= hi.x && lo.y <= b.hi.y && b.lo.y <= hi.y && lo.z <= b.hi.z && b.lo.z <= hi.z;
	}
	Vec3 Centre() const { return Real(0.5) * (lo + hi); }
};

// What collides: the cloth's triangles and their edges (each once; the shear
// links of a grid that are not triangle edges are not part of the surface).
struct CollisionMesh {
	std::vector<std::uint32_t> triangles;	// three particles each
	std::vector<std::uint32_t> edges;		// two particles each
	std::size_t num_particles = 0;
	std::size_t num_triangles() const { return triangles.size() / 3; }
	std::size_t num_edges() const { return edges.size() / 2; }
};
CollisionMesh MakeCollisionMesh(const Cloth& cloth);

// The boxes of the particles: their positions in x (and in x_end, if given:
// the end of the step), grown by 'margin'.
void ParticleBoxes(const Points& x, const Points* x_end, std::size_t n, Real margin, std::vector<Box>& out);

// The pairs to test, each once: a vertex and a triangle it is not part of
// (vt[2k] = vertex, vt[2k+1] = triangle), and two edges without a shared
// particle (ee[2k] < ee[2k+1]).
struct Candidates {
	std::vector<int> vt, ee;
	void clear() { vt.clear(); ee.clear(); }
};

// the 12 edges of a box as 24 points (x, y, z each) appended to 'out', for
// drawing it with lines
void AppendBoxLines(const Box& b, std::vector<float>& out);

// ---------------------------------------------------------------- BVH
class Bvh {
public:
	// a tree over the boxes, the primitives' order kept in Leaf()
	void Build(const std::vector<Box>& boxes);
	// the same tree, the nodes' boxes from new primitive boxes (same count)
	void Refit(const std::vector<Box>& boxes);
	// calls f(primitive) for every primitive whose box overlaps 'box'
	// (a node goes on the stack only if its box overlaps, and the last one a
	// node would push is taken next without pushing it: the order of testing
	// every node as it comes off the stack, with less work)
	template <class F>
	void Query(const Box& box, F f) const {
		if (nodes_.empty() || !nodes_[0].box.Overlaps(box))
			return;
		int stack[64], top = 0;
		int node = 0;
		for (;;) {
			const Node& n = nodes_[std::size_t(node)];
			if (n.primitive >= 0) {
				f(n.primitive);
			} else {
				const bool left = nodes_[std::size_t(n.left)].box.Overlaps(box), right = nodes_[std::size_t(n.right)].box.Overlaps(box);
				if (left && right) stack[top++] = n.left;
				if (left || right) {
					node = right ? n.right : n.left;
					continue;
				}
			}
			if (top == 0)
				break;
			node = stack[--top];
		}
	}
	// the nearest primitive to p: distance(primitive) gives its distance; boxes
	// farther than the best so far are skipped, the nearer child first.
	// Returns the primitive (-1 if none is nearer than 'best') and lowers 'best'.
	template <class F>
	int Nearest(const Vec3& p, Real& best, F distance) const {
		if (nodes_.empty())
			return -1;
		int stack[128], top = 0, found = -1;
		stack[top++] = 0;
		while (top > 0) {
			const Node& n = nodes_[std::size_t(stack[--top])];
			if (BoxDistance(n.box, p) >= best)
				continue;
			if (n.primitive >= 0) {
				const Real d = distance(n.primitive);
				if (d < best) { best = d; found = n.primitive; }
				continue;
			}
			const Real dl = BoxDistance(nodes_[std::size_t(n.left)].box, p), dr = BoxDistance(nodes_[std::size_t(n.right)].box, p);
			// the nearer child is popped first
			if (dl < dr) { stack[top++] = n.right; stack[top++] = n.left; }
			else { stack[top++] = n.left; stack[top++] = n.right; }
		}
		return found;
	}
	// the distance from p to a box (0 inside it)
	static Real BoxDistance(const Box& b, const Vec3& p) {
		const Real dx = p.x < b.lo.x ? b.lo.x - p.x : (p.x > b.hi.x ? p.x - b.hi.x : Real(0));
		const Real dy = p.y < b.lo.y ? b.lo.y - p.y : (p.y > b.hi.y ? p.y - b.hi.y : Real(0));
		const Real dz = p.z < b.lo.z ? b.lo.z - p.z : (p.z > b.hi.z ? p.z - b.hi.z : Real(0));
		return std::sqrt(dx * dx + dy * dy + dz * dz);
	}
	// calls f(a, b) once for every two primitives whose boxes overlap (a != b):
	// the tree against itself, each pair found once. (Two different nodes go
	// on the stack only if their boxes overlap, and the last pair a step
	// would push is taken next without pushing it: the same pairs in the
	// same order as testing every pair as it comes off the stack, with less
	// work; the stack is kept between calls.)
	template <class F>
	void SelfPairs(F f) const {
		if (nodes_.empty())
			return;
		std::vector<std::pair<int, int>>& stack = pair_stack_;
		std::size_t top = 0;
		auto push = [&](int a, int b) {
			if (top == stack.size()) stack.resize(top ? 2 * top : 256);
			stack[top++] = std::make_pair(a, b);
		};
		auto overlap = [&](int a, int b) { return nodes_[std::size_t(a)].box.Overlaps(nodes_[std::size_t(b)].box); };
		// the two pairs a node splits into, those whose boxes overlap: the
		// first pushed, the second (or the only one) next
		std::pair<int, int> pair(0, 0);
		auto split = [&](int a1, int b1, int a2, int b2) {
			const bool first = overlap(a1, b1), second = overlap(a2, b2);
			if (first && second) push(a1, b1);
			if (second) pair = std::make_pair(a2, b2);
			else if (first) pair = std::make_pair(a1, b1);
			return first || second;
		};
		for (;;) {
			const Node& a = nodes_[std::size_t(pair.first)];
			bool next = false;		// 'pair' is the next to look at
			if (pair.first == pair.second) {		// a node against itself
				if (a.primitive < 0) {
					push(a.left, a.left);
					if (overlap(a.left, a.right)) {
						push(a.right, a.right);
						pair = std::make_pair(a.left, a.right);
					} else {
						pair = std::make_pair(a.right, a.right);
					}
					next = true;
				}
			} else {
				const Node& b = nodes_[std::size_t(pair.second)];		// (their boxes overlap)
				if (a.primitive >= 0 && b.primitive >= 0)
					f(a.primitive, b.primitive);
				else if (b.primitive >= 0 || (a.primitive < 0 && a.count >= b.count))
					next = split(a.left, pair.second, a.right, pair.second);
				else
					next = split(pair.first, b.left, pair.first, b.right);
			}
			if (next)
				continue;
			if (top == 0)
				break;
			pair = stack[--top];
		}
	}
	std::size_t num_nodes() const { return nodes_.size(); }
	int depth() const { return depth_; }
	// the inner nodes' surface area over the leaves': how loose the tree is.
	// A refitted tree whose primitives moved far from where it was built
	// grows: its nodes overlap and every query visits more of them.
	Real Looseness() const;
	// for drawing the tree: f(box, depth, leaf) for every node, the root at depth 0
	template <class F>
	void ForEachNode(F f) const {
		if (nodes_.empty())
			return;
		std::pair<int, int> stack[128];		// node, depth
		int top = 0;
		stack[top++] = std::make_pair(0, 0);
		while (top > 0) {
			const std::pair<int, int> s = stack[--top];
			const Node& n = nodes_[std::size_t(s.first)];
			f(n.box, s.second, n.primitive >= 0);
			if (n.primitive < 0) {
				stack[top++] = std::make_pair(n.left, s.second + 1);
				stack[top++] = std::make_pair(n.right, s.second + 1);
			}
		}
	}

private:
	struct Node {
		Box box;
		int left = -1, right = -1;	// children (inner node)
		int primitive = -1;			// leaf: the primitive
		int count = 1;		// primitives under the node (SelfPairs splits the larger)
	};
	mutable std::vector<std::pair<int, int>> pair_stack_;
	std::vector<Node> nodes_;		// parents before their children
	std::vector<int> order_;
	int depth_ = 0;
	int BuildRange(const std::vector<Box>& boxes, int begin, int end, int depth);
};

// ---------------------------------------------------------------- spatial hash
class SpatialHash {
public:
	// enters every box into the cells of size 'cell' it overlaps
	void Build(const std::vector<Box>& boxes, Real cell);
	// calls f(primitive) for every primitive sharing a cell with 'box' and
	// whose box overlaps it, each once (key: a number new for every query)
	template <class F>
	void Query(const Box& box, const std::vector<Box>& boxes, int key, F f) {
		int r[6];
		CellRange(box, r);
		for (int z = r[4]; z <= r[5]; z++)
			for (int y = r[2]; y <= r[3]; y++)
				for (int x = r[0]; x <= r[1]; x++) {
					const std::size_t h = Hash(x, y, z);
					for (int k = start_[h]; k < start_[h + 1]; k++) {
						const int p = items_[std::size_t(k)];
						if (stamp_[std::size_t(p)] == key)
							continue;
						stamp_[std::size_t(p)] = key;
						if (boxes[std::size_t(p)].Overlaps(box))
							f(p);
					}
				}
	}
	std::size_t num_entries() const { return items_.size(); }

private:
	Real cell_ = 1;
	std::vector<int> start_, items_, stamp_;
	void CellRange(const Box& b, int r[6]) const;
	std::size_t Hash(int x, int y, int z) const {
		const unsigned h = (unsigned(x) * 92837111u) ^ (unsigned(y) * 689287499u) ^ (unsigned(z) * 283923481u);
		return std::size_t(h % unsigned(start_.size() - 1));
	}
};

// ---------------------------------------------------------------- the two broad phases
// Find(): the candidates from the particles' boxes.
class BroadPhase {
public:
	virtual ~BroadPhase() {}
	virtual const char* Name() const = 0;
	void Find(const CollisionMesh& mesh, const std::vector<Box>& particle_boxes, Candidates& out) {
		Update(mesh, particle_boxes);
		out.clear();
		VertexTriangles(mesh, particle_boxes, out.vt);
		EdgeEdges(mesh, out.ee);
	}
	// Find() in parts: Update() takes the boxes (the BVH refits its trees,
	// or builds them again; the hash enters them into its cells); then the
	// vertex-triangle pairs and the edge-edge pairs, appended to 'out'
	virtual void Update(const CollisionMesh& mesh, const std::vector<Box>& particle_boxes) = 0;
	virtual void VertexTriangles(const CollisionMesh& mesh, const std::vector<Box>& particle_boxes, std::vector<int>& out) = 0;
	virtual void EdgeEdges(const CollisionMesh& mesh, std::vector<int>& out) = 0;
	// after Update(): the edges whose boxes overlap edge e's and that share
	// no particle with it, appended to 'out' (in no particular order)
	virtual void EdgePartners(const CollisionMesh& mesh, int e, std::vector<int>& out) = 0;

protected:
	std::vector<Box> triangle_boxes_, edge_boxes_;
	void PrimitiveBoxes(const CollisionMesh& mesh, const std::vector<Box>& particle_boxes);
};

// builds its trees the first time (or after Rebuild()), refits them afterwards
class BvhBroadPhase : public BroadPhase {
public:
	const char* Name() const override { return "BVH"; }
	void Update(const CollisionMesh& mesh, const std::vector<Box>& particle_boxes) override;
	void VertexTriangles(const CollisionMesh& mesh, const std::vector<Box>& particle_boxes, std::vector<int>& out) override;
	void EdgeEdges(const CollisionMesh& mesh, std::vector<int>& out) override;
	void EdgePartners(const CollisionMesh& mesh, int e, std::vector<int>& out) override;
	void Rebuild() { built_ = false; }
	const Bvh& triangle_tree() const { return triangles_; }
	const Bvh& edge_tree() const { return edges_; }
	// the trees are built again when the refitted triangle tree has become
	// this many times looser than it was when built (Bvh::Looseness)
	Real rebuild_looseness = Real(1.5);
	int rebuilds() const { return rebuilds_; }		// since the first build

private:
	Bvh triangles_, edges_;
	bool built_ = false;
	Real built_looseness_ = 0;
	int rebuilds_ = -1;
};

// cell: the grid's cell size (the 0.1 demo: twice the particle spacing)
class HashBroadPhase : public BroadPhase {
public:
	explicit HashBroadPhase(Real cell) : cell_(cell) {}
	const char* Name() const override { return "spatial hash"; }
	void Update(const CollisionMesh& mesh, const std::vector<Box>& particle_boxes) override;
	void VertexTriangles(const CollisionMesh& mesh, const std::vector<Box>& particle_boxes, std::vector<int>& out) override;
	void EdgeEdges(const CollisionMesh& mesh, std::vector<int>& out) override;
	void EdgePartners(const CollisionMesh& mesh, int e, std::vector<int>& out) override;
	void set_cell(Real cell) { cell_ = cell; }

private:
	Real cell_;
	SpatialHash triangles_, edges_;
	int key_ = 0;		// SpatialHash::Query()'s key: new for every query since Update()
};

// every pair whose boxes overlap, by testing all of them: for the tests
void FindCandidatesBruteForce(const CollisionMesh& mesh, const std::vector<Box>& particle_boxes, Candidates& out);

}	// namespace opencloth
