// Last modified: 27 December 2026
// src/broad_phase.cpp: see opencloth/broad_phase.h
#include "opencloth/broad_phase.h"

#include <algorithm>
#include <cmath>
#include <set>
#include <utility>

namespace opencloth {

CollisionMesh MakeCollisionMesh(const Cloth& cloth) {
	CollisionMesh m;
	m.triangles = cloth.triangles;
	m.num_particles = cloth.num_particles();
	std::set<std::pair<std::uint32_t, std::uint32_t>> seen;
	for (std::size_t t = 0; t < cloth.num_triangles(); t++)
		for (int k = 0; k < 3; k++) {
			std::uint32_t a = cloth.triangles[3 * t + k], b = cloth.triangles[3 * t + (k + 1) % 3];
			if (a > b) std::swap(a, b);
			if (seen.insert(std::make_pair(a, b)).second) {
				m.edges.push_back(a);
				m.edges.push_back(b);
			}
		}
	return m;
}

void ParticleBoxes(const Points& x, const Points* x_end, std::size_t n, Real margin, std::vector<Box>& out) {
	out.resize(n);
	for (std::size_t i = 0; i < n; i++) {
		Box b;
		b.Add(x(int(i)));
		if (x_end)
			b.Add((*x_end)(int(i)));
		b.Grow(margin);
		out[i] = b;
	}
}

void AppendBoxLines(const Box& b, std::vector<float>& out) {
	const Vec3 c[8] = { Vec3(b.lo.x, b.lo.y, b.lo.z), Vec3(b.hi.x, b.lo.y, b.lo.z), Vec3(b.hi.x, b.hi.y, b.lo.z), Vec3(b.lo.x, b.hi.y, b.lo.z),
	                    Vec3(b.lo.x, b.lo.y, b.hi.z), Vec3(b.hi.x, b.lo.y, b.hi.z), Vec3(b.hi.x, b.hi.y, b.hi.z), Vec3(b.lo.x, b.hi.y, b.hi.z) };
	const int e[24] = { 0, 1, 1, 2, 2, 3, 3, 0, 4, 5, 5, 6, 6, 7, 7, 4, 0, 4, 1, 5, 2, 6, 3, 7 };
	for (int k : e) {
		out.push_back(float(c[k].x));
		out.push_back(float(c[k].y));
		out.push_back(float(c[k].z));
	}
}

// ---------------------------------------------------------------- BVH

int Bvh::BuildRange(const std::vector<Box>& boxes, int begin, int end, int depth) {
	const int index = int(nodes_.size());
	nodes_.emplace_back();
	depth_ = std::max(depth_, depth);
	Box box;
	for (int k = begin; k < end; k++)
		box.Add(boxes[std::size_t(order_[std::size_t(k)])]);
	nodes_[std::size_t(index)].box = box;
	if (end - begin == 1) {
		nodes_[std::size_t(index)].primitive = order_[std::size_t(begin)];
		return index;
	}
	// split at the median of the centres along the box's longest axis
	const Vec3 size = box.hi - box.lo;
	const int axis = size.x >= size.y && size.x >= size.z ? 0 : (size.y >= size.z ? 1 : 2);
	auto key = [&](int p) {
		const Vec3 c = boxes[std::size_t(p)].Centre();
		return axis == 0 ? c.x : (axis == 1 ? c.y : c.z);
	};
	const int mid = begin + (end - begin) / 2;
	std::nth_element(order_.begin() + begin, order_.begin() + mid, order_.begin() + end,
	                 [&](int a, int b) { return key(a) < key(b); });
	const int left = BuildRange(boxes, begin, mid, depth + 1);
	const int right = BuildRange(boxes, mid, end, depth + 1);
	nodes_[std::size_t(index)].left = left;
	nodes_[std::size_t(index)].right = right;
	nodes_[std::size_t(index)].count = end - begin;
	return index;
}

void Bvh::Build(const std::vector<Box>& boxes) {
	nodes_.clear();
	depth_ = 0;
	if (boxes.empty())
		return;
	nodes_.reserve(2 * boxes.size());
	order_.resize(boxes.size());
	for (std::size_t k = 0; k < boxes.size(); k++)
		order_[k] = int(k);
	BuildRange(boxes, 0, int(boxes.size()), 0);
}

namespace {
Real Area(const Box& b) {
	const Vec3 d = b.hi - b.lo;
	return 2 * (d.x * d.y + d.y * d.z + d.z * d.x);
}
}	// namespace

Real Bvh::Looseness() const {
	Real inner = 0, leaves = 0;
	for (const Node& n : nodes_) (n.primitive >= 0 ? leaves : inner) += Area(n.box);
	return leaves > 0 ? inner / leaves : Real(0.0);
}

void Bvh::Refit(const std::vector<Box>& boxes) {
	// children come after their parents: from the back, every node's children are done
	for (std::size_t k = nodes_.size(); k-- > 0;) {
		Node& n = nodes_[k];
		if (n.primitive >= 0) {
			n.box = boxes[std::size_t(n.primitive)];
		} else {
			n.box = nodes_[std::size_t(n.left)].box;
			n.box.Add(nodes_[std::size_t(n.right)].box);
		}
	}
}

// ---------------------------------------------------------------- spatial hash

void SpatialHash::CellRange(const Box& b, int r[6]) const {
	r[0] = int(std::floor(b.lo.x / cell_)); r[1] = int(std::floor(b.hi.x / cell_));
	r[2] = int(std::floor(b.lo.y / cell_)); r[3] = int(std::floor(b.hi.y / cell_));
	r[4] = int(std::floor(b.lo.z / cell_)); r[5] = int(std::floor(b.hi.z / cell_));
}

void SpatialHash::Build(const std::vector<Box>& boxes, Real cell) {
	cell_ = cell;
	const std::size_t table = 2 * boxes.size() + 1;
	start_.assign(table + 1, 0);
	stamp_.assign(boxes.size(), -1);
	int r[6];
	std::size_t total = 0;
	for (const Box& b : boxes) {		// the entries per table slot
		CellRange(b, r);
		for (int z = r[4]; z <= r[5]; z++)
			for (int y = r[2]; y <= r[3]; y++)
				for (int x = r[0]; x <= r[1]; x++) {
					start_[Hash(x, y, z)]++;
					total++;
				}
	}
	int sum = 0;		// running sum: start_[h] becomes the end of slot h
	for (std::size_t h = 0; h < table; h++) {
		sum += start_[h];
		start_[h] = sum;
	}
	start_[table] = sum;
	items_.resize(total);		// filled from the back: start_[h] ends as the start of slot h
	for (std::size_t k = 0; k < boxes.size(); k++) {
		CellRange(boxes[k], r);
		for (int z = r[4]; z <= r[5]; z++)
			for (int y = r[2]; y <= r[3]; y++)
				for (int x = r[0]; x <= r[1]; x++)
					items_[std::size_t(--start_[Hash(x, y, z)])] = int(k);
	}
}

// ---------------------------------------------------------------- the broad phases

void BroadPhase::PrimitiveBoxes(const CollisionMesh& mesh, const std::vector<Box>& particle_boxes) {
	triangle_boxes_.resize(mesh.num_triangles());
	for (std::size_t t = 0; t < mesh.num_triangles(); t++) {
		Box b = particle_boxes[mesh.triangles[3 * t]];
		b.Add(particle_boxes[mesh.triangles[3 * t + 1]]);
		b.Add(particle_boxes[mesh.triangles[3 * t + 2]]);
		triangle_boxes_[t] = b;
	}
	edge_boxes_.resize(mesh.num_edges());
	for (std::size_t e = 0; e < mesh.num_edges(); e++) {
		Box b = particle_boxes[mesh.edges[2 * e]];
		b.Add(particle_boxes[mesh.edges[2 * e + 1]]);
		edge_boxes_[e] = b;
	}
}

namespace {
inline bool InTriangle(const CollisionMesh& m, int v, int t) {
	const std::uint32_t u = std::uint32_t(v);
	return m.triangles[3 * std::size_t(t)] == u || m.triangles[3 * std::size_t(t) + 1] == u || m.triangles[3 * std::size_t(t) + 2] == u;
}
inline bool ShareParticle(const CollisionMesh& m, int e, int f) {
	const std::uint32_t a = m.edges[2 * std::size_t(e)], b = m.edges[2 * std::size_t(e) + 1];
	const std::uint32_t c = m.edges[2 * std::size_t(f)], d = m.edges[2 * std::size_t(f) + 1];
	return a == c || a == d || b == c || b == d;
}
}	// namespace

void BvhBroadPhase::Update(const CollisionMesh& mesh, const std::vector<Box>& particle_boxes) {
	PrimitiveBoxes(mesh, particle_boxes);
	if (built_) {
		triangles_.Refit(triangle_boxes_);
		edges_.Refit(edge_boxes_);
		// cloth that moved far from where the tree was built (layers sliding
		// apart, a cloth folding over) leaves it loose: built again
		built_ = !(triangles_.Looseness() > rebuild_looseness * built_looseness_);
	}
	if (!built_) {
		triangles_.Build(triangle_boxes_);
		edges_.Build(edge_boxes_);
		built_looseness_ = triangles_.Looseness();
		built_ = true;
		rebuilds_++;
	}
}

void BvhBroadPhase::VertexTriangles(const CollisionMesh& mesh, const std::vector<Box>& particle_boxes, std::vector<int>& out) {
	for (std::size_t v = 0; v < mesh.num_particles; v++)
		triangles_.Query(particle_boxes[v], [&](int t) {
			if (!InTriangle(mesh, int(v), t)) { out.push_back(int(v)); out.push_back(t); }
		});
}

void BvhBroadPhase::EdgeEdges(const CollisionMesh& mesh, std::vector<int>& out) {
	edges_.SelfPairs([&](int e, int f) {
		if (!ShareParticle(mesh, e, f)) { out.push_back(e < f ? e : f); out.push_back(e < f ? f : e); }
	});
}

void BvhBroadPhase::EdgePartners(const CollisionMesh& mesh, int e, std::vector<int>& out) {
	edges_.Query(edge_boxes_[std::size_t(e)], [&](int f) {
		if (f != e && !ShareParticle(mesh, e, f)) out.push_back(f);
	});
}

void HashBroadPhase::Update(const CollisionMesh& mesh, const std::vector<Box>& particle_boxes) {
	PrimitiveBoxes(mesh, particle_boxes);
	triangles_.Build(triangle_boxes_, cell_);
	edges_.Build(edge_boxes_, cell_);
	key_ = 0;
}

void HashBroadPhase::VertexTriangles(const CollisionMesh& mesh, const std::vector<Box>& particle_boxes, std::vector<int>& out) {
	for (std::size_t v = 0; v < mesh.num_particles; v++)
		triangles_.Query(particle_boxes[v], triangle_boxes_, key_++, [&](int t) {
			if (!InTriangle(mesh, int(v), t)) { out.push_back(int(v)); out.push_back(t); }
		});
}

void HashBroadPhase::EdgeEdges(const CollisionMesh& mesh, std::vector<int>& out) {
	for (std::size_t e = 0; e < mesh.num_edges(); e++)
		edges_.Query(edge_boxes_[e], edge_boxes_, key_++, [&](int f) {
			if (f > int(e) && !ShareParticle(mesh, int(e), f)) { out.push_back(int(e)); out.push_back(f); }
		});
}

void HashBroadPhase::EdgePartners(const CollisionMesh& mesh, int e, std::vector<int>& out) {
	edges_.Query(edge_boxes_[std::size_t(e)], edge_boxes_, key_++, [&](int f) {
		if (f != e && !ShareParticle(mesh, e, f)) out.push_back(f);
	});
}

void FindCandidatesBruteForce(const CollisionMesh& mesh, const std::vector<Box>& particle_boxes, Candidates& out) {
	out.clear();
	std::vector<Box> tri(mesh.num_triangles()), edge(mesh.num_edges());
	for (std::size_t t = 0; t < tri.size(); t++)
		for (int k = 0; k < 3; k++) tri[t].Add(particle_boxes[mesh.triangles[3 * t + std::size_t(k)]]);
	for (std::size_t e = 0; e < edge.size(); e++)
		for (int k = 0; k < 2; k++) edge[e].Add(particle_boxes[mesh.edges[2 * e + std::size_t(k)]]);
	for (std::size_t v = 0; v < mesh.num_particles; v++)
		for (std::size_t t = 0; t < tri.size(); t++)
			if (tri[t].Overlaps(particle_boxes[v]) && !InTriangle(mesh, int(v), int(t))) { out.vt.push_back(int(v)); out.vt.push_back(int(t)); }
	for (std::size_t e = 0; e < edge.size(); e++)
		for (std::size_t f = e + 1; f < edge.size(); f++)
			if (edge[e].Overlaps(edge[f]) && !ShareParticle(mesh, int(e), int(f))) { out.ee.push_back(int(e)); out.ee.push_back(int(f)); }
}

}	// namespace opencloth
