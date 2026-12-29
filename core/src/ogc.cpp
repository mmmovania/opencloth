// Last modified: 29 December 2026
// src/ogc.cpp: see opencloth/ogc.h
#include "opencloth/ogc.h"

#include "opencloth/proximity.h"

#include <algorithm>
#include <cmath>
#include <set>

namespace opencloth {

void OgcTopology::Build(const CollisionMesh& mesh) {
	const int n = int(mesh.num_particles);
	edge_of.clear();
	std::vector<std::set<int>> around(static_cast<std::size_t>(n));
	for (std::size_t e = 0; e < mesh.num_edges(); e++) {
		const int a = int(mesh.edges[2 * e]), b = int(mesh.edges[2 * e + 1]);
		edge_of[std::make_pair(std::min(a, b), std::max(a, b))] = int(e);
		around[std::size_t(a)].insert(b);
		around[std::size_t(b)].insert(a);
	}
	first.assign(std::size_t(n) + 1, 0);
	neighbours.clear();
	for (int i = 0; i < n; i++) {
		first[std::size_t(i)] = int(neighbours.size());
		neighbours.insert(neighbours.end(), around[std::size_t(i)].begin(), around[std::size_t(i)].end());
	}
	first[std::size_t(n)] = int(neighbours.size());
	far0.assign(mesh.num_edges(), -1);
	far1.assign(mesh.num_edges(), -1);
	vertex_owner.assign(std::size_t(n), -1);
	edge_owner.assign(mesh.num_edges(), -1);
	for (std::size_t t = 0; t < mesh.num_triangles(); t++) {		// in increasing order: the first is the owner
		const int v[3] = { int(mesh.triangles[3 * t]), int(mesh.triangles[3 * t + 1]), int(mesh.triangles[3 * t + 2]) };
		for (int k = 0; k < 3; k++) {
			if (vertex_owner[std::size_t(v[k])] < 0) vertex_owner[std::size_t(v[k])] = int(t);
			const int e = Edge(v[k], v[(k + 1) % 3]);
			if (e < 0) continue;
			if (edge_owner[std::size_t(e)] < 0) edge_owner[std::size_t(e)] = int(t);
			const int far = v[(k + 2) % 3];
			if (far0[std::size_t(e)] < 0) far0[std::size_t(e)] = far;
			else if (far1[std::size_t(e)] < 0 && far != far0[std::size_t(e)]) far1[std::size_t(e)] = far;
		}
	}
}

int OgcTopology::Edge(int a, int b) const {
	const auto it = edge_of.find(std::make_pair(std::min(a, b), std::max(a, b)));
	return it == edge_of.end() ? -1 : it->second;
}

bool InVertexBlock(const OgcTopology& topology, int u, const Points& x, const Vec3& point) {
	const Vec3 xu = x(u), d = point - xu;
	for (int k = topology.first[std::size_t(u)]; k < topology.first[std::size_t(u) + 1]; k++)
		if (Dot(d, xu - x(topology.neighbours[std::size_t(k)])) < 0) return false;
	return true;
}

bool InEdgeBlock(const OgcTopology& topology, int e, const Points& x, const Vec3& point, const Vec3& foot) {
	const Vec3 d = point - foot;
	for (int far : { topology.far0[std::size_t(e)], topology.far1[std::size_t(e)] })
		if (far >= 0 && Dot(d, foot - x(far)) < 0) return false;
	return true;
}

bool OgcVertexTriangle(const OgcTopology& topology, int p, int t, int a, int b, int c, const Points& x, Real reach,
                       Contact& out, const Points* start) {
	if (!VertexTriangleProximity(p, a, b, c, x, reach, out, start))
		return false;
	// the piece of t closest to p: the corners with a weight (Ericson's
	// regions give exact zeros), a corner, an edge or the inside
	int piece[3], count = 0;
	for (int k = 1; k < 4; k++)
		if (out.w[k] != 0) piece[count++] = out.i[k];
	const Vec3 xp = x(p);
	if (count == 1)
		return topology.vertex_owner[std::size_t(piece[0])] == t && InVertexBlock(topology, piece[0], x, xp);
	if (count == 2) {
		const int e = topology.Edge(piece[0], piece[1]);
		if (e < 0 || topology.edge_owner[std::size_t(e)] != t) return false;
		Vec3 foot(0, 0, 0);
		for (int k = 1; k < 4; k++) foot -= out.w[k] * x(out.i[k]);
		return InEdgeBlock(topology, e, x, xp, foot);
	}
	return true;		// the inside: its own block, t its only triangle
}

bool OgcEdgeEdge(int p1, int p2, int q1, int q2, const Points& x, Real reach, Contact& out, const Points* start) {
	if (!EdgeEdgeProximity(p1, p2, q1, q2, x, reach, out, start))
		return false;
	return out.w[0] != 0 && out.w[1] != 0 && out.w[2] != 0 && out.w[3] != 0;		// both closest points inside their edges
}

void OgcEvaluate(const Contact& gathered, const Points& x, Contact& out, const Points* start) {
	const Real far = Real(1e30);
	if (gathered.w[0] != 1) {		// two edges
		EdgeEdgeProximity(gathered.i[0], gathered.i[1], gathered.i[2], gathered.i[3], x, far, out, start);
		return;
	}
	int piece[3], count = 0;
	for (int k = 1; k < 4; k++)
		if (gathered.w[k] != 0) piece[count++] = gathered.i[k];
	if (count == 3) {
		VertexTriangleProximity(gathered.i[0], piece[0], piece[1], piece[2], x, far, out, start);
		return;
	}
	// a corner or an edge: the closest point on it, the weights in the
	// gathered contact's places (the other corners 0)
	const int p = gathered.i[0];
	const Vec3 xp = x(p);
	Real s = 0;
	Vec3 q = x(piece[0]);
	if (count == 2) {
		const Vec3 a = x(piece[0]), ab = x(piece[1]) - a;
		const Real len2 = Dot(ab, ab);
		s = len2 > Real(1e-20) ? std::min(Real(1), std::max(Real(0), Dot(xp - a, ab) / len2)) : Real(0);
		q = a + s * ab;
	}
	out = gathered;
	for (int k = 1; k < 4; k++) {
		const int i = gathered.i[k];
		out.w[k] = gathered.w[k] == 0 ? Real(0) : i == piece[0] ? -(count == 2 ? 1 - s : Real(1)) : -s;
	}
	const Vec3 d = xp - q;
	const Real len = Length(d);
	Vec3 n = gathered.n;		// they touch: the gathered normal
	if (len > Real(1e-12)) n = d / len;
	if (start) {
		Vec3 s0(0, 0, 0);
		for (int k = 0; k < out.count; k++) s0 += out.w[k] * (*start)(out.i[k]);
		if (len <= Real(1e-12) && Dot(n, s0) < 0) n = -n;
	}
	out.n = n;
	out.distance = Dot(n, d);
}

}	// namespace opencloth
