// Last modified: 29 December 2026
// opencloth/ogc.h: the contact sets of Offset Geometric Contact (#96; Chen,
// Hsu, Liu, Macklin, Yang and Yuksel, "Offset Geometric Contact", ACM
// Transactions on Graphics 44(4), SIGGRAPH 2025, doi:10.1145/3731205).
//
// The proximity tests (opencloth/proximity.h) take every vertex closer than
// the thickness to a triangle not its own: a vertex over the edge two
// triangles share is two contacts, pushed twice, and one over a vertex as
// many as there are triangles round it. OGC offsets each piece of a triangle,
// its vertices, its edges and its inside, by the contact radius r into a
// block of space (Eqs. 8 to 10), the blocks of a piece and of the pieces in
// it disjoint (local exclusiveness), and takes a vertex in contact with a
// piece only when the vertex is inside the piece's block (Eq. 12):
//   - a vertex u:  |x - x_u| <= r and (x - x_u) . (x_u - x_u') >= 0 for every
//     neighbour u' of u (Eq. 8; empty for a saddle vertex)
//   - an edge (a, b): within r, its foot p strictly inside the edge, and
//     (x - p) . (p - x_o) >= 0 for the far vertex o of each triangle on the
//     edge (Eq. 9)
//   - a triangle's inside: within r, the foot inside it (Eq. 10)
// So a vertex is in contact with at most one piece of a triangle, and a
// piece the triangles round it share is one contact, not one per triangle
// (the paper's Algorithm 1 skips a piece already found from a neighbouring
// triangle; here, so that every particle of a pair can tell on its own, as a
// GPU fragment must, a piece is taken only from its owner: the lowest
// numbered triangle it is in). The force is along x - c, c the closest point
// of the piece: normal to it.
// Two edges are in contact (Eq. 17) when their closest points are inside
// both (the edge blocks of Eq. 14 on both sides); with a closest point at an
// end it is a vertex against an edge or a triangle, which the vertex sets
// above hold, so it is not counted twice.
//
// OgcTopology keeps what the blocks need: each particle's neighbours, each
// edge's far vertices, the owner triangle of every vertex and edge.
// OgcVertexTriangle and OgcEdgeEdge filter the proximity tests' contacts:
// the same weights and normal, or false when OGC has no such contact.
// SelfCollision with 'ogc' gathers through them (opencloth/ccd.h).
#pragma once

#include "opencloth/broad_phase.h"
#include "opencloth/contact.h"

#include <cstdint>
#include <map>
#include <utility>
#include <vector>

namespace opencloth {

struct OgcTopology {
	// particle i's neighbours (those an edge joins it to): neighbours[first[i]
	// .. first[i + 1])
	std::vector<int> first, neighbours;
	// per edge (CollisionMesh::edges' order) the far vertex of its triangles,
	// -1 for none (a border edge has one)
	std::vector<int> far0, far1;
	// the lowest numbered triangle each particle and each edge is in (-1: none)
	std::vector<int> vertex_owner, edge_owner;
	// an edge's number from its particles (the lower first)
	std::map<std::pair<int, int>, int> edge_of;
	void Build(const CollisionMesh& mesh);
	int Edge(int a, int b) const;
};

// the block tests (Eqs. 8 and 9), for a point x: in vertex u's block, in
// edge (a, b)'s (e its number), its foot p given
bool InVertexBlock(const OgcTopology& topology, int u, const Points& x, const Vec3& point);
bool InEdgeBlock(const OgcTopology& topology, int e, const Points& x, const Vec3& point, const Vec3& foot);

// Vertex p against triangle t (its particles a, b, c), within 'reach': true
// with VertexTriangleProximity's contact if p is in the block of the piece
// of t closest to it and t is that piece's owner. 'start' as
// VertexTriangleProximity's (the normal's side when they touch).
bool OgcVertexTriangle(const OgcTopology& topology, int p, int t, int a, int b, int c, const Points& x, Real reach,
                       Contact& out, const Points* start = nullptr);
// Edge (p1, p2) against edge (q1, q2): true with EdgeEdgeProximity's contact
// if both closest points are inside their edges.
bool OgcEdgeEdge(int p1, int p2, int q1, int q2, const Points& x, Real reach, Contact& out, const Points* start = nullptr);

// The contact 'c' (gathered by the above) where it is now, on the same
// piece: the vertex against the piece's closest point (a vertex, a segment
// or the triangle: the particles with a weight in c), or the two edges
// again; the normal along the closest points, from 'start' when they touch.
void OgcEvaluate(const Contact& gathered, const Points& x, Contact& out, const Points* start = nullptr);

}	// namespace opencloth
