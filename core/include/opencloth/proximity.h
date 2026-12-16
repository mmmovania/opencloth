// Last modified: 16 December 2026
// opencloth/proximity.h: the narrow phase of self-collision (#27). Two pieces
// of cloth are in contact when a vertex is closer than 'thickness' to a
// triangle, or an edge to another edge; the tests return an
// opencloth::Contact (opencloth/contact.h) with the weights of the closest
// points and the normal between them. Moved from the 0.1 demo
// OpenCloth_PBD_SelfCollision_CCD, which adds continuous tests (the CCD of #28).
//
// The closest points follow Ericson, "Real-Time Collision Detection" (2005),
// sections 5.1.5 (point and triangle) and 5.1.9 (two segments).
#pragma once

#include "opencloth/contact.h"
#include "opencloth/vec3.h"

namespace opencloth {

// The barycentric weights (u, v, t) of the point of triangle (a, b, c) closest
// to p: the point is u a + v b + t c, u + v + t = 1.
Vec3 ClosestOnTriangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c);

// The parameters s, t of the closest points p1 + s (p2 - p1) and q1 + t (q2 - q1)
// of two segments, both in [0, 1].
void ClosestOnSegments(const Vec3& p1, const Vec3& p2, const Vec3& q1, const Vec3& q2, Real& s, Real& t);

// Vertex p against triangle (a, b, c), the particles' positions in x: true if
// p is closer than 'thickness'. The normal points from the triangle to the
// vertex; when they touch (closer than a thousandth of the thickness, where
// the direction between them is rounding) it is the triangle's
// normal, turned to the side p was on in 'start' if given (positions at the
// start of the step), or else kept as the triangle's winding gives it.
bool VertexTriangleProximity(int p, int a, int b, int c, const Points& x, Real thickness, Contact& out,
                             const Points* start = nullptr);

// Edge (p1, p2) against edge (q1, q2): true if they are closer than
// 'thickness'. The normal points from the first edge to the second; when
// they touch, it is the cross product of the edges, turned as above.
bool EdgeEdgeProximity(int p1, int p2, int q1, int q2, const Points& x, Real thickness, Contact& out,
                       const Points* start = nullptr);

}	// namespace opencloth
