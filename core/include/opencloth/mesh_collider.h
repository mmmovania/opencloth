// Last modified: 23 December 2026
// opencloth/mesh_collider.h: colliders made of triangles and signed distance
// fields (#30), for cloth falling on a table, a body or any other still shape.
//
//   TriangleMesh: vertices and triangles, read from an OBJ file (ReadObj,
//       LoadObj) or made here: BoxMesh, TorusMesh; Append joins meshes
//   MeshCollider: a BVH over the mesh's triangles. A particle moving from x0
//       to x1 (where it starts a step, where the solver put it) gets a
//       contact if it ends closer than the thickness to the surface, or if its
//       path crossed a triangle (so it cannot pass through a thin wall in one
//       step). The normal points to the side it came from, the target is the
//       thickness off the surface there. Works for open meshes too.
//   SdfCollider: the signed distance to a shape (negative inside) on a grid,
//       trilinear in between: built from any distance function (BoxSdf,
//       TorusSdf, ...) or from a closed mesh (the distance to its nearest
//       triangle, the sign from how often a ray leaves it). A particle closer
//       than the thickness is pushed out along the gradient. One lookup a
//       particle, whatever the shape's detail, but a fast particle can cross
//       a part thinner than its step.
// The contacts are the obstacle contacts of opencloth/contact.h (count 1, a
// target, friction), so ApplyContactPosition and the friction functions take
// them; the colliders stand still (velocity 0).
#pragma once

#include "opencloth/broad_phase.h"
#include "opencloth/contact.h"
#include "opencloth/vec3.h"

#include <cstddef>
#include <cstdint>
#include <functional>
#include <istream>
#include <vector>

namespace opencloth {

struct TriangleMesh {
	std::vector<Vec3> vertices;
	std::vector<std::uint32_t> triangles;		// three vertices each, counter-clockwise seen from outside
	std::size_t num_triangles() const { return triangles.size() / 3; }
	void Append(const TriangleMesh& other);
};

// Wavefront OBJ: 'v x y z' and 'f a b c ...' lines (indices from 1, or
// negative from the end; 'a/t/n' forms; polygons split into a fan); every
// other line is skipped. False if there are no triangles or an index is out of range.
bool ReadObj(std::istream& in, TriangleMesh& out);
bool LoadObj(const char* path, TriangleMesh& out);

// a box from corner lo to corner hi (12 triangles)
TriangleMesh BoxMesh(const Vec3& lo, const Vec3& hi);
// a torus round the vertical through 'centre': R from the centre to the
// tube's middle, r the tube's radius
TriangleMesh TorusMesh(const Vec3& centre, Real R, Real r, int around = 48, int tube = 24);

// the point of triangle (a, b, c) closest to p
Vec3 ClosestPointOnTriangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c);
// where the segment from p to q crosses triangle (a, b, c): true and t in
// [0, 1] (the crossing at p + t (q - p)); Moller and Trumbore
bool SegmentTriangle(const Vec3& p, const Vec3& q, const Vec3& a, const Vec3& b, const Vec3& c, Real& t);

class MeshCollider {
public:
	void Build(const TriangleMesh& mesh);
	// particle i moving from x0 to x1: true and a contact if it ends closer than
	// 'thickness' to the mesh or crossed a triangle on the way
	bool Collide(int i, const Vec3& x0, const Vec3& x1, Real thickness, Real friction, Contact& c) const;
	// every particle's contact, appended to 'out'
	void FindContacts(const Points& x0, const Points& x1, std::size_t n, Real thickness, Real friction,
	                  std::vector<Contact>& out) const;
	const TriangleMesh& mesh() const { return mesh_; }
	const Bvh& tree() const { return tree_; }

private:
	TriangleMesh mesh_;
	std::vector<Vec3> normals_;		// unit, per triangle
	Bvh tree_;
};

// distance functions, negative inside: a box (centre, half sizes), a torus
// round the vertical, and a sphere
Real BoxSdf(const Vec3& p, const Vec3& centre, const Vec3& half);
Real TorusSdf(const Vec3& p, const Vec3& centre, Real R, Real r);
Real SphereSdf(const Vec3& p, const Vec3& centre, Real radius);

class SdfCollider {
public:
	// samples 'distance' at the corners of cells of size 'cell' covering 'bounds'
	void Build(const std::function<Real(const Vec3&)>& distance, const Box& bounds, Real cell);
	// from a closed mesh, over its box grown by 'margin'
	void BuildFromMesh(const TriangleMesh& mesh, Real cell, Real margin);
	// trilinear between the samples; outside the grid, the distance to the grid
	// plus its nearest sample (a lower bound good enough to find no contact)
	Real Distance(const Vec3& p) const;
	// the gradient (central differences of Distance), unit length
	Vec3 Normal(const Vec3& p) const;
	// particle i at x: true and a contact if it is closer than 'thickness'
	bool Collide(int i, const Vec3& x, Real thickness, Real friction, Contact& c) const;
	void FindContacts(const Points& x, std::size_t n, Real thickness, Real friction, std::vector<Contact>& out) const;
	// the samples, x fastest, then y, then z, and the corner of sample (0, 0, 0)
	// (to put the grid in a 3D texture)
	const std::vector<Real>& values() const { return values_; }
	const Vec3& origin() const { return origin_; }
	int nx() const { return nx_; }
	int ny() const { return ny_; }
	int nz() const { return nz_; }
	Real cell() const { return cell_; }

private:
	int nx_ = 0, ny_ = 0, nz_ = 0;		// samples along x, y, z
	Real cell_ = 1;
	Vec3 origin_;
	std::vector<Real> values_;
	Real At(int i, int j, int k) const { return values_[(std::size_t(k) * std::size_t(ny_) + std::size_t(j)) * std::size_t(nx_) + std::size_t(i)]; }
};

}	// namespace opencloth
