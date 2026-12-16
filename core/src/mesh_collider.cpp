// Last modified: 16 December 2026
// src/mesh_collider.cpp: see opencloth/mesh_collider.h
#include "opencloth/mesh_collider.h"

#include "opencloth/proximity.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>

namespace opencloth {

void TriangleMesh::Append(const TriangleMesh& other) {
	const std::uint32_t offset = std::uint32_t(vertices.size());
	vertices.insert(vertices.end(), other.vertices.begin(), other.vertices.end());
	for (std::uint32_t v : other.triangles) triangles.push_back(v + offset);
}

bool ReadObj(std::istream& in, TriangleMesh& out) {
	out = TriangleMesh();
	std::string line;
	while (std::getline(in, line)) {
		std::istringstream s(line);
		std::string tag;
		s >> tag;
		if (tag == "v") {
			double x = 0, y = 0, z = 0;
			s >> x >> y >> z;
			out.vertices.push_back(Vec3(Real(x), Real(y), Real(z)));
		} else if (tag == "f") {
			std::vector<long> face;
			std::string item;
			while (s >> item) {
				const long index = std::strtol(item.c_str(), nullptr, 10);		// stops at '/'
				face.push_back(index < 0 ? long(out.vertices.size()) + index : index - 1);
			}
			for (std::size_t k = 0; k < face.size(); k++)
				if (face[k] < 0 || face[k] >= long(out.vertices.size()))
					return false;
			for (std::size_t k = 1; k + 1 < face.size(); k++) {		// a fan
				out.triangles.push_back(std::uint32_t(face[0]));
				out.triangles.push_back(std::uint32_t(face[k]));
				out.triangles.push_back(std::uint32_t(face[k + 1]));
			}
		}
	}
	return !out.triangles.empty();
}

bool LoadObj(const char* path, TriangleMesh& out) {
	std::ifstream in(path);
	return in && ReadObj(in, out);
}

TriangleMesh BoxMesh(const Vec3& lo, const Vec3& hi) {
	TriangleMesh m;
	for (int k = 0; k < 8; k++)
		m.vertices.push_back(Vec3(k & 1 ? hi.x : lo.x, k & 2 ? hi.y : lo.y, k & 4 ? hi.z : lo.z));
	// two triangles a face, counter-clockwise from outside
	const std::uint32_t faces[6][4] = { { 0, 4, 6, 2 }, { 1, 3, 7, 5 }, { 0, 1, 5, 4 }, { 2, 6, 7, 3 }, { 0, 2, 3, 1 }, { 4, 5, 7, 6 } };
	for (const auto& f : faces) {
		const std::uint32_t t[6] = { f[0], f[1], f[2], f[0], f[2], f[3] };
		m.triangles.insert(m.triangles.end(), t, t + 6);
	}
	return m;
}

TriangleMesh TorusMesh(const Vec3& centre, Real R, Real r, int around, int tube) {
	TriangleMesh m;
	const Real pi = Real(3.14159265358979);
	for (int i = 0; i < around; i++)
		for (int j = 0; j < tube; j++) {
			const Real a = 2 * pi * Real(i) / Real(around), b = 2 * pi * Real(j) / Real(tube);
			const Real rho = R + r * std::cos(b);
			m.vertices.push_back(centre + Vec3(rho * std::cos(a), r * std::sin(b), rho * std::sin(a)));
		}
	auto at = [&](int i, int j) { return std::uint32_t(((i % around) * tube) + (j % tube)); };
	for (int i = 0; i < around; i++)
		for (int j = 0; j < tube; j++) {
			const std::uint32_t t[6] = { at(i, j), at(i, j + 1), at(i + 1, j + 1), at(i, j), at(i + 1, j + 1), at(i + 1, j) };
			m.triangles.insert(m.triangles.end(), t, t + 6);
		}
	return m;
}

Vec3 ClosestPointOnTriangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c) {
	const Vec3 bc = ClosestOnTriangle(p, a, b, c);		// barycentrics (opencloth/proximity.h)
	return bc.x * a + bc.y * b + bc.z * c;
}

bool SegmentTriangle(const Vec3& p, const Vec3& q, const Vec3& a, const Vec3& b, const Vec3& c, Real& t) {
	const Vec3 d = q - p, e1 = b - a, e2 = c - a, h = Cross(d, e2);
	const Real det = Dot(e1, h);
	if (std::fabs(det) < Real(1e-20))
		return false;		// parallel to the triangle
	const Real f = 1 / det;
	const Vec3 s = p - a;
	const Real u = f * Dot(s, h);
	if (u < 0 || u > 1)
		return false;
	const Vec3 qv = Cross(s, e1);
	const Real v = f * Dot(d, qv);
	if (v < 0 || u + v > 1)
		return false;
	t = f * Dot(e2, qv);
	return t >= 0 && t <= 1;
}

// ---------------------------------------------------------------- triangle mesh

void MeshCollider::Build(const TriangleMesh& mesh) {
	mesh_ = mesh;
	const std::size_t nt = mesh.num_triangles();
	std::vector<Box> boxes(nt);
	normals_.resize(nt);
	for (std::size_t t = 0; t < nt; t++) {
		const Vec3 a = mesh.vertices[mesh.triangles[3 * t]], b = mesh.vertices[mesh.triangles[3 * t + 1]],
		           c = mesh.vertices[mesh.triangles[3 * t + 2]];
		boxes[t].Add(a);
		boxes[t].Add(b);
		boxes[t].Add(c);
		const Vec3 n = Cross(b - a, c - a);
		const Real len = Length(n);
		normals_[t] = len > 0 ? n / len : Vec3(0, 1, 0);
	}
	tree_.Build(boxes);
}

bool MeshCollider::Collide(int i, const Vec3& x0, const Vec3& x1, Real thickness, Real friction, Contact& c) const {
	Box path;
	path.Add(x0);
	path.Add(x1);
	path.Grow(thickness);
	// the first triangle the path crosses, and the nearest one to where it ends
	Real first = 2, nearest = thickness;
	int crossed = -1, near_t = -1;
	Vec3 near_q;
	tree_.Query(path, [&](int t) {
		const Vec3& a = mesh_.vertices[mesh_.triangles[3 * std::size_t(t)]];
		const Vec3& b = mesh_.vertices[mesh_.triangles[3 * std::size_t(t) + 1]];
		const Vec3& cc = mesh_.vertices[mesh_.triangles[3 * std::size_t(t) + 2]];
		Real s;
		if (SegmentTriangle(x0, x1, a, b, cc, s) && s < first) { first = s; crossed = t; }
		const Vec3 q = ClosestPointOnTriangle(x1, a, b, cc);
		const Real d = Length(x1 - q);
		if (d < nearest) { nearest = d; near_t = t; near_q = q; }
	});
	if (crossed < 0 && near_t < 0)
		return false;
	Vec3 n, q;
	Real distance;
	if (crossed >= 0) {
		// through the surface: back to the side it came from, off the crossed triangle
		const std::size_t t = std::size_t(crossed);
		const Vec3& a = mesh_.vertices[mesh_.triangles[3 * t]];
		n = normals_[t];
		if (Dot(n, x0 - a) < 0) n = -n;
		q = ClosestPointOnTriangle(x1, a, mesh_.vertices[mesh_.triangles[3 * t + 1]], mesh_.vertices[mesh_.triangles[3 * t + 2]]);
		distance = -Length(x1 - q) - thickness;
	} else {
		// close: away from the nearest point, or along the face's normal (to the
		// side it came from) when it is on the surface
		q = near_q;
		const Vec3 d = x1 - q;
		if (nearest > Real(1e-6) * thickness) {
			n = d / nearest;
		} else {
			n = normals_[std::size_t(near_t)];
			if (Dot(n, x0 - q) < 0) n = -n;
		}
		distance = nearest - thickness;
	}
	c = Contact();
	c.count = 1;
	c.i[0] = i;
	c.w[0] = 1;
	c.n = n;
	c.target = q + thickness * n;
	c.distance = distance;
	c.friction = friction;
	return true;
}

void MeshCollider::FindContacts(const Points& x0, const Points& x1, std::size_t n, Real thickness, Real friction,
                                std::vector<Contact>& out) const {
	Contact c;
	for (std::size_t k = 0; k < n; k++)
		if (Collide(int(k), x0(int(k)), x1(int(k)), thickness, friction, c))
			out.push_back(c);
}

// ---------------------------------------------------------------- signed distance fields

Real BoxSdf(const Vec3& p, const Vec3& centre, const Vec3& half) {
	const Vec3 d(std::fabs(p.x - centre.x) - half.x, std::fabs(p.y - centre.y) - half.y, std::fabs(p.z - centre.z) - half.z);
	const Vec3 outside(std::max(d.x, Real(0)), std::max(d.y, Real(0)), std::max(d.z, Real(0)));
	return Length(outside) + std::min(std::max(d.x, std::max(d.y, d.z)), Real(0));
}

Real TorusSdf(const Vec3& p, const Vec3& centre, Real R, Real r) {
	const Vec3 d = p - centre;
	const Real ring = std::sqrt(d.x * d.x + d.z * d.z) - R;
	return std::sqrt(ring * ring + d.y * d.y) - r;
}

Real SphereSdf(const Vec3& p, const Vec3& centre, Real radius) { return Length(p - centre) - radius; }

void SdfCollider::Build(const std::function<Real(const Vec3&)>& distance, const Box& bounds, Real cell) {
	cell_ = cell;
	origin_ = bounds.lo;
	const Vec3 size = bounds.hi - bounds.lo;
	nx_ = std::max(2, int(std::ceil(size.x / cell)) + 1);
	ny_ = std::max(2, int(std::ceil(size.y / cell)) + 1);
	nz_ = std::max(2, int(std::ceil(size.z / cell)) + 1);
	values_.resize(std::size_t(nx_) * std::size_t(ny_) * std::size_t(nz_));
	std::size_t k = 0;
	for (int z = 0; z < nz_; z++)
		for (int y = 0; y < ny_; y++)
			for (int x = 0; x < nx_; x++)
				values_[k++] = distance(origin_ + cell * Vec3(Real(x), Real(y), Real(z)));
}

void SdfCollider::BuildFromMesh(const TriangleMesh& mesh, Real cell, Real margin) {
	MeshCollider tree;
	tree.Build(mesh);
	Box bounds;
	for (const Vec3& v : mesh.vertices) bounds.Add(v);
	bounds.Grow(margin);
	// a ray a little off the axes, so that it does not run along edges
	const Vec3 dir = Normalize(Vec3(1, Real(0.00131), Real(0.00277)));
	const Real reach = 2 * Length(bounds.hi - bounds.lo);
	const std::vector<Vec3>& v = mesh.vertices;
	const std::vector<std::uint32_t>& tri = mesh.triangles;
	Build([&](const Vec3& p) {
		Real best = Real(1e30);
		tree.tree().Nearest(p, best, [&](int t) {
			const std::size_t o = 3 * std::size_t(t);
			return Length(p - ClosestPointOnTriangle(p, v[tri[o]], v[tri[o + 1]], v[tri[o + 2]]));
		});
		// inside if the ray leaves the mesh an odd number of times
		const Vec3 end = p + reach * dir;
		Box ray;
		ray.Add(p);
		ray.Add(end);
		int crossings = 0;
		tree.tree().Query(ray, [&](int t) {
			const std::size_t o = 3 * std::size_t(t);
			Real s;
			if (SegmentTriangle(p, end, v[tri[o]], v[tri[o + 1]], v[tri[o + 2]], s)) crossings++;
		});
		return crossings % 2 ? -best : best;
	}, bounds, cell);
}

Real SdfCollider::Distance(const Vec3& p) const {
	if (values_.empty())
		return Real(1e30);
	const Vec3 g = (p - origin_) / cell_;
	// outside the grid: from the nearest point of the grid
	const Real hx = Real(nx_ - 1), hy = Real(ny_ - 1), hz = Real(nz_ - 1);
	const Vec3 c(std::min(std::max(g.x, Real(0)), hx), std::min(std::max(g.y, Real(0)), hy), std::min(std::max(g.z, Real(0)), hz));
	const Real away = cell_ * Length(g - c);
	const int i = std::min(int(c.x), nx_ - 2), j = std::min(int(c.y), ny_ - 2), k = std::min(int(c.z), nz_ - 2);
	const Real fx = c.x - Real(i), fy = c.y - Real(j), fz = c.z - Real(k);
	auto lerp = [](Real a, Real b, Real t) { return a + (b - a) * t; };
	const Real c00 = lerp(At(i, j, k), At(i + 1, j, k), fx), c10 = lerp(At(i, j + 1, k), At(i + 1, j + 1, k), fx);
	const Real c01 = lerp(At(i, j, k + 1), At(i + 1, j, k + 1), fx), c11 = lerp(At(i, j + 1, k + 1), At(i + 1, j + 1, k + 1), fx);
	return lerp(lerp(c00, c10, fy), lerp(c01, c11, fy), fz) + away;
}

Vec3 SdfCollider::Normal(const Vec3& p) const {
	const Real h = Real(0.5) * cell_;
	const Vec3 g(Distance(p + Vec3(h, 0, 0)) - Distance(p - Vec3(h, 0, 0)), Distance(p + Vec3(0, h, 0)) - Distance(p - Vec3(0, h, 0)),
	             Distance(p + Vec3(0, 0, h)) - Distance(p - Vec3(0, 0, h)));
	const Real len = Length(g);
	return len > Real(1e-12) ? g / len : Vec3(0, 1, 0);
}

bool SdfCollider::Collide(int i, const Vec3& x, Real thickness, Real friction, Contact& c) const {
	const Real phi = Distance(x);
	if (!(phi < thickness))
		return false;
	const Vec3 n = Normal(x);
	c = Contact();
	c.count = 1;
	c.i[0] = i;
	c.w[0] = 1;
	c.n = n;
	c.target = x + (thickness - phi) * n;
	c.distance = phi - thickness;
	c.friction = friction;
	return true;
}

void SdfCollider::FindContacts(const Points& x, std::size_t n, Real thickness, Real friction, std::vector<Contact>& out) const {
	Contact c;
	for (std::size_t k = 0; k < n; k++)
		if (Collide(int(k), x(int(k)), thickness, friction, c))
			out.push_back(c);
}

}	// namespace opencloth
