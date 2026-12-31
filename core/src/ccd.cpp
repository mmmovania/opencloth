// Last modified: 31 December 2026
// src/ccd.cpp: see opencloth/ccd.h. The tests follow the 0.1 demo
// OpenCloth_PBD_SelfCollision_CCD, in double.
#include "opencloth/ccd.h"
#include "opencloth/profile.h"

#include "opencloth/proximity.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <utility>

namespace opencloth {

namespace {

// a vector of doubles, whatever Real is
struct D3 {
	double x = 0, y = 0, z = 0;
	D3() = default;
	D3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
	explicit D3(const Vec3& v) : x(double(v.x)), y(double(v.y)), z(double(v.z)) {}
	D3 operator+(const D3& b) const { return D3(x + b.x, y + b.y, z + b.z); }
	D3 operator-(const D3& b) const { return D3(x - b.x, y - b.y, z - b.z); }
	D3 operator*(double s) const { return D3(x * s, y * s, z * s); }
};
inline double Dot(const D3& a, const D3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline D3 Cross(const D3& a, const D3& b) { return D3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x); }
inline double Length(const D3& a) { return std::sqrt(Dot(a, a)); }
inline D3 Lerp(const D3& a, const D3& b, double t) { return a + (b - a) * t; }
inline double Clamp01(double v) { return v < 0 ? 0.0 : (v > 1 ? 1.0 : v); }

// closest point on a triangle, as opencloth::ClosestOnTriangle, in double
D3 Closest(const D3& p, const D3& a, const D3& b, const D3& c) {
	const D3 ab = b - a, ac = c - a, ap = p - a;
	const double d1 = Dot(ab, ap), d2 = Dot(ac, ap);
	if (d1 <= 0 && d2 <= 0) return D3(1, 0, 0);
	const D3 bp = p - b;
	const double d3 = Dot(ab, bp), d4 = Dot(ac, bp);
	if (d3 >= 0 && d4 <= d3) return D3(0, 1, 0);
	const double vc = d1 * d4 - d3 * d2;
	if (vc <= 0 && d1 >= 0 && d3 <= 0) { const double v = d1 / (d1 - d3); return D3(1 - v, v, 0); }
	const D3 cp = p - c;
	const double d5 = Dot(ab, cp), d6 = Dot(ac, cp);
	if (d6 >= 0 && d5 <= d6) return D3(0, 0, 1);
	const double vb = d5 * d2 - d1 * d6;
	if (vb <= 0 && d2 >= 0 && d6 <= 0) { const double w = d2 / (d2 - d6); return D3(1 - w, 0, w); }
	const double va = d3 * d6 - d5 * d4;
	if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) { const double w = (d4 - d3) / ((d4 - d3) + (d5 - d6)); return D3(0, 1 - w, w); }
	const double denom = 1 / (va + vb + vc);
	const double v = vb * denom, w = vc * denom;
	return D3(1 - v - w, v, w);
}

// closest points of two segments, as opencloth::ClosestOnSegments, in double
void Segments(const D3& p1, const D3& p2, const D3& q1, const D3& q2, double& s, double& t) {
	const D3 d1 = p2 - p1, d2 = q2 - q1, r = p1 - q1;
	const double a = Dot(d1, d1), e = Dot(d2, d2), f = Dot(d2, r);
	if (a <= 1e-20 && e <= 1e-20) { s = t = 0; return; }
	if (a <= 1e-20) { s = 0; t = Clamp01(f / e); return; }
	const double c = Dot(d1, r);
	if (e <= 1e-20) { t = 0; s = Clamp01(-c / a); return; }
	const double b = Dot(d1, d2), denom = a * e - b * b;
	s = denom > 1e-20 ? Clamp01((b * f - c * e) / denom) : 0.0;
	t = (b * s + f) / e;
	if (t < 0) { t = 0; s = Clamp01(-c / a); }
	else if (t > 1) { t = 1; s = Clamp01((b - c) / a); }
}

// the coefficients of dot(cross(b - a, c - a), d - a) as a cubic in t, for linear motions
void CoplanarityCubic(const D3& a0, const D3& va, const D3& b0, const D3& vb, const D3& c0, const D3& vc, const D3& d0,
                      const D3& vd, double coef[4]) {
	const D3 B0 = b0 - a0, Bv = vb - va, C0 = c0 - a0, Cv = vc - va, D0 = d0 - a0, Dv = vd - va;
	const D3 X0 = Cross(B0, C0), X1 = Cross(B0, Cv) + Cross(Bv, C0), X2 = Cross(Bv, Cv);
	coef[0] = Dot(X0, D0);
	coef[1] = Dot(X1, D0) + Dot(X0, Dv);
	coef[2] = Dot(X2, D0) + Dot(X1, Dv);
	coef[3] = Dot(X2, Dv);
}

// the contact's normal from a direction (or the fallback), turned to the side
// the pair started on
void Orient(Contact& c, const D3& direction, const D3& fallback, const Points& x0) {
	double len = Length(direction);
	D3 n = len > 1e-12 ? direction * (1 / len) : fallback;
	len = Length(n);
	n = len < 1e-12 ? D3(0, 1, 0) : n * (1 / len);
	D3 s0;
	for (int k = 0; k < c.count; k++) s0 = s0 + D3(x0(c.i[k])) * double(c.w[k]);
	if (Dot(n, s0) < 0) n = n * -1.0;
	c.n = Vec3(Real(n.x), Real(n.y), Real(n.z));
}

void SetVertexTriangle(Contact& c, int p, int a, int b, int t, const D3& bc) {
	c = Contact();
	c.count = 4;
	c.i[0] = p; c.i[1] = a; c.i[2] = b; c.i[3] = t;
	c.w[0] = 1; c.w[1] = Real(-bc.x); c.w[2] = Real(-bc.y); c.w[3] = Real(-bc.z);
}
void SetEdgeEdge(Contact& c, int p1, int p2, int q1, int q2, double s, double t) {
	c = Contact();
	c.count = 4;
	c.i[0] = p1; c.i[1] = p2; c.i[2] = q1; c.i[3] = q2;
	c.w[0] = Real(-(1 - s)); c.w[1] = Real(-s); c.w[2] = Real(1 - t); c.w[3] = Real(t);
}

}	// namespace

int CubicRoots(double c3, double c2, double c1, double c0, double roots[3]) {
	const double scale = std::max(std::max(std::fabs(c3), std::fabs(c2)), std::max(std::fabs(c1), std::fabs(c0)));
	if (scale < 1e-30) {		// the four points stay coplanar: test a few times instead
		roots[0] = 0; roots[1] = 0.5; roots[2] = 1;
		return 3;
	}
	c3 /= scale; c2 /= scale; c1 /= scale; c0 /= scale;
	// on [0, 1] the cubic lies in the convex hull of its Bernstein coefficients:
	// all of one sign, no root. This rejects most pairs before any root finding.
	const double b0 = c0, b1 = c0 + c1 / 3, b2 = c0 + (2 * c1 + c2) / 3, b3 = c0 + c1 + c2 + c3;
	if ((b0 > 0 && b1 > 0 && b2 > 0 && b3 > 0) || (b0 < 0 && b1 < 0 && b2 < 0 && b3 < 0))
		return 0;
	// split [0, 1] at the extrema, so that each piece is monotonic
	double ts[4] = { 0, 1, 1, 1 };
	int nt = 1;
	const double A = 3 * c3, B = 2 * c2, C = c1;
	if (std::fabs(A) > 1e-12) {
		const double disc = B * B - 4 * A * C;
		if (disc >= 0) {
			const double s = std::sqrt(disc);
			double r1 = (-B - s) / (2 * A), r2 = (-B + s) / (2 * A);
			if (r1 > r2) std::swap(r1, r2);
			if (r1 > 0 && r1 < 1) ts[nt++] = r1;
			if (r2 > 0 && r2 < 1) ts[nt++] = r2;
		}
	} else if (std::fabs(B) > 1e-12) {
		const double r = -C / B;
		if (r > 0 && r < 1) ts[nt++] = r;
	}
	ts[nt++] = 1;
	int count = 0;
	for (int k = 0; k + 1 < nt; k++) {
		double lo = ts[k], hi = ts[k + 1];
		double flo = ((c3 * lo + c2) * lo + c1) * lo + c0;
		const double fhi = ((c3 * hi + c2) * hi + c1) * hi + c0;
		if (flo == 0) {
			if (count == 0 || roots[count - 1] != lo) roots[count++] = lo;
			continue;
		}
		if (flo * fhi > 0)
			continue;
		for (int it = 0; it < 50; it++) {		// bisection
			const double mid = 0.5 * (lo + hi);
			const double fm = ((c3 * mid + c2) * mid + c1) * mid + c0;
			if (flo * fm <= 0) hi = mid;
			else { lo = mid; flo = fm; }
		}
		roots[count++] = 0.5 * (lo + hi);
	}
	return count;
}

// A quick rejection: along the axis n, the first points (start and end of
// their motion) are more than 'gap' away from the second points. Every point
// moves on a straight line, so between start and end it stays inside its
// interval: the two never come closer than 'gap' along n, nor anywhere.
static bool Separated(const D3& n, const D3* a, int na, const D3* b, int nb, double gap) {
	const double len = Length(n);
	if (len < 1e-30)
		return false;
	double alo = 1e300, ahi = -1e300, blo = 1e300, bhi = -1e300;
	for (int k = 0; k < na; k++) { const double d = Dot(n, a[k]); alo = std::min(alo, d); ahi = std::max(ahi, d); }
	for (int k = 0; k < nb; k++) { const double d = Dot(n, b[k]); blo = std::min(blo, d); bhi = std::max(bhi, d); }
	return blo - ahi > gap * len || alo - bhi > gap * len;
}

bool VertexTriangleCcd(int p, int a, int b, int c, const Points& x0, const Points& x1, Real thickness_, bool proximity,
                       Contact& out) {
	const double thickness = double(thickness_);
	const D3 p0(x0(p)), a0(x0(a)), b0(x0(b)), c0(x0(c));
	const D3 p1(x1(p)), a1(x1(a)), b1(x1(b)), c1(x1(c));
	const D3 vertex[2] = { p0, p1 }, triangle[6] = { a0, b0, c0, a1, b1, c1 };
	if (Separated(Cross(b0 - a0, c0 - a0), vertex, 2, triangle, 6, thickness))
		return false;
	if (proximity && VertexTriangleProximity(p, a, b, c, x1, thickness_, out, &x0))
		return true;
	double coef[4], roots[3];
	CoplanarityCubic(a0, a1 - a0, b0, b1 - b0, c0, c1 - c0, p0, p1 - p0, coef);
	const int n = CubicRoots(coef[3], coef[2], coef[1], coef[0], roots);
	for (int k = 0; k < n; k++) {
		const double t = roots[k];
		const D3 pt = Lerp(p0, p1, t), at = Lerp(a0, a1, t), bt = Lerp(b0, b1, t), ct = Lerp(c0, c1, t);
		const D3 bc = Closest(pt, at, bt, ct);
		const D3 q = at * bc.x + bt * bc.y + ct * bc.z;
		if (Length(pt - q) < 1e-6 + 1e-3 * thickness) {
			SetVertexTriangle(out, p, a, b, c, bc);
			Orient(out, D3(), Cross(bt - at, ct - at), x0);		// touching: the triangle's normal
			return true;
		}
	}
	// the backup for nearly coplanar motion: the vertex changed sides while
	// close to the triangle and over it
	const D3 n0 = Cross(b0 - a0, c0 - a0), n1 = Cross(b1 - a1, c1 - a1);
	const double l0 = Length(n0), l1 = Length(n1);
	if (l0 > 1e-20 && l1 > 1e-20) {
		const double s0 = Dot(n0 * (1 / l0), p0 - a0), s1 = Dot(n1 * (1 / l1), p1 - a1);
		if (s0 * s1 <= 0 && std::fabs(s0) < thickness && std::fabs(s1) < thickness) {
			const D3 bc0 = Closest(p0, a0, b0, c0), bc1 = Closest(p1, a1, b1, c1);
			const D3 q0 = a0 * bc0.x + b0 * bc0.y + c0 * bc0.z, q1 = a1 * bc1.x + b1 * bc1.y + c1 * bc1.z;
			const bool over0 = Length(p0 - q0) < std::fabs(s0) + 1e-3 * thickness;
			const bool over1 = Length(p1 - q1) < std::fabs(s1) + 1e-3 * thickness;
			if (over0 || over1) {
				SetVertexTriangle(out, p, a, b, c, over1 ? bc1 : bc0);
				Orient(out, D3(), n1, x0);
				return true;
			}
		}
	}
	return false;
}

bool EdgeEdgeCcd(int e1, int e2, int f1, int f2, const Points& x0, const Points& x1, Real thickness_, bool proximity,
                 Contact& out) {
	const double thickness = double(thickness_);
	const D3 p10(x0(e1)), p20(x0(e2)), q10(x0(f1)), q20(x0(f2));
	const D3 p11(x1(e1)), p21(x1(e2)), q11(x1(f1)), q21(x1(f2));
	const D3 edge_e[4] = { p10, p20, p11, p21 }, edge_f[4] = { q10, q20, q11, q21 };
	if (Separated(Cross(p20 - p10, q20 - q10), edge_e, 4, edge_f, 4, thickness))
		return false;
	if (proximity && EdgeEdgeProximity(e1, e2, f1, f2, x1, thickness_, out, &x0))
		return true;
	double coef[4], roots[3];
	CoplanarityCubic(p10, p11 - p10, p20, p21 - p20, q10, q11 - q10, q20, q21 - q20, coef);
	const int n = CubicRoots(coef[3], coef[2], coef[1], coef[0], roots);
	for (int k = 0; k < n; k++) {
		const double tt = roots[k];
		const D3 p1t = Lerp(p10, p11, tt), p2t = Lerp(p20, p21, tt), q1t = Lerp(q10, q11, tt), q2t = Lerp(q20, q21, tt);
		double s, t;
		Segments(p1t, p2t, q1t, q2t, s, t);
		const D3 P = Lerp(p1t, p2t, s), Q = Lerp(q1t, q2t, t);
		if (Length(Q - P) < 1e-6 + 1e-3 * thickness) {
			SetEdgeEdge(out, e1, e2, f1, f2, s, t);
			Orient(out, D3(), Cross(p2t - p1t, q2t - q1t), x0);
			return true;
		}
	}
	// the backup: the side of edge f that edge e is on changed while the closest
	// points were close and inside both edges
	// (nearly parallel edges have no side: their cross product turns at random,
	// and a vertex-triangle test sees them pass through each other anyway)
	const D3 m0 = Cross(p20 - p10, q20 - q10), m1 = Cross(p21 - p11, q21 - q11);
	const double k0 = Length(m0), k1 = Length(m1);
	const double parallel0 = 0.05 * Length(p20 - p10) * Length(q20 - q10), parallel1 = 0.05 * Length(p21 - p11) * Length(q21 - q11);
	if (k0 > 1e-20 && k1 > 1e-20 && k0 > parallel0 && k1 > parallel1) {
		const double s0 = Dot(m0 * (1 / k0), q10 - p10), s1 = Dot(m1 * (1 / k1), q11 - p11);
		if (s0 * s1 <= 0 && std::fabs(s0) < thickness && std::fabs(s1) < thickness) {
			double a0, b0, a1, b1;
			Segments(p10, p20, q10, q20, a0, b0);
			Segments(p11, p21, q11, q21, a1, b1);
			const bool inner0 = a0 > 0 && a0 < 1 && b0 > 0 && b0 < 1;
			const bool inner1 = a1 > 0 && a1 < 1 && b1 > 0 && b1 < 1;
			if (inner0 || inner1) {
				SetEdgeEdge(out, e1, e2, f1, f2, inner1 ? a1 : a0, inner1 ? b1 : b0);
				Orient(out, D3(), m1, x0);
				return true;
			}
		}
	}
	return false;
}

void FindIntersections(const CollisionMesh& mesh, const Points& x, std::vector<Intersection>& out) {
	out.clear();
	// a tree over the triangles' boxes, queried with each edge's box
	std::vector<Box> tri(mesh.num_triangles());
	for (std::size_t t = 0; t < tri.size(); t++)
		for (int k = 0; k < 3; k++) tri[t].Add(x(int(mesh.triangles[3 * t + std::size_t(k)])));
	Bvh tree;
	tree.Build(tri);
	for (std::size_t e = 0; e < mesh.num_edges(); e++) {
		const int ia = int(mesh.edges[2 * e]), ib = int(mesh.edges[2 * e + 1]);
		const D3 A(x(ia)), B(x(ib));
		Box eb;
		eb.Add(x(ia));
		eb.Add(x(ib));
		tree.Query(eb, [&](int t) {
			const int i0 = int(mesh.triangles[3 * std::size_t(t)]), i1 = int(mesh.triangles[3 * std::size_t(t) + 1]),
			          i2 = int(mesh.triangles[3 * std::size_t(t) + 2]);
			if (ia == i0 || ia == i1 || ia == i2 || ib == i0 || ib == i1 || ib == i2)
				return;
			// a proper crossing: the ends on opposite sides of the triangle's plane,
			// the crossing point inside the triangle (signed areas of one sign)
			const D3 P0(x(i0)), P1(x(i1)), P2(x(i2));
			const D3 nrm = Cross(P1 - P0, P2 - P0);
			const double da = Dot(nrm, A - P0), db = Dot(nrm, B - P0);
			if (da * db >= 0)
				return;
			const D3 X = A + (B - A) * (da / (da - db));
			const double w0 = Dot(Cross(P1 - X, P2 - X), nrm), w1 = Dot(Cross(P2 - X, P0 - X), nrm),
			             w2 = Dot(Cross(P0 - X, P1 - X), nrm);
			if (!((w0 > 0 && w1 > 0 && w2 > 0) || (w0 < 0 && w1 < 0 && w2 < 0)))
				return;
			const double len = std::sqrt(Dot(nrm, nrm));
			Intersection in;
			in.edge = int(e);
			in.triangle = t;
			in.s = Real(da / (da - db));
			in.d0 = Real(da / len);
			in.d1 = Real(db / len);
			in.n = Vec3(Real(nrm.x / len), Real(nrm.y / len), Real(nrm.z / len));
			out.push_back(in);
		});
	}
}

std::size_t CountIntersections(const CollisionMesh& mesh, const Points& x) {
	std::vector<Intersection> found;
	FindIntersections(mesh, x, found);
	return found.size();
}

UntangleStats Untangle(const CollisionMesh& mesh, Real* x, Real* y, Real* z, const Real* inv_mass, Real thickness,
                       UntangleDebug* debug) {
	UntangleStats stats;
	if (debug) debug->clear();
	std::vector<Intersection> found;
	FindIntersections(mesh, Points{ x, y, z }, found);
	stats.intersections = found.size();
	if (found.empty())
		return stats;
	const std::size_t n = mesh.num_particles;
	// the cut edges; the particles' neighbours over the others
	std::vector<char> cut(mesh.num_edges(), 0);
	for (const Intersection& in : found) cut[std::size_t(in.edge)] = 1;
	if (debug)
		for (std::size_t e = 0; e < cut.size(); e++)
			if (cut[e]) debug->cut_edges.push_back(int(e));
	std::vector<std::vector<int>> next(n);
	for (std::size_t e = 0; e < mesh.num_edges(); e++) {
		if (cut[e]) continue;
		const int a = int(mesh.edges[2 * e]), b = int(mesh.edges[2 * e + 1]);
		next[std::size_t(a)].push_back(b);
		next[std::size_t(b)].push_back(a);
	}
	// the regions (flood fill), and the largest of each piece of cloth: a
	// piece's particles are those its uncut and cut edges connect
	std::vector<int> region(n, -1), size;
	for (std::size_t i = 0; i < n; i++) {
		if (region[i] >= 0) continue;
		const int r = int(size.size());
		size.push_back(0);
		std::vector<int> stack(1, int(i));
		region[i] = r;
		while (!stack.empty()) {
			const int k = stack.back();
			stack.pop_back();
			size[std::size_t(r)]++;
			for (int m : next[std::size_t(k)])
				if (region[std::size_t(m)] < 0) { region[std::size_t(m)] = r; stack.push_back(m); }
		}
	}
	// pieces: the regions joined by cut edges (union-find over regions)
	std::vector<int> piece(size.size());
	for (std::size_t r = 0; r < piece.size(); r++) piece[r] = int(r);
	auto find = [&](int r) { while (piece[std::size_t(r)] != r) r = piece[std::size_t(r)] = piece[std::size_t(piece[std::size_t(r)])]; return r; };
	for (std::size_t e = 0; e < mesh.num_edges(); e++)
		if (cut[e]) {
			const int a = find(region[mesh.edges[2 * e]]), b = find(region[mesh.edges[2 * e + 1]]);
			if (a != b) piece[std::size_t(b)] = a;
		}
	std::vector<int> largest(size.size(), -1);
	for (std::size_t r = 0; r < size.size(); r++) {
		const int p = find(int(r));
		if (largest[std::size_t(p)] < 0 || size[r] > size[std::size_t(largest[std::size_t(p)])]) largest[std::size_t(p)] = int(r);
	}
	std::vector<char> through(size.size(), 0);
	for (std::size_t r = 0; r < size.size(); r++)
		if (largest[std::size_t(find(int(r)))] != int(r)) { through[r] = 1; stats.regions++; }
	if (debug)
		for (std::size_t i = 0; i < n; i++)
			if (through[std::size_t(region[i])]) debug->through.push_back(int(i));
	// each crossing edge: the end that went through goes back, the
	// thickness beyond the triangle's plane on its other end's side (along
	// the normal); one move per particle, the deepest
	std::vector<Real> move(n, 0);
	std::vector<Vec3> dir(n, Vec3(0, 0, 0));
	for (const Intersection& in : found) {
		const int a = int(mesh.edges[2 * std::size_t(in.edge)]), b = int(mesh.edges[2 * std::size_t(in.edge) + 1]);
		const bool ta = through[std::size_t(region[std::size_t(a)])] != 0, tb = through[std::size_t(region[std::size_t(b)])] != 0;
		int i;		// the end to move
		Real d;		// its signed distance from the plane; the other end's sign is the side it goes to
		if (ta != tb) { i = ta ? a : b; d = ta ? in.d0 : in.d1; }
		else { const bool a_shallow = std::fabs(in.d0) <= std::fabs(in.d1); i = a_shallow ? a : b; d = a_shallow ? in.d0 : in.d1; }
		if (inv_mass[i] <= 0) {		// fixed: the other end instead
			i = i == a ? b : a;
			d = i == a ? in.d0 : in.d1;
			if (inv_mass[i] <= 0) continue;
		}
		const Real need = std::fabs(d) + thickness;		// to the plane, and the thickness beyond it
		if (need > move[std::size_t(i)]) {
			move[std::size_t(i)] = need;
			dir[std::size_t(i)] = (d > 0 ? Real(-1) : Real(1)) * in.n;
		}
	}
	for (std::size_t i = 0; i < n; i++)
		if (move[i] > 0) {
			x[i] += move[i] * dir[i].x; y[i] += move[i] * dir[i].y; z[i] += move[i] * dir[i].z;
			stats.moved++;
			if (debug) debug->moved.push_back(int(i));
		}
	return stats;
}

void SelfCollision::Init(const Cloth& cloth, std::unique_ptr<BroadPhase> broad) {
	mesh_ = MakeCollisionMesh(cloth);
	ogc_topology_.Build(mesh_);
	broad_ = broad ? std::move(broad) : std::unique_ptr<BroadPhase>(new BvhBroadPhase());
}

namespace {
// the same bits (a position that has not moved; -0 and 0 differ, NaN is itself)
inline bool Same(Real a, Real b) { return std::memcmp(&a, &b, sizeof(Real)) == 0; }
}	// namespace

void SelfCollision::Detect(const Points& x0, const Points& x1, bool proximity, bool candidates, Real margin,
                           std::vector<Contact>& out) {
	OPENCLOTH_PROFILE("SelfCollision::Detect");
	out.clear();
	const std::size_t n = mesh_.num_particles;
	if (candidates) {
		ParticleBoxes(x0, &x1, n, margin, boxes_);
		broad_->Find(mesh_, boxes_, candidates_);
		KeepCandidates(x1, margin);
	}
	// The last detection's results, per candidate pair, are taken again for a
	// pair none of whose particles has moved since, when the candidates are
	// the same (a detection in the same Resolve() that did not run the broad
	// phase): the test would give the same answer. Without the proximity
	// test a pair finds a contact only if it found one with it, so a pair
	// that found none with it finds none again; one that found one is
	// tested again.
	const bool reuse = !candidates && kept_valid_ && (kept_proximity_ == proximity || kept_proximity_);
	if (reuse)
		for (std::size_t i = 0; i < n; i++)
			moved_[i] = !Same(x1.x[i], kept_x1_.x[i]) || !Same(x1.y[i], kept_x1_.y[i]) || !Same(x1.z[i], kept_x1_.z[i]);
	// a pair's kept result: its contact in kept_, -1 for none, or -2: test it
	auto kept = [&](const std::vector<int>& found, std::size_t k, int a, int b, int c, int d) -> int {
		if (!reuse || moved_[std::size_t(a)] || moved_[std::size_t(b)] || moved_[std::size_t(c)] || moved_[std::size_t(d)]) return -2;
		const int j = found[k];
		if (j < -1) return -2;		// (FailSafeCandidates(): a pair not tested yet)
		return j >= 0 && kept_proximity_ != proximity ? -2 : j;
	};
	// the motion now, grown by the thickness: a pair whose boxes are apart
	// cannot meet, so it skips the narrow phase
	ParticleBoxes(x0, &x1, n, thickness, tight_);
	const std::vector<Box>& b = tight_;
	tight_triangles_.resize(mesh_.num_triangles());
	for (std::size_t t = 0; t < tight_triangles_.size(); t++) {
		Box box = b[mesh_.triangles[3 * t]];
		box.Add(b[mesh_.triangles[3 * t + 1]]);
		box.Add(b[mesh_.triangles[3 * t + 2]]);
		tight_triangles_[t] = box;
	}
	tight_edges_.resize(mesh_.num_edges());
	for (std::size_t e = 0; e < tight_edges_.size(); e++) {
		Box box = b[mesh_.edges[2 * e]];
		box.Add(b[mesh_.edges[2 * e + 1]]);
		tight_edges_[e] = box;
	}
	Contact c;
	const std::vector<int>& vt = candidates_.vt;
	found_vt_.resize(vt.size() / 2);
	for (std::size_t k = 0; k + 1 < vt.size(); k += 2) {
		const std::size_t t = std::size_t(vt[k + 1]);
		const int p = vt[k], ta = int(mesh_.triangles[3 * t]), tb = int(mesh_.triangles[3 * t + 1]), tc = int(mesh_.triangles[3 * t + 2]);
		int& found = found_vt_[k / 2];
		const int j = kept(found_vt_, k / 2, p, ta, tb, tc);
		if (j != -2) {
			found = j >= 0 ? int(out.size()) : -1;
			if (j >= 0) out.push_back(kept_[std::size_t(j)]);
			continue;
		}
		found = -1;
		if (!tight_triangles_[t].Overlaps(b[std::size_t(p)]))
			continue;
		if (VertexTriangleCcd(p, ta, tb, tc, x0, x1, thickness, proximity, c)) {
			found = int(out.size());
			out.push_back(c);
		}
	}
	const std::vector<int>& ee = candidates_.ee;
	found_ee_.resize(ee.size() / 2);
	for (std::size_t k = 0; k + 1 < ee.size(); k += 2) {
		const std::size_t e = std::size_t(ee[k]), f = std::size_t(ee[k + 1]);
		const int e1 = int(mesh_.edges[2 * e]), e2 = int(mesh_.edges[2 * e + 1]), f1 = int(mesh_.edges[2 * f]), f2 = int(mesh_.edges[2 * f + 1]);
		int& found = found_ee_[k / 2];
		const int j = kept(found_ee_, k / 2, e1, e2, f1, f2);
		if (j != -2) {
			found = j >= 0 ? int(out.size()) : -1;
			if (j >= 0) out.push_back(kept_[std::size_t(j)]);
			continue;
		}
		found = -1;
		if (!tight_edges_[e].Overlaps(tight_edges_[f]))
			continue;
		if (EdgeEdgeCcd(e1, e2, f1, f2, x0, x1, thickness, proximity, c)) {
			found = int(out.size());
			out.push_back(c);
		}
	}
	// kept for the next detection
	kept_ = out;
	kept_x1_.resize(n);
	std::copy(x1.x, x1.x + n, kept_x1_.x.begin());
	std::copy(x1.y, x1.y + n, kept_x1_.y.begin());
	std::copy(x1.z, x1.z + n, kept_x1_.z.begin());
	moved_.resize(n);
	kept_proximity_ = proximity;
	kept_valid_ = true;
}

void SelfCollision::KeepCandidates(const Points& x1, Real margin) {
	const std::size_t n = mesh_.num_particles;
	candidates_x1_.resize(n);
	std::copy(x1.x, x1.x + n, candidates_x1_.x.begin());
	std::copy(x1.y, x1.y + n, candidates_x1_.y.begin());
	std::copy(x1.z, x1.z + n, candidates_x1_.z.begin());
	candidates_margin_ = margin;
	candidates_valid_ = true;
}

// The fail-safe's candidates (Resolve(), 3.): the pairs whose boxes (the
// motion from x0 to x1, grown by the thickness) overlap, the broad phase's,
// but not in its order: the fail-safe puts back every particle of every
// contact it finds, round after round, so the order of the pairs does not
// change what it does. A pair none of whose particles has moved since the
// last broad phase (from the same x0, with the same margin) overlaps now if
// and only if it did then, so it is taken from that broad phase's pairs,
// with the result Detect() kept for it; the broad phase is asked again for
// the vertex-triangle pairs (the smaller part of its work) and for the edge
// pairs with an edge that moved, instead of for all of them.
void SelfCollision::FailSafeCandidates(const Points& x0, const Points& x1) {
	const std::size_t n = mesh_.num_particles;
	ParticleBoxes(x0, &x1, n, thickness, boxes_);
	broad_->Update(mesh_, boxes_);		// (the trees refitted, or built again, as Find() does)
	moved_.resize(n);
	for (std::size_t i = 0; i < n; i++)
		moved_[i] = !Same(x1.x[i], candidates_x1_.x[i]) || !Same(x1.y[i], candidates_x1_.y[i]) || !Same(x1.z[i], candidates_x1_.z[i]);
	// the vertex-triangle pairs; those that have not moved keep their result,
	// found among the last pairs of their vertex (in the order of the vertices)
	const std::vector<int>& old_vt = candidates_.vt;
	vt_start_.assign(n + 1, 0);
	for (std::size_t k = 0; k + 1 < old_vt.size(); k += 2) vt_start_[std::size_t(old_vt[k]) + 1] += 2;
	for (std::size_t i = 0; i < n; i++) vt_start_[i + 1] += vt_start_[i];
	vt_.clear();
	broad_->VertexTriangles(mesh_, boxes_, vt_);
	found_.resize(vt_.size() / 2);
	for (std::size_t k = 0; k + 1 < vt_.size(); k += 2) {
		const int v = vt_[k], t = vt_[k + 1];
		int& found = found_[k / 2];
		found = -3;		// (not tested yet)
		if (moved_[std::size_t(v)] || moved_[mesh_.triangles[3 * std::size_t(t)]] || moved_[mesh_.triangles[3 * std::size_t(t) + 1]] ||
		    moved_[mesh_.triangles[3 * std::size_t(t) + 2]])
			continue;
		for (int j = vt_start_[std::size_t(v)]; j < vt_start_[std::size_t(v) + 1]; j += 2)
			if (old_vt[std::size_t(j) + 1] == t) { found = found_vt_[std::size_t(j) / 2]; break; }
	}
	candidates_.vt.swap(vt_);
	found_vt_.swap(found_);
	// the edge pairs: those of the last broad phase whose edges have not
	// moved, then those with an edge that moved (each once)
	edge_moved_.resize(mesh_.num_edges());
	for (std::size_t e = 0; e < edge_moved_.size(); e++)
		edge_moved_[e] = moved_[mesh_.edges[2 * e]] || moved_[mesh_.edges[2 * e + 1]];
	const std::vector<int>& old_ee = candidates_.ee;
	ee_.clear();
	found_.clear();
	for (std::size_t k = 0; k + 1 < old_ee.size(); k += 2)
		if (!edge_moved_[std::size_t(old_ee[k])] && !edge_moved_[std::size_t(old_ee[k + 1])]) {
			ee_.push_back(old_ee[k]);
			ee_.push_back(old_ee[k + 1]);
			found_.push_back(found_ee_[k / 2]);
		}
	for (std::size_t e = 0; e < edge_moved_.size(); e++) {
		if (!edge_moved_[e]) continue;
		partners_.clear();
		broad_->EdgePartners(mesh_, int(e), partners_);
		for (int f : partners_)
			if (!edge_moved_[std::size_t(f)] || int(e) < f) {
				ee_.push_back(std::min(int(e), f));
				ee_.push_back(std::max(int(e), f));
				found_.push_back(-3);
			}
	}
	candidates_.ee.swap(ee_);
	found_ee_.swap(found_);
	KeepCandidates(x1, thickness);
}

void SelfCollision::Bounds(const Points& x, Real query, Real gamma, std::vector<Real>& out) {
	const std::vector<Contact> keep = gathered_;
	const bool o = ogc;
	const Real t = thickness;
	ogc = false;
	thickness = 0;
	Gather(x, x, query);		// every pair within the query radius
	const std::size_t n = mesh_.num_particles;
	std::vector<Real> nearest(n, query);
	// a vertex and a triangle: the vertex's d_v, its corners' d_T; two edges:
	// their particles' d_E; each particle the least of its
	for (const Contact& c : gathered_)
		for (int m = 0; m < 4; m++) nearest[std::size_t(c.i[m])] = std::min(nearest[std::size_t(c.i[m])], std::fabs(c.distance));
	out.resize(n);
	// less the standoff (kOgcStandoff times the thickness): pieces never nearer
	const Real standoff = Real(kOgcStandoff) * t;
	for (std::size_t i = 0; i < n; i++) out[i] = gamma * std::max(nearest[i] - standoff, Real(0));
	gathered_ = keep;
	ogc = o;
	thickness = t;
}

std::size_t SelfCollision::Gather(const Points& x0, const Points& x1, Real margin) {
	OPENCLOTH_PROFILE("SelfCollision::Gather");
	gathered_.clear();
	ParticleBoxes(x0, &x1, mesh_.num_particles, thickness + margin, boxes_);
	broad_->Find(mesh_, boxes_, candidates_);
	const Real reach = thickness + margin;
	Contact c;
	const std::vector<int>& vt = candidates_.vt;
	for (std::size_t k = 0; k + 1 < vt.size(); k += 2) {
		const std::size_t t = std::size_t(vt[k + 1]);
		const int a = int(mesh_.triangles[3 * t]), b = int(mesh_.triangles[3 * t + 1]), d = int(mesh_.triangles[3 * t + 2]);
		if (ogc ? OgcVertexTriangle(ogc_topology_, vt[k], int(t), a, b, d, x1, reach, c, &x0)
		        : VertexTriangleProximity(vt[k], a, b, d, x1, reach, c, &x0))
			gathered_.push_back(c);
	}
	const std::vector<int>& ee = candidates_.ee;
	for (std::size_t k = 0; k + 1 < ee.size(); k += 2) {
		std::size_t e = std::size_t(ee[k]), f = std::size_t(ee[k + 1]);
		// jacobi: the edges in the order of their particles, as the GPU takes them
		if (jacobi && std::make_pair(mesh_.edges[2 * f], mesh_.edges[2 * f + 1]) < std::make_pair(mesh_.edges[2 * e], mesh_.edges[2 * e + 1]))
			std::swap(e, f);
		const int p1 = int(mesh_.edges[2 * e]), p2 = int(mesh_.edges[2 * e + 1]), q1 = int(mesh_.edges[2 * f]), q2 = int(mesh_.edges[2 * f + 1]);
		if (ogc ? OgcEdgeEdge(p1, p2, q1, q2, x1, reach, c, &x0, ogc_edge_slack) : EdgeEdgeProximity(p1, p2, q1, q2, x1, reach, c, &x0))
			gathered_.push_back(c);
	}
	// how far each pair is inside the thickness at x1: what the iterations
	// will push it apart by, the "normal force" its friction goes with
	pushed_.resize(gathered_.size());
	for (std::size_t k = 0; k < gathered_.size(); k++)
		pushed_[k] = gathered_[k].distance < thickness ? thickness - gathered_[k].distance : 0;
	pressed_.assign(gathered_.size(), Real(0));
	return gathered_.size();
}

void SelfCollision::ApplyMean(Real* x, Real* y, Real* z) {
	for (std::size_t i = 0; i < hits_.size(); i++) {
		if (!hits_[i]) continue;
		const Real a = Real(1) / Real(hits_[i]);
		x[i] += a * sum_.x[i]; y[i] += a * sum_.y[i]; z[i] += a * sum_.z[i];
	}
}

void SelfCollision::ApplyGathered(Real* x, Real* y, Real* z, const Real* inv_mass) {
	const std::size_t n = gathered_.size();
	if (jacobi) {
		// every pair from the positions before: what ApplyContactPosition()
		// would move each of its particles by, added up; then the means
		sum_.resize(mesh_.num_particles);
		hits_.assign(mesh_.num_particles, 0);
		for (const Contact& c : gathered_) {
			Real separation = 0, denom = 0;
			for (int m = 0; m < c.count; m++) {
				const int i = c.i[m];
				separation += c.w[m] * Dot(c.n, Vec3(x[i], y[i], z[i]));
				denom += c.w[m] * c.w[m] * inv_mass[i];
			}
			const Real delta = Real(1.01) * thickness - separation;
			if (delta <= 0 || denom <= Real(1e-12))
				continue;
			const Real s = delta / denom;
			for (int m = 0; m < c.count; m++) {
				const std::size_t i = std::size_t(c.i[m]);
				if (inv_mass[i] <= 0 || (ogc && c.w[m] == 0)) continue;
				Real f = s * c.w[m] * inv_mass[i];
				if (f > max_correction) f = max_correction;
				else if (f < -max_correction) f = -max_correction;
				sum_.x[i] += f * c.n.x; sum_.y[i] += f * c.n.y; sum_.z[i] += f * c.n.z;
				hits_[i]++;
			}
		}
		ApplyMean(x, y, z);
		return;
	}
	for (std::size_t j = 0; j < n; j++) {
		const std::size_t k = backwards_ ? n - 1 - j : j;
		const Contact& c = gathered_[k];
		// how far apart it is pushed: counted for its friction
		Real separation = 0;
		for (int m = 0; m < c.count; m++)
			separation += c.w[m] * Dot(c.n, Vec3(x[c.i[m]], y[c.i[m]], z[c.i[m]]));
		ApplyContactPosition(c, x, y, z, inv_mass, thickness, max_correction);
		Real after = 0;
		for (int m = 0; m < c.count; m++)
			after += c.w[m] * Dot(c.n, Vec3(x[c.i[m]], y[c.i[m]], z[c.i[m]]));
		if (after > separation) pressed_[k] += after - separation;
	}
	backwards_ = !backwards_;
}

void SelfCollision::ApplyGatheredFriction(const Points& x0, Real friction, Real* x, Real* y, Real* z,
                                          const Real* inv_mass) {
	if (friction <= 0)
		return;
	if (jacobi) {
		// one sweep from the positions after the pushes; a pair pressed by how
		// far they moved it apart since Gather()
		sum_.resize(mesh_.num_particles);
		hits_.assign(mesh_.num_particles, 0);
		for (std::size_t k = 0; k < gathered_.size(); k++) {
			const Contact& c = gathered_[k];
			Real separation = 0, denom = 0;
			Vec3 slide(0, 0, 0);
			for (int m = 0; m < c.count; m++) {
				const int i = c.i[m];
				const Vec3 xi(x[i], y[i], z[i]);
				separation += c.w[m] * Dot(c.n, xi);
				slide += c.w[m] * (xi - x0(i));
				denom += c.w[m] * c.w[m] * inv_mass[i];
			}
			const Real moved = separation - c.distance;
			const Real pressed = moved < 0 ? Real(0) : (moved < thickness ? moved : thickness);
			const Real most = friction * (pressed > pushed_[k] ? pressed : pushed_[k]);
			if (most <= 0 || denom <= Real(1e-12))
				continue;
			slide -= Dot(slide, c.n) * c.n;		// the relative motion along the contact
			const Real length = Length(slide), take = length < most ? length : most;
			if (take <= 0)
				continue;
			const Vec3 d = (-take / (length * denom)) * slide;
			for (int m = 0; m < c.count; m++) {
				const std::size_t i = std::size_t(c.i[m]);
				if (inv_mass[i] <= 0 || (ogc && c.w[m] == 0)) continue;
				const Real s = c.w[m] * inv_mass[i];
				sum_.x[i] += s * d.x; sum_.y[i] += s * d.y; sum_.z[i] += s * d.z;
				hits_[i]++;
			}
		}
		ApplyMean(x, y, z);
		return;
	}
	// a few sweeps (the pairs share particles); each pair takes back no more
	// than friction x its push over all of them
	used_.assign(gathered_.size(), 0);
	for (int sweep = 0; sweep < (sweeps > 1 ? sweeps : 1); sweep++)
		for (std::size_t k = 0; k < gathered_.size(); k++) {
			const Contact& c = gathered_[k];
			// the pushes counted up to a thickness: more is the pair crushed
			// (a fold squeezed in a funnel's neck), not pressed by a weight,
			// and held it there
			const Real pressed = pressed_[k] < thickness ? pressed_[k] : thickness;
			const Real most = friction * (pressed > pushed_[k] ? pressed : pushed_[k]) - used_[k];
			if (most <= 0)
				continue;		// not touching, or used up
			Real denom = 0;
			Vec3 slide(0, 0, 0);
			for (int m = 0; m < c.count; m++) {
				const int i = c.i[m];
				slide += c.w[m] * (Vec3(x[i], y[i], z[i]) - x0(i));
				denom += c.w[m] * c.w[m] * inv_mass[i];
			}
			if (denom <= Real(1e-12))
				continue;
			slide -= Dot(slide, c.n) * c.n;		// the relative motion along the contact
			const Real length = Length(slide), take = length < most ? length : most;
			if (take <= 0)
				continue;
			used_[k] += take;
			const Vec3 d = (-take / (length * denom)) * slide;
			for (int m = 0; m < c.count; m++) {
				const int i = c.i[m];
				const Real s = c.w[m] * inv_mass[i];
				x[i] += s * d.x; y[i] += s * d.y; z[i] += s * d.z;
			}
		}
}

int SelfCollision::Zone(int i) {
	while (zone_[std::size_t(i)] != i) {
		zone_[std::size_t(i)] = zone_[std::size_t(zone_[std::size_t(i)])];
		i = zone_[std::size_t(i)];
	}
	return i;
}

std::size_t SelfCollision::MoveZones(const Points& x0, Real* x, Real* y, Real* z, const Real* inv_mass, std::size_t& particles) {
	const std::size_t n = zone_.size();
	// the zones' members, grouped by root
	std::vector<std::vector<int>> members;
	std::vector<int> index(n, -1);
	for (std::size_t i = 0; i < n; i++) {
		const int r = Zone(int(i));
		if (index[std::size_t(r)] < 0) {
			index[std::size_t(r)] = int(members.size());
			members.emplace_back();
		}
		members[std::size_t(index[std::size_t(r)])].push_back(int(i));
	}
	std::size_t zones = 0;
	particles = 0;
	for (const std::vector<int>& m : members) {
		if (m.size() < 2)		// (a zone of one is no zone)
			continue;
		zones++;
		particles += m.size();
		// a zone holding a fixed particle (pinned or held) cannot move as
		// the others would have it: it stays where it started, but for the
		// fixed particles, which go where they are put
		bool fixed = false;
		double mass = 0;
		Vec3 c0(0, 0, 0), d(0, 0, 0);
		for (int i : m) {
			if (inv_mass[i] <= 0) { fixed = true; continue; }
			const Real w = Real(1) / inv_mass[i];
			mass += double(w);
			c0 += w * x0(i);
			d += w * (Vec3(x[i], y[i], z[i]) - x0(i));
		}
		if (fixed || mass <= 0) {
			for (int i : m)
				if (inv_mass[i] > 0) { x[i] = x0.x[i]; y[i] = x0.y[i]; z[i] = x0.z[i]; }
			continue;
		}
		c0 = c0 / Real(mass);
		d = d / Real(mass);		// the mean motion
		// the angular momentum of the motion about the centre, the inertia
		Vec3 l(0, 0, 0);
		Mat3 inertia(Real(0));
		Real trace = 0;
		for (int i : m) {
			const Real w = Real(1) / inv_mass[i];
			const Vec3 r = x0(i) - c0, u = Vec3(x[i], y[i], z[i]) - x0(i) - d;
			l += w * Cross(r, u);
			const Real rr = Dot(r, r);
			trace += w * rr;
			inertia += w * (Mat3(rr) - OuterProduct(r, r));
		}
		// (regularised: a zone on a line has no inertia about it)
		inertia += Mat3(Real(1e-6) * trace + Real(1e-12));
		const Vec3 omega = Inverse(inertia) * l;		// the rotation over the step: axis times angle
		const Real angle = Length(omega);
		const Vec3 k = angle > Real(1e-12) ? omega / angle : Vec3(0, 0, 0);
		const Real co = std::cos(angle), si = std::sin(angle);
		for (int i : m) {
			const Vec3 r = x0(i) - c0;
			const Vec3 rot = r * co + Cross(k, r) * si + k * (Dot(k, r) * (Real(1) - co));
			const Vec3 p = c0 + d + rot;
			x[i] = p.x; y[i] = p.y; z[i] = p.z;
		}
	}
	return zones;
}

SelfCollisionStats SelfCollision::Resolve(const Points& x0, Real* x, Real* y, Real* z, const Real* inv_mass,
                                          std::vector<char>* frozen) {
	OPENCLOTH_PROFILE("SelfCollision::Resolve");
	SelfCollisionStats stats;
	const Points x1{ x, y, z };
	kept_valid_ = candidates_valid_ = false;		// (Detect(): nothing kept from another step)
	// 1. resolve: push the pairs apart, a few passes. The broad phase runs
	// once, its boxes grown by what a pass may move a particle; the later
	// passes check the same pairs (the fail-safe looks at all of them again)
	// (clean: the last detection found nothing and nothing has moved since,
	// so a detection without the proximity test on the same candidates finds
	// nothing either; fresh: and its candidates were the broad phase's of the
	// positions as they are, so running it again finds nothing too. Those
	// detections are skipped.)
	bool clean = false, fresh = false;
	for (int pass = 0; pass < passes; pass++) {
		Detect(x0, x1, true, pass == 0, thickness, contacts_);
		if (pass == 0)
			stats.contacts = contacts_.size();
		if (contacts_.empty()) {
			clean = true;
			fresh = pass == 0;
			break;
		}
		stats.passes = pass + 1;
		// the contacts keep their particles, weights and normal; every sweep
		// pushes apart the pairs still closer than the thickness, so that a
		// stack of layers settles without detecting again
		const std::size_t n = contacts_.size();
		for (int sweep = 0; sweep < (sweeps > 1 ? sweeps : 1); sweep++)		// forwards, backwards, ...
			for (std::size_t k = 0; k < n; k++)
				ApplyContactPosition(contacts_[sweep % 2 ? n - 1 - k : k], x, y, z, inv_mass, thickness, max_correction);
	}
	// 2. rigid impact zones: the particles of each crossing pair join one
	// zone, every zone moves rigidly; until nothing crosses
	if (impact_zones && !clean) {
		zone_.resize(mesh_.num_particles);
		for (std::size_t i = 0; i < zone_.size(); i++) zone_[i] = int(i);
		for (int it = 0; it < zone_iterations; it++) {
			// the zones' rigid motion can leave the first broad phase's boxes
			const bool again = it > 0 || passes <= 0;
			Detect(x0, x1, false, again, thickness, contacts_);
			if (contacts_.empty()) {
				fresh = again;
				break;
			}
			for (const Contact& c : contacts_)
				for (int k = 1; k < c.count; k++) {
					const int a = Zone(c.i[0]), b = Zone(c.i[k]);
					if (a != b) zone_[std::size_t(b)] = a;
				}
			stats.zones = MoveZones(x0, x, y, z, inv_mass, stats.zone_particles);
			stats.zone_iterations = it + 1;
		}
	}
	// the zones of two or more particles, numbered, for drawing them
	zone_ids_.assign(mesh_.num_particles, -1);
	if (stats.zone_iterations > 0) {
		std::vector<int> count(zone_.size(), 0), id(zone_.size(), -1);
		for (std::size_t i = 0; i < zone_.size(); i++) count[std::size_t(Zone(int(i)))]++;
		int next = 0;
		for (std::size_t i = 0; i < zone_.size(); i++) {
			const std::size_t r = std::size_t(Zone(int(i)));
			if (count[r] < 2) continue;
			if (id[r] < 0) id[r] = next++;
			zone_ids_[i] = id[r];
		}
	}
	// 3. the last fail-safe: whatever still passes through the cloth goes back
	// to its start, which is free of intersections; that can make new
	// crossings with moving neighbours, so again until none is left
	if (frozen)
		frozen->assign(mesh_.num_particles, 0);
	std::vector<char> back(mesh_.num_particles, 0);
	// (putting particles back only shrinks their motion: the first broad phase covers the rest)
	for (bool first = true; !fresh; first = false) {
		// (the first round's candidates from the last broad phase's, when it
		// ran in this Resolve() with the same margin: FailSafeCandidates())
		const bool update = first && kept_valid_ && candidates_valid_ && candidates_margin_ == thickness;
		if (update)
			FailSafeCandidates(x0, x1);
		Detect(x0, x1, false, first && !update, thickness, contacts_);
		bool changed = false;
		for (const Contact& c : contacts_)
			for (int k = 0; k < c.count; k++) {
				const std::size_t i = std::size_t(c.i[k]);
				if (back[i])
					continue;
				back[i] = 1;
				x[i] = x0.x[i]; y[i] = x0.y[i]; z[i] = x0.z[i];
				stats.frozen++;
				changed = true;
			}
		if (!changed)
			break;
	}
	if (frozen)
		*frozen = back;
	return stats;
}

}	// namespace opencloth
