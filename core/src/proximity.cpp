// Last modified: 16 December 2026
// src/proximity.cpp: see opencloth/proximity.h
#include "opencloth/proximity.h"

#include <cmath>

namespace opencloth {

namespace {
inline Real Clamp01(Real v) { return v < 0 ? Real(0) : (v > 1 ? Real(1) : v); }

// the normal from a direction between the sides, or 'fallback' when they
// (nearly) touch and the direction is rounding; turned to the side the pair
// started on if the start is given
void Orient(Contact& c, const Vec3& direction, const Vec3& fallback, Real thickness, const Points* start) {
	const Real len = Length(direction);
	Vec3 n = len > Real(1e-3) * thickness ? direction / len : fallback;
	const Real fl = Length(n);
	n = fl < Real(1e-12) ? Vec3(0, 1, 0) : n / fl;
	if (start) {
		Vec3 s0(0, 0, 0);
		for (int k = 0; k < c.count; k++)
			s0 += c.w[k] * (*start)(c.i[k]);
		if (Dot(n, s0) < 0)
			n = -n;
	}
	c.n = n;
}
}	// namespace

Vec3 ClosestOnTriangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c) {
	const Vec3 ab = b - a, ac = c - a, ap = p - a;
	const Real d1 = Dot(ab, ap), d2 = Dot(ac, ap);
	if (d1 <= 0 && d2 <= 0) return Vec3(1, 0, 0);
	const Vec3 bp = p - b;
	const Real d3 = Dot(ab, bp), d4 = Dot(ac, bp);
	if (d3 >= 0 && d4 <= d3) return Vec3(0, 1, 0);
	const Real vc = d1 * d4 - d3 * d2;
	if (vc <= 0 && d1 >= 0 && d3 <= 0) { const Real v = d1 / (d1 - d3); return Vec3(1 - v, v, 0); }
	const Vec3 cp = p - c;
	const Real d5 = Dot(ab, cp), d6 = Dot(ac, cp);
	if (d6 >= 0 && d5 <= d6) return Vec3(0, 0, 1);
	const Real vb = d5 * d2 - d1 * d6;
	if (vb <= 0 && d2 >= 0 && d6 <= 0) { const Real w = d2 / (d2 - d6); return Vec3(1 - w, 0, w); }
	const Real va = d3 * d6 - d5 * d4;
	if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) {
		const Real w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
		return Vec3(0, 1 - w, w);
	}
	const Real denom = 1 / (va + vb + vc);
	const Real v = vb * denom, w = vc * denom;
	return Vec3(1 - v - w, v, w);
}

void ClosestOnSegments(const Vec3& p1, const Vec3& p2, const Vec3& q1, const Vec3& q2, Real& s, Real& t) {
	const Vec3 d1 = p2 - p1, d2 = q2 - q1, r = p1 - q1;
	const Real a = Dot(d1, d1), e = Dot(d2, d2), f = Dot(d2, r);
	const Real tiny = Real(1e-20);
	if (a <= tiny && e <= tiny) { s = t = 0; return; }
	if (a <= tiny) { s = 0; t = Clamp01(f / e); return; }
	const Real c = Dot(d1, r);
	if (e <= tiny) { t = 0; s = Clamp01(-c / a); return; }
	const Real b = Dot(d1, d2), denom = a * e - b * b;
	s = denom > tiny ? Clamp01((b * f - c * e) / denom) : Real(0);
	t = (b * s + f) / e;
	if (t < 0) { t = 0; s = Clamp01(-c / a); }
	else if (t > 1) { t = 1; s = Clamp01((b - c) / a); }
}

bool VertexTriangleProximity(int p, int a, int b, int c, const Points& x, Real thickness, Contact& out,
                             const Points* start) {
	const Vec3 xp = x(p), xa = x(a), xb = x(b), xc = x(c);
	const Vec3 bc = ClosestOnTriangle(xp, xa, xb, xc);
	const Vec3 q = bc.x * xa + bc.y * xb + bc.z * xc;
	const Real d = Length(xp - q);
	if (!(d < thickness))
		return false;
	out = Contact();
	out.count = 4;
	out.i[0] = p; out.i[1] = a; out.i[2] = b; out.i[3] = c;
	out.w[0] = 1; out.w[1] = -bc.x; out.w[2] = -bc.y; out.w[3] = -bc.z;
	Orient(out, xp - q, Cross(xb - xa, xc - xa), thickness, start);
	out.distance = Dot(out.n, xp - q);
	return true;
}

bool EdgeEdgeProximity(int p1, int p2, int q1, int q2, const Points& x, Real thickness, Contact& out,
                       const Points* start) {
	const Vec3 a1 = x(p1), a2 = x(p2), b1 = x(q1), b2 = x(q2);
	Real s, t;
	ClosestOnSegments(a1, a2, b1, b2, s, t);
	const Vec3 P = a1 + s * (a2 - a1), Q = b1 + t * (b2 - b1);
	if (!(Length(Q - P) < thickness))
		return false;
	out = Contact();
	out.count = 4;
	out.i[0] = p1; out.i[1] = p2; out.i[2] = q1; out.i[3] = q2;
	out.w[0] = -(1 - s); out.w[1] = -s; out.w[2] = 1 - t; out.w[3] = t;
	Orient(out, Q - P, Cross(a2 - a1, b2 - b1), thickness, start);
	out.distance = Dot(out.n, Q - P);
	return true;
}

}	// namespace opencloth
