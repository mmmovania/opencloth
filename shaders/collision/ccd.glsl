// Last modified: 1 January 2027
// shaders/collision/ccd.glsl: continuous collision detection of the cloth
// with itself (#92), line for line opencloth's core/src/ccd.cpp
// (VertexTriangleCcd, EdgeEdgeCcd, CubicRoots; Provot 1997, Bridson, Fedkiw
// and Anderson 2002): each point moves on a straight line from its start
// (x0) to its end (x1) over the substep; a vertex and a triangle, or two
// edges, meet when the four points are coplanar (a cubic in t) and close
// there. In float (no doubles in GLSL 3.3 or WebGL2), so:
//   - the points are taken relative to the pair's first (a translation
//     changes nothing, and the numbers stay small);
//   - "close at a root" is within 1e-5 m + 5 % of the thickness (the CPU's
//     1e-6 m + 0.1 %, rounding in double): a few more hits, never fewer; a
//     hit only pushes a pair that ends closer than the thickness along its
//     normal (collision/self_ccd.frag), so an extra one costs nothing;
//   - the roots are bracketed on the pieces where the cubic is monotonic and
//     bisected 30 times (2^-30 of the substep).
// Each test returns the contact as proximity.glsl's do: the weights w of the
// four points, the unit normal n turned to the side the pair started on, and
// 'distance', the separation n . sum w[k] x1[k] at the end. Includes
// collision/proximity.glsl first (with ccd_proximity, a pair already within
// the thickness at the end is a contact, as the CPU's Detect with
// 'proximity').

// ccd_proximity 0 (the impact zones and the fail-safe, #93): only the pairs
// that pass through each other on the way, not those that merely end close
uniform int ccd_proximity;

// the roots in [0, 1] of c3 t^3 + c2 t^2 + c1 t + c0, in increasing order
// (three samples, 0, 0.5 and 1, when all the coefficients vanish)
float cubic_at(vec4 c, float t) { return ((c.w * t + c.z) * t + c.y) * t + c.x; }
int cubic_roots(vec4 coef, out float roots[3]) {		// coef: c0, c1, c2, c3
	roots[0] = 0.0; roots[1] = 0.5; roots[2] = 1.0;
	float scale = max(max(abs(coef.x), abs(coef.y)), max(abs(coef.z), abs(coef.w)));
	if (scale < 1e-30) return 3;		// the four points stay coplanar: tested a few times instead
	vec4 c = coef / scale;
	// on [0, 1] the cubic lies in the convex hull of its Bernstein
	// coefficients: all of one sign, no root (most pairs end here)
	float b0 = c.x, b1 = c.x + c.y / 3.0, b2 = c.x + (2.0 * c.y + c.z) / 3.0, b3 = c.x + c.y + c.z + c.w;
	if ((b0 > 0.0 && b1 > 0.0 && b2 > 0.0 && b3 > 0.0) || (b0 < 0.0 && b1 < 0.0 && b2 < 0.0 && b3 < 0.0)) return 0;
	// [0, 1] split at the extrema, so that each piece is monotonic
	float ts[4];
	ts[0] = 0.0; ts[1] = 1.0; ts[2] = 1.0; ts[3] = 1.0;
	int nt = 1;
	float A = 3.0 * c.w, B = 2.0 * c.z, C = c.y;
	if (abs(A) > 1e-6) {
		float disc = B * B - 4.0 * A * C;
		if (disc >= 0.0) {
			float s = sqrt(disc), r1 = (-B - s) / (2.0 * A), r2 = (-B + s) / (2.0 * A);
			if (r1 > r2) { float r = r1; r1 = r2; r2 = r; }
			if (r1 > 0.0 && r1 < 1.0) ts[nt++] = r1;
			if (r2 > 0.0 && r2 < 1.0) ts[nt++] = r2;
		}
	} else if (abs(B) > 1e-6) {
		float r = -C / B;
		if (r > 0.0 && r < 1.0) ts[nt++] = r;
	}
	ts[nt++] = 1.0;
	int count = 0;
	for (int k = 0; k + 1 < nt; k++) {
		float lo = ts[k], hi = ts[k + 1], flo = cubic_at(c, lo), fhi = cubic_at(c, hi);
		if (flo == 0.0) {
			if (count == 0 || roots[count - 1] != lo) roots[count++] = lo;
			continue;
		}
		if (flo * fhi > 0.0) continue;
		for (int it = 0; it < 30; it++) {		// bisection
			float mid = 0.5 * (lo + hi), fm = cubic_at(c, mid);
			if (flo * fm <= 0.0) hi = mid;
			else { lo = mid; flo = fm; }
		}
		roots[count++] = 0.5 * (lo + hi);
	}
	return count;
}

// the coefficients (c0, c1, c2, c3) of dot(cross(b - a, c - a), d - a) as a
// cubic in t, each point moving from its x0 by its motion v over the substep
vec4 coplanarity_cubic(vec3 a0, vec3 va, vec3 b0, vec3 vb, vec3 c0, vec3 vc, vec3 d0, vec3 vd) {
	vec3 B0 = b0 - a0, Bv = vb - va, C0 = c0 - a0, Cv = vc - va, D0 = d0 - a0, Dv = vd - va;
	vec3 X0 = cross(B0, C0), X1 = cross(B0, Cv) + cross(Bv, C0), X2 = cross(Bv, Cv);
	return vec4(dot(X0, D0), dot(X1, D0) + dot(X0, Dv), dot(X2, D0) + dot(X1, Dv), dot(X2, Dv));
}

// along axis m, the first points (their starts and ends) more than 'gap'
// from the second: every point moves on a straight line, so the two never
// come closer than 'gap' (the CPU's Separated); the caller gives each set's
// range of m . x
bool separated(float len, vec2 a, vec2 b, float gap) {
	return len >= 1e-30 && (b.x - a.y > gap * len || a.x - b.y > gap * len);
}
vec2 span2(vec3 m, vec3 p, vec3 q) { float s = dot(m, p), t = dot(m, q); return vec2(min(s, t), max(s, t)); }
vec2 join2(vec2 a, vec2 b) { return vec2(min(a.x, b.x), max(a.y, b.y)); }

float ccd_touch(float thickness) { return 1e-5 + 0.05 * thickness; }

// vertex p and triangle (a, b, c) moving from x0 to x1: true if the vertex
// passes through the triangle, or ends closer than 'thickness'
bool vertex_triangle_ccd(vec3 p0, vec3 a0, vec3 b0, vec3 c0, vec3 p1, vec3 a1, vec3 b1, vec3 c1, float thickness,
                         out vec4 w, out vec3 n, out float distance) {
	w = vec4(0.0); n = vec3(0.0); distance = 0.0;
	vec3 o = a0;		// relative to the triangle's first corner at the start
	p0 -= o; a0 -= o; b0 -= o; c0 -= o; p1 -= o; a1 -= o; b1 -= o; c1 -= o;
	vec3 m = cross(b0 - a0, c0 - a0);
	vec2 tri = join2(join2(span2(m, a0, a1), span2(m, b0, b1)), span2(m, c0, c1));
	if (separated(length(m), span2(m, p0, p1), tri, thickness)) return false;
	if (ccd_proximity != 0 && vertex_triangle(p1, a1, b1, c1, p0, a0, b0, c0, thickness, w, n, distance)) return true;
	float roots[3];
	int count = cubic_roots(coplanarity_cubic(a0, a1 - a0, b0, b1 - b0, c0, c1 - c0, p0, p1 - p0), roots);
	for (int k = 0; k < count; k++) {
		float t = roots[k];
		vec3 pt = mix(p0, p1, t), at = mix(a0, a1, t), bt = mix(b0, b1, t), ct = mix(c0, c1, t);
		vec3 bc = closest_on_triangle(pt, at, bt, ct);
		if (length(pt - (bc.x * at + bc.y * bt + bc.z * ct)) < ccd_touch(thickness)) {
			w = vec4(1.0, -bc);
			n = orient(vec3(0.0), cross(bt - at, ct - at), thickness, w.x * p0 + w.y * a0 + w.z * b0 + w.w * c0);		// touching: the triangle's normal
			distance = dot(n, w.x * p1 + w.y * a1 + w.z * b1 + w.w * c1);
			return true;
		}
	}
	// the backup for nearly coplanar motion: the vertex changed sides while
	// close to the triangle and over it
	vec3 n0 = cross(b0 - a0, c0 - a0), n1 = cross(b1 - a1, c1 - a1);
	float l0 = length(n0), l1 = length(n1);
	if (l0 > 1e-20 && l1 > 1e-20) {
		float s0 = dot(n0 / l0, p0 - a0), s1 = dot(n1 / l1, p1 - a1);
		if (s0 * s1 <= 0.0 && abs(s0) < thickness && abs(s1) < thickness) {
			vec3 bc0 = closest_on_triangle(p0, a0, b0, c0), bc1 = closest_on_triangle(p1, a1, b1, c1);
			bool over0 = length(p0 - (bc0.x * a0 + bc0.y * b0 + bc0.z * c0)) < abs(s0) + ccd_touch(thickness);
			bool over1 = length(p1 - (bc1.x * a1 + bc1.y * b1 + bc1.z * c1)) < abs(s1) + ccd_touch(thickness);
			if (over0 || over1) {
				w = vec4(1.0, -(over1 ? bc1 : bc0));
				n = orient(vec3(0.0), n1, thickness, w.x * p0 + w.y * a0 + w.z * b0 + w.w * c0);
				distance = dot(n, w.x * p1 + w.y * a1 + w.z * b1 + w.w * c1);
				return true;
			}
		}
	}
	return false;
}

// edge (p1, p2) and edge (q1, q2): the same; the normal points from the
// first edge to the second at the start
bool edge_edge_ccd(vec3 p10, vec3 p20, vec3 q10, vec3 q20, vec3 p11, vec3 p21, vec3 q11, vec3 q21, float thickness,
                   out vec4 w, out vec3 n, out float distance) {
	w = vec4(0.0); n = vec3(0.0); distance = 0.0;
	vec3 o = p10;		// relative to the first edge's first end at the start
	p10 -= o; p20 -= o; q10 -= o; q20 -= o; p11 -= o; p21 -= o; q11 -= o; q21 -= o;
	vec3 m = cross(p20 - p10, q20 - q10);
	if (separated(length(m), join2(span2(m, p10, p11), span2(m, p20, p21)), join2(span2(m, q10, q11), span2(m, q20, q21)), thickness)) return false;
	if (ccd_proximity != 0 && edge_edge(p11, p21, q11, q21, p10, p20, q10, q20, thickness, w, n, distance)) return true;
	float roots[3];
	int count = cubic_roots(coplanarity_cubic(p10, p11 - p10, p20, p21 - p20, q10, q11 - q10, q20, q21 - q20), roots);
	for (int k = 0; k < count; k++) {
		float tt = roots[k];
		vec3 p1t = mix(p10, p11, tt), p2t = mix(p20, p21, tt), q1t = mix(q10, q11, tt), q2t = mix(q20, q21, tt);
		vec2 st = closest_on_segments(p1t, p2t, q1t, q2t);
		if (length(mix(q1t, q2t, st.y) - mix(p1t, p2t, st.x)) < ccd_touch(thickness)) {
			w = vec4(-(1.0 - st.x), -st.x, 1.0 - st.y, st.y);
			n = orient(vec3(0.0), cross(p2t - p1t, q2t - q1t), thickness, w.x * p10 + w.y * p20 + w.z * q10 + w.w * q20);
			distance = dot(n, w.x * p11 + w.y * p21 + w.z * q11 + w.w * q21);
			return true;
		}
	}
	// the backup: the side of edge q that edge p is on changed while the
	// closest points were close and inside both edges (nearly parallel edges
	// have no side; a vertex-triangle test sees them pass anyway)
	vec3 m0 = cross(p20 - p10, q20 - q10), m1 = cross(p21 - p11, q21 - q11);
	float k0 = length(m0), k1 = length(m1);
	float parallel0 = 0.05 * length(p20 - p10) * length(q20 - q10), parallel1 = 0.05 * length(p21 - p11) * length(q21 - q11);
	if (k0 > 1e-20 && k1 > 1e-20 && k0 > parallel0 && k1 > parallel1) {
		float s0 = dot(m0 / k0, q10 - p10), s1 = dot(m1 / k1, q11 - p11);
		if (s0 * s1 <= 0.0 && abs(s0) < thickness && abs(s1) < thickness) {
			vec2 e0 = closest_on_segments(p10, p20, q10, q20), e1 = closest_on_segments(p11, p21, q11, q21);
			bool inner0 = e0.x > 0.0 && e0.x < 1.0 && e0.y > 0.0 && e0.y < 1.0;
			bool inner1 = e1.x > 0.0 && e1.x < 1.0 && e1.y > 0.0 && e1.y < 1.0;
			if (inner0 || inner1) {
				vec2 st = inner1 ? e1 : e0;
				w = vec4(-(1.0 - st.x), -st.x, 1.0 - st.y, st.y);
				n = orient(vec3(0.0), m1, thickness, w.x * p10 + w.y * p20 + w.z * q10 + w.w * q20);
				distance = dot(n, w.x * p11 + w.y * p21 + w.z * q11 + w.w * q21);
				return true;
			}
		}
	}
	return false;
}
