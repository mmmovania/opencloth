// Last modified: 2 January 2027
// shaders/collision/icm.glsl: Volino and Magnenat-Thalmann's intersection
// contour minimization (SIGGRAPH 2006; #94), the untangling of a cloth that
// is through itself, one edge-triangle crossing at a time. Where edge E
// (x0 -> x1) crosses triangle A (normal n) at P, the intersection contour
// (the polyline where the cloth meets itself) goes on from P along the
// crossings of A with the edge's one or two faces B_i, to their other
// crossing points Q_i; R_i the unit vector from P to Q_i. Moving the edge by
// d relative to A moves P by d - E (n.d) / (n.E) (with the edge, then along
// it, back onto A's plane), which changes the contour's length by
// -sum R_i . dP: the direction that shortens it fastest is
//     G = sum_i (R_i - n (E . R_i) / (n . E)),
// along which the edge goes relative to the triangle. A contour with no
// segment here (the crossing at the cloth's border) gets the way off the
// edge's nearer end instead: the intersection slides along E towards it.
// Includes nothing; the includer has the positions.

// segment p -> q through triangle (a, b, c) (the test CountIntersections
// uses: core/src/mesh_collider.cpp's SegmentTriangle); t: where along it
bool segment_triangle(vec3 p, vec3 q, vec3 a, vec3 b, vec3 c, out float t) {
	t = 0.0;
	vec3 d = q - p, e1 = b - a, e2 = c - a, h = cross(d, e2);
	float det = dot(e1, h);
	if (abs(det) < 1e-12 * dot(d, d) * (dot(e1, e1) + dot(e2, e2)) + 1e-30) return false;		// parallel to the triangle (relative: float)
	float f = 1.0 / det;
	vec3 s = p - a;
	float u = f * dot(s, h);
	if (u < 0.0 || u > 1.0) return false;
	vec3 qv = cross(s, e1);
	float v = f * dot(d, qv);
	if (v < 0.0 || u + v > 1.0) return false;
	t = f * dot(e2, qv);
	return t >= 0.0 && t <= 1.0;
}

// where triangles B (b0, b1, b2) and A (a0, a1, a2) cross, other than at P:
// of the edges of each through the other, the point farthest from P
bool other_crossing(vec3 p, vec3 b0, vec3 b1, vec3 b2, vec3 a0, vec3 a1, vec3 a2, out vec3 q) {
	q = p;
	float far = 0.0, t;
	vec3 s[6], e[6];
	s[0] = b0; e[0] = b1; s[1] = b1; e[1] = b2; s[2] = b2; e[2] = b0;
	s[3] = a0; e[3] = a1; s[4] = a1; e[4] = a2; s[5] = a2; e[5] = a0;
	for (int k = 0; k < 6; k++) {
		bool hit = k < 3 ? segment_triangle(s[k], e[k], a0, a1, a2, t) : segment_triangle(s[k], e[k], b0, b1, b2, t);
		if (!hit) continue;
		vec3 x = mix(s[k], e[k], t);
		float d = length(x - p);
		if (d > far) { far = d; q = x; }
	}
	return far > 1e-6 * (length(b1 - b0) + length(a1 - a0));
}

// the direction G for edge x0 -> x1 through triangle (a, b, c) at t along
// it, the edge's faces' third corners o[0], o[1] ('faces' of them)
vec3 icm_direction(vec3 x0, vec3 x1, int faces, vec3 o0, vec3 o1, vec3 a, vec3 b, vec3 c, float t) {
	vec3 p = mix(x0, x1, t), e = x1 - x0, n = cross(b - a, c - a), g = vec3(0.0);
	float ne = dot(n, e);
	if (abs(ne) < 1e-30) return vec3(0.0);
	for (int i = 0; i < 2; i++) {
		if (i >= faces) break;
		vec3 q;
		if (!other_crossing(p, x0, x1, i == 0 ? o0 : o1, a, b, c, q)) continue;
		vec3 r = normalize(q - p);
		g += r - n * (dot(e, r) / ne);
	}
	if (dot(g, g) < 1e-12) g = (t < 0.5 ? 1.0 : -1.0) * sign(ne) * normalize(n);		// off the nearer end
	return g;
}
