// Last modified: 23 December 2026
// shaders/collision/proximity.glsl: the narrow phase of self-collision,
// line for line opencloth's core/src/proximity.cpp (#27; Ericson,
// "Real-Time Collision Detection", 2005, sections 5.1.5 and 5.1.9), so that
// the GPU finds the same contacts as the CPU. A contact's weights w and unit
// normal n give its separation n . sum w[k] x[k] (the normal pointing from
// the triangle to the vertex, from the first edge to the second); the
// positions come as arguments (x now, s at the step's start, for the side).

// the barycentric weights (u, v, t) of the point of triangle (a, b, c) closest to p
vec3 closest_on_triangle(vec3 p, vec3 a, vec3 b, vec3 c) {
	vec3 ab = b - a, ac = c - a, ap = p - a;
	float d1 = dot(ab, ap), d2 = dot(ac, ap);
	if (d1 <= 0.0 && d2 <= 0.0) return vec3(1.0, 0.0, 0.0);
	vec3 bp = p - b;
	float d3 = dot(ab, bp), d4 = dot(ac, bp);
	if (d3 >= 0.0 && d4 <= d3) return vec3(0.0, 1.0, 0.0);
	float vc = d1 * d4 - d3 * d2;
	if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) { float v = d1 / (d1 - d3); return vec3(1.0 - v, v, 0.0); }
	vec3 cp = p - c;
	float d5 = dot(ab, cp), d6 = dot(ac, cp);
	if (d6 >= 0.0 && d5 <= d6) return vec3(0.0, 0.0, 1.0);
	float vb = d5 * d2 - d1 * d6;
	if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) { float w = d2 / (d2 - d6); return vec3(1.0 - w, 0.0, w); }
	float va = d3 * d6 - d5 * d4;
	if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
		float w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
		return vec3(0.0, 1.0 - w, w);
	}
	float denom = 1.0 / (va + vb + vc);
	float v = vb * denom, w = vc * denom;
	return vec3(1.0 - v - w, v, w);
}

float clamp01(float v) { return v < 0.0 ? 0.0 : (v > 1.0 ? 1.0 : v); }

// the parameters (s, t) of the closest points p1 + s (p2 - p1), q1 + t (q2 - q1) of two segments
vec2 closest_on_segments(vec3 p1, vec3 p2, vec3 q1, vec3 q2) {
	vec3 d1 = p2 - p1, d2 = q2 - q1, r = p1 - q1;
	float a = dot(d1, d1), e = dot(d2, d2), f = dot(d2, r);
	const float tiny = 1e-20;
	if (a <= tiny && e <= tiny) return vec2(0.0);
	if (a <= tiny) return vec2(0.0, clamp01(f / e));
	float c = dot(d1, r);
	if (e <= tiny) return vec2(clamp01(-c / a), 0.0);
	float b = dot(d1, d2), denom = a * e - b * b;
	float s = denom > tiny ? clamp01((b * f - c * e) / denom) : 0.0;
	float t = (b * s + f) / e;
	if (t < 0.0) { t = 0.0; s = clamp01(-c / a); }
	else if (t > 1.0) { t = 1.0; s = clamp01((b - c) / a); }
	return vec2(s, t);
}

// the normal from a direction between the sides, or 'fallback' when they
// (nearly) touch and the direction is rounding; turned to the side the pair
// started on: s0 = sum w[k] start[k]
vec3 orient(vec3 direction, vec3 fallback, float thickness, vec3 s0) {
	float len = length(direction);
	vec3 n = len > 1e-3 * thickness ? direction / len : fallback;
	float fl = length(n);
	n = fl < 1e-12 ? vec3(0.0, 1.0, 0.0) : n / fl;
	return dot(n, s0) < 0.0 ? -n : n;
}

// vertex p against triangle (a, b, c): true if closer than 'thickness'; the
// weights of (p, a, b, c), the normal and the separation
bool vertex_triangle(vec3 p, vec3 a, vec3 b, vec3 c, vec3 sp, vec3 sa, vec3 sb, vec3 sc, float thickness,
                     out vec4 w, out vec3 n, out float distance) {
	vec3 bc = closest_on_triangle(p, a, b, c);
	vec3 q = bc.x * a + bc.y * b + bc.z * c;
	w = vec4(1.0, -bc);
	n = vec3(0.0);
	distance = length(p - q);
	if (!(distance < thickness)) return false;
	n = orient(p - q, cross(b - a, c - a), thickness, w.x * sp + w.y * sa + w.z * sb + w.w * sc);
	distance = dot(n, p - q);
	return true;
}

// edge (p1, p2) against edge (q1, q2): true if closer than 'thickness'
bool edge_edge(vec3 p1, vec3 p2, vec3 q1, vec3 q2, vec3 s1, vec3 s2, vec3 r1, vec3 r2, float thickness,
               out vec4 w, out vec3 n, out float distance) {
	vec2 st = closest_on_segments(p1, p2, q1, q2);
	vec3 P = p1 + st.x * (p2 - p1), Q = q1 + st.y * (q2 - q1);
	w = vec4(-(1.0 - st.x), -st.x, 1.0 - st.y, st.y);
	n = vec3(0.0);
	distance = length(Q - P);
	if (!(distance < thickness)) return false;
	n = orient(Q - P, cross(p2 - p1, q2 - q1), thickness, w.x * s1 + w.y * s2 + w.z * r1 + w.w * r2);
	distance = dot(n, Q - P);
	return true;
}
