// Last modified: 24 December 2026
// shaders/collision/respond.glsl: a moved particle and the obstacles
// (collision/obstacles.glsl), for the methods that keep a velocity (Implicit
// Euler, explicit and semi-implicit Euler): pushed out; the velocity into the
// surface stops, and along it Coulomb's law relative to the surface (the
// contact scenes: at most mu times the push, as an impulse) or the 0.1 demos'
// model (kept at 1 - friction)
#include "collision/obstacles.glsl"
void respond(inout vec3 x, inout vec3 v, float h) {
	float mu;
	vec3 surface, pushed = push_out(x, surface, mu);
	vec3 push = pushed - x;
	if (dot(push, push) > 0.0) {
		vec3 n = normalize(push);
		if (coulomb != 0) {
			vec3 rel = v - surface;
			float vn = dot(rel, n);
			vec3 along = rel - vn * n;
			float l = length(along), most = mu * (max(-vn, 0.0) + length(push) / h);
			along *= l <= most ? 0.0 : 1.0 - most / l;
			v = surface + along + max(vn, 0.0) * n;
		} else {
			float vn = dot(v, n);
			v = (1.0 - friction) * (v - vn * n) + max(vn, 0.0) * n;
		}
	}
	x = pushed;
}
