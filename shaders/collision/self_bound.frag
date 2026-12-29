// Last modified: 29 December 2026
// shaders/collision/self_bound.frag: each particle's displacement bound
// after Offset Geometric Contact (Chen, Hsu, Liu, Macklin, Yang and Yuksel,
// SIGGRAPH 2025, Eq. 21; #95): b = gamma min(d_v, d_E, d_T), where
//   d_v: from the particle to the nearest triangle it is not part of,
//   d_E: from each of its edges to the nearest edge that shares no particle
//        with it, the least,
//   d_T: from each of its triangles to the nearest particle not in it, the
//        least,
// each at most the query radius 'reach' (r_q: none nearer, r_q). A particle
// that moves less than b in a substep, from where it was when b was found,
// cannot pass through anything (OGC's conservative bound, gamma < 1/2; 0.45
// as theirs). OGC finds d_T with an atomic minimum over each triangle's
// vertices; here each particle gathers it itself: its own triangles (every
// triangle round it) against the particles near them are the search's
// second role, its own edges against the edges near them the third, and it
// against the triangles near it the first (collision/self_contacts.glsl,
// with gather_tex = start_tex = the positions now and reach = r_q). Writes
// b in r.
#include "collision/self_contacts.glsl"
uniform float gamma;
layout(location = 0) out vec4 bound_out;
float nearest[3];		// d_v, d_T, d_E: the roles 1, 2, 3
void use(ivec4 i, vec4 w, vec3 n, float distance, float share) {
	int role = contact_code % 4 - 1;
	float d = abs(distance);
	if (role == 0) nearest[0] = min(nearest[0], d);
	else if (role == 1) nearest[1] = min(nearest[1], d);
	else nearest[2] = min(nearest[2], d);
}
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	nearest[0] = nearest[1] = nearest[2] = reach;
	contacts(c.y * textureSize(gather_tex, 0).x + c.x);
	bound_out = vec4(gamma * min(nearest[0], min(nearest[1], nearest[2])), 0.0, 0.0, 0.0);
}
