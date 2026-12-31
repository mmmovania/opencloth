// Last modified: 31 December 2026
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
// b in r, and d_v, d_T and d_E in g, b and a.
//
// The query radius of each particle its own (#91; OGC's small r_q): the
// thickness + max(motion_scale |x - motion_tex|, floor_move) / gamma, at
// most 'reach': the move it made (the position-based methods: the substep
// before, twice) or is predicted to make (the force-based ones: the path
// ahead), and at least floor_move. The bound stays safe whatever the
// radii: a primitive nearer than a particle's radius is found by its walk,
// so b <= gamma d for it, and one farther gets b <= gamma radius <= gamma d.
// The walk grows only the particle's own boxes by its radius (OWN_BOX,
// own_grow): the boxes of the others, in the hash or the BVH, are grown by
// box_margin, so two overlap when their gap is under 2 box_margin +
// own_grow = the radius. With adaptive 0, every particle's radius is reach.
//
// The bound less a standoff (#96): b = gamma max(min(...) - standoff, 0),
// standoff = opencloth::kOgcStandoff times the thickness (the CPU's
// SelfCollision::Bounds the same). Two pieces then never come nearer than
// the standoff: gamma < 1/2, so both moving their bounds closes less than
// d - standoff. Without it, pieces the solver lets touch close in by a
// factor 1 - 2 gamma a substep, to below what single precision tells apart
// (about 6e-8 m near 1 m), and rounding alone passes them through.
float own_grow = 0.0;
#define OWN_BOX(b) grown(b, own_grow)
#include "collision/self_contacts.glsl"
uniform float gamma, standoff;
uniform sampler2D motion_tex;
uniform int adaptive;
uniform float motion_scale, floor_move;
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
	int p = c.y * textureSize(gather_tex, 0).x + c.x;
	float radius = reach;
	if (adaptive != 0) {
		float moved = motion_scale * length(particle(gather_tex, p) - particle(motion_tex, p));
		radius = thickness + max(moved, floor_move) / gamma;
		if (!(radius <= reach)) radius = reach;		// and if the positions before were not numbers
	}
	own_grow = max(radius - 2.0 * box_margin, 0.0);
	nearest[0] = nearest[1] = nearest[2] = radius;
	contacts(p);
	// r the bound; g, b, a the nearest of each role (d_v, d_T, d_E), for
	// --debug-steps (#98)
	bound_out = vec4(gamma * max(min(nearest[0], min(nearest[1], nearest[2])) - standoff, 0.0), nearest[0], nearest[1], nearest[2]);
}
