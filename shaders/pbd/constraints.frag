// Last modified: 30 December 2026
// shaders/pbd/constraints.frag: GPU PBD, pass 2: one Jacobi pass of the distance constraints, then the
// obstacles (collision/obstacles.glsl)
// With SELF_CONTACTS (#96, OGC's contact model) each pass also takes the
// cloth's contacts with itself, OGC's as hard constraints (collision/
// ogc_constraint.glsl, as GPU XPBD's) from the positions at the substep's
// start (start_tex), and keeps the particle within its displacement bound.
// 2. one constraint pass (Jacobi), then the colliders
uniform sampler2D x_tex, pin_tex;
#ifdef SELF_CONTACTS
uniform sampler2D start_tex;		// the positions at the substep's start
#endif
#include "common/grid.glsl"
uniform vec3 rest;				// rest lengths: structural, shear, bending
uniform vec3 stiffness;
uniform vec3 enabled;			// 1: on
uniform float relaxation, mouse_stiffness;
#include "common/drag.glsl"
#include "collision/obstacles.glsl"
#ifdef SELF_CONTACTS
#include "collision/ogc_constraint.glsl"
#endif
layout(location = 0) out vec4 frag;
// neighbours on the grid: (di, dj, kind); kind 0 structural, 1 shear, 2 bending
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	ivec2 rows = layer_rows(c);		// c's layer
	vec4 here = texelFetch(x_tex, c, 0);
	vec3 x = here.xyz;
	if (texelFetch(pin_tex, c, 0).r < 0.5) {
		vec3 sum = vec3(0.0);
		float count = 0.0;
		for (int k = 0; k < 12; k++) {
			ivec2 n = c + kNeighbours[k].xy;
			int kind = kNeighbours[k].z;
			if (enabled[kind] < 0.5 || off_layer(rows, n))
				continue;
			// the distance constraint: half the error each, all of it if the
			// neighbour is pinned
			vec3 d = texelFetch(x_tex, n, 0).xyz - x;
			float l = length(d);
			count += 1.0;
			if (l == 0.0)
				continue;
			float share = texelFetch(pin_tex, n, 0).r > 0.5 ? 1.0 : 0.5;
			sum += (stiffness[kind] * (l - rest[kind]) / l * share) * d;
		}
		if (c == drag_texel) {
			sum += mouse_stiffness * (drag_target - x);
			count += 1.0;
		}
		if (count > 0.0)
			x += (relaxation / count) * sum;
#ifdef SELF_CONTACTS
		int contacts;		// OGC's, as GPU XPBD's
		float pm = texelFetch(pin_tex, c, 0).g;
		x += ogc_correction(c.y * grid.x + c.x, pm > 0.0 ? 1.0 / pm : 0.0, contacts);
#endif
	}
	// the obstacles (gpu_obstacles.h), the push added up in w
	float mu;
	vec3 surface, pushed = push_out(x, surface, mu);
#ifdef SELF_CONTACTS
	if (texelFetch(pin_tex, c, 0).r < 0.5) pushed = ogc_bounded(c, pushed);		// within its bound from the start
#endif
	frag = vec4(pushed, here.w + length(pushed - x));
}
