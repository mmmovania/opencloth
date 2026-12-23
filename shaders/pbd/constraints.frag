// Last modified: 23 December 2026
// shaders/pbd/constraints.frag: GPU PBD, pass 2: one Jacobi pass of the distance constraints, then the
// obstacles (collision/obstacles.glsl)
// 2. one constraint pass (Jacobi), then the colliders
uniform sampler2D x_tex, pin_tex;
uniform int side;				// particles per side
uniform vec3 rest;				// rest lengths: structural, shear, bending
uniform vec3 stiffness;
uniform vec3 enabled;			// 1: on
uniform float relaxation, mouse_stiffness;
uniform ivec2 drag_texel;
uniform vec3 drag_target;
#include "collision/obstacles.glsl"
layout(location = 0) out vec4 frag;
// neighbours on the grid: (di, dj, kind); kind 0 structural, 1 shear, 2 bending
const ivec3 kNeighbours[12] = ivec3[12](
	ivec3(1, 0, 0), ivec3(0, -1, 0), ivec3(-1, 0, 0), ivec3(0, 1, 0),
	ivec3(1, -1, 1), ivec3(-1, -1, 1), ivec3(-1, 1, 1), ivec3(1, 1, 1),
	ivec3(2, 0, 2), ivec3(0, -2, 2), ivec3(-2, 0, 2), ivec3(0, 2, 2));
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 here = texelFetch(x_tex, c, 0);
	vec3 x = here.xyz;
	if (texelFetch(pin_tex, c, 0).r < 0.5) {
		vec3 sum = vec3(0.0);
		float count = 0.0;
		for (int k = 0; k < 12; k++) {
			ivec2 n = c + kNeighbours[k].xy;
			int kind = kNeighbours[k].z;
			if (enabled[kind] < 0.5 || any(lessThan(n, ivec2(0))) || any(greaterThanEqual(n, ivec2(side))))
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
	}
	// the obstacles (gpu_obstacles.h), the push added up in w
	float mu;
	vec3 surface, pushed = push_out(x, surface, mu);
	frag = vec4(pushed, here.w + length(pushed - x));
}
