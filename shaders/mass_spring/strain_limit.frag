// Last modified: 23 December 2026
// shaders/mass_spring/strain_limit.frag: GPU Mass Spring Verlet, pass 2: strain limiting and the
// obstacles (collision/obstacles.glsl)
// mass-spring 2. strain limiting (x_prev moves with x), then the obstacles:
// pushed out; the motion into the surface stops, and along it Coulomb's law
// relative to the surface (the contact scenes) or the 0.1 demo's model (kept
// at 1 - friction). Writes the positions and the previous positions.
uniform sampler2D x_tex, prev_tex, pin_tex;
#include "common/grid.glsl"
uniform vec3 rest;
uniform float max_stretch;		// 0: no strain limiting
uniform float h;
#include "collision/obstacles.glsl"
layout(location = 0) out vec4 frag;
layout(location = 1) out vec4 frag_prev;
const ivec3 kNeighbours[8] = ivec3[8](
	ivec3(1, 0, 0), ivec3(0, -1, 0), ivec3(-1, 0, 0), ivec3(0, 1, 0),
	ivec3(1, -1, 1), ivec3(-1, -1, 1), ivec3(-1, 1, 1), ivec3(1, 1, 1));
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	ivec2 rows = layer_rows(c);		// c's layer
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	vec3 x_prev = texelFetch(prev_tex, c, 0).xyz;
	if (max_stretch > 0.0 && texelFetch(pin_tex, c, 0).r < 0.5) {
		vec3 correction = vec3(0.0);
		float stretched = 0.0;
		for (int k = 0; k < 8; k++) {
			ivec2 n = c + kNeighbours[k].xy;
			if (off_layer(rows, n))
				continue;
			vec3 d = texelFetch(x_tex, n, 0).xyz - x;
			float l = length(d), limit = max_stretch * rest[kNeighbours[k].z];
			if (l > limit) {
				float share = texelFetch(pin_tex, n, 0).r > 0.5 ? 1.0 : 0.5;
				correction += (share * (l - limit) / l) * d;
				stretched += 1.0;
			}
		}
		if (stretched > 0.0) {
			x += correction / stretched;
			x_prev += correction / stretched;
		}
	}
	// the obstacles (gpu_obstacles.h)
	float mu;
	vec3 surface, pushed = push_out(x, surface, mu);
	vec3 push = pushed - x;
	if (dot(push, push) > 0.0) {
		vec3 n = normalize(push), v = x - x_prev;		// v: the motion over the substep
		if (coulomb != 0) {
			// Coulomb's law relative to the surface: the motion into it stops,
			// and the sliding loses friction x (that and the push), all of it if less
			vec3 rel = v - surface * h;
			float vn = dot(rel, n);
			vec3 along = rel - vn * n;
			float l = length(along), most = mu * (max(-vn, 0.0) + length(push));
			along *= l <= most ? 0.0 : 1.0 - most / l;
			x_prev = pushed - (surface * h + along + max(vn, 0.0) * n);
		} else {
			float vn = dot(v, n);
			vec3 kept = (1.0 - friction) * (v - vn * n) + max(vn, 0.0) * n;
			x_prev = pushed - kept;
		}
	}
	frag = vec4(pushed, 1.0);
	frag_prev = vec4(x_prev, 1.0);
}
