// Last modified: 23 December 2026
// shaders/mass_spring/verlet.frag: GPU Mass Spring Verlet (the 0.1 demo OpenCloth_Verlet_GLSL(GPGPU)), pass 1
// mass-spring 1. forces and Verlet (pin_tex: r pinned, g mass), into two
// textures: the new positions and the old ones (the next previous positions)
uniform sampler2D x_tex, prev_tex, pin_tex;
#include "common/grid.glsl"
uniform vec3 rest, ks, kd;		// structural, shear, bending; kd negative = damping
uniform vec3 gravity;
uniform float damping, h;		// air drag per kg (1/s, negative = drag), the step
uniform vec3 mouse;				// the mouse spring: ks, kd, max force
uniform ivec2 drag_texel;
uniform vec3 drag_target;
#include "collision/held.glsl"
layout(location = 0) out vec4 frag;
layout(location = 1) out vec4 frag_prev;		// the positions before: the next substep's previous ones
const ivec3 kNeighbours[12] = ivec3[12](
	ivec3(1, 0, 0), ivec3(0, -1, 0), ivec3(-1, 0, 0), ivec3(0, 1, 0),
	ivec3(1, -1, 1), ivec3(-1, -1, 1), ivec3(-1, 1, 1), ivec3(1, 1, 1),
	ivec3(2, 0, 2), ivec3(0, -2, 2), ivec3(-2, 0, 2), ivec3(0, 2, 2));
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	ivec2 rows = layer_rows(c);		// c's layer
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	vec3 x_prev = texelFetch(prev_tex, c, 0).xyz;
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	vec3 next = x;
	if (pin.r < 0.5) {
		float m = pin.g;
		vec3 v = (x - x_prev) / h;
		vec3 f = m * (gravity + damping * v);
		for (int k = 0; k < 12; k++) {
			ivec2 n = c + kNeighbours[k].xy;
			int kind = kNeighbours[k].z;
			if (off_layer(rows, n))
				continue;
			vec3 xj = texelFetch(x_tex, n, 0).xyz;
			vec3 vj = (xj - texelFetch(prev_tex, n, 0).xyz) / h;
			vec3 d = x - xj;
			float l = length(d);
			if (l == 0.0)
				continue;
			float s = -ks[kind] * (l - rest[kind]) + kd[kind] * (dot(v - vj, d) / l);
			f += (s / l) * d;
		}
		if (c == drag_texel) {		// the mouse spring, its force limited
			vec3 d = x - drag_target;
			float l = length(d);
			if (l > 1e-6) {
				vec3 dir = d / l;
				f += (-mouse.x * min(l, mouse.z / mouse.x) + mouse.y * dot(v, dir)) * dir;
			}
		}
		next = x + (x - x_prev) + f * (h * h / m);
	} else if (c == drag_texel) {
		next = drag_target;		// a pinned particle follows the mouse
	} else {
		held_at(c, next);		// a held one moves as the scene says
	}
	frag = vec4(next, 1.0);
	frag_prev = vec4(x, 1.0);
}
