// Last modified: 26 December 2026
// shaders/meshless/forces.frag: GPU Meshless FEM (#81), the second pass of a
// force evaluation: each particle i gathers what the phyxels push on it, its
// own F_i d_i and, from its holders' list (the phyxels that have i among
// their neighbours, items (k, d_i of k's fit), in increasing k), F_k d_i(k),
// with gravity, the damping and the mouse:
//   f_i = m g - (damping + mass_damping m) v + F_i d_i + sum F_k d_i(k) + mouse
// as opencloth::ListMeshlessFem; the acceleration f / m out (0 pinned).
#include "common/grid.glsl"
#include "common/lists.glsl"
#include "common/drag.glsl"
uniform sampler2D x_tex, v_tex, pin_tex, f0_tex, f1_tex, f2_tex, di_tex, heads_tex, items_tex;
uniform vec3 gravity;		// m/s^2
uniform vec2 damping;		// N s/m on every particle, 1/s times its mass
uniform vec3 mouse;			// the mouse spring: ks, kd, max force
out vec4 frag;
mat3 stress_at(ivec2 n) { return mat3(texelFetch(f0_tex, n, 0).xyz, texelFetch(f1_tex, n, 0).xyz, texelFetch(f2_tex, n, 0).xyz); }
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 pin = texelFetch(pin_tex, c, 0);
	if (pin.r > 0.5) {
		frag = vec4(0.0);
		return;
	}
	vec3 x = texelFetch(x_tex, c, 0).xyz, v = texelFetch(v_tex, c, 0).xyz;
	float m = pin.g;
	vec3 f = m * gravity - (damping.x + damping.y * m) * v + stress_at(c) * texelFetch(di_tex, c, 0).xyz;
	vec4 head = texelFetch(heads_tex, c, 0);
	for (int k = int(head.x); k < int(head.x + head.y); k++) {
		vec4 it = texelFetch(items_tex, item_texel(k), 0);
		f += stress_at(particle_texel(int(it.x), grid.x)) * it.yzw;
	}
	if (c == drag_texel) {		// the mouse spring (opencloth::MouseSpring)
		vec3 d = x - drag_target;
		float len = length(d);
		if (len >= 1e-6) {
			vec3 dir = d / len;
			f += (-mouse.x * min(len, mouse.z / mouse.x) + mouse.y * dot(v, dir)) * dir;
		}
	}
	frag = vec4(f / m, 0.0);
}
