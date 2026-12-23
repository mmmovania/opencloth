// Last modified: 23 December 2026
// shaders/implicit_euler/b.frag: GPU Implicit Euler, the right-hand side b
// 1. b = M v + h f - h (df/dv) v (pin_tex: r pinned, g mass)
#include "implicit_euler/springs.glsl"
uniform sampler2D x_tex, v_tex, pin_tex;
#include "common/grid.glsl"
uniform vec3 rest, ks, kd, gravity, mouse;
uniform float damping, h;
uniform ivec2 drag_texel;
uniform vec3 drag_target;
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	ivec2 rows = layer_rows(c);		// c's layer
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	if (pin.r > 0.5) { frag = vec4(0.0); return; }
	vec3 x = texelFetch(x_tex, c, 0).xyz, v = texelFetch(v_tex, c, 0).xyz;
	float m = pin.g;
	vec3 f = m * (gravity + damping * v), dv = vec3(0.0);
	for (int k = 0; k < 12; k++) {
		ivec2 n = c + kNeighbours[k].xy;
		int kind = kNeighbours[k].z;
		if (off_layer(rows, n))
			continue;
		vec3 d = x - texelFetch(x_tex, n, 0).xyz, w = v - texelFetch(v_tex, n, 0).xyz;
		float l = length(d);
		if (l < 1e-6)
			continue;
		vec3 nrm = d / l;
		f += (-ks[kind] * (l - rest[kind]) + kd[kind] * dot(w, nrm)) * nrm;
		dv += (kd[kind] * dot(nrm, w)) * nrm;
	}
	if (c == drag_texel) {
		vec3 d = x - drag_target;
		float len = length(d);
		if (len >= 1e-6) {
			vec3 dir = d / len;
			f += (-mouse.x * min(len, mouse.z / mouse.x) + mouse.y * dot(v, dir)) * dir;
			dv += (mouse.y * dot(dir, v)) * dir;
		}
	}
	frag = vec4(m * v + h * f - h * dv, 0.0);
}
