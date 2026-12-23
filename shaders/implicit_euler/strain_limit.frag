// Last modified: 23 December 2026
// shaders/implicit_euler/strain_limit.frag: GPU Implicit Euler, a pass of strain limiting
// 6. one pass of strain limiting; the velocity changes by the correction / h
uniform sampler2D x_tex, v_tex, pin_tex;
#include "common/grid.glsl"
uniform vec3 rest;
uniform float max_stretch, h;
layout(location = 0) out vec4 x_out;
layout(location = 1) out vec4 v_out;
const ivec3 kNeighbours[8] = ivec3[8](
	ivec3(1, 0, 0), ivec3(0, -1, 0), ivec3(-1, 0, 0), ivec3(0, 1, 0),
	ivec3(1, -1, 1), ivec3(-1, -1, 1), ivec3(-1, 1, 1), ivec3(1, 1, 1));
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	ivec2 rows = layer_rows(c);		// c's layer
	vec3 x = texelFetch(x_tex, c, 0).xyz, v = texelFetch(v_tex, c, 0).xyz;
	if (texelFetch(pin_tex, c, 0).r < 0.5) {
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
			v += correction / (stretched * h);
		}
	}
	x_out = vec4(x, 1.0);
	v_out = vec4(v, 0.0);
}
