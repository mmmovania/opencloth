// Last modified: 24 December 2026
// shaders/fem/rotation.frag: GPU Corotated FEM (#52), once a step: the
// rotation R of each of the quad's two triangles (the quad at this texel,
// its first corner; MakeGrid's alternating diagonals, common/triangles.glsl),
// the nearest rotation of F = Ds Dm^-1 (common/rotation.glsl), from the
// positions at the step's start, as opencloth::GridImplicitEuler with 'fem'.
// Four outputs: triangle 0's columns, triangle 1's (0 where there is none).
#include "common/grid.glsl"
#include "common/triangles.glsl"
#include "common/rotation.glsl"
uniform sampler2D x_tex, tri0_tex, tri1_tex;		// the positions; each quad's triangles' Dm^-1
layout(location = 0) out vec4 r00;		// triangle 0, column 0
layout(location = 1) out vec4 r01;		// triangle 0, column 1
layout(location = 2) out vec4 r10;		// triangle 1, column 0
layout(location = 3) out vec4 r11;		// triangle 1, column 1
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy), rows = layer_rows(c);
	vec3 r[4];		// triangle t's columns at 2 t, 2 t + 1 (GLSL ES 3.0 has no arrays of arrays)
	for (int t = 0; t < 2; t++) {
		r[2 * t] = r[2 * t + 1] = vec3(0.0);
		ivec2 q[3], first;
		group_triangle(c, rows, ivec2(c.x % 2, (c.y - rows.x) % 2), t, q, first);		// the quad at c, its triangle t
		if (q[0].x < 0)
			continue;
		vec4 dm = t == 0 ? texelFetch(tri0_tex, c, 0) : texelFetch(tri1_tex, c, 0);
		vec3 x0 = texelFetch(x_tex, q[0], 0).xyz, d1 = texelFetch(x_tex, q[1], 0).xyz - x0, d2 = texelFetch(x_tex, q[2], 0).xyz - x0;
		vec3 f[2], rr[2];
		f[0] = d1 * dm.x + d2 * dm.z;		// F = Ds Dm^-1
		f[1] = d1 * dm.y + d2 * dm.w;
		polar_rotation(f, rr);
		r[2 * t] = rr[0];
		r[2 * t + 1] = rr[1];
	}
	r00 = vec4(r[0], 0.0);
	r01 = vec4(r[1], 0.0);
	r10 = vec4(r[2], 0.0);
	r11 = vec4(r[3], 0.0);
}
