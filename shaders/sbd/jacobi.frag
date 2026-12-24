// Last modified: 24 December 2026
// shaders/sbd/jacobi.frag: GPU SBD, one iteration with every constraint at
// once (Jacobi): each of the particle's triangles (up to 6, in the 4 quads
// around it) and bending triples (up to 6) computed from the positions of the
// iteration's start, the particle moved by 'relaxation' times the mean of
// its corrections (as Macklin et al. 2014 average them), as opencloth::GridSbd
// with jacobi. Then the mouse and the obstacles (strain.glsl).
#include "common/grid.glsl"
#include "common/drag.glsl"
#include "common/triangles.glsl"
#include "sbd/strain.glsl"
uniform sampler2D tri0_tex, tri1_tex, rest_tex;
uniform float relaxation;
layout(location = 0) out vec4 x_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 here = texelFetch(x_tex, c, 0);
	vec3 x = here.xyz;
	float w = here.w, wc = inverse_mass(c);
	ivec2 rows = layer_rows(c);
	vec3 sum = vec3(0.0);
	float count = 0.0;
	for (int g = 0; g < 8; g++) {		// the triangles holding c: one in each group
		ivec2 q[3], first;
		int t = g % 2;
		if (!group_triangle(c, rows, ivec2((g / 2) % 2, g / 4), t, q, first))
			continue;
		vec3 p[3], p0[3];
		float m[3];
		for (int k = 0; k < 3; k++) { p[k] = p0[k] = texelFetch(x_tex, q[k], 0).xyz; m[k] = inverse_mass(q[k]); }
		project_triangle(p, m, t == 0 ? texelFetch(tri0_tex, first, 0) : texelFetch(tri1_tex, first, 0));
		sum += q[0] == c ? p[0] - p0[0] : q[1] == c ? p[1] - p0[1] : p[2] - p0[2];
		count += 1.0;
	}
	for (int g = 0; g < 6; g++) {		// the triples holding c
		ivec2 q[3];
		int axis = g < 3 ? 1 : 0;
		if (!group_triple(c, rows, axis, g % 3, q))
			continue;
		vec3 p[3], d[3];
		float m[3];
		for (int k = 0; k < 3; k++) { p[k] = texelFetch(x_tex, q[k], 0).xyz; m[k] = inverse_mass(q[k]); }
		bend(p, m, texelFetch(rest_tex, q[0], 0)[axis], d);
		sum += q[0] == c ? d[0] : q[1] == c ? d[1] : d[2];
		count += 1.0;
	}
	if (count > 0.0 && wc > 0.0)
		x += (relaxation / count) * sum;
	finish(c, wc, x, w);
	x_out = vec4(x, w);
}
