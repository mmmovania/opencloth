// Last modified: 24 December 2026
// shaders/sbd/triangles.frag: GPU SBD, one group of triangles that share no
// particle (Gauss-Seidel): the triangles 't' (0 or 1) of the quads whose
// first corner has the column and row parities 'parity'. Each particle is a
// corner of at most one of them, so it moves as that triangle's constraints
// move it (strain.glsl's project_triangle), as opencloth::GridSbd's sweep
// moves it: 8 passes an iteration, then the bending's 6.
#include "common/grid.glsl"
#include "common/drag.glsl"
#include "common/triangles.glsl"
#include "sbd/strain.glsl"
uniform sampler2D tri_tex;		// Q^-1 of each quad's triangle t, at its first corner
uniform ivec2 parity;
uniform int t;
layout(location = 0) out vec4 x_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 here = texelFetch(x_tex, c, 0);
	ivec2 q[3], first;
	if (group_triangle(c, layer_rows(c), parity, t, q, first) && inverse_mass(c) > 0.0) {
		vec3 x[3];
		float w[3];
		for (int m = 0; m < 3; m++) { x[m] = texelFetch(x_tex, q[m], 0).xyz; w[m] = inverse_mass(q[m]); }
		project_triangle(x, w, texelFetch(tri_tex, first, 0));
		here.xyz = q[0] == c ? x[0] : q[1] == c ? x[1] : x[2];
	}
	x_out = here;
}
