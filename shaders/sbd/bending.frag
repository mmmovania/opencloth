// Last modified: 24 December 2026
// shaders/sbd/bending.frag: GPU SBD, one group of bending triples that share
// no particle (Gauss-Seidel): the triples along 'axis' (0 a row, 1 a column)
// starting at a coordinate of remainder 'phase' mod 3. Each particle is in at
// most one, so it moves by that triple's bending (strain.glsl's bend): 6
// passes an iteration after the triangles, the last ('last') then adding the
// mouse and the obstacles.
#include "common/grid.glsl"
#include "common/drag.glsl"
#include "common/triangles.glsl"
#include "sbd/strain.glsl"
uniform sampler2D rest_tex;		// a triple's rest distance at its start: x along a row, y along a column
uniform int axis, phase;
uniform bool last;
layout(location = 0) out vec4 x_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 here = texelFetch(x_tex, c, 0);
	vec3 x = here.xyz;
	float w = here.w, wc = inverse_mass(c);
	ivec2 q[3];
	if (k_bend > 0.0 && wc > 0.0 && group_triple(c, layer_rows(c), axis, phase, q)) {
		vec3 p[3], d[3];
		float m[3];
		for (int k = 0; k < 3; k++) { p[k] = texelFetch(x_tex, q[k], 0).xyz; m[k] = inverse_mass(q[k]); }
		bend(p, m, texelFetch(rest_tex, q[0], 0)[axis], d);
		x += q[0] == c ? d[0] : q[1] == c ? d[1] : d[2];
	}
	if (last)
		finish(c, wc, x, w);
	x_out = vec4(x, w);
}
