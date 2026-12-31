// Last modified: 31 December 2026
// shaders/esic/constraints.frag: GPU ESIC, each edge's C at the positions
// x_j (x_tex): (C of the edge right, C of the edge up, 0, 0); 0 past the
// grid (GridImplicitEuler::EsicConstraints)
uniform sampler2D x_tex;
#include "common/grid.glsl"
#include "esic/edges.glsl"
layout(location = 0) out vec4 c_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy), rows = layer_rows(c), n;
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	vec2 C = vec2(0.0);
	for (int a = 0; a < 2; a++)
		if (edge_end(rows, c, a, n)) {
			vec3 d = texelFetch(x_tex, n, 0).xyz - x;
			C[a] = dot(d, d) / L - L;
		}
	c_out = vec4(C, 0.0, 0.0);
}
