// Last modified: 31 December 2026
// shaders/esic/gather.frag: GPU ESIC, g = W dC^T w at each particle from its
// four edges' unknowns w (w_tex: (the edge right's, the edge up's) at each
// edge's lower corner), at the positions x_j (x_tex); W = 1/m, 0 for a pinned
// particle (pin_tex: r pinned, g mass). 'apply' 0: g (the product's first
// half), 1: x_j - g (the projection's step, x_j+1). GridImplicitEuler::EsicGather
uniform sampler2D x_tex, w_tex, pin_tex;
uniform int apply;
#include "common/grid.glsl"
#include "esic/edges.glsl"
layout(location = 0) out vec4 out_value;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy), rows = layer_rows(c), n;
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	vec3 g = vec3(0.0);
	if (pin.r < 0.5) {
		vec2 w = texelFetch(w_tex, c, 0).xy;
		// its own edges (it is their a), then those of the texels left and below (their b)
		for (int a = 0; a < 2; a++)
			if (edge_end(rows, c, a, n)) g -= (2.0 / L) * (texelFetch(x_tex, n, 0).xyz - x) * w[a];
		ivec2 left = c - ivec2(1, 0), below = c - ivec2(0, 1);
		if (!off_layer(rows, left)) g += (2.0 / L) * (x - texelFetch(x_tex, left, 0).xyz) * texelFetch(w_tex, left, 0).x;
		if (!off_layer(rows, below)) g += (2.0 / L) * (x - texelFetch(x_tex, below, 0).xyz) * texelFetch(w_tex, below, 0).y;
		g /= pin.g;
	}
	out_value = apply != 0 ? vec4(x - g, 1.0) : vec4(g, 0.0);
}
