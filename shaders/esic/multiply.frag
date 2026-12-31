// Last modified: 31 December 2026
// shaders/esic/multiply.frag: GPU ESIC, the product's second half: each
// edge's dC . (g_b - g_a) from the particles' g = W dC^T w (g_tex), at the
// positions x_j (x_tex), plus the regularisation 'regularization' 4 (w_a +
// w_b) w_e (w_tex the edges' w, pin_tex: r pinned, g mass); (the edge
// right's, the edge up's, 0, 0), 0 past the grid (GridImplicitEuler::EsicMultiply)
uniform sampler2D x_tex, g_tex, w_tex, pin_tex;
uniform float regularization;
#include "common/grid.glsl"
#include "esic/edges.glsl"
layout(location = 0) out vec4 u_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy), rows = layer_rows(c), n;
	vec3 x = texelFetch(x_tex, c, 0).xyz, g = texelFetch(g_tex, c, 0).xyz;
	vec2 w = texelFetch(w_tex, c, 0).xy, u = vec2(0.0);
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	float wa = pin.r > 0.5 ? 0.0 : 1.0 / pin.g;
	for (int a = 0; a < 2; a++)
		if (edge_end(rows, c, a, n)) {
			vec2 pn = texelFetch(pin_tex, n, 0).rg;
			float wb = pn.r > 0.5 ? 0.0 : 1.0 / pn.g;
			u[a] = dot((2.0 / L) * (texelFetch(x_tex, n, 0).xyz - x), texelFetch(g_tex, n, 0).xyz - g) + regularization * 4.0 * (wa + wb) * w[a];
		}
	u_out = vec4(u, 0.0, 0.0);
}
