// Last modified: 24 December 2026
// shaders/imex/multiply.frag: GPU IMEX, the product u = A w with the filter
// A = M + h^2 L (L the springs' ks-weighted Laplacian), never stored:
// m w + h^2 sum over the 12 springs of ks (w - w_j); 0 for a pinned
// particle (whose w stays 0, so its springs hold its neighbours in full, as
// opencloth::Imex's filter has them)
uniform sampler2D w_tex, pin_tex;
uniform vec3 ks;
uniform float h;
#include "common/grid.glsl"
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	if (pin.r > 0.5) { frag = vec4(0.0); return; }
	ivec2 rows = layer_rows(c);
	vec3 w = texelFetch(w_tex, c, 0).xyz, sum = pin.g * w;
	float h2 = h * h;
	for (int k = 0; k < 12; k++) {
		ivec2 n = c + kNeighbours[k].xy;
		if (off_layer(rows, n))
			continue;
		sum += (h2 * ks[kNeighbours[k].z]) * (w - texelFetch(w_tex, n, 0).xyz);
	}
	frag = vec4(sum, 0.0);
}
