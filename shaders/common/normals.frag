// Last modified: 23 December 2026
// shaders/common/normals.frag: the GPU cloth's normals for drawing (every GPU method)
// 3. normals from the neighbours (one-sided at the border)
uniform sampler2D x_tex;
#include "common/grid.glsl"
layout(location = 0) out vec4 frag;
vec3 X(ivec2 rows, ivec2 n) { return texelFetch(x_tex, on_layer(rows, n), 0).xyz; }
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy), rows = layer_rows(c);
	vec3 du = X(rows, c + ivec2(1, 0)) - X(rows, c - ivec2(1, 0));
	vec3 dv = X(rows, c + ivec2(0, 1)) - X(rows, c - ivec2(0, 1));
	frag = vec4(normalize(cross(dv, du)), 0.0);
}
