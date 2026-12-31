// Last modified: 31 December 2026
// shaders/debug/solve3.frag: the GPU checks of #98 (demos/gpu_checks): each
// texel's 3 x 3 symmetric block (its diagonal in a_diag, a01, a02, a12 in
// a_off) solved against b_tex by common/solve3.glsl (location 0, w 1 if it
// fell back) and by GLSL's inverse() (location 1, as GPU IMEX did)
#include "common/solve3.glsl"
uniform sampler2D a_diag, a_off, b_tex;
layout(location = 0) out vec4 solved;
layout(location = 1) out vec4 inverted;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 d = texelFetch(a_diag, c, 0).xyz, o = texelFetch(a_off, c, 0).xyz, b = texelFetch(b_tex, c, 0).xyz;
	mat3 A = mat3(d.x, o.x, o.y, o.x, d.y, o.z, o.y, o.z, d.z);
	vec3 fallback = vec3(1.0e30);
	vec3 x = solve_spd3(A, b, fallback);
	solved = vec4(x, x == fallback ? 1.0 : 0.0);
	inverted = vec4(inverse(A) * b, 0.0);
}
