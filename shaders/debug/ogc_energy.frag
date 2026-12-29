// Last modified: 29 December 2026
// shaders/debug/ogc_energy.frag: each particle's OGC contact energy force and
// Hessian block (collision/ogc_energy.glsl, #96), for OpenCloth_GpuChecks and
// web/test_gpu_blocks.html to check against opencloth::OgcContactEnergy:
// (f, the number of contacts), (H's diagonal), (H's xy, xz, yz).
uniform sampler2D x_tex, start_tex;
#include "collision/ogc_energy.glsl"
layout(location = 0) out vec4 force_out;
layout(location = 1) out vec4 diagonal_out;
layout(location = 2) out vec4 off_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 f;
	mat3 H;
	int count = ogc_energy(c.y * textureSize(x_tex, 0).x + c.x, f, H);
	force_out = vec4(f, float(count));
	diagonal_out = vec4(H[0][0], H[1][1], H[2][2], 0.0);
	off_out = vec4(H[1][0], H[2][0], H[2][1], 0.0);
}
