// Last modified: 29 December 2026
// shaders/debug/ogc_projection.frag: each particle's row of OGC's contacts as
// projective terms (collision/ogc_projection.glsl, #96; GPU PD's with
// SELF_CONTACTS), for OpenCloth_GpuChecks and web/test_gpu_blocks.html to
// check against opencloth::OgcContactEnergy::AddProjection: (b, the number of
// contacts), (off), (A's diagonal), (A's xy, xz, yz).
uniform sampler2D x_tex, start_tex, y_tex, pin_tex;
#include "collision/ogc_projection.glsl"
layout(location = 0) out vec4 b_out;
layout(location = 1) out vec4 off_out;
layout(location = 2) out vec4 diagonal_out;
layout(location = 3) out vec4 cross_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	mat3 a;
	vec3 b, off;
	int count = ogc_projection(c.y * textureSize(x_tex, 0).x + c.x, a, b, off);
	b_out = vec4(b, float(count));
	off_out = vec4(off, 0.0);
	diagonal_out = vec4(a[0][0], a[1][1], a[2][2], 0.0);
	cross_out = vec4(a[1][0], a[2][0], a[2][1], 0.0);
}
