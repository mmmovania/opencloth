// Last modified: 29 December 2026
// shaders/debug/ogc_constraint.frag: each particle's correction by OGC's
// contacts as constraints (collision/ogc_constraint.glsl, #96; GPU XPBD's
// with SELF_CONTACTS), for OpenCloth_GpuChecks and web/test_gpu_blocks.html
// to check against opencloth::OgcContactEnergy::Correct: (dx, the number of
// contacts).
uniform sampler2D x_tex, start_tex, pin_tex;
#include "collision/ogc_constraint.glsl"
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec2 pm = texelFetch(pin_tex, c, 0).rg;
	int count;
	vec3 dx = ogc_correction(c.y * textureSize(x_tex, 0).x + c.x, pm.r > 0.5 || pm.g <= 0.0 ? 0.0 : 1.0 / pm.g, count);
	frag = vec4(dx, float(count));
}
