// Last modified: 29 December 2026
// shaders/debug/ogc_implicit.frag: each particle's part of OGC's contacts in
// an implicit step (collision/ogc_implicit.glsl, #96; GPU Implicit Euler's,
// Corotated FEM's and Meshless Cloth's with SELF_CONTACTS), for
// OpenCloth_GpuChecks and web/test_gpu_blocks.html to check against
// opencloth::OgcContactEnergy::AddImplicit: (the contacts' push, the number
// of contacts), or compiled with PRODUCT (A's contact part times w_tex,
// before h^2, the number).
uniform sampler2D x_tex, v_tex, w_tex;
uniform float h;
#ifdef PRODUCT
#define OGC_PRODUCT w_tex
#endif
#include "collision/ogc_implicit.glsl"
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int count;
	vec3 sum = ogc_implicit(c.y * textureSize(x_tex, 0).x + c.x, count);
	frag = vec4(sum, float(count));
}
