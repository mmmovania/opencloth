// Last modified: 29 December 2026
// shaders/debug/ogc_implicit.frag: each particle's part of OGC's contacts in
// an implicit step (collision/ogc_implicit.glsl, #96; GPU Implicit Euler's,
// Corotated FEM's and Meshless Cloth's with SELF_CONTACTS), for
// OpenCloth_GpuChecks and web/test_gpu_blocks.html to check against
// opencloth::OgcContactEnergy::AddImplicit: (the contacts' push, the number
// of contacts), or compiled with PRODUCT (A's contact part times w_tex,
// before h^2, the number), or with LOCAL (GPU IMEX's, AddLocalImplicit: the
// push and the number, the others' part, D's diagonal, D's xy, xz, yz), or
// with FORCE (the explicit methods', AddExplicit: the capped force for a
// particle of mass 'mass', the number).
uniform sampler2D x_tex, v_tex, w_tex;
uniform float h;
#ifdef PRODUCT
#define OGC_PRODUCT w_tex
#endif
#ifdef LOCAL
#define OGC_LOCAL
#endif
#ifdef FORCE
#define OGC_FORCE
uniform float mass;
#endif
#include "collision/ogc_implicit.glsl"
layout(location = 0) out vec4 frag;
#ifdef LOCAL
layout(location = 1) out vec4 off_out;
layout(location = 2) out vec4 diagonal_out;
layout(location = 3) out vec4 cross_out;
#endif
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int p = c.y * textureSize(x_tex, 0).x + c.x;
#ifdef LOCAL
	vec3 f, off;
	mat3 D;
	int count = ogc_local(p, f, D, off);
	frag = vec4(f, float(count));
	off_out = vec4(off, 0.0);
	diagonal_out = vec4(D[0][0], D[1][1], D[2][2], 0.0);
	cross_out = vec4(D[1][0], D[2][0], D[2][1], 0.0);
#elif defined(FORCE)
	int count;
	vec3 f = ogc_force(p, mass, count);
	frag = vec4(f, float(count));
#else
	int count;
	vec3 sum = ogc_implicit(p, count);
	frag = vec4(sum, float(count));
#endif
}
