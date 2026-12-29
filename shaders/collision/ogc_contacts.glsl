// Last modified: 29 December 2026
// shaders/collision/ogc_contacts.glsl: what the solvers that take Offset
// Geometric Contact's contacts inside them share (#96): VBD and AVBD as an
// energy (collision/ogc_energy.glsl), XPBD as constraints (collision/
// ogc_constraint.glsl), PD as projective terms (collision/
// ogc_projection.glsl), the implicit methods as terms of their step
// (collision/ogc_implicit.glsl). The pairs are the lists the search filled
// (collision/self_gather.frag, with the proximity tests, within a reach where
// the particles may go); each is a contact if OGC has it where the particles
// are now (x_tex) within the thickness r (CONTACT_ENERGY: self_contacts.glsl
// with the includer's textures, the search left out). The includer declares
// x_tex (the positions now) and start_tex (x_t) and the uniforms grid,
// lists, thickness, reach (r) and ogc_friction, then defines use().
#define CONTACT_ENERGY
#ifndef OGC
#define OGC
#endif
#define gather_tex x_tex
#define now_tex x_tex
#define from_tex start_tex
uniform float ogc_friction;
uniform float ogc_k, ogc_eps;		// OGC's energy's stiffness, the friction's eps (the solvers that take them)
#include "collision/self_contacts.glsl"
// g' and g'' at d (at least r / 1000, a touching pair's)
void ogc_derivatives(float d, float k, float r, out float g1, out float g2) {
	float tau = 0.5 * r;
	d = max(d, 0.001 * r);
	if (d >= tau) {
		g1 = -k * (r - d);
		g2 = k;
	} else {
		float kp = tau * k * (r - tau);
		g1 = -kp / d;
		g2 = kp / (d * d);
	}
}
// a pair that has crossed since the start: the normal to the side it
// started on, the distance negative (the strongest push back)
void ogc_side(ivec4 i, vec4 w, inout vec3 n, inout float distance) {
	float s0 = dot(n, w.x * particle(start_tex, i.x) + w.y * particle(start_tex, i.y) + w.z * particle(start_tex, i.z) + w.w * particle(start_tex, i.w));
	if (s0 < 0.0) { n = -n; distance = -distance; }
}
// the pair's sliding since the start (its particles' moves, weighted), its normal part left out
vec3 ogc_sliding(ivec4 i, vec4 w, vec3 n) {
	vec3 rel = w.x * (particle(x_tex, i.x) - particle(start_tex, i.x)) + w.y * (particle(x_tex, i.y) - particle(start_tex, i.y)) +
	           w.z * (particle(x_tex, i.z) - particle(start_tex, i.z)) + w.w * (particle(x_tex, i.w) - particle(start_tex, i.w));
	return rel - dot(rel, n) * n;
}
