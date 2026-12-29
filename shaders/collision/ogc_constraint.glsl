// Last modified: 29 December 2026
// shaders/collision/ogc_constraint.glsl: Offset Geometric Contact's contacts
// as hard constraints in a position-based solver's iterations (#96; GPU XPBD,
// xpbd/spring.glsl with SELF_CONTACTS), as opencloth::OgcContactEnergy::
// Correct on the CPU. Each contact OGC has where the particles are now
// (collision/ogc_contacts.glsl) within the thickness r is the constraint
// C = d - r >= 0 of zero compliance (alpha = 0: PBD's hard constraint, so no
// multiplier is kept): it asks for dlambda = -C / S, S = sum_k w_k^2 m_k^-1, and gives the
// particle its share m^-1 w dlambda n, which puts the pair at r. With
// friction the pair's sliding u since the substep's start is taken back up to
// mu dlambda (position-based friction, Macklin et al. 2014):
//   - m^-1 w min(|u| / S, mu dlambda) u / |u|
// The particle takes the mean of its contacts' (Jacobi: a fragment moves only
// itself). ogc_bounded then keeps it within its OGC displacement bound from
// the substep's start (bound_tex, collision/self_bound.frag; at most
// max_move), so that no pair crosses between the iterations' checks. The
// includer declares x_tex, start_tex and pin_tex (r 1 pinned, g the mass).
#include "collision/ogc_contacts.glsl"
uniform sampler2D bound_tex;
uniform float max_move;
uniform int bounded;
float ogc_inverse_mass(int k) {
	int w = textureSize(pin_tex, 0).x;
	vec2 pm = texelFetch(pin_tex, ivec2(k % w, k / w), 0).rg;
	return pm.r > 0.5 || pm.g <= 0.0 ? 0.0 : 1.0 / pm.g;
}
vec3 ogc_sum;
float ogc_own;		// the particle's inverse mass
int ogc_count;
void use(ivec4 i, vec4 w, vec3 n, float distance, float share) {
	ogc_side(i, w, n, distance);
	float violation = distance - thickness;		// C
	if (violation >= 0.0) return;
	float s = w.x * w.x * ogc_inverse_mass(i.x) + w.y * w.y * ogc_inverse_mass(i.y) + w.z * w.z * ogc_inverse_mass(i.z) + w.w * w.w * ogc_inverse_mass(i.w);
	if (s <= 1e-12) return;
	float dlambda = -violation / s;
	vec3 d = (ogc_own * share * dlambda) * n;
	if (ogc_friction > 0.0) {		// the pair's sliding since the start, taken back up to mu dlambda
		vec3 u = ogc_sliding(i, w, n);
		float ul = length(u);
		if (ul > 1e-12) d -= (ogc_own * share * min(ul / s, ogc_friction * dlambda) / ul) * u;
	}
	ogc_sum += d;
	ogc_count++;
}
// particle p's correction at x_tex (its inverse mass 'own'): the mean of its
// contacts'; their number in count
vec3 ogc_correction(int p, float own, out int count) {
	ogc_sum = vec3(0.0);
	ogc_own = own;
	ogc_count = 0;
	if (own > 0.0) gathered_contacts(p);
	count = ogc_count;
	return ogc_count > 0 ? ogc_sum / float(ogc_count) : vec3(0.0);
}
// x kept within texel c's bound from the substep's start
vec3 ogc_bounded(ivec2 c, vec3 x) {
	vec3 from = texelFetch(start_tex, c, 0).xyz, d = x - from;
	float l = length(d), most = bounded != 0 ? min(max_move, texelFetch(bound_tex, c, 0).r) : max_move;
	return l > most ? from + (most / l) * d : x;
}
