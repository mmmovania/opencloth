// Last modified: 29 December 2026
// shaders/collision/ogc_energy.glsl: Offset Geometric Contact's contact
// energy (#96; Chen et al., SIGGRAPH 2025, Eqs. 18 to 20, Algorithm 4) for a
// solver that takes a particle's force and Hessian block (vbd/solve.frag with
// SELF_CONTACTS), as opencloth::OgcContactEnergy on the CPU. The pairs are
// the lists the search filled (collision/self_gather.frag, with the
// proximity tests, within a reach where the particles may go); each is a
// contact if OGC has it where the particles are now (x_tex) within the
// thickness r. For a contact at distance d, with the particle's weight w in
// it and its normal n:
//   g'(d)  = -k (r - d)        g''(d) = k             for d >= tau = r/2
//   g'(d)  = -k' / d           g''(d) = k' / d^2      below, k' = tau k (r - tau)
//   f -= g'(d) w n,  H += g''(d) w^2 n n^T
// and the friction, lagged as IPC's: lambda = -g'(d) on the pair's sliding u
// since the step's start (start_tex), smoothed below eps:
//   f -= mu lambda f1(|u|)/|u| w u,  H += mu lambda f1(|u|)/|u| w^2 (I - n n^T)
// The includer declares x_tex (the positions now) and start_tex (x_t) and
// the uniforms grid, lists (self_contacts.glsl's), thickness, reach (r),
// ogc_k, ogc_friction, ogc_eps.
#define CONTACT_ENERGY
#ifndef OGC
#define OGC
#endif
#define gather_tex x_tex
#define now_tex x_tex
#define from_tex start_tex
uniform float ogc_k, ogc_friction, ogc_eps;
vec3 ogc_f;
mat3 ogc_H;
int ogc_count;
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
#include "collision/self_contacts.glsl"
void use(ivec4 i, vec4 w, vec3 n, float distance, float share) {
	// a pair that has crossed since the start: the normal to the side it
	// started on, the distance negative, the barrier's strongest push back
	float s0 = dot(n, w.x * particle(start_tex, i.x) + w.y * particle(start_tex, i.y) + w.z * particle(start_tex, i.z) + w.w * particle(start_tex, i.w));
	if (s0 < 0.0) { n = -n; distance = -distance; }
	float g1, g2;
	ogc_derivatives(distance, ogc_k, thickness, g1, g2);
	mat3 nn = outerProduct(n, n);
	ogc_f -= (g1 * share) * n;
	ogc_H += (g2 * share * share) * nn;
	if (ogc_friction > 0.0 && g1 < 0.0) {		// the friction, on the pair's sliding since the start
		vec3 rel = w.x * (particle(x_tex, i.x) - particle(start_tex, i.x)) + w.y * (particle(x_tex, i.y) - particle(start_tex, i.y)) +
		           w.z * (particle(x_tex, i.z) - particle(start_tex, i.z)) + w.w * (particle(x_tex, i.w) - particle(start_tex, i.w));
		vec3 u = rel - dot(rel, n) * n;
		float ul = length(u), eps = ogc_eps;
		float f1_over = ul >= eps ? 1.0 / ul : 2.0 / eps - ul / (eps * eps);
		float kf = ogc_friction * (-g1) * f1_over;
		ogc_f -= (kf * share) * u;
		ogc_H += (kf * share * share) * (mat3(1.0) - nn);
	}
	ogc_count++;
}
// particle p's contacts' forces and Hessian blocks; how many
int ogc_energy(int p, out vec3 f, out mat3 H) {
	ogc_f = vec3(0.0);
	ogc_H = mat3(0.0);
	ogc_count = 0;
	gathered_contacts(p);
	f = ogc_f;
	H = ogc_H;
	return ogc_count;
}
