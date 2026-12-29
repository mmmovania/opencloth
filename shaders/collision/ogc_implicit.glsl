// Last modified: 29 December 2026
// shaders/collision/ogc_implicit.glsl: Offset Geometric Contact's contacts in
// an implicit (backward Euler) step of the velocities (#96; GPU Implicit
// Euler, Corotated FEM and Meshless Cloth: implicit_euler/b.frag and
// multiply.frag with SELF_CONTACTS), as opencloth::OgcContactEnergy::
// AddImplicit on the CPU. The step solves (M - h D - h^2 K) v' = M v + h f
// - h D v, linearised at the positions x (x_tex). Each contact OGC has at x
// within the thickness r (collision/ogc_contacts.glsl; x is also the side's
// start) adds, with the particle's weight w in it:
//   to f (b.frag)          f_c = -g'(d) w n
//   to A w' (multiply)     h^2 w M sum_l w_l w'_l,  M = g''(d) n n^T + c (I - n n^T)
// c = mu (-g'(d)) f1(|u|)/|u| the lagged friction's, on the sliding u =
// h (sum_l w_l v_l)_t that the velocities (v_tex) predict: the friction
// force -c h w (sum w v')_t is linear in v', all in A. The includer declares
// x_tex, v_tex and the uniform h, and for the product defines OGC_PRODUCT
// as the name of the vector's texture (w_tex) before including this.
// With OGC_LOCAL instead (GPU IMEX, imex/integrate.frag with SELF_CONTACTS:
// its filter is fixed, so the contacts take each particle's own block, the
// coupling with the pair's other particles explicit), ogc_local gives the
// push, the particle's diagonal block D = sum w^2 M and the others' part
// sum w M sum_{l != p} w_l v_l at the velocities v_tex; the particle then
// solves (m I + h^2 D) v' = m v + h f_c - h^2 off.
// With OGC_FORCE instead (the explicit methods: explicit_euler/step.frag and
// stage.frag, mass_spring/verlet.frag with SELF_CONTACTS), ogc_force gives
// the contacts' force at x for an explicit step of h, capped for the
// particle's mass m as opencloth::OgcContactEnergy::AddExplicit: w lambda n
// with lambda = min(-g'(d), ogc_cap m / (h^2 w^2) (r - d)), and the lagged
// friction -w F u/|u|, F = min(mu lambda f1(|u|), ogc_cap m |rel_t| / (h w^2))
// (ogc_cap = opencloth::kOgcExplicitCap); the push damped, max(lambda -
// c v_n, 0), c = ogc_damping 2 sqrt(ogc_cap) m / (h w^2) (ogc_damping =
// opencloth::kOgcExplicitDamping, of the capped spring's critical
// damping). The includer may define
// OGC_VELOCITY(k) for particle k's velocity (Verlet's, from the positions
// before); else v_tex's.
#define start_tex x_tex
#include "collision/ogc_contacts.glsl"
#ifdef OGC_FORCE
#ifndef OGC_VELOCITY
#define OGC_VELOCITY(k) particle(v_tex, k)
#endif
uniform float ogc_cap, ogc_damping;
float ogc_mass;
#endif
vec3 ogc_sum, ogc_off;
mat3 ogc_D;
int ogc_count, ogc_p;
void use(ivec4 i, vec4 w, vec3 n, float distance, float share) {
	ogc_side(i, w, n, distance);
	float g1, g2;
	ogc_derivatives(distance, ogc_k, thickness, g1, g2);
#ifdef OGC_FORCE
	float s2 = share * share, cap = ogc_cap * ogc_mass / (h * h * s2);
	float lambda = min(-g1, cap * (thickness - distance));		// a force the step can take
	vec3 rel = w.x * OGC_VELOCITY(i.x) + w.y * OGC_VELOCITY(i.y) + w.z * OGC_VELOCITY(i.z) + w.w * OGC_VELOCITY(i.w);
	float vn = dot(rel, n), damping = ogc_damping * 2.0 * sqrt(ogc_cap) * ogc_mass / (h * s2);
	vec3 f = (share * max(lambda - damping * vn, 0.0)) * n;		// damped, never pulling
	if (ogc_friction > 0.0 && lambda > 0.0) {		// the lagged friction, at most what stops p's part of the sliding
		vec3 t = rel - vn * n;
		float tl = length(t), ul = h * tl, eps = ogc_eps;
		float f1 = ul >= eps ? 1.0 : (2.0 - ul / eps) * ul / eps;
		float force = min(ogc_friction * lambda * f1, cap * h * tl);
		if (tl > 0.0) f -= (share * force / tl) * t;
	}
	ogc_sum += f;
#elif defined(OGC_PRODUCT) || defined(OGC_LOCAL)
	mat3 nn = outerProduct(n, n), m = g2 * nn;
	if (ogc_friction > 0.0 && g1 < 0.0) {		// the lagged friction, on the sliding the velocities predict
		vec3 rel = w.x * particle(v_tex, i.x) + w.y * particle(v_tex, i.y) + w.z * particle(v_tex, i.z) + w.w * particle(v_tex, i.w);
		vec3 u = h * (rel - dot(rel, n) * n);
		float ul = length(u), eps = ogc_eps;
		float f1_over = ul >= eps ? 1.0 / ul : 2.0 / eps - ul / (eps * eps);
		m += (ogc_friction * (-g1) * f1_over) * (mat3(1.0) - nn);
	}
#ifdef OGC_LOCAL
	ogc_sum += (-g1 * share) * n;
	ogc_D += (share * share) * m;
	vec3 z = vec3(0.0);
	for (int k = 0; k < 4; k++)
		if (i[k] != ogc_p) z += w[k] * particle(v_tex, i[k]);
	ogc_off += share * (m * z);
#else
	vec3 z = w.x * particle(OGC_PRODUCT, i.x) + w.y * particle(OGC_PRODUCT, i.y) + w.z * particle(OGC_PRODUCT, i.z) + w.w * particle(OGC_PRODUCT, i.w);
	ogc_sum += share * (m * z);
#endif
#else
	ogc_sum += (-g1 * share) * n;
#endif
	ogc_count++;
}
// particle p's part: its contacts' push (b.frag), or with OGC_PRODUCT A's
// contact part times the vector, before h^2 (multiply.frag); their number in count
vec3 ogc_implicit(int p, out int count) {
	ogc_sum = vec3(0.0);
	ogc_count = 0;
	gathered_contacts(p);
	count = ogc_count;
	return ogc_sum;
}
// particle p's push f, diagonal block D and the others' part off (OGC_LOCAL); how many
int ogc_local(int p, out vec3 f, out mat3 D, out vec3 off) {
	ogc_sum = ogc_off = vec3(0.0);
	ogc_D = mat3(0.0);
	ogc_count = 0;
	ogc_p = p;
	gathered_contacts(p);
	f = ogc_sum;
	D = ogc_D;
	off = ogc_off;
	return ogc_count;
}
#ifdef OGC_FORCE
// particle p's contact force for an explicit step (OGC_FORCE), its mass m; how many in count
vec3 ogc_force(int p, float m, out int count) {
	ogc_sum = vec3(0.0);
	ogc_count = 0;
	ogc_mass = m;
	gathered_contacts(p);
	count = ogc_count;
	return ogc_sum;
}
#endif
