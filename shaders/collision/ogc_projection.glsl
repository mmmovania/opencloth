// Last modified: 29 December 2026
// shaders/collision/ogc_projection.glsl: Offset Geometric Contact's contacts
// as projective terms in projective dynamics' global step (#96; GPU PD,
// pd/iterate.frag with SELF_CONTACTS), as opencloth::OgcContactEnergy::
// AddProjection on the CPU. Each contact OGC has where the particles are now
// (x_tex, the iterate; collision/ogc_contacts.glsl) within the thickness r is
// the energy 1/2 (z - p)^T M (z - p) on the pair's z = sum_k w_k x_k, with
//   p = r n + (z_start)_t      its normal part at r, its tangential part
//                              where the pair started the substep (start_tex)
//   M = k n n^T + k_f (I - n n^T),  k_f = mu lambda f1(|u|)/|u|, lambda = k (r - d)
// (the lagged friction's stiffness, as collision/ogc_energy.glsl's). The
// particle's row of the global step for x - y (its weight w in the contact):
//   A += w^2 M,  b += w M (p - sum_l w_l y_l),
//   off += sum over the other free particles l of w w_l M (x_l - y_l)
// which pd/iterate.frag adds to its springs' and triangles' before its
// Jacobi sweep. The includer declares x_tex, start_tex, y_tex and pin_tex
// (r 1 pinned), and the uniforms of ogc_contacts.glsl and ogc_k, ogc_eps.
#include "collision/ogc_contacts.glsl"
#include "collision/ogc_bounds.glsl"
uniform float ogc_k, ogc_eps;
mat3 ogc_A;
vec3 ogc_b, ogc_off;
int ogc_count, ogc_p;
bool ogc_free(int k) { int w = textureSize(pin_tex, 0).x; return texelFetch(pin_tex, ivec2(k % w, k / w), 0).r < 0.5; }
void use(ivec4 i, vec4 w, vec3 n, float distance, float share) {
	ogc_side(i, w, n, distance);
	mat3 nn = outerProduct(n, n), m = ogc_k * nn;
	vec3 from = w.x * particle(start_tex, i.x) + w.y * particle(start_tex, i.y) + w.z * particle(start_tex, i.z) + w.w * particle(start_tex, i.w);
	vec3 target = thickness * n + (from - dot(from, n) * n);
	if (ogc_friction > 0.0) {		// the lagged friction's stiffness, on the pair's sliding since the start
		float lambda = ogc_k * (thickness - distance);
		vec3 u = ogc_sliding(i, w, n);
		float ul = length(u), eps = ogc_eps;
		float f1_over = ul >= eps ? 1.0 / ul : 2.0 / eps - ul / (eps * eps);
		m += (ogc_friction * lambda * f1_over) * (mat3(1.0) - nn);
	}
	vec3 zy = w.x * particle(y_tex, i.x) + w.y * particle(y_tex, i.y) + w.z * particle(y_tex, i.z) + w.w * particle(y_tex, i.w);
	ogc_A += (share * share) * m;
	ogc_b += share * (m * (target - zy));
	for (int k = 0; k < 4; k++)
		if (i[k] != ogc_p && ogc_free(i[k])) ogc_off += (share * w[k]) * (m * (particle(x_tex, i[k]) - particle(y_tex, i[k])));
	ogc_count++;
}
// particle p's row of its contacts' terms; how many
int ogc_projection(int p, out mat3 a, out vec3 b, out vec3 off) {
	ogc_A = mat3(0.0);
	ogc_b = ogc_off = vec3(0.0);
	ogc_count = 0;
	ogc_p = p;
	gathered_contacts(p);
	a = ogc_A;
	b = ogc_b;
	off = ogc_off;
	return ogc_count;
}
