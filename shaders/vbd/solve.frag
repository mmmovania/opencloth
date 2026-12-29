// Last modified: 29 December 2026
// shaders/vbd/solve.frag: GPU VBD (Chen et al. 2024), one colour's pass: the
// particles of colour 'colour' ((i + 2 j) mod 5, j within its grid: no spring
// or triangle has two of a colour) each move by one Newton step on their own
// 3 x 3 block, as opencloth::GridVbd::Update (VbdSolver::UpdateVertex):
//   f = -m/h^2 (x - y) - the springs' and triangles' gradients and damping,
//       the mouse, the contact (a penalty with smoothed friction)
//   H =  m/h^2 I + their Hessian blocks and damping blocks
//   x += H^-1 f  (skipped when det H is about 0)
// The others keep their positions. The last pass of a step ('last') then
// pushes every particle out of the obstacles.
// Compiled with AVBD defined, GPU AVBD's pass (Giles, Diaz and Yuksel 2025):
// the springs' stiffness is their ramped k from vbd/avbd.glsl's state, the
// structural and shear ones with 'hard' constraints l <= rest (energy
// k/2 C^2 + lambda C, pulling only, eq. 17's diagonal Hessian), and the
// contact a hard inequality with the friction cone (VbdSolver::UpdateVertex's
// terms); it has no obstacles (16 textures, WebGL 2's least; the push out is
// a pass of this shader without AVBD, of no colour).
// With SELF_CONTACTS (#96), the cloth's contacts with itself as Offset
// Geometric Contact's energy in each particle's step (collision/
// ogc_energy.glsl): the pairs of the search's lists, each a contact if OGC
// has it at x within the thickness. The triangles' areas come from their
// Dm^-1 (area = 1 / (2 |det Dm^-1|)), a texture fewer for the lists.
#include "common/grid.glsl"
#include "common/drag.glsl"
#include "common/triangles.glsl"
#include "vbd/stvk.glsl"
uniform sampler2D x_tex, start_tex, y_tex, pin_tex;		// the iterate, x_t, y, the pins and masses
uniform sampler2D contact0_tex, contact1_tex, contact2_tex;	// vbd/contacts.frag's
uniform sampler2D tri0_tex, tri1_tex;			// each quad's triangles' Dm^-1, at its first corner
uniform vec3 rest;				// the springs' rest lengths: structural, shear, bending
uniform vec3 spring_ks;			// their stiffness (N/m; 0: none)
uniform vec3 spring_beta;		// their Rayleigh damping (s)
uniform bool triangles;			// the StVK membrane
uniform float triangle_beta;	// its damping (s)
uniform float h, contact_k, friction_eps;
uniform vec2 mouse;				// the mouse spring's ks and max_force
uniform int colour;
#ifdef AVBD
#include "vbd/avbd.glsl"
uniform bool hard;		// the structural and shear springs hard
uniform sampler2D spring0_tex, spring1_tex, spring2_tex, spring3_tex, state0_tex, state1_tex;	// the state
#else
uniform bool last;
#include "collision/obstacles.glsl"
#endif
#ifdef SELF_CONTACTS
#include "collision/ogc_energy.glsl"
#endif
layout(location = 0) out vec4 frag;
// the spring term's clamped Hessian (DistanceHessian): k (n n^T + max(0, 1 - rest/l)(I - n n^T))
mat3 distance_hessian(vec3 u, float r, float k) {
	float l = length(u);
	if (l < 1e-6)
		return mat3(0.0);
	vec3 n = u / l;
	mat3 nn = outerProduct(n, n);
	return k * (nn + max(1.0 - r / l, 0.0) * (mat3(1.0) - nn));
}
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 here = texelFetch(x_tex, c, 0);
	vec3 x = here.xyz;
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	ivec2 rows = layer_rows(c);
	if (pin.r < 0.5 && (c.x + 2 * (c.y - rows.x)) % 5 == colour) {
		vec3 dx = x - texelFetch(start_tex, c, 0).xyz;
		float inertia = pin.g / (h * h);
		vec3 f = -inertia * (x - texelFetch(y_tex, c, 0).xyz);
		mat3 H = mat3(inertia);
		for (int k = 0; k < 12; k++) {		// the springs
			ivec2 n2 = c + kNeighbours[k].xy;
			int kind = kNeighbours[k].z;
			float ks = spring_ks[kind];
			if (!(ks > 0.0) || off_layer(rows, n2))
				continue;
			vec3 xo = texelFetch(x_tex, n2, 0).xyz, u = x - xo;
			float l = length(u);
			if (!(l > 1e-12))
				continue;
			vec3 n = u / l;
			float k_spring = ks;
#ifdef AVBD
			{		// the spring's state, in its owner's slot
				ivec2 owner = kOwnedBy[k] == 1 ? c : n2;
				int s = kSlotOf[k];
				if (hard && kind < 2) {		// C = l - rest - alpha C_start, pulling only, no damping
					if (!(l > 1e-9))
						continue;
					float kh = texelFetch(spring1_tex, owner, 0)[s];
					float lam = kh * (l - rest[kind] - avbd.x * texelFetch(spring3_tex, owner, 0)[s]) + texelFetch(spring0_tex, owner, 0)[s];
					if (!(lam > 0.0))
						continue;
					f -= lam * n;
					H += kh * outerProduct(n, n);
					float geo = abs(lam) / l;
					H[0][0] += geo * sqrt(max(0.0, 1.0 - n.x * n.x));
					H[1][1] += geo * sqrt(max(0.0, 1.0 - n.y * n.y));
					H[2][2] += geo * sqrt(max(0.0, 1.0 - n.z * n.z));
					continue;
				}
				k_spring = slot_k(texelFetch(spring1_tex, owner, 0), texelFetch(spring2_tex, owner, 0), s);		// ramped up to ks
			}
#endif
			f -= (k_spring * (l - rest[kind])) * n;
			H += distance_hessian(u, rest[kind], k_spring);
			float beta = spring_beta[kind];
			if (beta > 0.0) {		// along the spring: beta ks n n^T on the ends' relative displacement
				mat3 damp = ks * outerProduct(n, n);
				f -= (beta / h) * (damp * (dx - (xo - texelFetch(start_tex, n2, 0).xyz)));
				H += (beta / h) * damp;
			}
		}
		if (triangles)
			for (int g = 0; g < 8; g++) {		// the triangles holding c: one in each group
				ivec2 q[3], first;
				int t = g % 2;
				if (!group_triangle(c, rows, ivec2((g / 2) % 2, g / 4), t, q, first))
					continue;
				vec4 dm = t == 0 ? texelFetch(tri0_tex, first, 0) : texelFetch(tri1_tex, first, 0);
				float det = abs(dm.x * dm.w - dm.y * dm.z);
				if (!(det > 0.0))		// none (or a degenerate one)
					continue;
				float area = 0.5 / det;
				vec3 xs[3], ds[3], g3, damp_dx;
				mat3 he, damp;
				for (int m = 0; m < 3; m++) { xs[m] = texelFetch(x_tex, q[m], 0).xyz; ds[m] = xs[m] - texelFetch(start_tex, q[m], 0).xyz; }
				int o = q[0] == c ? 0 : q[1] == c ? 1 : 2;
				bool damped = triangle_beta > 0.0;
				stvk_vertex(dm, area, xs, ds, o, damped, g3, he, damp_dx, damp);
				f -= g3;
				H += project_psd(he);
				if (damped) {
					f -= (triangle_beta / h) * damp_dx;
					H += (triangle_beta / h) * damp;
				}
			}
		if (c == drag_texel) {		// the mouse: a zero-length spring, its force at most max_force
			vec3 d = x - drag_target;
			float len = length(d);
			if (mouse.x * len <= mouse.y) {
				f -= mouse.x * d;
				H += mat3(mouse.x);
			} else {
				vec3 nrm = d / len;
				f -= mouse.y * nrm;
				H += (mouse.y / len) * (mat3(1.0) - outerProduct(nrm, nrm));
			}
		}
#ifdef SELF_CONTACTS
		{		// the contacts with the cloth itself
			vec3 fs;
			mat3 Hs;
			if (ogc_energy(c.y * grid.x + c.x, fs, Hs) > 0) { f += fs; H += Hs; }
		}
#endif
		vec4 c0 = texelFetch(contact0_tex, c, 0);
#ifdef AVBD
		vec4 st = texelFetch(state0_tex, c, 0);
		if (st.x > 0.0) {		// a hard inequality C = n . (x - target) - alpha C_start >= 0
			vec4 c1 = texelFetch(contact1_tex, c, 0);
			vec3 n = c1.xyz;
			float ln = st.x * (dot(n, x - c0.xyz) - avbd.x * st.w) + st.y;
			if (ln < 0.0) {		// pushing
				mat3 nn = outerProduct(n, n), tangent = mat3(1.0) - nn;
				f -= ln * n;
				H += st.x * nn;
				if (c1.w > 0.0) {		// the friction: on the sliding, lambda_t in the cone
					vec3 u = tangent * (dx - h * texelFetch(contact2_tex, c, 0).xyz);
					vec3 lt = st.z * u + texelFetch(state1_tex, c, 0).xyz;
					float bound = -c1.w * ln, l = length(lt), kt = st.z;
					if (l > bound) {		// sliding: on the cone, the secant stiffness (eq. 14)
						lt = (bound / l) * lt;
						float ul = length(u);
						kt = ul > 1e-12 ? min(st.z, bound / ul) : st.z;
					}
					f -= lt;
					H += kt * tangent;
				}
			}
		}
#else
		if (c0.w > 0.5) {		// the contact: a penalty energy with friction
			vec4 c1 = texelFetch(contact1_tex, c, 0);
			vec3 n = c1.xyz;
			float depth = dot(n, c0.xyz - x);
			if (depth > 0.0) {
				float lambda = contact_k * depth;
				mat3 nn = outerProduct(n, n), tangent = mat3(1.0) - nn;
				f += lambda * n;
				H += contact_k * nn;
				if (c1.w > 0.0) {
					vec3 u = tangent * (dx - h * texelFetch(contact2_tex, c, 0).xyz);
					float ul = length(u), eps = friction_eps * h;
					float k = c1.w * lambda * (ul >= eps ? 1.0 / ul : 2.0 / eps - ul / (eps * eps));
					f -= k * u;
					H += k * tangent;
				}
			}
		}
#endif
		float det = determinant(H);
		if (abs(det) > 1e-20 * inertia * inertia * inertia)
			x += inverse(H) * f;
	}
#ifndef AVBD
	if (last) {		// the obstacles (gpu_obstacles.h)
		float mu;
		vec3 surface;
		x = push_out(x, surface, mu);
	}
#endif
	frag = vec4(x, 0.0);
}
