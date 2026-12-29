// Last modified: 29 December 2026
// shaders/xpbd/spring.glsl: GPU XPBD (Macklin, Mueller and Chentanez, MIG
// 2016), what its passes share, included by xpbd/group.frag and
// xpbd/jacobi.frag (after common/grid.glsl and common/drag.glsl):
//   - the grid's 6 spring directions (opencloth::kGridSpringDirections); a
//     spring from texel s to s + dir keeps its multiplier at s, in channel d
//     of two textures: lambda 0 (directions 0 to 3) and lambda 1 (4 and 5;
//     the mouse's in z of the dragged particle's texel)
//   - spring_dlambda: one distance constraint's change of multiplier, as
//     opencloth::GridXpbd::Solve; both ends compute it from the same texels,
//     so each moves itself and the start keeps the multiplier
//   - finish: the mouse constraint and the obstacles after an iteration's
//     springs (w adding up the pushes, for the friction)
// With SELF_CONTACTS (#96, OGC's contact model) finish also takes the cloth's
// contacts with itself, OGC's as hard constraints (collision/
// ogc_constraint.glsl) from the positions at the pass's start, and keeps the
// particle within its displacement bound at the end.
uniform sampler2D x_tex, start_tex, pin_tex;	// the positions, at the step's start (x_n), the pins and masses
uniform vec3 rest;			// rest lengths: structural, shear, bending
uniform vec3 alpha;			// 1 / (ks h^2) of each kind
uniform vec3 gamma;			// beta / h = -kd / (ks h) of each kind
uniform vec3 on;			// 1: the kind has stiffness (a constraint)
uniform vec2 mouse;			// the mouse's alpha~ = 1 / (ks h^2), and its largest |lambda|, max_force h^2
const ivec3 kDirections[6] = ivec3[6](ivec3(1, 0, 0), ivec3(0, 1, 0), ivec3(1, 1, 1), ivec3(1, -1, 1), ivec3(2, 0, 2), ivec3(0, 2, 2));
float inverse_mass(ivec2 c) { vec2 pin = texelFetch(pin_tex, c, 0).rg; return pin.r > 0.5 ? 0.0 : 1.0 / pin.g; }
// direction d's multiplier of the two texels' (a, b: lambda 0 and 1 at the spring's start)
float lambda_of(vec4 a, vec4 b, int d) { return d < 4 ? a[d] : b[d - 4]; }
// the spring from s to e of 'kind' with multiplier 'lambda': its dlambda and
// n = (x_s - x_e) / |x_s - x_e|; 0 if it has no length or no free end
float spring_dlambda(ivec2 s, ivec2 e, int kind, float lambda, out vec3 n) {
	float ws = inverse_mass(s), we = inverse_mass(e);
	vec3 qs = texelFetch(x_tex, s, 0).xyz, qe = texelFetch(x_tex, e, 0).xyz;
	vec3 d = qs - qe;
	float l = length(d);
	n = vec3(0.0);
	if (!(l > 1e-9) || ws + we <= 0.0)
		return 0.0;
	n = d / l;
	float drift = dot(n, (qs - texelFetch(start_tex, s, 0).xyz) - (qe - texelFetch(start_tex, e, 0).xyz));
	return (-(l - rest[kind]) - alpha[kind] * lambda - gamma[kind] * drift) / ((1.0 + gamma[kind]) * (ws + we) + alpha[kind]);
}
#include "collision/obstacles.glsl"
#ifdef SELF_CONTACTS
#include "collision/ogc_constraint.glsl"
#endif
// after the springs of an iteration: the mouse on the dragged free particle
// (its multiplier m), (SELF_CONTACTS) the self-contacts, then the obstacles
// push x out, w adding up the pushes; (SELF_CONTACTS) x within its bound
void finish(ivec2 c, float wc, inout vec3 x, inout float w, inout float m) {
	if (c == drag_texel && wc > 0.0) {
		vec3 d = x - drag_target;
		float len = length(d);
		if (len > 1e-9) {
			float next = clamp(m + (-len - mouse.x * m) / (wc + mouse.x), -mouse.y, mouse.y);
			x += (wc * (next - m)) * (d / len);
			m = next;
		}
	}
#ifdef SELF_CONTACTS
	int count;
	x += ogc_correction(c.y * grid.x + c.x, wc, count);
#endif
	float mu;
	vec3 surface, pushed = push_out(x, surface, mu);
	w += length(pushed - x);
	x = pushed;
#ifdef SELF_CONTACTS
	if (wc > 0.0) x = ogc_bounded(c, x);
#endif
}
