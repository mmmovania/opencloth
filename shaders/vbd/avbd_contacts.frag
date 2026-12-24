// Last modified: 24 December 2026
// shaders/vbd/avbd_contacts.frag: GPU AVBD, each particle's contact state
// (vbd/avbd.glsl), as opencloth::GridVbd (VbdSolver::Solve and DualUpdate):
//   warm (once a substep, after vbd/contacts.frag): with a contact now, from
//        the last substep's if it had one, lambda_n and lambda_t times gamma,
//        k_n and k_t = max(gamma k, k_start m / h^2), else k_start m / h^2
//        and no lambda; its error at the start min(0, n . (x_t - target))
//   else (after each iteration, the dual step): the normal's
//        lambda_n = min(0, k_n C + lambda_n), C = n . (x - target) - alpha C_start,
//        k_n += beta |C| while it pushes; the friction's lambda_t = k_t u +
//        lambda_t on the sliding u, onto the cone |lambda_t| <= mu |lambda_n|,
//        k_t += beta |u| while it sticks (all k up to k_max)
#include "vbd/avbd.glsl"
uniform sampler2D x_tex, start_tex, pin_tex, contact0_tex, contact1_tex, contact2_tex, state0_tex, state1_tex;
uniform bool warm;
uniform float h;
layout(location = 0) out vec4 state0_out;
layout(location = 1) out vec4 state1_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 c0 = texelFetch(contact0_tex, c, 0), s0 = texelFetch(state0_tex, c, 0), s1 = texelFetch(state1_tex, c, 0);
	vec4 c1 = texelFetch(contact1_tex, c, 0);
	vec3 n = c1.xyz, xt = texelFetch(start_tex, c, 0).xyz;
	if (warm) {
		if (!(c0.w > 0.5)) {
			state0_out = vec4(0.0);
			state1_out = vec4(0.0);
			return;
		}
		float k0 = avbd.w * texelFetch(pin_tex, c, 0).g / (h * h);
		vec4 s = vec4(k0, 0.0, k0, 0.0);
		vec3 lt = vec3(0.0);
		if (s0.x > 0.0) {		// it had a contact: warm started (gamma alone, VbdSolver's)
			s = vec4(max(avbd.z * s0.x, k0), avbd.z * s0.y, max(avbd.z * s0.z, k0), 0.0);
			lt = avbd.z * s1.xyz;
		}
		s.w = min(0.0, dot(n, xt - c0.xyz));
		state0_out = s;
		state1_out = vec4(lt, 0.0);
		return;
	}
	state0_out = s0;
	state1_out = s1;
	if (!(s0.x > 0.0))
		return;
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	float cn = dot(n, x - c0.xyz) - avbd.x * s0.w, ln = s0.x * cn + s0.y;
	state0_out.y = min(0.0, ln);
	if (ln < 0.0) state0_out.x = min(k_max, s0.x + avbd.y * abs(cn));
	if (!(c1.w > 0.0))
		return;
	vec3 u = (mat3(1.0) - outerProduct(n, n)) * (x - xt - h * texelFetch(contact2_tex, c, 0).xyz);
	vec3 lt = s0.z * u + s1.xyz;
	float bound = -c1.w * state0_out.y, l = length(lt);
	if (l > bound)
		lt = l > 0.0 ? (bound / l) * lt : vec3(0.0);		// sliding: on the cone
	else
		state0_out.z = min(k_max, s0.z + avbd.y * length(u));		// sticking
	state1_out = vec4(lt, 0.0);
}
