// Last modified: 24 December 2026
// shaders/vbd/avbd_springs.frag: GPU AVBD, the springs' state (vbd/avbd.glsl)
// of each particle's own slots, as opencloth::GridVbd (VbdSolver::Predict and
// DualUpdate):
//   warm (once a substep, at x_t): a hard spring's lambda = alpha gamma lambda,
//        k = min(k_max, max(gamma k, k_start m / h^2)) and its error now; a
//        finite one's lambda = 0, k = min(ks, max(gamma k, k_start m / h^2))
//        (m the ends' mean mass)
//   else (after each iteration, the dual step): a hard spring's
//        lambda = max(0, k C + lambda) with C = l - rest - alpha C_start, and
//        k += beta |C| (up to k_max) while it pulls; a finite one's
//        k += beta |l - rest| up to its ks
#include "common/grid.glsl"
#include "vbd/avbd.glsl"
uniform sampler2D x_tex, pin_tex, spring0_tex, spring1_tex, spring2_tex, spring3_tex;
uniform vec3 rest, spring_ks;
uniform bool hard;		// the structural and shear springs hard
uniform bool warm;
uniform float h;
layout(location = 0) out vec4 lambda_out;
layout(location = 1) out vec4 k03_out;
layout(location = 2) out vec4 k45_out;
layout(location = 3) out vec4 c0_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy), rows = layer_rows(c);
	vec4 lam = texelFetch(spring0_tex, c, 0), k03 = texelFetch(spring1_tex, c, 0), k45 = texelFetch(spring2_tex, c, 0), c0 = texelFetch(spring3_tex, c, 0);
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	float m = texelFetch(pin_tex, c, 0).g;
	vec4 lam2 = vec4(0.0), ka = vec4(0.0), kb = vec4(0.0), c02 = warm ? vec4(0.0) : c0;
	for (int s = 0; s < 6; s++) {
		ivec2 o = c + kSlots[s].xy;
		int kind = kSlots[s].z;
		float ks = spring_ks[kind];
		if (!(ks > 0.0) || off_layer(rows, o))
			continue;
		float l = length(x - texelFetch(x_tex, o, 0).xyz), k = slot_k(k03, k45, s), lk = 0.0;
		bool is_hard = hard && kind < 2;
		if (warm) {
			float k0 = avbd.w * 0.5 * (m + texelFetch(pin_tex, o, 0).g) / (h * h);
			if (is_hard) {
				lk = avbd.x * avbd.z * lam[s];
				k = min(k_max, max(avbd.z * k, k0));
				c02[s] = l - rest[kind];
			} else {
				k = min(ks, max(avbd.z * k, k0));
			}
		} else if (is_hard) {
			float cc = l - rest[kind] - avbd.x * c0[s], lnew = k * cc + lam[s];
			lk = max(0.0, lnew);
			if (lnew > 0.0) k = min(k_max, k + avbd.y * abs(cc));
		} else if (k < ks) {
			k = min(ks, k + avbd.y * abs(l - rest[kind]));
		}
		if (s < 4) { lam2[s] = lk; ka[s] = k; } else kb[s - 4] = k;
	}
	lambda_out = lam2;
	k03_out = ka;
	k45_out = kb;
	c0_out = c02;
}
