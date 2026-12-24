// Last modified: 24 December 2026
// shaders/xpbd/jacobi.frag: GPU XPBD, 2. one iteration with every spring at
// once (Jacobi): each particle's springs (the 12 of its neighbours on the
// grid) each give their dlambda from the positions and multipliers of the
// iteration's start; the particle moves by 'relaxation' times the sum of
// their corrections and the multipliers it keeps (of the springs it starts)
// change by 'relaxation' dlambda, as opencloth::GridXpbd with jacobi. Then
// the mouse and the obstacles (spring.glsl). Writes the positions and both
// lambda textures.
#include "common/grid.glsl"
#include "common/drag.glsl"
#include "xpbd/spring.glsl"
uniform sampler2D lambda0_tex, lambda1_tex;
uniform float relaxation;
layout(location = 0) out vec4 x_out;
layout(location = 1) out vec4 lambda0_out;
layout(location = 2) out vec4 lambda1_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 here = texelFetch(x_tex, c, 0), l0 = texelFetch(lambda0_tex, c, 0), l1 = texelFetch(lambda1_tex, c, 0);
	vec4 n0 = l0, n1 = l1;
	float w = here.w, wc = inverse_mass(c);
	ivec2 rows = layer_rows(c);
	vec3 sum = vec3(0.0);
	for (int d = 0; d < 6; d++) {
		ivec3 dir = kDirections[d];
		if (on[dir.z] < 0.5)
			continue;
		vec3 n;
		if (!off_layer(rows, c + dir.xy)) {		// the spring c starts
			float dl = spring_dlambda(c, c + dir.xy, dir.z, lambda_of(l0, l1, d), n);
			sum += (wc * dl) * n;
			if (d < 4) n0[d] += relaxation * dl;
			else n1[d - 4] += relaxation * dl;
		}
		if (!off_layer(rows, c - dir.xy)) {		// the spring c ends
			ivec2 s = c - dir.xy;
			float dl = spring_dlambda(s, c, dir.z, lambda_of(texelFetch(lambda0_tex, s, 0), texelFetch(lambda1_tex, s, 0), d), n);
			sum -= (wc * dl) * n;
		}
	}
	vec3 x = here.xyz + relaxation * sum;
	finish(c, wc, x, w, n1.z);
	x_out = vec4(x, w);
	lambda0_out = n0;
	lambda1_out = n1;
}
