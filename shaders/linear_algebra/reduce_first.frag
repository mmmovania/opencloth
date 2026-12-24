// Last modified: 24 December 2026
// shaders/linear_algebra/reduce_first.frag: the conjugate gradients' dot products, first level of
// the reduction
// 3./4. the first reduction: products, and the sum of 2 x 2 texels.
// mode 0: (r.r, p.u, r.u, u.u); mode 1: (r.r, p.p, 0, 0), with b bound as p;
// mode 2: the sum of r_tex's texels (GPU IMEX's corrector)
uniform sampler2D r_tex, p_tex, u_tex;
uniform ivec2 size;			// the input's
uniform int mode;
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = 2 * ivec2(gl_FragCoord.xy);
	vec4 sum = vec4(0.0);
	for (int j = 0; j < 2; j++)
		for (int i = 0; i < 2; i++) {
			ivec2 t = c + ivec2(i, j);
			if (t.x >= size.x || t.y >= size.y)
				continue;
			if (mode == 2) {
				sum += texelFetch(r_tex, t, 0);
				continue;
			}
			vec3 r = texelFetch(r_tex, t, 0).xyz, p = texelFetch(p_tex, t, 0).xyz;
			if (mode == 1) {
				sum += vec4(dot(r, r), dot(p, p), 0.0, 0.0);
			} else {
				vec3 u = texelFetch(u_tex, t, 0).xyz;
				sum += vec4(dot(r, r), dot(p, u), dot(r, u), dot(u, u));
			}
		}
	frag = sum;
}
