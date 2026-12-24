// Last modified: 24 December 2026
// shaders/linear_algebra/reduce_rows.frag: the conjugate gradients' dot
// products, first of two passes: into a 1 x height target, each fragment
// adding up one row of the input (sum_rows.frag then adds the rows). For the
// apps' cloths (a few hundred to a few thousand particles) two passes beat
// reduce_first and reduce's log2 passes of 2 x 2 texels: at that size a pass
// costs its overhead, about 10 us, more than what it computes.
// mode 0: (r.r, p.u, r.u, u.u); mode 1: (r.r, p.p, 0, 0), with b bound as p;
// mode 2: the sum of r_tex's texels (GPU IMEX's corrector)
uniform sampler2D r_tex, p_tex, u_tex;
uniform ivec2 size;			// the input's
uniform int mode;
layout(location = 0) out vec4 frag;
void main() {
	int j = int(gl_FragCoord.y);
	vec4 sum = vec4(0.0);
	for (int i = 0; i < size.x; i++) {
		ivec2 t = ivec2(i, j);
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
