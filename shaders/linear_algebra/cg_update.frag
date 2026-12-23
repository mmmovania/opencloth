// Last modified: 23 December 2026
// shaders/linear_algebra/cg_update.frag: the conjugate gradients' update (GPU Implicit Euler's)
// 4. the update of x, r and p: alpha = r.r / p.u, the new r.r = r.r - 2 alpha
// r.u + alpha^2 u.u, beta = new r.r / r.r (the paper's equations 16 to 19)
uniform sampler2D x_tex, r_tex, p_tex, u_tex, sums, norms;
uniform float tol2;
layout(location = 0) out vec4 x_out;
layout(location = 1) out vec4 r_out;
layout(location = 2) out vec4 p_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz, r = texelFetch(r_tex, c, 0).xyz, p = texelFetch(p_tex, c, 0).xyz;
	vec4 s = texelFetch(sums, ivec2(0), 0);		// r.r, p.u, r.u, u.u
	float bb = texelFetch(norms, ivec2(0), 0).y;
	if (s.x > tol2 * bb && s.y > 0.0) {		// otherwise converged: no change
		vec3 u = texelFetch(u_tex, c, 0).xyz;
		float alpha = s.x / s.y;
		float beta = (s.x - 2.0 * alpha * s.z + alpha * alpha * s.w) / s.x;
		x += alpha * p;
		r -= alpha * u;
		p = r + beta * p;
	}
	x_out = vec4(x, 0.0);
	r_out = vec4(r, 0.0);
	p_out = vec4(p, 0.0);
}
