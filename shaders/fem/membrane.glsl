// Last modified: 24 December 2026
// shaders/fem/membrane.glsl: GPU Corotated FEM (#52), a particle's corotated
// linear membranes (Etzmuss, Keckeisen and Strasser 2003, on the GPU as
// Rodriguez-Navarro and Susin 2006), included by implicit_euler/b.frag and
// multiply.frag compiled with FEM, as opencloth::GridImplicitEuler::
// Membranes: one triangle of each of the 8 groups holding it
// (common/triangles.glsl), with its rotation R (fem/rotation.frag) and
// K_oj = area (lambda b_o b_j^T + mu b_j b_o^T + mu (b_o . b_j) I) (2 x 2,
// b the shape functions' gradients from Dm^-1, xr the rest corners in the
// triangle's frame):
//   force:   f_o = -R sum_j K_oj (R^T (x_j - x_0) - xr_j)
//   product: R sum_j K_oj R^T w_j          (A's part is (h beta + h^2) times it)
// The includer includes common/grid.glsl and common/triangles.glsl first.
uniform sampler2D tri0_tex, tri1_tex, area_tex;		// each quad's triangles' Dm^-1 and areas, at its first corner
uniform sampler2D rot00_tex, rot01_tex, rot10_tex, rot11_tex;	// their rotations' columns (fem/rotation.frag)
uniform vec2 lame;		// the membranes' (mu, lambda), N/m
// particle c's membrane force ('product' false), or R sum_j K_oj R^T w_j of w_tex
vec3 membranes(ivec2 c, ivec2 rows, sampler2D x_tex, sampler2D w_tex, bool product) {
	vec3 sum = vec3(0.0);
	for (int g = 0; g < 8; g++) {
		ivec2 q[3], first;
		int t = g % 2;
		if (!group_triangle(c, rows, ivec2((g / 2) % 2, g / 4), t, q, first))
			continue;
		float area = t == 0 ? texelFetch(area_tex, first, 0).x : texelFetch(area_tex, first, 0).y;
		if (!(area > 0.0))
			continue;
		vec4 d = t == 0 ? texelFetch(tri0_tex, first, 0) : texelFetch(tri1_tex, first, 0);
		vec2 b[3], xr[3];
		b[0] = vec2(-(d.x + d.z), -(d.y + d.w));
		b[1] = d.xy;
		b[2] = d.zw;
		float det = d.x * d.w - d.y * d.z;
		xr[0] = vec2(0.0);
		xr[1] = vec2(d.w, -d.z) / det;		// the columns of Dm
		xr[2] = vec2(-d.y, d.x) / det;
		vec3 r0 = t == 0 ? texelFetch(rot00_tex, first, 0).xyz : texelFetch(rot10_tex, first, 0).xyz;
		vec3 r1 = t == 0 ? texelFetch(rot01_tex, first, 0).xyz : texelFetch(rot11_tex, first, 0).xyz;
		int o = q[0] == c ? 0 : q[1] == c ? 1 : 2;
		vec3 x0 = texelFetch(x_tex, q[0], 0).xyz;
		vec2 s = vec2(0.0);		// sum_j K_oj u_j
		for (int j = 0; j < 3; j++) {
			vec2 u;
			if (product) {
				vec3 w = texelFetch(w_tex, q[j], 0).xyz;
				u = vec2(dot(r0, w), dot(r1, w));
			} else {
				vec3 dj = texelFetch(x_tex, q[j], 0).xyz - x0;
				u = vec2(dot(r0, dj), dot(r1, dj)) - xr[j];
			}
			s += area * (lame.y * b[o] * dot(b[j], u) + lame.x * b[j] * dot(b[o], u) + lame.x * dot(b[o], b[j]) * u);
		}
		sum += s.x * r0 + s.y * r1;
	}
	return product ? sum : -sum;
}
