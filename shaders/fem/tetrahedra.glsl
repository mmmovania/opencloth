// Last modified: 26 December 2026
// shaders/fem/tetrahedra.glsl: GPU Corotated FEM on a soft body (#81), a
// particle's corotated linear tetrahedra (the CPU Corotated FEM's soft body,
// after Erleben et al., chapter 10, on Rodriguez-Navarro and Susin's GPU
// implicit Euler), included by implicit_euler/b.frag and multiply.frag
// compiled with TETS, as opencloth::ListCorotatedFem: the particle's
// tetrahedra from its index list (common/lists.glsl; items (tet, corner)),
// each tet's corners, Dm^-1 and volume from the tet textures (a tet a texel,
// as particles are: (t % grid.x, t / grid.x)), its rotation R from
// fem/tet_rotation.frag, and with
// K_oj = V (lambda b_o b_j^T + mu b_j b_o^T + mu (b_o . b_j) I) (3 x 3, b the
// shape functions' gradients: rows of Dm^-1, b_0 minus their sum):
//   force:   f_o = -R sum_j K_oj (R^T (x_j - x_0) - (X_j - X_0))   (X: the rest positions)
//   product: R sum_j K_oj R^T w_j          (A's part is (h beta + h^2) times it)
// The includer includes common/grid.glsl and common/lists.glsl first.
uniform sampler2D rest_tex;		// each particle's rest position
uniform sampler2D tets_heads_tex, tets_items_tex;		// each particle's tetrahedra
uniform sampler2D tet_tex, dm0_tex, dm1_tex, dm2_tex;	// each tet's corners; Dm^-1's columns, dm0's w the volume
uniform sampler2D rot0_tex, rot1_tex, rot2_tex;		// each tet's R's columns
uniform vec2 lame;		// (mu, lambda), Pa
// particle c's elastic force ('product' false), or R sum_j K_oj R^T w_j of w_tex
vec3 tetrahedra(ivec2 c, sampler2D x_tex, sampler2D w_tex, bool product) {
	vec3 sum = vec3(0.0);
	vec4 head = texelFetch(tets_heads_tex, c, 0);
	for (int k = int(head.x); k < int(head.x + head.y); k++) {
		vec4 it = texelFetch(tets_items_tex, item_texel(k), 0);
		ivec2 t = particle_texel(int(it.x), grid.x);
		int o = int(it.y);
		vec4 corners = texelFetch(tet_tex, t, 0), d0 = texelFetch(dm0_tex, t, 0);
		mat3 dm = mat3(d0.xyz, texelFetch(dm1_tex, t, 0).xyz, texelFetch(dm2_tex, t, 0).xyz);
		mat3 r = mat3(texelFetch(rot0_tex, t, 0).xyz, texelFetch(rot1_tex, t, 0).xyz, texelFetch(rot2_tex, t, 0).xyz);
		vec3 b[4];
		b[1] = vec3(dm[0][0], dm[1][0], dm[2][0]);		// row j of Dm^-1
		b[2] = vec3(dm[0][1], dm[1][1], dm[2][1]);
		b[3] = vec3(dm[0][2], dm[1][2], dm[2][2]);
		b[0] = -(b[1] + b[2] + b[3]);
		ivec2 q0 = particle_texel(int(corners.x), grid.x);
		vec3 x0 = texelFetch(x_tex, q0, 0).xyz, r0 = texelFetch(rest_tex, q0, 0).xyz;
		vec3 s = vec3(0.0);		// sum_j K_oj u_j
		for (int j = 0; j < 4; j++) {
			ivec2 q = particle_texel(int(corners[j]), grid.x);
			vec3 u = product ? transpose(r) * texelFetch(w_tex, q, 0).xyz
			                 : transpose(r) * (texelFetch(x_tex, q, 0).xyz - x0) - (texelFetch(rest_tex, q, 0).xyz - r0);
			s += d0.w * (lame.y * b[o] * dot(b[j], u) + lame.x * b[j] * dot(b[o], u) + lame.x * dot(b[o], b[j]) * u);
		}
		sum += r * s;
	}
	return product ? sum : -sum;
}
