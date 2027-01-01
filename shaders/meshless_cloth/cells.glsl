// Last modified: 1 January 2027
// shaders/meshless_cloth/cells.glsl: GPU Meshless Cloth (#90), a particle's
// share of the meshless shell's cells (opencloth/meshless_cloth.h, after Yuan,
// Chen and Gagalowicz, MIRAGE 2009), included by implicit_euler/b.frag and
// multiply.frag compiled with CELLS, as opencloth::MeshlessCloth::StepGpu.
// Node I's cell is integrated with the shape functions of I's support (the
// nodes within 2.5 spacings, ns of them) and turned by I's rotation R_I
// (meshless_cloth/rotation.frag). Particle J reads, from its cells list
// (common/lists.glsl), each cell I that holds it: items (I, J's place a in
// I's support, the first block of row a of I's K), and from I's support list
// the nodes q; K^I's blocks (3 x 3, rest frame) are in three textures of
// block rows, block b at (b % kBlocksWidth, b / kBlocksWidth):
//   force:   -sum_I R_I sum_q K^I_aq (R_I^T (x_q - x_I) - (X_q - X_I))   (X: the rest positions)
// The product (A's part is (h beta + h^2) times it) is
//   sum_I R_I sum_q K^I_aq R_I^T w_q = sum_Q A_JQ w_Q,
// A_JQ = sum over the cells I holding both J and Q of R_I K^I_aq R_I^T,
// added up once a substep by meshless_cloth/assemble.frag (the rotations
// change only between substeps): cells_product reads J's pairs list (items
// (Q, the block of A_JQ)), about 81 blocks inside the cloth, where gathering
// the cells took 21 x 21 in every product of the conjugate gradients.
// The includer includes common/grid.glsl and common/lists.glsl first.
uniform sampler2D rest_tex;							// each particle's rest position
uniform sampler2D cells_heads_tex, cells_items_tex;		// each particle's cells
uniform sampler2D support_heads_tex, support_items_tex;	// each node's support (items: j, dPhi/du, dPhi/dv)
uniform sampler2D k0_tex, k1_tex, k2_tex;				// the cells' K, block rows 0, 1, 2
uniform sampler2D rot0_tex, rot1_tex, rot2_tex;			// each node's R's columns
uniform sampler2D pairs_heads_tex, pairs_items_tex;		// each particle's pairs (items: Q, A_JQ's block)
uniform sampler2D a0_tex, a1_tex, a2_tex;				// the assembled blocks A_JQ, block rows 0, 1, 2
const int kBlocksWidth = 2048;
ivec2 block_texel(int b) { return ivec2(b % kBlocksWidth, b / kBlocksWidth); }
// the elastic force on particle c from its cells
vec3 cells(ivec2 c, sampler2D x_tex) {
	vec3 sum = vec3(0.0);
	vec4 head = texelFetch(cells_heads_tex, c, 0);
	for (int k = int(head.x); k < int(head.x + head.y); k++) {
		vec4 it = texelFetch(cells_items_tex, item_texel(k), 0);
		ivec2 ci = particle_texel(int(it.x), grid.x);
		vec4 support = texelFetch(support_heads_tex, ci, 0);
		mat3 r = mat3(texelFetch(rot0_tex, ci, 0).xyz, texelFetch(rot1_tex, ci, 0).xyz, texelFetch(rot2_tex, ci, 0).xyz);
		mat3 rt = transpose(r);
		vec3 xi = texelFetch(x_tex, ci, 0).xyz, ri = texelFetch(rest_tex, ci, 0).xyz;
		int first = int(support.x), ns = int(support.y), block = int(it.z);
		vec3 acc = vec3(0.0);
		for (int q = 0; q < ns; q++) {
			ivec2 cq = particle_texel(int(texelFetch(support_items_tex, item_texel(first + q), 0).x), grid.x);
			vec3 u = rt * (texelFetch(x_tex, cq, 0).xyz - xi) - (texelFetch(rest_tex, cq, 0).xyz - ri);
			ivec2 bt = block_texel(block + q);
			acc += vec3(dot(texelFetch(k0_tex, bt, 0).xyz, u), dot(texelFetch(k1_tex, bt, 0).xyz, u), dot(texelFetch(k2_tex, bt, 0).xyz, u));
		}
		sum += r * acc;
	}
	return -sum;
}
// sum_Q A_JQ w_Q for particle c, from the assembled blocks
vec3 cells_product(ivec2 c, sampler2D w_tex) {
	vec3 sum = vec3(0.0);
	vec4 head = texelFetch(pairs_heads_tex, c, 0);
	for (int k = int(head.x); k < int(head.x + head.y); k++) {
		vec4 it = texelFetch(pairs_items_tex, item_texel(k), 0);
		vec3 w = texelFetch(w_tex, particle_texel(int(it.x), grid.x), 0).xyz;
		ivec2 bt = block_texel(int(it.y));
		sum += vec3(dot(texelFetch(a0_tex, bt, 0).xyz, w), dot(texelFetch(a1_tex, bt, 0).xyz, w), dot(texelFetch(a2_tex, bt, 0).xyz, w));
	}
	return sum;
}
