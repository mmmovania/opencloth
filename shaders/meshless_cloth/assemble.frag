// Last modified: 1 January 2027
// shaders/meshless_cloth/assemble.frag: GPU Meshless Cloth, once a substep
// after the rotations (meshless_cloth/rotation.frag): the blocks of the
// shell's stiffness matrix, A_JQ = sum over the cells I holding both
// particles J and Q of R_I K^I_aq R_I^T (a, q: their places in I's support;
// K^I in the rest frame, opencloth::MeshlessCloth's cell stiffness). One
// fragment a block, at (e % kBlocksWidth, e / kBlocksWidth), its list of
// cells (items: I, the block of K^I_aq, at K's texture texel as
// meshless_cloth/cells.glsl's) in entry_heads_tex / entry_items_tex. Three
// outputs, the rows of A_JQ. The conjugate gradients' products then read
// the blocks (meshless_cloth/cells.glsl's cells_product) instead of
// gathering every cell in every product: about 81 blocks a particle in
// place of 21 x 21.
#include "common/lists.glsl"
uniform ivec2 grid;
uniform sampler2D entry_heads_tex, entry_items_tex;		// each block's cells
uniform sampler2D k0_tex, k1_tex, k2_tex;				// the cells' K, block rows 0, 1, 2
uniform sampler2D rot0_tex, rot1_tex, rot2_tex;			// each node's R's columns
const int kBlocksWidth = 2048;
layout(location = 0) out vec4 a0;
layout(location = 1) out vec4 a1;
layout(location = 2) out vec4 a2;
void main() {
	ivec2 e = ivec2(gl_FragCoord.xy);
	vec4 head = texelFetch(entry_heads_tex, e, 0);
	mat3 sum = mat3(0.0);
	for (int k = int(head.x); k < int(head.x + head.y); k++) {
		vec4 it = texelFetch(entry_items_tex, item_texel(k), 0);
		ivec2 ci = particle_texel(int(it.x), grid.x);
		mat3 r = mat3(texelFetch(rot0_tex, ci, 0).xyz, texelFetch(rot1_tex, ci, 0).xyz, texelFetch(rot2_tex, ci, 0).xyz);
		int b = int(it.y);
		ivec2 bt = ivec2(b % kBlocksWidth, b / kBlocksWidth);
		mat3 kb = transpose(mat3(texelFetch(k0_tex, bt, 0).xyz, texelFetch(k1_tex, bt, 0).xyz, texelFetch(k2_tex, bt, 0).xyz));		// its rows
		sum += r * kb * transpose(r);
	}
	a0 = vec4(sum[0][0], sum[1][0], sum[2][0], 0.0);
	a1 = vec4(sum[0][1], sum[1][1], sum[2][1], 0.0);
	a2 = vec4(sum[0][2], sum[1][2], sum[2][2], 0.0);
}
