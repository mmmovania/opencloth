// Last modified: 28 December 2026
// shaders/collision/bvh.glsl: the self-collision's other broad phase (#40),
// a linear BVH over the cloth's primitives (collision/boxes.glsl's
// numbering: the vertices, the triangles, the edges, 6 a particle), built on
// the GPU after Karras ("Maximizing parallelism in the construction of BVHs,
// octrees, and k-d trees", HPG 2012):
//   - bvh_pairs: (Morton code of the box's centre, primitive) sorted by code
//     (bvh_keys.frag, the bitonic sort): leaf s is the s-th; bvh_count of
//     them (6 n);
//   - bvh_nodes: internal node i (of bvh_count - 1, the root 0) as (left,
//     right, first, last): its children (an internal node's number, or
//     -1 - s for leaf s) and the leaves it spans (bvh_nodes.frag);
//   - bvh_table: the boxes of the sorted leaves, and of every run of 2^k of
//     them from each leaf (a sparse table, bvh_table.frag): entry (k, s) at
//     k bvh_count + s, two texels (lo, hi);
//   - bvh_boxes: internal node i's box, texels 2 i and 2 i + 1: the union of
//     the two runs of 2^k leaves that cover its span (bvh_boxes.frag).
// The codes are 30-bit Morton codes of the centre in cells of bvh_quantum,
// kept in a float's bits (uintBitsToFloat(code + 2^23): normal positive
// floats, in the order of the codes, so the bitonic sort of float keys
// sorts them); a code equal to another is told apart by the leaves'
// numbers, as Karras does.
uniform sampler2D bvh_pairs, bvh_nodes, bvh_table, bvh_boxes;
uniform int bvh_count;

ivec2 bvh_texel(sampler2D t, int k) { int w = textureSize(t, 0).x; return ivec2(k % w, k / w); }
uint bvh_code(int s) { return floatBitsToUint(texelFetch(bvh_pairs, bvh_texel(bvh_pairs, s), 0).r); }
int bvh_primitive(int s) { return int(texelFetch(bvh_pairs, bvh_texel(bvh_pairs, s), 0).g); }
ivec4 bvh_node(int i) { return ivec4(texelFetch(bvh_nodes, bvh_texel(bvh_nodes, i), 0)); }
// two texels from texel 2 k: a box
Box bvh_box_at(sampler2D t, int k) {
	return Box(texelFetch(t, bvh_texel(t, 2 * k), 0).xyz, texelFetch(t, bvh_texel(t, 2 * k + 1), 0).xyz);
}
Box bvh_entry(int level, int s) { return bvh_box_at(bvh_table, level * bvh_count + s); }
Box bvh_leaf(int s) { return bvh_entry(0, s); }
Box bvh_node_box(int i) { return bvh_box_at(bvh_boxes, i); }
// the empty box: overlaps nothing, joins as nothing
Box bvh_empty() { return Box(vec3(1e30), vec3(-1e30)); }
// the leading zeros of a 32-bit word (findMSB is GLSL 4 and ES 3.1)
int bvh_clz(uint x) {
	if (x == 0u) return 32;
	int n = 0;
	if ((x & 0xFFFF0000u) == 0u) { n += 16; x <<= 16; }
	if ((x & 0xFF000000u) == 0u) { n += 8; x <<= 8; }
	if ((x & 0xF0000000u) == 0u) { n += 4; x <<= 4; }
	if ((x & 0xC0000000u) == 0u) { n += 2; x <<= 2; }
	if ((x & 0x80000000u) == 0u) { n += 1; }
	return n;
}
// floor(log2(x)) for x >= 1
int bvh_log2(int x) { return 31 - bvh_clz(uint(x)); }
