// Last modified: 28 December 2026
// shaders/collision/bvh_table.frag: one level of the BVH's sparse table of
// boxes (#40, collision/bvh.glsl): entry (k, s) is the box of the 2^k
// sorted leaves from s (fewer at the end), each level from the last in one
// pass, the earlier levels copied (the table ping-pongs between two
// textures). Level 0: leaf s's own box (collision/boxes.glsl's
// primitive_box; the empty box for a triangle or an edge the grid has not).
// Texel t (of an 'out_w' wide texture) is entry t / 2's lo (t even) or hi.
#include "collision/cloth_mesh.glsl"
#include "collision/boxes.glsl"
#include "collision/bvh.glsl"
uniform int level, out_w;		// bvh_table: the table so far (levels below 'level')
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int t = c.y * out_w + c.x, entry = t / 2, k = entry / bvh_count, s = entry % bvh_count;
	if (k < level) {
		frag = texelFetch(bvh_table, c, 0);
		return;
	}
	if (k > level) {
		frag = vec4(0.0);
		return;
	}
	Box b;
	if (level == 0) {
		int kind, prim;
		if (!primitive_box(bvh_primitive(s), bvh_count / 6, kind, prim, b)) b = bvh_empty();
	} else {
		int half_run = 1 << (level - 1);
		b = bvh_entry(level - 1, s);
		if (s + half_run < bvh_count) b = join(b, bvh_entry(level - 1, s + half_run));
	}
	frag = vec4(t % 2 == 0 ? b.lo : b.hi, 0.0);
}
