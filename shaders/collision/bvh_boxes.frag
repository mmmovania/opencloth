// Last modified: 28 December 2026
// shaders/collision/bvh_boxes.frag: the BVH's internal nodes' boxes (#40,
// collision/bvh.glsl): node i spans leaves first..last, and its box is the
// union of the sparse table's two runs of 2^k leaves, k = floor(log2(the
// span's length)), from 'first' and ending at 'last' (they overlap). Karras
// joins the children's boxes from the leaves up with atomic counters, which
// fragment shaders have not; the table needs log2 of the leaves passes
// instead of one a level of the tree. Texel t (of an 'out_w' wide texture)
// is node t / 2's lo (t even) or hi.
#include "collision/cloth_mesh.glsl"
#include "collision/boxes.glsl"
#include "collision/bvh.glsl"
uniform int out_w;
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int t = c.y * out_w + c.x, i = t / 2;
	if (i >= bvh_count - 1) {
		frag = vec4(0.0);
		return;
	}
	ivec4 node = bvh_node(i);
	int k = bvh_log2(node.w - node.z + 1);
	Box b = join(bvh_entry(k, node.z), bvh_entry(k, node.w - (1 << k) + 1));
	frag = vec4(t % 2 == 0 ? b.lo : b.hi, 0.0);
}
