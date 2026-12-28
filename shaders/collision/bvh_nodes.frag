// Last modified: 28 December 2026
// shaders/collision/bvh_nodes.frag: the BVH's internal nodes (#40,
// collision/bvh.glsl), each on its own, as Karras (HPG 2012, Figure 4):
// node i finds the direction of its span from the longest common prefixes
// (delta) of its leaf's code with its neighbours', the span's other end by
// an exponential then a binary search, and its split, where the prefix
// over the span changes, by another binary search; its children are the
// leaves or the nodes on either side of the split. Writes (left, right,
// first, last), a leaf child as -1 - s.
#include "collision/cloth_mesh.glsl"
#include "collision/boxes.glsl"
#include "collision/bvh.glsl"
layout(location = 0) out vec4 frag;
// the longest common prefix of the codes of leaves i and j (-1 past the
// ends; equal codes: 32 and the prefix of the leaves' numbers)
int delta(int i, int j) {
	if (j < 0 || j >= bvh_count) return -1;
	uint a = bvh_code(i), b = bvh_code(j);
	return a == b ? 32 + bvh_clz(uint(i ^ j)) : bvh_clz(a ^ b);
}
uniform int out_w;		// the nodes texture's width
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int i = c.y * out_w + c.x;
	if (i >= bvh_count - 1) {
		frag = vec4(0.0);
		return;
	}
	// the direction of the span, and the prefix it must beat
	int d = delta(i, i + 1) - delta(i, i - 1) >= 0 ? 1 : -1;
	int least = delta(i, i - d);
	// the span's other end: an upper bound by doubling, then a binary search
	int most = 2;
	for (int k = 0; k < 31 && delta(i, i + most * d) > least; k++) most *= 2;
	int l = 0;
	for (int t = most / 2; t >= 1; t /= 2)
		if (delta(i, i + (l + t) * d) > least) l += t;
	int j = i + l * d, span = delta(i, j);
	// the split: the last leaf with more than 'span' in common with leaf i
	int s = 0;
	for (int div = 2, t = l; t > 1; div *= 2) {
		t = (l + div - 1) / div;
		if (delta(i, i + (s + t) * d) > span) s += t;
	}
	int split = i + s * d + min(d, 0);
	int first = min(i, j), last = max(i, j);
	float left = first == split ? float(-1 - split) : float(split);
	float right = last == split + 1 ? float(-2 - split) : float(split + 1);
	frag = vec4(left, right, float(first), float(last));
}
