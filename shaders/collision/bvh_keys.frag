// Last modified: 28 December 2026
// shaders/collision/bvh_keys.frag: the BVH's leaves (#40, collision/bvh.glsl)
// before the sort: texel e of the pairs texture ('pairs_w' wide) is
// primitive e (collision/boxes.glsl's numbering, n = 'particles'), its key
// the Morton code of its box's centre in cells of bvh_quantum (30 bits, 10
// an axis, the cells counted from -512 and wrapped every 1024: a wrap only
// puts far boxes together, and the tree stays right), as a float's bits; a
// triangle or an edge the grid has not gets 1e30 and the texels past 6 n
// 2e30, above every real key, so that the sort puts them after.
#include "collision/cloth_mesh.glsl"
#include "collision/boxes.glsl"
uniform int particles, pairs_w;
uniform float bvh_quantum;
layout(location = 0) out vec4 frag;
// the 10 bits of v spread to every third bit
uint spread(uint v) {
	v &= 0x3FFu;
	v = (v | (v << 16)) & 0x030000FFu;
	v = (v | (v << 8)) & 0x0300F00Fu;
	v = (v | (v << 4)) & 0x030C30C3u;
	v = (v | (v << 2)) & 0x09249249u;
	return v;
}
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int e = c.y * pairs_w + c.x, n = particles;
	if (e >= 6 * n) {
		frag = vec4(2e30, float(e), 0.0, 0.0);
		return;
	}
	int kind, prim;
	Box b;
	if (!primitive_box(e, n, kind, prim, b)) {
		frag = vec4(1e30, float(e), 0.0, 0.0);
		return;
	}
	ivec3 cell = ivec3(floor(0.5 * (b.lo + b.hi) / bvh_quantum)) + 512;
	uvec3 u = uvec3(cell & 1023);
	uint code = (spread(u.x) << 2) | (spread(u.y) << 1) | spread(u.z);
	frag = vec4(uintBitsToFloat(code + 0x00800000u), float(e), 0.0, 0.0);
}
