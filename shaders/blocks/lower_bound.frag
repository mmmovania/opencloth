// Last modified: 23 December 2026
// shaders/blocks/lower_bound.frag: the bitonic sort's lower bounds (#74): each cell's first particle
// for texel k of the table: the first sorted pair whose key is >= k
uniform sampler2D sorted;
uniform int count, table_w;
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	float key = float(c.y * table_w + c.x);
	int w = textureSize(sorted, 0).x;
	int lo = 0, hi = count;		// the answer is in [lo, hi]
	while (lo < hi) {
		int mid = (lo + hi) / 2;
		if (texelFetch(sorted, ivec2(mid % w, mid / w), 0).r < key) lo = mid + 1;
		else hi = mid;
	}
	frag = vec4(float(lo), 0.0, 0.0, 0.0);
}
