// Last modified: 23 December 2026
// shaders/blocks/bitonic.frag: the bitonic sort (#74): one compare-exchange stage
// one compare-exchange stage: texel i and texel i ^ j, in ascending runs of k
// (descending where i & k), keep the smaller or the larger (key, then value)
uniform sampler2D pairs;
uniform int k, j;
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int w = textureSize(pairs, 0).x;
	int i = c.y * w + c.x, p = i ^ j;
	vec2 a = texelFetch(pairs, c, 0).rg, b = texelFetch(pairs, ivec2(p % w, p / w), 0).rg;
	bool b_less = b.x < a.x || (b.x == a.x && b.y < a.y);
	bool ascending = (i & k) == 0, lower = i < p;
	// the lower texel of an ascending pair keeps the smaller
	bool keep_smaller = ascending == lower;
	frag = vec4((keep_smaller == b_less) ? b : a, 0.0, 0.0);
}
