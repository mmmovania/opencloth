// Last modified: 23 December 2026
// shaders/blocks/gather.frag: scatter-add's fallback (#74), where float textures cannot be blended
// the gather fallback: 'sorted' holds (target, contribution index) sorted by
// target, 'starts' each target's first pair (LowerBound); a target sums its run
uniform sampler2D values, sorted, starts;
uniform int source_w, count, max_run;
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int w = textureSize(starts, 0).x;
	int me = c.y * w + c.x;
	int sw = textureSize(sorted, 0).x;
	int k = int(texelFetch(starts, c, 0).r);
	vec4 sum = vec4(0.0);
	for (int n = 0; n < max_run && k < count; n++, k++) {
		vec2 pair = texelFetch(sorted, ivec2(k % sw, k / sw), 0).rg;
		if (int(pair.x) != me)
			break;
		int j = int(pair.y);
		sum += texelFetch(values, ivec2(j % source_w, j / source_w), 0);
	}
	frag = sum;
}
