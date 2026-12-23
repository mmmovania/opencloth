// Last modified: 23 December 2026
// shaders/collision/hash_keys.frag: the spatial hash's pairs (#76): texel i of
// the pairs texture (a power of two texels, 'pairs_w' wide) holds particle i's
// (slot, i); the texels past the 'count' particles a slot above every real one,
// so that the sort puts them last
#include "collision/hash.glsl"
uniform sampler2D x_tex;			// the positions, particle j * width + i at texel (i, j)
uniform int count, pairs_w;
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int i = c.y * pairs_w + c.x;
	if (i >= count) {
		frag = vec4(1e30, float(i), 0.0, 0.0);
		return;
	}
	int w = textureSize(x_tex, 0).x;
	vec3 p = texelFetch(x_tex, ivec2(i % w, i / w), 0).xyz;
	frag = vec4(float(hash_slot(hash_cell_of(p))), float(i), 0.0, 0.0);
}
