// Last modified: 26 December 2026
// shaders/common/mesh_normals.frag: the normals for drawing a body that is
// not a grid (#81: the soft body's surface): each particle's surface
// triangles from its index list (common/lists.glsl; items (the next corner,
// the previous corner), so that the cross product faces outwards), their
// area-weighted normals summed and normalised. Particles off the surface
// keep (0, 1, 0).
#include "common/grid.glsl"
#include "common/lists.glsl"
uniform sampler2D x_tex, heads_tex, items_tex;
out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 head = texelFetch(heads_tex, c, 0);
	vec3 x = texelFetch(x_tex, c, 0).xyz, n = vec3(0.0);
	for (int k = int(head.x); k < int(head.x + head.y); k++) {
		vec4 it = texelFetch(items_tex, item_texel(k), 0);
		vec3 a = texelFetch(x_tex, particle_texel(int(it.x), grid.x), 0).xyz, b = texelFetch(x_tex, particle_texel(int(it.y), grid.x), 0).xyz;
		n += cross(a - x, b - x);
	}
	frag = vec4(dot(n, n) > 0.0 ? normalize(n) : vec3(0.0, 1.0, 0.0), 0.0);
}
