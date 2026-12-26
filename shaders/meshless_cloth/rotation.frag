// Last modified: 26 December 2026
// shaders/meshless_cloth/rotation.frag: GPU Meshless Cloth (#90), once a
// substep: each node's rotation, as opencloth::MeshlessCloth's (the papers'):
// its deformation gradient F = [a_1 a_2 a_3] [abar_1 abar_2 abar_3]^-1 from
// its support's shape-function gradients (a_alpha = sum_j dPhi_j/dxi_alpha x_j,
// a_3 their normal), and R by Higham's iteration R <- (R + R^-T) / 2. Three
// outputs, R's columns; a crumpled node (a_1 x a_2 about 0) keeps the last R.
#include "common/grid.glsl"
#include "common/lists.glsl"
uniform sampler2D x_tex, support_heads_tex, support_items_tex;
uniform sampler2D frame0_tex, frame1_tex, frame2_tex;		// [abar_1 abar_2 abar_3]^-1's columns
uniform sampler2D rot0_tex, rot1_tex, rot2_tex;			// the last R
layout(location = 0) out vec4 r0;
layout(location = 1) out vec4 r1;
layout(location = 2) out vec4 r2;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 head = texelFetch(support_heads_tex, c, 0);
	vec3 a1 = vec3(0.0), a2 = vec3(0.0);
	for (int k = int(head.x); k < int(head.x + head.y); k++) {
		vec4 it = texelFetch(support_items_tex, item_texel(k), 0);
		vec3 x = texelFetch(x_tex, particle_texel(int(it.x), grid.x), 0).xyz;
		a1 += it.y * x;
		a2 += it.z * x;
	}
	vec3 normal = cross(a1, a2);
	float l = length(normal);
	mat3 r = mat3(texelFetch(rot0_tex, c, 0).xyz, texelFetch(rot1_tex, c, 0).xyz, texelFetch(rot2_tex, c, 0).xyz);
	if (head.y > 0.0 && l > 1e-12 * (dot(a1, a1) + dot(a2, a2))) {
		r = mat3(a1, a2, normal / l) * mat3(texelFetch(frame0_tex, c, 0).xyz, texelFetch(frame1_tex, c, 0).xyz, texelFetch(frame2_tex, c, 0).xyz);
		for (int it = 0; it < 40; it++) {
			mat3 next = 0.5 * (r + transpose(inverse(r)));
			mat3 d = next - r;
			r = next;
			if (dot(d[0], d[0]) + dot(d[1], d[1]) + dot(d[2], d[2]) < 1e-12)
				break;
		}
	}
	r0 = vec4(r[0], 0.0);
	r1 = vec4(r[1], 0.0);
	r2 = vec4(r[2], 0.0);
}
