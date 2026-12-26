// Last modified: 26 December 2026
// shaders/fem/tet_rotation.frag: GPU Corotated FEM on a soft body (#81), once
// a step: each tetrahedron's rotation (a tet a texel, (t % grid.x, t / grid.x)),
// the nearest rotation of F = Ds Dm^-1 (common/rotation.glsl's
// polar_rotation3), from the positions at the step's start, as
// opencloth::ListCorotatedFem. Three outputs, R's columns.
#include "common/grid.glsl"
#include "common/lists.glsl"
#include "common/rotation.glsl"
uniform sampler2D x_tex, tet_tex, dm0_tex, dm1_tex, dm2_tex;
uniform int tet_count;
layout(location = 0) out vec4 r0;
layout(location = 1) out vec4 r1;
layout(location = 2) out vec4 r2;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	mat3 r = mat3(1.0);
	if (c.y * grid.x + c.x < tet_count) {
		vec4 corners = texelFetch(tet_tex, c, 0);
		vec3 x0 = texelFetch(x_tex, particle_texel(int(corners.x), grid.x), 0).xyz;
		mat3 ds = mat3(texelFetch(x_tex, particle_texel(int(corners.y), grid.x), 0).xyz - x0,
		               texelFetch(x_tex, particle_texel(int(corners.z), grid.x), 0).xyz - x0,
		               texelFetch(x_tex, particle_texel(int(corners.w), grid.x), 0).xyz - x0);
		r = polar_rotation3(ds * mat3(texelFetch(dm0_tex, c, 0).xyz, texelFetch(dm1_tex, c, 0).xyz, texelFetch(dm2_tex, c, 0).xyz));
	}
	r0 = vec4(r[0], 0.0);
	r1 = vec4(r[1], 0.0);
	r2 = vec4(r[2], 0.0);
}
