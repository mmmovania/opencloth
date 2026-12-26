// Last modified: 26 December 2026
// shaders/meshless/stress.frag: GPU Meshless FEM (#81, Mueller et al. 2004),
// the first pass of a force evaluation: each phyxel k's deformation gradient
// from its neighbours' list (common/lists.glsl; items (j, d_j), the moving
// least squares' vectors), J = I + sum (u_j - u_k) d_j^T with u = x - X, the
// strain e = J^T J - I, sigma = C e (isotropic) and
//   F_k = -2 V_k J sigma - V_k k_v (det J - 1) cof J
// as opencloth::ListMeshlessFem (and MeshlessFem::Forces). Three outputs, F's
// columns; meshless/forces.frag gathers them.
#include "common/grid.glsl"
#include "common/lists.glsl"
uniform sampler2D x_tex, rest_tex, heads_tex, items_tex;	// rest: X (m), w the phyxel's volume (m^3)
uniform vec3 material;		// Young's modulus (Pa), Poisson's ratio, the volume stiffness k_v
layout(location = 0) out vec4 f0;
layout(location = 1) out vec4 f1;
layout(location = 2) out vec4 f2;
// sigma = C e for an isotropic material (opencloth::IsotropicStress), e symmetric
mat3 isotropic_stress(mat3 e) {
	float d15 = material.x / (1.0 + material.y) / (1.0 - 2.0 * material.y);
	float d0 = (1.0 - material.y) * d15, d1 = material.y * d15, d2 = material.x / 2.0 / (1.0 + material.y);
	mat3 s;
	s[0][0] = d0 * e[0][0] + d1 * e[1][1] + d1 * e[2][2];
	s[1][1] = d1 * e[0][0] + d0 * e[1][1] + d1 * e[2][2];
	s[2][2] = d1 * e[0][0] + d1 * e[1][1] + d0 * e[2][2];
	s[0][1] = s[1][0] = d2 * e[0][1];
	s[1][2] = s[2][1] = d2 * e[1][2];
	s[2][0] = s[0][2] = d2 * e[2][0];
	return s;
}
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 head = texelFetch(heads_tex, c, 0), rest = texelFetch(rest_tex, c, 0);
	vec3 uk = texelFetch(x_tex, c, 0).xyz - rest.xyz;
	mat3 j = mat3(1.0);
	for (int k = int(head.x); k < int(head.x + head.y); k++) {
		vec4 it = texelFetch(items_tex, item_texel(k), 0);
		ivec2 n = particle_texel(int(it.x), grid.x);
		j += outerProduct(texelFetch(x_tex, n, 0).xyz - texelFetch(rest_tex, n, 0).xyz - uk, it.yzw);
	}
	mat3 e = transpose(j) * j - mat3(1.0);
	mat3 fe = (-2.0 * rest.w) * (j * isotropic_stress(e));
	mat3 cof = mat3(cross(j[1], j[2]), cross(j[2], j[0]), cross(j[0], j[1]));		// the gradient of det J
	mat3 f = fe + (-rest.w * material.z * (determinant(j) - 1.0)) * cof;
	f0 = vec4(f[0], 0.0);
	f1 = vec4(f[1], 0.0);
	f2 = vec4(f[2], 0.0);
}
