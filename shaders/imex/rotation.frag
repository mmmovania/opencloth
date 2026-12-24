// Last modified: 24 December 2026
// shaders/imex/rotation.frag: GPU IMEX, 4. the corrector's rotation, into a
// 2 x 1 target: texel 0 w = I^-1 dL (0 if the inertia tensor I is singular),
// texel 1 the centre of mass x_g; from the reduced sums (the 1 x 1 textures
// of the mass, dL and the inertia's diagonal and the rest)
uniform sampler2D mass_tex, l_tex, diag_tex, off_tex;
layout(location = 0) out vec4 frag;
void main() {
	vec4 mass = texelFetch(mass_tex, ivec2(0), 0);
	if (int(gl_FragCoord.x) == 1) { frag = vec4(mass.xyz / mass.w, 0.0); return; }
	vec3 l = texelFetch(l_tex, ivec2(0), 0).xyz, d = texelFetch(diag_tex, ivec2(0), 0).xyz, o = texelFetch(off_tex, ivec2(0), 0).xyz;
	mat3 inertia = mat3(d.x, o.x, o.y, o.x, d.y, o.z, o.y, o.z, d.z);
	frag = vec4(determinant(inertia) != 0.0 ? inverse(inertia) * l : vec3(0.0), 0.0);
}
