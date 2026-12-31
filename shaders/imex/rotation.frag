// Last modified: 31 December 2026
// shaders/imex/rotation.frag: GPU IMEX, 4. the corrector's rotation, into a
// 2 x 1 target: texel 0 w = I^-1 dL (0 if the inertia tensor I is singular),
// texel 1 the centre of mass x_g; from the reduced sums (the 1 x 1 textures
// of the mass, dL and the inertia's diagonal and the rest). pivot_mode
// (opencloth::HeldPivot): 0 about x_g, 1 about 'pivot', 2 about the line
// through 'pivot' along 'axis' only, w = a (a.dL) / (a.I a), 3 none; texel 1
// then 'pivot'
uniform sampler2D mass_tex, l_tex, diag_tex, off_tex;
uniform int pivot_mode;
uniform vec3 pivot, axis;
layout(location = 0) out vec4 frag;
void main() {
	vec4 mass = texelFetch(mass_tex, ivec2(0), 0);
	if (int(gl_FragCoord.x) == 1) { frag = vec4(pivot_mode > 0 ? pivot : mass.xyz / mass.w, 0.0); return; }
	vec3 l = texelFetch(l_tex, ivec2(0), 0).xyz, d = texelFetch(diag_tex, ivec2(0), 0).xyz, o = texelFetch(off_tex, ivec2(0), 0).xyz;
	mat3 inertia = mat3(d.x, o.x, o.y, o.x, d.y, o.z, o.y, o.z, d.z);
	vec3 w = vec3(0.0);
	if (pivot_mode == 2) {
		float ia = dot(axis, inertia * axis);		// the moment of inertia about the line
		if (ia > 0.0) w = axis * (dot(axis, l) / ia);
	} else if (pivot_mode < 2 && determinant(inertia) != 0.0)
		w = inverse(inertia) * l;
	frag = vec4(w, 0.0);
}
