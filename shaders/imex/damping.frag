// Last modified: 24 December 2026
// shaders/imex/damping.frag: GPU IMEX, 2. the springs' damping applied
// exactly, one group of springs a pass (opencloth::Imex's implicit damping):
// the two ends' relative velocity along a spring decays by
// exp(-kd h (w_a + w_b)), shared in proportion to the inverse masses. A group
// is the springs of one direction 'dir' (di, dj, kind) on the grid starting
// at the particles of one 'group' (their column, or row, divided by 'step':
// opencloth::GridDampingGroup): no two share a particle, so each particle has
// at most one spring of the group and the pass changes it as the CPU's sweep
// would. 12 passes (6 directions, 2 groups) a substep, in
// opencloth::GridImex's order. Writes the velocities.
uniform sampler2D x_tex, v_tex, pin_tex;
uniform ivec3 dir;			// di, dj, kind
uniform int group;
uniform float k;			// -kd of the kind (> 0)
uniform float h;
#include "common/grid.glsl"
layout(location = 0) out vec4 v_out;
// the group of the spring starting at texel s
int group_of(ivec2 s) {
	int c = dir.x != 0 ? s.x : s.y;
	return (dir.z == 2 ? c / 2 : c) % 2;
}
float inverse_mass(vec2 pin) { return pin.r > 0.5 ? 0.0 : 1.0 / pin.g; }
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 v = texelFetch(v_tex, c, 0).xyz;
	ivec2 rows = layer_rows(c);
	// c starts a spring of the group (to c + dir), or ends one (from c - dir)
	ivec2 other = ivec2(-1);
	float side = 0.0;
	if (group_of(c) == group && !off_layer(rows, c + dir.xy)) { other = c + dir.xy; side = 1.0; }
	else if (!off_layer(rows, c - dir.xy) && group_of(c - dir.xy) == group) { other = c - dir.xy; side = -1.0; }
	if (side != 0.0) {
		float wc = inverse_mass(texelFetch(pin_tex, c, 0).rg), wo = inverse_mass(texelFetch(pin_tex, other, 0).rg), w = wc + wo;
		vec3 d = side * (texelFetch(x_tex, c, 0).xyz - texelFetch(x_tex, other, 0).xyz);		// a - b
		float len = length(d);
		if (w > 0.0 && len >= 1e-12) {
			vec3 u = d / len;
			vec3 va = side > 0.0 ? v : texelFetch(v_tex, other, 0).xyz, vb = side > 0.0 ? texelFetch(v_tex, other, 0).xyz : v;
			float change = dot(va - vb, u) * (exp(-k * h * w) - 1.0);
			v += side * ((wc / w) * change) * u;		// a gets + (wa / w) change u, b - (wb / w) change u
		}
	}
	v_out = vec4(v, 0.0);
}
