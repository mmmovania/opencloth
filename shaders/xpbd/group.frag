// Last modified: 24 December 2026
// shaders/xpbd/group.frag: GPU XPBD, 2. one group of springs that share no
// particle (Gauss-Seidel): the springs of one direction 'd' of the grid
// (kDirections[d]) starting at the particles of one 'group' (their column,
// or row, divided by 2 for the bending springs: opencloth::GridDampingGroup).
// Each particle has at most one spring in the group, so it moves by that
// spring's correction alone, as opencloth::GridXpbd's sweep moves it: 12
// passes an iteration. The last pass of an iteration ('last') then adds the
// mouse and the obstacles (spring.glsl). Writes the positions (w: the pushes
// out of the obstacles so far) and the lambda texture of the direction
// (lambda 0 for directions 0 to 3, lambda 1 for 4 and 5 and the mouse).
#include "common/grid.glsl"
#include "common/drag.glsl"
#include "xpbd/spring.glsl"
uniform sampler2D lambda_tex;	// the multipliers of direction d's texture
uniform int d, group;
uniform bool last;
layout(location = 0) out vec4 x_out;
layout(location = 1) out vec4 lambda_out;
// the group of the spring starting at texel s
int group_of(ivec2 s, ivec3 dir) {
	int c = dir.x != 0 ? s.x : s.y;
	return (dir.z == 2 ? c / 2 : c) % 2;
}
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 here = texelFetch(x_tex, c, 0), lambda = texelFetch(lambda_tex, c, 0);
	vec3 x = here.xyz;
	float w = here.w, wc = inverse_mass(c);
	ivec3 dir = kDirections[d];
	int channel = d < 4 ? d : d - 4;
	if (on[dir.z] > 0.5) {
		// c starts a spring of the group (to c + dir), or ends one (from c - dir)
		ivec2 rows = layer_rows(c);
		if (group_of(c, dir) == group && !off_layer(rows, c + dir.xy)) {
			vec3 n;
			float dl = spring_dlambda(c, c + dir.xy, dir.z, lambda[channel], n);
			x += (wc * dl) * n;
			lambda[channel] += dl;
		} else if (!off_layer(rows, c - dir.xy) && group_of(c - dir.xy, dir) == group) {
			ivec2 s = c - dir.xy;
			vec3 n;
			float dl = spring_dlambda(s, c, dir.z, texelFetch(lambda_tex, s, 0)[channel], n);
			x -= (wc * dl) * n;
		}
	}
	if (last)
		finish(c, wc, x, w, lambda.z);		// the last pass reads lambda 1: the mouse's in z
	x_out = vec4(x, w);
	lambda_out = lambda;
}
