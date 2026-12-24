// Last modified: 24 December 2026
// shaders/imex/integrate.frag: GPU IMEX, 5. the velocities and positions:
// v' = v + h y - w x (x - x_g) (the filtered force per kg y, the corrector's
// rotation w about x_g from rot_tex, imex/rotation.frag; w 0 when
// 'correct' is 0), x' = x + h v'; a pinned particle stops, follows the mouse
// or moves as the scene holds it; then the obstacles (collision/respond.glsl)
uniform sampler2D x_tex, v_tex, y_tex, pin_tex, rot_tex;
uniform float h;
uniform int correct;
#include "common/drag.glsl"
#include "collision/held.glsl"
#include "collision/respond.glsl"
layout(location = 0) out vec4 x_out;
layout(location = 1) out vec4 v_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz, v = texelFetch(v_tex, c, 0).xyz;
	if (texelFetch(pin_tex, c, 0).r > 0.5) {
		v = vec3(0.0);
		if (c == drag_texel)
			x = drag_target;		// a pinned particle follows the mouse
		else
			held_at(c, x);			// a held one moves as the scene says
	} else {
		v += h * texelFetch(y_tex, c, 0).xyz;
		if (correct != 0)
			v -= cross(texelFetch(rot_tex, ivec2(0, 0), 0).xyz, x - texelFetch(rot_tex, ivec2(1, 0), 0).xyz);
		x += h * v;
	}
	respond(x, v, h);
	x_out = vec4(x, 1.0);
	v_out = vec4(v, 0.0);
}
