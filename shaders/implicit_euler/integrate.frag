// Last modified: 24 December 2026
// shaders/implicit_euler/integrate.frag: GPU Implicit Euler, the positions and the obstacles
// 5. x' = x + h v', then the obstacles (collision/respond.glsl)
uniform sampler2D x_tex, v_tex, pin_tex;
uniform float h;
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
		x += h * v;
	}
	respond(x, v, h);
	x_out = vec4(x, 1.0);
	v_out = vec4(v, 0.0);
}
