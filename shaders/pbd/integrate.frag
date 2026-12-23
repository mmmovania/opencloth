// Last modified: 23 December 2026
// shaders/pbd/integrate.frag: GPU PBD (Green, GDC 2003), pass 1: Verlet integration
// 1. integrate; w counts the pushes out of the obstacles over this substep
// (the friction's normal force), from 0
uniform sampler2D x_tex, prev_tex, pin_tex;
uniform vec3 gravity;
uniform float damping, h;
uniform ivec2 drag_texel;		// the dragged particle, or (-1, -1)
uniform vec3 drag_target;
#include "collision/held.glsl"
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	vec3 x_prev = texelFetch(prev_tex, c, 0).xyz;
	if (texelFetch(pin_tex, c, 0).r < 0.5)
		x += damping * (x - x_prev) + gravity * (h * h);
	else if (c == drag_texel)
		x = drag_target;		// a pinned particle follows the mouse
	else
		held_at(c, x);			// a held one moves as the scene says
	frag = vec4(x, 0.0);
}
