// Last modified: 24 December 2026
// shaders/pbd/integrate.frag: GPU PBD (Green, GDC 2003), pass 1: Verlet integration;
// also the prediction of GPU XPBD, SBD and PD (with the mouse's force)
// 1. integrate; w counts the pushes out of the obstacles over this substep
// (the friction's normal force), from 0
uniform sampler2D x_tex, prev_tex, pin_tex;
uniform vec3 gravity;
uniform float damping, h;
// the mouse as a spring force on the dragged free particle (GPU PD:
// MouseSpring's ks, kd, max_force; GPU PD's damping is h / h_last, so
// (x - x_prev) damping / h is the velocity); ks 0 (GPU PBD, XPBD, SBD: the
// mouse is a constraint): none
uniform vec3 mouse_spring;
#include "common/drag.glsl"
#include "collision/held.glsl"
layout(location = 0) out vec4 frag;
// MouseSpring::Force on the particle at x moving with velocity v
vec3 mouse_force(vec3 x, vec3 v) {
	vec3 d = x - drag_target;
	float len = length(d);
	if (len < 1e-6)
		return vec3(0.0);
	vec3 dir = d / len;
	float stretch = min(len, mouse_spring.z / mouse_spring.x);
	return (-mouse_spring.x * stretch + mouse_spring.y * dot(v, dir)) * dir;
}
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	vec3 x_prev = texelFetch(prev_tex, c, 0).xyz;
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	if (pin.r < 0.5) {
		vec3 a = gravity;
		if (c == drag_texel && mouse_spring.x > 0.0)
			a += mouse_force(x, (x - x_prev) * (damping / h)) * (1.0 / pin.g);
		x += damping * (x - x_prev) + a * (h * h);
	} else if (c == drag_texel)
		x = drag_target;		// a pinned particle follows the mouse
	else
		held_at(c, x);			// a held one moves as the scene says
	frag = vec4(x, 0.0);
}
