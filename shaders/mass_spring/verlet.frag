// Last modified: 24 December 2026
// shaders/mass_spring/verlet.frag: GPU Mass Spring Verlet (the 0.1 demo OpenCloth_Verlet_GLSL(GPGPU)), pass 1
// mass-spring 1. forces (mass_spring/forces.glsl) and Verlet (pin_tex: r pinned, g mass), into two
// textures: the new positions and the old ones (the next previous positions)
uniform sampler2D x_tex, prev_tex, pin_tex;
uniform float h;				// the step
#include "common/grid.glsl"
#include "mass_spring/forces.glsl"
#include "collision/held.glsl"
layout(location = 0) out vec4 frag;
layout(location = 1) out vec4 frag_prev;		// the positions before: the next substep's previous ones
vec3 velocity(ivec2 n) { return (texelFetch(x_tex, n, 0).xyz - texelFetch(prev_tex, n, 0).xyz) / h; }
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	ivec2 rows = layer_rows(c);		// c's layer
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	vec3 x_prev = texelFetch(prev_tex, c, 0).xyz;
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	vec3 next = x;
	if (pin.r < 0.5) {
		float m = pin.g;
		vec3 f = spring_force(c, rows, x, (x - x_prev) / h, m);
		next = x + (x - x_prev) + f * (h * h / m);
	} else if (c == drag_texel) {
		next = drag_target;		// a pinned particle follows the mouse
	} else {
		held_at(c, next);		// a held one moves as the scene says
	}
	frag = vec4(next, 1.0);
	frag_prev = vec4(x, 1.0);
}
