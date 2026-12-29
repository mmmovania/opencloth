// Last modified: 29 December 2026
// shaders/mass_spring/verlet.frag: GPU Mass Spring Verlet (the 0.1 demo OpenCloth_Verlet_GLSL(GPGPU)), pass 1
// mass-spring 1. forces (mass_spring/forces.glsl) and Verlet (pin_tex: r pinned, g mass), into two
// textures: the new positions and the old ones (the next previous positions).
// Compiled with SELF_CONTACTS (#96, OGC's contact model): f has the
// particle's contacts with the cloth itself, capped for the explicit step
// (collision/ogc_implicit.glsl's OGC_FORCE, the velocities (x - x_prev) / h).
uniform sampler2D x_tex, prev_tex, pin_tex;
uniform float h;				// the step
#include "common/grid.glsl"
#include "mass_spring/forces.glsl"
#ifdef SELF_CONTACTS
#define OGC_FORCE
#define OGC_VELOCITY(k) ((particle(x_tex, k) - particle(prev_tex, k)) / h)
#include "collision/ogc_implicit.glsl"
#endif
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
#ifdef SELF_CONTACTS
		int count;
		f += ogc_force(c.y * grid.x + c.x, m, count);
#endif
		next = x + (x - x_prev) + f * (h * h / m);
	} else if (c == drag_texel) {
		next = drag_target;		// a pinned particle follows the mouse
	} else {
		held_at(c, next);		// a held one moves as the scene says
	}
	frag = vec4(next, 1.0);
	frag_prev = vec4(x, 1.0);
}
