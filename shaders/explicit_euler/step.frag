// Last modified: 29 December 2026
// shaders/explicit_euler/step.frag: GPU Explicit Euler and GPU Semi-implicit
// Euler (the 0.1 demos OpenCloth_ExplicitEuler and OpenCloth_SemiImplicit),
// one pass a substep, into two textures (multiple render targets): each
// particle's force from the positions and velocities before the substep
// (mass_spring/forces.glsl), then
//   v' = v + h f / m,   x' = x + h v (explicit) or x + h v' (semi-implicit)
// as opencloth::IntegrateExplicitEuler and IntegrateSemiImplicitEuler; a
// pinned particle stops, follows the mouse or moves as the scene holds it.
// Then the obstacles (collision/respond.glsl). Strain limiting follows in
// implicit_euler/strain_limit.frag's passes. opencloth::GridExplicitEuler is
// the same on the CPU. Compiled with SELF_CONTACTS (#96, OGC's contact
// model): f has the particle's contacts with the cloth itself, capped for
// the explicit step (collision/ogc_implicit.glsl's OGC_FORCE).
uniform sampler2D x_tex, v_tex, pin_tex;	// pin_tex: r 1 pinned, g the mass
uniform float h;
uniform int semi_implicit;
#include "common/grid.glsl"
#include "common/drag.glsl"
#include "mass_spring/forces.glsl"
#ifdef SELF_CONTACTS
#define OGC_FORCE
#include "collision/ogc_implicit.glsl"
#endif
#include "collision/held.glsl"
#include "collision/respond.glsl"
layout(location = 0) out vec4 x_out;
layout(location = 1) out vec4 v_out;
vec3 velocity(ivec2 n) { return texelFetch(v_tex, n, 0).xyz; }
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz, v = texelFetch(v_tex, c, 0).xyz;
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	if (pin.r > 0.5) {
		v = vec3(0.0);
		if (c == drag_texel)
			x = drag_target;		// a pinned particle follows the mouse
		else
			held_at(c, x);			// a held one moves as the scene says
	} else {
		float m = pin.g;
		vec3 f = spring_force(c, layer_rows(c), x, v, m);
#ifdef SELF_CONTACTS
		int count;
		f += ogc_force(c.y * grid.x + c.x, m, count);
#endif
		vec3 next_v = v + f * (h / m);
		x += h * (semi_implicit != 0 ? next_v : v);
		v = next_v;
	}
	respond(x, v, h);
	x_out = vec4(x, 1.0);
	v_out = vec4(v, 0.0);
}
