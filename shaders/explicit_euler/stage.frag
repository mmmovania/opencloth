// Last modified: 29 December 2026
// shaders/explicit_euler/stage.frag: one stage of GPU Midpoint (RK2) and GPU
// Runge-Kutta (RK4), as opencloth::IntegrateMidpoint and IntegrateRK4 take
// them. The stage's slope at the state (x_tex, v_tex) being evaluated is
//   k = (v, f / m)       f: the particle's force there (mass_spring/forces.glsl)
// and each pass writes, for every particle,
//   the next state to evaluate     x0 + ch k      (outputs 0, 1)
//   the running sum                base + w k     (outputs 2, 3)
// where (x0, v0) is the state at the substep's start and base is the last
// stage's sum (read_sum) or (x0, v0). The last stage writes base + w k, the
// new state, through the obstacles (collision/respond.glsl) to outputs 0, 1.
// The host sets ch and w for each stage:
//   midpoint   ch h/2, then the last with w h (no sum: x0 + h k_mid)
//   RK4        ch h/2, h/2, h and w h/6, h/3, h/3, then the last with w h/6
// Compiled with SELF_CONTACTS (#96, OGC's contact model): f has the
// particle's contacts with the cloth itself at the stage's state, capped
// for the explicit step (collision/ogc_implicit.glsl's OGC_FORCE; h the
// substep).
// (RK4's sum starts from x0 so that the last stage reads 5 textures: the sum
// of the weighted slopes in another order than the CPU's, rounding only).
// A pinned particle's slope is 0, so it stays where it started, at rest; at
// the last stage it follows the mouse or moves as the scene holds it, as in
// explicit_euler/step.frag. Strain limiting follows in
// implicit_euler/strain_limit.frag's passes, as for GPU Explicit Euler.
// opencloth::GridExplicitEuler is the same on the CPU.
uniform sampler2D x_tex, v_tex;			// the state this stage evaluates
uniform sampler2D x0_tex, v0_tex;		// the state at the substep's start
uniform sampler2D sx_tex, sv_tex;		// the running sum (read_sum)
uniform sampler2D pin_tex;				// r 1 pinned, g the mass
uniform float h, ch, w;
uniform int read_sum, last;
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
layout(location = 2) out vec4 sx_out;
layout(location = 3) out vec4 sv_out;
vec3 velocity(ivec2 n) { return texelFetch(v_tex, n, 0).xyz; }
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	// the slope k = (kx, kv) at the evaluated state; 0 for a pinned particle
	vec3 kx = vec3(0.0), kv = vec3(0.0);
	if (pin.r < 0.5) {
		vec3 x = texelFetch(x_tex, c, 0).xyz;
		kx = texelFetch(v_tex, c, 0).xyz;
		vec3 f = spring_force(c, layer_rows(c), x, kx, pin.g);
#ifdef SELF_CONTACTS
		int count;
		f += ogc_force(c.y * grid.x + c.x, pin.g, count);
#endif
		kv = f / pin.g;
	}
	vec3 bx, bv;		// base: the running sum, or the state at the start
	if (read_sum != 0) {
		bx = texelFetch(sx_tex, c, 0).xyz;
		bv = texelFetch(sv_tex, c, 0).xyz;
	} else {
		bx = texelFetch(x0_tex, c, 0).xyz;
		bv = texelFetch(v0_tex, c, 0).xyz;
	}
	if (last != 0) {
		vec3 x = bx + w * kx, v = bv + w * kv;
		if (pin.r > 0.5) {
			v = vec3(0.0);
			if (c == drag_texel)
				x = drag_target;		// a pinned particle follows the mouse
			else
				held_at(c, x);			// a held one moves as the scene says
		}
		respond(x, v, h);
		x_out = vec4(x, 1.0);
		v_out = vec4(v, 0.0);
		return;
	}
	vec3 x0 = texelFetch(x0_tex, c, 0).xyz, v0 = texelFetch(v0_tex, c, 0).xyz;
	x_out = vec4(x0 + ch * kx, 1.0);
	v_out = vec4(v0 + ch * kv, 0.0);
	sx_out = vec4(bx + w * kx, 1.0);
	sv_out = vec4(bv + w * kv, 0.0);
}
