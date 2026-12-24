// Last modified: 24 December 2026
// shaders/imex/forces.frag: GPU IMEX, 1. the forces at the substep's start
// (mass_spring/forces.glsl: gravity, air drag, the 12 springs, the mouse;
// the host sets kd 0 when the springs' damping is applied exactly, in
// imex/damping.frag), into b, the right-hand side of the filter A y = f; 0
// for a pinned particle. Output 1: (m x, m), summed for the corrector's
// centre of mass. opencloth::GridImex is the same on the CPU.
uniform sampler2D x_tex, v_tex, pin_tex;	// pin_tex: r 1 pinned, g the mass
#include "common/grid.glsl"
#include "mass_spring/forces.glsl"
layout(location = 0) out vec4 b_out;
layout(location = 1) out vec4 mass_out;
vec3 velocity(ivec2 n) { return texelFetch(v_tex, n, 0).xyz; }
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	vec3 f = vec3(0.0);
	if (pin.r < 0.5)
		f = spring_force(c, layer_rows(c), x, texelFetch(v_tex, c, 0).xyz, pin.g);
	b_out = vec4(f, 0.0);
	mass_out = vec4(pin.g * x, pin.g);
}
