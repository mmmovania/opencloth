// Last modified: 26 December 2026
// shaders/meshless/velocity.frag: GPU Meshless FEM (#81), leapfrog's
// velocity v' = v + h/2 (a0 + a1) (a1 from the forces at x'), then the
// obstacles (collision/respond.glsl: pushed out, the velocity into the
// surface stops, along it the scene's friction), as
// opencloth::ListMeshlessFem; pinned particles stay. Two outputs: x, v.
#include "collision/respond.glsl"
uniform sampler2D x_tex, v_tex, a0_tex, a1_tex, pin_tex;
uniform float h;
layout(location = 0) out vec4 x_out;
layout(location = 1) out vec4 v_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz, v = texelFetch(v_tex, c, 0).xyz;
	if (texelFetch(pin_tex, c, 0).r < 0.5) {
		v = v + (texelFetch(a0_tex, c, 0).xyz + texelFetch(a1_tex, c, 0).xyz) * (h * 0.5);
		respond(x, v, h);
	}
	x_out = vec4(x, 0.0);
	v_out = vec4(v, 0.0);
}
