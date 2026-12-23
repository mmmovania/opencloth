// Last modified: 23 December 2026
// shaders/linear_algebra/cg_start.frag: the conjugate gradients' start (GPU Implicit
// Euler's; any GPU method with a linear system)
// 2. the start: x = v (0 if pinned), r = b - A v, p = r
uniform sampler2D b_tex, u_tex, v_tex, pin_tex;
layout(location = 0) out vec4 x_out;
layout(location = 1) out vec4 r_out;
layout(location = 2) out vec4 p_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	bool pinned = texelFetch(pin_tex, c, 0).r > 0.5;
	vec3 r = texelFetch(b_tex, c, 0).xyz - texelFetch(u_tex, c, 0).xyz;
	x_out = vec4(pinned ? vec3(0.0) : texelFetch(v_tex, c, 0).xyz, 0.0);
	r_out = vec4(r, 0.0);
	p_out = vec4(r, 0.0);
}
