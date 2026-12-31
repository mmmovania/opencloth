// Last modified: 31 December 2026
// shaders/esic/velocity.frag: GPU ESIC, the velocities the projection gives,
// v = (x_j - x) / h (xj_tex the projected positions, x_tex those at the
// step's start); 0 for a pinned particle. implicit_euler/integrate.frag then
// takes x + h v (x_j) and the obstacles
uniform sampler2D x_tex, xj_tex, pin_tex;
uniform float h;
layout(location = 0) out vec4 v_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	bool pinned = texelFetch(pin_tex, c, 0).r > 0.5;
	v_out = vec4(pinned ? vec3(0.0) : (texelFetch(xj_tex, c, 0).xyz - texelFetch(x_tex, c, 0).xyz) / h, 0.0);
}
