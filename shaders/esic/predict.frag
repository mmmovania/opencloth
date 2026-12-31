// Last modified: 31 December 2026
// shaders/esic/predict.frag: GPU ESIC, the positions before the projection,
// x_0 = x + h v~ (v_tex: the soft springs' implicit step); a pinned particle
// stays, or is where the mouse drags it
uniform sampler2D x_tex, v_tex, pin_tex;
uniform float h;
#include "common/drag.glsl"
layout(location = 0) out vec4 x_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	if (texelFetch(pin_tex, c, 0).r > 0.5)
		x_out = vec4(c == drag_texel ? drag_target : x, 1.0);
	else
		x_out = vec4(x + h * texelFetch(v_tex, c, 0).xyz, 1.0);
}
