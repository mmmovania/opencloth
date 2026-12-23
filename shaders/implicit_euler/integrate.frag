// Last modified: 23 December 2026
// shaders/implicit_euler/integrate.frag: GPU Implicit Euler, the positions and the obstacles
// (collision/obstacles.glsl)
// 5. x' = x + h v', then the obstacles (gpu_obstacles.h): pushed out; the
// velocity into the surface stops, and along it Coulomb's law relative to the
// surface (the contact scenes) or the 0.1 demo's model (kept at 1 - friction)
uniform sampler2D x_tex, v_tex, pin_tex;
uniform float h;
uniform ivec2 drag_texel;
uniform vec3 drag_target;
#include "collision/held.glsl"
#include "collision/obstacles.glsl"
layout(location = 0) out vec4 x_out;
layout(location = 1) out vec4 v_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz, v = texelFetch(v_tex, c, 0).xyz;
	if (texelFetch(pin_tex, c, 0).r > 0.5) {
		v = vec3(0.0);
		if (c == drag_texel)
			x = drag_target;		// a pinned particle follows the mouse
		else
			held_at(c, x);			// a held one moves as the scene says
	} else {
		x += h * v;
	}
	float mu;
	vec3 surface, pushed = push_out(x, surface, mu);
	vec3 push = pushed - x;
	if (dot(push, push) > 0.0) {
		vec3 n = normalize(push);
		if (coulomb != 0) {
			vec3 rel = v - surface;
			float vn = dot(rel, n);
			vec3 along = rel - vn * n;
			float l = length(along), most = mu * (max(-vn, 0.0) + length(push) / h);
			along *= l <= most ? 0.0 : 1.0 - most / l;
			v = surface + along + max(vn, 0.0) * n;
		} else {
			float vn = dot(v, n);
			v = (1.0 - friction) * (v - vn * n) + max(vn, 0.0) * n;
		}
	}
	x_out = vec4(pushed, 1.0);
	v_out = vec4(v, 0.0);
}
