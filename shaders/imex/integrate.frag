// Last modified: 31 December 2026
// shaders/imex/integrate.frag: GPU IMEX, 5. the velocities and positions:
// v' = v + h y - w x (x - x_g) (the filtered force per kg y, the corrector's
// rotation w about x_g from rot_tex, imex/rotation.frag; w 0 when
// 'correct' is 0), x' = x + h v'; a pinned particle stops, follows the mouse
// or moves as the scene holds it; then the obstacles (collision/respond.glsl)
// Compiled with SELF_CONTACTS (#96, OGC's contact model): before x' the
// particle's contacts with the cloth itself on its own block (collision/
// ogc_implicit.glsl's OGC_LOCAL, at x and the velocities before, v_tex):
// (m I + h^2 D) v'' = m v' + h f_c - h^2 off, solved by common/solve3.glsl
// (a scaled Cholesky; #98: inverse() zeroed the velocities on NVIDIA).
uniform sampler2D x_tex, v_tex, y_tex, pin_tex, rot_tex;
uniform float h;
uniform int correct;
#ifdef SELF_CONTACTS
#define OGC_LOCAL
#include "collision/ogc_implicit.glsl"
#include "common/solve3.glsl"
#endif
#include "common/drag.glsl"
#include "collision/held.glsl"
#include "collision/respond.glsl"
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
		v += h * texelFetch(y_tex, c, 0).xyz;
		if (correct != 0)
			v -= cross(texelFetch(rot_tex, ivec2(0, 0), 0).xyz, x - texelFetch(rot_tex, ivec2(1, 0), 0).xyz);
#ifdef SELF_CONTACTS
		vec3 f, off;
		mat3 D;
		if (ogc_local(c.y * textureSize(x_tex, 0).x + c.x, f, D, off) > 0) {
			float m = texelFetch(pin_tex, c, 0).g;
			v = solve_spd3(mat3(m) + (h * h) * D, m * v + h * f - (h * h) * off, v);
		}
#endif
		x += h * v;
	}
	respond(x, v, h);
	x_out = vec4(x, 1.0);
	v_out = vec4(v, 0.0);
}
