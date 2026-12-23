// Last modified: 23 December 2026
// shaders/implicit_euler/integrate.frag: GPU Implicit Euler, the positions and the colliders
// 5. x' = x + h v', then the ground and the ellipsoid: pushed out, the
// velocity loses its part into the surface and 'friction' of the rest
uniform sampler2D x_tex, v_tex, pin_tex;
uniform float h, friction;
uniform ivec2 drag_texel;
uniform vec3 drag_target;
uniform mat4 ellipsoid, ellipsoid_inverse;
uniform float radius;
layout(location = 0) out vec4 x_out;
layout(location = 1) out vec4 v_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz, v = texelFetch(v_tex, c, 0).xyz;
	if (texelFetch(pin_tex, c, 0).r > 0.5) {
		v = vec3(0.0);
		if (c == drag_texel)
			x = drag_target;		// a pinned particle follows the mouse
	} else {
		x += h * v;
	}
	vec3 pushed = x;
	pushed.y = max(pushed.y, 0.0);
	vec3 local = (ellipsoid_inverse * vec4(pushed, 1.0)).xyz;
	float dist = length(local);
	if (dist < radius && dist > 0.0)
		pushed += (ellipsoid * vec4(local * ((radius - dist) / dist), 0.0)).xyz;
	vec3 push = pushed - x;
	if (dot(push, push) > 0.0) {
		vec3 n = normalize(push);
		float vn = dot(v, n);
		v = (1.0 - friction) * (v - vn * n) + max(vn, 0.0) * n;
	}
	x_out = vec4(pushed, 1.0);
	v_out = vec4(v, 0.0);
}
