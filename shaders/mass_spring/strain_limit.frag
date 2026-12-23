// Last modified: 23 December 2026
// shaders/mass_spring/strain_limit.frag: GPU Mass Spring Verlet, pass 2: strain limiting and the colliders
// mass-spring 2. strain limiting (x_prev moves with x), then the colliders:
// pushed out, the velocity loses its part into the surface and 'friction' of
// the rest. Writes the positions and the previous positions.
uniform sampler2D x_tex, prev_tex, pin_tex;
uniform int side;
uniform vec3 rest;
uniform float max_stretch;		// 0: no strain limiting
uniform float friction;
uniform mat4 ellipsoid, ellipsoid_inverse;
uniform float radius;
layout(location = 0) out vec4 frag;
layout(location = 1) out vec4 frag_prev;
const ivec3 kNeighbours[8] = ivec3[8](
	ivec3(1, 0, 0), ivec3(0, -1, 0), ivec3(-1, 0, 0), ivec3(0, 1, 0),
	ivec3(1, -1, 1), ivec3(-1, -1, 1), ivec3(-1, 1, 1), ivec3(1, 1, 1));
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	vec3 x_prev = texelFetch(prev_tex, c, 0).xyz;
	if (max_stretch > 0.0 && texelFetch(pin_tex, c, 0).r < 0.5) {
		vec3 correction = vec3(0.0);
		float stretched = 0.0;
		for (int k = 0; k < 8; k++) {
			ivec2 n = c + kNeighbours[k].xy;
			if (any(lessThan(n, ivec2(0))) || any(greaterThanEqual(n, ivec2(side))))
				continue;
			vec3 d = texelFetch(x_tex, n, 0).xyz - x;
			float l = length(d), limit = max_stretch * rest[kNeighbours[k].z];
			if (l > limit) {
				float share = texelFetch(pin_tex, n, 0).r > 0.5 ? 1.0 : 0.5;
				correction += (share * (l - limit) / l) * d;
				stretched += 1.0;
			}
		}
		if (stretched > 0.0) {
			x += correction / stretched;
			x_prev += correction / stretched;
		}
	}
	// the ground, then the ellipsoid
	vec3 pushed = x;
	pushed.y = max(pushed.y, 0.0);
	vec3 local = (ellipsoid_inverse * vec4(pushed, 1.0)).xyz;
	float dist = length(local);
	if (dist < radius && dist > 0.0)
		pushed += (ellipsoid * vec4(local * ((radius - dist) / dist), 0.0)).xyz;
	vec3 push = pushed - x;
	if (dot(push, push) > 0.0) {
		vec3 n = normalize(push), v = x - x_prev;
		float vn = dot(v, n);
		vec3 kept = (1.0 - friction) * (v - vn * n) + max(vn, 0.0) * n;
		x_prev = pushed - kept;
	}
	frag = vec4(pushed, 1.0);
	frag_prev = vec4(x_prev, 1.0);
}
