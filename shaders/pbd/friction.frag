// Last modified: 23 December 2026
// shaders/pbd/friction.frag: GPU PBD, pass 2b (the contact scenes): Coulomb friction with
// the obstacles, after the constraint passes
// 2b. Coulomb friction with the obstacles (the contact scenes), after the
// constraint passes: a particle touching one may slide along it, relative to
// its surface, by what it moved since the substep's start less friction x the
// pushes out of it over the passes (w), and stops if that is less
uniform sampler2D x_tex, prev_tex, pin_tex;
uniform float h, slack;
#include "collision/obstacles.glsl"
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 here = texelFetch(x_tex, c, 0);
	vec3 x = here.xyz, n, surface;
	float mu;
	if (texelFetch(pin_tex, c, 0).r < 0.5 && here.w > 0.0 && touching(x, slack, n, surface, mu)) {
		vec3 d = (x - texelFetch(prev_tex, c, 0).xyz) - surface * h;
		vec3 along = d - dot(d, n) * n;
		float l = length(along), most = mu * here.w;
		x -= l <= most ? along : along * (most / l);
	}
	frag = vec4(x, here.w);
}
