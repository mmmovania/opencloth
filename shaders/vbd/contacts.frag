// Last modified: 24 December 2026
// shaders/vbd/contacts.frag: GPU VBD, once a substep: each particle's contact
// at y (VbdSolver's obstacle contacts, as opencloth::GridVbd finds them): y
// pushed out of the obstacles (collision/obstacles.glsl); if it moved, the
// plane through where it went with the normal along the push, the surface's
// friction and velocity. Three outputs: (target, 1 if a contact), (n, mu),
// (the surface's velocity).
#include "collision/obstacles.glsl"
uniform sampler2D y_tex;
layout(location = 0) out vec4 target_out;
layout(location = 1) out vec4 normal_out;
layout(location = 2) out vec4 velocity_out;
void main() {
	vec3 y = texelFetch(y_tex, ivec2(gl_FragCoord.xy), 0).xyz, surface;
	float mu;
	vec3 pushed = push_out(y, surface, mu), d = pushed - y;
	float l = length(d);
	target_out = vec4(pushed, l > 0.0 ? 1.0 : 0.0);
	normal_out = vec4(l > 0.0 ? d / l : vec3(0.0, 1.0, 0.0), mu);
	velocity_out = vec4(surface, 0.0);
}
