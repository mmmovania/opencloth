// Last modified: 24 December 2026
// shaders/collision/self_push.frag: one of the self-collision's pushes apart
// (#76), as opencloth::SelfCollision::ApplyGathered (core/src/ccd.cpp) in
// its Jacobi form: every contact the particle is in (the search's codes,
// self_gather.frag; self_contacts.glsl)
// asks, from the positions now, for the pair at 1.01 thickness along its
// normal, shared in proportion to w[k] / m[k] (ApplyContactPosition, each
// particle's part at most 'max_correction'); the particle takes the mean of
// what its contacts ask. Then the obstacles keep it out
// (collision/obstacles.glsl), as the CPU keeps the step's obstacle contacts
// after each push, w adding up those pushes (the obstacles' friction goes
// with them). The caller runs it 'iterations' times.
uniform sampler2D x_tex, pin_tex;	// pin_tex: r 1 pinned, g the mass
uniform float max_correction;
#include "collision/obstacles.glsl"
#include "collision/self_contacts.glsl"
layout(location = 0) out vec4 frag;

float inv_mass(int k) {
	int w = textureSize(pin_tex, 0).x;
	vec2 pm = texelFetch(pin_tex, ivec2(k % w, k / w), 0).rg;
	return pm.r > 0.5 || pm.g <= 0.0 ? 0.0 : 1.0 / pm.g;
}
vec3 position(int k) { int w = textureSize(x_tex, 0).x; return texelFetch(x_tex, ivec2(k % w, k / w), 0).xyz; }

vec3 sum = vec3(0.0);
float count = 0.0, own_inv_mass = 0.0;
void use(ivec4 i, vec4 w, vec3 n, float distance, float share) {
	float separation = w.x * dot(n, position(i.x)) + w.y * dot(n, position(i.y)) + w.z * dot(n, position(i.z)) + w.w * dot(n, position(i.w));
	float denom = w.x * w.x * inv_mass(i.x) + w.y * w.y * inv_mass(i.y) + w.z * w.z * inv_mass(i.z) + w.w * w.w * inv_mass(i.w);
	// aim a little beyond the thickness, so that rounding does not report it again
	float delta = 1.01 * thickness - separation;
	if (delta <= 0.0 || denom <= 1e-12) return;
	sum += clamp(delta / denom * share * own_inv_mass, -max_correction, max_correction) * n;
	count += 1.0;
}

void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 here = texelFetch(x_tex, c, 0);
	int p = c.y * textureSize(x_tex, 0).x + c.x;
	own_inv_mass = inv_mass(p);
	vec3 x = here.xyz;
	if (own_inv_mass > 0.0) {
		gathered_contacts(p);
		if (count > 0.0) x += sum / count;
	}
	float mu;
	vec3 surface, kept = push_out(x, surface, mu);
	frag = vec4(kept, here.w + length(kept - x));
}
