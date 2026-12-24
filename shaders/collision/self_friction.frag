// Last modified: 24 December 2026
// shaders/collision/self_friction.frag: Coulomb friction between the
// cloth's layers (#76), after the pushes apart, as
// opencloth::SelfCollision::ApplyGatheredFriction (core/src/ccd.cpp) in its
// Jacobi form: each contact (the search's, self_gather.frag) takes back its pair's
// sliding since the step's start (start_tex), relative and along the
// contact, by at most 'friction' times how far it was pressed (the
// deeper of how far inside the thickness it was gathered and how far the
// pushes have moved it apart since, at most a thickness), shared in
// proportion to w[k] / m[k]; the particle takes the mean.
uniform sampler2D x_tex, pin_tex;	// pin_tex: r 1 pinned, g the mass
uniform float friction;
#include "collision/self_contacts.glsl"
layout(location = 0) out vec4 frag;

float inv_mass(int k) {
	int w = textureSize(pin_tex, 0).x;
	vec2 pm = texelFetch(pin_tex, ivec2(k % w, k / w), 0).rg;
	return pm.r > 0.5 || pm.g <= 0.0 ? 0.0 : 1.0 / pm.g;
}
vec3 position(int k) { int w = textureSize(x_tex, 0).x; return texelFetch(x_tex, ivec2(k % w, k / w), 0).xyz; }
vec3 moved(int k) { int w = textureSize(x_tex, 0).x; ivec2 t = ivec2(k % w, k / w); return texelFetch(x_tex, t, 0).xyz - texelFetch(start_tex, t, 0).xyz; }

vec3 sum = vec3(0.0);
float count = 0.0, own_inv_mass = 0.0;
void use(ivec4 i, vec4 w, vec3 n, float distance, float share) {
	float separation = w.x * dot(n, position(i.x)) + w.y * dot(n, position(i.y)) + w.z * dot(n, position(i.z)) + w.w * dot(n, position(i.w));
	float pushed = distance < thickness ? thickness - distance : 0.0;
	float pressed = min(max(separation - distance, 0.0), thickness);
	float most = friction * max(pressed, pushed);
	if (most <= 0.0) return;
	float denom = w.x * w.x * inv_mass(i.x) + w.y * w.y * inv_mass(i.y) + w.z * w.z * inv_mass(i.z) + w.w * w.w * inv_mass(i.w);
	if (denom <= 1e-12) return;
	vec3 slide = w.x * moved(i.x) + w.y * moved(i.y) + w.z * moved(i.z) + w.w * moved(i.w);
	slide -= dot(slide, n) * n;		// the relative motion along the contact
	float len = length(slide), take = min(len, most);
	if (take <= 0.0) return;
	sum += (share * own_inv_mass * (-take / (len * denom))) * slide;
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
	frag = vec4(x, here.w);
}
