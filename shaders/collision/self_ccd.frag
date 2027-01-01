// Last modified: 1 January 2027
// shaders/collision/self_ccd.frag: one pass of the self-collision's
// continuous collision detection (#92), as opencloth::SelfCollision::Resolve
// (core/src/ccd.cpp, step 1) in its Jacobi form: the search through the
// broad phase of the paths from the substep's start (start_tex) to the
// positions now (gather_tex), each pair tested along its path
// (self_contacts.glsl with CCD: collision/ccd.glsl) or where it ends; every
// contact asks, from the positions now, for the pair at 1.01 thickness along
// its normal (the side it started on), shared in proportion to w[k] / m[k]
// (ApplyContactPosition, each particle's part at most 'max_correction'), and
// the particle takes the mean of what its contacts ask. Then the obstacles
// keep it out (collision/obstacles.glsl). The caller runs it twice, the
// broad phase built again before each (the CPU's 'passes'), after the
// method's own self-collision, when the displacement bounds are off (they
// keep the cloth from passing through itself already).
// With VELOCITY (the force-based methods) the second output is the velocity
// with the move added (v + dx / h), as the CPU's collision pass puts the
// positions' corrections into the velocities; with 'verlet' (the web app's
// Verlet, whose second texture holds the previous positions) it is kept.
uniform sampler2D pin_tex;	// pin_tex: r 1 pinned, g the mass
uniform float max_correction;
#ifdef VELOCITY
uniform sampler2D v_tex;
uniform float h;
uniform int verlet;
#endif
#include "collision/obstacles.glsl"
#include "collision/self_contacts.glsl"
layout(location = 0) out vec4 frag;
#ifdef VELOCITY
layout(location = 1) out vec4 frag_v;
#endif

float inv_mass(int k) {
	int w = textureSize(pin_tex, 0).x;
	vec2 pm = texelFetch(pin_tex, ivec2(k % w, k / w), 0).rg;
	return pm.r > 0.5 || pm.g <= 0.0 ? 0.0 : 1.0 / pm.g;
}

vec3 sum = vec3(0.0);
float count = 0.0, own_inv_mass = 0.0;
void use(ivec4 i, vec4 w, vec3 n, float distance, float share) {
	float denom = w.x * w.x * inv_mass(i.x) + w.y * w.y * inv_mass(i.y) + w.z * w.z * inv_mass(i.z) + w.w * w.w * inv_mass(i.w);
	// aim a little beyond the thickness, so that rounding does not report it again
	float delta = 1.01 * thickness - distance;
	if (delta <= 0.0 || denom <= 1e-12) return;
	sum += clamp(delta / denom * share * own_inv_mass, -max_correction, max_correction) * n;
	count += 1.0;
}

void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 here = texelFetch(gather_tex, c, 0);
	int p = c.y * textureSize(gather_tex, 0).x + c.x;
	own_inv_mass = inv_mass(p);
	vec3 x = here.xyz;
	if (own_inv_mass > 0.0) {
		contacts(p);
		if (count > 0.0) x += sum / count;
	}
	float mu;
	vec3 surface, kept = push_out(x, surface, mu);
	frag = vec4(kept, here.w + length(kept - x));
#ifdef VELOCITY
	vec4 v = texelFetch(v_tex, c, 0);
	frag_v = verlet != 0 ? v : vec4(v.xyz + (kept - here.xyz) / h, v.w);
#endif
}
