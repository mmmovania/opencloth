// Last modified: 29 December 2026
// shaders/collision/self_velocity.frag: one of the force-based methods'
// self-collision sweeps (#76), after a substep's solver, as
// opencloth::CollisionPass::ApplyVelocities (Bridson, Fedkiw and Anderson
// 2002; already Jacobi on the CPU): each pair gathered ahead
// (self_gather.frag's codes, the pairs within twice the thickness where the
// velocities would take them) where it is now (now_tex, its side from the
// substep's start, from_tex; self_contacts.glsl's evaluate_now): if closer
// than the thickness, it should end at the thickness (one that started
// inside comes out over separation_time), so its approach along the normal
// stops, inelastic, its sliding slowed by Coulomb friction ('friction' x the
// change), the velocity change and the matching move shared in proportion to
// w[k] / m[k]; the particle takes the mean over its pairs of both. Writes the
// positions (0) and the velocities (1); the caller runs it 'sweeps' times.
// The velocities: v_tex, or on the first of Verlet's sweeps (verlet_first)
// (x - prev) / h; on the last of Verlet's (verlet_last) output 1 is prev_tex
// instead (the web app's state keeps x and prev in one target: the
// velocities are dropped after the sweeps, as the CPU's CollideSelf with
// x_last drops them).
// The last sweep (limit) is the displacement limit: a particle moves at most
// max_speed h from the substep's start (from_tex) and its velocity is at
// most max_speed, so its path stays inside the box the hash's cell allows
// (gpu_self_collision.h's GatherAhead): what the search finds is all there
// is to find. In place of CCD; above any speed of the scenes.
// With 'bounded' the last sweep also keeps each particle within its own
// displacement bound (bound_tex's r; #95, Offset Geometric Contact,
// self_bound.frag) of where it was at the last gathering (start_tex): what
// it has moved since, over the substeps, as OGC measures from where it last
// found the bounds; a particle cut back gets the velocity of its move in
// the substep, (x - from) / h.
uniform sampler2D v_tex, prev_tex, pin_tex, bound_tex;	// pin_tex: r 1 pinned, g the mass
uniform float h, friction, separation_time, max_speed;
uniform int verlet_first, verlet_last, limit, bounded;
#include "collision/self_contacts.glsl"
layout(location = 0) out vec4 x_out;
layout(location = 1) out vec4 v_out;

float inv_mass(int k) {
	int w = textureSize(pin_tex, 0).x;
	vec2 pm = texelFetch(pin_tex, ivec2(k % w, k / w), 0).rg;
	return pm.r > 0.5 || pm.g <= 0.0 ? 0.0 : 1.0 / pm.g;
}
vec3 velocity(int k) {
	return verlet_first != 0 ? (particle(now_tex, k) - particle(prev_tex, k)) / h : particle(v_tex, k);
}

vec3 dv_sum = vec3(0.0), dx_sum = vec3(0.0);
float hits = 0.0, own_inv_mass = 0.0;
void use(ivec4 i, vec4 w, vec3 n, float distance, float share) {
	float end = distance;
	if (end >= thickness) return;
	// where it was along the normal at the substep's start, its relative velocity
	vec3 rel0 = w.x * particle(from_tex, i.x) + w.y * particle(from_tex, i.y) + w.z * particle(from_tex, i.z) + w.w * particle(from_tex, i.w);
	vec3 u = w.x * velocity(i.x) + w.y * velocity(i.y) + w.z * velocity(i.z) + w.w * velocity(i.w);
	float denom = w.x * w.x * inv_mass(i.x) + w.y * w.y * inv_mass(i.y) + w.z * w.z * inv_mass(i.z) + w.w * w.w * inv_mass(i.w);
	if (denom <= 1e-12) return;
	float start = dot(n, rel0), un = dot(n, u);
	float goal = start >= thickness ? thickness : start + (thickness - start) * min(1.0, h / separation_time);
	if (end >= goal) return;
	float dun = max(0.0, (goal - start) / h - un);
	vec3 dv = dun * n;
	vec3 slide = u - un * n;
	float s = length(slide), most = friction * dun;
	if (s > 0.0 && most > 0.0) dv -= (s <= most ? 1.0 : most / s) * slide;
	float k = share * own_inv_mass;
	if (k == 0.0) return;
	dv_sum += k * (dv / denom);
	dx_sum += k * ((goal - end) / denom) * n;
	hits += 1.0;
}

void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int p = c.y * textureSize(now_tex, 0).x + c.x;
	vec4 here = texelFetch(now_tex, c, 0);
	vec3 x = here.xyz, v = velocity(p);
	own_inv_mass = inv_mass(p);
	if (own_inv_mass > 0.0) {
		gathered_contacts(p);
		if (hits > 0.0) {
			v += dv_sum / hits;
			x += dx_sum / hits;
		}
		if (limit != 0) {
			vec3 from = particle(from_tex, p), d = x - from;
			float l = length(d), most = max_speed * h, s = length(v);
			if (l > most) x = from + (most / l) * d;
			if (bounded != 0) {
				vec3 at = particle(start_tex, p), e = x - at;
				float le = length(e), b = texelFetch(bound_tex, c, 0).r;
				if (le > b) {
					x = at + (b / le) * e;
					v = (x - from) / h;
					s = length(v);
				}
			}
			if (s > max_speed) v *= max_speed / s;
		}
	}
	x_out = vec4(x, here.w);
	v_out = verlet_last != 0 ? texelFetch(prev_tex, c, 0) : vec4(v, 0.0);
}
