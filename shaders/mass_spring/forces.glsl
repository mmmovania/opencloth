// Last modified: 24 December 2026
// shaders/mass_spring/forces.glsl: the force on one particle of the
// mass-spring cloth, as opencloth::ComputeForces sums it on the CPU (the 0.1
// demos' ComputeForces): m (gravity + damping v), each of its 12 springs on
// the grid (common/grid.glsl; Hooke's ks (l - rest) and the damping kd along
// the spring, kd negative = damping) and the mouse spring, its force
// limited. Each particle sums its own (the point-centric layout of Georgii
// et al. 2005), so a pass needs no scatter. Included by the mass-spring
// passes (Verlet, explicit and semi-implicit Euler); x_tex holds the
// positions, and the including shader defines (after including this)
//   vec3 velocity(ivec2 n);
// the velocity of particle n: Verlet's (x - x_prev) / h, or a velocity texture.
uniform vec3 rest, ks, kd;		// structural, shear, bending; kd negative = damping
uniform vec3 gravity;
uniform float damping;			// air drag per kg (1/s, negative = drag)
uniform vec3 mouse;				// the mouse spring: ks, kd, max force
#include "common/drag.glsl"
vec3 velocity(ivec2 n);

// the force on the free particle at c (c's layer 'rows'), at x moving at v, of mass m
vec3 spring_force(ivec2 c, ivec2 rows, vec3 x, vec3 v, float m) {
	vec3 f = m * (gravity + damping * v);
	for (int k = 0; k < 12; k++) {
		ivec2 n = c + kNeighbours[k].xy;
		int kind = kNeighbours[k].z;
		if (off_layer(rows, n))
			continue;
		vec3 xj = texelFetch(x_tex, n, 0).xyz;
		vec3 vj = velocity(n);
		vec3 d = x - xj;
		float l = length(d);
		if (l == 0.0)
			continue;
		float s = -ks[kind] * (l - rest[kind]) + kd[kind] * (dot(v - vj, d) / l);
		f += (s / l) * d;
	}
	if (c == drag_texel) {		// the mouse spring, its force limited
		vec3 d = x - drag_target;
		float l = length(d);
		if (l > 1e-6) {
			vec3 dir = d / l;
			f += (-mouse.x * min(l, mouse.z / mouse.x) + mouse.y * dot(v, dir)) * dir;
		}
	}
	return f;
}
