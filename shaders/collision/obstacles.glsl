// Last modified: 23 December 2026
// shaders/collision/obstacles.glsl: what the GPU methods collide with (#75),
// included by their passes:
//   - the ground, at y = ground_y
//   - the ellipsoid of the 0.1 scene (its transform and radius, the margin in it)
//   - a sphere, spinning about the vertical through its centre at
//     sphere_spin rad/s (contact scenes 1, 2 and 5): its surface's velocity is
//     what the friction drags the cloth towards
//   - a distance field in a 3D texture (collision/field3d.glsl): a mesh, here
//     the funnel of contact scene 4 as the unsigned distance to its open
//     surface, both sides solid
// The cloth keeps 'offset' off the ground, the sphere and the field (the
// contact scenes' 0.02 m; the 0.1 scene's 0, its margin in the ellipsoid's
// radius). 'coulomb' picks the friction: Coulomb's law (the contact scenes) or
// the 0.1 demos' model (the velocity along the surface kept at 1 - friction).
//   vec3 push_out(vec3 x, out vec3 surface, out float mu): x pushed out of
//       each obstacle in turn; 'surface' the velocity of the surface it was
//       pushed off, 'mu' its friction (the ground's own, ground_friction)
//   bool touching(vec3 x, float slack, out vec3 n, out vec3 surface, out float mu):
//       whether x is within offset + slack of an obstacle, its normal there,
//       the surface's velocity and the friction (for the friction after the pushes)
uniform int ground_on, ellipsoid_on, sphere_on, field_on;
uniform float ground_y, offset;
uniform float friction, ground_friction;	// the obstacles', the ground's
uniform mat4 ellipsoid, ellipsoid_inverse;
uniform float radius;				// the ellipsoid's, in its sphere space
uniform vec3 sphere_centre;
uniform float sphere_radius, sphere_spin;
uniform int coulomb;					// the friction: Coulomb's (1) or the 0.1 demos' (0)
#include "collision/field3d.glsl"
// the sphere's surface velocity at x: (0, spin, 0) x (x - centre)
vec3 sphere_velocity(vec3 x) { vec3 r = x - sphere_centre; return sphere_spin * vec3(r.z, 0.0, -r.x); }
vec3 push_out(vec3 x, out vec3 surface, out float mu) {
	surface = vec3(0.0);
	mu = friction;
	if (ground_on != 0 && x.y < ground_y + offset) { x.y = ground_y + offset; mu = ground_friction; }
	if (ellipsoid_on != 0) {
		vec3 local = (ellipsoid_inverse * vec4(x, 1.0)).xyz;
		float dist = length(local);
		if (dist < radius && dist > 0.0)
			x += (ellipsoid * vec4(local * ((radius - dist) / dist), 0.0)).xyz;
	}
	if (sphere_on != 0) {
		vec3 r = x - sphere_centre;
		float dist = length(r), keep = sphere_radius + offset;
		if (dist < keep && dist > 0.0) {
			x = sphere_centre + r * (keep / dist);
			surface = sphere_velocity(x);
			mu = friction;
		}
	}
	if (field_on != 0) {
		float d = field(x);
		if (d < offset) {
			x += (offset - d) * field_gradient(x);
			mu = friction;
		}
	}
	return x;
}
bool touching(vec3 x, float slack, out vec3 n, out vec3 surface, out float mu) {
	n = vec3(0.0);
	surface = vec3(0.0);
	mu = 0.0;
	bool touch = false;
	if (ground_on != 0 && x.y <= ground_y + offset + slack) { n += vec3(0.0, 1.0, 0.0); mu = ground_friction; touch = true; }
	if (ellipsoid_on != 0) {
		vec3 local = (ellipsoid_inverse * vec4(x, 1.0)).xyz;
		float dist = length(local);
		if (dist < radius * (1.0 + 1e-3) + slack && dist > 0.0) {
			// the normal: the gradient of |local|, back in world space
			n += normalize((transpose(ellipsoid_inverse) * vec4(local / dist, 0.0)).xyz);
			mu = max(mu, friction);
			touch = true;
		}
	}
	if (sphere_on != 0) {
		vec3 r = x - sphere_centre;
		float dist = length(r);
		if (dist <= sphere_radius + offset + slack && dist > 0.0) { n += r / dist; surface = sphere_velocity(x); mu = max(mu, friction); touch = true; }
	}
	if (field_on != 0 && field(x) <= offset + slack) { n += field_gradient(x); mu = max(mu, friction); touch = true; }
	if (touch) n = normalize(n);
	return touch;
}
