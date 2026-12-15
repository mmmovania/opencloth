// Last modified: 15 December 2026
// opencloth/interaction.h: picking a particle and dragging it with the mouse.
//
// The demos turn the mouse position into a point in the world (with
// gluUnProject and the depth under the cursor, which needs OpenGL and the
// camera, so that part stays in the demos). From that point on it is all here:
//
//   PickParticle        the particle nearest to the point, within a radius
//   MouseSpring         a damped spring from the particle to the mouse,
//                       for force-based solvers (mass-spring, FEM)
//   ProjectToTarget     the same as a zero-length constraint, for PBD
//   MoveTowards         a kinematic drag: the particle follows the mouse at a
//                       limited speed (the self-collision demos)
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/vec3.h"

namespace opencloth {

// The particle nearest to 'point' that is closer than 'radius', or -1 if
// there is none.
int PickParticle(const ParticleData& particles, const Vec3& point, Real radius);

// The same for n positions stored together (array of structures), particle i
// at positions[i*stride], [i*stride+1] and [i*stride+2]: stride 3 for x, y, z
// and 4 for x, y, z, w as in a GPU buffer.
int PickParticle(const Real* positions, std::size_t stride, std::size_t n, const Vec3& point, Real radius);

// Picking along a ray from the camera through the mouse (origin, unit
// direction): of the particles closer than 'radius' to the ray and in front
// of the origin, the one nearest to the origin, or -1. The distance along the
// ray to it goes to *depth if depth is not null.
int PickParticleOnRay(const ParticleData& particles, const Vec3& origin, const Vec3& direction,
                      Real radius, Real* depth = nullptr);

// A spring of rest length 0 from the dragged particle to the mouse.
//   ks          stiffness (N/m)
//   kd          damping along the spring (N s/m, negative = damping)
//   max_force   limit of the elastic force (N): a huge pull on one light
//               particle makes explicit integration blow up
struct MouseSpring {
	Real ks = Real(200.0);
	Real kd = -Real(1.0);
	Real max_force = Real(100.0);

	// force on the particle at x moving with velocity v, the mouse at target
	Vec3 Force(const Vec3& x, const Vec3& v, const Vec3& target) const {
		const Vec3 d = x - target;
		const Real len = Length(d);
		if (len < Real(1e-6))
			return Vec3(0, 0, 0);
		const Vec3 dir = d / len;
		Real stretch = len;
		if (stretch > max_force / ks)
			stretch = max_force / ks;
		return (-ks * stretch + kd * Dot(v, dir)) * dir;
	}
};

// PBD: moves x towards target as a distance constraint of length 'rest' with
// stiffness k (0..1), the target end held still. False if x is (nearly) on
// the target already.
inline bool ProjectToTarget(Vec3& x, const Vec3& target, Real rest, Real k, Real epsilon = Real(0.0000001)) {
	const Vec3 dir = x - target;
	const Real len = Length(dir);
	if (len <= epsilon)
		return false;
	x -= (len - rest) * (dir / len) * k;
	return true;
}

// x moved towards target by at most max_step
inline Vec3 MoveTowards(const Vec3& x, const Vec3& target, Real max_step) {
	Vec3 d = target - x;
	const Real len = Length(d);
	if (len > max_step)
		d *= max_step / len;
	return x + d;
}

}	// namespace opencloth
