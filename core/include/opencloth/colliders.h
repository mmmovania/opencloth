// Last modified: 15 December 2026
// opencloth/colliders.h: the ground and the ellipsoid the demos' cloth falls
// onto. Both push particles out after a step (a discrete collision): the
// solver gets the new positions and decides what happens to the velocity
// (set it to zero, or reset the Verlet previous position).
//
// The collide functions work on three position arrays (structure of arrays).
// A callback, on_hit(i), is called for every particle that was pushed out.
#pragma once

#include "opencloth/vec3.h"
#include <cstddef>

namespace opencloth {

// ---------------------------------------------------------------- ground
// The plane y = height. A particle below it is put back on it. With friction
// f (0..1), the part of its motion along the ground in this step, measured
// from its position at the start of the step, is scaled by 1 - f.
struct Ground {
	Real height;
	Real friction;

	explicit Ground(Real height_ = Real(0.0), Real friction_ = Real(0.0)) : height(height_), friction(friction_) {}

	// one particle: p is its new position, start its position at the start of
	// the step (only needed with friction). True if it was below the ground.
	bool Collide(Vec3& p, const Vec3& start) const {
		if (!(p.y < height))
			return false;
		p.y = height;
		if (friction != Real(0.0)) {
			p.x = start.x + (p.x - start.x) * (Real(1.0) - friction);
			p.z = start.z + (p.z - start.z) * (Real(1.0) - friction);
		}
		return true;
	}
	bool Collide(Vec3& p) const { return Collide(p, p); }
};

// all n particles; the start arrays may be null when friction is 0
template <class OnHit>
void CollideGround(const Ground& g, Real* x, Real* y, Real* z,
                   const Real* sx, const Real* sy, const Real* sz, std::size_t n, OnHit on_hit) {
	for (std::size_t i = 0; i < n; i++) {
		if (!(y[i] < g.height))
			continue;
		Vec3 p(x[i], y[i], z[i]);
		const Vec3 start = sx ? Vec3(sx[i], sy[i], sz[i]) : p;
		g.Collide(p, start);
		x[i] = p.x; y[i] = p.y; z[i] = p.z;
		on_hit(i);
	}
}

// ---------------------------------------------------------------- ellipsoid
// A unit sphere seen through a transform: 'transform' maps the sphere's space
// to the world (an ellipsoid when it scales), 'inverse' back. A particle inside
// is pushed out along the direction from the sphere's centre, in the sphere's
// space, to the surface.
struct Ellipsoid {
	Mat4 transform;		// sphere space -> world
	Mat4 inverse;		// world -> sphere space
	Real radius = Real(1.0);	// radius in sphere space

	// one particle: pushes p out if it is inside. True if it was.
	bool Collide(Vec3& p) const {
		const Vec3 local = inverse.Transform(p, Real(1.0));	// the sphere's centre is the origin
		const Real distance = Length(local);
		if (!(distance < radius))
			return false;
		const Vec3 push = (radius - distance) * local / distance;	// to the surface, in sphere space
		p += transform.Transform(push, Real(0.0));
		return true;
	}

	// the outward unit normal of the ellipsoid's surface through p: the
	// direction from the centre in sphere space, through the inverse transpose
	Vec3 Normal(const Vec3& p) const {
		const Vec3 l = inverse.Transform(p, Real(1.0));
		const Real* m = inverse.m;
		const Vec3 n(m[0] * l.x + m[1] * l.y + m[2] * l.z,
		             m[4] * l.x + m[5] * l.y + m[6] * l.z,
		             m[8] * l.x + m[9] * l.y + m[10] * l.z);
		const Real len = Length(n);
		return len > 0 ? n / len : Vec3(0, 1, 0);
	}
};

// The velocity v of a particle in contact with a surface of outward unit
// normal n: the part into the surface is removed and the part along it is
// reduced by 'friction' (0: frictionless, 1: it stops along the surface). A
// part away from the surface is kept, so the particle can leave it.
inline Vec3 ContactVelocity(const Vec3& v, const Vec3& n, Real friction) {
	Real vn = Dot(v, n);
	const Vec3 tangent = v - vn * n;
	if (vn < 0)
		vn = 0;
	return (Real(1.0) - friction) * tangent + vn * n;
}

template <class OnHit>
void CollideEllipsoid(const Ellipsoid& e, Real* x, Real* y, Real* z, std::size_t n, OnHit on_hit) {
	for (std::size_t i = 0; i < n; i++) {
		Vec3 p(x[i], y[i], z[i]);
		if (e.Collide(p)) {
			x[i] = p.x; y[i] = p.y; z[i] = p.z;
			on_hit(i);
		}
	}
}

}	// namespace opencloth
