// Last modified: 15 December 2026
// cloth_glm.h: GLM access to the core's structure-of-arrays data, for the demos.
//
// The core (core/include/opencloth/cloth.h) keeps every per-particle vector as
// three float arrays (x, y, z). A Vec3Span views three such arrays so that the
// demos can still write vector code:
//
//     opencloth::Vec3Span X = opencloth::Positions(cloth.particles);
//     X[i] += h * V.get(i);              // reads and writes x[i], y[i], z[i]
//     X[i].y = 0;                        // one component
//     glm::vec3 d = X[a] - X[b];         // arithmetic gives glm::vec3
//
// X[i] is a Vec3Ref, a reference to the three floats. It converts to glm::vec3
// wherever a glm::vec3 is expected; GLM's function templates (glm::length,
// glm::dot, ...) do not convert their arguments, so write X[i].get() or
// X.get(i) there. Every operation works on the components exactly as GLM
// does, so the results are the same as with a std::vector<glm::vec3>.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/colliders.h"
#include "opencloth/interaction.h"
#include "opencloth/stepping.h"
#include "opencloth/vec3.h"
#include <glm/glm.hpp>
#include <cstddef>

// the arrays are read as glm::vec3s, so the core must be built in float
#ifndef OPENCLOTH_FLOAT
#error "cloth_glm.h needs the core in float: define OPENCLOTH_FLOAT (see opencloth/real.h)"
#endif

namespace opencloth {

struct Vec3Ref {
	float& x;
	float& y;
	float& z;

	glm::vec3 get() const { return glm::vec3(x, y, z); }
	operator glm::vec3() const { return get(); }
	Vec3Ref& operator=(const glm::vec3& v) { x = v.x; y = v.y; z = v.z; return *this; }
	Vec3Ref& operator=(const Vec3Ref& r) { return *this = r.get(); }
	Vec3Ref& operator+=(const glm::vec3& v) { x += v.x; y += v.y; z += v.z; return *this; }
	Vec3Ref& operator-=(const glm::vec3& v) { x -= v.x; y -= v.y; z -= v.z; return *this; }
	Vec3Ref& operator*=(float s) { x *= s; y *= s; z *= s; return *this; }
	Vec3Ref& operator/=(float s) { x /= s; y /= s; z /= s; return *this; }
};

inline glm::vec3 operator+(const Vec3Ref& a, const Vec3Ref& b) { return a.get() + b.get(); }
inline glm::vec3 operator+(const Vec3Ref& a, const glm::vec3& b) { return a.get() + b; }
inline glm::vec3 operator+(const glm::vec3& a, const Vec3Ref& b) { return a + b.get(); }
inline glm::vec3 operator-(const Vec3Ref& a, const Vec3Ref& b) { return a.get() - b.get(); }
inline glm::vec3 operator-(const Vec3Ref& a, const glm::vec3& b) { return a.get() - b; }
inline glm::vec3 operator-(const glm::vec3& a, const Vec3Ref& b) { return a - b.get(); }
inline glm::vec3 operator-(const Vec3Ref& a) { return -a.get(); }
inline glm::vec3 operator*(const Vec3Ref& a, float s) { return a.get() * s; }
inline glm::vec3 operator*(float s, const Vec3Ref& a) { return s * a.get(); }
inline glm::vec3 operator/(const Vec3Ref& a, float s) { return a.get() / s; }

// three float arrays seen as an array of 3D vectors
struct Vec3Span {
	float* x = nullptr;
	float* y = nullptr;
	float* z = nullptr;
	std::size_t n = 0;

	Vec3Span() = default;
	Vec3Span(std::vector<float>& vx, std::vector<float>& vy, std::vector<float>& vz)
		: x(vx.data()), y(vy.data()), z(vz.data()), n(vx.size()) {}
	explicit Vec3Span(Vec3Array& a) : Vec3Span(a.x, a.y, a.z) {}
	Vec3Span(const Vec3Span&) = default;
	Vec3Span(Vec3Span&&) = default;
	// A view is (re)bound only to a new view, X = Positions(p). "A = B" with two
	// existing views would make A share B's arrays instead of copying the
	// vectors, so it does not compile: copy with Copy(A, B).
	Vec3Span& operator=(const Vec3Span&) = delete;
	Vec3Span& operator=(Vec3Span&&) = default;

	std::size_t size() const { return n; }
	Vec3Ref operator[](std::size_t i) const { return Vec3Ref{ x[i], y[i], z[i] }; }
	glm::vec3 get(std::size_t i) const { return glm::vec3(x[i], y[i], z[i]); }
	void set(std::size_t i, const glm::vec3& v) const { x[i] = v.x; y[i] = v.y; z[i] = v.z; }
};

// views of the particles' positions and velocities, and of a Vec3Array.
// A view stays valid until the arrays are resized.
inline Vec3Span Positions(ParticleData& p) { return Vec3Span(p.x, p.y, p.z); }
inline Vec3Span Velocities(ParticleData& p) { return Vec3Span(p.vx, p.vy, p.vz); }
inline Vec3Span View(Vec3Array& a) { return Vec3Span(a); }

// copies n vectors from one view to another (both of the same size)
inline void Copy(const Vec3Span& dst, const Vec3Span& src) {
	for (std::size_t i = 0; i < src.n; i++) { dst.x[i] = src.x[i]; dst.y[i] = src.y[i]; dst.z[i] = src.z[i]; }
}
// sets every vector of a view to v
inline void Fill(const Vec3Span& dst, const glm::vec3& v) {
	for (std::size_t i = 0; i < dst.n; i++) { dst.x[i] = v.x; dst.y[i] = v.y; dst.z[i] = v.z; }
}
// a Vec3Array holding a copy of a view (for saving a state)
inline Vec3Array Snapshot(const Vec3Span& src) {
	Vec3Array a;
	a.x.assign(src.x, src.x + src.n);
	a.y.assign(src.y, src.y + src.n);
	a.z.assign(src.z, src.z + src.n);
	return a;
}

// ---------------------------------------------------------------- core types
// glm <-> the core's own Vec3 and Mat4 (same layout: x, y, z and column major)
inline Vec3 ToCore(const glm::vec3& v) { return Vec3(v.x, v.y, v.z); }
inline Vec3 ToCore(const Vec3Ref& v) { return Vec3(v.x, v.y, v.z); }
inline glm::vec3 ToGlm(const Vec3& v) { return glm::vec3(v.x, v.y, v.z); }
inline Mat4 ToCore(const glm::mat4& m) {
	Mat4 r;
	const float* p = &m[0][0];
	for (int i = 0; i < 16; i++)
		r.m[i] = p[i];
	return r;
}

// the core's ellipsoid collider from the demo's transform and its inverse
inline Ellipsoid MakeEllipsoid(const glm::mat4& transform, const glm::mat4& inverse, float radius = 1.0f) {
	Ellipsoid e;
	e.transform = ToCore(transform);
	e.inverse = ToCore(inverse);
	e.radius = radius;
	return e;
}

// pushes particle p out of a collider; true if it had to be moved. 'start' is
// the particle's position at the start of the step, for the ground's friction.
inline bool Collide(const Ellipsoid& e, const Vec3Ref& p) {
	Vec3 q = ToCore(p);
	if (!e.Collide(q))
		return false;
	p.x = q.x; p.y = q.y; p.z = q.z;
	return true;
}
inline bool Collide(const Ground& g, const Vec3Ref& p, const glm::vec3& start) {
	Vec3 q = ToCore(p);
	if (!g.Collide(q, ToCore(start)))
		return false;
	p.x = q.x; p.y = q.y; p.z = q.z;
	return true;
}
inline bool Collide(const Ground& g, const Vec3Ref& p) { return Collide(g, p, glm::vec3(p.x, p.y, p.z)); }

}	// namespace opencloth
