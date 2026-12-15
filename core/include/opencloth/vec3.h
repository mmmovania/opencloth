// opencloth/vec3.h: a small 3D vector for the core's interfaces (the core does
// not depend on GLM). The operations are done component by component, in the
// same order as GLM's, so code moved from GLM to the core gives the same
// results to the last bit.
#pragma once

#include <cmath>

namespace opencloth {

struct Vec3 {
	float x = 0, y = 0, z = 0;
	Vec3() = default;
	Vec3(float x_, float y_, float z_) : x(x_), y(y_), z(z_) {}

	Vec3& operator+=(const Vec3& v) { x += v.x; y += v.y; z += v.z; return *this; }
	Vec3& operator-=(const Vec3& v) { x -= v.x; y -= v.y; z -= v.z; return *this; }
	Vec3& operator*=(float s) { x *= s; y *= s; z *= s; return *this; }
};

inline Vec3 operator+(const Vec3& a, const Vec3& b) { return Vec3(a.x + b.x, a.y + b.y, a.z + b.z); }
inline Vec3 operator-(const Vec3& a, const Vec3& b) { return Vec3(a.x - b.x, a.y - b.y, a.z - b.z); }
inline Vec3 operator-(const Vec3& a) { return Vec3(-a.x, -a.y, -a.z); }
inline Vec3 operator*(const Vec3& a, float s) { return Vec3(a.x * s, a.y * s, a.z * s); }
inline Vec3 operator*(float s, const Vec3& a) { return Vec3(s * a.x, s * a.y, s * a.z); }
inline Vec3 operator/(const Vec3& a, float s) { return Vec3(a.x / s, a.y / s, a.z / s); }
inline float Dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline float Length(const Vec3& a) { return std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z); }

// a 4x4 matrix in column-major order, as OpenGL and glm::value_ptr store it:
// element (row r, column c) is m[4*c + r]
struct Mat4 {
	float m[16] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1 };

	// the matrix times (v, w): w = 1 for a point, 0 for a direction
	Vec3 Transform(const Vec3& v, float w) const {
		return Vec3(m[0] * v.x + m[4] * v.y + m[8] * v.z + m[12] * w,
		            m[1] * v.x + m[5] * v.y + m[9] * v.z + m[13] * w,
		            m[2] * v.x + m[6] * v.y + m[10] * v.z + m[14] * w);
	}
};

}	// namespace opencloth
