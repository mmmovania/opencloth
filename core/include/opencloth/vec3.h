// Last modified: 31 December 2026
// opencloth/vec3.h: a small 3D vector for the core's interfaces (the core does
// not depend on GLM), in the core's number type Real (opencloth/real.h). The
// operations are done component by component, in the same order as GLM's, so
// in the float build code moved from GLM to the core gives the same results to
// the last bit.
#pragma once

#include "opencloth/real.h"

#include <algorithm>
#include <cmath>

namespace opencloth {

struct Vec3 {
	Real x = 0, y = 0, z = 0;
	Vec3() = default;
	Vec3(Real x_, Real y_, Real z_) : x(x_), y(y_), z(z_) {}

	Vec3& operator+=(const Vec3& v) { x += v.x; y += v.y; z += v.z; return *this; }
	Vec3& operator-=(const Vec3& v) { x -= v.x; y -= v.y; z -= v.z; return *this; }
	Vec3& operator*=(Real s) { x *= s; y *= s; z *= s; return *this; }
};

inline Vec3 operator+(const Vec3& a, const Vec3& b) { return Vec3(a.x + b.x, a.y + b.y, a.z + b.z); }
inline Vec3 operator-(const Vec3& a, const Vec3& b) { return Vec3(a.x - b.x, a.y - b.y, a.z - b.z); }
inline Vec3 operator-(const Vec3& a) { return Vec3(-a.x, -a.y, -a.z); }
inline Vec3 operator*(const Vec3& a, Real s) { return Vec3(a.x * s, a.y * s, a.z * s); }
inline Vec3 operator*(Real s, const Vec3& a) { return Vec3(s * a.x, s * a.y, s * a.z); }
inline Vec3 operator/(const Vec3& a, Real s) { return Vec3(a.x / s, a.y / s, a.z / s); }
inline Real Dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Real Length(const Vec3& a) { return std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z); }
inline Vec3 Cross(const Vec3& a, const Vec3& b) {
	return Vec3(a.y * b.z - b.y * a.z, a.z * b.x - b.z * a.x, a.x * b.y - b.x * a.y);
}
// a / |a|, computed as GLM does: a times 1/sqrt(a.a)
inline Vec3 Normalize(const Vec3& a) { return a * (Real(1.0) / std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z)); }

// a 3x3 matrix stored as three columns, for the implicit solver and the PBD
// damping. Same operations, in the same order, as GLM's mat3.
struct Mat3 {
	Vec3 c[3];		// columns

	Mat3() = default;	// zero
	explicit Mat3(Real s) { c[0] = Vec3(s, 0, 0); c[1] = Vec3(0, s, 0); c[2] = Vec3(0, 0, s); }	// s times identity
	Mat3(const Vec3& c0, const Vec3& c1, const Vec3& c2) { c[0] = c0; c[1] = c1; c[2] = c2; }
	// nine values column by column, as glm::mat3(x0, y0, z0, x1, ...)
	Mat3(Real x0, Real y0, Real z0, Real x1, Real y1, Real z1, Real x2, Real y2, Real z2) {
		c[0] = Vec3(x0, y0, z0); c[1] = Vec3(x1, y1, z1); c[2] = Vec3(x2, y2, z2);
	}

	Mat3& operator+=(const Mat3& m) { c[0] += m.c[0]; c[1] += m.c[1]; c[2] += m.c[2]; return *this; }
	Mat3& operator-=(const Mat3& m) { c[0] -= m.c[0]; c[1] -= m.c[1]; c[2] -= m.c[2]; return *this; }
	Mat3& operator/=(Real s) { c[0] = c[0] / s; c[1] = c[1] / s; c[2] = c[2] / s; return *this; }
};

inline Mat3 operator+(const Mat3& a, const Mat3& b) { return Mat3(a.c[0] + b.c[0], a.c[1] + b.c[1], a.c[2] + b.c[2]); }
inline Mat3 operator-(const Mat3& a, const Mat3& b) { return Mat3(a.c[0] - b.c[0], a.c[1] - b.c[1], a.c[2] - b.c[2]); }
inline Mat3 operator-(const Mat3& a) { return Mat3(-a.c[0], -a.c[1], -a.c[2]); }
inline Mat3 operator*(const Mat3& a, Real s) { return Mat3(a.c[0] * s, a.c[1] * s, a.c[2] * s); }
inline Mat3 operator*(Real s, const Mat3& a) { return Mat3(a.c[0] * s, a.c[1] * s, a.c[2] * s); }
inline Vec3 operator*(const Mat3& m, const Vec3& v) {
	return Vec3(m.c[0].x * v.x + m.c[1].x * v.y + m.c[2].x * v.z,
	            m.c[0].y * v.x + m.c[1].y * v.y + m.c[2].y * v.z,
	            m.c[0].z * v.x + m.c[1].z * v.y + m.c[2].z * v.z);
}
inline Mat3 operator*(const Mat3& a, const Mat3& b) {
	Mat3 r;
	for (int j = 0; j < 3; j++) {
		const Vec3& bj = b.c[j];
		r.c[j] = Vec3(a.c[0].x * bj.x + a.c[1].x * bj.y + a.c[2].x * bj.z,
		              a.c[0].y * bj.x + a.c[1].y * bj.y + a.c[2].y * bj.z,
		              a.c[0].z * bj.x + a.c[1].z * bj.y + a.c[2].z * bj.z);
	}
	return r;
}
inline Mat3 Transpose(const Mat3& m) {
	return Mat3(m.c[0].x, m.c[1].x, m.c[2].x, m.c[0].y, m.c[1].y, m.c[2].y, m.c[0].z, m.c[1].z, m.c[2].z);
}
// the matrix c r^T: column i is c times r's component i
inline Mat3 OuterProduct(const Vec3& c, const Vec3& r) { return Mat3(c * r.x, c * r.y, c * r.z); }
inline Real Determinant(const Mat3& m) {
	const Vec3 &a = m.c[0], &b = m.c[1], &d = m.c[2];
	return + a.x * (b.y * d.z - d.y * b.z)
	       - b.x * (a.y * d.z - d.y * a.z)
	       + d.x * (a.y * b.z - b.y * a.z);
}
inline Mat3 Inverse(const Mat3& m) {
	const Vec3 &a = m.c[0], &b = m.c[1], &d = m.c[2];
	const Real det = Determinant(m);
	Mat3 r;
	r.c[0].x = + (b.y * d.z - d.y * b.z);
	r.c[1].x = - (b.x * d.z - d.x * b.z);
	r.c[2].x = + (b.x * d.y - d.x * b.y);
	r.c[0].y = - (a.y * d.z - d.y * a.z);
	r.c[1].y = + (a.x * d.z - d.x * a.z);
	r.c[2].y = - (a.x * d.y - d.x * a.y);
	r.c[0].z = + (a.y * b.z - b.y * a.z);
	r.c[1].z = - (a.x * b.z - b.x * a.z);
	r.c[2].z = + (a.x * b.y - b.x * a.y);
	r /= det;
	return r;
}

// x with A x = b for a symmetric positive definite A (#98): A scaled to a
// unit diagonal (S A S, S = diag(1 / sqrt(A_ii))), factored by Cholesky and
// solved forwards and back, with no determinant; 'fallback' when A is not
// positive definite or the result not finite. The same steps as
// shaders/common/solve3.glsl's solve_spd3 (GPU IMEX's self-contacts) and
// core.js's m3.solveSpd.
inline Vec3 SolveSpd3(const Mat3& a, const Vec3& b, const Vec3& fallback) {
	const Real d0 = a.c[0].x, d1 = a.c[1].y, d2 = a.c[2].z;
	if (!(std::min(d0, std::min(d1, d2)) > 0)) return fallback;
	const Vec3 s(Real(1) / std::sqrt(d0), Real(1) / std::sqrt(d1), Real(1) / std::sqrt(d2));
	const Real b10 = a.c[0].y * s.x * s.y, b20 = a.c[0].z * s.x * s.z, b21 = a.c[1].z * s.y * s.z;
	const Vec3 c(s.x * b.x, s.y * b.y, s.z * b.z);
	const Real l10 = b10, l20 = b20, d11 = 1 - l10 * l10;
	if (!(d11 > Real(1e-12))) return fallback;
	const Real l11 = std::sqrt(d11), l21 = (b21 - l20 * l10) / l11, d22 = 1 - l20 * l20 - l21 * l21;
	if (!(d22 > Real(1e-12))) return fallback;
	const Real l22 = std::sqrt(d22);
	const Real y0 = c.x, y1 = (c.y - l10 * y0) / l11, y2 = (c.z - l20 * y0 - l21 * y1) / l22;
	const Real z2 = y2 / l22, z1 = (y1 - l21 * z2) / l11, z0 = y0 - l10 * z1 - l20 * z2;
	const Vec3 x(s.x * z0, s.y * z1, s.z * z2);
	if (!std::isfinite(x.x) || !std::isfinite(x.y) || !std::isfinite(x.z)) return fallback;
	return x;
}

// a 4x4 matrix in column-major order, as OpenGL and glm::value_ptr store it:
// element (row r, column c) is m[4*c + r]
struct Mat4 {
	Real m[16] = { 1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1 };

	// the matrix times (v, w): w = 1 for a point, 0 for a direction
	Vec3 Transform(const Vec3& v, Real w) const {
		return Vec3(m[0] * v.x + m[4] * v.y + m[8] * v.z + m[12] * w,
		            m[1] * v.x + m[5] * v.y + m[9] * v.z + m[13] * w,
		            m[2] * v.x + m[6] * v.y + m[10] * v.z + m[14] * w);
	}
};

}	// namespace opencloth
