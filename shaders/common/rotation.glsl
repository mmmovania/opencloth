// Last modified: 26 December 2026
// shaders/common/rotation.glsl: a triangle's rotation, the nearest rotation
// of its 3 x 2 deformation gradient F (opencloth::PolarRotation: F^T F's
// eigenvectors in closed form), as its two columns; included by GPU PD's
// iterations (pd/iterate.frag) and GPU Corotated FEM's rotations
// (fem/rotation.frag); and polar_rotation3, a tetrahedron's (3 x 3 F, by
// F^T F's eigenvectors: opencloth::PolarRotation), GPU Corotated FEM's
// soft bodies (fem/tet_rotation.frag).
#include "common/eigen.glsl"

// a unit vector perpendicular to u
vec3 any_perpendicular(vec3 u) { return normalize(cross(u, abs(u.x) < 0.6 ? vec3(1.0, 0.0, 0.0) : vec3(0.0, 1.0, 0.0))); }
// the 3 x 2 F's nearest rotation
void polar_rotation(vec3 f[2], out vec3 r[2]) {
	float a = dot(f[0], f[0]), b = dot(f[0], f[1]), d = dot(f[1], f[1]);
	float angle = (b == 0.0 && a == d) ? 0.0 : 0.5 * atan(2.0 * b, a - d);		// GLSL leaves atan(0, 0) undefined; atan2 gives 0
	float c = cos(angle), s = sin(angle);
	vec3 u0 = c * f[0] + s * f[1], u1 = -s * f[0] + c * f[1];
	float l0 = length(u0);
	u0 = l0 > 0.0 ? u0 / l0 : vec3(1.0, 0.0, 0.0);
	u1 = u1 - dot(u1, u0) * u0;
	float l1 = length(u1);
	u1 = l1 > 1e-9 * (l0 + 1e-30) ? u1 / l1 : any_perpendicular(u0);
	r[0] = c * u0 - s * u1;
	r[1] = s * u0 + c * u1;
}

// the 3 x 3 F's nearest rotation (opencloth::PolarRotation: F^T F's
// eigenvectors by Jacobi rotations, U by Gram-Schmidt, det R = +1)
mat3 polar_rotation3(mat3 f) {
	vec3 w;
	mat3 v;
	symmetric_eigen(transpose(f) * f, w, v);
	float tiny = 1e-12 * max(w.x, 1e-30);
	vec3 u0 = f * v[0], u1 = f * v[1];
	float l0 = length(u0);
	u0 = l0 > 0.0 ? u0 / l0 : vec3(1.0, 0.0, 0.0);
	u1 = u1 - dot(u1, u0) * u0;
	float l1 = length(u1);
	u1 = (w.y > tiny && l1 > 0.0) ? u1 / l1 : any_perpendicular(u0);
	return mat3(u0, u1, cross(u0, u1)) * transpose(v);
}
