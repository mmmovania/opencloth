// Last modified: 31 December 2026
// shaders/common/solve3.glsl: x with A x = b for a symmetric positive
// definite 3 x 3 A (opencloth::SolveSpd3; #98). A is scaled to a unit
// diagonal, S A S with S = diag(1 / sqrt(A_ii)), then factored by Cholesky
// and solved forwards and back: no determinant, which in float can lose
// its digits on large, unevenly scaled blocks such as IMEX's self-contacts'
// (m I + h^2 D: the lagged friction and the barrier's curvature). It was
// written for #98 (GPU IMEX's cloth stalling on NVIDIA's GPUs) but did not
// fix that: on an RTX 5090 inverse() solves these blocks as accurately
// (demos/gpu_checks). 'fallback' when A is not positive definite or the
// result is not finite. Included by GPU
// IMEX's integration with the self-contacts (imex/integrate.frag).
vec3 solve_spd3(mat3 A, vec3 b, vec3 fallback) {
	vec3 d = vec3(A[0][0], A[1][1], A[2][2]);
	if (!(min(d.x, min(d.y, d.z)) > 0.0)) return fallback;
	vec3 s = inversesqrt(d);
	// the scaled matrix's lower half (A symmetric: A[col][row])
	float b10 = A[0][1] * s.x * s.y, b20 = A[0][2] * s.x * s.z, b21 = A[1][2] * s.y * s.z;
	vec3 c = s * b;
	// Cholesky of [[1, b10, b20], [b10, 1, b21], [b20, b21, 1]]
	float l10 = b10, l20 = b20;
	float d11 = 1.0 - l10 * l10;
	if (!(d11 > 1e-12)) return fallback;
	float l11 = sqrt(d11), l21 = (b21 - l20 * l10) / l11;
	float d22 = 1.0 - l20 * l20 - l21 * l21;
	if (!(d22 > 1e-12)) return fallback;
	float l22 = sqrt(d22);
	// L y = c, then L^T z = y
	float y0 = c.x, y1 = (c.y - l10 * y0) / l11, y2 = (c.z - l20 * y0 - l21 * y1) / l22;
	float z2 = y2 / l22, z1 = (y1 - l21 * z2) / l11, z0 = y0 - l10 * z1 - l20 * z2;
	vec3 x = s * vec3(z0, z1, z2);
	// not finite (x != x: NaN; beyond the largest float: infinite)
	if (any(notEqual(x, x)) || any(greaterThan(abs(x), vec3(3.0e38)))) return fallback;
	return x;
}
