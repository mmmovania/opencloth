// Last modified: 24 December 2026
// shaders/vbd/stvk.glsl: GPU VBD's StVK membrane (opencloth/energy.h's
// StvkVertex and ProjectPositiveSemidefinite, operation for operation),
// included by vbd/solve.frag:
//   - stvk_vertex: a triangle's gradient on one corner, its own Hessian block,
//     and with the corners' displacements the damping's (the material part of
//     the Hessian: its row times the displacements, and its own block)
//   - project_psd: a 3 x 3 block made positive semidefinite (symmetrised;
//     kept if positive definite, else its negative eigenvalues dropped, by
//     cyclic Jacobi rotations as SymmetricEigen)
// A triangle is its rest Dm^-1 (dm: [0][0], [0][1], [1][0], [1][1]) and area;
// F = Ds Dm^-1, the Green strain G = (F^T F - I) / 2, the second Piola-Kirchhoff
// stress S = 2 mu G + lambda tr(G) I, the gradient A P Dm^-T with P = F S.
uniform vec2 lame;			// mu, lambda (N/m)
float dinv(vec4 dm, int i, int j) { return i == 0 ? (j == 0 ? dm.x : dm.y) : (j == 0 ? dm.z : dm.w); }
// the stress of a strain g (g00, g01, g10, g11), as the same layout
vec4 stress(vec4 g) {
	float tr = g.x + g.w;
	return vec4(2.0 * lame.x * g.x + lame.y * tr, 2.0 * lame.x * g.y, 2.0 * lame.x * g.z, 2.0 * lame.x * g.w + lame.y * tr);
}
float entry(vec4 m, int i, int j) { return i == 0 ? (j == 0 ? m.x : m.y) : (j == 0 ? m.z : m.w); }
// corner v's gradient from P's columns (p0, p1): A (P Dm^-T), corner 0 minus the others
vec3 vertex_gradient(vec4 dm, float area, vec3 p0, vec3 p1, int v) {
	vec3 o1 = area * (vec3(0.0) + p0 * dinv(dm, 0, 0) + p1 * dinv(dm, 0, 1));
	vec3 o2 = area * (vec3(0.0) + p0 * dinv(dm, 1, 0) + p1 * dinv(dm, 1, 1));
	return v == 1 ? o1 : v == 2 ? o2 : vec3(0.0) - o1 - o2;
}
// (a00 . b0 + ..): the strain change 0.5 (df_i . f_j + f_i . df_j)
vec4 strain_change(vec3 df0, vec3 df1, vec3 f0, vec3 f1) {
	return 0.5 * vec4(dot(df0, f0) + dot(f0, df0), dot(df0, f1) + dot(f0, df1), dot(df1, f0) + dot(f1, df0), dot(df1, f1) + dot(f1, df1));
}
void stvk_vertex(vec4 dm, float area, vec3 xs[3], vec3 ds[3], int v, bool damped, out vec3 g, out mat3 he, out vec3 damp_dx, out mat3 damp) {
	vec3 e1 = xs[1] - xs[0], e2 = xs[2] - xs[0];
	vec3 f0 = vec3(0.0) + e1 * dinv(dm, 0, 0) + e2 * dinv(dm, 1, 0);
	vec3 f1 = vec3(0.0) + e1 * dinv(dm, 0, 1) + e2 * dinv(dm, 1, 1);
	vec4 gr = 0.5 * vec4(dot(f0, f0) - 1.0, dot(f0, f1), dot(f1, f0), dot(f1, f1) - 1.0);
	vec4 s = stress(gr);
	vec3 p0 = vec3(0.0) + f0 * s.x + f1 * s.z, p1 = vec3(0.0) + f0 * s.y + f1 * s.w;		// P = F S
	g = vertex_gradient(dm, area, p0, p1, v);
	// moving corner v along axis c changes F by dF = e_c r^T
	vec2 r = v > 0 ? vec2(dinv(dm, v - 1, 0), dinv(dm, v - 1, 1)) : vec2(0.0 - dinv(dm, 0, 0) - dinv(dm, 1, 0), 0.0 - dinv(dm, 0, 1) - dinv(dm, 1, 1));
	for (int c = 0; c < 3; c++) {
		vec3 axis = vec3(c == 0 ? 1.0 : 0.0, c == 1 ? 1.0 : 0.0, c == 2 ? 1.0 : 0.0);
		vec3 df0 = axis * r.x, df1 = axis * r.y;
		vec4 dsg = stress(strain_change(df0, df1, f0, f1));
		vec3 fds0 = vec3(0.0) + f0 * dsg.x + f1 * dsg.z, fds1 = vec3(0.0) + f0 * dsg.y + f1 * dsg.w;
		vec3 dp0 = vec3(0.0) + (df0 * s.x + f0 * dsg.x) + (df1 * s.z + f1 * dsg.z);
		vec3 dp1 = vec3(0.0) + (df0 * s.y + f0 * dsg.y) + (df1 * s.w + f1 * dsg.w);
		he[c] = vertex_gradient(dm, area, dp0, dp1, v);
		vec3 m0 = vec3(0.0) + (df0 * 0.0 + f0 * dsg.x) + (df1 * 0.0 + f1 * dsg.z);		// S = 0: the material part
		vec3 m1 = vec3(0.0) + (df0 * 0.0 + f0 * dsg.y) + (df1 * 0.0 + f1 * dsg.w);
		damp[c] = vertex_gradient(dm, area, m0, m1, v);
	}
	damp_dx = vec3(0.0);
	if (!damped)
		return;
	vec3 d1 = ds[1] - ds[0], d2 = ds[2] - ds[0];
	vec3 df0 = vec3(0.0) + d1 * dinv(dm, 0, 0) + d2 * dinv(dm, 1, 0);
	vec3 df1 = vec3(0.0) + d1 * dinv(dm, 0, 1) + d2 * dinv(dm, 1, 1);
	vec4 dsg = stress(strain_change(df0, df1, f0, f1));
	damp_dx = vertex_gradient(dm, area, vec3(0.0) + f0 * dsg.x + f1 * dsg.z, vec3(0.0) + f0 * dsg.y + f1 * dsg.w, v);
}

// a symmetric 3 x 3 matrix's eigenvalues (decreasing) and eigenvectors (v's
// columns, a rotation), by cyclic Jacobi rotations (SymmetricEigen; a[i][j]
// is A[j][i], e[i][j] is E[j][i])
void symmetric_eigen(mat3 m, out vec3 w, out mat3 v) {
	mat3 A = m, E = mat3(1.0);
	for (int sweep = 0; sweep < 12; sweep++) {
		float off = A[1][0] * A[1][0] + A[2][0] * A[2][0] + A[2][1] * A[2][1];
		float scale = A[0][0] * A[0][0] + A[1][1] * A[1][1] + A[2][2] * A[2][2];
		if (!(off > 1e-24 * scale) || off == 0.0)
			break;
		for (int p = 0; p < 2; p++)
			for (int q = p + 1; q < 3; q++) {
				float apq = A[q][p];
				if (apq == 0.0) continue;
				float theta = (A[q][q] - A[p][p]) / (2.0 * apq);
				float t = (theta >= 0.0 ? 1.0 : -1.0) / (abs(theta) + sqrt(theta * theta + 1.0));
				float c = 1.0 / sqrt(t * t + 1.0), s = t * c;
				for (int k = 0; k < 3; k++) {		// a = J^T a J
					float akp = A[p][k], akq = A[q][k];
					A[p][k] = c * akp - s * akq;
					A[q][k] = s * akp + c * akq;
				}
				for (int k = 0; k < 3; k++) {
					float apk = A[k][p], aqk = A[k][q];
					A[k][p] = c * apk - s * aqk;
					A[k][q] = s * apk + c * aqk;
				}
				for (int k = 0; k < 3; k++) {
					float ekp = E[p][k], ekq = E[q][k];
					E[p][k] = c * ekp - s * ekq;
					E[q][k] = s * ekp + c * ekq;
				}
			}
	}
	int o0 = 0, o1 = 1, o2 = 2, tmp;
	if (A[o1][o1] > A[o0][o0]) { tmp = o0; o0 = o1; o1 = tmp; }
	if (A[o2][o2] > A[o0][o0]) { tmp = o0; o0 = o2; o2 = tmp; }
	if (A[o2][o2] > A[o1][o1]) { tmp = o1; o1 = o2; o2 = tmp; }
	w = vec3(A[o0][o0], A[o1][o1], A[o2][o2]);
	v = mat3(E[o0], E[o1], E[o2]);
	if (dot(cross(v[0], v[1]), v[2]) < 0.0)
		v[2] = -v[2];
}
mat3 project_psd(mat3 h) {
	mat3 sym = 0.5 * (h + transpose(h));
	float m1 = sym[0][0], m2 = sym[0][0] * sym[1][1] - sym[1][0] * sym[0][1];
	if (m1 > 0.0 && m2 > 0.0 && determinant(sym) > 0.0)
		return sym;
	vec3 w;
	mat3 v, r = mat3(0.0);
	symmetric_eigen(sym, w, v);
	for (int i = 0; i < 3; i++)
		if (w[i] > 0.0)
			r += w[i] * outerProduct(v[i], v[i]);
	return r;
}
