// Last modified: 26 December 2026
// shaders/common/eigen.glsl: a symmetric 3 x 3 matrix's eigen decomposition
// (opencloth::SymmetricEigen, operation for operation), included by GPU VBD's
// StVK (vbd/stvk.glsl: blocks made positive semidefinite) and the rotations
// of tetrahedra (common/rotation.glsl's polar_rotation3).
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
