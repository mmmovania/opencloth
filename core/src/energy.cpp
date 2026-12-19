// Last modified: 19 December 2026
// opencloth/energy.cpp: see opencloth/energy.h; the numbers in brackets are
// its references.
#include "opencloth/energy.h"

#include <algorithm>
#include <cmath>

namespace opencloth {

// ---------------------------------------------------------------- distance energies

// the spring's Jacobian df/dx = -K of implicit cloth (Baraff and Witkin [1];
// for springs, Choi and Ko [2]), clamped under compression as Choi and Ko do
Mat3 DistanceHessian(const Vec3& u, Real rest, Real k, bool clamped) {
	const Real l = Length(u);
	if (l < Real(1e-6))
		return Mat3(Real(0.0));
	const Vec3 nrm = u / l;
	const Mat3 nnt = OuterProduct(nrm, nrm);
	Real t = Real(1.0) - rest / l;
	if (clamped && t < Real(0.0))
		t = Real(0.0);
	return k * (nnt + t * (Mat3(Real(1.0)) - nnt));
}

void SpringGradient(const Vec3& a, const Vec3& b, Real rest, Real ks, Vec3 g[2]) {
	const DistanceTerm t = EvalDistance(a - b, rest);
	g[0] = (ks * t.c) * t.n;
	g[1] = -g[0];
}

void SpringHessian(const Vec3& a, const Vec3& b, Real rest, Real ks, bool clamped, Mat3 h[2][2]) {
	const Mat3 k = DistanceHessian(a - b, rest, ks, clamped);
	h[0][0] = h[1][1] = k;
	h[0][1] = h[1][0] = -k;
}

// Kelager et al. [4]: the middle particle's offset from the centre, so
// du/dx = alpha I with alpha = (-1/3, -1/3, 2/3)
namespace {
const Real kBendAlpha[3] = { -Real(1.0) / Real(3.0), -Real(1.0) / Real(3.0), Real(2.0) / Real(3.0) };
}

void BendingGradient(const Vec3& a, const Vec3& b, const Vec3& c, Real rest, Real k, Vec3 g[3]) {
	const DistanceTerm t = EvalDistance(BendingVector(a, b, c), rest);
	const Vec3 du = (k * t.c) * t.n;
	for (int i = 0; i < 3; i++)
		g[i] = kBendAlpha[i] * du;
}

void BendingHessian(const Vec3& a, const Vec3& b, const Vec3& c, Real rest, Real k, bool clamped, Mat3 h[3][3]) {
	const Mat3 kb = DistanceHessian(BendingVector(a, b, c), rest, k, clamped);
	for (int i = 0; i < 3; i++)
		for (int j = 0; j < 3; j++)
			h[i][j] = (kBendAlpha[i] * kBendAlpha[j]) * kb;
}

bool EvalBendingConstraint(const Vec3& a, const Vec3& b, const Vec3& c, Real rest, Real& value, Vec3 g[3]) {
	const DistanceTerm t = EvalDistance(BendingVector(a, b, c), rest);
	value = t.c;
	if (!(t.length > 0))
		return false;
	for (int i = 0; i < 3; i++)
		g[i] = kBendAlpha[i] * t.n;
	return true;
}

// ---------------------------------------------------------------- elements

Lame LameFromYoung(Real young, Real poisson) {
	Lame m;
	m.mu = young / (Real(2.0) * (Real(1.0) + poisson));
	m.lambda = young * poisson / ((Real(1.0) + poisson) * (Real(1.0) - Real(2.0) * poisson));
	return m;
}

Lame MembraneLameFromYoung(Real young, Real poisson) {
	Lame m;
	m.mu = young / (Real(2.0) * (Real(1.0) + poisson));
	m.lambda = young * poisson / (Real(1.0) - poisson * poisson);
	return m;
}

bool MakeTriangleRest(const Vec3& x0, const Vec3& x1, const Vec3& x2, TriangleRest& rest) {
	const Vec3 e1 = x1 - x0, e2 = x2 - x0;
	const Real l1 = Length(e1);
	if (!(l1 > 0))
		return false;
	const Vec3 t = e1 / l1;
	const Real e2t = Dot(e2, t);
	const Vec3 side = e2 - e2t * t;
	const Real e2b = Length(side);
	const Real det = l1 * e2b;		// Dm = [[l1, e2t], [0, e2b]]
	if (!(det > Real(1e-5) * l1 * Length(e2)))		// sin(angle) > 1e-5
		return false;
	rest.dm_inv[0][0] = Real(1.0) / l1;
	rest.dm_inv[0][1] = -e2t / det;
	rest.dm_inv[1][0] = Real(0.0);
	rest.dm_inv[1][1] = Real(1.0) / e2b;
	rest.area = Real(0.5) * det;
	return true;
}

void DeformationGradient(const TriangleRest& rest, const Vec3 x[3], Vec3 f[2]) {
	const Vec3 d1 = x[1] - x[0], d2 = x[2] - x[0];
	for (int j = 0; j < 2; j++)
		f[j] = d1 * rest.dm_inv[0][j] + d2 * rest.dm_inv[1][j];
}

bool MakeTetRest(const Vec3& x0, const Vec3& x1, const Vec3& x2, const Vec3& x3, TetRest& rest) {
	const Mat3 dm(x1 - x0, x2 - x0, x3 - x0);
	const Real det = Determinant(dm);
	if (!(det > 0))
		return false;
	rest.dm_inv = Inverse(dm);
	rest.volume = det / Real(6.0);
	return true;
}

Mat3 DeformationGradient(const TetRest& rest, const Vec3 x[4]) {
	return Mat3(x[1] - x[0], x[2] - x[0], x[3] - x[0]) * rest.dm_inv;
}

namespace {

// StVK on an element of k = 2 (triangle) or 3 (tetrahedron) edge vectors,
// following Sifakis and Barbic [5]: F = Ds Dm^-1, G = (F^T F - I)/2,
// P = F S with S = 2 mu G + lambda tr(G) I, gradient A P Dm^-T (their forces
// are minus that), and the Hessian from the differentials dF, dG, dS, dP.
// F and P are 3 x k (columns), Dm^-1 is k x k as dinv[row][column].
struct Element {
	int k;
	Real dinv[3][3];
	Real size;		// area or volume
};

Element FromRest(const TriangleRest& r) {
	Element e;
	e.k = 2;
	for (int i = 0; i < 2; i++)
		for (int j = 0; j < 2; j++)
			e.dinv[i][j] = r.dm_inv[i][j];
	e.size = r.area;
	return e;
}
Element FromRest(const TetRest& r) {
	Element e;
	e.k = 3;
	for (int j = 0; j < 3; j++) {		// Mat3 stores columns
		e.dinv[0][j] = r.dm_inv.c[j].x;
		e.dinv[1][j] = r.dm_inv.c[j].y;
		e.dinv[2][j] = r.dm_inv.c[j].z;
	}
	e.size = r.volume;
	return e;
}

// F = Ds Dm^-1, from the vertices x[0..k]
void Gradient(const Element& e, const Vec3* x, Vec3 f[3]) {
	for (int j = 0; j < e.k; j++) {
		f[j] = Vec3(0, 0, 0);
		for (int i = 0; i < e.k; i++)
			f[j] += (x[i + 1] - x[0]) * e.dinv[i][j];
	}
}

// the Green strain G = (F^T F - I)/2, k x k
void Green(const Element& e, const Vec3 f[3], Real g[3][3]) {
	for (int i = 0; i < e.k; i++)
		for (int j = 0; j < e.k; j++)
			g[i][j] = Real(0.5) * (Dot(f[i], f[j]) - (i == j ? Real(1.0) : Real(0.0)));
}

Real Energy(const Element& e, const Lame& m, const Vec3* x) {
	Vec3 f[3];
	Gradient(e, x, f);
	Real g[3][3];
	Green(e, f, g);
	Real gg = 0, tr = 0;
	for (int i = 0; i < e.k; i++) {
		tr += g[i][i];
		for (int j = 0; j < e.k; j++)
			gg += g[i][j] * g[i][j];
	}
	return e.size * (m.mu * gg + Real(0.5) * m.lambda * tr * tr);
}

// the second Piola-Kirchhoff stress S = 2 mu G + lambda tr(G) I
void Stress(const Element& e, const Lame& m, const Real g[3][3], Real s[3][3]) {
	Real tr = 0;
	for (int i = 0; i < e.k; i++)
		tr += g[i][i];
	for (int i = 0; i < e.k; i++)
		for (int j = 0; j < e.k; j++)
			s[i][j] = Real(2.0) * m.mu * g[i][j] + (i == j ? m.lambda * tr : Real(0.0));
}

// the vertex gradients from a 3 x k matrix P (columns): A P Dm^-T, vertex 0
// minus the sum of the others
void VertexGradients(const Element& e, const Vec3 p[3], Vec3* out) {
	out[0] = Vec3(0, 0, 0);
	for (int i = 0; i < e.k; i++) {
		Vec3 col(0, 0, 0);		// column i of P Dm^-T: sum over j of P_j dinv[i][j]
		for (int j = 0; j < e.k; j++)
			col += p[j] * e.dinv[i][j];
		out[i + 1] = e.size * col;
		out[0] -= out[i + 1];
	}
}

void EnergyGradient(const Element& e, const Lame& m, const Vec3* x, Vec3* out) {
	Vec3 f[3];
	Gradient(e, x, f);
	Real g[3][3], s[3][3];
	Green(e, f, g);
	Stress(e, m, g, s);
	Vec3 p[3];		// P = F S
	for (int j = 0; j < e.k; j++) {
		p[j] = Vec3(0, 0, 0);
		for (int i = 0; i < e.k; i++)
			p[j] += f[i] * s[i][j];
	}
	VertexGradients(e, p, out);
}

// the exact Hessian, one direction at a time: moving vertex v along axis c
// changes F by dF, and the gradient by A dP Dm^-T with
// dP = dF S + F dS, dS = 2 mu dG + lambda tr(dG) I, dG = (dF^T F + F^T dF)/2;
// the blocks (i, v) for one vertex v, i = 0..k: column[i]; f and s are F and
// S at x
void EnergyHessianColumn(const Element& e, const Lame& m, const Vec3 f[3], const Real s[3][3], int v, Mat3* column) {
	const int nv = e.k + 1;
	for (int c = 0; c < 3; c++) {
		// dDs: row c gets e_(v-1)^T (v >= 1) or -(1, .., 1) (v = 0); dF = dDs Dm^-1
		Vec3 df[3];
		for (int j = 0; j < e.k; j++) {
			Real r = 0;
			if (v > 0)
				r = e.dinv[v - 1][j];
			else
				for (int i = 0; i < e.k; i++)
					r -= e.dinv[i][j];
			df[j] = Vec3(c == 0 ? r : Real(0.0), c == 1 ? r : Real(0.0), c == 2 ? r : Real(0.0));
		}
		Real dg[3][3], ds[3][3];
		for (int i = 0; i < e.k; i++)
			for (int j = 0; j < e.k; j++)
				dg[i][j] = Real(0.5) * (Dot(df[i], f[j]) + Dot(f[i], df[j]));
		Stress(e, m, dg, ds);
		Vec3 dp[3];
		for (int j = 0; j < e.k; j++) {
			dp[j] = Vec3(0, 0, 0);
			for (int i = 0; i < e.k; i++)
				dp[j] += df[i] * s[i][j] + f[i] * ds[i][j];
		}
		Vec3 col[4];
		VertexGradients(e, dp, col);
		for (int i = 0; i < nv; i++)
			column[i].c[c] = col[i];		// d(dE/dx_i)/dx_v,c: column c of block (i, v)
	}
}

void EnergyHessian(const Element& e, const Lame& m, const Vec3* x, Mat3* h) {
	const int nv = e.k + 1;
	Vec3 f[3];
	Gradient(e, x, f);
	Real g[3][3], s[3][3];
	Green(e, f, g);
	Stress(e, m, g, s);
	Mat3 column[4];
	for (int v = 0; v < nv; v++) {
		EnergyHessianColumn(e, m, f, s, v, column);
		for (int i = 0; i < nv; i++)
			h[i * nv + v] = column[i];
	}
}

// vertex v's gradient and its own block (v, v), for Vertex Block Descent.
// With dx, also the damping: the material part of the Hessian (the stress's
// change dS from the strain's dG, without the term dF S of the stress already
// there), its row times dx and its own block. A strain rate dG costs
// A dG : C : dG >= 0, and a rigid motion has none, so it damps the element's
// deformation only, never its motion, even under compression.
void EnergyVertex(const Element& e, const Lame& m, const Vec3* x, int v, Vec3& gradient, Mat3& hessian, const Vec3* dx, Vec3* damp_dx,
                  Mat3* damp_block) {
	Vec3 f[3];
	Gradient(e, x, f);
	Real g[3][3], s[3][3];
	Green(e, f, g);
	Stress(e, m, g, s);
	Vec3 p[3];		// P = F S
	for (int j = 0; j < e.k; j++) {
		p[j] = Vec3(0, 0, 0);
		for (int i = 0; i < e.k; i++)
			p[j] += f[i] * s[i][j];
	}
	Vec3 all[4];
	VertexGradients(e, p, all);
	gradient = all[v];
	Mat3 column[4];
	EnergyHessianColumn(e, m, f, s, v, column);
	hessian = column[v];
	if (!dx || !damp_dx || !damp_block)
		return;
	const Real zero[3][3] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } };
	EnergyHessianColumn(e, m, f, zero, v, column);		// S = 0: the material part only
	*damp_block = column[v];
	Vec3 df[3];
	for (int j = 0; j < e.k; j++) {
		df[j] = Vec3(0, 0, 0);
		for (int i = 0; i < e.k; i++)
			df[j] += (dx[i + 1] - dx[0]) * e.dinv[i][j];
	}
	Real dg[3][3], ds[3][3];
	for (int i = 0; i < e.k; i++)
		for (int j = 0; j < e.k; j++)
			dg[i][j] = Real(0.5) * (Dot(df[i], f[j]) + Dot(f[i], df[j]));
	Stress(e, m, dg, ds);
	Vec3 dp[3];		// F dS
	for (int j = 0; j < e.k; j++) {
		dp[j] = Vec3(0, 0, 0);
		for (int i = 0; i < e.k; i++)
			dp[j] += f[i] * ds[i][j];
	}
	VertexGradients(e, dp, all);
	*damp_dx = all[v];
}

}	// namespace

Real StvkEnergy(const TriangleRest& rest, const Lame& m, const Vec3 x[3]) { return Energy(FromRest(rest), m, x); }
void StvkGradient(const TriangleRest& rest, const Lame& m, const Vec3 x[3], Vec3 g[3]) { EnergyGradient(FromRest(rest), m, x, g); }
void StvkHessian(const TriangleRest& rest, const Lame& m, const Vec3 x[3], Mat3 h[3][3]) { EnergyHessian(FromRest(rest), m, x, &h[0][0]); }
Real StvkEnergy(const TetRest& rest, const Lame& m, const Vec3 x[4]) { return Energy(FromRest(rest), m, x); }
void StvkGradient(const TetRest& rest, const Lame& m, const Vec3 x[4], Vec3 g[4]) { EnergyGradient(FromRest(rest), m, x, g); }
void StvkHessian(const TetRest& rest, const Lame& m, const Vec3 x[4], Mat3 h[4][4]) { EnergyHessian(FromRest(rest), m, x, &h[0][0]); }
void StvkVertex(const TriangleRest& rest, const Lame& m, const Vec3 x[3], int v, Vec3& g, Mat3& h, const Vec3* dx, Vec3* damp_dx,
                Mat3* damp_block) {
	EnergyVertex(FromRest(rest), m, x, v, g, h, dx, damp_dx, damp_block);
}
void StvkVertex(const TetRest& rest, const Lame& m, const Vec3 x[4], int v, Vec3& g, Mat3& h, const Vec3* dx, Vec3* damp_dx,
                Mat3* damp_block) {
	EnergyVertex(FromRest(rest), m, x, v, g, h, dx, damp_dx, damp_block);
}

// ---------------------------------------------------------------- rotations

namespace {

// the eigenvalues and eigenvectors (columns of v) of a symmetric 3 x 3 matrix,
// by cyclic Jacobi rotations; eigenvalues in decreasing order, v a rotation
void SymmetricEigen(const Mat3& a_in, Real w[3], Mat3& v) {
	Real a[3][3];
	for (int i = 0; i < 3; i++) {
		a[i][0] = a_in.c[0].x * (i == 0) + a_in.c[0].y * (i == 1) + a_in.c[0].z * (i == 2);
		a[i][1] = a_in.c[1].x * (i == 0) + a_in.c[1].y * (i == 1) + a_in.c[1].z * (i == 2);
		a[i][2] = a_in.c[2].x * (i == 0) + a_in.c[2].y * (i == 1) + a_in.c[2].z * (i == 2);
	}
	Real e[3][3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };	// e[row][column]
	for (int sweep = 0; sweep < 12; sweep++) {
		const Real off = a[0][1] * a[0][1] + a[0][2] * a[0][2] + a[1][2] * a[1][2];
		const Real scale = a[0][0] * a[0][0] + a[1][1] * a[1][1] + a[2][2] * a[2][2];
		if (!(off > Real(1e-24) * scale) || off == 0)
			break;
		for (int p = 0; p < 2; p++)
			for (int q = p + 1; q < 3; q++) {
				if (a[p][q] == 0) continue;
				const Real theta = (a[q][q] - a[p][p]) / (2 * a[p][q]);
				const Real t = (theta >= 0 ? 1 : -1) / (std::fabs(theta) + std::sqrt(theta * theta + 1));
				const Real c = 1 / std::sqrt(t * t + 1), s = t * c;
				for (int k = 0; k < 3; k++) {		// a = J^T a J
					const Real akp = a[k][p], akq = a[k][q];
					a[k][p] = c * akp - s * akq;
					a[k][q] = s * akp + c * akq;
				}
				for (int k = 0; k < 3; k++) {
					const Real apk = a[p][k], aqk = a[q][k];
					a[p][k] = c * apk - s * aqk;
					a[q][k] = s * apk + c * aqk;
				}
				for (int k = 0; k < 3; k++) {
					const Real ekp = e[k][p], ekq = e[k][q];
					e[k][p] = c * ekp - s * ekq;
					e[k][q] = s * ekp + c * ekq;
				}
			}
	}
	int order[3] = { 0, 1, 2 };
	for (int i = 0; i < 3; i++)
		for (int j = i + 1; j < 3; j++)
			if (a[order[j]][order[j]] > a[order[i]][order[i]]) std::swap(order[i], order[j]);
	Vec3 col[3];
	for (int i = 0; i < 3; i++) {
		w[i] = a[order[i]][order[i]];
		col[i] = Vec3(e[0][order[i]], e[1][order[i]], e[2][order[i]]);
	}
	if (Dot(Cross(col[0], col[1]), col[2]) < 0)
		col[2] = -col[2];
	v = Mat3(col[0], col[1], col[2]);
}

// a unit vector at right angles to u
Vec3 AnyPerpendicular(const Vec3& u) {
	const Vec3 a = std::fabs(u.x) < Real(0.6) ? Vec3(1, 0, 0) : Vec3(0, 1, 0);
	return Normalize(Cross(u, a));
}

}	// namespace

Mat3 ProjectPositiveSemidefinite(const Mat3& h) {
	const Mat3 sym = Real(0.5) * (h + Transpose(h));
	// a positive definite matrix (all leading minors positive) stays as it is
	const Real m1 = sym.c[0].x, m2 = sym.c[0].x * sym.c[1].y - sym.c[1].x * sym.c[0].y;
	if (m1 > 0 && m2 > 0 && Determinant(sym) > 0)
		return sym;
	Real w[3];
	Mat3 v;
	SymmetricEigen(sym, w, v);
	Mat3 r;
	for (int i = 0; i < 3; i++)
		if (w[i] > 0)
			r += w[i] * OuterProduct(v.c[i], v.c[i]);
	return r;
}

Mat3 PolarRotation(const Mat3& f) {
	Real w[3];
	Mat3 v;
	SymmetricEigen(Transpose(f) * f, w, v);
	const Real tiny = Real(1e-12) * std::fmax(w[0], Real(1e-30));
	Vec3 u0 = f * v.c[0], u1 = f * v.c[1];
	const Real l0 = Length(u0);
	u0 = l0 > 0 ? u0 / l0 : Vec3(1, 0, 0);
	u1 = u1 - Dot(u1, u0) * u0;		// Gram-Schmidt: exact for a clean F, robust for a flat one
	const Real l1 = Length(u1);
	u1 = (w[1] > tiny && l1 > 0) ? u1 / l1 : AnyPerpendicular(u0);
	const Vec3 u2 = Cross(u0, u1);	// det U = +1; for det F < 0 sigma_3 is taken negative (flipped)
	return Mat3(u0, u1, u2) * Transpose(v);
}

void PolarRotation(const Vec3 f[2], Vec3 r[2]) {
	// the 2 x 2 F^T F, its eigenvectors in closed form
	const Real a = Dot(f[0], f[0]), b = Dot(f[0], f[1]), d = Dot(f[1], f[1]);
	const Real angle = Real(0.5) * std::atan2(2 * b, a - d);		// v0 = (cos, sin), the larger eigenvalue
	const Real c = std::cos(angle), s = std::sin(angle);
	Vec3 u0 = c * f[0] + s * f[1], u1 = -s * f[0] + c * f[1];
	const Real l0 = Length(u0);
	u0 = l0 > 0 ? u0 / l0 : Vec3(1, 0, 0);
	u1 = u1 - Dot(u1, u0) * u0;
	const Real l1 = Length(u1);
	u1 = l1 > Real(1e-9) * (l0 + Real(1e-30)) ? u1 / l1 : AnyPerpendicular(u0);
	// R = U V^T, V = [[c, -s], [s, c]]
	r[0] = c * u0 - s * u1;
	r[1] = s * u0 + c * u1;
}

// ---------------------------------------------------------------- energies as constraints

// XPBD [9]: E = 1/2 C^T alpha^-1 C, here one C with alpha = 1
bool EnergyConstraint(Real energy, const Vec3* gradient, int count, Real& value, Vec3* c_gradient) {
	value = std::sqrt(std::fmax(Real(0.0), Real(2.0) * energy));
	if (!(value > 0))
		return false;
	for (int i = 0; i < count; i++)
		c_gradient[i] = gradient[i] / value;
	return true;
}

}	// namespace opencloth
