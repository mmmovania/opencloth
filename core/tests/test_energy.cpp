// Last modified: 19 December 2026
// test_energy: the energies of opencloth/energy.h (#55). For springs, triangle
// bending and StVK triangles and tetrahedra, on random deformed shapes:
//   * the gradient against central differences of the energy
//   * the Hessian against central differences of the gradient, and symmetric
//   * at rest: zero energy and zero gradient
//   * a rigid rotation changes neither the energy nor (rotated) the gradient
//   * the clamped distance Hessian drops only the compressed part
//   * constraint forms: the bending constraint's gradient against differences,
//     and EnergyConstraint gives back the energy as C^2 / 2
//   * StvkVertex (one vertex's gradient and block, for VBD) is the same as
//     the full gradient and Hessian's diagonal block, its damping is zero for
//     a translation and its block positive semidefinite, and
//     ProjectPositiveSemidefinite keeps a positive definite block and sets
//     only the negative eigenvalues of another to 0
// plus the Lame parameters and a triangle stretched along one edge against
// the closed form. In float the differences are coarser, and so are the
// tolerances.
//
// Prints each failed check; returns 1 if any failed.
#include "opencloth/energy.h"

#include <cmath>
#include <cstdio>
#include <functional>
#include <vector>

using namespace opencloth;

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond); failures++; } } while (0)

#ifdef OPENCLOTH_FLOAT
const Real kStep = Real(1e-2), kTolerance = Real(3e-2);
#else
const Real kStep = Real(1e-5), kTolerance = Real(1e-6);
#endif

static unsigned seed = 12345;
static Real Random() {		// -1 .. 1
	seed = seed * 1664525u + 1013904223u;
	return Real((seed >> 8) & 0xffff) / Real(32767.5) - Real(1.0);
}
static Vec3 RandomVec(Real scale) { return Vec3(Random(), Random(), Random()) * scale; }

static Real Component(const Vec3& v, int c) { return c == 0 ? v.x : c == 1 ? v.y : v.z; }
static Vec3 Moved(Vec3 v, int c, Real d) {
	if (c == 0) v.x += d; else if (c == 1) v.y += d; else v.z += d;
	return v;
}

// |a - b| relative to the larger of |b| and 'floor'
static Real RelativeError(Real a, Real b, Real floor) { return std::fabs(a - b) / std::fmax(std::fabs(b), floor); }

// an energy of n particles: E, gradient, Hessian (h[i * n + j])
struct EnergyFunctions {
	int n;
	std::function<Real(const Vec3*)> energy;
	std::function<void(const Vec3*, Vec3*)> gradient;
	std::function<void(const Vec3*, Mat3*)> hessian;		// may be empty
};

// checks the gradient and the Hessian of 'e' at x against central differences
static void CheckDerivatives(const char* name, const EnergyFunctions& e, const std::vector<Vec3>& x0) {
	const int n = e.n;
	std::vector<Vec3> x = x0, g(n), gp(n), gm(n);
	e.gradient(x.data(), g.data());
	Real gscale = 0;
	for (const Vec3& v : g) gscale = std::fmax(gscale, Length(v));
	Real worst_g = 0, worst_h = 0, asym = 0;
	for (int i = 0; i < n; i++)
		for (int c = 0; c < 3; c++) {
			x[i] = Moved(x0[i], c, kStep);
			const Real ep = e.energy(x.data());
			x[i] = Moved(x0[i], c, -kStep);
			const Real em = e.energy(x.data());
			x[i] = x0[i];
			worst_g = std::fmax(worst_g, RelativeError((ep - em) / (2 * kStep), Component(g[i], c), gscale + Real(1e-3)));
		}
	if (e.hessian) {
		std::vector<Mat3> h(n * n);
		e.hessian(x.data(), h.data());
		Real hscale = 0;
		for (const Mat3& m : h)
			for (int c = 0; c < 3; c++) hscale = std::fmax(hscale, Length(m.c[c]));
		for (int j = 0; j < n; j++)
			for (int c = 0; c < 3; c++) {
				x[j] = Moved(x0[j], c, kStep);
				e.gradient(x.data(), gp.data());
				x[j] = Moved(x0[j], c, -kStep);
				e.gradient(x.data(), gm.data());
				x[j] = x0[j];
				for (int i = 0; i < n; i++) {
					const Vec3 fd = (gp[i] - gm[i]) / (2 * kStep);		// column c of block (i, j)
					const Vec3 col = h[i * n + j].c[c];
					for (int r = 0; r < 3; r++)
						worst_h = std::fmax(worst_h, RelativeError(Component(col, r), Component(fd, r), hscale + Real(1e-3)));
				}
			}
		for (int i = 0; i < n; i++)
			for (int j = 0; j < n; j++)
				for (int r = 0; r < 3; r++)
					for (int c = 0; c < 3; c++)
						asym = std::fmax(asym, std::fabs(Component(h[i * n + j].c[c], r) - Component(h[j * n + i].c[r], c)) /
						                         (hscale + Real(1e-3)));
	}
	std::printf("%-24s gradient %.2g, Hessian %.2g, asymmetry %.2g (relative)\n", name, double(worst_g), double(worst_h), double(asym));
	CHECK(worst_g < kTolerance);
	CHECK(worst_h < kTolerance);
	CHECK(asym < kTolerance);
}

// a rotation about an arbitrary axis
static Mat3 Rotation() {
	const Vec3 axis = Normalize(Vec3(Real(0.3), Real(-0.8), Real(0.5)));
	const Real a = Real(0.9), c = std::cos(a), s = std::sin(a);
	const Mat3 k(Vec3(0, axis.z, -axis.y), Vec3(-axis.z, 0, axis.x), Vec3(axis.y, -axis.x, 0));	// cross product matrix
	return Mat3(Real(1.0)) + s * k + (1 - c) * (k * k);
}

static void CheckRotation(const char* name, const EnergyFunctions& e, const std::vector<Vec3>& x) {
	const Mat3 r = Rotation();
	std::vector<Vec3> y(x.size()), g(x.size()), gy(x.size());
	for (std::size_t i = 0; i < x.size(); i++) y[i] = r * x[i];
	const Real ex = e.energy(x.data()), ey = e.energy(y.data());
	e.gradient(x.data(), g.data());
	e.gradient(y.data(), gy.data());
	Real worst = 0, scale = 0;
	for (std::size_t i = 0; i < x.size(); i++) {
		worst = std::fmax(worst, Length(r * g[i] - gy[i]));
		scale = std::fmax(scale, Length(g[i]));
	}
	CHECK(RelativeError(ey, ex, Real(1e-6)) < Real(1e-4));
	CHECK(worst <= Real(1e-4) * (scale + Real(1e-6)));
	(void)name;
}

// tolerance: the largest gradient allowed (N); rounding grows with the coordinates
static void CheckRest(const char* name, const EnergyFunctions& e, const std::vector<Vec3>& x, Real tolerance = Real(1e-4)) {
	std::vector<Vec3> g(x.size());
	e.gradient(x.data(), g.data());
	Real worst = 0;
	for (const Vec3& v : g) worst = std::fmax(worst, Length(v));
	const Real en = e.energy(x.data());
	if (!(std::fabs(en) < Real(1e-6) && worst < tolerance))
		std::printf("%s at rest: energy %g, gradient %g\n", name, double(en), double(worst));
	CHECK(std::fabs(en) < Real(1e-6));
	CHECK(worst < tolerance);
}

// ---------------------------------------------------------------- the energies

static void TestSpring() {
	const Vec3 a(0, 0, 0), b(Real(1.0), Real(0.2), Real(-0.1));
	const Real rest = Real(0.8), ks = Real(500.0);
	for (int clamp = 0; clamp < 2; clamp++) {
		EnergyFunctions e;
		e.n = 2;
		e.energy = [=](const Vec3* x) { return SpringEnergy(x[0], x[1], rest, ks); };
		e.gradient = [=](const Vec3* x, Vec3* g) { SpringGradient(x[0], x[1], rest, ks, g); };
		e.hessian = [=](const Vec3* x, Mat3* h) {
			Mat3 hh[2][2];
			SpringHessian(x[0], x[1], rest, ks, false, hh);
			for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) h[i * 2 + j] = hh[i][j];
		};
		if (clamp == 0) {
			CheckDerivatives("spring (stretched)", e, { a, b });
			CheckDerivatives("spring (compressed)", e, { a, b * Real(0.5) });
			CheckRotation("spring", e, { a + Vec3(1, 2, 3), b });
			CheckRest("spring", e, { a, Normalize(b) * rest });
		}
	}
	// clamped: the same when stretched, only n n^T when compressed
	const Mat3 full = DistanceHessian(b, rest, ks, false), clamped = DistanceHessian(b, rest, ks, true);
	CHECK(Length(full.c[0] - clamped.c[0]) + Length(full.c[1] - clamped.c[1]) + Length(full.c[2] - clamped.c[2]) < Real(1e-4));
	const Vec3 short_u = b * Real(0.5);
	const Mat3 c2 = DistanceHessian(short_u, rest, ks, true);
	const Vec3 n = Normalize(short_u), side = Normalize(Cross(n, Vec3(0, 0, 1)));
	CHECK(std::fabs(Dot(n, c2 * n) - ks) < Real(1e-2));		// along: ks
	CHECK(std::fabs(Dot(side, c2 * side)) < Real(1e-3));		// across: nothing
	CHECK(Dot(side, DistanceHessian(short_u, rest, ks, false) * side) < 0);		// unclamped: negative
}

static void TestBending() {
	const Vec3 a(0, 0, 0), b(Real(1.0), 0, 0), c(Real(0.5), Real(0.6), Real(0.2));
	const Real rest = Real(0.3), k = Real(40.0);
	EnergyFunctions e;
	e.n = 3;
	e.energy = [=](const Vec3* x) { return BendingEnergy(x[0], x[1], x[2], rest, k); };
	e.gradient = [=](const Vec3* x, Vec3* g) { BendingGradient(x[0], x[1], x[2], rest, k, g); };
	e.hessian = [=](const Vec3* x, Mat3* h) {
		Mat3 hh[3][3];
		BendingHessian(x[0], x[1], x[2], rest, k, false, hh);
		for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) h[i * 3 + j] = hh[i][j];
	};
	CheckDerivatives("triangle bending", e, { a, b, c });
	CheckRotation("triangle bending", e, { a, b, c });
	// the constraint: C = |u| - rest, gradient against differences of C
	Real value;
	Vec3 g[3];
	CHECK(EvalBendingConstraint(a, b, c, rest, value, g));
	const Vec3 x0[3] = { a, b, c };
	Real worst = 0;
	for (int i = 0; i < 3; i++)
		for (int d = 0; d < 3; d++) {
			Vec3 xp[3] = { x0[0], x0[1], x0[2] }, xm[3] = { x0[0], x0[1], x0[2] };
			xp[i] = Moved(xp[i], d, kStep);
			xm[i] = Moved(xm[i], d, -kStep);
			const Real cp = Length(BendingVector(xp[0], xp[1], xp[2])) - rest, cm = Length(BendingVector(xm[0], xm[1], xm[2])) - rest;
			worst = std::fmax(worst, std::fabs((cp - cm) / (2 * kStep) - Component(g[i], d)));
		}
	CHECK(worst < kTolerance);
	CHECK(std::fabs(Real(0.5) * k * value * value - BendingEnergy(a, b, c, rest, k)) < Real(1e-4));
	// the gradients sum to zero: no net force
	CHECK(Length(g[0] + g[1] + g[2]) < Real(1e-5));
}

static void TestLame() {
	const Lame v = LameFromYoung(Real(1000.0), Real(0.25));
	CHECK(std::fabs(v.mu - Real(400.0)) < Real(1e-3));
	CHECK(std::fabs(v.lambda - Real(400.0)) < Real(1e-3));
	const Lame m = MembraneLameFromYoung(Real(1000.0), Real(0.25));
	CHECK(std::fabs(m.mu - Real(400.0)) < Real(1e-3));
	CHECK(std::fabs(m.lambda - Real(1000.0) * Real(0.25) / (1 - Real(0.0625))) < Real(1e-3));
	// plane stress: the membrane lambda is 2 mu lambda / (lambda + 2 mu) of the volume's
	CHECK(std::fabs(m.lambda - 2 * v.mu * v.lambda / (v.lambda + 2 * v.mu)) < Real(1e-3));
}

static void TestTriangle() {
	// a right triangle, tilted out of the xy plane
	const Vec3 r0(Real(0.1), 0, Real(0.2)), r1(Real(1.1), Real(0.1), Real(0.2)), r2(Real(0.05), Real(0.5), Real(0.5));		// r2 - r0 = (-0.05, 0.5, 0.3), at a right angle to r1 - r0
	TriangleRest rest;
	CHECK(MakeTriangleRest(r0, r1, r2, rest));
	CHECK(std::fabs(rest.area - Real(0.5) * Length(Cross(r1 - r0, r2 - r0))) < Real(1e-5));
	const Lame m = MembraneLameFromYoung(Real(2000.0), Real(0.3));
	EnergyFunctions e;
	e.n = 3;
	e.energy = [=](const Vec3* x) { return StvkEnergy(rest, m, x); };
	e.gradient = [=](const Vec3* x, Vec3* g) { StvkGradient(rest, m, x, g); };
	e.hessian = [=](const Vec3* x, Mat3* h) {
		Mat3 hh[3][3];
		StvkHessian(rest, m, x, hh);
		for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) h[i * 3 + j] = hh[i][j];
	};
	CheckRest("StVK triangle", e, { r0, r1, r2 });
	std::vector<Vec3> x = { r0 + RandomVec(Real(0.1)), r1 + RandomVec(Real(0.1)), r2 + RandomVec(Real(0.1)) };
	CheckDerivatives("StVK triangle", e, x);
	CheckDerivatives("StVK triangle (squashed)", e, { r0, r0 + (r1 - r0) * Real(0.6), r2 });
	CheckRotation("StVK triangle", e, x);
	// in-plane rotation of the rest shape changes nothing either
	CheckRest("StVK triangle (moved)", e, { r0 + Vec3(5, 0, 0), r1 + Vec3(5, 0, 0), r2 + Vec3(5, 0, 0) }, Real(1e-3));
	// stretched by s along its first edge (a right triangle, so along a rest axis):
	// G = diag((s^2 - 1)/2, 0), E = A (mu + lambda/2) G11^2
	const Real s = Real(1.2), g11 = (s * s - 1) / 2;
	const Vec3 y[3] = { r0, r0 + (r1 - r0) * s, r2 };
	const Real expected = rest.area * (m.mu + m.lambda / 2) * g11 * g11;
	CHECK(RelativeError(StvkEnergy(rest, m, y), expected, Real(1e-9)) < Real(1e-4));
	// the gradients sum to zero
	Vec3 g[3];
	StvkGradient(rest, m, x.data(), g);
	CHECK(Length(g[0] + g[1] + g[2]) < Real(1e-3) * (Length(g[0]) + Real(1e-6)));
	// a degenerate triangle has no rest shape
	TriangleRest bad;
	CHECK(!MakeTriangleRest(r0, r1, r0 + (r1 - r0) * Real(2.0), bad));
}

static void TestTet() {
	const Vec3 r0(0, 0, 0), r1(Real(1.0), 0, 0), r2(0, Real(1.0), 0), r3(Real(0.2), Real(0.1), Real(0.8));
	TetRest rest;
	CHECK(MakeTetRest(r0, r1, r2, r3, rest));
	CHECK(std::fabs(rest.volume - Real(0.8) / 6) < Real(1e-5));
	TetRest inverted;
	CHECK(!MakeTetRest(r0, r2, r1, r3, inverted));
	const Lame m = LameFromYoung(Real(1e4), Real(0.35));
	EnergyFunctions e;
	e.n = 4;
	e.energy = [=](const Vec3* x) { return StvkEnergy(rest, m, x); };
	e.gradient = [=](const Vec3* x, Vec3* g) { StvkGradient(rest, m, x, g); };
	e.hessian = [=](const Vec3* x, Mat3* h) {
		Mat3 hh[4][4];
		StvkHessian(rest, m, x, hh);
		for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) h[i * 4 + j] = hh[i][j];
	};
	CheckRest("StVK tetrahedron", e, { r0, r1, r2, r3 });
	std::vector<Vec3> x = { r0 + RandomVec(Real(0.1)), r1 + RandomVec(Real(0.1)), r2 + RandomVec(Real(0.1)), r3 + RandomVec(Real(0.1)) };
	CheckDerivatives("StVK tetrahedron", e, x);
	CheckRotation("StVK tetrahedron", e, x);
	// F of a uniform scaling s is s I: G = (s^2 - 1)/2 I, E = V (3 mu + 9 lambda/2) G^2
	const Real s = Real(1.1), g = (s * s - 1) / 2;
	const Vec3 y[4] = { r0 * s, r1 * s, r2 * s, r3 * s };
	const Mat3 f = DeformationGradient(rest, y);
	CHECK(std::fabs(f.c[0].x - s) < Real(1e-5) && std::fabs(f.c[1].y - s) < Real(1e-5) && std::fabs(f.c[0].y) < Real(1e-5));
	CHECK(RelativeError(StvkEnergy(rest, m, y), rest.volume * (3 * m.mu + Real(4.5) * m.lambda) * g * g, Real(1e-9)) < Real(1e-4));
}

static void TestEnergyConstraint() {
	const Vec3 r0(0, 0, 0), r1(Real(1.0), 0, 0), r2(0, Real(1.0), 0);
	TriangleRest rest;
	MakeTriangleRest(r0, r1, r2, rest);
	const Lame m = MembraneLameFromYoung(Real(100.0), Real(0.3));
	const Vec3 x[3] = { r0, r1 * Real(1.3), r2 + Vec3(0, 0, Real(0.2)) };
	const Real energy = StvkEnergy(rest, m, x);
	Vec3 g[3], gc[3];
	StvkGradient(rest, m, x, g);
	Real c;
	CHECK(EnergyConstraint(energy, g, 3, c, gc));
	CHECK(std::fabs(Real(0.5) * c * c - energy) < Real(1e-4) * energy);
	// dC/dx = dE/dx / C: C times its gradient is the energy's gradient
	CHECK(Length(gc[1] * c - g[1]) < Real(1e-4) * Length(g[1]));
	Real zero;
	CHECK(!EnergyConstraint(Real(0.0), g, 3, zero, gc));
}

static Real MaxDiff(const Mat3& a, const Mat3& b) {
	Real d = 0;
	for (int c = 0; c < 3; c++) d = std::fmax(d, Length(a.c[c] - b.c[c]));
	return d;
}

static void TestVertexBlocks() {
	const Lame m = LameFromYoung(1000, Real(0.3));
	for (int trial = 0; trial < 5; trial++) {
		Vec3 xt[3] = { Vec3(0, 0, 0), Vec3(1, 0, 0), Vec3(0, 1, 0) };
		TriangleRest tr;
		CHECK(MakeTriangleRest(xt[0], xt[1], xt[2], tr));
		for (Vec3& v : xt) v += RandomVec(Real(0.3));
		Vec3 g[3];
		Mat3 h[3][3];
		StvkGradient(tr, m, xt, g);
		StvkHessian(tr, m, xt, h);
		for (int v = 0; v < 3; v++) {
			Vec3 gv;
			Mat3 hv;
			StvkVertex(tr, m, xt, v, gv, hv);
			CHECK(Length(gv - g[v]) <= kTolerance * (Real(1.0) + Length(g[v])));
			CHECK(MaxDiff(hv, h[v][v]) <= kTolerance * Real(1000.0));
		}
		// the damping: none for a translation, and a positive semidefinite block
		{
			const Vec3 shift[3] = { Vec3(1, 2, 3), Vec3(1, 2, 3), Vec3(1, 2, 3) };
			Vec3 gv, damp_dx;
			Mat3 hv, damp;
			StvkVertex(tr, m, xt, 1, gv, hv, shift, &damp_dx, &damp);
			CHECK(Length(damp_dx) <= kTolerance * Real(1000.0));
			CHECK(MaxDiff(ProjectPositiveSemidefinite(damp), damp) <= kTolerance * Real(1000.0));
		}
		Vec3 xs[4] = { Vec3(0, 0, 0), Vec3(1, 0, 0), Vec3(0, 1, 0), Vec3(0, 0, 1) };
		TetRest te;
		CHECK(MakeTetRest(xs[0], xs[1], xs[2], xs[3], te));
		for (Vec3& v : xs) v += RandomVec(Real(0.3));
		Vec3 g4[4];
		Mat3 h4[4][4];
		StvkGradient(te, m, xs, g4);
		StvkHessian(te, m, xs, h4);
		for (int v = 0; v < 4; v++) {
			Vec3 gv;
			Mat3 hv;
			StvkVertex(te, m, xs, v, gv, hv);
			CHECK(Length(gv - g4[v]) <= kTolerance * (Real(1.0) + Length(g4[v])));
			CHECK(MaxDiff(hv, h4[v][v]) <= kTolerance * Real(1000.0));
		}
	}
	// a rotation R and diag(w): R diag(w) R^T
	const Real c = std::cos(Real(0.7)), s = std::sin(Real(0.7));
	const Mat3 r = Mat3(Vec3(c, s, 0), Vec3(-s, c, 0), Vec3(0, 0, 1)) * Mat3(Vec3(1, 0, 0), Vec3(0, c, s), Vec3(0, -s, c));
	auto make = [&](Real a, Real b, Real d) { return r * Mat3(Vec3(a, 0, 0), Vec3(0, b, 0), Vec3(0, 0, d)) * Transpose(r); };
	const Mat3 pd = make(2, 1, 3);
	CHECK(MaxDiff(ProjectPositiveSemidefinite(pd), pd) <= kTolerance);
	CHECK(MaxDiff(ProjectPositiveSemidefinite(make(2, -1, 3)), make(2, 0, 3)) <= kTolerance * Real(10.0));
	CHECK(MaxDiff(ProjectPositiveSemidefinite(make(-2, -1, -3)), Mat3()) <= kTolerance * Real(10.0));
}

int main() {
	TestSpring();
	TestBending();
	TestLame();
	TestTriangle();
	TestTet();
	TestEnergyConstraint();
	TestVertexBlocks();
	if (failures)
		std::printf("%d check(s) failed\n", failures);
	else
		std::printf("all checks passed\n");
	return failures ? 1 : 0;
}
