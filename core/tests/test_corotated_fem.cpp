// Last modified: 26 December 2026
// test_corotated_fem: corotated linear finite elements (#57), and the GPU's CPU twin (#81).
//   * PolarRotation: a proper rotation with R^T F symmetric, also for an
//     inverted tetrahedron (det F < 0), a flat one, and a triangle's 3 x 2 F
//   * a body at rest has no elastic force or energy
//   * a rigid rotation and translation cost nothing with stiffness warping,
//     for tetrahedra and triangles; without it they do
//   * for a small deformation the corotated energy is the linear (and the
//     St. Venant-Kirchhoff) one, against opencloth/energy.h
//   * the 0.1 demo's block (E 5 MPa, plastic) against OpenCloth_CoRotated_Linear_FEM
//     after one second: within 1 cm. The demo stopped its conjugate gradients
//     after 20 iterations, before they converged, which damps the swing; the
//     core solves to its tolerance and its block sags about 4 mm further.
//   * the cantilever settles near its static sag, and a hanging cloth of
//     triangles stays finite and settles
//   * the debug view's element states: nothing at rest, the angle of a
//     rigid turn, a stretch's strain and von Mises stress
//
// Prints each failed check; returns 1 if any failed.
#include "opencloth/corotated_fem.h"
#include "opencloth/list_corotated_fem.h"
#include "opencloth/energy.h"
#include "opencloth/tet_mesh.h"
#include "reference_0_1.h"

#include <cmath>
#include <cstdio>

using namespace opencloth;

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond); failures++; } } while (0)

#ifdef OPENCLOTH_FLOAT
const Real kEps = Real(2e-3);
const Real kRounding = Real(1e-4);		// float rounding of forces, relative to E times an area
#else
const Real kEps = Real(1e-6);
const Real kRounding = Real(1e-9);
#endif

static Real MaxAbs(const Mat3& m) {
	Real a = 0;
	for (int c = 0; c < 3; c++) a = std::fmax(a, std::fmax(std::fabs(m.c[c].x), std::fmax(std::fabs(m.c[c].y), std::fabs(m.c[c].z))));
	return a;
}
static Mat3 RotationAbout(Vec3 axis, Real angle) {
	axis = Normalize(axis);
	const Real c = std::cos(angle), s = std::sin(angle);
	const Mat3 k(Vec3(0, axis.z, -axis.y), Vec3(-axis.z, 0, axis.x), Vec3(axis.y, -axis.x, 0));
	return Mat3(Real(1.0)) + s * k + (1 - c) * (k * k);
}

static void CheckRotation(const Mat3& r, const char* what) {
	const Real orth = MaxAbs(Transpose(r) * r - Mat3(Real(1.0)));
	const Real det = Determinant(r);
	if (!(orth < kEps && std::fabs(det - 1) < kEps))
		std::printf("%s: |R^T R - I| %g, det %g\n", what, double(orth), double(det));
	CHECK(orth < kEps);
	CHECK(std::fabs(det - 1) < kEps);
}

static void TestPolar() {
	// F = Q S with S symmetric positive definite: R must be Q
	const Mat3 q = RotationAbout(Vec3(Real(0.3), Real(1.0), -Real(0.4)), Real(1.1));
	const Mat3 s(Vec3(Real(1.3), Real(0.2), Real(0.1)), Vec3(Real(0.2), Real(0.8), -Real(0.15)), Vec3(Real(0.1), -Real(0.15), Real(1.1)));
	const Mat3 r = PolarRotation(q * s);
	CheckRotation(r, "polar");
	CHECK(MaxAbs(r - q) < kEps * 10);
	// inverted: F = Q S with a reflection; R stays a rotation, R^T F symmetric
	const Mat3 flip(Vec3(1, 0, 0), Vec3(0, 1, 0), Vec3(0, 0, -Real(0.5)));
	const Mat3 ri = PolarRotation(q * flip);
	CheckRotation(ri, "polar, inverted");
	const Mat3 si = Transpose(ri) * (q * flip);
	CHECK(MaxAbs(si - Transpose(si)) < kEps * 10);
	// flat: one direction squashed to nothing
	const Mat3 flat(Vec3(1, 0, 0), Vec3(0, 1, 0), Vec3(0, 0, 0));
	CheckRotation(PolarRotation(q * flat), "polar, flat");
	// a triangle's F (3 x 2): R's columns orthonormal and R^T F symmetric
	const Vec3 f[2] = { q * Vec3(Real(1.2), Real(0.1), 0), q * Vec3(Real(0.1), Real(0.7), 0) };
	Vec3 r2[2];
	PolarRotation(f, r2);
	CHECK(std::fabs(Length(r2[0]) - 1) < kEps && std::fabs(Length(r2[1]) - 1) < kEps && std::fabs(Dot(r2[0], r2[1])) < kEps);
	CHECK(std::fabs(Dot(r2[0], f[1]) - Dot(r2[1], f[0])) < kEps * 10);
	CHECK(Length(r2[0] - q * Vec3(1, 0, 0)) < kEps * 10 && Length(r2[1] - q * Vec3(0, 1, 0)) < kEps * 10);
}

static Real MaxForce(const Vec3Array& f) {
	Real m = 0;
	for (std::size_t i = 0; i < f.size(); i++) m = std::fmax(m, std::sqrt(f.x[i] * f.x[i] + f.y[i] * f.y[i] + f.z[i] * f.z[i]));
	return m;
}

// moves every particle rigidly: rotated about the origin by r, then shifted
static void Rigid(ParticleData& p, const Mat3& r, const Vec3& shift) {
	for (std::size_t i = 0; i < p.size(); i++) {
		const Vec3 x = r * Vec3(p.x[i], p.y[i], p.z[i]) + shift;
		p.set_position(i, x.x, x.y, x.z);
	}
}

static void TestRigid() {
	const Mat3 r = RotationAbout(Vec3(1, 2, 3), Real(1.6));
	for (int kind = 0; kind < 2; kind++) {
		Cloth body;
		CorotatedFem fem;
		if (kind == 0) {
			body = MakeTetBlock(TetBlockDesc());
			fem.InitTets(body, Real(5e6), Real(0.33));
		} else {
			GridDesc g;
			g.nx = g.ny = 6;
			body = MakeGrid(g);
			fem.InitTriangles(body, Real(1000.0), Real(0.3), Real(0.0), Real(0.0));
		}
		const char* name = kind == 0 ? "tetrahedra" : "triangles";
		ParticleData& p = body.particles;
		Vec3Array f;
		fem.ElasticForces(p, f);
		const Real at_rest = MaxForce(f);
		const Real force_scale = kind == 0 ? Real(5e6) * Real(0.01) : Real(1000.0) * Real(0.67);	// E times a cell's area (or length)
		CHECK(at_rest < kRounding * force_scale);
		CHECK(std::fabs(fem.ElasticEnergy(p)) < kRounding * force_scale);
		Rigid(p, r, Vec3(Real(0.5), -Real(2.0), Real(1.0)));
		fem.ElasticForces(p, f);
		const Real rotated = MaxForce(f);
		const Real energy = fem.ElasticEnergy(p);
		fem.stiffness_warping = false;
		fem.ElasticForces(p, f);
		const Real unwarped = MaxForce(f);
		std::printf("%-10s rigidly moved: largest elastic force %.3g N with stiffness warping, %.3g N without\n", name,
		            double(rotated), double(unwarped));
		CHECK(rotated < Real(10.0) * kRounding * force_scale);
		CHECK(unwarped > Real(0.1) * force_scale);		// a rotation costs that much without warping
		CHECK(std::fabs(energy) < Real(10.0) * kRounding * force_scale);
	}
}

// small deformations: the corotated energy is the linear one, as St. Venant-Kirchhoff's
static void TestSmallStrain() {
	const Real young = Real(1e4), poisson = Real(0.3), e = Real(1e-3);
	// one tetrahedron
	{
		Cloth body;
		body.particles.resize(4);
		const Vec3 x[4] = { Vec3(0, 0, 0), Vec3(1, 0, 0), Vec3(0, 1, 0), Vec3(Real(0.2), Real(0.1), Real(0.9)) };
		for (int i = 0; i < 4; i++) { body.particles.set_position(i, x[i].x, x[i].y, x[i].z); body.particles.set_mass(i, 1); }
		body.tets = { 0, 1, 2, 3 };
		CorotatedFem fem;
		fem.InitTets(body, young, poisson);
		TetRest rest;
		MakeTetRest(x[0], x[1], x[2], x[3], rest);
		// a symmetric strain (a pure deformation, no rotation)
		const Mat3 g(Vec3(e, Real(0.3) * e, 0), Vec3(Real(0.3) * e, -Real(0.5) * e, Real(0.2) * e), Vec3(0, Real(0.2) * e, Real(0.7) * e));
		Vec3 y[4];
		for (int i = 0; i < 4; i++) {
			y[i] = x[i] + g * x[i];
			body.particles.set_position(i, y[i].x, y[i].y, y[i].z);
		}
		const Real ec = fem.ElasticEnergy(body.particles), es = StvkEnergy(rest, LameFromYoung(young, poisson), y);
		std::printf("tetrahedron, strain 1e-3: corotated energy %.6g J, StVK %.6g J\n", double(ec), double(es));
		CHECK(std::fabs(ec - es) < Real(1e-2) * es);
	}
	// one triangle, tilted
	{
		Cloth cloth;
		cloth.particles.resize(3);
		const Mat3 q = RotationAbout(Vec3(1, 1, 0), Real(0.7));
		const Vec3 x[3] = { q * Vec3(0, 0, 0), q * Vec3(1, 0, 0), q * Vec3(Real(0.3), Real(0.8), 0) };
		for (int i = 0; i < 3; i++) { cloth.particles.set_position(i, x[i].x, x[i].y, x[i].z); cloth.particles.set_mass(i, 1); }
		cloth.triangles = { 0, 1, 2 };
		CorotatedFem fem;
		fem.InitTriangles(cloth, young, poisson, 0, 0);
		TriangleRest rest;
		MakeTriangleRest(x[0], x[1], x[2], rest);
		// stretched in its plane: e along the first in-plane axis, -0.4 e along the second
		const Mat3 g = q * Mat3(Vec3(e, Real(0.2) * e, 0), Vec3(Real(0.2) * e, -Real(0.4) * e, 0), Vec3(0, 0, 0)) * Transpose(q);
		Vec3 y[3];
		for (int i = 0; i < 3; i++) {
			y[i] = x[i] + g * (x[i] - x[0]);
			cloth.particles.set_position(i, y[i].x, y[i].y, y[i].z);
		}
		const Real ec = fem.ElasticEnergy(cloth.particles), es = StvkEnergy(rest, MembraneLameFromYoung(young, poisson), y);
		std::printf("triangle, strain 1e-3: corotated energy %.6g J, StVK %.6g J\n", double(ec), double(es));
		CHECK(std::fabs(ec - es) < Real(1e-2) * es);
	}
}

// the 0.1 demo's block
static void TestAgainstDemo() {
	const TetBlockDesc d;		// 10 x 3 x 3 cubes of 10 cm, 1000 kg/m^3
	Cloth body = MakeTetBlock(d);
	for (int j = 0; j <= d.nz; j++)
		for (int k = 0; k <= d.ny; k++)
			body.Pin(TetBlockIndex(d, 0, j, k));
	CorotatedFem fem;
	fem.plasticity = true;		// the demo's: yield 0.04, creep 0.2, at most 0.2
	fem.InitTets(body, Real(5e6), Real(0.33));
	ParticleData& p = body.particles;
	for (int s = 0; s < 60; s++)
		fem.Step(p, Vec3(0, -Real(9.81), 0), MouseDrag(), Real(1.0) / Real(60.0));
	Real worst = 0;
	for (int s = 0; s < 8; s++) {
		const int i = reference_0_1::kFemSamples[s];
		const Real dd[3] = { p.x[i] - reference_0_1::kCorotatedFem[s][0], p.y[i] - reference_0_1::kCorotatedFem[s][1],
		                     p.z[i] - reference_0_1::kCorotatedFem[s][2] };
		for (int k = 0; k < 3; k++) worst = std::fmax(worst, std::fabs(dd[k]));
	}
	const int tip = TetBlockIndex(d, d.nx, 0, 0);
	std::printf("the 0.1 block after 1 s: largest difference from the demo %.4f m (tip at y = %.4f, the demo's %.4f)\n",
	            double(worst), double(p.y[tip]), double(reference_0_1::kCorotatedFem[4][1]));
	CHECK(worst < Real(0.01));

	// let it settle (no plasticity, more damping): the tip's sag against a beam
	// w L^4 / (8 E I); linear tetrahedra are stiffer than the beam, so less
	Cloth beam = MakeTetBlock(d);
	for (int j = 0; j <= d.nz; j++)
		for (int k = 0; k <= d.ny; k++)
			beam.Pin(TetBlockIndex(d, 0, j, k));
	CorotatedFem settle;
	settle.mass_damping = Real(10.0);
	settle.InitTets(beam, Real(5e6), Real(0.33));
	for (int s = 0; s < 600; s++)
		settle.Step(beam.particles, Vec3(0, -Real(9.81), 0), MouseDrag(), Real(1.0) / Real(60.0));
	const Real sag = Real(0.5) - beam.particles.y[tip];
	const Real w = Real(1000.0 * 9.81 * 0.09), inertia = Real(0.3 * 0.3 * 0.3 * 0.3 / 12.0);
	const Real beam_sag = w / (8 * Real(5e6) * inertia);
	std::printf("settled sag %.4f m; Euler-Bernoulli beam %.4f m\n", double(sag), double(beam_sag));
	CHECK(sag > Real(0.5) * beam_sag && sag < Real(1.1) * beam_sag);
}

static void TestCloth() {
	GridDesc g;
	g.nx = g.ny = 20;
	g.origin[0] = -2; g.origin[1] = 5; g.origin[2] = 0;
	Cloth cloth = MakeGrid(g);
	cloth.Pin(0);
	cloth.Pin(20);
	CorotatedFem fem;
	fem.InitTriangles(cloth, Real(1000.0), Real(0.3), Real(600.0), -Real(2.0));
	ParticleData& p = cloth.particles;
	// at rest without gravity it stays put
	ParticleData still = p;
	fem.Step(still, Vec3(0, 0, 0), MouseDrag(), Real(1.0) / Real(60.0));
	Real moved = 0;
	for (std::size_t i = 0; i < p.size(); i++) moved = std::fmax(moved, std::fabs(still.y[i] - p.y[i]) + std::fabs(still.x[i] - p.x[i]));
	CHECK(moved < Real(100.0) * kRounding);
	bool finite = true;
	Real kinetic = 0;
	for (int s = 0; s < 600; s++) {
		fem.Step(p, Vec3(0, -Real(9.81), 0), MouseDrag(), Real(1.0) / Real(60.0));
		kinetic = 0;
		for (std::size_t i = 0; i < p.size(); i++) {
			finite = finite && std::isfinite(p.x[i] + p.y[i] + p.z[i]);
			kinetic += Real(0.5) * p.mass[i] * (p.vx[i] * p.vx[i] + p.vy[i] * p.vy[i] + p.vz[i] * p.vz[i]);
		}
	}
	// it hangs: the free corners below the pinned ones, no edge stretched far
	Real worst = 0;
	for (std::size_t e = 0; e < cloth.num_edges(); e++)
		worst = std::fmax(worst, p.distance(cloth.edges[2 * e], cloth.edges[2 * e + 1]) / cloth.edge_rest[e]);
	std::printf("cloth of triangles after 10 s: kinetic energy %.3g J, most stretched edge %.3f of its rest length\n",
	            double(kinetic), double(worst));
	CHECK(finite);
	CHECK(kinetic < Real(0.01));
	CHECK(p.y[440] < Real(1.5) && worst < Real(1.2));
}

// the debug view's numbers: none at rest, the angle of a rigid turn, a
// stretch's strain and stress
static void TestElementStates() {
	const TetBlockDesc d;
	Cloth body = MakeTetBlock(d);
	CorotatedFem fem;
	const Real young = Real(1e4), poisson = Real(0.3);
	fem.InitTets(body, young, poisson);
	std::vector<CorotatedFem::ElementState> st;
	fem.ElementStates(body.particles, st);
	Real worst = 0;
	for (const auto& e : st)
		worst = std::fmax(worst, std::fabs(e.strain) + std::fabs(e.stress) / young + std::fabs(e.volume_ratio - 1) + e.angle);
	CHECK(st.size() == body.num_tets() && worst < kEps * 10);
	// turned rigidly by 0.7 rad: no strain, every element turned 0.7 rad
	Rigid(body.particles, RotationAbout(Vec3(1, 1, 0), Real(0.7)), Vec3(1, 2, 3));
	fem.ElementStates(body.particles, st);
	Real strain = 0, angle_error = 0;
	for (const auto& e : st) {
		strain = std::fmax(strain, e.strain);
		angle_error = std::fmax(angle_error, std::fabs(e.angle - Real(0.7)));
	}
	CHECK(strain < kEps * 10 && angle_error < kEps * 100);
	// a cloth stretched by 1 % along x: strain 0.01 along x in every triangle;
	// plane stress sigma_xx = (lambda + 2 mu) e, sigma_yy = lambda e, von
	// Mises sqrt(sxx^2 - sxx syy + syy^2)
	GridDesc g;
	g.nx = g.ny = 4;
	Cloth cloth = MakeGrid(g);
	CorotatedFem membrane;
	membrane.InitTriangles(cloth, young, poisson, 0, 0);
	for (std::size_t i = 0; i < cloth.particles.size(); i++)
		cloth.particles.x[i] = cloth.particles.x[i] * Real(1.01);
	membrane.ElementStates(cloth.particles, st);
	const Lame m = MembraneLameFromYoung(young, poisson);
	const Real sxx = (m.lambda + 2 * m.mu) * Real(0.01), syy = m.lambda * Real(0.01);
	const Real vm = std::sqrt(sxx * sxx - sxx * syy + syy * syy);
	Real strain_error = 0, stress_error = 0;
	for (const auto& e : st) {
		strain_error = std::fmax(strain_error, std::fabs(e.strain - Real(0.01)));
		stress_error = std::fmax(stress_error, std::fabs(e.stress - vm) / vm);
		CHECK(std::fabs(e.volume_ratio - Real(1.01)) < Real(1e-4));
	}
	std::printf("element states: a 1 %% stretch gives strain %.4g (off by %.2g), von Mises %.4g N/m (off by %.2g)\n",
	            double(st[0].strain), double(strain_error), double(st[0].stress), double(stress_error));
	CHECK(strain_error < Real(1e-4) && stress_error < Real(1e-3));
}

// the GPU's CPU twin (#81): opencloth::ListCorotatedFem, its tetrahedra
// gathered from lists and solved with the GPU's plain conjugate gradients,
// equals CorotatedFem's steps once both solvers converge, with the mouse too
static void TestListTwin() {
	const TetBlockDesc d;
	Cloth a = MakeTetBlock(d);
	for (int j = 0; j <= d.nz; j++)
		for (int k = 0; k <= d.ny; k++)
			a.Pin(TetBlockIndex(d, 0, j, k));
	Cloth b = a;
	CorotatedFem fem;
	fem.tolerance = Real(1e-10);
	fem.max_iterations = 2000;
	fem.InitTets(a, Real(5e6), Real(0.33));
	ListCorotatedFem twin;
	twin.young = Real(5e6);
	twin.poisson = Real(0.33);
	twin.iterations = 400;
	twin.tolerance = Real(1e-10);
	twin.Init(b);
	MouseDrag mouse;
	mouse.index = int(a.particles.size()) - 1;		// the free end's last corner
	mouse.target = Vec3(Real(1.2), Real(0.8), 0);
	twin.mouse = mouse.spring;
	auto none = [](Real*, Real*, Real*, std::size_t) {};
	Real worst = 0;
	for (int s = 0; s < 30; s++) {
		fem.Step(a.particles, Vec3(0, -Real(9.81), 0), mouse, Real(1) / 60);
		twin.Step(b.particles, Vec3(0, -Real(9.81), 0), Real(1) / 60, mouse.index, mouse.target, none);
	}
	for (std::size_t i = 0; i < a.particles.size(); i++)
		worst = std::fmax(worst, Length(Vec3(a.particles.x[i] - b.particles.x[i], a.particles.y[i] - b.particles.y[i], a.particles.z[i] - b.particles.z[i])));
	std::printf("list twin: 30 steps with the mouse, %.3g m from CorotatedFem\n", double(worst));
	// the same sums in another order: rounding only (float: 0.1 mm, its own solves' tolerance)
	CHECK(worst < (sizeof(Real) == sizeof(float) ? Real(1e-4) : Real(1e-9)));
}

int main() {
	TestPolar();
	TestRigid();
	TestSmallStrain();
	TestAgainstDemo();
	TestCloth();
	TestElementStates();
	TestListTwin();
	if (failures)
		std::printf("%d check(s) failed\n", failures);
	else
		std::printf("all checks passed\n");
	return failures ? 1 : 0;
}
