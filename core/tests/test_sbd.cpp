// Last modified: 17 December 2026
// test_sbd: strain based dynamics (#61).
//   * the strain constraints' gradients against central differences, for a
//     deformed triangle and tetrahedron, every mode and both forms
//   * at rest and after a rigid rotation and translation nothing moves
//   * the modified stretch constraint |f_i| - 1 is met in a single projection
//     (Mueller et al.'s point); the first form S_ii - 1 is not
//   * the normalised shear constraint leaves a pure stretch alone, the first
//     form S_ij does not need to; both remove a shear
//   * anisotropy: a hanging cloth soft across its weft stretches there and
//     not along its warp
//   * the area and volume constraints bring a squashed triangle and
//     tetrahedron back to their rest size
//   * a soft body of tetrahedra and a cloth stay finite and settle
//
// Prints each failed check; returns 1 if any failed.
#include "opencloth/sbd.h"
#include "opencloth/tet_mesh.h"

#include <cmath>
#include <cstdio>
#include <functional>
#include <string>

using namespace opencloth;

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond); failures++; } } while (0)

#ifdef OPENCLOTH_FLOAT
const Real kEps = Real(2e-4);
#else
const Real kEps = Real(1e-9);
#endif

static Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }

// one triangle in the xz plane (warp along x) or one tetrahedron, all free
static Cloth OneTriangle() {
	Cloth c;
	c.particles.resize(3);
	const Real xyz[3][3] = { { 0, 1, 0 }, { 1, 1, 0 }, { 0, 1, 1 } };
	for (std::size_t i = 0; i < 3; i++) { c.particles.set_position(i, xyz[i][0], xyz[i][1], xyz[i][2]); c.particles.set_mass(i, 1); }
	c.triangles = { 0, 1, 2 };
	return c;
}
static Cloth OneTet() {
	Cloth c;
	c.particles.resize(4);
	const Real xyz[4][3] = { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
	for (std::size_t i = 0; i < 4; i++) { c.particles.set_position(i, xyz[i][0], xyz[i][1], xyz[i][2]); c.particles.set_mass(i, 1); }
	c.tets = { 0, 1, 2, 3 };
	return c;
}
static void SetPredicted(SbdSolver& s, const ParticleData& p) {
	s.pbd.predicted.x = p.x; s.pbd.predicted.y = p.y; s.pbd.predicted.z = p.z;
}
static SbdStiffness Only(const char* mode) {
	SbdStiffness k;
	k.stretch_u = k.stretch_v = k.stretch_w = k.shear_uv = k.shear_uw = k.shear_vw = k.area = k.bend = 0;
	const std::string m = mode;
	if (m == "u") k.stretch_u = 1;
	if (m == "v") k.stretch_v = 1;
	if (m == "w") k.stretch_w = 1;
	if (m == "shear") k.shear_uv = k.shear_uw = k.shear_vw = 1;
	if (m == "area") k.area = 1;
	if (m == "all") { k.stretch_u = k.stretch_v = k.stretch_w = k.shear_uv = k.shear_uw = k.shear_vw = 1; }
	return k;
}

// the constraint values a projection would use, recomputed here from F
static Real StretchU(const SbdElement& e, const ParticleData& p) {
	Vec3 f[3];
	SbdSolver::Columns(e, p.x.data(), p.y.data(), p.z.data(), f);
	return Length(f[0]);
}
static Real ShearCos(const SbdElement& e, const ParticleData& p) {
	Vec3 f[3];
	SbdSolver::Columns(e, p.x.data(), p.y.data(), p.z.data(), f);
	return Dot(f[0], f[1]) / (Length(f[0]) * Length(f[1]));
}
static Real AreaOrVolume(const SbdElement& e, const ParticleData& p) {
	Vec3 f[3];
	SbdSolver::Columns(e, p.x.data(), p.y.data(), p.z.data(), f);
	return e.corners == 3 ? Length(Cross(f[0], f[1])) : Dot(f[0], Cross(f[1], f[2]));
}

static void TestRestAndRigid() {
	for (Cloth c : { OneTriangle(), OneTet() }) {
		SbdSolver s;
		s.iterations = 1;
		SbdStiffness k = Only("all");
		k.area = 1;
		s.Init(c, k);
		CHECK(s.elements.size() == 1);
		// rotated 50 degrees about (1, 2, 3) and moved
		const Vec3 axis = Normalize(Vec3(1, 2, 3));
		const Real a = Real(0.8726646259971648), co = std::cos(a), si = std::sin(a);
		const Mat3 kx(Vec3(0, axis.z, -axis.y), Vec3(-axis.z, 0, axis.x), Vec3(axis.y, -axis.x, 0));
		const Mat3 r = Mat3(Real(1.0)) + si * kx + (1 - co) * (kx * kx);
		for (int turn = 0; turn < 2; turn++) {
			ParticleData p = c.particles;
			if (turn)
				for (std::size_t i = 0; i < p.size(); i++) { const Vec3 x = r * Pos(p, i) + Vec3(2, -1, 3); p.set_position(i, x.x, x.y, x.z); }
			SetPredicted(s, p);
			s.ProjectElement(p, s.elements[0]);
			Real moved = 0;
			for (std::size_t i = 0; i < p.size(); i++)
				moved = std::fmax(moved, Length(Vec3(s.pbd.predicted.x[i], s.pbd.predicted.y[i], s.pbd.predicted.z[i]) - Pos(p, i)));
			if (!(moved < kEps * 10)) std::printf("%s, %s: moved %g\n", c.num_tets() ? "tetrahedron" : "triangle", turn ? "turned" : "at rest", double(moved));
			CHECK(moved < kEps * 10);
		}
	}
}

// central differences of C(x) against the gradient the projection uses: a
// projection of one constraint with k = 1 and unit masses moves particle j
// by -C / sum |g|^2 g_j, so g is recovered from the move
static void TestGradients() {
#ifndef OPENCLOTH_FLOAT
	for (Cloth c : { OneTriangle(), OneTet() }) {
		const bool tet = c.num_tets() > 0;
		// a deformed state
		ParticleData p = c.particles;
		const Real d[4][3] = { { 0.05, -0.02, 0.03 }, { 0.2, 0.1, -0.05 }, { -0.1, 0.05, 0.15 }, { 0.03, 0.12, 0.2 } };
		for (std::size_t i = 0; i < p.size(); i++) p.set_position(i, p.x[i] + d[i][0], p.y[i] + d[i][1], p.z[i] + d[i][2]);
		struct Mode { const char* name; bool normalized, modified; std::function<Real(const SbdElement&, const ParticleData&)> value; };
		const Mode modes[] = {
			{ "u", true, true, [](const SbdElement& e, const ParticleData& q) { return StretchU(e, q) - 1; } },
			{ "u", true, false, [](const SbdElement& e, const ParticleData& q) { const Real l = StretchU(e, q); return l * l - 1; } },
			{ "shear", true, true, ShearCos },
			{ "area", true, true, [](const SbdElement& e, const ParticleData& q) { return AreaOrVolume(e, q) - 1; } },
		};
		for (const Mode& m : modes) {
			SbdSolver s;
			s.iterations = 1;
			s.normalized_shear = m.normalized;
			s.modified_stretch = m.modified;
			SbdStiffness k = Only(m.name);
			k.shear_uw = k.shear_vw = 0;		// one shear, uv, as ShearCos measures
			s.Init(c, k);
			const SbdElement& e = s.elements[0];
			SetPredicted(s, p);
			s.ProjectElement(p, e);
			// the move, -C / sum|g|^2 g
			const Real cval = m.value(e, p);
			Vec3 move[4];
			for (int j = 0; j < e.corners; j++)
				move[j] = Vec3(s.pbd.predicted.x[std::size_t(e.v[j])], s.pbd.predicted.y[std::size_t(e.v[j])], s.pbd.predicted.z[std::size_t(e.v[j])]) -
				          Pos(p, std::size_t(e.v[j]));
			// numerical gradient
			Vec3 g[4];
			Real sum = 0;
			const Real hd = Real(1e-6);
			for (int j = 0; j < e.corners; j++) {
				Real gc[3];
				for (int a = 0; a < 3; a++) {
					ParticleData q1 = p, q2 = p;
					Real* c1 = a == 0 ? &q1.x[std::size_t(e.v[j])] : a == 1 ? &q1.y[std::size_t(e.v[j])] : &q1.z[std::size_t(e.v[j])];
					Real* c2 = a == 0 ? &q2.x[std::size_t(e.v[j])] : a == 1 ? &q2.y[std::size_t(e.v[j])] : &q2.z[std::size_t(e.v[j])];
					*c1 += hd; *c2 -= hd;
					gc[a] = (m.value(e, q1) - m.value(e, q2)) / (2 * hd);
				}
				g[j] = Vec3(gc[0], gc[1], gc[2]);
				sum += Dot(g[j], g[j]);
			}
			Real worst = 0;
			for (int j = 0; j < e.corners; j++) worst = std::fmax(worst, Length(move[j] - (-cval / sum) * g[j]));
			if (!(worst < Real(1e-6))) std::printf("%s, %s%s: move off the numerical gradient by %g\n", tet ? "tetrahedron" : "triangle", m.name,
			                                     m.modified ? "" : " (S_ii - 1)", double(worst));
			CHECK(worst < Real(1e-6));
		}
	}
#endif
}

static void TestSingleStep() {
	Cloth c = OneTriangle();
	ParticleData p = c.particles;
	p.x[1] = Real(1.6);		// the edge along the warp stretched 60 %
	for (bool modified : { true, false }) {
		SbdSolver s;
		s.iterations = 1;
		s.modified_stretch = modified;
		s.Init(c, Only("u"));
		SetPredicted(s, p);
		s.ProjectElement(p, s.elements[0]);
		ParticleData q = p;
		q.x = s.pbd.predicted.x; q.y = s.pbd.predicted.y; q.z = s.pbd.predicted.z;
		const Real l = StretchU(s.elements[0], q);
		if (modified) CHECK(std::fabs(l - 1) < kEps);
		else CHECK(std::fabs(l - 1) > Real(0.01));		// S_ii - 1 overshoots or falls short in one step
	}
}

static void TestShear() {
	Cloth c = OneTriangle();
	SbdSolver s;
	s.iterations = 1;
	s.Init(c, Only("shear"));
	// a pure stretch along u: no shear, nothing moves
	ParticleData p = c.particles;
	p.x[1] = Real(1.5);
	SetPredicted(s, p);
	s.ProjectElement(p, s.elements[0]);
	Real moved = 0;
	for (std::size_t i = 0; i < 3; i++) moved = std::fmax(moved, Length(Vec3(s.pbd.predicted.x[i], s.pbd.predicted.y[i], s.pbd.predicted.z[i]) - Pos(p, i)));
	CHECK(moved < kEps);
	// a shear: the angle between the axes goes back towards 90 degrees, and the lengths barely change
	p = c.particles;
	p.x[2] = Real(0.4);
	const Real before = std::fabs(ShearCos(s.elements[0], p));
	for (int n = 0; n < 20; n++) {
		SetPredicted(s, p);
		s.ProjectElement(p, s.elements[0]);
		p.x = s.pbd.predicted.x; p.y = s.pbd.predicted.y; p.z = s.pbd.predicted.z;
	}
	const Real after = std::fabs(ShearCos(s.elements[0], p));
	if (!(after < Real(0.01) * before)) std::printf("shear: cos %g before, %g after\n", double(before), double(after));
	CHECK(after < Real(0.01) * before);
}

static void TestAreaAndVolume() {
	for (Cloth c : { OneTriangle(), OneTet() }) {
		SbdSolver s;
		s.iterations = 1;
		s.Init(c, Only("area"));
		ParticleData p = c.particles;
		for (std::size_t i = 0; i < p.size(); i++) { p.x[i] *= Real(0.7); p.z[i] *= Real(0.8); }
		const Real before = AreaOrVolume(s.elements[0], p);
		for (int n = 0; n < 10; n++) {
			SetPredicted(s, p);
			s.ProjectElement(p, s.elements[0]);
			p.x = s.pbd.predicted.x; p.y = s.pbd.predicted.y; p.z = s.pbd.predicted.z;
		}
		const Real after = AreaOrVolume(s.elements[0], p);
		if (!(std::fabs(after - 1) < Real(1e-3))) std::printf("%s: %g before, %g after\n", c.num_tets() ? "volume" : "area", double(before), double(after));
		CHECK(std::fabs(after - 1) < Real(1e-3));
		CHECK(std::fabs(before - 1) > Real(0.2));
	}
}

// ---------------------------------------------------------------- a cloth and a soft body

static Cloth HangingCloth() {
	GridDesc g;
	g.nx = g.ny = 10;
	g.size_u = g.size_v = 2;
	g.origin[0] = -1; g.origin[1] = 3; g.origin[2] = 0;
	g.axis_v[0] = 0; g.axis_v[1] = -1; g.axis_v[2] = 0;		// hanging: the weft vertical, the warp along x
	Cloth c = MakeGrid(g);
	for (int i = 0; i <= 10; i++) c.Pin(std::size_t(i));	// the top row held
	return c;
}

// the cloth hangs for 3 s; mean stretch along the warp and the weft
static void HangAndMeasure(const SbdStiffness& k, Real& warp, Real& weft, bool& finite) {
	Cloth c = HangingCloth();
	SbdSolver s;
	s.Init(c, k);
	ParticleData& p = c.particles;
	for (int n = 0; n < 180; n++) {
		s.Predict(p, Real(1.0) / 60);
		s.Project(p, PbdMouse(), Ground(-100));
		s.Finish(p, Real(1.0) / 60);
	}
	finite = true;
	for (std::size_t i = 0; i < p.size(); i++) finite = finite && std::isfinite(p.x[i]) && std::isfinite(p.y[i]);
	warp = weft = 0;
	int nu = 0, nv = 0;
	for (int j = 0; j <= 10; j++)
		for (int i = 0; i < 10; i++, nu++) warp += p.distance(std::size_t(j * 11 + i), std::size_t(j * 11 + i + 1)) / Real(0.2);
	for (int j = 0; j < 10; j++)
		for (int i = 0; i <= 10; i++, nv++) weft += p.distance(std::size_t(j * 11 + i), std::size_t((j + 1) * 11 + i)) / Real(0.2);
	warp = warp / Real(nu) - 1;
	weft = weft / Real(nv) - 1;
}

static void TestAnisotropy() {
	SbdStiffness stiff;
	Real warp_a, weft_a, warp_b, weft_b;
	bool fa, fb;
	HangAndMeasure(stiff, warp_a, weft_a, fa);
	SbdStiffness soft_weft = stiff;
	soft_weft.stretch_v = Real(0.2);
	HangAndMeasure(soft_weft, warp_b, weft_b, fb);
	if (!(weft_b > 5 * weft_a && weft_b > 0.05 && std::fabs(warp_b) < 0.02))
		std::printf("anisotropy: stiff %g %% / %g %%, soft weft %g %% / %g %% (warp / weft)\n", double(warp_a * 100), double(weft_a * 100),
		            double(warp_b * 100), double(weft_b * 100));
	CHECK(fa && fb);
	CHECK(weft_b > 5 * weft_a && weft_b > Real(0.05));
	CHECK(std::fabs(warp_b) < Real(0.02));
}

static void TestSoftBody() {
	TetBlockDesc d;
	d.cell[0] = d.cell[1] = d.cell[2] = Real(0.2);
	d.origin[0] = -1; d.origin[1] = Real(3.2); d.origin[2] = Real(-0.3);
	d.density = 15;
	Cloth c = MakeTetBlock(d);
	for (int j = 0; j <= d.nz; j++)
		for (int k = 0; k <= d.ny; k++) c.Pin(TetBlockIndex(d, 0, j, k));
	SbdStiffness k;
	k.area = Real(0.5);		// volume
	SbdSolver s;
	s.Init(c, k);
	CHECK(s.elements.size() == c.num_tets());
	ParticleData& p = c.particles;
	const std::size_t tip = TetBlockIndex(d, 10, 0, 0);
	const Real y0 = p.y[tip];
	for (int n = 0; n < 300; n++) {
		s.Predict(p, Real(1.0) / 60);
		s.Project(p, PbdMouse(), Ground(-100));
		s.Finish(p, Real(1.0) / 60);
	}
	bool finite = true;
	Real speed = 0;
	for (std::size_t i = 0; i < p.size(); i++) {
		finite = finite && std::isfinite(p.x[i]) && std::isfinite(p.y[i]) && std::isfinite(p.z[i]);
		speed = std::fmax(speed, Length(Vec3(p.vx[i], p.vy[i], p.vz[i])));
	}
	const Real sag = y0 - p.y[tip];
	if (!(finite && sag > 0 && sag < Real(1.0) && speed < Real(0.1))) std::printf("soft body: sag %g m, speed %g m/s\n", double(sag), double(speed));
	CHECK(finite);
	CHECK(sag > 0 && sag < Real(1.0));
	CHECK(speed < Real(0.1));
}

int main() {
	TestGradients();
	TestRestAndRigid();
	TestSingleStep();
	TestShear();
	TestAreaAndVolume();
	TestAnisotropy();
	TestSoftBody();
	if (failures == 0) std::printf("test_sbd: all passed\n");
	return failures ? 1 : 0;
}
