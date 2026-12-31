// Last modified: 31 December 2026
// test_imex: IMEX's rotation corrector with and without held particles.
//   * FindHeldPivot: nothing held, one corner, two corners (a line), three
//     corners not in a line, a whole row (a line)
//   * a cloth hanging by one corner (IMEX's figure 7, #97), springs of 1,000
//     and 10,000 N/m, one step of 1/60 s a frame for 8 s with the corrector
//     about the held corner: its energy never above the start's, the far
//     corner 1.41 m below; about the centre of mass (rotation_about_held
//     off) the energy grows more than tenfold
//   * a free cloth, spinning, in no gravity: the corrector keeps its angular
//     momentum (within 1 %) both ways
//   * GridImex finds the same pivot as Imex
//
// Prints each failed check; returns 1 if any failed.
#include "opencloth/grid_imex.h"
#include "opencloth/imex.h"
#include "opencloth/mass_spring.h"

#include <cmath>
#include <cstdio>

using namespace opencloth;

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond); failures++; } } while (0)

static Cloth Sheet(int quads) {
	GridDesc g;
	g.nx = g.ny = quads;
	g.size_u = g.size_v = 1;
	g.origin[1] = 2;
	g.gsm = 200;
	return MakeGrid(g);
}

static bool Finite(const ParticleData& p) {
	for (std::size_t i = 0; i < p.size(); i++)
		if (!std::isfinite(double(p.x[i] + p.y[i] + p.z[i] + p.vx[i] + p.vy[i] + p.vz[i]))) return false;
	return true;
}

static void TestPivot() {
	Cloth c = Sheet(4);
	CHECK(FindHeldPivot(c.particles).mode == HeldPivot::kFree);
	c.Pin(0);
	HeldPivot one = FindHeldPivot(c.particles);
	CHECK(one.mode == HeldPivot::kPoint && Length(one.point - Vec3(c.particles.x[0], c.particles.y[0], c.particles.z[0])) < Real(1e-6));
	c.Pin(4);
	HeldPivot two = FindHeldPivot(c.particles);
	CHECK(two.mode == HeldPivot::kAxis && std::fabs(std::fabs(two.axis.x) - 1) < Real(1e-6));
	for (std::uint32_t i = 1; i < 4; i++) c.Pin(i);		// the whole first row: still a line
	CHECK(FindHeldPivot(c.particles).mode == HeldPivot::kAxis);
	c.Pin(24);		// a far corner too: not in a line
	CHECK(FindHeldPivot(c.particles).mode == HeldPivot::kNone);
	// GridImex finds it at Init, and keeps the centre of mass without rotation_about_held
	Cloth g = Sheet(4);
	g.Pin(0);
	GridImex grid;
	grid.Init(g.particles, 4, Real(0.25));
	CHECK(grid.pivot().mode == HeldPivot::kPoint);
	grid.rotation_about_held = false;
	CHECK(grid.pivot().mode == HeldPivot::kFree);
}

// a 1 m cloth upright as a diamond held by its top corner (IMEX's figure 7),
// stiff springs, 8 s of steps of 1/60 s: about the held corner the energy
// never grows and the far corner hangs 1.41 m below; about the centre of
// mass the energy grows without end (it blew up)
static Real HangingCorner(Real ks, bool about_held, Real& far_drop) {
	GridDesc g;
	g.nx = g.ny = 10;
	g.size_u = g.size_v = 1;
	const Real s = Real(0.70710678);
	g.origin[1] = Real(1.8);
	g.axis_u[0] = s; g.axis_u[1] = -s; g.axis_u[2] = 0;
	g.axis_v[0] = -s; g.axis_v[1] = -s; g.axis_v[2] = 0;
	g.gsm = 200;
	Cloth c = MakeGrid(g);
	c.Pin(0);
	ParticleData& p = c.particles;
	for (std::size_t i = 1; i < p.size(); i++)		// 4 mm out of the plane, for the folds to start from
		p.z[i] += Real(0.004) * std::sin(Real(12.9898) * Real(i)) * std::cos(Real(4.1414) * Real(i));
	SpringStiffness k;
	k.ks_struct = k.ks_shear = ks;
	k.ks_bend = ks / 10;
	k.kd_struct = k.kd_shear = k.kd_bend = -Real(0.02);
	const std::vector<Spring> springs = MakeSprings(c, k);
	const Real h = Real(1) / 60;
	Imex imex;
	imex.rotation_about_held = about_held;
	imex.Init(p, springs, h);
	Vec3Array f;
	f.resize(p.size());
	ForceParams params;
	params.damping = -Real(0.1);
	auto energy = [&]() {
		Real e = 0;
		for (std::size_t i = 0; i < p.size(); i++)
			e += p.mass[i] * (Real(9.81) * p.y[i] + Real(0.5) * (p.vx[i] * p.vx[i] + p.vy[i] * p.vy[i] + p.vz[i] * p.vz[i]));
		return e;
	};
	const Real start = energy();
	Real most = start;
	for (int frame = 0; frame < 480; frame++) {
		ComputeForces(p, springs, params, MouseDrag(), f);
		imex.Step(p, f, h);
		const Real e = energy();
		if (!std::isfinite(double(e))) return Real(1e30);
		most = std::max(most, e);
	}
	far_drop = Real(1.8) - p.y[p.size() - 1];
	return most / start;
}

static void TestHangingCorner(Real ks) {
	Real drop = 0, ignored = 0;
	CHECK(HangingCorner(ks, true, drop) <= Real(1.001));		// it only falls: never more energy than at the start
	CHECK(std::fabs(drop - Real(1.4142)) < Real(0.05));			// the far corner 1.41 m below, unstretched
	CHECK(HangingCorner(ks, false, ignored) > Real(10));		// about the centre of mass it blew up
}

// a free cloth spinning about y in no gravity: its angular momentum kept
static void TestFreeSpin(bool about_held) {
	Cloth c = Sheet(8);
	ParticleData& p = c.particles;
	const Vec3 centre(0.5, 2, 0.5), spin(0, 2, 0);
	for (std::size_t i = 0; i < p.size(); i++) {
		const Vec3 v = Cross(spin, Vec3(p.x[i], p.y[i], p.z[i]) - centre);
		p.vx[i] = v.x; p.vy[i] = v.y; p.vz[i] = v.z;
	}
	auto momentum = [&]() {
		Vec3 l(0, 0, 0), xg(0, 0, 0);
		Real m = 0;
		for (std::size_t i = 0; i < p.size(); i++) { xg += p.mass[i] * Vec3(p.x[i], p.y[i], p.z[i]); m += p.mass[i]; }
		xg = xg / m;
		for (std::size_t i = 0; i < p.size(); i++)
			l += p.mass[i] * Cross(Vec3(p.x[i], p.y[i], p.z[i]) - xg, Vec3(p.vx[i], p.vy[i], p.vz[i]));
		return l;
	};
	const Vec3 before = momentum();
	SpringStiffness k;
	k.ks_struct = k.ks_shear = 500;
	k.ks_bend = 50;
	k.kd_struct = k.kd_shear = k.kd_bend = 0;
	const std::vector<Spring> springs = MakeSprings(c, k);
	const Real h = Real(1) / 60;
	Imex imex;
	imex.rotation_about_held = about_held;
	imex.Init(p, springs, h);
	Vec3Array f;
	f.resize(p.size());
	ForceParams params;
	params.gravity = Vec3(0, 0, 0);
	params.damping = 0;
	for (int frame = 0; frame < 120; frame++) {
		ComputeForces(p, springs, params, MouseDrag(), f);
		imex.Step(p, f, h);
	}
	CHECK(Finite(p));
	CHECK(Length(momentum() - before) < Real(0.01) * Length(before));
}

int main() {
	TestPivot();
	TestHangingCorner(1000);
	TestHangingCorner(10000);
	TestFreeSpin(true);
	TestFreeSpin(false);
	if (failures) std::printf("%d check(s) failed\n", failures);
	else std::printf("all IMEX checks passed\n");
	return failures ? 1 : 0;
}
