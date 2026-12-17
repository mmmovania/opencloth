// Last modified: 17 December 2026
// test_wind: the wind's force on triangles and the gusts (#59).
//   * still air on a still cloth: no force; air and cloth moving together: none
//   * face-on air: the pressure drag 1/2 rho C_n A u^2 along the air, a third
//     on each corner; edge-on: only the skin friction 1/2 rho C_t A u^2; the
//     same force with the triangle's winding flipped; fixed corners get none
//   * a falling flat sheet in still air reaches its terminal speed
//     sqrt(2 m g / (rho C_n A))
//   * gusts: repeatable from a seed, their spread settles at gust_strength
//     (half that vertically), their mean at the wind; none when the strength is 0
//   * every solver takes the wind: a hanging cloth (explicit Euler, implicit
//     Euler, IMEX, PBD, corotated FEM) is blown downwind and the meshless
//     beam pushed up, all finite
//
// Prints each failed check; returns 1 if any failed.
#include "opencloth/wind.h"
#include "opencloth/corotated_fem.h"
#include "opencloth/imex.h"
#include "opencloth/mass_spring.h"
#include "opencloth/meshless_fem.h"
#include "opencloth/pbd.h"
#include "opencloth/tet_mesh.h"

#include <cmath>
#include <cstdio>
#include <functional>
#include <memory>

using namespace opencloth;

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond); failures++; } } while (0)

#ifdef OPENCLOTH_FLOAT
const Real kEps = Real(1e-5);
#else
const Real kEps = Real(1e-12);
#endif

static Vec3 At(const Vec3Array& a, std::size_t i) { return Vec3(a.x[i], a.y[i], a.z[i]); }
static Vec3 Sum(const Vec3Array& a) {
	Vec3 s(0, 0, 0);
	for (std::size_t i = 0; i < a.size(); i++) s += At(a, i);
	return s;
}

// a unit square in the xz plane at height y, two triangles (0, 1, 2), (0, 2, 3)
static ParticleData Square(Real y = 0) {
	ParticleData p;
	p.resize(4);
	const Real xz[4][2] = { { 0, 0 }, { 1, 0 }, { 1, 1 }, { 0, 1 } };
	for (std::size_t i = 0; i < 4; i++) {
		p.set_position(i, xz[i][0], y, xz[i][1]);
		p.set_velocity(i, 0, 0, 0);
		p.set_mass(i, 1);
	}
	return p;
}
const std::vector<std::uint32_t> kSquare = { 0, 1, 2, 0, 2, 3 };

static void TestForces() {
	Wind w;
	Vec3Array f;
	ParticleData p = Square();
	ComputeWindForces(kSquare, p, nullptr, Vec3(0, 0, 0), w, f);
	CHECK(Length(Sum(f)) == 0);

	// face-on: air down at 4 m/s through the horizontal square
	const Real u = 4;
	ComputeWindForces(kSquare, p, nullptr, Vec3(0, -u, 0), w, f);
	const Real drag = Real(0.5) * w.air_density * w.normal_drag * 1 * u * u;
	const Vec3 total = Sum(f);
	CHECK(std::fabs(total.y + drag) < kEps * drag && std::fabs(total.x) < kEps * drag && std::fabs(total.z) < kEps * drag);
	// corner 0 and 2 are in both triangles: a third of each; 1 and 3 in one
	CHECK(std::fabs(f.y[0] + drag / 3) < kEps * drag && std::fabs(f.y[1] + drag / 6) < kEps * drag);
	// the winding flipped: the same force
	Vec3Array g;
	const std::vector<std::uint32_t> flipped = { 0, 2, 1, 0, 3, 2 };
	ComputeWindForces(flipped, p, nullptr, Vec3(0, -u, 0), w, g);
	for (std::size_t i = 0; i < 4; i++) CHECK(Length(At(f, i) - At(g, i)) < kEps * drag);

	// edge-on, along x: the skin friction only
	ComputeWindForces(kSquare, p, nullptr, Vec3(u, 0, 0), w, f);
	const Real friction = Real(0.5) * w.air_density * w.tangential_drag * 1 * u * u;
	const Vec3 along = Sum(f);
	CHECK(std::fabs(along.x - friction) < kEps * drag && std::fabs(along.y) < kEps * drag && std::fabs(along.z) < kEps * drag);

	// the cloth moving with the air: nothing
	for (std::size_t i = 0; i < 4; i++) p.set_velocity(i, 1, -2, 3);
	ComputeWindForces(kSquare, p, nullptr, Vec3(1, -2, 3), w, f);
	CHECK(Length(Sum(f)) < kEps);
	// velocities given apart (as Verlet does) are used instead of p's own
	Vec3Array v;
	v.resize(4);
	ComputeWindForces(kSquare, p, &v, Vec3(0, -u, 0), w, f);
	CHECK(std::fabs(Sum(f).y + drag) < kEps * drag);

	// fixed corners get none
	p.inv_mass[0] = 0;
	ComputeWindForces(kSquare, p, &v, Vec3(0, -u, 0), w, f);
	CHECK(f.y[0] == 0 && std::fabs(Sum(f).y + drag * 2 / 3) < kEps * drag);
}

// a flat sheet of 1 m^2 and 0.2 kg falls in still air (masses as its corners'
// shares of the force, so that it stays flat)
static void TestTerminalSpeed() {
	ParticleData p = Square(10);
	const Real mass = Real(0.2);
	for (std::size_t i = 0; i < 4; i++) p.set_mass(i, mass * ((i == 0 || i == 2) ? 2 : 1) / 6);
	Wind w;
	ForceParams params;
	Vec3Array wind, f;
	params.external = &wind;
	const MouseDrag mouse;
	const std::vector<Spring> springs;
	const Real h = Real(1e-3);
	for (int s = 0; s < 5000; s++) {
		ComputeWindForces(kSquare, p, nullptr, Vec3(0, 0, 0), w, wind);
		ComputeForces(p, springs, params, mouse, f);
		IntegrateSemiImplicitEuler(p, f, h);
	}
	const Real expected = std::sqrt(2 * mass * Real(9.81) / (w.air_density * w.normal_drag * 1));
	Real flat = 0;
	for (std::size_t i = 1; i < 4; i++) flat = std::fmax(flat, std::fabs(p.y[i] - p.y[0]));
	if (!(std::fabs(-p.vy[0] / expected - 1) < Real(0.005)))
		std::printf("terminal speed %g m/s, expected %g\n", double(-p.vy[0]), double(expected));
	CHECK(std::fabs(-p.vy[0] / expected - 1) < Real(0.005));
	CHECK(flat < Real(1e-4));
}

static void TestGusts() {
	Wind w;
	w.velocity = Vec3(3, 0, 0);
	w.gust_strength = 2;
	w.gust_time = Real(0.5);
	Gusts a(7), b(7), c(8);
	bool same = true, differ = false;
	for (int k = 0; k < 100; k++) {
		const Vec3 va = a.Advance(w, Real(1.0) / 60), vb = b.Advance(w, Real(1.0) / 60), vc = c.Advance(w, Real(1.0) / 60);
		same = same && va.x == vb.x && va.y == vb.y && va.z == vb.z;
		differ = differ || va.x != vc.x;
	}
	CHECK(same && differ);
	// a long run: mean and spread
	Gusts g(1);
	const int n = 200000;
	double sx = 0, sxx = 0, syy = 0, szz = 0;
	for (int k = 0; k < n; k++) {
		const Vec3 v = g.Advance(w, Real(1.0) / 60);
		sx += double(v.x);
		const Vec3 o = g.Offset();
		sxx += double(o.x) * double(o.x); syy += double(o.y) * double(o.y); szz += double(o.z) * double(o.z);
	}
	const double mean = sx / n, rx = std::sqrt(sxx / n), ry = std::sqrt(syy / n), rz = std::sqrt(szz / n);
	if (!(std::fabs(mean - 3) < 0.1 && std::fabs(rx / 2 - 1) < 0.05 && std::fabs(rz / 2 - 1) < 0.05 && std::fabs(ry - 1) < 0.05))
		std::printf("gusts: mean %g, rms %g %g %g\n", mean, rx, ry, rz);
	CHECK(std::fabs(mean - 3) < 0.1);
	CHECK(std::fabs(rx / 2 - 1) < 0.05 && std::fabs(rz / 2 - 1) < 0.05);
	CHECK(std::fabs(ry - 1) < 0.05);
	// steady wind
	w.gust_strength = 0;
	const Vec3 steady = g.Advance(w, Real(1.0) / 60);
	CHECK(steady.x == 3 && steady.y == 0 && steady.z == 0);
}

// ---------------------------------------------------------------- every solver

// a 2 m cloth of 10 x 10 quads, held at its two corners on the z = 0 side
static Cloth SmallCloth() {
	GridDesc g;
	g.nx = g.ny = 10;
	g.size_u = g.size_v = 2;
	g.origin[0] = -1; g.origin[1] = 3; g.origin[2] = 0;
	Cloth c = MakeGrid(g);
	c.Pin(0);
	c.Pin(10);
	return c;
}
static Real MeanZ(const ParticleData& p) {
	Real z = 0;
	for (std::size_t i = 0; i < p.size(); i++) z += p.z[i];
	return z / Real(p.size());
}
static bool Finite(const ParticleData& p) {
	for (std::size_t i = 0; i < p.size(); i++)
		if (!(std::isfinite(p.x[i]) && std::isfinite(p.y[i]) && std::isfinite(p.z[i]) && std::isfinite(p.vx[i]))) return false;
	return true;
}

// two seconds of 1/60 s, 'substeps' a frame; make(cloth) sets a solver up
// and returns its step(wind forces or null, h)
using StepFn = std::function<void(const Vec3Array*, Real)>;
static void BlowCloth(const char* name, int substeps, const std::function<StepFn(Cloth&)>& make) {
	Real z[2];
	bool finite = true;
	for (int blow = 0; blow < 2; blow++) {
		Cloth c = SmallCloth();
		const StepFn step = make(c);
		Wind w;
		Vec3Array wind;
		wind.resize(c.particles.size());
		const Real h = Real(1.0) / 60 / Real(substeps);
		for (int s = 0; s < 120 * substeps; s++) {
			if (blow) ComputeWindForces(c.triangles, c.particles, nullptr, Vec3(0, 0, 5), w, wind);
			step(blow ? &wind : nullptr, h);
		}
		finite = finite && Finite(c.particles);
		z[blow] = MeanZ(c.particles);
	}
	if (!(finite && z[1] > z[0] + Real(0.2)))
		std::printf("%s: mean z %g still, %g in the wind%s\n", name, double(z[0]), double(z[1]), finite ? "" : ", not finite");
	CHECK(finite);
	CHECK(z[1] > z[0] + Real(0.2));
}

static void TestSolvers() {
	// explicit Euler: the wind through ForceParams::external
	BlowCloth("explicit Euler", 48, [](Cloth& c) -> StepFn {
		auto springs = std::make_shared<std::vector<Spring>>(MakeSprings(c, SpringStiffness()));
		auto f = std::make_shared<Vec3Array>();
		return [&c, springs, f](const Vec3Array* wind, Real h) {
			ForceParams params;
			params.damping = -Real(1.25);
			params.external = wind;
			ComputeForces(c.particles, *springs, params, MouseDrag(), *f);
			IntegrateExplicitEuler(c.particles, *f, h);
		};
	});
	// implicit Euler and IMEX: the wind in f
	SpringStiffness kd;
	kd.kd_struct = kd.kd_shear = kd.kd_bend = -2;
	BlowCloth("implicit Euler", 2, [kd](Cloth& c) -> StepFn {
		auto springs = std::make_shared<std::vector<Spring>>(MakeSprings(c, kd));
		auto solver = std::make_shared<ImplicitEuler>();
		auto f = std::make_shared<Vec3Array>();
		return [&c, springs, solver, f](const Vec3Array* wind, Real h) {
			ForceParams params;
			params.external = wind;
			ComputeForces(c.particles, *springs, params, MouseDrag(), *f);
			solver->Step(c.particles, *springs, *f, MouseDrag(), h);
		};
	});
	BlowCloth("IMEX", 8, [kd](Cloth& c) -> StepFn {
		auto springs = std::make_shared<std::vector<Spring>>(MakeSprings(c, kd));
		auto imex = std::make_shared<Imex>();
		imex->Init(c.particles, *springs, Real(1.0) / 480);
		auto f = std::make_shared<Vec3Array>();
		return [&c, springs, imex, f](const Vec3Array* wind, Real h) {
			ForceParams params;
			params.damping = -Real(1.25);
			params.external = wind;
			ComputeForces(c.particles, *springs, params, MouseDrag(), *f);
			imex->Step(c.particles, *f, h);
		};
	});
	// PBD: the wind in Predict
	BlowCloth("PBD", 1, [](Cloth& c) -> StepFn {
		auto pbd = std::make_shared<PbdSolver>();
		pbd->Init(c, 1, Real(0.5));
		return [&c, pbd](const Vec3Array* wind, Real h) {
			pbd->Predict(c.particles, h, wind);
			pbd->Project(c.particles, PbdMouse(), Ground());
			pbd->Finish(c.particles, h);
		};
	});
	// corotated FEM, the cloth's triangles: the wind in Step
	BlowCloth("corotated FEM", 4, [](Cloth& c) -> StepFn {
		auto fem = std::make_shared<CorotatedFem>();
		fem->mass_damping = Real(0.5);
		fem->InitTriangles(c, 1000, Real(0.3), 600, -2);
		return [&c, fem](const Vec3Array* wind, Real h) { fem->Step(c.particles, Vec3(0, -Real(9.81), 0), MouseDrag(), h, wind); };
	});

	// meshless FEM, the app's beam with the air rising at 5 m/s under it: it sags less
	Real tip[2];
	bool finite = true;
	for (int blow = 0; blow < 2; blow++) {
		TetBlockDesc d;
		d.cell[0] = d.cell[1] = d.cell[2] = Real(0.2);
		d.origin[0] = -1; d.origin[1] = Real(3.2); d.origin[2] = Real(-0.3);
		d.density = 15;
		Cloth c = MakeTetBlock(d);
		for (int j = 0; j <= d.nz; j++)
			for (int kk = 0; kk <= d.ny; kk++) c.Pin(TetBlockIndex(d, 0, j, kk));
		Real total = 0;
		for (Real m : c.particles.mass) total += m;
		MeshlessFem fem;
		fem.young = Real(3e4); fem.poisson = Real(0.33); fem.damping = 0; fem.mass_damping = 1;
		fem.Init(c.particles, 15, 10, total);
		Wind w;
		Vec3Array wind;
		wind.resize(c.particles.size());
		for (int s = 0; s < 120 * 16; s++) {
			if (blow) ComputeWindForces(c.triangles, c.particles, nullptr, Vec3(0, 5, 0), w, wind);
			fem.Step(c.particles, Vec3(0, -Real(9.81), 0), MouseDrag(), Real(1.0) / 960, blow ? &wind : nullptr);
		}
		finite = finite && Finite(c.particles);
		tip[blow] = c.particles.y[TetBlockIndex(d, 10, 0, 0)];
	}
	if (!(finite && tip[1] > tip[0] + Real(0.01))) std::printf("meshless beam: tip at %g still, %g in the wind\n", double(tip[0]), double(tip[1]));
	CHECK(finite);
	CHECK(tip[1] > tip[0] + Real(0.01));
}

int main() {
	TestForces();
	TestTerminalSpeed();
	TestGusts();
	TestSolvers();
	if (failures == 0) std::printf("test_wind: all passed\n");
	return failures ? 1 : 0;
}
