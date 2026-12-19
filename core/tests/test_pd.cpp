// Last modified: 19 December 2026
// test_pd: projective dynamics (#33).
//   * a step solved to convergence is the minimum of the incremental
//     potential G (its gradient is 0) for springs, triangle strain (ARAP)
//     and tetrahedron strain constraints, and G never goes up from one
//     iteration to the next
//   * on the springs, a converged step is VBD's converged step: two solvers,
//     one minimum
//   * the global matrix is factored once, and again only when h, the masses
//     or the pinned particles change; a pinned particle moved by the caller
//     pulls its neighbours along
//   * Chebyshev acceleration gets nearer the minimum in the same iterations
//   * a hanging cloth settles where implicit Euler's does
//   * a spring loses exactly implicit Euler's energy
//   * a cloth or a soft body moving with no gravity keeps its shape and its
//     momentum; the mouse pulls
//
// Prints each failed check; returns 1 if any failed.
#include "opencloth/pd.h"
#include "opencloth/mass_spring.h"
#include "opencloth/tet_mesh.h"
#include "opencloth/vbd.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

using namespace opencloth;

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond); failures++; } } while (0)

#ifdef OPENCLOTH_FLOAT
const bool kFloat = true;
#else
const bool kFloat = false;
#endif

static Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }

static Cloth HangingCloth() {
	GridDesc g;
	g.nx = g.ny = 10;
	g.size_u = g.size_v = 2;
	g.origin[0] = -1; g.origin[1] = 3; g.origin[2] = 0;
	g.axis_v[0] = 0; g.axis_v[1] = -1; g.axis_v[2] = 0;
	Cloth c = MakeGrid(g);
	c.Pin(0);
	c.Pin(10);
	return c;
}
static Cloth Body(int material) {
	if (material < 2) return HangingCloth();
	TetBlockDesc d;
	d.nx = 5; d.ny = 2; d.nz = 2;
	d.cell[0] = d.cell[1] = d.cell[2] = Real(0.2);
	d.origin[0] = -Real(0.5); d.origin[1] = 2; d.origin[2] = -Real(0.2);
	d.density = 15;
	Cloth c = MakeTetBlock(d);
	for (std::size_t i = 0; i < c.particles.size(); i++)
		if (c.particles.x[i] < -Real(0.49)) c.Pin(std::uint32_t(i));
	return c;
}
static SpringStiffness Undamped() {
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = 0;
	return k;
}
// 0 springs, 1 triangle strain (N/m) and the bending springs, 2 tetrahedron strain (Pa)
static void Setup(PdSolver& pd, const Cloth& c, int material) {
	pd.Clear();
	if (material == 0) {
		pd.AddSprings(MakeSprings(c, Undamped()));
	} else if (material == 1) {
		pd.AddTriangles(c, MembraneLameFromYoung(1000, Real(0.3)).mu);
		SpringStiffness k = Undamped();
		k.ks_struct = k.ks_shear = 0;
		pd.AddSprings(MakeSprings(c, k));
	} else {
		pd.AddTets(c, LameFromYoung(3e4, Real(0.33)).mu);
	}
}
static Real MaxLength(const Vec3Array& g) {
	Real m = 0;
	for (std::size_t i = 0; i < g.size(); i++) m = std::fmax(m, Length(Vec3(g.x[i], g.y[i], g.z[i])));
	return m;
}
static Real MaxDistance(const ParticleData& a, const ParticleData& b) {
	Real d = 0;
	for (std::size_t i = 0; i < a.size(); i++) d = std::fmax(d, Length(Pos(a, i) - Pos(b, i)));
	return d;
}

// one step of 1/60 s from the body stretched 10 % along x, at rest
static void SolveStep(int material, Real rho, int iterations, std::vector<Real>& g, Real& residual, Vec3Array* out = nullptr) {
	Cloth c = Body(material);
	for (std::size_t i = 0; i < c.particles.size(); i++) c.particles.x[i] *= Real(1.1);
	PdSolver pd;
	Setup(pd, c, material);
	pd.rho = rho;
	const Real h = Real(1.0) / 60;
	CHECK(pd.Predict(c.particles, h));
	g.assign(1, pd.IncrementalPotential(c.particles, pd.positions, h));
	if (rho > 0) {
		pd.iterations = iterations;
		pd.Solve(c.particles, h);
	} else {
		pd.iterations = 1;		// one iteration at a time is the same without acceleration
		for (int it = 0; it < iterations; it++) {
			pd.Solve(c.particles, h);
			g.push_back(pd.IncrementalPotential(c.particles, pd.positions, h));
		}
	}
	Vec3Array grad;
	pd.PotentialGradient(c.particles, pd.positions, h, grad);
	residual = MaxLength(grad) / (c.particles.mass[1] * Real(9.81));
	if (out) *out = pd.positions;
}

static void TestConvergence() {
	const char* names[3] = { "springs", "triangle strain", "tetrahedron strain" };
	for (int material = 0; material < 3; material++) {
		std::vector<Real> g;
		Real residual;
		SolveStep(material, 0, 3000, g, residual);
		int rises = 0;
		for (std::size_t k = 1; k < g.size(); k++)
			if (g[k] > g[k - 1] + std::fabs(g[k - 1]) * (kFloat ? Real(1e-4) : Real(1e-12))) rises++;
		std::printf("%s: G from %g to %g J, |grad G| %g m g after 3000 iterations, %d rises\n", names[material], double(g.front()),
		            double(g.back()), double(residual), rises);
		CHECK(g.back() < g.front());
		CHECK(rises == 0);
		CHECK(residual < (kFloat ? Real(0.05) : Real(1e-6)));
	}
}

static void TestChebyshev() {
	for (int material = 0; material < 3; material++) {
		std::vector<Real> g;
		Real plain, fast;
		SolveStep(material, 0, 30, g, plain);
		SolveStep(material, Real(0.9), 30, g, fast);
		std::printf("material %d after 30 iterations: |grad G| %g m g, %g with Chebyshev (rho 0.9)\n", material, double(plain), double(fast));
		CHECK(fast < plain);
	}
}

// the springs: PD's converged step and VBD's
static void TestAgainstVbd() {
	std::vector<Real> g;
	Real residual;
	Vec3Array pd;
	SolveStep(0, 0, 5000, g, residual, &pd);
	Cloth c = HangingCloth();
	for (std::size_t i = 0; i < c.particles.size(); i++) c.particles.x[i] *= Real(1.1);
	const ParticleData start = c.particles;
	VbdSolver v;
	v.init = VbdInit::InertiaAcceleration;
	v.iterations = 5000;
	v.AddSprings(MakeSprings(c, Undamped()));
	v.Build(c.particles.size());
	v.Predict(c.particles, Real(1.0) / 60);
	v.Solve(c.particles, MouseDrag(), Real(1.0) / 60);
	Real apart = 0, moved = 0;
	for (std::size_t i = 0; i < pd.size(); i++) {
		apart = std::fmax(apart, Length(Vec3(pd.x[i] - v.positions.x[i], pd.y[i] - v.positions.y[i], pd.z[i] - v.positions.z[i])));
		moved = std::fmax(moved, Length(Vec3(pd.x[i], pd.y[i], pd.z[i]) - Pos(start, i)));
	}
	std::printf("springs, one step: moved %g m; PD %g m from VBD\n", double(moved), double(apart));
	CHECK(moved > Real(0.01));
	CHECK(apart < (kFloat ? Real(1e-5) : Real(1e-9)));
}

// factored once; again when a particle is pinned or h changes. A pinned
// corner moved by the caller pulls the cloth along.
static void TestFactoring() {
	Cloth c = HangingCloth();
	PdSolver pd;
	Setup(pd, c, 0);
	const Real h = Real(1.0) / 60;
	for (int s = 0; s < 30; s++) { pd.Predict(c.particles, h); pd.Solve(c.particles, h); pd.Finish(c.particles, h); }
	CHECK(pd.Factorizations() == 1);
	std::printf("the matrix: %zu rows, bandwidth %zu\n", pd.MatrixSize(), pd.MatrixBandwidth());
	CHECK(pd.MatrixSize() == c.particles.size() - 2);
	c.Pin(5);
	pd.Predict(c.particles, h); pd.Solve(c.particles, h); pd.Finish(c.particles, h);
	CHECK(pd.Factorizations() == 2);
	pd.Predict(c.particles, h / 2); pd.Solve(c.particles, h / 2); pd.Finish(c.particles, h / 2);
	CHECK(pd.Factorizations() == 3);
	c.Unpin(5);
	// move the pinned corner 0 by 0.5 m along z over half a second, then hold it there
	const Real z0 = c.particles.z[0];
	for (int s = 0; s < 180; s++) {
		c.particles.z[0] = z0 + std::fmin(Real(0.5), Real(s + 1) / 60);
		pd.Predict(c.particles, h); pd.Solve(c.particles, h); pd.Finish(c.particles, h);
	}
	CHECK(pd.Factorizations() == 4);		// once more, for the unpinned particle and the step
	const Real stretch = (c.particles.distance(0, 1) - Real(0.2)) / Real(0.2);
	std::printf("corner moved 0.5 m: its neighbour at %g m along z, the spring stretched %g %%\n", double(c.particles.z[1] - z0),
	            double(stretch) * 100);
	CHECK(c.particles.z[1] - z0 > Real(0.35));
	CHECK(std::fabs(stretch) < Real(0.1));
}

// a hanging cloth settles where implicit Euler's does
static void TestSettledCloth() {
	Cloth c = HangingCloth();
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = -Real(1.0);
	const std::vector<Spring> springs = MakeSprings(c, k);
	ImplicitEuler implicit;
	implicit.tolerance = Real(1e-9);
	implicit.max_iterations = 1000;
	ForceParams params;
	Vec3Array f;
	for (int s = 0; s < 1200; s++) {
		ComputeForces(c.particles, springs, params, MouseDrag(), f);
		implicit.Step(c.particles, springs, f, MouseDrag(), Real(1.0) / 120);
	}
	Cloth d = HangingCloth();
	PdSolver pd;
	pd.AddSprings(springs);
	pd.iterations = 10;
	for (int s = 0; s < 1200; s++) { pd.Predict(d.particles, Real(1.0) / 120); pd.Solve(d.particles, Real(1.0) / 120); pd.Finish(d.particles, Real(1.0) / 120); }
	const Real apart = MaxDistance(c.particles, d.particles);
	std::printf("settled cloth: %g m from implicit Euler's\n", double(apart));
	CHECK(apart < Real(0.01));
}

// a mass on a spring pulled 10 cm, no gravity: after 2 s it has lost
// implicit Euler's 1 / (1 + (omega h)^2) a step
static void TestSpringEnergy() {
	ParticleData p;
	p.resize(2);
	p.set_position(0, 0, 0, 0);
	p.set_position(1, 0, -Real(1.1), 0);
	for (std::size_t i = 0; i < 2; i++) { p.set_velocity(i, 0, 0, 0); p.set_mass(i, Real(0.1)); }
	p.inv_mass[0] = 0;
	PdSolver pd;
	pd.gravity = Vec3(0, 0, 0);
	pd.iterations = 50;
	pd.springs.push_back(PdSpring{ 0, 1, 1, 50 });
	const Real h = Real(1.0) / 600;
	for (int s = 0; s < 1200; s++) { pd.Predict(p, h); pd.Solve(p, h); pd.Finish(p, h); }
	const Real stretch = -p.y[1] - 1, e = Real(0.5) * Real(0.1) * p.vy[1] * p.vy[1] + Real(0.5) * 50 * stretch * stretch;
	const Real expected = Real(0.25) * std::pow(1 / (1 + Real(500.0) / (600 * 600)), Real(1200));
	std::printf("spring energy after 2 s: %g J (implicit Euler: %g)\n", double(e), double(expected));
	CHECK(std::fabs(e / expected - 1) < Real(0.05));
}

static void TestRigidMotion() {
	for (int material = 0; material < 3; material++) {
		Cloth c = Body(material);
		ParticleData& p = c.particles;
		for (std::size_t i = 0; i < p.size(); i++) { p.inv_mass[i] = 1 / p.mass[i]; p.set_velocity(i, 1, 2, -3); }
		const ParticleData start = p;
		PdSolver pd;
		Setup(pd, c, material);
		pd.gravity = Vec3(0, 0, 0);
		for (int s = 0; s < 60; s++) { pd.Predict(p, Real(1.0) / 60); pd.Solve(p, Real(1.0) / 60); pd.Finish(p, Real(1.0) / 60); }
		Real worst = 0, vworst = 0;
		for (std::size_t i = 0; i < p.size(); i++) {
			worst = std::fmax(worst, Length(Pos(p, i) - Pos(start, i) - Vec3(1, 2, -3)));
			vworst = std::fmax(vworst, Length(Vec3(p.vx[i], p.vy[i], p.vz[i]) - Vec3(1, 2, -3)));
		}
		const Real eps = kFloat ? Real(1e-3) : Real(1e-9);
		if (!(worst < eps && vworst < eps)) std::printf("rigid motion, material %d: %g m, %g m/s off\n", material, double(worst), double(vworst));
		CHECK(worst < eps && vworst < eps);
	}
}

// the mouse pulls a free corner of the hanging cloth towards it
static void TestMouse() {
	Cloth c = HangingCloth();
	PdSolver pd;
	Setup(pd, c, 0);
	MouseDrag mouse;
	mouse.index = 120;		// the bottom corner opposite the first pin
	mouse.target = Pos(c.particles, 120) + Vec3(0, 0, 1);
	for (int s = 0; s < 120; s++) { pd.Predict(c.particles, Real(1.0) / 60, nullptr, mouse); pd.Solve(c.particles, Real(1.0) / 60); pd.Finish(c.particles, Real(1.0) / 60); }
	CHECK(c.particles.z[120] > Real(0.3));
}

int main() {
	TestConvergence();
	TestChebyshev();
	TestAgainstVbd();
	TestFactoring();
	TestSettledCloth();
	TestSpringEnergy();
	TestRigidMotion();
	TestMouse();
	if (failures)
		std::printf("%d check(s) failed\n", failures);
	else
		std::printf("all checks passed\n");
	return failures ? 1 : 0;
}
