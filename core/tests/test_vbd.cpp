// Last modified: 19 December 2026
// test_vbd: vertex block descent (#32).
//   * the colours: no energy has two particles of the same colour, and every
//     particle has one colour; going through each colour's particles in the
//     opposite order gives the same steps to the last bit
//   * a step solved to convergence is the minimum of the incremental
//     potential G (its gradient is 0) for springs, StVK triangles and StVK
//     tetrahedra, and G goes down from one iteration to the next
//   * a converged step is the minimum Newton's method finds on the whole
//     system; on the same springs it is within 3 % of XPBD's converged step
//     and 10 % of the linearised implicit Euler step
//   * Chebyshev acceleration gets nearer the minimum in the same iterations
//   * a hanging cloth settles where implicit Euler's does, with a few
//     iterations a step
//   * Rayleigh damping (beta) takes the energy out of an oscillating spring
//   * a particle sliding on the ground with friction mu stops after
//     v^2 / (2 mu g); a cloth dropped on the ground rests on it
//   * a cloth moving rigidly with no gravity keeps its shape and its
//     momentum, with Rayleigh damping on: it damps the relative motion only
//
// Prints each failed check; returns 1 if any failed.
#include "opencloth/vbd.h"
#include "opencloth/mass_spring.h"
#include "opencloth/tet_mesh.h"
#include "opencloth/xpbd.h"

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

// a cloth of n x n quads, 2 m wide, hanging from two corners at y = 3
static Cloth HangingCloth(int n = 10) {
	GridDesc g;
	g.nx = g.ny = n;
	g.size_u = g.size_v = 2;
	g.origin[0] = -1; g.origin[1] = 3; g.origin[2] = 0;
	g.axis_v[0] = 0; g.axis_v[1] = -1; g.axis_v[2] = 0;
	Cloth c = MakeGrid(g);
	c.Pin(0);
	c.Pin(std::uint32_t(n));
	return c;
}
static SpringStiffness Undamped() {
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = 0;
	return k;
}
static Real MaxDistance(const ParticleData& a, const ParticleData& b) {
	Real d = 0;
	for (std::size_t i = 0; i < a.size(); i++) d = std::fmax(d, Length(Pos(a, i) - Pos(b, i)));
	return d;
}
static Real MaxLength(const Vec3Array& g) {
	Real m = 0;
	for (std::size_t i = 0; i < g.size(); i++) m = std::fmax(m, Length(Vec3(g.x[i], g.y[i], g.z[i])));
	return m;
}

// the three materials: 0 springs, 1 StVK triangles and the bending springs,
// 2 a soft body of StVK tetrahedra
static void Setup(VbdSolver& v, const Cloth& c, int material, Real beta = 0) {
	v.Clear();
	if (material == 0) {
		SpringStiffness k = Undamped();
		k.kd_struct = -beta * k.ks_struct; k.kd_shear = -beta * k.ks_shear; k.kd_bend = -beta * k.ks_bend;
		v.AddSprings(MakeSprings(c, k));
	} else if (material == 1) {
		v.AddTriangles(c, MembraneLameFromYoung(1000, Real(0.3)), beta);
		SpringStiffness k = Undamped();
		k.ks_struct = k.ks_shear = 0;
		k.kd_bend = -beta * k.ks_bend;
		std::vector<Spring> bend;
		for (const Spring& s : MakeSprings(c, k))
			if (s.ks > 0) bend.push_back(s);
		v.AddSprings(bend);
	} else {
		v.AddTets(c, LameFromYoung(3e4, Real(0.33)), beta);
	}
	v.Build(c.particles.size());
}

static Cloth Body(int material) {
	if (material < 2) return HangingCloth();
	TetBlockDesc d;
	d.nx = 5; d.ny = 2; d.nz = 2;
	d.cell[0] = d.cell[1] = d.cell[2] = Real(0.2);
	d.origin[0] = -Real(0.5); d.origin[1] = 2; d.origin[2] = -Real(0.2);
	d.density = 15;		// a foam, as the apps' soft body
	Cloth c = MakeTetBlock(d);
	for (std::size_t i = 0; i < c.particles.size(); i++)
		if (c.particles.x[i] < -Real(0.49)) c.Pin(std::uint32_t(i));		// held at its x = -0.5 end
	return c;
}

// ---------------------------------------------------------------- the colours

static void TestColours() {
	for (int material = 0; material < 3; material++) {
		Cloth c = Body(material);
		VbdSolver v;
		Setup(v, c, material);
		const std::vector<int>& col = v.Colour();
		bool ok = true;
		auto distinct = [&](const int* idx, int count) {
			for (int a = 0; a < count; a++)
				for (int b = a + 1; b < count; b++)
					if (col[std::size_t(idx[a])] == col[std::size_t(idx[b])]) ok = false;
		};
		for (const VbdSpring& s : v.springs) { const int idx[2] = { s.a, s.b }; distinct(idx, 2); }
		for (const VbdTriangle& t : v.triangles) distinct(t.v, 3);
		for (const VbdTet& t : v.tets) distinct(t.v, 4);
		CHECK(ok);
		std::vector<int> seen(c.particles.size(), 0);
		for (int k = 0; k < v.NumColours(); k++)
			for (int i : v.colours[std::size_t(k)]) {
				seen[std::size_t(i)]++;
				if (col[std::size_t(i)] != k) ok = false;
			}
		CHECK(ok);
		CHECK(std::count(seen.begin(), seen.end(), 1) == int(seen.size()));
		std::printf("material %d: %zu particles, %d colours\n", material, c.particles.size(), v.NumColours());
		CHECK(v.NumColours() <= 32);
	}
}

// the particles of a colour do not depend on each other: in the opposite
// order, 30 steps come out the same to the last bit
static void TestColourOrder() {
	for (int material = 0; material < 3; material++) {
		Cloth a = Body(material), b = Body(material);
		VbdSolver va, vb;
		Setup(va, a, material);
		Setup(vb, b, material);
		for (std::vector<int>& colour : vb.colours) std::reverse(colour.begin(), colour.end());
		const Real h = Real(1.0) / 60;
		for (int s = 0; s < 30; s++) {
			va.Predict(a.particles, h); va.Solve(a.particles, MouseDrag(), h); va.Finish(a.particles, h);
			vb.Predict(b.particles, h); vb.Solve(b.particles, MouseDrag(), h); vb.Finish(b.particles, h);
		}
		CHECK(MaxDistance(a.particles, b.particles) == 0);
		CHECK(MaxDistance(a.particles, Body(material).particles) > Real(0.005));		// it did move
	}
}

// ---------------------------------------------------------------- convergence

// one step of h from the body stretched 10 % along x and at rest: G after
// each of 'iterations' iterations, and |grad G| / (m g) at the end
static void SolveSteps(int material, Real rho, int iterations, std::vector<Real>& g, Real& residual, ParticleData* out = nullptr) {
	Cloth c = Body(material);
	for (std::size_t i = 0; i < c.particles.size(); i++) c.particles.x[i] *= Real(1.1);
	VbdSolver v;
	Setup(v, c, material);
	v.init = VbdInit::Inertia;
	v.rho = rho;
	const Real h = Real(1.0) / 60;
	v.Predict(c.particles, h);
	g.assign(1, v.IncrementalPotential(c.particles, v.positions, h));
	if (rho > 0) {
		v.iterations = iterations;
		v.Solve(c.particles, MouseDrag(), h);
	} else {
		v.iterations = 1;		// without acceleration, one iteration at a time is the same
		for (int it = 0; it < iterations; it++) {
			v.Solve(c.particles, MouseDrag(), h);
			g.push_back(v.IncrementalPotential(c.particles, v.positions, h));
		}
	}
	Vec3Array grad;
	v.PotentialGradient(c.particles, v.positions, h, grad);
	residual = MaxLength(grad) / (c.particles.mass[1] * Real(9.81));
	if (out) {
		v.Finish(c.particles, h);
		*out = c.particles;
	}
}

static void TestConvergence() {
	const char* names[3] = { "springs", "StVK triangles", "StVK tetrahedra" };
	for (int material = 0; material < 3; material++) {
		std::vector<Real> g;
		Real residual;
		SolveSteps(material, 0, 2000, g, residual);
		// G goes down; never up by more than rounding
		int rises = 0;
		for (std::size_t k = 1; k < g.size(); k++)
			if (g[k] > g[k - 1] + std::fabs(g[k - 1]) * (kFloat ? Real(1e-5) : Real(1e-12))) rises++;
		const Real tolerance = kFloat ? Real(0.05) : Real(1e-6);		// float: rounding of m/h^2 (x - y)
		std::printf("%s: G from %g to %g J, |grad G| %g m g after 2000 iterations, %d rises\n", names[material], double(g.front()),
		            double(g.back()), double(residual), rises);
		CHECK(g.back() < g.front());
		CHECK(rises == 0);
		CHECK(residual < tolerance);
	}
}

// Chebyshev: nearer the minimum after 30 iterations, and the same minimum
static void TestChebyshev() {
	for (int material = 0; material < 3; material++) {
		std::vector<Real> g;
		Real plain, fast, converged;
		SolveSteps(material, 0, 30, g, plain);
		SolveSteps(material, Real(0.9), 30, g, fast);
		SolveSteps(material, Real(0.9), 2000, g, converged);
		std::printf("material %d after 30 iterations: |grad G| %g m g, %g with Chebyshev (rho 0.9)\n", material, double(plain), double(fast));
		CHECK(fast < plain);
		CHECK(converged < (kFloat ? Real(0.05) : Real(1e-6)));
	}
}

// Newton's method on the whole of G, with the exact Hessian (dense, in
// double) and a backtracking line search: the minimum VBD should reach, found
// another way. From x (the initial guess), for the solver's energies and y.
static void NewtonMinimum(const VbdSolver& v, const ParticleData& p, Real h, Vec3Array& x) {
	const std::size_t n = p.size(), m = 3 * n;
	auto Element = [&](std::vector<double>& H, const int* idx, int count, const Mat3* blocks) {
		for (int a = 0; a < count; a++)
			for (int b = 0; b < count; b++) {
				const Mat3& blk = blocks[a * count + b];
				for (int r = 0; r < 3; r++)
					for (int c = 0; c < 3; c++) {
						const Real val = r == 0 ? blk.c[c].x : (r == 1 ? blk.c[c].y : blk.c[c].z);
						H[(3 * std::size_t(idx[a]) + std::size_t(r)) * m + 3 * std::size_t(idx[b]) + std::size_t(c)] += double(val);
					}
			}
	};
	auto At = [&](const Vec3Array& q, int i) { return Vec3(q.x[std::size_t(i)], q.y[std::size_t(i)], q.z[std::size_t(i)]); };
	for (int iteration = 0; iteration < 50; iteration++) {
		Vec3Array g;
		v.PotentialGradient(p, x, h, g);
		if (MaxLength(g) < Real(1e-11)) break;
		std::vector<double> H(m * m, 0.0), rhs(m);
		for (std::size_t i = 0; i < n; i++)
			for (int r = 0; r < 3; r++) H[(3 * i + std::size_t(r)) * m + 3 * i + std::size_t(r)] += double(p.mass[i] / (h * h));
		for (const VbdSpring& s : v.springs) {
			Mat3 hb[2][2];
			SpringHessian(At(x, s.a), At(x, s.b), s.rest, s.ks, false, hb);
			const int idx[2] = { s.a, s.b };
			Element(H, idx, 2, &hb[0][0]);
		}
		for (const VbdTriangle& e : v.triangles) {
			const Vec3 xs[3] = { At(x, e.v[0]), At(x, e.v[1]), At(x, e.v[2]) };
			Mat3 hb[3][3];
			StvkHessian(e.rest, e.lame, xs, hb);
			Element(H, e.v, 3, &hb[0][0]);
		}
		for (const VbdTet& e : v.tets) {
			const Vec3 xs[4] = { At(x, e.v[0]), At(x, e.v[1]), At(x, e.v[2]), At(x, e.v[3]) };
			Mat3 hb[4][4];
			StvkHessian(e.rest, e.lame, xs, hb);
			Element(H, e.v, 4, &hb[0][0]);
		}
		for (std::size_t i = 0; i < n; i++) {
			rhs[3 * i] = -double(g.x[i]); rhs[3 * i + 1] = -double(g.y[i]); rhs[3 * i + 2] = -double(g.z[i]);
			if (!(p.inv_mass[i] > 0))		// pinned: no move
				for (std::size_t r = 3 * i; r < 3 * i + 3; r++) {
					for (std::size_t c = 0; c < m; c++) H[r * m + c] = H[c * m + r] = 0;
					H[r * m + r] = 1;
					rhs[r] = 0;
				}
		}
		// Gaussian elimination with partial pivoting
		for (std::size_t k = 0; k < m; k++) {
			std::size_t piv = k;
			for (std::size_t r = k + 1; r < m; r++) if (std::fabs(H[r * m + k]) > std::fabs(H[piv * m + k])) piv = r;
			if (piv != k) { for (std::size_t c = 0; c < m; c++) std::swap(H[k * m + c], H[piv * m + c]); std::swap(rhs[k], rhs[piv]); }
			for (std::size_t r = k + 1; r < m; r++) {
				const double f = H[r * m + k] / H[k * m + k];
				if (f == 0) continue;
				for (std::size_t c = k; c < m; c++) H[r * m + c] -= f * H[k * m + c];
				rhs[r] -= f * rhs[k];
			}
		}
		std::vector<double> d(m);
		for (std::size_t k = m; k-- > 0;) {
			double sum = rhs[k];
			for (std::size_t c = k + 1; c < m; c++) sum -= H[k * m + c] * d[c];
			d[k] = sum / H[k * m + k];
		}
		// halve the step until G goes down
		const Real g0 = v.IncrementalPotential(p, x, h);
		Real t = 1;
		for (int halving = 0; halving < 30; halving++, t /= 2) {
			Vec3Array trial = x;
			for (std::size_t i = 0; i < n; i++)
				trial.set(i, x.x[i] + t * Real(d[3 * i]), x.y[i] + t * Real(d[3 * i + 1]), x.z[i] + t * Real(d[3 * i + 2]));
			if (v.IncrementalPotential(p, trial, h) <= g0) { x = trial; break; }
		}
	}
}

// the converged step against Newton's, and against XPBD's and implicit Euler's
// on the same springs
static void TestAgainstOtherSolvers() {
	const Real h = Real(1.0) / 60;
	const char* names[3] = { "springs", "StVK triangles", "StVK tetrahedra" };
	for (int material = 0; material < 3; material++) {
		Cloth c = Body(material);
		for (std::size_t i = 0; i < c.particles.size(); i++) c.particles.x[i] *= Real(1.1);
		VbdSolver v;
		Setup(v, c, material);
		v.init = VbdInit::Inertia;
		v.iterations = 3000;
		v.Predict(c.particles, h);
		Vec3Array newton = v.positions;
		v.Solve(c.particles, MouseDrag(), h);
		NewtonMinimum(v, c.particles, h, newton);
		Real apart = 0, moved = 0;
		for (std::size_t i = 0; i < newton.size(); i++) {
			apart = std::fmax(apart, Length(Vec3(newton.x[i] - v.positions.x[i], newton.y[i] - v.positions.y[i], newton.z[i] - v.positions.z[i])));
			moved = std::fmax(moved, Length(Vec3(newton.x[i], newton.y[i], newton.z[i]) - Pos(c.particles, i)));
		}
		std::printf("%s, one step: moved %g m; VBD %g m from Newton's minimum\n", names[material], double(moved), double(apart));
		CHECK(moved > Real(0.002));
		CHECK(apart < (kFloat ? Real(1e-5) : Real(1e-8) * moved));
	}
	std::vector<Real> g;
	Real residual;
	ParticleData vbd;
	SolveSteps(0, 0, 3000, g, residual, &vbd);
	auto stretched = [&]() {
		Cloth c = HangingCloth();
		for (std::size_t i = 0; i < c.particles.size(); i++) c.particles.x[i] *= Real(1.1);
		return c;
	};
	Cloth a = stretched(), b = stretched();
	const ParticleData start = a.particles;
	XpbdSolver x;
	x.iterations = 20000;
	x.Init(MakeSprings(a, Undamped()));
	x.Predict(a.particles, h);
	x.Project(a.particles, MouseDrag(), Ground(-100), h);
	x.Finish(a.particles, h);
	const std::vector<Spring> springs = MakeSprings(b, Undamped());
	ImplicitEuler implicit;
	implicit.tolerance = Real(1e-10);
	implicit.max_iterations = 2000;
	ForceParams params;
	Vec3Array f;
	ComputeForces(b.particles, springs, params, MouseDrag(), f);
	implicit.Step(b.particles, springs, f, MouseDrag(), h);
	const Real moved = MaxDistance(vbd, start), to_xpbd = MaxDistance(vbd, a.particles), to_implicit = MaxDistance(vbd, b.particles);
	// XPBD moves each particle along the gradients of the moment it is
	// projected, so even converged it is not quite at the minimum (Macklin et
	// al. drop that term); implicit Euler linearises the springs once
	std::printf("springs, one step: from XPBD's %g m, from (linearised) implicit Euler's %g m\n", double(to_xpbd), double(to_implicit));
	CHECK(to_xpbd < Real(0.03) * moved);
	CHECK(to_implicit < Real(0.1) * moved);
}

// a hanging cloth settles where implicit Euler's does, with 10 iterations of
// 1/60 s, or 5 substeps of 2 iterations
static ParticleData Settle(int iterations, int substeps, bool stvk) {
	Cloth c = HangingCloth();
	VbdSolver v;
	if (stvk) {
		Setup(v, c, 1, Real(0.01));
	} else {
		SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = -Real(1.0);
		v.AddSprings(MakeSprings(c, k));
		v.Build(c.particles.size());
	}
	v.iterations = iterations;
	const Real h = Real(1.0) / 60 / Real(substeps);
	for (int s = 0; s < 600 * substeps; s++) {
		v.Predict(c.particles, h);
		v.Solve(c.particles, MouseDrag(), h);
		v.Finish(c.particles, h);
	}
	return c.particles;
}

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
	const ParticleData ten = Settle(10, 1, false), small = Settle(2, 5, false), stvk = Settle(4, 10, true);
	const Real d10 = MaxDistance(ten, c.particles), dsmall = MaxDistance(small, c.particles);
	std::printf("settled cloth from implicit Euler's: 10 iterations %g m, 5 substeps of 2 %g m\n", double(d10), double(dsmall));
	CHECK(d10 < Real(0.01));
	CHECK(dsmall < Real(0.01));
	// StVK triangles of 1000 N/m, 10 substeps of 4 iterations (a membrane this
	// stiff on particles this light needs them; with 10 iterations of 1/60 s
	// it keeps moving): it hangs, still and finite, a little lower than at rest
	bool finite = true;
	for (std::size_t i = 0; i < stvk.size(); i++)
		finite = finite && std::isfinite(stvk.x[i]) && std::isfinite(stvk.y[i]) && std::isfinite(stvk.z[i]);
	CHECK(finite);
	CHECK(stvk.y[115] < Real(1.0) - Real(0.002) && stvk.y[115] > Real(0.5));
	Real vmax = 0;
	for (std::size_t i = 0; i < stvk.size(); i++) vmax = std::fmax(vmax, Length(Vec3(stvk.vx[i], stvk.vy[i], stvk.vz[i])));
	CHECK(vmax < Real(0.05));
}

// ---------------------------------------------------------------- damping

// a mass on a spring pulled 10 cm and let go, no gravity: its energy after 2 s
static Real SpringEnergyAfter(Real beta) {
	ParticleData p;
	p.resize(2);
	p.set_position(0, 0, 0, 0);
	p.set_position(1, 0, -Real(1.1), 0);
	for (std::size_t i = 0; i < 2; i++) { p.set_velocity(i, 0, 0, 0); p.set_mass(i, Real(0.1)); }
	p.inv_mass[0] = 0;
	VbdSolver v;
	v.gravity = Vec3(0, 0, 0);
	v.iterations = 20;
	v.springs.push_back(VbdSpring{ 0, 1, 1, 50, beta });
	v.Build(2);
	const Real h = Real(1.0) / 600;
	for (int s = 0; s < 1200; s++) {
		v.Predict(p, h);
		v.Solve(p, MouseDrag(), h);
		v.Finish(p, h);
	}
	const Real stretch = -p.y[1] - 1;
	return Real(0.5) * Real(0.1) * p.vy[1] * p.vy[1] + Real(0.5) * 50 * stretch * stretch;
}

static void TestDamping() {
	const Real e0 = Real(0.5) * 50 * Real(0.01), none = SpringEnergyAfter(0), damped = SpringEnergyAfter(Real(0.02));
	// implicit Euler's own damping: each step multiplies the energy by
	// 1 / (1 + (omega h)^2), omega^2 = k / m
	const Real wh2 = Real(50.0 / 0.1) / (600 * 600), expected = e0 * std::pow(1 / (1 + wh2), Real(1200));
	std::printf("spring energy after 2 s: %g J of %g (implicit Euler: %g), %g J with beta 0.02 s\n", double(none), double(e0),
	            double(expected), double(damped));
	CHECK(std::fabs(none / expected - 1) < Real(0.05));
	CHECK(damped < Real(0.01) * none);
}

// ---------------------------------------------------------------- contacts

// what is still under the ground after a solve goes onto it, found where it
// is now (the contacts found before the solve would put it back where they
// were found, undoing the friction)
static void PushOut(const Ground& ground, Vec3Array& x, const std::vector<Real>& inv_mass) {
	std::vector<Contact> after;
	FindObstacleContacts(ground, nullptr, 0, false, Points{ x.x.data(), x.y.data(), x.z.data() }, x.size(), after);
	for (const Contact& c : after)
		ApplyContactPosition(c, x.x.data(), x.y.data(), x.z.data(), inv_mass.data());
}

// one particle on the ground at 2 m/s, friction mu: it stops after v^2 / (2 mu g)
static void TestFriction() {
	const Real mu = Real(0.5), v0 = 2, h = Real(1.0) / 600;
	ParticleData p;
	p.resize(1);
	p.set_position(0, 0, 0, 0);
	p.set_velocity(0, v0, 0, 0);
	p.set_mass(0, Real(0.01));
	VbdSolver v;
	v.iterations = 5;
	v.contact_stiffness = Real(1e5);
	v.Build(1);
	const Ground ground(0, mu);
	for (int s = 0; s < 1200; s++) {
		v.Predict(p, h);
		v.contacts.clear();
		const Vec3Array& y = v.Inertia();
		FindObstacleContacts(ground, nullptr, 0, false, Points{ y.x.data(), y.y.data(), y.z.data() }, 1, v.contacts);
		v.Solve(p, MouseDrag(), h);
		PushOut(ground, v.positions, p.inv_mass);
		v.Finish(p, h);
	}
	const Real expected = v0 * v0 / (2 * mu * Real(9.81));
	std::printf("slid %g m (v^2 / (2 mu g) = %g m), speed %g m/s, height %g m\n", double(p.x[0]), double(expected), double(std::fabs(p.vx[0])),
	            double(p.y[0]));
	CHECK(std::fabs(p.x[0] / expected - 1) < Real(0.1));
	CHECK(std::fabs(p.vx[0]) < Real(1e-3));
	CHECK(std::fabs(p.y[0]) < Real(1e-6));
}

// a cloth dropped flat from 0.5 m rests on the ground
static void TestDrop() {
	GridDesc g;
	g.nx = g.ny = 10;
	g.size_u = g.size_v = 2;
	g.origin[0] = -1; g.origin[1] = Real(0.5); g.origin[2] = -1;
	Cloth c = MakeGrid(g);
	VbdSolver v;
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = -Real(0.25);
	v.AddSprings(MakeSprings(c, k));
	v.Build(c.particles.size());
	const Ground ground(0, Real(0.3));
	const Real h = Real(1.0) / 600;
	Real lowest = 0;
	for (int s = 0; s < 1200; s++) {
		v.Predict(c.particles, h);
		v.contacts.clear();
		const Vec3Array& y = v.Inertia();
		FindObstacleContacts(ground, nullptr, 0, false, Points{ y.x.data(), y.y.data(), y.z.data() }, y.size(), v.contacts);
		v.Solve(c.particles, MouseDrag(), h);
		for (std::size_t i = 0; i < y.size(); i++) lowest = std::fmin(lowest, v.positions.y[i]);
		PushOut(ground, v.positions, c.particles.inv_mass);
		v.Finish(c.particles, h);
	}
	Real high = 0, vmax = 0;
	for (std::size_t i = 0; i < c.particles.size(); i++) {
		high = std::fmax(high, std::fabs(c.particles.y[i]));
		vmax = std::fmax(vmax, Length(Vec3(c.particles.vx[i], c.particles.vy[i], c.particles.vz[i])));
	}
	std::printf("dropped cloth: %g m deepest during the solves, %g m off the ground at the end, speed %g m/s\n", double(-lowest), double(high),
	            double(vmax));
	CHECK(-lowest < Real(0.005));
	CHECK(high < Real(1e-4));
	CHECK(vmax < Real(0.01));
}

// ---------------------------------------------------------------- rigid motion

static void TestRigidMotion() {
	for (int material = 0; material < 3; material++) {
		Cloth c = Body(material);
		ParticleData& p = c.particles;
		for (std::size_t i = 0; i < p.size(); i++) { p.inv_mass[i] = 1 / p.mass[i]; p.set_velocity(i, 1, 2, -3); }
		const ParticleData start = p;
		VbdSolver v;
		Setup(v, c, material, Real(0.01));		// Rayleigh damping does not damp a rigid motion
		v.gravity = Vec3(0, 0, 0);
		for (int s = 0; s < 60; s++) {
			v.Predict(p, Real(1.0) / 60);
			v.Solve(p, MouseDrag(), Real(1.0) / 60);
			v.Finish(p, Real(1.0) / 60);
		}
		Real worst = 0, vworst = 0;
		for (std::size_t i = 0; i < p.size(); i++) {
			worst = std::fmax(worst, Length(Pos(p, i) - Pos(start, i) - Vec3(1, 2, -3)));
			vworst = std::fmax(vworst, Length(Vec3(p.vx[i], p.vy[i], p.vz[i]) - Vec3(1, 2, -3)));
		}
		const Real eps = kFloat ? Real(1e-3) : Real(1e-9);
		CHECK(worst < eps && vworst < eps);
	}
}

int main() {
	TestColours();
	TestColourOrder();
	TestConvergence();
	TestChebyshev();
	TestAgainstOtherSolvers();
	TestSettledCloth();
	TestDamping();
	TestFriction();
	TestDrop();
	TestRigidMotion();
	if (failures)
		std::printf("%d check(s) failed\n", failures);
	else
		std::printf("all checks passed\n");
	return failures ? 1 : 0;
}
