// Last modified: 20 December 2026
// bench_solvers: the solver comparison (#60). Not a test: run it by hand in a
// Release build,
//
//   bench_solvers [--csv directory] [--quick]
//
// It prints four tables (Markdown) and, with --csv, writes them as CSV files
// for tools/plot_solver_comparison.py. Every method is run as its own short
// loop over the core's solvers, as in test_stability and the apps.
//
// A. The apps' defaults. Every CPU cloth method with the settings the apps
//    start with, on their scene (the 4 m cloth of 20 x 20 quads held at two
//    corners falls onto the ellipsoid, 10 s): the time per 1/60 s frame, the
//    largest stretch of a warp or weft edge at the end, and the kinetic
//    energy at the end (has it settled?). The methods do not simulate the
//    same material: each has its own springs, damping, stiffness or
//    constraints, as the apps have them.
//
// B. Same springs, same equation. The methods built on the mass-spring
//    springs (ks 500/500/600 N/m) all given the same undamped springs, no air
//    drag and no strain limiting, so that they all solve one ordinary
//    differential equation. The cloth hangs from two corners with no
//    ellipsoid; after 1 s of its fall the positions are compared with RK4 at
//    a step of 1/24 000 s (the reference: converged to about 1e-9 m). Each
//    method runs at several substeps (and iterations): the error against the
//    time per frame shows what accuracy a time budget buys. Explicit Euler
//    is unstable on undamped springs at any step, and says so.
//
// C. Stretch against time. The methods that hold the cloth (nearly)
//    inextensible, PBD, SBD, AVBD and ESIC, on the hanging cloth for 3 s:
//    the largest stretch of a warp or weft edge over the last second against
//    the time per frame, as their iterations or tolerance change.
//
// D. Resolution. The hanging cloth at 10, 20 and 40 quads per side (the
//    same 4 m and 200 g/m^2, so lighter particles) with the apps' defaults,
//    2 s: the time per frame. The explicit methods take the substeps their
//    springs need to be stable, as the apps' auto substeps do.
#include "opencloth/cloth.h"
#include "opencloth/colliders.h"
#include "opencloth/contact.h"
#include "opencloth/corotated_fem.h"
#include "opencloth/energy.h"
#include "opencloth/fast_projection.h"
#include "opencloth/imex.h"
#include "opencloth/mass_spring.h"
#include "opencloth/pbd.h"
#include "opencloth/pd.h"
#include "opencloth/sbd.h"
#include "opencloth/vbd.h"
#include "opencloth/xpbd.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <memory>
#include <string>
#include <vector>

using namespace opencloth;

const Real kFrame = Real(1.0) / Real(60.0);

// ---------------------------------------------------------------- the scene

struct Setup {
	int quads = 20;
	bool ellipsoid = true;
	bool fair = false;		// B: undamped springs, no drag, no strain limiting
	int substeps = 0;		// 0: the method's default
	int iterations = 0;		// 0: the method's default
	Real tolerance = 0;		// ESIC's permissible strain (0: its default)
	Real cg_tolerance = 0;		// implicit Euler's conjugate gradients (0: the apps' 0.001)
};

static Cloth MakeCloth(int quads) {
	GridDesc g;		// 4 m, 200 g/m^2, horizontal at y = 5
	g.nx = g.ny = quads;
	Cloth c = MakeGrid(g);
	c.Pin(GridIndex(quads, 0, 0));
	c.Pin(GridIndex(quads, quads, 0));
	return c;
}

static Ellipsoid MakeEllipsoid() {
	const Real c = std::cos(Real(3.14159265) / 4), s = std::sin(Real(3.14159265) / 4);
	Ellipsoid e;
	const Real t[16] = { 1, 0, 0, 0, 0, c, s, 0, 0, -s * Real(0.5), c * Real(0.5), 0, 0, 2, 0, 1 };
	const Real i[16] = { 1, 0, 0, 0, 0, c, -2 * s, 0, 0, s, 2 * c, 0, 0, -2 * c, 4 * s, 1 };
	for (int k = 0; k < 16; k++) { e.transform.m[k] = t[k]; e.inverse.m[k] = i[k]; }
	e.radius = Real(1.05);		// the apps' margin of 0.05
	return e;
}

const Real kFriction = Real(0.2);

// one method on one scene; Frame() advances it by 1/60 s
struct Sim {
	Cloth cloth;
	Ellipsoid ellipsoid = MakeEllipsoid();
	bool has_ellipsoid;
	Ground ground;
	std::vector<Contact> contacts;
	explicit Sim(const Setup& s) : cloth(MakeCloth(s.quads)), has_ellipsoid(s.ellipsoid) {}
	const Ellipsoid* obstacle() const { return has_ellipsoid ? &ellipsoid : nullptr; }
	virtual ~Sim() {}
	virtual void Frame() = 0;
	ParticleData& p() { return cloth.particles; }

	// the obstacles on the particles themselves, then the velocities slide
	void CollideVelocities() {
		ParticleData& q = p();
		contacts.clear();
		FindObstacleContacts(ground, obstacle(), kFriction, false, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(), contacts);
		for (const Contact& c : contacts) {
			ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), q.inv_mass.data());
			ApplyContactVelocity(c, q.vx.data(), q.vy.data(), q.vz.data(), q.inv_mass.data());
		}
	}
	// the obstacles on solved positions x, with Coulomb friction on the slide
	// from the particles' positions (XPBD, PD, ESIC)
	void CollidePositions(Vec3Array& x, Real h, bool ground_too = true) {
		ParticleData& q = p();
		contacts.clear();
		FindObstacleContacts(ground_too ? ground : Ground(-Real(1e30)), obstacle(), kFriction, false, Points{ x.x.data(), x.y.data(), x.z.data() },
		                     x.size(), contacts);
		const Points start{ q.x.data(), q.y.data(), q.z.data() };
		for (const Contact& c : contacts) {
			ApplyContactPosition(c, x.x.data(), x.y.data(), x.z.data(), q.inv_mass.data());
			ApplyContactPositionFriction(c, start, h, x.x.data(), x.y.data(), x.z.data());
		}
	}
};

// the substeps that keep h 5 % below a stable step (the apps' auto substeps)
static int Required(Real stable) { return std::max(1, int(std::ceil(double(kFrame) / (0.95 * double(stable))))); }

// ---------------------------------------------------------------- the methods

// the mass-spring integrators: 0 explicit Euler, 1 midpoint, 2 RK4,
// 3 semi-implicit Euler, 4 Verlet, 5 implicit Euler, 6 IMEX
struct MassSpring : Sim {
	int integrator, substeps;
	bool fair;
	std::vector<Spring> springs;
	ForceParams forces;
	Vec3Array f, v, x_last;
	ImplicitEuler implicit;
	Imex imex;
	MassSpring(const Setup& s, int integrator_) : Sim(s), integrator(integrator_), fair(s.fair) {
		SpringStiffness k;		// the apps' defaults
		const Real kd = integrator <= 2 ? -Real(1.0) : integrator <= 4 ? -Real(0.25) : -Real(2.0);
		k.kd_struct = k.kd_shear = k.kd_bend = fair ? Real(0.0) : kd;
		springs = MakeSprings(cloth, k);
		forces.damping = (fair || integrator >= 5) ? Real(0.0) : -Real(1.25);
		const int defaults[7] = { 48, 48, 48, 24, 24, 2, 8 };
		substeps = s.substeps ? s.substeps : defaults[integrator];
		if (!s.substeps && integrator <= 4) {		// auto substeps
			const SpringRates r = MaxSpringRates(cloth.particles, springs);
			substeps = std::max(substeps, Required(integrator <= 2 ? ExplicitStableStep(r) : SemiImplicitStableStep(r)));
		}
		const ParticleData& q = cloth.particles;
		if (integrator == 6) imex.Init(q, springs, kFrame / Real(substeps));
		if (s.cg_tolerance > 0) {
			implicit.tolerance = s.cg_tolerance;
			implicit.max_iterations = 1000;
		}
		x_last.x = q.x; x_last.y = q.y; x_last.z = q.z;
	}
	void Frame() override {
		ParticleData& q = p();
		const MouseDrag mouse;
		const Real h = kFrame / Real(substeps);
		auto compute = [&]() { ComputeForces(q, springs, forces, mouse, f); };
		for (int s = 0; s < substeps; s++) {
			switch (integrator) {
			case 0: compute(); IntegrateExplicitEuler(q, f, h); break;
			case 1: compute(); IntegrateMidpoint(q, f, h, compute); break;
			case 2: compute(); IntegrateRK4(q, f, h, compute); break;
			case 3: compute(); IntegrateSemiImplicitEuler(q, f, h); break;
			case 4:
				VerletVelocities(q, x_last, h, v);
				ComputeForces(q, v, springs, forces, mouse, f);
				IntegrateVerlet(q, x_last, f, h);
				break;
			case 5: compute(); implicit.Step(q, springs, f, mouse, h); break;
			case 6: compute(); imex.Step(q, f, h); break;
			}
			contacts.clear();
			FindObstacleContacts(ground, obstacle(), kFriction, false, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(), contacts);
			for (const Contact& c : contacts) {
				ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), q.inv_mass.data());
				if (integrator == 4)
					ApplyContactVerlet(c, Points{ q.x.data(), q.y.data(), q.z.data() }, x_last.x.data(), x_last.y.data(), x_last.z.data(),
					                   q.inv_mass.data(), h);
				else
					ApplyContactVelocity(c, q.vx.data(), q.vy.data(), q.vz.data(), q.inv_mass.data());
			}
			if (fair) continue;
			if (integrator == 4) LimitStrainPositions(q, springs);
			else LimitStrain(q, springs, h);
		}
	}
};

struct CorotatedFemSim : Sim {
	CorotatedFem fem;
	explicit CorotatedFemSim(const Setup& s) : Sim(s) {
		fem.mass_damping = Real(0.5);
		fem.InitTriangles(cloth, Real(1000.0), Real(0.3), Real(600.0), -Real(2.0));
	}
	void Frame() override {
		for (int s = 0; s < 4; s++) {
			fem.Step(p(), Vec3(0, -Real(9.81), 0), MouseDrag(), kFrame / 4);
			CollideVelocities();
		}
	}
};

struct PbdSim : Sim {
	PbdSolver solver;
	explicit PbdSim(const Setup& s) : Sim(s) {
		if (s.iterations) solver.iterations = s.iterations;
		solver.Init(cloth, Real(1.0), Real(0.5));
	}
	void Frame() override {
		solver.Predict(p(), kFrame);
		solver.Project(p(), PbdMouse(), ground);
		CollidePositions(solver.predicted, kFrame, false);
		solver.Finish(p(), kFrame);
	}
};

struct SbdSim : Sim {
	SbdSolver solver;
	explicit SbdSim(const Setup& s) : Sim(s) {
		if (s.iterations) solver.iterations = s.iterations;
		solver.Init(cloth, SbdStiffness());
	}
	void Frame() override {
		solver.Predict(p(), kFrame);
		solver.Project(p(), PbdMouse(), ground);
		CollidePositions(solver.predicted(), kFrame, false);
		solver.Finish(p(), kFrame);
	}
};

struct XpbdSim : Sim {
	XpbdSolver solver;
	int substeps;
	explicit XpbdSim(const Setup& s) : Sim(s), substeps(s.substeps ? s.substeps : 10) {
		SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = s.fair ? Real(0.0) : -Real(0.25);
		solver.iterations = s.iterations ? s.iterations : 2;
		solver.Init(MakeSprings(cloth, k));
	}
	void Frame() override {
		const Real h = kFrame / Real(substeps);
		for (int sub = 0; sub < substeps; sub++) {
			solver.Predict(p(), h);
			solver.Project(p(), MouseDrag(), ground, h);
			CollidePositions(solver.predicted, h, false);
			solver.Finish(p(), h);
		}
	}
};

// VBD on the springs or StVK triangles; with 'augmented', AVBD with the
// structural and shear springs hard
struct VbdSim : Sim {
	VbdSolver solver;
	int substeps;
	VbdSim(const Setup& s, bool stvk, bool augmented) : Sim(s), substeps(s.substeps ? s.substeps : augmented ? 20 : 10) {
		SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = s.fair ? Real(0.0) : -Real(0.25);
		solver.augmented = augmented;
		if (stvk) {
			solver.AddTriangles(cloth, MembraneLameFromYoung(1000, Real(0.3)), Real(0.0005));
			k.ks_struct = k.ks_shear = 0;
			std::vector<Spring> bend;
			for (const Spring& sp : MakeSprings(cloth, k))
				if (sp.ks > 0) bend.push_back(sp);
			solver.AddSprings(bend);
		} else {
			solver.AddSprings(MakeSprings(cloth, k));
			if (augmented)
				for (std::size_t e = 0; e < cloth.num_edges(); e++) solver.springs[e].hard = true;
		}
		solver.Build(cloth.particles.size());
		solver.iterations = s.iterations ? s.iterations : 2;
	}
	void Frame() override {
		ParticleData& q = p();
		const Real h = kFrame / Real(substeps);
		for (int sub = 0; sub < substeps; sub++) {
			solver.Predict(q, h);
			const Vec3Array& y = solver.Inertia();
			solver.contacts.clear();
			FindObstacleContacts(ground, obstacle(), kFriction, false, Points{ y.x.data(), y.y.data(), y.z.data() }, y.size(), solver.contacts);
			solver.Solve(q, MouseDrag(), h);
			Vec3Array& x = solver.positions;
			contacts.clear();
			FindObstacleContacts(ground, obstacle(), kFriction, false, Points{ x.x.data(), x.y.data(), x.z.data() }, x.size(), contacts);
			for (const Contact& c : contacts)
				ApplyContactPosition(c, x.x.data(), x.y.data(), x.z.data(), q.inv_mass.data());
			solver.Finish(q, h);
		}
	}
};

struct PdSim : Sim {
	PdSolver solver;
	int substeps;
	PdSim(const Setup& s, bool strain) : Sim(s), substeps(s.substeps ? s.substeps : 10) {
		SpringStiffness k;
		if (strain) {
			solver.AddTriangles(cloth, MembraneLameFromYoung(1000, Real(0.3)).mu);
			k.ks_struct = k.ks_shear = 0;
		}
		solver.AddSprings(MakeSprings(cloth, k));
		solver.iterations = s.iterations ? s.iterations : 2;
	}
	void Frame() override {
		const Real h = kFrame / Real(substeps);
		for (int sub = 0; sub < substeps; sub++) {
			solver.Predict(p(), h);
			solver.Solve(p(), h);
			CollidePositions(solver.positions, h);
			solver.Finish(p(), h);
		}
	}
};

struct EsicSim : Sim {
	FastProjectionSolver solver;
	int substeps;
	explicit EsicSim(const Setup& s) : Sim(s), substeps(s.substeps ? s.substeps : 10) {
		solver.AddCloth(cloth, SpringStiffness());
		if (s.tolerance > 0) solver.tolerance = s.tolerance;
	}
	void Frame() override {
		const Real h = kFrame / Real(substeps);
		for (int sub = 0; sub < substeps; sub++)
			solver.Step(p(), h, nullptr, MouseDrag(), [&](const ParticleData&, Vec3Array& x, Real hh) { CollidePositions(x, hh); });
	}
};

// ---------------------------------------------------------------- the methods by name

struct MethodInfo {
	const char* name;
	std::function<std::unique_ptr<Sim>(const Setup&)> make;
};

static std::vector<MethodInfo> Methods() {
	std::vector<MethodInfo> m;
	const char* ms_names[7] = { "explicit Euler", "midpoint (RK2)", "Runge-Kutta (RK4)", "semi-implicit Euler", "Verlet", "implicit Euler", "IMEX" };
	for (int i = 0; i < 7; i++)
		m.push_back({ ms_names[i], [i](const Setup& s) { return std::unique_ptr<Sim>(new MassSpring(s, i)); } });
	m.push_back({ "corotated FEM", [](const Setup& s) { return std::unique_ptr<Sim>(new CorotatedFemSim(s)); } });
	m.push_back({ "PBD", [](const Setup& s) { return std::unique_ptr<Sim>(new PbdSim(s)); } });
	m.push_back({ "XPBD", [](const Setup& s) { return std::unique_ptr<Sim>(new XpbdSim(s)); } });
	m.push_back({ "SBD", [](const Setup& s) { return std::unique_ptr<Sim>(new SbdSim(s)); } });
	m.push_back({ "VBD", [](const Setup& s) { return std::unique_ptr<Sim>(new VbdSim(s, false, false)); } });
	m.push_back({ "VBD (StVK)", [](const Setup& s) { return std::unique_ptr<Sim>(new VbdSim(s, true, false)); } });
	m.push_back({ "AVBD", [](const Setup& s) { return std::unique_ptr<Sim>(new VbdSim(s, false, true)); } });
	m.push_back({ "PD", [](const Setup& s) { return std::unique_ptr<Sim>(new PdSim(s, false)); } });
	m.push_back({ "PD (strain)", [](const Setup& s) { return std::unique_ptr<Sim>(new PdSim(s, true)); } });
	m.push_back({ "ESIC", [](const Setup& s) { return std::unique_ptr<Sim>(new EsicSim(s)); } });
	return m;
}

static const MethodInfo& Find(const std::vector<MethodInfo>& all, const char* name) {
	for (const MethodInfo& m : all)
		if (!std::strcmp(m.name, name)) return m;
	std::printf("no method %s\n", name);
	return all[0];
}

// ---------------------------------------------------------------- measurements

// the largest stretch of a warp or weft (structural) edge, (len - rest) / rest
static double Stretch(const Cloth& c) {
	double most = 0;
	for (std::size_t e = 0; e < c.num_edges(); e++)
		if (c.edge_kind[e] == EdgeKind::Structural)
			most = std::max(most, double((c.particles.distance(c.edges[2 * e], c.edges[2 * e + 1]) - c.edge_rest[e]) / c.edge_rest[e]));
	return most;
}

static double Kinetic(const ParticleData& p) {
	double e = 0;
	for (std::size_t i = 0; i < p.size(); i++)
		e += 0.5 * double(p.mass[i]) * double(p.vx[i] * p.vx[i] + p.vy[i] * p.vy[i] + p.vz[i] * p.vz[i]);
	return e;
}

static bool Finite(const ParticleData& p) {
	for (std::size_t i = 0; i < p.size(); i++)
		if (!std::isfinite(p.x[i]) || !std::isfinite(p.y[i]) || !std::isfinite(p.z[i])) return false;
	return true;
}

// the RMS distance between the particles of two cloths (m)
static double Rms(const ParticleData& a, const ParticleData& b) {
	double sum = 0;
	for (std::size_t i = 0; i < a.size(); i++) {
		const double dx = double(a.x[i] - b.x[i]), dy = double(a.y[i] - b.y[i]), dz = double(a.z[i] - b.z[i]);
		sum += dx * dx + dy * dy + dz * dz;
	}
	return std::sqrt(sum / double(a.size()));
}

struct Run {
	double ms = 0;			// per frame
	bool finite = true;
};

// 'frames' frames of sim; each frame's time, and 'each' after it
static Run Simulate(Sim& sim, int frames, const std::function<void(int)>& each = nullptr) {
	Run r;
	double total = 0;
	for (int k = 0; k < frames; k++) {
		const auto t0 = std::chrono::steady_clock::now();
		sim.Frame();
		total += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
		if (!Finite(sim.p())) { r.finite = false; break; }
		if (each) each(k);
	}
	r.ms = total / frames;
	return r;
}

// a CSV file in the directory given with --csv, or none
struct Csv {
	FILE* f = nullptr;
	Csv(const char* dir, const char* name, const char* header) {
		if (!dir) return;
		const std::string path = std::string(dir) + "/" + name;
		f = std::fopen(path.c_str(), "w");
		if (f) std::fprintf(f, "%s\n", header);
	}
	~Csv() { if (f) std::fclose(f); }
};

// ---------------------------------------------------------------- A, B, C, D

static void Defaults(const std::vector<MethodInfo>& all, const char* dir, int frames) {
	std::printf("\n## A. The apps' defaults: the cloth onto the ellipsoid, %.0f s\n\n", double(frames) / 60);
	std::printf("| Method | ms per frame | largest warp/weft stretch at the end | kinetic energy at the end (J) |\n|---|---|---|---|\n");
	Csv csv(dir, "a_defaults.csv", "method,ms,stretch,kinetic");
	for (const MethodInfo& m : all) {
		std::unique_ptr<Sim> sim = m.make(Setup());
		const Run r = Simulate(*sim, frames);
		const double stretch = Stretch(sim->cloth), ke = Kinetic(sim->p());
		std::printf("| %s | %.2f | %.2f %% | %.3f |\n", m.name, r.ms, stretch * 100, ke);
		if (csv.f) std::fprintf(csv.f, "%s,%.4f,%.6f,%.5f\n", m.name, r.ms, stretch, ke);
		std::fflush(stdout);
	}
}

static void SameSprings(const std::vector<MethodInfo>& all, const char* dir, bool quick) {
	const int frames = 60;		// 1 s
	Setup s;
	s.ellipsoid = false;
	s.fair = true;
	// the reference: RK4 at 400 substeps
	Setup ref_setup = s;
	ref_setup.substeps = 400;
	std::unique_ptr<Sim> ref = Find(all, "Runge-Kutta (RK4)").make(ref_setup);
	Simulate(*ref, frames);
	{
		Setup check = s;
		check.substeps = 200;
		std::unique_ptr<Sim> half = Find(all, "Runge-Kutta (RK4)").make(check);
		Simulate(*half, frames);
		std::printf("\n## B. Same springs, same equation: the hanging cloth after 1 s against RK4 at 400 substeps\n\n");
		std::printf("(RK4 at 200 substeps is %.1e m from it.) Undamped springs ks 500/500/600 N/m, no air drag, no strain limiting.\n\n",
		            Rms(half->p(), ref->p()));
	}
	std::printf("| Method | substeps x iterations | ms per frame | RMS error (m) |\n|---|---|---|---|\n");
	Csv csv(dir, "b_same_springs.csv", "method,substeps,iterations,ms,error");
	struct Sweep { const char* name; std::vector<int> substeps; int iterations; Real cg = 0; const char* label = nullptr; };
	std::vector<Sweep> sweeps = {
		{ "explicit Euler", { 400, 1600, 6400 }, 0 },
		{ "midpoint (RK2)", { 25, 50, 100, 200 }, 0 },
		{ "Runge-Kutta (RK4)", { 10, 20, 40, 80 }, 0 },
		{ "semi-implicit Euler", { 10, 20, 40, 80, 160 }, 0 },
		{ "Verlet", { 10, 20, 40, 80, 160 }, 0 },
		{ "implicit Euler", { 1, 2, 4, 8, 16, 32 }, 0 },
		// the apps' CG tolerance (0.001) leaves an error that more substeps do not remove
		{ "implicit Euler", { 1, 2, 4, 8, 16, 32 }, 0, Real(1e-8), "implicit Euler (CG to 1e-8)" },
		{ "IMEX", { 2, 4, 8, 16, 32 }, 0 },
		{ "XPBD", { 5, 10, 20, 40, 80 }, 2 },
		{ "VBD", { 5, 10, 20, 40, 80 }, 2 },
		{ "PD", { 5, 10, 20, 40, 80 }, 2 },
	};
	if (quick)
		for (Sweep& w : sweeps) w.substeps.resize(std::min<std::size_t>(w.substeps.size(), 2));
	for (const Sweep& w : sweeps)
		for (int n : w.substeps) {
			Setup t = s;
			t.substeps = n;
			t.iterations = w.iterations;
			t.cg_tolerance = w.cg;
			std::unique_ptr<Sim> sim = Find(all, w.name).make(t);
			const char* label = w.label ? w.label : w.name;
			const Run r = Simulate(*sim, frames);
			// over a metre after 1 s is a blow-up that has not reached infinity yet
			const double error = r.finite ? Rms(sim->p(), ref->p()) : -1;
			const bool stable = r.finite && error < 1;
			char it[32];
			if (w.iterations) std::snprintf(it, sizeof(it), "%d x %d", n, w.iterations);
			else std::snprintf(it, sizeof(it), "%d", n);
			if (stable) std::printf("| %s | %s | %.2f | %.2e |\n", label, it, r.ms, error);
			else std::printf("| %s | %s | %.2f | blew up |\n", label, it, r.ms);
			if (csv.f) std::fprintf(csv.f, "%s,%d,%d,%.4f,%.6e\n", label, n, w.iterations, r.ms, stable ? error : -1.0);
			std::fflush(stdout);
		}
}

static void StretchAgainstTime(const std::vector<MethodInfo>& all, const char* dir, bool quick) {
	const int frames = 180;		// 3 s
	std::printf("\n## C. Stretch against time: the hanging cloth, the largest warp/weft stretch over the third second\n\n");
	std::printf("| Method | setting | ms per frame | largest stretch |\n|---|---|---|---|\n");
	Csv csv(dir, "c_stretch.csv", "method,setting,ms,stretch");
	struct Point { const char* name; Setup s; std::string label; };
	std::vector<Point> points;
	Setup base;
	base.ellipsoid = false;
	for (int it : { 5, 10, 20, 50, 100 }) {
		Setup s = base;
		s.iterations = it;
		points.push_back({ "PBD", s, std::to_string(it) + " iterations" });
		points.push_back({ "SBD", s, std::to_string(it) + " iterations" });
	}
	for (int sub : { 10, 20, 40 }) {
		Setup s = base;
		s.substeps = sub;
		points.push_back({ "AVBD", s, std::to_string(sub) + " x 2" });
	}
	for (Real tol : { Real(0.1), Real(0.01), Real(0.001), Real(0.0001) }) {
		Setup s = base;
		s.tolerance = tol;
		char label[32];
		std::snprintf(label, sizeof(label), "tolerance %g %%", double(tol) * 100);
		points.push_back({ "ESIC", s, label });
	}
	for (int sub : { 10, 40 }) {		// XPBD's springs, for scale: they stretch as much as they are soft
		Setup s = base;
		s.substeps = sub;
		points.push_back({ "XPBD", s, std::to_string(sub) + " x 2" });
	}
	if (quick) points.resize(4);
	for (const Point& pt : points) {
		std::unique_ptr<Sim> sim = Find(all, pt.name).make(pt.s);
		double most = 0;
		const Run r = Simulate(*sim, frames, [&](int k) { if (k >= frames - 60) most = std::max(most, Stretch(sim->cloth)); });
		std::printf("| %s | %s | %.2f | %.3f %% |\n", pt.name, pt.label.c_str(), r.ms, most * 100);
		if (csv.f) std::fprintf(csv.f, "%s,%s,%.4f,%.6f\n", pt.name, pt.label.c_str(), r.ms, most);
		std::fflush(stdout);
	}
}

static void Resolution(const std::vector<MethodInfo>& all, const char* dir, bool quick) {
	const int frames = 120;		// 2 s
	const std::vector<int> sizes = quick ? std::vector<int>{ 10, 20 } : std::vector<int>{ 10, 20, 40 };
	std::printf("\n## D. Resolution: the hanging cloth, ms per frame with the apps' defaults\n\n| Method |");
	for (int q : sizes) std::printf(" %d x %d |", q, q);
	std::printf("\n|---|");
	for (std::size_t i = 0; i < sizes.size(); i++) std::printf("---|");
	std::printf("\n");
	Csv csv(dir, "d_resolution.csv", "method,quads,ms");
	for (const MethodInfo& m : all) {
		std::printf("| %s |", m.name);
		for (int q : sizes) {
			Setup s;
			s.quads = q;
			s.ellipsoid = false;
			std::unique_ptr<Sim> sim = m.make(s);
			const Run r = Simulate(*sim, frames);
			if (r.finite) std::printf(" %.2f |", r.ms);
			else std::printf(" blew up |");
			if (csv.f) std::fprintf(csv.f, "%s,%d,%.4f\n", m.name, q, r.finite ? r.ms : -1.0);
			std::fflush(stdout);
		}
		std::printf("\n");
	}
}

int main(int argc, char** argv) {
	const char* dir = nullptr;
	bool quick = false;
	for (int i = 1; i < argc; i++) {
		if (!std::strcmp(argv[i], "--csv") && i + 1 < argc) dir = argv[++i];
		else if (!std::strcmp(argv[i], "--quick")) quick = true;
		else {
			std::printf("usage: %s [--csv directory] [--quick]\n", argv[0]);
			return 1;
		}
	}
	const std::vector<MethodInfo> all = Methods();
	std::printf("# OpenCloth solver comparison (bench_solvers%s)\n", quick ? ", quick" : "");
	Defaults(all, dir, quick ? 120 : 600);
	SameSprings(all, dir, quick);
	StretchAgainstTime(all, dir, quick);
	Resolution(all, dir, quick);
	return 0;
}
