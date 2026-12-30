// Last modified: 30 December 2026
// demos/ogc_glsl: Offset Geometric Contact (Chen, Hsu, Liu, Macklin, Yang
// and Yuksel, "Offset Geometric Contact", ACM TOG 44(4), article 160,
// SIGGRAPH 2025, doi:10.1145/3731205; #96) in GLSL fragment shaders, inside
// four GPU solvers. Contact scene 5 as in demos/ogc (its CPU twin): three
// cloths fall onto a sphere that then spins, kept apart only by OGC's
// contacts in the solver and its displacement bounds.
//
// Each substep (../common/gpu_self_collision.h):
//   1. the search (collision/self_contacts.glsl with OGC): the pairs within
//      reach of where the particles are headed, OGC's sets (a vertex only
//      with the piece of a triangle whose offset block holds it, two edges
//      only by their insides), into each particle's contact lists;
//   2. the solver's passes read the lists and evaluate OGC's contacts where
//      the particles are (collision/ogc_contacts.glsl), in the form the
//      solver takes them:
//        key 1  GPU XPBD: hard constraints in each iteration's last pass
//               (collision/ogc_constraint.glsl)
//        key 2  GPU VBD: OGC's energy in each particle's Newton step (vbd/solve.frag)
//        key 3  GPU PD: projective terms (collision/ogc_projection.glsl)
//        key 4  GPU implicit Euler: OGC's energy in b and in A's product
//               (collision/ogc_implicit.glsl)
//   3. each particle kept within its displacement bound from where the
//      substep began, and the next substep's bounds (collision/self_bound.frag).
//
// M switches to the proximity contact model with the self-collision after
// the solver (the pushes on the positions, or the sweeps on the velocities
// for implicit Euler), to compare. C draws OGC's contacts at the positions
// read back (found by the CPU's code, OgcContactEnergy::Contacts: the same
// sets as the GPU's lists, as gpu_checks checks), coloured as in demos/ogc:
// a triangle's inside blue, its edge green, its corner orange, edge-edge
// magenta. B colours the cloth by the displacement bounds read back from the
// GPU. The title shows the contacts by kind, the crossings (0) and the GPU's
// time a step. The same in WebGL: web/WebGLOpenClothOGC.html.
//
// Command line: --solver N (1 to 4), --proximity, --frames N (quits after
// N frames, printing the crossings), --screenshot file.ppm.
#include "../common/viewer.h"
#include "../common/gpu_implicit.h"
#include "../common/gpu_pd.h"
#include "../common/gpu_self_collision.h"
#include "../common/gpu_vbd.h"
#include "../common/gpu_xpbd.h"
#include "../common/gpu_precompile.h"

#include "opencloth/ccd.h"
#include "opencloth/contact_scenes.h"
#include "opencloth/grid_implicit_euler.h"
#include "opencloth/grid_pd.h"
#include "opencloth/grid_vbd.h"
#include "opencloth/grid_xpbd.h"
#include "opencloth/ogc.h"
#include "opencloth/stepping.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

using namespace opencloth;

namespace {

const char* const kSolverNames[] = { "", "GPU XPBD (hard constraints)", "GPU VBD (OGC's energy)", "GPU PD (projective terms)",
	                                 "GPU implicit Euler (OGC's energy)" };
const float kThickness = 0.01f;		// kept between the layers (m), the apps' self-collision thickness

}	// namespace

int main(int argc, char** argv) {
	int solver = 1, frames = 0;
	bool ogc = true;
	for (int i = 1; i < argc; i++) {
		if (!std::strcmp(argv[i], "--solver") && i + 1 < argc) solver = std::max(1, std::min(4, std::atoi(argv[i + 1])));
		if (!std::strcmp(argv[i], "--proximity")) ogc = false;
		if (!std::strcmp(argv[i], "--frames") && i + 1 < argc) frames = std::atoi(argv[i + 1]);
	}

	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: Offset Geometric Contact in GLSL (Chen et al. 2025)", argc, argv))
		return 1;
	viewer.ShowNotice();		// compiling shaders, until WarmUpNewPrograms() below

	// contact scene 5, each solver with the springs the OpenCloth app gives it
	// there (softer shear and bending) and its substeps
	const ContactScene scene = MakeContactScene(int(ContactSceneKind::Layers));
	Cloth cloth = scene.cloth;
	ParticleData& p = cloth.particles;
	const Real spacing = p.distance(0, 1);
	const int layers = std::max(1, scene.layers);
	GridXpbd xpbd_params;
	xpbd_params.Init(p, scene.columns - 1, spacing);
	scene.Soften(xpbd_params.stiffness);
	GridVbd vbd_params;
	vbd_params.Init(p, scene.columns, scene.rows, layers, spacing);
	scene.Soften(vbd_params.stiffness);
	GridPd pd_params;
	pd_params.Init(p, scene.columns, scene.rows, layers, spacing);
	scene.Soften(pd_params.stiffness);
	GridImplicitEuler implicit_params;
	implicit_params.Init(p, scene.columns - 1, spacing);
	scene.Soften(implicit_params.stiffness);
	implicit_params.iterations = 25;
	implicit_params.friction = scene.friction;

	gpu_cloth::GpuCloth gpu;
	gpu_cloth::GpuSelfCollision self;
	gpu_cloth::GpuXpbd xpbd;
	gpu_cloth::GpuVbd vbd;
	gpu_cloth::GpuPd pd;
	gpu_cloth::GpuImplicit implicit;
	auto create = [&]() {		// the cloth back where it starts, and each solver's textures
		if (gpu.width) { self.Release(); xpbd.Release(); vbd.Release(); pd.Release(); implicit.Release(); gpu.Release(); }
		cloth = scene.cloth;
		gpu.Create(cloth, scene.columns, scene.rows, scene.held, scene.held_start);
		self.Create(gpu, gpu.width, gpu.rows, float(spacing));
		xpbd.Create(gpu);
		vbd.Create(gpu, vbd_params);
		pd.Create(gpu, pd_params);
		implicit.Create(gpu);
	};
	create();
	viewer.SetView(scene.look_at, float(scene.view_distance), float(scene.view_yaw), float(scene.view_pitch));
	gpu_cloth::WarmUpNewPrograms();
	viewer.EndNotice();

	// the self-collision's settings: the apps' defaults, OGC's model or the proximity tests
	auto settings = [&]() {
		self.thickness = kThickness;
		self.friction = 0.3f;
		self.broad_phase = 1;		// the linear BVH
		self.bounds = true;
		self.ogc = ogc;
		self.energy_k = 1e4f;
	};
	// OGC's contacts in a position-based solver (XPBD's constraints, VBD's
	// energy, PD's projective terms): the search ahead of the prediction, the
	// lists bound for the solver's passes, the bounds after the iterations
	gpu_cloth::SelfInSolver in_solver;
	auto position_in_solver = [&](float h, bool energy) {
		self.BeginFrame(gpu, h);
		in_solver.begin = [&, h](GLuint y) { self.EnergyBegin(gpu, y, h); };
		if (energy)
			in_solver.bind = [&, h](GLuint program, int unit) { self.EnergyBind(gpu, program, unit, h); };
		else
			in_solver.bind = [&, h](GLuint program, int unit) { self.ConstraintBind(gpu, program, unit, h); };
		in_solver.end = [&, h] { self.EnergyEnd(gpu, h); };
		return &in_solver;
	};
	// in implicit Euler: the search ahead of the velocities, OGC's energy in
	// b and A, the velocities kept within the bounds after the strain limit
	auto implicit_in_solver = [&](float h) {
		self.BeginFrame(gpu, h, self.hash_x.texture);
		in_solver.begin = [&, h](GLuint v) { self.ImplicitBegin(gpu, v, h); };
		in_solver.bind = [&, h](GLuint program, int unit) { self.EnergyBind(gpu, program, unit, h); };
		in_solver.end = [&, h] { self.ImplicitEnd(gpu, implicit.vel, implicit.vel_spare, h); };
		return &in_solver;
	};
	gpu_cloth::SubstepHooks hooks;		// the proximity model's sweeps on the velocities (implicit Euler)

	// what the CPU finds at the positions read back: OGC's contacts (C) and the crossings
	SelfCollision cpu_self;
	cpu_self.Init(cloth);
	OgcContactEnergy cpu_energy;
	cpu_energy.radius = kThickness;
	std::vector<Contact> shown;
	std::vector<int> kinds;
	std::vector<float> colors, bounds;

	GLuint query = 0;
	glGenQueries(1, &query);
	bool query_pending = false, show_contacts = true, show_bounds = false;
	double gpu_ms = 0;
	std::size_t crossings = 0, most = 0;
	std::array<int, 4> last{};
	FixedTimeStep stepper(Real(1) / 60, 5);
	Real time = 0;
	char title[320];
	while (viewer.NextFrame()) {
		for (int key = 1; key <= 4; key++)
			if (viewer.KeyPressed(GLFW_KEY_0 + key) && key != solver) { solver = key; create(); time = 0; most = 0; }
		if (viewer.KeyPressed(GLFW_KEY_M)) { ogc = !ogc; create(); time = 0; most = 0; }
		if (viewer.KeyPressed(GLFW_KEY_R)) { create(); time = 0; most = 0; }
		if (viewer.KeyPressed(GLFW_KEY_C)) show_contacts = !show_contacts;
		if (viewer.KeyPressed(GLFW_KEY_B)) show_bounds = !show_bounds;

		if (query_pending) {		// the GPU's time for the last step, when it is ready
			GLint ready = 0;
			glGetQueryObjectiv(query, GL_QUERY_RESULT_AVAILABLE, &ready);
			if (ready) {
				GLuint64 ns = 0;
				glGetQueryObjectui64v(query, GL_QUERY_RESULT, &ns);
				gpu_ms = double(ns) * 1e-6;
				query_pending = false;
			}
		}
		stepper.AddTime(viewer.FrameSeconds());		// 1/60 s with --frames
		while (stepper.TakeStep()) {
			gpu_obstacles::Obstacles o;
			o.ground = true;
			o.ground_y = float(scene.ground.height);
			o.offset = float(scene.offset);
			o.coulomb = true;
			o.friction = float(scene.friction);
			o.ground_friction = float(scene.ground.friction);
			o.sphere = scene.sphere;
			o.sphere_centre = scene.centre;
			o.sphere_radius = float(scene.radius);
			o.sphere_spin = float(scene.SphereSpin(time + stepper.step / 2));
			o.time = float(time);
			const bool timed = !query_pending;
			if (timed) glBeginQuery(GL_TIME_ELAPSED, query);
			settings();
			const int substeps = solver == 4 ? 16 : 10;
			const float h = float(stepper.step / substeps);
			std::function<void()> pushes;		// the proximity model's, after a position-based solver
			if (!ogc && solver != 4) {
				self.BeginFrame(gpu, h);
				pushes = [&self, &gpu, o, h] { self.Substep(gpu, o, h); };
			}
			if (solver == 1) {
				xpbd.Step(gpu, xpbd_params, substeps, stepper.step, -1, Vec3(), o, pushes, ogc ? position_in_solver(h, false) : nullptr);
			} else if (solver == 2) {
				vbd.Step(gpu, vbd_params, substeps, stepper.step, -1, Vec3(), o, pushes, ogc ? position_in_solver(h, true) : nullptr);
			} else if (solver == 3) {
				pd.Step(gpu, pd_params, p, substeps, stepper.step, -1, Vec3(), o, pushes, ogc ? position_in_solver(h, false) : nullptr);
			} else {
				const gpu_cloth::SubstepHooks* sweeps = nullptr;
				if (!ogc) {
					self.passes = 0;
					self.BeginVelocityFrame(gpu, implicit.vel.texture, float(stepper.step), h);
					hooks.begin = [&, h](int) { self.SubstepBegin(gpu, implicit.vel.texture, h, float(stepper.step)); };
					hooks.end = [&, h](int) { self.SubstepEnd(gpu, &implicit.vel, &implicit.vel_spare, h, false); };
					sweeps = &hooks;
				}
				implicit.Step(gpu, implicit_params, substeps, stepper.step, -1, Vec3(), o, sweeps, ogc ? implicit_in_solver(h) : nullptr);
			}
			if (timed) {
				glEndQuery(GL_TIME_ELAPSED);
				query_pending = true;
			}
			time += stepper.step;
		}

		// back on the CPU: the positions (the crossings, C), the bounds (B)
		gpu.Read(p);
		const Points now{ p.x.data(), p.y.data(), p.z.data() };
		crossings = CountIntersections(cpu_self.mesh(), now);
		most = std::max(most, crossings);
		last = { 0, 0, 0, 0 };
		if (ogc) {
			cpu_self.thickness = kThickness;
			cpu_self.ogc = true;
			cpu_self.Gather(now, now, kThickness);
			cpu_energy.Build(cpu_self.mesh(), cpu_self.ogc_topology(), cpu_self.gathered());
			cpu_energy.Contacts(now, now, shown, kinds);
			for (int k : kinds) last[std::size_t(k)]++;
		}
		if (show_bounds && ogc) {
			bounds.assign(4 * std::size_t(gpu.width) * std::size_t(gpu.height), 0.0f);
			glBindFramebuffer(GL_FRAMEBUFFER, self.bound.framebuffer);
			glReadPixels(0, 0, gpu.width, gpu.height, GL_RGBA, GL_FLOAT, bounds.data());
			glBindFramebuffer(GL_FRAMEBUFFER, 0);
		}
		gpu.Forget();		// the reads bound framebuffers behind the passes' backs

		viewer.DrawScene(Ellipsoid(), false);
		std::vector<float> lines;
		auto line = [&lines](const Vec3& a, const Vec3& b) {
			lines.insert(lines.end(), { float(a.x), float(a.y), float(a.z), float(b.x), float(b.y), float(b.z) });
		};
		for (int axis = 0; axis < 3; axis++)		// the sphere: three rings
			for (int k = 0; k < 48; k++) {
				auto ring = [&](int j) {
					const Real a = Real(2 * 3.14159265358979) * Real(j) / 48, c = scene.radius * std::cos(a), s = scene.radius * std::sin(a);
					return scene.centre + (axis == 0 ? Vec3(c, s, 0) : axis == 1 ? Vec3(c, 0, s) : Vec3(0, c, s));
				};
				line(ring(k), ring(k + 1));
			}
		viewer.DrawLineList(lines, 0.55f, 0.55f, 0.62f);
		if (show_bounds && ogc) {		// dark for 0, bright for the largest bound
			float largest = 0;
			for (std::size_t i = 0; i < p.size(); i++) largest = std::max(largest, bounds[4 * i]);
			colors.resize(3 * p.size());
			for (std::size_t i = 0; i < p.size(); i++) {
				const float t = largest > 0 ? bounds[4 * i] / largest : 0.0f;
				colors[3 * i] = 0.15f + 0.85f * t; colors[3 * i + 1] = 0.1f + 0.7f * t * t; colors[3 * i + 2] = 0.25f * (1 - t);
			}
			viewer.DrawSurface(cloth, colors);
		} else {
			gpu.Draw(viewer.ViewProjection(), true, false, false);
		}
		if (ogc && show_contacts) {		// drawn through the cloth: they lie between the layers
			glDisable(GL_DEPTH_TEST);
			const float tint[4][3] = { { 0.2f, 0.45f, 1.0f }, { 0.1f, 0.85f, 0.3f }, { 1.0f, 0.55f, 0.1f }, { 0.9f, 0.2f, 0.9f } };
			for (int kind = 0; kind < 4; kind++) {
				lines.clear();
				for (std::size_t k = 0; k < shown.size(); k++) {
					if (kinds[k] != kind) continue;
					const Contact& c = shown[k];
					Vec3 a(0, 0, 0), b(0, 0, 0);		// the weights: + on the one piece, - on the other
					for (int m = 0; m < 4; m++) {
						const Vec3 x = now(c.i[m]);
						if (c.w[m] > 0) a += c.w[m] * x; else b -= c.w[m] * x;
					}
					line(a, b);
				}
				viewer.DrawLineList(lines, tint[kind][0], tint[kind][1], tint[kind][2]);
			}
			glEnable(GL_DEPTH_TEST);
		}
		if (ogc)
			std::snprintf(title, sizeof(title),
			              "OpenCloth demo: OGC in GLSL, %s (1-4): contacts %d inside, %d edge, %d corner, %d edge-edge (C); "
			              "%zu crossings (%zu at most); %.2f ms a step on the GPU (M: proximity, B: bounds)",
			              kSolverNames[solver], last[0], last[1], last[2], last[3], crossings, most, gpu_ms);
		else
			std::snprintf(title, sizeof(title), "OpenCloth demo: proximity in GLSL, %s (1-4): %zu crossings (%zu at most); %.2f ms a step on the GPU (M: OGC)",
			              kSolverNames[solver], crossings, most, gpu_ms);
		viewer.SetTitle(title);
	}
	if (frames)		// the viewer stops after them (and saves --screenshot)
		std::printf("%d frames, %s, %s: %zu crossings now, %zu at most; contacts %d inside, %d edge, %d corner, %d edge-edge\n", frames,
		            ogc ? "OGC" : "proximity", kSolverNames[solver], crossings, most, last[0], last[1], last[2], last[3]);
	glDeleteQueries(1, &query);
	return 0;
}
