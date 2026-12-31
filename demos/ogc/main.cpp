// Last modified: 31 December 2026
// demos/ogc: Offset Geometric Contact (Chen, Hsu, Liu, Macklin, Yang and
// Yuksel, "Offset Geometric Contact", ACM TOG 44(4), article 160, SIGGRAPH
// 2025, doi:10.1145/3731205; #96) on the core. Contact scene 5: three
// cloths, each turned 15 degrees from the one below, fall onto a sphere that
// then spins; the layers are kept apart by OGC's contacts inside each
// solver, and nothing else:
//
//   1. the pairs that may touch within the substep: SelfCollision::Gather
//      with 'ogc' (a vertex only with the piece of a triangle whose offset
//      block holds it, two edges only by their insides), from where the
//      particles are to where they are headed;
//   2. OgcContactEnergy::Build: those pairs as OGC's contacts, evaluated
//      wherever the solver puts the particles;
//   3. SelfCollision::Bounds: each particle's displacement bound (gamma 0.45
//      of its distance to the nearest piece it does not share, less a small
//      standoff): a particle that moves no further cannot pass through
//      the cloth, so no CCD is needed;
//   4. the solver, with the contacts in the form it takes them:
//        key 1  XPBD: hard constraints after each iteration (Correct, Project)
//        key 2  VBD: OGC's energy in each particle's Newton step (Add)
//        key 3  PD: projective terms in the local and global steps
//        key 4  implicit Euler: OGC's energy in the implicit step
//      each particle kept within its bound from where the substep began.
//
// The sphere and the ground are contacts as in the other demos, with
// Coulomb friction. M switches to the proximity contact model with the
// collision pass after the solver (opencloth/collision_pass.h, with CCD), to
// compare. C draws OGC's contacts, a line from the vertex (or one edge) to
// the closest point of the other piece, coloured by what it meets: a
// triangle's inside (blue), its edge (green), its corner (orange), or an
// edge meeting an edge (magenta). B colours the cloth by the displacement
// bounds, dark for 0 to bright for the largest. The title shows the contacts
// by kind, the crossings (pieces through each other: 0) and the step's time.
//
// Command line: --solver N (1 to 4), --proximity, --frames N (quits after
// N frames of 1/60 s, printing the crossings and the contacts), --screenshot
// file.ppm (the last frame).
//
// It starts with the paper's figure 10 (#97; opencloth/paper_scenes.h):
// layers of cloth dropped onto a cylinder, sliding off to the floor, VBD
// with OGC's contacts (10 layers; N 20 or 50); P this demo's scenes.
#include "../common/paper_scene_view.h"
#include "../common/viewer.h"

#include "opencloth/ccd.h"
#include "opencloth/collision_pass.h"
#include "opencloth/contact_scenes.h"
#include "opencloth/mass_spring.h"
#include "opencloth/ogc.h"
#include "opencloth/pd.h"
#include "opencloth/stepping.h"
#include "opencloth/vbd.h"
#include "opencloth/xpbd.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

using namespace opencloth;

namespace {

const char* const kSolverNames[] = { "", "XPBD (hard constraints)", "VBD (OGC's energy)", "PD (projective terms)",
	                                 "implicit Euler (OGC's energy)" };

// the distance kept between the layers (m), the apps' self-collision thickness
const Real kThickness = Real(0.01);

Points At(const Vec3Array& q) { return Points{ q.x.data(), q.y.data(), q.z.data() }; }
Points At(const ParticleData& p) { return Points{ p.x.data(), p.y.data(), p.z.data() }; }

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
	if (!viewer.Open("OpenCloth demo: Offset Geometric Contact (Chen et al. 2025)", argc, argv))
		return 1;

	ContactScene scene;
	Cloth* cloth = nullptr;
	XpbdSolver xpbd;
	VbdSolver vbd;
	PdSolver pd;
	ImplicitEuler implicit;
	std::vector<Spring> springs;
	ForceParams forces;
	Vec3Array f, ahead, before;
	SelfCollision self;					// the pairs and the bounds
	OgcContactEnergy energy;			// OGC's contacts among the pairs
	CollisionPass pass;					// the proximity model's pass, after the solver
	std::vector<Real> bounds;
	std::vector<Contact> found;
	int substeps = 10;
	Real time = 0;

	// each solver with the springs the OpenCloth app gives it in a contact
	// scene (softer shear and bending, opencloth/contact_scenes.h)
	auto restart = [&]() {
		scene = MakeContactScene(int(ContactSceneKind::Layers));
		cloth = &scene.cloth;
		SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = solver == 4 ? -2.0f : -0.25f;
		scene.Soften(k);
		springs = MakeSprings(*cloth, k);
		xpbd.Init(springs);
		xpbd.iterations = 2;
		vbd.Clear();
		vbd.AddSprings(springs);
		vbd.Build(cloth->particles.size());
		vbd.iterations = 2;
		pd.Clear();
		pd.AddSprings(springs);
		pd.iterations = 2;
		implicit.max_iterations = 25;
		f.resize(cloth->particles.size());
		substeps = solver == 4 ? 16 : 10;
		self = SelfCollision();
		self.Init(*cloth);
		pass = CollisionPass();
		pass.Init(*cloth, cloth->particles.distance(0, 1));
		time = 0;
	};
	restart();
	viewer.SetView(scene.look_at, float(scene.view_distance), float(scene.view_yaw), float(scene.view_pitch));

	// the obstacles' contacts on q (from 'start'), with Coulomb friction on the slide
	auto obstacles = [&](const Points& start, Vec3Array& q, Real h, Real at) {
		ParticleData& p = cloth->particles;
		scene.HoldAt(at, q.x.data(), q.y.data(), q.z.data());
		found.clear();
		scene.FindContacts(At(q), &start, p.size(), at, found);
		for (const Contact& c : found) {
			ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
			ApplyContactPositionFriction(c, start, h, q.x.data(), q.y.data(), q.z.data());
		}
	};
	// steps 1 to 3: the pairs on the paths from start to ahead, OGC's contacts
	// among them, the bounds at the start
	const Real gamma = Real(0.45), max_speed = 10;
	auto contacts = [&](const Points& start, const Points& towards, Real h) {
		self.thickness = kThickness;
		self.ogc = true;
		self.ogc_edge_slack = Real(kOgcEdgeSlack) * self.thickness;
		self.Gather(start, towards, self.thickness);
		self.ogc_edge_slack = 0;
		energy.radius = self.thickness;
		energy.stiffness = Real(1e4);
		energy.friction = Real(0.3);
		energy.friction_epsilon = Real(0.01) * h;
		energy.Build(self.mesh(), self.ogc_topology(), self.gathered());
		self.Bounds(start, self.thickness + max_speed * h / gamma, gamma, bounds);
	};
	// q kept within each particle's bound from start
	auto keep_within = [&](const Points& start, Vec3Array& q) {
		for (std::size_t i = 0; i < q.size() && i < bounds.size(); i++) {
			const Vec3 s = start(int(i)), e = Vec3(q.x[i], q.y[i], q.z[i]) - s;
			const Real l = Length(e);
			if (l > bounds[i] && l > 0) q.set(i, s.x + e.x * bounds[i] / l, s.y + e.y * bounds[i] / l, s.z + e.z * bounds[i] / l);
		}
	};
	// the proximity model: the collision pass after the solver (self-collision and CCD)
	auto proximity_pass = [&](const Points& start, Vec3Array& q, Real h, Real at) {
		ParticleData& p = cloth->particles;
		scene.HoldAt(at, q.x.data(), q.y.data(), q.z.data());
		pass.Apply(start, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data(), h,
		           [&](const Points& x, const Points* from, std::vector<Contact>& out) { scene.FindContacts(x, from, p.size(), at, out); });
	};

	bool show_contacts = true, show_bounds = false;
	std::vector<Contact> shown;
	std::vector<int> kinds;
	std::vector<float> colors;
	FixedTimeStep stepper(Real(1) / 60, 5);
	double step_ms = 0;
	std::size_t crossings = 0, most = 0;
	char title[320];
	std::array<int, 4> last{};
	// the paper's figure first (P: then this demo's scenes)
	PaperSceneRunner papers(viewer, { kOgcLayers });
	while (viewer.NextFrame()) {
		if (papers.Frame(viewer, "OGC")) continue;		// the figure had the frame
		if (papers.Left()) { restart(); viewer.SetView(scene.look_at, float(scene.view_distance), float(scene.view_yaw), float(scene.view_pitch)); }
		for (int key = 1; key <= 4; key++)
			if (viewer.KeyPressed(GLFW_KEY_0 + key) && key != solver) { solver = key; restart(); }
		if (viewer.KeyPressed(GLFW_KEY_M)) { ogc = !ogc; restart(); most = 0; }
		if (viewer.KeyPressed(GLFW_KEY_C)) show_contacts = !show_contacts;
		if (viewer.KeyPressed(GLFW_KEY_B)) show_bounds = !show_bounds;
		if (viewer.KeyPressed(GLFW_KEY_R)) { restart(); most = 0; }

		ParticleData& p = cloth->particles;
		stepper.AddTime(viewer.FrameSeconds());		// 1/60 s with --frames
		while (stepper.TakeStep()) {
			const auto t0 = std::chrono::steady_clock::now();
			const Real h = stepper.step / substeps;
			for (int s = 0; s < substeps; s++, time += h) {
				const Real at = time + h;
				const Points start = At(p);
				if (solver == 4) {		// implicit Euler: on the velocities
					before.x = p.x; before.y = p.y; before.z = p.z;
					const Points from = At(before);
					const Real fall = Real(0.5) * Real(9.81) * h * h;
					ahead.resize(p.size());
					for (std::size_t i = 0; i < p.size(); i++)
						ahead.set(i, p.x[i] + h * p.vx[i], p.y[i] + h * p.vy[i] - fall, p.z[i] + h * p.vz[i]);
					if (ogc) contacts(from, At(ahead), h);
					implicit.self_contacts = ogc ? &energy : nullptr;
					ComputeForces(p, springs, forces, MouseDrag(), f);
					implicit.Step(p, springs, f, MouseDrag(), h);
					// the end positions as q: the bounds (or the pass), the obstacles;
					// a particle moved keeps the velocity of the move it is left
					Vec3Array q;
					q.x = p.x; q.y = p.y; q.z = p.z;
					if (ogc) keep_within(from, q);
					obstacles(from, q, h, at);
					if (!ogc) proximity_pass(from, q, h, at);
					for (std::size_t i = 0; i < p.size(); i++) {
						if (!(p.inv_mass[i] > 0)) { p.x[i] = q.x[i]; p.y[i] = q.y[i]; p.z[i] = q.z[i]; continue; }
						if (q.x[i] != p.x[i] || q.y[i] != p.y[i] || q.z[i] != p.z[i]) {
							p.vx[i] = (q.x[i] - from.x[i]) / h; p.vy[i] = (q.y[i] - from.y[i]) / h; p.vz[i] = (q.z[i] - from.z[i]) / h;
						}
						p.x[i] = q.x[i]; p.y[i] = q.y[i]; p.z[i] = q.z[i];
					}
					continue;
				}
				// the position-based solvers: predict, the contacts on the paths to
				// the prediction, solve with them, the bounds, the obstacles, finish
				Vec3Array* q = nullptr;
				if (solver == 1) {
					xpbd.Predict(p, h);
					q = &xpbd.predicted;
					if (ogc) {
						contacts(start, At(*q), h);
						xpbd.after_iteration = [&, start] {		// hard constraints, then the bounds
							std::vector<Vec3> dx;
							energy.Project(At(xpbd.predicted), start, p.inv_mass.data(), dx);
							for (std::size_t i = 0; i < dx.size(); i++) {
								xpbd.predicted.x[i] += dx[i].x; xpbd.predicted.y[i] += dx[i].y; xpbd.predicted.z[i] += dx[i].z;
							}
							keep_within(start, xpbd.predicted);
						};
					} else {
						xpbd.after_iteration = nullptr;
					}
					xpbd.Project(p, MouseDrag(), Ground(-Real(1e30)), h);
				} else if (solver == 2) {
					vbd.Predict(p, h);
					q = &vbd.positions;
					if (ogc) contacts(start, At(vbd.Inertia()), h);
					vbd.self_contacts = ogc ? &energy : nullptr;
					vbd.Solve(p, MouseDrag(), h);
					if (ogc) keep_within(start, *q);
				} else {
					pd.Predict(p, h);
					q = &pd.positions;
					if (ogc) contacts(start, At(pd.Inertia()), h);
					pd.self_contacts = ogc ? &energy : nullptr;
					pd.after_iteration = ogc ? std::function<void()>([&, start] { keep_within(start, pd.positions); }) : nullptr;
					pd.Solve(p, h);
				}
				obstacles(start, *q, h, at);
				if (!ogc) proximity_pass(start, *q, h, at);
				if (solver == 1) xpbd.Finish(p, h);
				else if (solver == 2) vbd.Finish(p, h);
				else pd.Finish(p, h);
			}
			step_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
		}

		// what OGC has now, from where the particles are (start = now)
		const Points now = At(p);
		int by_kind[4] = { 0, 0, 0, 0 };
		if (ogc) {
			self.thickness = kThickness;
			self.ogc = true;
			self.Gather(now, now, self.thickness);
			energy.Build(self.mesh(), self.ogc_topology(), self.gathered());
			energy.Contacts(now, now, shown, kinds);
			for (int k : kinds) by_kind[k]++;
			if (show_bounds) self.Bounds(now, self.thickness + max_speed * stepper.step / substeps / gamma, gamma, bounds);
		}
		crossings = CountIntersections(self.mesh(), now);
		most = std::max(most, crossings);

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

		// the cloth: the layers in their colours, or (B) the bounds
		colors.assign(3 * p.size(), 0.0f);
		const std::size_t per_layer = p.size() / std::size_t(std::max(1, scene.layers));
		Real largest = 0;
		for (Real b : bounds) largest = std::max(largest, b);
		for (std::size_t i = 0; i < p.size(); i++) {
			if (show_bounds && ogc && i < bounds.size() && largest > 0) {
				const float t = float(bounds[i] / largest);
				colors[3 * i] = 0.15f + 0.85f * t; colors[3 * i + 1] = 0.1f + 0.7f * t * t; colors[3 * i + 2] = 0.25f * (1 - t);
			} else {
				const std::size_t layer = i / std::max<std::size_t>(1, per_layer);
				const float base[3][3] = { { 0.85f, 0.75f, 0.55f }, { 0.55f, 0.7f, 0.85f }, { 0.75f, 0.85f, 0.6f } };
				for (int c = 0; c < 3; c++) colors[3 * i + std::size_t(c)] = base[layer % 3][c];
			}
		}
		viewer.DrawSurface(*cloth, colors);

		// (C) OGC's contacts: from the vertex (or the first edge's closest point)
		// to the other piece's, by kind, drawn through the cloth (they lie
		// between the layers)
		if (ogc && show_contacts) {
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
			              "OpenCloth demo: OGC, %s (1-4), %d substeps: contacts %d inside, %d edge, %d corner, %d edge-edge (C); "
			              "%zu crossings (%zu at most); %.1f ms a step (M: proximity, B: bounds)",
			              kSolverNames[solver], substeps, by_kind[0], by_kind[1], by_kind[2], by_kind[3], crossings, most, step_ms);
		else
			std::snprintf(title, sizeof(title),
			              "OpenCloth demo: proximity and the collision pass (CCD), %s (1-4): %zu crossings (%zu at most); %.1f ms a step (M: OGC)",
			              kSolverNames[solver], crossings, most, step_ms);
		viewer.SetTitle(title);
		last = { by_kind[0], by_kind[1], by_kind[2], by_kind[3] };
	}
	if (frames)		// the viewer stops after them (and saves --screenshot)
		std::printf("%d frames, %s, %s: %zu crossings now, %zu at most; contacts %d inside, %d edge, %d corner, %d edge-edge\n", frames,
		            ogc ? "OGC" : "proximity", kSolverNames[solver], crossings, most, last[0], last[1], last[2], last[3]);
	return 0;
}
