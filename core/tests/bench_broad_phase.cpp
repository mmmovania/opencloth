// Last modified: 16 December 2026
// bench_broad_phase: the BVH (built once and refitted, or built every step)
// against the spatial hash (#26), on three cloths at three resolutions. Not a
// test (ctest does not run it); run it in a Release build:
//     build/bin/bench_broad_phase           (or bin/Release/ with Visual Studio)
// It prints a Markdown table: the mean time per step of finding the candidate
// pairs from the particles' boxes, and how many pairs there are.
//   draping:   a 4 m cloth falling onto the demos' ellipsoid, 60 steps of PBD
//              (the boxes cover each step's motion)
//   folded:    pushed together into folds 0.3 m deep, the folds moving
//   rolled:    rolled up one and a half turns, the layers 5 cm apart, wrinkled
#include "opencloth/broad_phase.h"
#include "opencloth/cloth.h"
#include "opencloth/colliders.h"
#include "opencloth/contact.h"
#include "opencloth/pbd.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <vector>

using namespace opencloth;

namespace {

typedef std::vector<std::vector<Real>> Frame;		// x, y, z

Cloth Grid(int quads) {
	GridDesc g;
	g.nx = g.ny = quads;
	Cloth c = MakeGrid(g);
	c.Pin(0);
	c.Pin(std::uint32_t(quads));
	return c;
}

// the frames of a scene, start and end of each step
std::vector<Frame> Frames(int scene, int quads, int steps) {
	Cloth c = Grid(quads);
	ParticleData& p = c.particles;
	std::vector<Frame> frames;
	if (scene == 0) {		// draping, PBD with the ellipsoid
		PbdSolver solver;
		solver.Init(c, 1, Real(0.5));
		Ellipsoid e;
		const Real co = std::cos(Real(3.14159265) / 4), sn = std::sin(Real(3.14159265) / 4);
		const Real t[16] = { 1, 0, 0, 0, 0, co, sn, 0, 0, -sn * Real(0.5), co * Real(0.5), 0, 0, 2, 0, 1 };
		const Real iv[16] = { 1, 0, 0, 0, 0, co, -2 * sn, 0, 0, sn, 2 * co, 0, 0, -2 * co, 4 * sn, 1 };
		for (int k = 0; k < 16; k++) { e.transform.m[k] = t[k]; e.inverse.m[k] = iv[k]; }
		e.radius = Real(1.05);
		std::vector<Contact> contacts;
		for (int s = 0; s <= steps; s++) {
			frames.push_back({ p.x, p.y, p.z });
			solver.Predict(p, Real(1) / 60);
			solver.Project(p, PbdMouse(), Ground());
			Vec3Array& q = solver.predicted;
			contacts.clear();
			FindObstacleContacts(Ground(), &e, 0, false, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(), contacts);
			for (const Contact& con : contacts) ApplyContactPosition(con, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
			solver.Finish(p, Real(1) / 60);
		}
		return frames;
	}
	const std::vector<Real> x0 = p.x, z0 = p.z;
	for (int s = 0; s <= steps; s++) {
		const Real phase = Real(0.02) * s;
		for (std::size_t i = 0; i < p.size(); i++) {
			const Real u = (x0[i] + 2) / 4, v = z0[i] / 4;
			if (scene == 1) {
				p.x[i] = -2 + Real(4.0 / 3) * u;
				p.y[i] = 5 + Real(0.3) * std::sin(Real(40) * u + phase);
				p.z[i] = z0[i];
			} else {
				// rolled up one and a half turns, the layers 5 cm apart, and wrinkled
				const Real a = Real(9.4248) * u + phase;
				const Real r = Real(0.6) + Real(0.08) * u + Real(0.02) * std::sin(Real(40) * u + Real(30) * v + phase);
				p.x[i] = r * std::cos(a);
				p.y[i] = 1 + r * std::sin(a);
				p.z[i] = Real(0.6) * z0[i] + Real(0.03) * std::sin(Real(25) * u);
			}
		}
		frames.push_back({ p.x, p.y, p.z });
	}
	return frames;
}

double Ms(const std::function<void()>& f) {
	const auto t0 = std::chrono::steady_clock::now();
	f();
	return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

}	// namespace

int main() {
	const char* scenes[3] = { "draping", "folded", "rolled" };
	const int steps = 60;
	std::printf("| cloth | quads | particles | BVH, refitted | BVH, rebuilt | spatial hash | vertex-triangle pairs | edge-edge pairs |\n");
	std::printf("|---|---|---|---|---|---|---|---|\n");
	for (int scene = 0; scene < 3; scene++)
		for (int quads : { 20, 40, 80 }) {
			const std::vector<Frame> frames = Frames(scene, quads, steps);
			const Cloth c = Grid(quads);
			const CollisionMesh mesh = MakeCollisionMesh(c);
			const Real spacing = Real(4.0) / quads, margin = Real(0.01) + Real(0.25) * spacing;
			std::vector<std::vector<Box>> boxes(static_cast<std::size_t>(steps));
			for (int s = 0; s < steps; s++) {
				const Frame& a = frames[std::size_t(s)];
				const Frame& b = frames[std::size_t(s) + 1];
				const Points x0{ a[0].data(), a[1].data(), a[2].data() }, x1{ b[0].data(), b[1].data(), b[2].data() };
				ParticleBoxes(x0, &x1, c.num_particles(), margin, boxes[std::size_t(s)]);
			}
			Candidates out;
			std::size_t vt = 0, ee = 0;
			BvhBroadPhase refit, rebuild;
			HashBroadPhase hash(2 * spacing);
			// once before timing, so that no method pays for the output's first growth
			hash.Find(mesh, boxes[0], out);
			BvhBroadPhase warm;
			warm.Find(mesh, boxes[0], out);
			const double t_refit = Ms([&] { for (const auto& b : boxes) refit.Find(mesh, b, out); });
			const double t_rebuild = Ms([&] { for (const auto& b : boxes) { rebuild.Rebuild(); rebuild.Find(mesh, b, out); } });
			const double t_hash = Ms([&] {
				for (const auto& b : boxes) {
					hash.Find(mesh, b, out);
					vt += out.vt.size() / 2;
					ee += out.ee.size() / 2;
				}
			});
			std::printf("| %s | %d | %zu | %.3f ms | %.3f ms | %.3f ms | %zu | %zu |\n", scenes[scene], quads, c.num_particles(),
			            t_refit / steps, t_rebuild / steps, t_hash / steps, vt / std::size_t(steps), ee / std::size_t(steps));
		}
	return 0;
}
