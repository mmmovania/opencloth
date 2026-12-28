// Last modified: 28 December 2026
// app/contact_bench.h: OpenCloth_App --gpu-bench (#75): the start method
// through a contact scene (--scene N) for the scene's duration, measured as
// bench_solvers --part E measures the CPU methods, so that the GPU methods,
// whose particles live on the GPU, get the same rows in Contact Benchmarks:
// the cloth's crossings (CountIntersections) at the end and the most at any
// frame, the largest stretch of a warp or weft edge at the end, the deepest
// any particle went into the ground or the sphere, and how far the corners
// turned with the spinning sphere (scene 2) or how much of the cloth is below
// the funnel's neck (scene 4). The time per frame is the GPU's own (its timer
// queries) for a GPU method, the wall clock's for a CPU one. Reading the
// particles back every frame stalls the GPU, but its timer counts only the
// steps.
#pragma once

#include "opencloth/broad_phase.h"
#include "opencloth/ccd.h"
#include "opencloth/cloth.h"
#include "opencloth/contact_scenes.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

class ContactBench {
public:
	// scene 'kind' of the apps' quads and fabric; the frames it runs
	int Start(int kind, int quads, opencloth::Real gsm) {
		using namespace opencloth;
		kind_ = kind;
		probe_ = MakeContactScene(kind, quads, gsm);
		const std::uint32_t layer = std::uint32_t((quads + 1) * (quads + 1));
		corners_.clear();
		for (int l = 0; l < probe_.layers; l++)
			for (std::uint32_t c : { GridIndex(quads, 0, 0), GridIndex(quads, quads, 0), GridIndex(quads, 0, quads), GridIndex(quads, quads, quads) })
				corners_.push_back(std::uint32_t(l) * layer + c);
		last_.assign(corners_.size(), 0.0);
		first_ = true;
		turned_ = deepest_ = 0;
		most_ = 0;
		frames_ = int(std::lround(double(probe_.duration) * 60));
		return frames_;
	}

	// after each frame, the cloth as it is
	void Frame(const opencloth::Cloth& cloth) {
		using namespace opencloth;
		const ParticleData& q = cloth.particles;
		if (mesh_.num_particles != q.size()) mesh_ = MakeCollisionMesh(cloth);
		most_ = std::max(most_, CountIntersections(mesh_, Points{ q.x.data(), q.y.data(), q.z.data() }));
		for (std::size_t i = 0; i < q.size(); i++) {
			deepest_ = std::max(deepest_, -double(q.y[i]));
			if (probe_.sphere)
				deepest_ = std::max(deepest_, double(probe_.radius) - double(Length(Vec3(q.x[i], q.y[i], q.z[i]) - probe_.centre)));
		}
		const double pi = 3.14159265358979;
		for (std::size_t c = 0; c < corners_.size(); c++) {		// followed frame by frame, so whole turns count
			const double now = std::atan2(-double(q.z[corners_[c]]), double(q.x[corners_[c]]));
			if (!first_) {
				double d = now - last_[c];
				if (d > pi) d -= 2 * pi;
				if (d < -pi) d += 2 * pi;
				turned_ += d / double(corners_.size()) * 180 / pi;
			}
			last_[c] = now;
		}
		first_ = false;
	}

	// the row, as bench_solvers --part E prints it (no impact zones or
	// fail-safe on the GPU: those columns are empty)
	// 'time': the scene's time reached (s)
	void Print(const char* method, double ms_per_frame, const opencloth::Cloth& cloth, double time) const {
		using namespace opencloth;
		const ParticleData& q = cloth.particles;
		bool finite = true;
		for (std::size_t i = 0; i < q.size(); i++) finite = finite && std::isfinite(q.x[i] + q.y[i] + q.z[i]);
		const double sphere_turn = double(probe_.SphereAngle(Real(frames_) / 60)) * 180 / 3.14159265358979;
		std::printf("Scene %d, %s, %d frames\n", kind_, ContactSceneName(kind_), frames_);
		// every frame one step of 1/60 s: less means steps were skipped
		// (paused or reset), and the numbers below are not the scene's
		if (time + 0.5 / 60 < double(frames_) / 60)
			std::printf("**Not valid: the scene reached %.2f s of %.2f s (paused or reset during the run).**\n", time, double(frames_) / 60);
		if (probe_.spin > 0) std::printf("The sphere turns %.0f degrees.\n", sphere_turn);
		const char* extra = probe_.spin > 0 ? " corners turned |" : kind_ == 4 ? " below the neck |" : "";
		std::printf("| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |%s\n", extra);
		std::printf("|---|---|---|---|---|---|---|---|%s\n", *extra ? "---|" : "");
		if (!finite) {
			std::printf("| %s | %.2f | blew up | | | | | |%s\n", method, ms_per_frame, *extra ? " |" : "");
			return;
		}
		const std::size_t end = CountIntersections(mesh_, Points{ q.x.data(), q.y.data(), q.z.data() });
		double stretch = 0;
		for (std::size_t e = 0; e < cloth.num_edges(); e++)
			if (cloth.edge_kind[e] == EdgeKind::Structural)
				stretch = std::max(stretch, double((q.distance(cloth.edges[2 * e], cloth.edges[2 * e + 1]) - cloth.edge_rest[e]) / cloth.edge_rest[e]));
		std::size_t below = 0;
		for (std::size_t i = 0; i < q.size(); i++) below += q.y[i] < probe_.neck ? 1 : 0;
		std::printf("| %s | %.2f | %zu | %zu | | | %.1f %% | %.1f cm |", method, ms_per_frame, end, most_, stretch * 100, deepest_ * 100);
		if (probe_.spin > 0) std::printf(" %.0f |", turned_);
		if (kind_ == 4) std::printf(" %.0f %% |", 100.0 * double(below) / double(q.size()));
		std::printf("\n");
		// the held particles (the ribbon's ends) where the scene puts them
		double held = 0;
		for (std::size_t k = 0; k < probe_.held.size(); k++) {
			const std::uint32_t i = probe_.held[k];
			held = std::max(held, double(Length(Vec3(q.x[i], q.y[i], q.z[i]) - probe_.HeldPosition(k, Real(time)))));
		}
		if (!probe_.held.empty()) std::printf("At %.3f s the held particles are at most %.2f mm from where the scene puts them.\n", time, held * 1000);
	}

private:
	int kind_ = 0, frames_ = 0;
	opencloth::ContactScene probe_;
	opencloth::CollisionMesh mesh_;
	std::vector<std::uint32_t> corners_;
	std::vector<double> last_;
	bool first_ = true;
	double turned_ = 0, deepest_ = 0;
	std::size_t most_ = 0;
};
