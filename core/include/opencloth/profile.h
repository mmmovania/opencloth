// Last modified: 31 December 2026
// opencloth/profile.h: the solvers' timings, for the apps' Statistics panel.
//
// Each solver marks its stages with OPENCLOTH_PROFILE("PbdSolver::Project")
// and so on: while profiling is off (the default) a mark costs one test of a
// flag; while on, each marked stage's wall time is summed under its name for
// the frame, nested stages under their own names one level down. The app
// calls FrameEnd() once a frame: the frame's stages become LastFrame(), each
// with its time this frame and its mean over the frames it ran in (an
// exponential mean, about the last 60).
//
// The GPU methods time their passes on the GPU instead (the apps' GpuCloth
// and gpuMethod), and give the same rows.
#pragma once

#include <string>
#include <vector>

namespace opencloth {
namespace profile {

struct Stage {
	std::string name;
	int depth = 0;		// 0: not inside another marked stage
	double ms = 0;		// this frame
	double mean_ms = 0;	// its mean over the frames it ran in
};

bool Enabled();
void Enable(bool on);
void Begin(const char* name);
void End();
// a stage's time measured elsewhere (a GPU pass's), added under its name at depth 0
void Add(const char* name, double ms);
// the frame's stages are done: LastFrame() becomes them
void FrameEnd();
const std::vector<Stage>& LastFrame();
void Clear();

struct Scope {
	bool on;
	explicit Scope(const char* name) : on(Enabled()) { if (on) Begin(name); }
	~Scope() { if (on) End(); }
	Scope(const Scope&) = delete;
	Scope& operator=(const Scope&) = delete;
};

}	// namespace profile
}	// namespace opencloth

#define OPENCLOTH_PROFILE_JOIN2(a, b) a##b
#define OPENCLOTH_PROFILE_JOIN(a, b) OPENCLOTH_PROFILE_JOIN2(a, b)
#define OPENCLOTH_PROFILE(name) ::opencloth::profile::Scope OPENCLOTH_PROFILE_JOIN(opencloth_profile_scope_, __LINE__)(name)
