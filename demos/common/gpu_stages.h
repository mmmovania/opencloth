// Last modified: 1 January 2027
// demos/common/gpu_stages.h: where a GPU method's frame spends its time (#91),
// for OpenCloth_App --gpu-bench. A timestamp query (glQueryCounter) at each
// change of stage: the solver, the self-collision's displacement limit, its
// broad phase, the search, the bounds (#95), the pushes apart, the friction
// and the force-based methods' sweeps, CCD (#92). The queries of a frame are read at the
// next frame's start, when the GPU has long finished them; timestamps, not
// GL_TIME_ELAPSED, so that they run inside the frame's own elapsed-time query.
// Off (the default) every call returns at once.
#pragma once

#include <GL/glew.h>

#include <cstdio>
#include <string>
#include <vector>

namespace gpu_stages {

enum Stage { kSolver, kLimit, kBroadPhase, kSearch, kBounds, kPushes, kFriction, kSweeps, kCcd, kStages };

inline const char* Name(int stage) {
	static const char* const names[kStages] = { "solver", "limit", "broad phase", "search", "bounds", "pushes", "friction", "sweeps", "CCD" };
	return names[stage];
}

class Profiler {
public:
	bool on = false;

	// at a frame's start: the last frame's times added up, then the solver's
	// stage begins
	void BeginFrame() {
		if (!on) return;
		Resolve();
		current_ = kSolver;
		Stamp(kSolver);
	}
	// at its end (the time after the last stamp is no stage's)
	void EndFrame() {
		if (!on || used_ == 0) return;
		Stamp(-1);
		frames_++;
	}
	// the stage from here on; returns the one before, for Scope
	int Enter(int stage) {
		const int before = current_;
		if (!on || used_ == 0 || stage == current_) return before;
		current_ = stage;
		Stamp(stage);
		return before;
	}

	// the milliseconds a frame in each stage, over the frames so far
	double Ms(int stage) const { return counted_ ? total_[stage] / counted_ : 0.0; }
	// one line for the benchmark: each stage's share and milliseconds a frame
	std::string Line() {
		Resolve();
		double sum = 0;
		for (int s = 0; s < kStages; s++) sum += Ms(s);
		std::string line;
		if (sum <= 0) return line;
		char part[96];
		for (int s = 0; s < kStages; s++) {
			if (Ms(s) <= 0) continue;
			std::snprintf(part, sizeof(part), "%s%s %.0f %% (%.2f ms)", line.empty() ? "" : ", ", Name(s), 100.0 * Ms(s) / sum, Ms(s));
			line += part;
		}
		return line;
	}
	void Release() {
		if (!queries_.empty()) glDeleteQueries(GLsizei(queries_.size()), queries_.data());
		queries_.clear();
	}

private:
	std::vector<GLuint> queries_;
	std::vector<int> stages_;		// the stage after each stamp (-1: the frame's end)
	int used_ = 0, current_ = kSolver, frames_ = 0, counted_ = 0;
	double total_[kStages] = {};

	void Stamp(int stage) {
		if (used_ == int(queries_.size())) {
			const int more = queries_.empty() ? 1024 : int(queries_.size());
			queries_.resize(queries_.size() + std::size_t(more));
			stages_.resize(queries_.size());
			glGenQueries(more, queries_.data() + queries_.size() - std::size_t(more));
		}
		glQueryCounter(queries_[std::size_t(used_)], GL_TIMESTAMP);
		stages_[std::size_t(used_)] = stage;
		used_++;
	}
	// the stamps of the frame before into the totals (waits for the GPU if it
	// has not finished them, which at the next frame it has)
	void Resolve() {
		if (used_ < 2 || frames_ == 0) { used_ = 0; frames_ = 0; return; }
		GLuint64 last = 0;
		for (int k = 0; k < used_; k++) {
			GLuint64 t = 0;
			glGetQueryObjectui64v(queries_[std::size_t(k)], GL_QUERY_RESULT, &t);
			if (k > 0 && stages_[std::size_t(k - 1)] >= 0) total_[stages_[std::size_t(k - 1)]] += double(t - last) * 1e-6;
			last = t;
		}
		counted_ += frames_;
		used_ = 0;
		frames_ = 0;
	}
};

inline Profiler& Get() {
	static Profiler profiler;
	return profiler;
}

// the stage 'stage' until the end of the scope, then the one before
class Scope {
public:
	explicit Scope(int stage) : before_(Get().Enter(stage)) {}
	~Scope() { Get().Enter(before_); }
	Scope(const Scope&) = delete;
	Scope& operator=(const Scope&) = delete;
private:
	int before_;
};

}  // namespace gpu_stages
