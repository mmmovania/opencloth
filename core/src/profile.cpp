// Last modified: 31 December 2026
// src/profile.cpp: see opencloth/profile.h
#include "opencloth/profile.h"

#include <chrono>

namespace opencloth {
namespace profile {

namespace {
using Clock = std::chrono::steady_clock;
bool enabled = false;
struct Open { std::size_t stage; Clock::time_point start; };
std::vector<Open> open;			// the stages begun and not ended, innermost last
std::vector<Stage> frame, last;	// this frame's stages (in first-run order), the last frame's
std::vector<std::pair<std::string, double>> means;		// each name's (and depth's) mean
}	// namespace

bool Enabled() { return enabled; }
void Enable(bool on) {
	enabled = on;
	if (!on) Clear();
}

void Begin(const char* name) {
	const int depth = int(open.size());
	std::size_t k = 0;
	while (k < frame.size() && !(frame[k].depth == depth && frame[k].name == name)) k++;
	if (k == frame.size()) {
		Stage s;
		s.name = name;
		s.depth = depth;
		frame.push_back(s);
	}
	open.push_back({ k, Clock::now() });
}

void End() {
	if (open.empty()) return;
	const Open o = open.back();
	open.pop_back();
	frame[o.stage].ms += std::chrono::duration<double, std::milli>(Clock::now() - o.start).count();
}

void Add(const char* name, double ms) {
	std::size_t k = 0;
	while (k < frame.size() && !(frame[k].depth == 0 && frame[k].name == name)) k++;
	if (k == frame.size()) {
		Stage s;
		s.name = name;
		frame.push_back(s);
	}
	frame[k].ms += ms;
}

void FrameEnd() {
	open.clear();
	for (Stage& s : frame) {
		const std::string key = std::to_string(s.depth) + s.name;
		std::size_t k = 0;
		while (k < means.size() && means[k].first != key) k++;
		if (k == means.size()) means.push_back({ key, s.ms });
		else means[k].second += (s.ms - means[k].second) / 60;
		s.mean_ms = means[k].second;
	}
	if (!frame.empty()) last.swap(frame);		// a frame without steps keeps the last one's
	frame.clear();
}

const std::vector<Stage>& LastFrame() { return last; }

void Clear() {
	open.clear();
	frame.clear();
	last.clear();
	means.clear();
}

}	// namespace profile
}	// namespace opencloth
