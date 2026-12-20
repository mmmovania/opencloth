// Last modified: 20 December 2026
// app/timing.h: how long each method takes, and how far it stretches the
// cloth, for the timing and stretch plots. Every frame adds the time the
// simulation took, the number of 1/60 s steps it made and the largest
// stretch of a warp or weft edge after them (#60).
#pragma once

#include <algorithm>
#include <vector>

struct Timing {
	static const int kHistory = 600;		// frames in the plot (10 s at 60 frames per second)

	std::vector<float> frame_ms = std::vector<float>(kHistory, 0.0f);	// ring buffer
	std::vector<float> stretch = std::vector<float>(kHistory, 0.0f);	// the same frames, in %
	int head = 0;							// the oldest entry
	int frames = 0;							// frames recorded, at most kHistory
	double total_ms = 0;					// for the mean per step, since the last Clear()
	long steps = 0;
	double total_stretch = 0, most_stretch = 0;	// %, over the frames since the last Clear()
	long stretch_frames = 0;

	// stretch_percent < 0: not known (a GPU method)
	void Add(float ms, int num_steps, float stretch_percent = -1.0f) {
		frame_ms[head] = ms;
		stretch[head] = stretch_percent < 0 ? 0.0f : stretch_percent;
		if (stretch_percent >= 0) {
			total_stretch += stretch_percent;
			most_stretch = std::max(most_stretch, double(stretch_percent));
			stretch_frames++;
		}
		head = (head + 1) % kHistory;
		if (frames < kHistory)
			frames++;
		total_ms += ms;
		steps += num_steps;
	}
	float MeanPerStep() const { return steps ? float(total_ms / double(steps)) : 0.0f; }
	float Last() const { return frames ? frame_ms[(head + kHistory - 1) % kHistory] : 0.0f; }
	float LastStretch() const { return frames ? stretch[(head + kHistory - 1) % kHistory] : 0.0f; }
	float MeanStretch() const { return stretch_frames ? float(total_stretch / double(stretch_frames)) : 0.0f; }
	void Clear() { *this = Timing(); }
};
