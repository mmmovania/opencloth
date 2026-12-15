// Last modified: 15 December 2026
// app/timing.h: how long each method takes, for the timing plots. Every frame
// adds the time the simulation took and the number of 1/60 s steps it made.
#pragma once

#include <vector>

struct Timing {
	static const int kHistory = 600;		// frames in the plot (10 s at 60 frames per second)

	std::vector<float> frame_ms = std::vector<float>(kHistory, 0.0f);	// ring buffer
	int head = 0;							// the oldest entry
	int frames = 0;							// frames recorded, at most kHistory
	double total_ms = 0;					// for the mean per step, since the last Clear()
	long steps = 0;

	void Add(float ms, int num_steps) {
		frame_ms[head] = ms;
		head = (head + 1) % kHistory;
		if (frames < kHistory)
			frames++;
		total_ms += ms;
		steps += num_steps;
	}
	float MeanPerStep() const { return steps ? float(total_ms / double(steps)) : 0.0f; }
	float Last() const { return frames ? frame_ms[(head + kHistory - 1) % kHistory] : 0.0f; }
	void Clear() { *this = Timing(); }
};
