// Last modified: 15 December 2026
// opencloth/stepping.h: fixed time stepping. The simulation always advances by
// the same step, however long a frame took: the frame times add up in an
// accumulator, and the simulation takes as many steps as fit. After a very slow
// frame it skips ahead instead of trying to catch up with many steps at once.
//
//   opencloth::FixedTimeStep stepper(1.0/60, 5);
//   every frame:
//       stepper.AddTime(frame_seconds);
//       while (stepper.TakeStep())
//           StepPhysics(stepper.step);		// may split the step into substeps
#pragma once

#include "opencloth/real.h"

namespace opencloth {

struct FixedTimeStep {
	Real step;			// length of one step (s)
	int max_steps;		// most steps taken after one frame
	double accumulator;	// simulated time not yet stepped (s)

	// starts with one step's worth of time, so the first frame takes a step
	explicit FixedTimeStep(Real step_ = Real(1.0) / Real(60.0), int max_steps_ = 5)
		: step(step_), max_steps(max_steps_), accumulator(step_) {}

	// adds the time a frame took (s), at most max_steps steps' worth in total
	void AddTime(double seconds) {
		accumulator += seconds;
		if (accumulator > max_steps * step)
			accumulator = max_steps * step;
	}

	// true (and one step less in the accumulator) while a whole step fits
	bool TakeStep() {
		if (!(accumulator >= step))
			return false;
		accumulator -= step;
		return true;
	}

	// starts over, as after a reset of the scene
	void Reset() { accumulator = step; }
};

}	// namespace opencloth
