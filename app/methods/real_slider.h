// Last modified: 15 December 2026
// app/methods/real_slider.h: sliders for the core's numbers, which are double
// by default and float in a float build (opencloth/real.h).
#pragma once

#include "opencloth/real.h"
#include <imgui.h>

// like ImGui::SliderFloat, for a Real
inline bool SliderReal(const char* label, opencloth::Real* v, double min, double max, const char* format,
                       ImGuiSliderFlags flags = 0) {
	if (sizeof(opencloth::Real) == sizeof(double))
		return ImGui::SliderScalar(label, ImGuiDataType_Double, v, &min, &max, format, flags);
	const float fmin = float(min), fmax = float(max);
	return ImGui::SliderScalar(label, ImGuiDataType_Float, v, &fmin, &fmax, format, flags);
}
