// Last modified: 15 December 2026
// app/methods/mass_spring_ui.h: the sliders the mass-spring methods share:
// spring stiffness and damping, air drag, the mouse spring and strain limiting.
#pragma once

#include "real_slider.h"
#include "opencloth/mass_spring.h"
#include <imgui.h>

// returns true if the springs must be rebuilt (a stiffness changed)
inline bool SpringSliders(opencloth::SpringStiffness& k) {
	bool changed = false;
	ImGui::TextUnformatted("Springs: stiffness ks (N/m), damping kd (N s/m)");
	changed |= SliderReal("ks structural", &k.ks_struct, 10.0f, 5000.0f, "%.0f", ImGuiSliderFlags_Logarithmic);
	changed |= SliderReal("ks shear", &k.ks_shear, 10.0f, 5000.0f, "%.0f", ImGuiSliderFlags_Logarithmic);
	changed |= SliderReal("ks bend", &k.ks_bend, 10.0f, 5000.0f, "%.0f", ImGuiSliderFlags_Logarithmic);
	changed |= SliderReal("kd structural", &k.kd_struct, -5.0f, 0.0f, "%.2f");
	changed |= SliderReal("kd shear", &k.kd_shear, -5.0f, 0.0f, "%.2f");
	changed |= SliderReal("kd bend", &k.kd_bend, -5.0f, 0.0f, "%.2f");
	return changed;
}

inline void ForceSliders(opencloth::ForceParams& f) {
	SliderReal("air drag (1/s)", &f.damping, -5.0f, 0.0f, "%.3f");
	SliderReal("gravity (m/s^2)", &f.gravity.y, -20.0f, 0.0f, "%.2f");
}

inline void MouseSliders(opencloth::MouseSpring& m) {
	SliderReal("mouse ks (N/m)", &m.ks, 10.0f, 2000.0f, "%.0f", ImGuiSliderFlags_Logarithmic);
	SliderReal("mouse max force (N)", &m.max_force, 1.0f, 500.0f, "%.0f", ImGuiSliderFlags_Logarithmic);
}

inline void StrainSliders(bool& enabled, float& max_stretch) {
	ImGui::Checkbox("strain limiting (Provot)", &enabled);
	if (enabled)
		ImGui::SliderFloat("max stretch", &max_stretch, 1.0f, 1.5f, "%.2f");
}
