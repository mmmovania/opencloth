// Last modified: 22 December 2026
// app/methods/meshless_fem_method.cpp: meshless finite elements
// (opencloth/meshless_fem.h, #58), after Mueller et al., "Point Based
// Animation of Elastic, Plastic and Melting Objects", SCA 2004, as the 0.1
// demo OpenCloth_MeshlessFEM. The soft body's particles are the phyxels: no
// tetrahedra, each phyxel's deformation is fitted to its ten nearest
// neighbours by moving least squares. Leapfrog steps.
//
// It simulates a solid only: a cloth's points lie in a plane, where moving
// least squares cannot fit a 3D deformation. With the cloth scene it shows
// the soft body.
//
// "Phyxels", under Display, is a debug view: the surface coloured by each
// phyxel's strain, stress, volume change or rotation, the links to its
// neighbours, and its rotation frame.
#include "methods.h"
#include "mass_spring_ui.h"
#include "../cloth_method.h"
#include "../renderer.h"

#include <imgui.h>
#include <implot.h>

#include <algorithm>
#include <cmath>
#include <cstdio>

#include "opencloth/meshless_fem.h"

namespace {

class MeshlessFem : public ClothMethod {
public:
	const char* Name() const override { return "Meshless FEM"; }
	const char* Description() const override {
		return "Meshless finite elements (Mueller et al. 2004, as the 0.1 demo): the soft body's particles "
		       "as phyxels, each deformation fitted to its nearest neighbours; leapfrog steps. Solids only.";
	}

	void Step(opencloth::Real dt) override {
		opencloth::MouseDrag mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.spring = mouse_spring_;
		Settings();
		const int substeps = EffectiveSubsteps(auto_substeps_, substeps_, Required());
		const opencloth::Real h = dt / opencloth::Real(substeps);
		AdvanceWind(dt);
		for (int s = 0; s < substeps; s++) {
			SubstepStart(h);
			fem_.Step(cloth_.particles, opencloth::Vec3(0, gravity_, 0), mouse, h, WindForces());
			CollideScene(opencloth::Real(s + 1) * h, h);
			CollideSelf(h);
		}
	}

protected:
	bool CanSimulateCloth() const override { return false; }

	void InitSolver() override {
		Settings();
		// the masses from the scene's density, scaled to the beam's weight
		opencloth::Real total = 0;
		for (opencloth::Real m : cloth_.particles.mass) total += m;
		fem_.Init(cloth_.particles, opencloth::Real(scene.density), neighbours_, total);
		rated_ = false;		// a new body: its rates again
	}

	// the debug view of the phyxels, instead of the surface
	bool DrawElements(Renderer& renderer, const std::vector<float>& xyz) override {
		if (color_by_ == 0 && !links_ && !frames_)
			return false;
		fem_.PhyxelStates(cloth_.particles, states_);
		const std::size_t n = states_.size();
		values_.resize(n);
		for (std::size_t i = 0; i < n; i++)
			values_[i] = float(Value(states_[i]));
		if (color_by_ != 0 && n > 0 && auto_range_) {
			std::vector<float> sorted = values_;
			std::sort(sorted.begin(), sorted.end());
			lo_ = sorted[n * 2 / 100];
			hi_ = sorted[std::min(n - 1, n * 98 / 100)];
			if (hi_ <= lo_) hi_ = lo_ + 1e-6f;
		}
		auto color = [&](std::size_t i, float* rgb) {
			if (color_by_ == 0) { rgb[0] = 0.85f; rgb[1] = 0.45f; rgb[2] = 0.25f; return; }
			if (states_[i].volume_ratio <= 0) { rgb[0] = 1; rgb[1] = 0; rgb[2] = 1; return; }	// inside out
			const float t = std::min(1.0f, std::max(0.0f, (values_[i] - lo_) / (hi_ - lo_)));
			const ImVec4 c = ImPlot::SampleColormap(t, ImPlotColormap_Viridis);
			rgb[0] = c.x; rgb[1] = c.y; rgb[2] = c.z;
		};
		auto at = [&](std::uint32_t i) { return glm::vec3(xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]); };
		// the surface, each corner in its phyxel's colour
		tri_xyz_.clear(); tri_nrm_.clear(); tri_rgb_.clear();
		for (std::size_t t = 0; t < cloth_.num_triangles(); t++) {
			const std::uint32_t* v = &cloth_.triangles[3 * t];
			const glm::vec3 a = at(v[0]), b = at(v[1]), c = at(v[2]);
			const glm::vec3 nrm = glm::cross(b - a, c - a);
			for (int k = 0; k < 3; k++) {
				const glm::vec3 x = at(v[k]);
				float rgb[3];
				color(v[k], rgb);
				tri_xyz_.insert(tri_xyz_.end(), { x.x, x.y, x.z });
				tri_nrm_.insert(tri_nrm_.end(), { nrm.x, nrm.y, nrm.z });
				tri_rgb_.insert(tri_rgb_.end(), { rgb[0], rgb[1], rgb[2] });
			}
		}
		glEnable(GL_POLYGON_OFFSET_FILL);
		glPolygonOffset(1.0f, 1.0f);
		renderer.ColoredTriangles(tri_xyz_.data(), tri_nrm_.data(), tri_rgb_.data(), tri_xyz_.size() / 3);
		glDisable(GL_POLYGON_OFFSET_FILL);
		lines_.clear();
		if (links_) {
			// each phyxel's links to its neighbours
			for (std::size_t i = 0; i < n; i++)
				for (std::uint32_t j : fem_.Neighbours(i)) {
					const glm::vec3 a = at(std::uint32_t(i)), b = at(j);
					lines_.insert(lines_.end(), { a.x, a.y, a.z, b.x, b.y, b.z });
				}
			renderer.Lines(lines_.data(), lines_.size() / 3, glm::vec4(0.1f, 0.6f, 0.9f, 1));
		} else if (display.wireframe) {
			for (std::size_t t = 0; t < cloth_.num_triangles(); t++) {
				const std::uint32_t* v = &cloth_.triangles[3 * t];
				for (int k = 0; k < 3; k++) {
					const glm::vec3 a = at(v[k]), b = at(v[(k + 1) % 3]);
					lines_.insert(lines_.end(), { a.x, a.y, a.z, b.x, b.y, b.z });
				}
			}
			renderer.Lines(lines_.data(), lines_.size() / 3, glm::vec4(0.12f, 0.12f, 0.16f, 1));
		}
		if (frames_) {
			// each phyxel's rotation: x red, y green, z blue
			frame_xyz_.clear(); frame_rgb_.clear();
			const float len = 0.3f * Spacing();
			for (std::size_t i = 0; i < n; i++) {
				const glm::vec3 c = at(std::uint32_t(i));
				for (int a = 0; a < 3; a++) {
					const opencloth::Vec3& axis = states_[i].rotation.c[a];
					const glm::vec3 tip = c + len * glm::vec3(float(axis.x), float(axis.y), float(axis.z));
					frame_xyz_.insert(frame_xyz_.end(), { c.x, c.y, c.z, tip.x, tip.y, tip.z });
					const float r = a == 0 ? 1.0f : 0.2f, g = a == 1 ? 1.0f : 0.2f, b = a == 2 ? 1.0f : 0.2f;
					frame_rgb_.insert(frame_rgb_.end(), { r, g, b, r, g, b });
				}
			}
			renderer.ColoredLines(frame_xyz_.data(), frame_rgb_.data(), frame_xyz_.size() / 3);
		}
		return true;
	}

	void DrawSolverUI() override {
		if (scene.body == 0)
			ImGui::TextDisabled("Solids only: this method shows the soft body.");
		ImGui::SliderInt("substeps", &substeps_, 1, 64);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Leapfrog is explicit: too few substeps for the stiffness and it blows up.");
		AutoSubstepsUI(auto_substeps_, substeps_, Required());
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Raises the substeps to what the material needs: its stiffest mode, found by power iteration\n"
			                  "on the forces (MeshlessFem::Rates), each time the material changes.");
		// from 5 kPa: softer, the beam cannot hold its weight and its phyxels turn
		// inside out (det J < 0 at 1 kPa), which this material never undoes
		ImGui::SliderFloat("Young's modulus (Pa)", &young_, 5e3f, 1e6f, "%.3g", ImGuiSliderFlags_Logarithmic);
		ImGui::SliderFloat("Poisson's ratio", &poisson_, 0.0f, 0.49f, "%.2f");
		ImGui::SliderFloat("volume stiffness kv", &kv_, 0.0f, 1e4f, "%.0f", ImGuiSliderFlags_Logarithmic);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Pushes each phyxel's volume back (det J to 1): Mueller et al.'s equation 22.");
		ImGui::SliderFloat("mass damping (1/s)", &mass_damping_, 0.0f, 10.0f, "%.2f");
		if (ImGui::SliderInt("neighbours", &neighbours_, 4, 26))
			Init();		// a new rest shape: restarts
		ImGui::TextDisabled("%d phyxels; changing the neighbours restarts.", int(fem_.NumPhyxels()));
		ImGui::SliderFloat("gravity (m/s^2)", &gravity_, -20.0f, 0.0f, "%.2f");
		MouseSliders(mouse_spring_);
	}

	// the phyxels' debug view, under Display
	void DrawDisplayUI() override {
		ImGui::SeparatorText("Phyxels (meshless FEM)");
		const char* modes[] = { "off", "strain", "stress (von Mises)", "volume change", "rotation" };
		ImGui::Combo("colour by", &color_by_, modes, 5);
		ImGui::Checkbox("neighbour links", &links_);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Each phyxel's lines to the neighbours its deformation is fitted to.");
		ImGui::Checkbox("rotation frames", &frames_);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Each phyxel's rotation (the polar decomposition of its J): x red, y green, z blue.");
		if (color_by_ == 0)
			return;
		ImGui::Checkbox("auto range (2nd to 98th percentile)", &auto_range_);
		if (!auto_range_) {
			ImGui::InputFloat("from", &lo_, 0, 0, "%.4g");
			ImGui::InputFloat("to", &hi_, 0, 0, "%.4g");
		}
		ImDrawList* draw = ImGui::GetWindowDrawList();
		const ImVec2 p = ImGui::GetCursorScreenPos();
		const float w = ImGui::GetContentRegionAvail().x, h = 12.0f;
		for (int k = 0; k < 64; k++) {
			const ImU32 c = ImGui::ColorConvertFloat4ToU32(ImPlot::SampleColormap((k + 0.5f) / 64, ImPlotColormap_Viridis));
			draw->AddRectFilled(ImVec2(p.x + w * k / 64, p.y), ImVec2(p.x + w * (k + 1) / 64 + 1, p.y + h), c);
		}
		ImGui::Dummy(ImVec2(w, h));
		const char* units[] = { "", "", "Pa", "V/V0", "deg" };
		ImGui::Text("%.4g", double(lo_));
		char text[64];
		std::snprintf(text, sizeof(text), "%.4g %s", double(hi_), units[color_by_]);
		ImGui::SameLine(std::max(0.0f, w - ImGui::CalcTextSize(text).x));
		ImGui::TextUnformatted(text);
		if (color_by_ == 3)
			ImGui::TextDisabled("Magenta: inside out (det J < 0).");
	}

	double Value(const opencloth::MeshlessFem::PhyxelState& st) const {
		switch (color_by_) {
		case 1: return double(st.strain);
		case 2: return double(st.stress);
		case 3: return double(st.volume_ratio);
		case 4: return double(st.angle) * 180.0 / 3.14159265358979;
		default: return 0.0;
		}
	}

private:
	// the corotated FEM's foam beam (E 30 kPa): the phyxels make it stiffer, it
	// sags about 9 cm where the tetrahedra sag 30. Leapfrog needs 16 substeps
	// for it; the 0.1 demo's 500 N s/m on every phyxel is mass damping here.
	int substeps_ = 16, neighbours_ = 10;
	bool auto_substeps_ = true;
	// the substeps the material needs (RequiredSubsteps of the stable step),
	// for the material it was found for
	int required_ = 1;
	bool rated_ = false;
	float rated_for_[4] = { 0, 0, 0, 0 };
	float young_ = 3e4f, poisson_ = 0.33f, kv_ = 100.0f, mass_damping_ = 1.0f;
	float gravity_ = -9.81f;
	opencloth::MouseSpring mouse_spring_;
	opencloth::MeshlessFem fem_;

	// the phyxels' debug view
	int color_by_ = 0;
	bool links_ = false, frames_ = false, auto_range_ = true;
	float lo_ = 0.0f, hi_ = 1.0f;
	std::vector<opencloth::MeshlessFem::PhyxelState> states_;
	std::vector<float> values_, tri_xyz_, tri_nrm_, tri_rgb_, lines_, frame_xyz_, frame_rgb_;

	// the substeps the material needs: its rates again when it changed
	int Required() {
		const float now[4] = { young_, poisson_, kv_, mass_damping_ };
		if (!rated_ || !std::equal(now, now + 4, rated_for_)) {
			Settings();
			// h within two thirds of the stable step (the mass-spring methods keep
			// 5 % inside theirs): the stable step is the free body's, and the
			// contacts push phyxels within a step; a stiff beam whipping into the
			// ellipsoid blew up with 5 %, not with 33 %
			const double stable = double(opencloth::SemiImplicitStableStep(fem_.Rates(cloth_.particles)));
			required_ = std::max(1, int(std::ceil((1.5 / 60) / stable)));
			std::copy(now, now + 4, rated_for_);
			rated_ = true;
		}
		return required_;
	}

	void Settings() {
		fem_.young = young_;
		fem_.poisson = poisson_;
		fem_.volume_stiffness = kv_;
		fem_.damping = 0;
		fem_.mass_damping = mass_damping_;
	}
};

}	// namespace

std::unique_ptr<Method> MakeMeshlessFem() { return std::unique_ptr<Method>(new MeshlessFem()); }
