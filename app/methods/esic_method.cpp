// Last modified: 21 December 2026
// app/methods/esic_method.cpp: inextensible cloth by fast projection
// (opencloth/fast_projection.h), after Goldenthal, Harmon, Fattal, Bercovier
// and Grinspun, "Efficient Simulation of Inextensible Cloth" (SIGGRAPH
// 2007). The warp and weft edges are constraints, held within the
// permissible strain by a few Newton steps of a sparse solve each; shear and
// bending are soft springs, integrated implicitly or explicitly. Contacts on
// the projected positions with Coulomb friction, and self-collision, as
// XPBD's. The cloth only: the soft body's tetrahedra would lock.
#include "methods.h"
#include "mass_spring_ui.h"
#include "real_slider.h"
#include "../cloth_method.h"

#include "opencloth/ccd.h"
#include "opencloth/fast_projection.h"
#include <imgui.h>
#include <implot.h>

#include <algorithm>
#include <chrono>
#include <cmath>

namespace {

class Esic : public ClothMethod {
public:
	const char* Name() const override { return "ESIC"; }
	const char* Description() const override {
		return "Efficient simulation of inextensible cloth (Goldenthal et al. 2007): the warp and weft edges are constraints, kept "
		       "within the permissible strain by fast projection, a few Newton steps of one sparse solve each.";
	}

	void Step(opencloth::Real dt) override {
		const auto t0 = std::chrono::steady_clock::now();
		opencloth::ParticleData& p = cloth_.particles;
		opencloth::MouseDrag mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.spring = mouse_spring_;
		solver_.tolerance = opencloth::Real(tolerance_);
		solver_.implicit = implicit_ == 0;
		const opencloth::Real h = dt / opencloth::Real(substeps_);
		AdvanceWind(dt);
		double self_ms = 0;
		int iterations = 0, steps = 0;
		strain_ = 0;
		// the paper's last filter: the contacts and self-collision on the
		// projected positions, before the velocities are set
		opencloth::Real until = 0;		// the end of each part the solver takes (it halves steps that do not converge)
		auto contacts = [&](const opencloth::ParticleData& q0, opencloth::Vec3Array& q, opencloth::Real hh) {
			strain_ = std::max(strain_, solver_.MaxStrain(q));
			const opencloth::Points start{ q0.x.data(), q0.y.data(), q0.z.data() };
			for (const opencloth::Contact& c : SceneContacts(opencloth::Points{ q.x.data(), q.y.data(), q.z.data() }, &start)) {
				opencloth::ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), q0.inv_mass.data());
				opencloth::ApplyContactPositionFriction(c, start, hh, q.x.data(), q.y.data(), q.z.data());
			}
			until += hh;
			HoldStep(until, q);		// a contact scene's held particles
			if (self_collision_) {
				const auto s0 = std::chrono::steady_clock::now();
				stats_ = self_.Resolve(start, q.x.data(), q.y.data(), q.z.data(), q0.inv_mass.data());
				self_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - s0).count();
			}
		};
		halvings_ = 0;
		for (int s = 0; s < substeps_; s++) {
			steps += solver_.Step(p, h, WindForces(), mouse, contacts);
			iterations += solver_.Iterations();
			halvings_ += solver_.Halvings();
		}
		iterations_per_step_ = steps ? double(iterations) / steps : 0;
		self_ms_ = self_ms;
		ms_ = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() - self_ms;
	}

protected:
	bool CanSimulateSoftBody() const override { return false; }
	bool HoldsInSteps() const override { return true; }

	void InitSolver() override {
		Build();
		if (EnteredContactScene()) self_collision_ = true;
		self_.Init(cloth_);
		self_.thickness = thickness_;
		self_.passes = passes_;
		self_.max_correction = 0.5f * Spacing();
	}

	// the constraints on the warp and weft edges, the shear and bending springs
	void Build() {
		solver_.Clear();
		solver_.AddCloth(cloth_, SceneSprings(stiffness_));
		const std::vector<opencloth::Spring>& soft = solver_.springs;
		required_ = RequiredSubsteps(opencloth::SemiImplicitStableStep(opencloth::MaxSpringRates(cloth_.particles, soft)));
	}

	void DrawSolverUI() override {
		ImGui::SliderInt("substeps", &substeps_, 1, 50);
		ImGui::SliderFloat("permissible strain", &tolerance_, 1e-5f, 0.2f, "%.5f", ImGuiSliderFlags_Logarithmic);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("The projection runs while some warp or weft edge is stretched (or compressed) more than this:\n"
			                  "0.001 is 0.1 %%, inextensible to the eye; 0.1 sags like a mass-spring cloth.");
		ImGui::SliderInt("projection steps (max)", &solver_.max_iterations, 1, 30);
		ImGui::SliderInt("halvings (max)", &solver_.max_halvings, 0, 6);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("A step whose projection does not converge is taken again as two half steps (the paper's remedy).");
		ImGui::Separator();
		const char* integrators[] = { "implicit Euler", "explicit (symplectic Euler)" };
		ImGui::Combo("shear and bending", &implicit_, integrators, 2);
		if (implicit_ == 1)
			AutoSubstepsNote();
		ImGui::TextUnformatted("Soft springs: stiffness ks (N/m), damping kd (N s/m)");
		bool rebuild = false;
		rebuild |= SliderReal("ks shear", &stiffness_.ks_shear, 1.0f, 5000.0f, "%.0f", ImGuiSliderFlags_Logarithmic);
		rebuild |= SliderReal("ks bend", &stiffness_.ks_bend, 1.0f, 5000.0f, "%.0f", ImGuiSliderFlags_Logarithmic);
		rebuild |= SliderReal("kd shear", &stiffness_.kd_shear, -5.0f, 0.0f, "%.2f");
		rebuild |= SliderReal("kd bend", &stiffness_.kd_bend, -5.0f, 0.0f, "%.2f");
		if (rebuild)
			Build();
		SliderReal("air drag (1/s)", &solver_.damping, -5.0f, 0.0f, "%.3f");
		SliderReal("gravity (m/s^2)", &solver_.gravity.y, -20.0f, 0.0f, "%.2f");
		MouseSliders(mouse_spring_);
		ImGui::Separator();
		ImGui::Text("largest strain: %.4f %%", double(strain_) * 100.0);
		ImGui::Text("projection steps per step: %.2f, halvings %d", iterations_per_step_, halvings_);
		ImGui::Text("matrix: %zu rows (one per edge), bandwidth %zu", solver_.MatrixSize(), solver_.MatrixBandwidth());
		ImGui::Text("solver: %.2f ms per frame", ms_);
		ImGui::Separator();
		ImGui::Checkbox("self-collision", &self_collision_);
		if (self_collision_) {
			if (ImGui::SliderFloat("thickness (m)", &thickness_, 0.001f, 0.05f, "%.3f", ImGuiSliderFlags_Logarithmic))
				self_.thickness = thickness_;
			if (ImGui::SliderInt("resolve passes", &passes_, 1, 20))
				self_.passes = passes_;
			ImGui::Text("contacts %zu, frozen %zu; %.2f ms per step", stats_.contacts, stats_.frozen, self_ms_);
		}
	}

	void DrawDisplayUI() override {
		ImGui::SeparatorText("Constraint forces (ESIC)");
		ImGui::Checkbox("colour the warp and weft by force", &show_forces_);
		if (show_forces_)
			ImGui::TextDisabled("viridis, log scale: %.2g N to %.2g N", double(shown_range_[0]), double(shown_range_[1]));
	}

	// the warp and weft edges in the colours of the forces that held them in
	// the last projection, on a log scale from the 5th to the 95th percentile
	bool ColorSprings(const std::vector<float>& xyz, std::vector<float>& line_xyz, std::vector<float>& line_rgb) override {
		if (!show_forces_ || solver_.MatrixSize() == 0)
			return false;
		const std::size_t m = solver_.constraints.size();
		values_.resize(m);
		sorted_.clear();
		for (std::size_t c = 0; c < m; c++) {
			values_[c] = std::log10(std::max(float(solver_.ConstraintForce(c)), 1e-4f));
			sorted_.push_back(values_[c]);
		}
		if (sorted_.empty())
			return false;
		std::sort(sorted_.begin(), sorted_.end());
		const float lo = sorted_[sorted_.size() * 5 / 100], hi = sorted_[sorted_.size() * 95 / 100];
		shown_range_[0] = std::pow(10.0f, lo);
		shown_range_[1] = std::pow(10.0f, hi);
		line_xyz.clear();
		line_rgb.clear();
		for (std::size_t c = 0; c < m; c++) {
			const float t = hi > lo ? std::min(1.0f, std::max(0.0f, (values_[c] - lo) / (hi - lo))) : 0.5f;
			const ImVec4 col = ImPlot::SampleColormap(t, ImPlotColormap_Viridis);
			for (int end : { solver_.constraints[c].a, solver_.constraints[c].b }) {
				line_xyz.insert(line_xyz.end(), { xyz[3 * std::size_t(end)], xyz[3 * std::size_t(end) + 1], xyz[3 * std::size_t(end) + 2] });
				line_rgb.insert(line_rgb.end(), { col.x, col.y, col.z });
			}
		}
		return true;
	}

private:
	// explicit soft springs are stable only below a step: the substeps it needs
	void AutoSubstepsNote() {
		if (substeps_ < required_)
			ImGui::TextColored(ImVec4(1, 0.4f, 0.3f, 1), "unstable below %d substeps", required_);
		else
			ImGui::TextDisabled("stable from %d substeps", required_);
	}

	// 10 substeps, as XPBD, VBD and PD; shear and bending springs of the
	// mass-spring methods (ks 500 and 600 N/m, kd -1), implicit
	int substeps_ = 10;
	float tolerance_ = 0.001f;
	int implicit_ = 0;
	int required_ = 1;
	opencloth::SpringStiffness stiffness_;
	opencloth::MouseSpring mouse_spring_;
	opencloth::FastProjectionSolver solver_;
	opencloth::Real strain_ = 0;
	double iterations_per_step_ = 0, ms_ = 0;
	int halvings_ = 0;

	bool show_forces_ = false;
	std::vector<float> values_, sorted_;
	float shown_range_[2] = { 0, 0 };

	bool self_collision_ = false;
	float thickness_ = 0.01f;
	int passes_ = 2;
	opencloth::SelfCollision self_;
	opencloth::SelfCollisionStats stats_;
	double self_ms_ = 0;
};

}	// namespace

std::unique_ptr<Method> MakeEsic() { return std::unique_ptr<Method>(new Esic()); }
