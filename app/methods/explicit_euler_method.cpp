// Last modified: 16 December 2026
// app/methods/explicit_euler_method.cpp: the mass-spring cloth with explicit Euler,
// midpoint (RK2) or Runge-Kutta (RK4) integration, as in the
// OpenCloth_ExplicitEuler demo. Explicit methods need small steps, so each
// 1/60 s step is split into substeps.
//
// How small: the springs' damping kd is per spring, so per kg it grows as the
// particles get lighter (as quads^2), and a strongly damped mode lambda needs
// h |lambda| <= 2. With 48 substeps the cloth of 37 quads already blows up.
// "auto substeps" (on by default) raises the substeps to the stable step from
// opencloth::ExplicitStableStep, with a 5 % margin; the Stability window shows
// the cloth's stiffest mode against the method's region of stability.
#include "methods.h"
#include "mass_spring_ui.h"
#include "stability_plot.h"
#include "../cloth_method.h"

#include <cmath>

#include "opencloth/mass_spring.h"

namespace {

class ExplicitEuler : public ClothMethod {
public:
	const char* Name() const override { return "Explicit Euler"; }
	const char* Description() const override {
		return "Mass-spring cloth, explicit (forward) Euler, midpoint or RK4, in small substeps.";
	}

	void Step(opencloth::Real dt) override {
		opencloth::ParticleData& p = cloth_.particles;
		opencloth::MouseDrag mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.spring = mouse_spring_;
		const int substeps = Substeps();
		const opencloth::Real h = dt / opencloth::Real(substeps);
		auto compute_forces = [&]() { opencloth::ComputeForces(p, springs_, forces_, mouse, f_); };
		for (int s = 0; s < substeps; s++) {
			compute_forces();
			if (integrator_ == 0)
				opencloth::IntegrateExplicitEuler(p, f_, h);
			else if (integrator_ == 1)
				opencloth::IntegrateMidpoint(p, f_, h, compute_forces);
			else
				opencloth::IntegrateRK4(p, f_, h, compute_forces);
			CollideScene(p.x.data(), p.y.data(), p.z.data(), [&](std::size_t i) { Contact(i); });
			if (strain_limit_)
				opencloth::LimitStrain(p, springs_, h, max_stretch_);
		}
	}

	void DrawWindows() override {
		if (!show_stability_)
			return;
		const ImVec2 display = ImGui::GetIO().DisplaySize;
		ImGui::SetNextWindowPos(ImVec2(std::max(420.0f, display.x - 770.0f), 10), ImGuiCond_FirstUseEver);
		ImGui::SetNextWindowSize(ImVec2(760, 500), ImGuiCond_FirstUseEver);
		if (ImGui::Begin("Explicit Euler: stability", &show_stability_)) {
			opencloth::Real re0, im0, re1, im1;
			opencloth::StiffestMode(rates_, re0, im0, re1, im1);
			const double h = 1.0 / 60 / Substeps();
			stability_.Draw(ClothHw(), stability::ModePoints(h, re0, im0, re1, im1), "cloth (stiffest)");
			ImGui::TextDisabled("The springs' rates: damping %.0f 1/s, stiffness w = %.0f rad/s; h = 1/60 s / %d substeps.",
			                    double(rates_.damping), std::sqrt(double(rates_.stiffness)), Substeps());
			ImGui::TextDisabled("Explicit Euler is stable from %d substeps (5 %% margin): the white squares inside the red disk.",
			                    required_);
		}
		ImGui::End();
	}

protected:
	void InitSolver() override {
		springs_ = opencloth::MakeSprings(cloth_, stiffness_);
		f_.resize(cloth_.particles.size());
		UpdateRates();
	}

	// the springs' rates and the substeps explicit Euler needs for them
	void UpdateRates() {
		rates_ = opencloth::MaxSpringRates(cloth_.particles, springs_);
		const double stable = double(opencloth::ExplicitStableStep(rates_)) * 0.95;
		required_ = std::max(1, int(std::ceil((1.0 / 60) / stable)));
	}
	int Substeps() const { return auto_substeps_ ? std::max(substeps_, required_) : substeps_; }

	// h w of the circle test for the cloth: a structural spring between two
	// particles of mass m, w = sqrt(2 ks / m), over one substep
	float ClothHw() const {
		const opencloth::ParticleData& p = cloth_.particles;
		return float(1.0 / 60 / Substeps() * std::sqrt(2 * double(stiffness_.ks_struct) / double(p.mass[p.size() / 2])));
	}

	void DrawSolverUI() override {
		const char* integrators[] = { "explicit Euler", "midpoint (RK2)", "Runge-Kutta (RK4)" };
		ImGui::Combo("integrator", &integrator_, integrators, 3);
		ImGui::SliderInt("substeps", &substeps_, 1, 200);
		ImGui::Checkbox("auto substeps", &auto_substeps_);
		ImGui::SameLine();
		if (Substeps() > substeps_)
			ImGui::TextColored(ImVec4(1, 0.8f, 0.3f, 1), "%d (stable from %d)", Substeps(), required_);
		else if (substeps_ < required_)
			ImGui::TextColored(ImVec4(1, 0.4f, 0.3f, 1), "unstable below %d", required_);
		else
			ImGui::TextDisabled("stable from %d", required_);
		if (SpringSliders(stiffness_)) {
			springs_ = opencloth::MakeSprings(cloth_, stiffness_);
			UpdateRates();
		}
		ForceSliders(forces_);
		StrainSliders(strain_limit_, max_stretch_);
		MouseSliders(mouse_spring_);
		ImGui::Checkbox("plots: stability", &show_stability_);
	}

private:
	// the defaults of OpenCloth_ExplicitEuler
	int integrator_ = 0;
	int substeps_ = 48;
	opencloth::SpringStiffness stiffness_;	// 500/-1, 500/-1, 600/-1
	opencloth::ForceParams forces_ = [] { opencloth::ForceParams f; f.damping = -1.25f; return f; }();
	opencloth::MouseSpring mouse_spring_;
	bool strain_limit_ = true;
	float max_stretch_ = 1.1f;

	std::vector<opencloth::Spring> springs_;
	opencloth::Vec3Array f_;

	// stability: the springs' largest rates, the substeps they need, the plots
	bool auto_substeps_ = true;
	opencloth::SpringRates rates_;
	int required_ = 1;
	bool show_stability_ = false;
	stability::StabilityPlot stability_;
};

}	// namespace

std::unique_ptr<Method> MakeExplicitEuler() { return std::unique_ptr<Method>(new ExplicitEuler()); }
