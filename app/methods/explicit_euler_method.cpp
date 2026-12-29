// Last modified: 29 December 2026
// app/methods/explicit_euler_method.cpp: the mass-spring cloth with explicit Euler,
// midpoint (RK2) or Runge-Kutta (RK4) integration, as in the
// OpenCloth_ExplicitEuler demo, and with semi-implicit (symplectic) Euler, as in
// the OpenCloth_SemiImplicit demo. Both need small steps, so each 1/60 s step
// is split into substeps.
// With OGC's contact model (#96) the self-contacts are forces in every
// evaluation (RK4's four), capped for the explicit step
// (OgcContactEnergy::AddExplicit), the particles kept within OGC's
// displacement bounds after each substep.
//
// How small: the springs' damping kd is per spring, so per kg it grows as the
// particles get lighter (as quads^2), and a strongly damped mode lambda needs
// h |lambda| <= 2. With 48 substeps the cloth of 37 quads already blows up.
// "auto substeps" (on by default) raises the substeps to the stable step from
// opencloth::ExplicitStableStep, with a 5 % margin, for the springs' rates
// followed as the cloth folds (opencloth::SpringRateFollower: every 4 steps
// at the current positions); the Stability window shows
// the cloth's stiffest mode against the method's region of stability.
// Explicit Euler and midpoint, whose region ends at h lambda = -2 on the real
// axis with nothing to spare, take theirs from opencloth::SpringRateBound
// instead, which holds however the cloth folds (a corner folding between two
// estimates blew them up in the funnel scene).
//
// Semi-implicit Euler moves the particles with the new velocity instead of the
// old one. That one change keeps an undamped oscillation from growing up to
// h w = 2 (opencloth::SemiImplicitStableStep), so it needs about half the
// substeps with the 0.1 demo's springs, and it takes the same steps as Verlet.
#include "methods.h"
#include "mass_spring_ui.h"
#include "stability_plot.h"
#include "../cloth_method.h"

#include <cmath>
#include <string>

#include "opencloth/mass_spring.h"

namespace {

class ExplicitEuler : public ClothMethod {
public:
	// semi_implicit: semi-implicit Euler with the OpenCloth_SemiImplicit defaults
	explicit ExplicitEuler(bool semi_implicit = false) : semi_implicit_(semi_implicit) {
		if (semi_implicit_) {
			substeps_ = 24;
			stiffness_.kd_struct = stiffness_.kd_shear = stiffness_.kd_bend = -opencloth::Real(0.25);
			stability_.shown[1] = false;		// explicit Euler next to it, for comparison
			stability_.shown[stability::kSemiImplicit] = true;
		}
	}
	const char* Name() const override { return semi_implicit_ ? "Semi-implicit Euler" : "Explicit Euler"; }
	const char* Description() const override {
		return semi_implicit_ ? "Mass-spring cloth, semi-implicit (symplectic) Euler: the new velocity moves the particles."
		                      : "Mass-spring cloth, explicit (forward) Euler, midpoint or RK4, in small substeps.";
	}

	void Step(opencloth::Real dt) override {
		opencloth::ParticleData& p = cloth_.particles;
		opencloth::MouseDrag mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.spring = mouse_spring_;
		if (follower_.Tick()) {		// the rates at the current positions
			rates_ = follower_.Update(p, springs_);
			UpdateRequired();
		}
		const int substeps = Substeps();
		const opencloth::Real h = dt / opencloth::Real(substeps);
		AdvanceWind(dt);
		const opencloth::OgcContactEnergy* contacts = nullptr;		// the self-contacts as forces (#96), or none
		auto compute_forces = [&]() {
			forces_.external = WindForces();
			opencloth::ComputeForces(p, springs_, forces_, mouse, f_);
			AddContactForces(contacts, h, nullptr, f_);
		};
		for (int s = 0; s < substeps; s++) {
			contacts = SubstepStart(h);
			compute_forces();
			if (semi_implicit_)
				opencloth::IntegrateSemiImplicitEuler(p, f_, h);
			else if (integrator_ == 0)
				opencloth::IntegrateExplicitEuler(p, f_, h);
			else if (integrator_ == 1)
				opencloth::IntegrateMidpoint(p, f_, h, compute_forces);
			else
				opencloth::IntegrateRK4(p, f_, h, compute_forces);
			CollideScene(opencloth::Real(s + 1) * h, h);
			if (strain_limit_)
				opencloth::LimitStrain(p, springs_, h, max_stretch_);
			CollideSelf(h);
		}
	}

	void DrawWindows() override {
		if (!show_stability_)
			return;
		const ImVec2 display = ImGui::GetIO().DisplaySize;
		ImGui::SetNextWindowPos(ImVec2(std::max(420.0f, display.x - 770.0f), 10), ImGuiCond_FirstUseEver);
		ImGui::SetNextWindowSize(ImVec2(760, 500), ImGuiCond_FirstUseEver);
		const std::string title = std::string(Name()) + ": stability";
		if (ImGui::Begin(title.c_str(), &show_stability_)) {
			opencloth::Real re0, im0, re1, im1;
			opencloth::StiffestMode(rates_, re0, im0, re1, im1);
			const double h = 1.0 / 60 / Substeps();
			stability_.Draw(ClothHw(), stability::ModePoints(h, re0, im0, re1, im1), "cloth (stiffest)");
			ImGui::TextDisabled("The springs' rates: damping %.0f 1/s, stiffness w = %.0f rad/s; h = 1/60 s / %d substeps.",
			                    double(rates_.damping), std::sqrt(double(rates_.stiffness)), Substeps());
			if (semi_implicit_)
				ImGui::TextDisabled("Semi-implicit Euler is stable from %d substeps (5 %% margin): the white squares inside the purple "
				                    "region.\nExplicit Euler would need %d.", required_, explicit_required_);
			else
				ImGui::TextDisabled("Explicit Euler is stable from %d substeps (5 %% margin): the white squares inside the red disk.\n"
				                    "Explicit Euler and midpoint take %d, from the bound that holds however the cloth folds.",
				                    required_, bound_required_);
		}
		ImGui::End();
	}

protected:
	int SelfContactsInSolver() const override { return kAsForces; }		// OGC's forces, capped (#96)
	void InitSolver() override {
		springs_ = opencloth::MakeSprings(cloth_, SceneSprings(stiffness_));
		f_.resize(cloth_.particles.size());
		UpdateRates();
	}

	// the springs' rates and the substeps explicit Euler needs for them
	void UpdateRates() {
		rates_ = follower_.Start(cloth_.particles, springs_);
		bound_required_ = RequiredSubsteps(double(opencloth::ExplicitStableStep(opencloth::SpringRateBound(cloth_.particles, springs_))));
		UpdateRequired();
	}
	void UpdateRequired() {
		explicit_required_ = RequiredSubsteps(double(opencloth::ExplicitStableStep(rates_)));
		required_ = semi_implicit_ ? RequiredSubsteps(double(opencloth::SemiImplicitStableStep(rates_))) : explicit_required_;
	}
	// the substeps auto substeps raise to: explicit Euler's and midpoint's from the bound
	int Required() const { return !semi_implicit_ && integrator_ < 2 ? bound_required_ : required_; }
	int Substeps() const { return EffectiveSubsteps(auto_substeps_, substeps_, Required()); }

	// h w of the circle test for the cloth: a structural spring between two
	// particles of mass m, w = sqrt(2 ks / m), over one substep
	float ClothHw() const {
		const opencloth::ParticleData& p = cloth_.particles;
		return float(1.0 / 60 / Substeps() * std::sqrt(2 * double(stiffness_.ks_struct) / double(p.mass[p.size() / 2])));
	}

	void DrawSolverUI() override {
		if (!semi_implicit_) {
			const char* integrators[] = { "explicit Euler", "midpoint (RK2)", "Runge-Kutta (RK4)" };
			ImGui::Combo("integrator", &integrator_, integrators, 3);
		}
		ImGui::SliderInt("substeps", &substeps_, 1, 200);
		AutoSubstepsUI(auto_substeps_, substeps_, Required());
		if (SpringSliders(stiffness_)) {
			springs_ = opencloth::MakeSprings(cloth_, SceneSprings(stiffness_));
			UpdateRates();
		}
		ForceSliders(forces_);
		StrainSliders(strain_limit_, max_stretch_);
		MouseSliders(mouse_spring_);
		ImGui::Checkbox("plots: stability", &show_stability_);
	}

private:
	bool semi_implicit_;
	// the defaults of OpenCloth_ExplicitEuler (the constructor changes them for
	// OpenCloth_SemiImplicit: 24 substeps, kd -0.25)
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
	opencloth::SpringRateFollower follower_;
	int required_ = 1;
	int explicit_required_ = 1;		// what explicit Euler would need, for comparison
	int bound_required_ = 1;		// explicit Euler's and midpoint's, from opencloth::SpringRateBound
	bool show_stability_ = false;
	stability::StabilityPlot stability_;
};

}	// namespace

std::unique_ptr<Method> MakeExplicitEuler() { return std::unique_ptr<Method>(new ExplicitEuler()); }
std::unique_ptr<Method> MakeSemiImplicitEuler() { return std::unique_ptr<Method>(new ExplicitEuler(true)); }
