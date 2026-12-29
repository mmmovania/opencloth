// Last modified: 29 December 2026
// app/methods/imex_method.cpp: the mass-spring cloth with implicit-explicit
// (IMEX) integration, after Desbrun, Schröder and Barr (Graphics Interface
// 1999), as in the OpenCloth_IMEX demo (opencloth/imex.h).
//
// IMEX filters the forces through one constant matrix, A = M + h^2 L, built
// from the springs' stiffness as if they had no rest length, so it is
// factored once instead of solving a new system every step as implicit Euler
// does. The filter adds a rotation the forces never had; the corrector takes
// it away ("angular momentum correction", on by default; off, the angular
// momentum of a spinning, stretched cloth drifts by about 1 % at one substep
// a frame). With OGC's contact model (#96) the cloth's contacts with itself
// are in the step, each particle's on its own block (opencloth/imex.h).
#include "methods.h"
#include "mass_spring_ui.h"
#include "../cloth_method.h"

#include <cmath>

#include "opencloth/imex.h"
#include "opencloth/mass_spring.h"

namespace {

class Imex : public ClothMethod {
public:
	const char* Name() const override { return "IMEX"; }
	const char* Description() const override {
		return "Mass-spring cloth, implicit-explicit (Desbrun et al. 1999): the forces filtered through one "
		       "constant matrix, factored once, then the spurious rotation removed.";
	}

	void Step(opencloth::Real dt) override {
		opencloth::ParticleData& p = cloth_.particles;
		opencloth::MouseDrag mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.spring = mouse_spring_;
		const opencloth::Real h = dt / opencloth::Real(substeps_);
		imex_.correct_rotation = correct_rotation_;
		AdvanceWind(dt);
		for (int s = 0; s < substeps_; s++) {
			imex_.self_contacts = SubstepStart(h);		// with OGC's contact model, the self-contacts in the step (#96)
			forces_.external = WindForces();
			opencloth::ComputeForces(p, springs_, forces_, mouse, f_);
			imex_.Step(p, f_, h);		// builds the filter again when h changed
			CollideScene(opencloth::Real(s + 1) * h, h);
			if (strain_limit_)
				opencloth::LimitStrain(p, springs_, h, max_stretch_);
			CollideSelf(h);
		}
	}

protected:
	int SelfContactsInSolver() const override { return kAsImplicit; }		// OGC's energy, each particle's own block (#96)
	void InitSolver() override {
		// the contact scenes hold the cloth (the ribbon's ends) or let it lie
		// on obstacles: its angular momentum is not conserved there, and the
		// corrector, which assumes a free cloth, took out the rotation the
		// held ends drive (the twisted ribbon ballooned at one end). Off in
		// them, on in the 0.1 scene; a choice stays until the scene changes.
		if (InContactScene() != scene_corrector_) correct_rotation_ = !InContactScene();
		scene_corrector_ = InContactScene();
		// sixteen substeps in the contact scenes (eight in the 0.1 scene): the
		// filter M + h^2 L treats folding like stretching, and with their light
		// particles (h^2 ks / m about 10 at eight) it held the cloth stiff as a
		// card: the funnel's cloth stayed wedged in the cone
		SceneSubsteps(substeps_, scene_substeps_, 16, 8);
		UpdateSprings();
		f_.resize(cloth_.particles.size());
	}

	void DrawSolverUI() override {
		ImGui::SliderInt("substeps", &substeps_, 1, 200);
		ImGui::Checkbox("angular momentum correction", &correct_rotation_);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("The corrector: removes the rotation the filter adds. Off, the cloth's angular momentum drifts, most with few substeps.");
		ImGui::Checkbox("implicit damping", &imex_.implicit_damping);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("The springs' damping applied exactly to each spring after the filtered step: stable with light particles "
			                  "(the twisted ribbon's) and only along the springs; off, explicit in the forces, as the 0.1 demo.");
		ImGui::TextDisabled("Fast, not accurate under large deformation: the filter is the rest");
		ImGui::TextDisabled("Laplacian, the same in every direction (a twisted ribbon: implicit Euler, IPC).");
		ImGui::TextDisabled("filter: %d x %d, bandwidth %d,", int(imex_.FilterSize()), int(imex_.FilterSize()),
		                    int(imex_.FilterBandwidth()));
		ImGui::TextDisabled("factored once for h = 1/%.0f s", imex_.FilterStep() > 0 ? 1.0 / double(imex_.FilterStep()) : 0.0);
		ImGui::TextDisabled("rotation removed, last substep: %.2g rad/s", double(opencloth::Length(imex_.LastCorrection())));
		if (SpringSliders(stiffness_))
			UpdateSprings();
		ForceSliders(forces_);
		StrainSliders(strain_limit_, max_stretch_);
		MouseSliders(mouse_spring_);
	}

	// the springs, and the filter for them (A depends on ks and h)
	void UpdateSprings() {
		springs_ = opencloth::MakeSprings(cloth_, SceneSprings(stiffness_));
		imex_.Init(cloth_.particles, springs_, opencloth::Real(1) / 60 / opencloth::Real(substeps_));
	}

private:
	// the defaults of OpenCloth_IMEX
	int substeps_ = 8;
	bool correct_rotation_ = true;
	bool scene_corrector_ = false;		// InitSolver(): the corrector was last set for a contact scene
	bool scene_substeps_ = false;		// InitSolver(): the substeps were last set for a contact scene
	opencloth::SpringStiffness stiffness_ = [] {
		opencloth::SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = -opencloth::Real(2.0);
		return k;
	}();
	opencloth::ForceParams forces_ = [] { opencloth::ForceParams f; f.damping = -opencloth::Real(1.25); return f; }();
	opencloth::MouseSpring mouse_spring_;
	bool strain_limit_ = true;
	float max_stretch_ = 1.1f;

	std::vector<opencloth::Spring> springs_;
	opencloth::Vec3Array f_;
	opencloth::Imex imex_;
};

}	// namespace

std::unique_ptr<Method> MakeImex() { return std::unique_ptr<Method>(new Imex()); }
