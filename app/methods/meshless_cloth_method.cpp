// Last modified: 29 December 2026
// app/methods/meshless_cloth_method.cpp: the meshless cloth (#90,
// opencloth/meshless_cloth.h), after Yuan, Chen and Gagalowicz, "Meshless
// Virtual Cloth" (MIRAGE 2009) and its MLPG paper (CMES 2008): the cloth a
// Kirchhoff-Love thin shell, membrane and bending from one continuum, its
// displacement interpolated by radial basis functions with a quadratic
// polynomial in the cloth's own (u, v) plane; each node's rotation by
// Higham's iteration, corotated stiffness, implicit Euler with conjugate
// gradients. Cloth only (the 0.1 scene and the contact scenes, with the
// collision pass; with OGC's contact model, #96, the self-contacts as OGC's
// energy in the implicit step); the soft body is Meshless FEM's.
#include "methods.h"
#include "mass_spring_ui.h"
#include "../cloth_method.h"

#include <imgui.h>

#include <cmath>
#include <cstdio>

#include "opencloth/meshless_cloth.h"

namespace {

class MeshlessCloth : public ClothMethod {
public:
	const char* Name() const override { return "Meshless Cloth"; }
	const char* Description() const override {
		return "Meshless cloth (Yuan et al. 2009): a Kirchhoff-Love thin shell interpolated by radial basis functions with a "
		       "quadratic polynomial in the cloth's (u, v) plane, its stiffness from each node's sub-domain (MLPG), corotated by "
		       "each node's rotation; implicit Euler with conjugate gradients.";
	}

	void Step(opencloth::Real dt) override {
		opencloth::MouseDrag mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.spring = mouse_spring_;
		const opencloth::Real h = dt / opencloth::Real(substeps_);
		Settings();
		AdvanceWind(dt);
		for (int s = 0; s < substeps_; s++) {
			cloth_solver_.self_contacts = SubstepStart(h);		// with OGC's contact model, the self-contacts in the solve (#96)
			cloth_solver_.Step(cloth_.particles, opencloth::Vec3(0, gravity_, 0), mouse, h, WindForces());
			CollideScene(opencloth::Real(s + 1) * h, h);
			CollideSelf(h);
		}
	}

protected:
	int SelfContactsInSolver() const override { return kAsImplicit; }		// OGC's energy in the implicit step (#96)
	bool CanSimulateSoftBody() const override { return false; }		// a shell: Meshless FEM has the soft body

	void InitSolver() override {
		thickness_ = thickness_mm_ * 0.001f;
		// sixteen substeps in the contact scenes (its contacts are outside its solve)
		SceneSubsteps(substeps_, scene_substeps_, 16, 2);
		Settings();
		const opencloth::ParticleData& p = cloth_.particles;
		int columns = scene.quads + 1, rows = scene.quads + 1;
		if (InContactScene()) {
			columns = contact_scene_.columns;
			rows = contact_scene_.rows;
		}
		cloth_solver_.young = young_;
		// a contact scene's cloth bends as softly as the others' (their bending times bend_scale): D goes as t^2
		cloth_solver_.thickness = thickness_ * std::sqrt(SceneBending(1.0f));
		cloth_solver_.poisson = poisson_;
		cloth_solver_.support = support_;
		cloth_solver_.Init(p, columns, rows, opencloth::Real(Spacing()));
	}

	void DrawSolverUI() override {
		ImGui::SliderInt("substeps", &substeps_, 1, 20);
		bool rebuild = false;
		rebuild |= ImGui::SliderFloat("Young's modulus x thickness (N/m)", &young_, 10.0f, 1e5f, "%.3g", ImGuiSliderFlags_Logarithmic);
		rebuild |= ImGui::SliderFloat("thickness (mm, bending)", &thickness_mm_, 0.05f, 10.0f, "%.2f", ImGuiSliderFlags_Logarithmic);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("The shell's bending stiffness D = E t^3 / (12 (1 - nu^2)): with E t fixed, it grows as t squared.");
		rebuild |= ImGui::SliderFloat("Poisson's ratio", &poisson_, 0.0f, 0.49f, "%.2f");
		rebuild |= ImGui::SliderFloat("support (spacings)", &support_, 1.5f, 4.0f, "%.1f");
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("The shape functions' support: the nodes within this distance of a node (21 at 2.5).");
		if (rebuild)
			InitSolver();		// K depends on them; keeps the positions as they are
		ImGui::SliderFloat("mass damping (1/s)", &mass_damping_, 0.0f, 10.0f, "%.2f");
		ImGui::SliderFloat("stiffness damping (s)", &stiffness_damping_, 0.0f, 0.1f, "%.4f");
		ImGui::Checkbox("corotated", &corotated_);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Each node's rotation taken out of its sub-domain first. Off: linear, which treats a rotation as a deformation.");
		ImGui::SliderInt("CG iterations (max)", &max_iterations_, 1, 1000);
		ImGui::SliderFloat("CG tolerance", &tolerance_, 1e-6f, 1e-1f, "%.6f", ImGuiSliderFlags_Logarithmic);
		ImGui::TextDisabled("%d blocks in K; %d CG iterations last step", int(cloth_solver_.NumBlocks()), cloth_solver_.LastIterations());
		ImGui::SliderFloat("gravity (m/s^2)", &gravity_, -20.0f, 0.0f, "%.2f");
		MouseSliders(mouse_spring_);
	}

private:
	// the Corotated FEM cloth's membrane (1000 N/m, Poisson's ratio 0.3,
	// mass damping 0.5 /s); 1 mm thick for bending; two substeps
	int substeps_ = 2;
	bool scene_substeps_ = false;
	float young_ = 1000.0f, thickness_mm_ = 1.0f, poisson_ = 0.3f, support_ = 2.5f;
	float mass_damping_ = 0.5f, stiffness_damping_ = 0.0f;
	bool corotated_ = true;
	int max_iterations_ = 200;
	float tolerance_ = 0.001f;
	float gravity_ = -9.81f;
	float thickness_ = 0.001f;
	opencloth::MouseSpring mouse_spring_;
	opencloth::MeshlessCloth cloth_solver_;

	void Settings() {
		thickness_ = thickness_mm_ * 0.001f;
		cloth_solver_.mass_damping = mass_damping_;
		cloth_solver_.stiffness_damping = stiffness_damping_;
		cloth_solver_.corotated = corotated_;
		cloth_solver_.max_iterations = max_iterations_;
		cloth_solver_.tolerance = tolerance_;
	}
};

}	// namespace

std::unique_ptr<Method> MakeMeshlessCloth() { return std::unique_ptr<Method>(new MeshlessCloth()); }
