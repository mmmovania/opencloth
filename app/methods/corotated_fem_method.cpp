// Last modified: 17 December 2026
// app/methods/corotated_fem_method.cpp: corotated linear finite elements
// (opencloth/corotated_fem.h, #57). With the scene's soft body it simulates
// the beam's tetrahedra as an elastic solid (the 0.1 demo
// OpenCloth_CoRotated_Linear_FEM); with the cloth, its triangles as
// membranes (Etzmuss et al. 2003) with bending springs. One implicit step a
// frame, solved with conjugate gradients.
//
// "stiffness warping" off shows what corotation is for: plain linear
// elasticity treats a rotated element as deformed, so the beam grows and
// the cloth balloons as soon as they turn.
#include "methods.h"
#include "mass_spring_ui.h"
#include "../cloth_method.h"

#include <imgui.h>

#include "opencloth/corotated_fem.h"

namespace {

class CorotatedFem : public ClothMethod {
public:
	const char* Name() const override { return "Corotated FEM"; }
	const char* Description() const override {
		return "Corotated linear finite elements: tetrahedra for the soft body (as the 0.1 demo), triangles "
		       "for the cloth (Etzmuss et al. 2003); implicit Euler with conjugate gradients.";
	}

	void Step(opencloth::Real dt) override {
		opencloth::MouseDrag mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.spring = mouse_spring_;
		const int substeps = SoftBody() ? body_.substeps : cloth_material_.substeps;
		const opencloth::Real h = dt / opencloth::Real(substeps);
		Settings();
		for (int s = 0; s < substeps; s++) {
			fem_.Step(cloth_.particles, opencloth::Vec3(0, gravity_, 0), mouse, h);
			CollideScene();
		}
	}

protected:
	void InitSolver() override {
		Settings();
		if (SoftBody())
			fem_.InitTets(cloth_, body_.young, body_.poisson);
		else
			fem_.InitTriangles(cloth_, cloth_material_.young, cloth_material_.poisson, ks_bend_, kd_bend_);
	}

	void DrawSolverUI() override {
		Material& m = SoftBody() ? body_ : cloth_material_;
		ImGui::SliderInt("substeps", &m.substeps, 1, 20);
		bool rebuild = false;
		if (SoftBody())
			rebuild |= ImGui::SliderFloat("Young's modulus (Pa)", &m.young, 1e3f, 1e7f, "%.3g", ImGuiSliderFlags_Logarithmic);
		else
			rebuild |= ImGui::SliderFloat("Young's modulus x thickness (N/m)", &m.young, 10.0f, 1e5f, "%.3g", ImGuiSliderFlags_Logarithmic);
		rebuild |= ImGui::SliderFloat("Poisson's ratio", &m.poisson, 0.0f, 0.49f, "%.2f");
		if (!SoftBody()) {
			rebuild |= ImGui::SliderFloat("ks bend (N/m)", &ks_bend_, 0.0f, 5000.0f, "%.0f");
			rebuild |= ImGui::SliderFloat("kd bend (N s/m)", &kd_bend_, -5.0f, 0.0f, "%.2f");
		}
		if (rebuild)
			InitSolver();		// K depends on them; keeps the positions as they are
		ImGui::SliderFloat("mass damping (1/s)", &m.mass_damping, 0.0f, 10.0f, "%.2f");
		ImGui::SliderFloat("stiffness damping (s)", &m.stiffness_damping, 0.0f, 0.1f, "%.4f");
		ImGui::Checkbox("stiffness warping", &warping_);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Each element's rotation taken out first. Off: plain linear elasticity, which treats a rotation as a deformation.");
		if (SoftBody()) {
			ImGui::Checkbox("plasticity", &plasticity_);
			if (plasticity_) {
				ImGui::SliderFloat("yield (strain)", &yield_, 0.001f, 0.2f, "%.3f");
				ImGui::SliderFloat("creep (1/s)", &creep_, 0.0f, 5.0f, "%.2f");
				ImGui::SliderFloat("max plastic strain", &max_plastic_, 0.0f, 1.0f, "%.2f");
			}
		}
		ImGui::SliderInt("CG iterations (max)", &max_iterations_, 1, 500);
		ImGui::SliderFloat("CG tolerance", &tolerance_, 1e-6f, 1e-1f, "%.6f", ImGuiSliderFlags_Logarithmic);
		ImGui::TextDisabled("%d elements; %d CG iterations last step", int(fem_.NumElements()), fem_.LastIterations());
		ImGui::SliderFloat("gravity (m/s^2)", &gravity_, -20.0f, 0.0f, "%.2f");
		MouseSliders(mouse_spring_);
	}

private:
	struct Material {
		float young, poisson, mass_damping, stiffness_damping;
		int substeps;
	};
	// a soft foam beam: it sags about 30 cm under its own weight
	Material body_ = { 3e4f, 0.33f, 1.0f, 0.0f, 1 };
	// cloth: a membrane of 1000 N/m, about as stiff as the mass-spring cloth's
	// springs; 4 substeps, or it lands deep in the ellipsoid and the contact's
	// push puts energy in (there is no strain limiting to take it up)
	Material cloth_material_ = { 1000.0f, 0.3f, 0.5f, 0.0f, 4 };
	float ks_bend_ = 600.0f, kd_bend_ = -2.0f;
	bool warping_ = true, plasticity_ = false;
	float yield_ = 0.04f, creep_ = 0.2f, max_plastic_ = 0.2f;
	int max_iterations_ = 100;
	float tolerance_ = 0.001f;
	float gravity_ = -9.81f;
	opencloth::MouseSpring mouse_spring_;
	opencloth::CorotatedFem fem_;

	void Settings() {
		const Material& m = SoftBody() ? body_ : cloth_material_;
		fem_.mass_damping = m.mass_damping;
		fem_.stiffness_damping = m.stiffness_damping;
		fem_.stiffness_warping = warping_;
		fem_.plasticity = plasticity_;
		fem_.yield = yield_;
		fem_.creep = creep_;
		fem_.max_plastic = max_plastic_;
		fem_.max_iterations = max_iterations_;
		fem_.tolerance = tolerance_;
	}
};

}	// namespace

std::unique_ptr<Method> MakeCorotatedFem() { return std::unique_ptr<Method>(new CorotatedFem()); }
