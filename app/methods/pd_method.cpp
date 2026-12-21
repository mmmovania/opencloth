// Last modified: 21 December 2026
// app/methods/pd_method.cpp: projective dynamics (opencloth/pd.h, #33), after
// Liu, Bargteil, O'Brien and Kavan, "Fast Simulation of Mass-Spring Systems"
// (SIGGRAPH Asia 2013), and Bouaziz, Martin, Liu, Kavan and Pauly,
// "Projective Dynamics" (SIGGRAPH 2014): implicit Euler's step by local
// projections (each spring to its rest length, each element to the nearest
// rotation) and a global solve with one constant matrix, factored once. The
// cloth is the mass-spring methods' springs, or strain constraints on its
// triangles (the soft body: on its tetrahedra) with the bending springs.
// Contacts on the positions after the solve with Coulomb friction, and
// self-collision, as XPBD's.
#include "methods.h"
#include "mass_spring_ui.h"
#include "real_slider.h"
#include "../cloth_method.h"

#include "opencloth/ccd.h"
#include "opencloth/energy.h"
#include "opencloth/pd.h"
#include <imgui.h>

#include <algorithm>
#include <chrono>

namespace {

class Pd : public ClothMethod {
public:
	const char* Name() const override { return "PD"; }
	const char* Description() const override {
		return "Projective dynamics (Liu et al. 2013, Bouaziz et al. 2014): implicit Euler's step by local projections (each spring "
		       "to its rest length, each element to a rotation) and a global solve with one matrix, factored once.";
	}

	void Step(opencloth::Real dt) override {
		opencloth::ParticleData& p = cloth_.particles;
		opencloth::MouseDrag mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.spring = mouse_spring_;
		solver_.iterations = iterations_;
		const opencloth::Real h = dt / opencloth::Real(substeps_);
		opencloth::Vec3Array& q = solver_.positions;
		AdvanceWind(dt);
		double self_ms = 0;
		for (int s = 0; s < substeps_; s++) {
			solver_.Predict(p, h, WindForces(), mouse);
			solver_.Solve(p, h);
			// the ellipsoid's and the still shape's contacts on the solved
			// positions, with Coulomb friction on how far a particle slid, as XPBD's
			const opencloth::Points start{ p.x.data(), p.y.data(), p.z.data() };
			for (const opencloth::Contact& c : SceneContacts(opencloth::Points{ q.x.data(), q.y.data(), q.z.data() }, &start)) {
				opencloth::ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
				opencloth::ApplyContactPositionFriction(c, start, h, q.x.data(), q.y.data(), q.z.data());
			}
			HoldStep(opencloth::Real(s + 1) * h, q);		// a contact scene's held particles
			if (self_collision_) {
				const auto t0 = std::chrono::steady_clock::now();
				stats_ = self_.Resolve(start, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
				self_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
			}
			solver_.Finish(p, h);
		}
		self_ms_ = self_ms;
		stretch_ = MaxEdgeStretch();
	}

protected:
	bool HoldsInSteps() const override { return true; }
	void InitSolver() override {
		rest_ = cloth_.particles;		// the cloth as it was made
		Build();
		if (EnteredContactScene()) self_collision_ = true;
		self_.Init(cloth_);
		self_.thickness = thickness_;
		self_.passes = passes_;
		self_.max_correction = 0.5f * Spacing();
	}

	// the constraints, from the rest shape; the matrix is factored at the next step
	void Build() {
		opencloth::Cloth rest = cloth_;
		rest.particles = rest_;
		solver_.Clear();
		if (material_ == 0) {
			solver_.AddSprings(opencloth::MakeSprings(rest, SceneSprings(stiffness_)));
		} else if (SoftBody()) {
			solver_.AddTets(rest, opencloth::LameFromYoung(body_.young, body_.poisson).mu);
		} else {
			solver_.AddTriangles(rest, opencloth::MembraneLameFromYoung(cloth_material_.young, cloth_material_.poisson).mu);
			opencloth::SpringStiffness k;		// the bending springs only
			k.ks_struct = k.ks_shear = 0;
			k.ks_bend = SceneBending(ks_bend_);
			solver_.AddSprings(opencloth::MakeSprings(rest, k));
		}
	}

	opencloth::Real MaxEdgeStretch() const {
		opencloth::Real most = 0;
		for (std::size_t e = 0; e < cloth_.num_edges(); e++) {
			const opencloth::Real rest = cloth_.edge_rest[e];
			if (rest > 0)
				most = std::max(most, (cloth_.particles.distance(cloth_.edges[2 * e], cloth_.edges[2 * e + 1]) - rest) / rest);
		}
		return most;
	}

	void DrawSolverUI() override {
		bool rebuild = false;
		const char* materials[] = { "mass-spring (the springs)", "strain (triangles or tetrahedra)" };
		rebuild |= ImGui::Combo("material", &material_, materials, 2);
		ImGui::SliderInt("substeps", &substeps_, 1, 50);
		ImGui::SliderInt("iterations", &iterations_, 1, 100);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Per substep: a local step (every projection) and a global solve each.");
		SliderReal("Chebyshev rho", &solver_.rho, 0.0f, 0.99f, "%.2f");
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Wang 2015 (0: off), after %d iterations. With a few iterations a step it can overshoot.", solver_.chebyshev_delay);
		ImGui::Separator();
		if (material_ == 0) {
			ImGui::TextUnformatted("Springs: stiffness ks (N/m)");
			rebuild |= SliderReal("ks structural", &stiffness_.ks_struct, 10.0f, 5000.0f, "%.0f", ImGuiSliderFlags_Logarithmic);
			rebuild |= SliderReal("ks shear", &stiffness_.ks_shear, 10.0f, 5000.0f, "%.0f", ImGuiSliderFlags_Logarithmic);
			rebuild |= SliderReal("ks bend", &stiffness_.ks_bend, 10.0f, 5000.0f, "%.0f", ImGuiSliderFlags_Logarithmic);
			ImGui::TextDisabled("No damping but implicit Euler's own: kd is not used.");
		} else if (SoftBody()) {
			rebuild |= ImGui::SliderFloat("Young's modulus (Pa)", &body_.young, 1e3f, 1e7f, "%.3g", ImGuiSliderFlags_Logarithmic);
			rebuild |= ImGui::SliderFloat("Poisson's ratio", &body_.poisson, 0.0f, 0.49f, "%.2f");
			ImGui::TextDisabled("Weight 2 mu V: the shear part of corotated elasticity, no volume term.");
		} else {
			rebuild |= ImGui::SliderFloat("Young's modulus x thickness (N/m)", &cloth_material_.young, 10.0f, 1e5f, "%.3g",
			                              ImGuiSliderFlags_Logarithmic);
			rebuild |= ImGui::SliderFloat("Poisson's ratio", &cloth_material_.poisson, 0.0f, 0.49f, "%.2f");
			rebuild |= ImGui::SliderFloat("ks bend (N/m)", &ks_bend_, 10.0f, 5000.0f, "%.0f", ImGuiSliderFlags_Logarithmic);
			ImGui::TextDisabled("Weight 2 mu A per triangle: |F - R|^2, R the nearest rotation.");
		}
		if (rebuild)
			Build();
		SliderReal("gravity (m/s^2)", &solver_.gravity.y, -20.0f, 0.0f, "%.2f");
		MouseSliders(mouse_spring_);
		ImGui::Text("matrix: %zu rows, bandwidth %zu, factored %d times", solver_.MatrixSize(), solver_.MatrixBandwidth(),
		            solver_.Factorizations());
		ImGui::Text("largest stretch: %.2f %%", double(stretch_) * 100.0);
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

private:
	// 10 substeps of 2 iterations, as XPBD and VBD; the springs of Verlet (ks 500/500/600)
	int substeps_ = 10, iterations_ = 2;
	int material_ = 0;
	opencloth::SpringStiffness stiffness_;
	struct Material {
		float young, poisson;
	};
	Material cloth_material_ = { 1000.0f, 0.3f };		// as corotated FEM's cloth
	Material body_ = { 3e4f, 0.33f };
	float ks_bend_ = 600.0f;
	opencloth::MouseSpring mouse_spring_;
	opencloth::PdSolver solver_;
	opencloth::ParticleData rest_;
	opencloth::Real stretch_ = 0;

	bool self_collision_ = false;
	float thickness_ = 0.01f;
	int passes_ = 2;
	opencloth::SelfCollision self_;
	opencloth::SelfCollisionStats stats_;
	double self_ms_ = 0;
};

}	// namespace

std::unique_ptr<Method> MakePd() { return std::unique_ptr<Method>(new Pd()); }
