// Last modified: 29 December 2026
// app/methods/xpbd_method.cpp: extended position based dynamics
// (opencloth/xpbd.h, #31), after Macklin, Mueller and Chentanez (MIG 2016) and
// "Small Steps in Physics Simulation" (Macklin et al., SCA 2019). The
// constraints are the mass-spring methods' springs, with their stiffness in
// N/m as compliance, so XPBD settles to the same shape as they do whatever
// the iterations; PBD's triangle bending can be added with a stiffness of its
// own. Self-collision and CCD are the collision pass every CPU method has;
// with OGC's contact model (#96) the self-contacts are hard constraints in
// the iterations instead, each particle kept within its displacement bound.
#include "methods.h"
#include "mass_spring_ui.h"
#include "real_slider.h"
#include "../cloth_method.h"

#include "opencloth/xpbd.h"
#include <imgui.h>

namespace {

class Xpbd : public ClothMethod {
public:
	const char* Name() const override { return "XPBD"; }
	const char* Description() const override {
		return "Extended position based dynamics (Macklin et al. 2016): the springs as constraints with their real stiffness "
		       "(compliance 1/k) and Lagrange multipliers; small steps of few iterations (Macklin et al. 2019).";
	}

	void Step(opencloth::Real dt) override {
		opencloth::ParticleData& p = cloth_.particles;
		opencloth::MouseDrag mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.spring = mouse_spring_;
		solver_.iterations = iterations_;
		const opencloth::Real h = dt / opencloth::Real(substeps_);
		opencloth::Vec3Array& q = solver_.predicted;
		AdvanceWind(dt);
		for (int s = 0; s < substeps_; s++) {
			solver_.Predict(p, h, WindForces());
			// predictive contacts (#34): the obstacles and the close pairs kept
			// inside the iterations
			const opencloth::Points start{ p.x.data(), p.y.data(), p.z.data() };
			// with OGC's contact model the self-contacts in the iterations (#96):
			// the pairs on the paths to the prediction, the bounds at the start
			SelfContactEnergy(start, opencloth::Points{ q.x.data(), q.y.data(), q.z.data() }, h);
			PredictContacts(start, opencloth::Real(s + 1) * h, q, solver_.after_iteration);
			solver_.after_iteration = SelfContactConstraints(start, q, solver_.after_iteration);
			solver_.Project(p, mouse, NoGround(), h);		// the ground is the collision pass's, with its friction
			// the obstacles' contacts on the predicted positions, with Coulomb
			// friction on how far a particle slid, and self-collision and CCD
			// when they are on: the velocities come from the positions in Finish()
			CollideStep(start, opencloth::Real(s + 1) * h, h, q);
			solver_.Finish(p, h);
		}
		stretch_ = solver_.MaxStretch(p);
	}

protected:
	bool PositionBased() const override { return true; }
	int SelfContactsInSolver() const override { return kAsConstraints; }		// OGC's contacts as constraints (#96)
	void InitSolver() override { BuildConstraints(); }

	void BuildConstraints() {
		opencloth::SpringStiffness k = SceneSprings(stiffness_);
		if (bending_ == 1) k.ks_bend = 0;		// triangle bending instead of the bending springs
		solver_.Init(opencloth::MakeSprings(cloth_, k));
		if (bending_ == 1 && cloth_.num_bending() > 0)
			solver_.AddTriangleBending(cloth_, SceneBending(k_triangle_bend_), beta_triangle_bend_);
	}


	void DrawSolverUI() override {
		ImGui::SliderInt("substeps", &substeps_, 1, 50);
		ImGui::SliderInt("iterations", &iterations_, 1, 100);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Per substep. Many substeps of one iteration (\"small steps\") converge faster than one step of many.");
		bool rebuild = SpringSliders(stiffness_);
		ImGui::TextDisabled("Each spring: compliance 1/ks, damping beta = kd/ks (s).");
		const char* bendings[] = { "bending springs", "triangle bending (PBD's)" };
		rebuild |= ImGui::Combo("bending", &bending_, bendings, 2);
		if (bending_ == 1) {
			rebuild |= ImGui::SliderFloat("k triangle bending (N/m)", &k_triangle_bend_, 1.0f, 1e5f, "%.0f", ImGuiSliderFlags_Logarithmic);
			rebuild |= ImGui::SliderFloat("beta triangle bending (s)", &beta_triangle_bend_, 0.0f, 0.1f, "%.4f");
		}
		if (rebuild)
			BuildConstraints();		// keeps the positions; the rest lengths are the cloth's
		SliderReal("gravity (m/s^2)", &solver_.gravity.y, -20.0f, 0.0f, "%.2f");
		MouseSliders(mouse_spring_);
		ImGui::Text("largest stretch: %.2f %%", double(stretch_) * 100.0);
	}

private:
	// 10 substeps of 2 iterations; the springs of Verlet (ks 500/500/600, kd -0.25)
	int substeps_ = 10, iterations_ = 2;
	opencloth::SpringStiffness stiffness_ = [] {
		opencloth::SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = -0.25f;
		return k;
	}();
	int bending_ = 0;
	float k_triangle_bend_ = 2000.0f, beta_triangle_bend_ = 0.0f;
	opencloth::MouseSpring mouse_spring_;
	opencloth::XpbdSolver solver_;
	opencloth::Real stretch_ = 0;
};

}	// namespace

std::unique_ptr<Method> MakeXpbd() { return std::unique_ptr<Method>(new Xpbd()); }
