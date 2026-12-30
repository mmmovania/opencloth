// Last modified: 30 December 2026
// app/methods/pbd_method.cpp: position based dynamics (Mueller et al. 2007), as in
// the OpenCloth_PositionBasedDynamics demo: predict positions, then move them
// to satisfy distance and bending constraints a number of times, and take the
// velocities from the change. Self-collision and CCD (#49, the former "PBD +
// self-collision") are the collision pass every CPU method has (Collision).
#include "methods.h"
#include "mass_spring_ui.h"
#include "real_slider.h"
#include "../cloth_method.h"
#include "../renderer.h"

#include "opencloth/pbd.h"
#include <imgui.h>

namespace {

class Pbd : public ClothMethod {
public:
	const char* Name() const override { return "PBD"; }
	const char* Description() const override {
		return "Position based dynamics: distance and triangle bending constraints, solved by projection, iteration after iteration.";
	}

	void Step(opencloth::Real dt) override {
		opencloth::ParticleData& p = cloth_.particles;
		opencloth::PbdMouse mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.k_prime = opencloth::IterationStiffness(k_mouse_, solver_.iterations);
		const opencloth::Real h = dt / opencloth::Real(substeps_);
		// XPBD's springs: their stiffness for this step
		if (springs_ && (h != spring_h_ || iterations_ != spring_iterations_)) {
			solver_.iterations = iterations_;
			solver_.SetSpringStiffness(p, h);
			spring_h_ = h;
			spring_iterations_ = iterations_;
		}
		opencloth::Vec3Array& q = solver_.predicted;
		AdvanceWind(dt);
		for (int s = 0; s < substeps_; s++) {
			solver_.Predict(p, h, WindForces());
			// predictive contacts (#34): the obstacles and the close pairs kept
			// inside the iterations
			const opencloth::Points start{ p.x.data(), p.y.data(), p.z.data() };
			// with OGC's contact model the self-contacts in the iterations (#96),
			// as XPBD's: the pairs on the paths to the prediction, the bounds at
			// the start, hard constraints after each iteration
			SelfContactEnergy(start, opencloth::Points{ q.x.data(), q.y.data(), q.z.data() }, h);
			PredictContacts(start, opencloth::Real(s + 1) * h, q, solver_.after_iteration);
			solver_.after_iteration = SelfContactConstraints(start, q, solver_.after_iteration);
			// the ground is the collision pass's, with its friction (in the
			// projection it would put the particles back on it without)
			solver_.Project(p, mouse, NoGround());
			// the obstacles' contacts on the predicted positions, with Coulomb
			// friction on how far a particle slid, and self-collision and CCD
			// when they are on: PBD takes the velocities from the positions
			CollideStep(start, opencloth::Real(s + 1) * h, h, q);
			solver_.Finish(p, h);
		}
	}

protected:
	bool PositionBased() const override { return true; }
	int SelfContactsInSolver() const override { return kAsConstraints; }		// OGC's contacts as constraints (#96)

	void InitSolver() override {
		// the contact scenes: ten substeps, XPBD's springs (the cloth as soft
		// as XPBD's there) and no velocity damping (#38); the 0.1 scene: the
		// demo's constraints and damping. A choice stays until the scene changes.
		const bool was = scene_substeps_;
		SceneSubsteps(substeps_, scene_substeps_);
		if (was != scene_substeps_) {
			springs_ = scene_substeps_;
			solver_.velocity_damping = SceneVelocityDamping();
		}
		solver_.iterations = iterations_;
		if (springs_) {
			opencloth::SpringStiffness k = SceneSprings(stiffness_);
			spring_h_ = opencloth::Real(1.0 / 60.0) / opencloth::Real(substeps_);
			spring_iterations_ = iterations_;
			solver_.InitSprings(cloth_, opencloth::MakeSprings(cloth_, k), spring_h_);
		} else {
			solver_.Init(cloth_, k_stretch_, SceneBending(k_bend_));
		}
	}

	// the constraints' stiffness per iteration, after a change of a stiffness
	// or of the number of iterations (their rest lengths stay)
	void UpdateStiffness() {
		solver_.iterations = iterations_;
		if (springs_) {
			spring_iterations_ = -1;		// Step() sets them for its step
			return;
		}
		const opencloth::Real ks = opencloth::IterationStiffness(k_stretch_, iterations_);
		const opencloth::Real kb = opencloth::IterationStiffness(SceneBending(k_bend_), iterations_);
		for (opencloth::DistanceConstraint& c : solver_.distance) c.k_prime = ks;
		for (opencloth::BendingConstraint& c : solver_.bending) c.k_prime = kb;
	}

	void DrawSolverUI() override {
		bool changed = false;
		changed |= ImGui::SliderInt("iterations", &iterations_, 1, 100);
		ImGui::SliderInt("substeps", &substeps_, 1, 20);
		const char* kinds[] = { "PBD's (distance + triangle bending)", "XPBD's springs (N/m)" };
		int kind = springs_ ? 1 : 0;
		if (ImGui::Combo("constraints", &kind, kinds, 2)) {
			springs_ = kind == 1;
			Init();		// from the start: the demo's bending rest shapes are the cloth's at the start
			return;
		}
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("XPBD's springs: a distance constraint on each of the mass-spring methods' springs, its stiffness "
			                  "per step from ks so that the cloth is as stiff as XPBD's (the contact scenes' default).");
		if (springs_) {
			if (SpringSliders(stiffness_))
				InitSolver();		// keeps the positions; the springs' rest lengths are the cloth's
		} else {
			ImGui::TextUnformatted("Stiffness per step (0..1)");
			changed |= ImGui::SliderFloat("stretch", &k_stretch_, 0.0f, 1.0f, "%.3f");
			changed |= ImGui::SliderFloat("bending", &k_bend_, 0.0f, 1.0f, "%.3f");
		}
		if (changed)
			UpdateStiffness();
		SliderReal("velocity damping", &solver_.velocity_damping, 0.9f, 1.0f, "%.3f");
		SliderReal("rigid-motion damping", &solver_.k_damp, 0.0f, 0.1f, "%.5f", ImGuiSliderFlags_Logarithmic);
		SliderReal("gravity (m/s^2)", &solver_.gravity.y, -20.0f, 0.0f, "%.2f");
		ImGui::SliderFloat("mouse stiffness", &k_mouse_, 0.0f, 1.0f, "%.2f");
	}

	// the defaults of OpenCloth_PositionBasedDynamics
	int iterations_ = 10;
	int substeps_ = 1;
	bool scene_substeps_ = false;
	// XPBD's springs instead of the demo's constraints (the contact scenes)
	bool springs_ = false;
	opencloth::SpringStiffness stiffness_;		// XPBD's: ks 500/500/600 N/m
	opencloth::Real spring_h_ = 0;
	int spring_iterations_ = 0;
	float k_stretch_ = 1.0f;
	float k_bend_ = 0.5f;
	float k_mouse_ = 0.5f;		// fraction of the distance to the mouse closed per step
	opencloth::PbdSolver solver_;
};

}	// namespace

std::unique_ptr<Method> MakePbd() { return std::unique_ptr<Method>(new Pbd()); }
