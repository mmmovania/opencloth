// Last modified: 16 December 2026
// app/methods/pbd_method.cpp: position based dynamics (Mueller et al. 2007), as in
// the OpenCloth_PositionBasedDynamics demo: predict positions, then move them
// to satisfy distance and bending constraints a number of times, and take the
// velocities from the change.
#include "methods.h"
#include "real_slider.h"
#include "../cloth_method.h"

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
		opencloth::Vec3Array& q = solver_.predicted;
		for (int s = 0; s < substeps_; s++) {
			solver_.Predict(p, h);
			solver_.Project(p, mouse, ground_);
			// the ellipsoid's contacts, positions only: PBD takes the velocities from
			// the positions in Finish(), so a particle pushed out slides along the
			// surface ("stop" and the friction do not apply). The ground is one of
			// Project()'s constraints, so its contacts are already met.
			for (const opencloth::Contact& c : SceneContacts(opencloth::Points{ q.x.data(), q.y.data(), q.z.data() }))
				opencloth::ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
			solver_.Finish(p, h);
		}
	}

protected:
	void InitSolver() override {
		solver_.iterations = iterations_;
		solver_.Init(cloth_, k_stretch_, k_bend_);
	}

	// the constraints' stiffness per iteration, after a change of a stiffness
	// or of the number of iterations (their rest lengths stay)
	void UpdateStiffness() {
		solver_.iterations = iterations_;
		const opencloth::Real ks = opencloth::IterationStiffness(k_stretch_, iterations_);
		const opencloth::Real kb = opencloth::IterationStiffness(k_bend_, iterations_);
		for (opencloth::DistanceConstraint& c : solver_.distance) c.k_prime = ks;
		for (opencloth::BendingConstraint& c : solver_.bending) c.k_prime = kb;
	}

	void DrawSolverUI() override {
		bool changed = false;
		changed |= ImGui::SliderInt("iterations", &iterations_, 1, 100);
		ImGui::SliderInt("substeps", &substeps_, 1, 20);
		ImGui::TextUnformatted("Stiffness per step (0..1)");
		changed |= ImGui::SliderFloat("stretch", &k_stretch_, 0.0f, 1.0f, "%.3f");
		changed |= ImGui::SliderFloat("bending", &k_bend_, 0.0f, 1.0f, "%.3f");
		if (changed)
			UpdateStiffness();
		SliderReal("velocity damping", &solver_.velocity_damping, 0.9f, 1.0f, "%.3f");
		SliderReal("rigid-motion damping", &solver_.k_damp, 0.0f, 0.1f, "%.5f", ImGuiSliderFlags_Logarithmic);
		SliderReal("gravity (m/s^2)", &solver_.gravity.y, -20.0f, 0.0f, "%.2f");
		ImGui::SliderFloat("mouse stiffness", &k_mouse_, 0.0f, 1.0f, "%.2f");
	}

private:
	// the defaults of OpenCloth_PositionBasedDynamics
	int iterations_ = 10;
	int substeps_ = 1;
	float k_stretch_ = 1.0f;
	float k_bend_ = 0.5f;
	float k_mouse_ = 0.5f;		// fraction of the distance to the mouse closed per step
	opencloth::PbdSolver solver_;
};

}	// namespace

std::unique_ptr<Method> MakePbd() { return std::unique_ptr<Method>(new Pbd()); }
