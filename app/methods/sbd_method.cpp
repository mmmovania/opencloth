// Last modified: 30 December 2026
// app/methods/sbd_method.cpp: strain based dynamics (opencloth/sbd.h, #61),
// after Mueller, Chentanez, Kim and Macklin (SCA 2014) and the author's Game
// Engine Gems 3 chapter: PBD whose constraints are the entries of each
// element's strain tensor, stretch along the warp and the weft, shear between
// them and the area (for the soft body: three stretches, three shears and the
// volume of each tetrahedron), each with its own stiffness. Bending, damping,
// the mouse and the contacts are PBD's.
#include "methods.h"
#include "real_slider.h"
#include "../cloth_method.h"

#include "opencloth/sbd.h"
#include <imgui.h>

namespace {

class Sbd : public ClothMethod {
public:
	const char* Name() const override { return "SBD"; }
	const char* Description() const override {
		return "Strain based dynamics (Mueller et al. 2014): PBD on the entries of each element's strain tensor, stretch along "
		       "the warp and the weft, shear and area (or volume), each with its own stiffness.";
	}

	void Step(opencloth::Real dt) override {
		opencloth::ParticleData& p = cloth_.particles;
		opencloth::PbdMouse mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.k_prime = opencloth::IterationStiffness(k_mouse_, solver_.iterations);
		const opencloth::Real h = dt / opencloth::Real(substeps_);
		opencloth::Vec3Array& q = solver_.predicted();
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
			solver_.Project(p, mouse, NoGround());		// the ground is the collision pass's, with its friction
			// the obstacles' contacts with Coulomb friction, the held particles,
			// and self-collision and CCD when they are on, as PBD's
			CollideStep(start, opencloth::Real(s + 1) * h, h, q);
			solver_.Finish(p, h);
		}
	}

protected:
	bool PositionBased() const override { return true; }
	int SelfContactsInSolver() const override { return kAsConstraints; }		// OGC's contacts as constraints (#96)
	void InitSolver() override {
		// the contact scenes: ten substeps and no velocity damping (#38), as PBD
		const bool was = scene_substeps_;
		SceneSubsteps(substeps_, scene_substeps_);
		if (was != scene_substeps_) solver_.pbd.velocity_damping = SceneVelocityDamping();
		solver_.iterations = iterations_;
		solver_.Init(cloth_, Stiffness());
	}

	opencloth::SbdStiffness Stiffness() const {
		opencloth::SbdStiffness k;
		k.stretch_u = k_[0]; k.stretch_v = k_[1]; k.stretch_w = k_[2];
		k.shear_uv = SceneShear(k_[3]); k.shear_uw = k_[4]; k.shear_vw = k_[5];
		k.area = k_[6];
		k.bend = SceneBending(k_[7]);
		return k;
	}

	void DrawSolverUI() override {
		bool changed = ImGui::SliderInt("iterations", &iterations_, 1, 100);
		ImGui::SliderInt("substeps", &substeps_, 1, 20);
		const bool body = SoftBody();
		ImGui::TextUnformatted(body ? "Stiffness per step (0..1): along x, y, z" : "Stiffness per step (0..1): u the warp (x), v the weft (z)");
		changed |= ImGui::SliderFloat(body ? "stretch x" : "stretch u (warp)", &k_[0], 0.0f, 1.0f, "%.3f");
		changed |= ImGui::SliderFloat(body ? "stretch y" : "stretch v (weft)", &k_[1], 0.0f, 1.0f, "%.3f");
		if (body) changed |= ImGui::SliderFloat("stretch z", &k_[2], 0.0f, 1.0f, "%.3f");
		changed |= ImGui::SliderFloat(body ? "shear xy" : "shear uv", &k_[3], 0.0f, 1.0f, "%.3f");
		if (body) {
			changed |= ImGui::SliderFloat("shear xz", &k_[4], 0.0f, 1.0f, "%.3f");
			changed |= ImGui::SliderFloat("shear yz", &k_[5], 0.0f, 1.0f, "%.3f");
		}
		changed |= ImGui::SliderFloat(body ? "volume" : "area", &k_[6], 0.0f, 1.0f, "%.3f");
		if (!body) changed |= ImGui::SliderFloat("bending", &k_[7], 0.0f, 1.0f, "%.3f");
		if (changed) {
			solver_.iterations = iterations_;
			solver_.SetStiffness(Stiffness());
		}
		ImGui::Checkbox("stretch |f_i| - 1 (else S_ii - 1)", &solver_.modified_stretch);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Mueller et al.'s modification: met in one projection. Off: the first form, as the Game Engine Gems 3 code.");
		ImGui::Checkbox("shear normalised (else S_ij)", &solver_.normalized_shear);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("The cosine of the angle between the material axes, so that shear does not fight stretch.");
		SliderReal("velocity damping", &solver_.pbd.velocity_damping, 0.9f, 1.0f, "%.3f");
		SliderReal("rigid-motion damping", &solver_.pbd.k_damp, 0.0f, 0.1f, "%.5f", ImGuiSliderFlags_Logarithmic);
		SliderReal("gravity (m/s^2)", &solver_.pbd.gravity.y, -20.0f, 0.0f, "%.2f");
		ImGui::SliderFloat("mouse stiffness", &k_mouse_, 0.0f, 1.0f, "%.2f");
		ImGui::TextDisabled("%d %s", int(solver_.elements.size()), body ? "tetrahedra" : "triangles");
	}

private:
	int iterations_ = 10, substeps_ = 1;
	bool scene_substeps_ = false;
	// stretch u, v, w; shear uv, uw, vw; area or volume; bending
	float k_[8] = { 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 0.0f, 0.5f };
	float k_mouse_ = 0.5f;
	opencloth::SbdSolver solver_;
};

}	// namespace

std::unique_ptr<Method> MakeSbd() { return std::unique_ptr<Method>(new Sbd()); }
