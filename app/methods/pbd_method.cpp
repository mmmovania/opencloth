// Last modified: 21 December 2026
// app/methods/pbd_method.cpp: position based dynamics (Mueller et al. 2007), as in
// the OpenCloth_PositionBasedDynamics demo: predict positions, then move them
// to satisfy distance and bending constraints a number of times, and take the
// velocities from the change.
//
// PBD + self-collision (#49) adds opencloth::SelfCollision to each substep:
// between the positions at its start and the predicted ones, the vertex-
// triangle and edge-edge contacts (CCD) are pushed apart, and what still
// passes through the cloth goes back to its start, so the cloth never passes
// through itself (test_stability checks it).
#include "methods.h"
#include "real_slider.h"
#include "../cloth_method.h"
#include "../renderer.h"

#include "opencloth/ccd.h"
#include "opencloth/pbd.h"
#include <imgui.h>

#include <algorithm>
#include <chrono>
#include <memory>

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
		AdvanceWind(dt);
		for (int s = 0; s < substeps_; s++) {
			solver_.Predict(p, h, WindForces());
			solver_.Project(p, mouse, ground_);
			// the ellipsoid's (and the still shape's) contacts, positions only: PBD takes the velocities from
			// the positions in Finish(), so a particle pushed out slides along the
			// surface ("stop" and the friction do not apply). The ground is one of
			// Project()'s constraints, so its contacts are already met.
			const opencloth::Points start{ p.x.data(), p.y.data(), p.z.data() };
			for (const opencloth::Contact& c : SceneContacts(opencloth::Points{ q.x.data(), q.y.data(), q.z.data() }, &start))
				opencloth::ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
			HoldStep(opencloth::Real(s + 1) * h, q);		// a contact scene's held particles
			AfterProject();
			solver_.Finish(p, h);
		}
	}

protected:
	bool HoldsInSteps() const override { return true; }
	// between projecting and Finish(): the predicted positions may still move
	virtual void AfterProject() {}

	void InitSolver() override {
		solver_.iterations = iterations_;
		solver_.Init(cloth_, k_stretch_, SceneBending(k_bend_));
	}

	// the constraints' stiffness per iteration, after a change of a stiffness
	// or of the number of iterations (their rest lengths stay)
	void UpdateStiffness() {
		solver_.iterations = iterations_;
		const opencloth::Real ks = opencloth::IterationStiffness(k_stretch_, iterations_);
		const opencloth::Real kb = opencloth::IterationStiffness(SceneBending(k_bend_), iterations_);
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

	// the defaults of OpenCloth_PositionBasedDynamics
	int iterations_ = 10;
	int substeps_ = 1;
	float k_stretch_ = 1.0f;
	float k_bend_ = 0.5f;
	float k_mouse_ = 0.5f;		// fraction of the distance to the mouse closed per step
	opencloth::PbdSolver solver_;
};

class PbdSelfCollision : public Pbd {
public:
	const char* Name() const override { return "PBD + self-collision"; }
	const char* Description() const override {
		return "Position based dynamics with self-collision: continuous collision detection between the start and the end of "
		       "each substep, contacts pushed apart, a fail-safe for what still crosses. The cloth never passes through itself.";
	}

	// the cloth, and the BVH over its triangles if it is shown: the boxes of
	// one level of the tree (or the leaves, the triangles' own boxes)
	void Render(Renderer& renderer, const Camera& camera) override {
		Pbd::Render(renderer, camera);
		const auto* bvh = dynamic_cast<const opencloth::BvhBroadPhase*>(&self_.broad_phase());
		if (!show_bvh_ || !bvh)
			return;
		lines_.clear();
		const opencloth::Bvh& tree = bvh->triangle_tree();
		tree.ForEachNode([&](const opencloth::Box& b, int depth, bool leaf) {
			if (depth == bvh_level_ || (leaf && depth < bvh_level_))
				opencloth::AppendBoxLines(b, lines_);
		});
		// from cool (the root) to warm (the leaves)
		const float t = tree.depth() > 0 ? float(bvh_level_) / float(tree.depth()) : 0.0f;
		renderer.Lines(lines_.data(), lines_.size() / 3, glm::vec4(0.3f + 0.7f * t, 0.9f - 0.4f * t, 1.0f - 0.8f * t, 1.0f));
	}

protected:
	void AfterProject() override {
		if (!enabled_)
			return;
		opencloth::ParticleData& p = cloth_.particles;
		opencloth::Vec3Array& q = solver_.predicted;
		const auto t0 = std::chrono::steady_clock::now();
		stats_ = self_.Resolve(opencloth::Points{ p.x.data(), p.y.data(), p.z.data() }, q.x.data(), q.y.data(), q.z.data(),
		                       p.inv_mass.data());
		ms_ = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
	}

	void InitSolver() override {
		Pbd::InitSolver();
		if (EnteredContactScene()) enabled_ = true;
		CreateSelfCollision();
	}
	void CreateSelfCollision() {
		const float spacing = Spacing();
		std::unique_ptr<opencloth::BroadPhase> broad;
		if (broad_phase_ == 1)
			broad.reset(new opencloth::HashBroadPhase(2 * spacing));		// cells of twice the spacing, as the 0.1 demo
		self_.Init(cloth_, std::move(broad));
		self_.thickness = thickness_;
		self_.passes = passes_;
		self_.max_correction = 0.5f * spacing;
	}

	void DrawSolverUI() override {
		Pbd::DrawSolverUI();
		ImGui::Separator();
		ImGui::Checkbox("self-collision", &enabled_);
		if (ImGui::SliderFloat("thickness (m)", &thickness_, 0.001f, 0.05f, "%.3f", ImGuiSliderFlags_Logarithmic))
			self_.thickness = thickness_;
		if (ImGui::SliderInt("resolve passes", &passes_, 1, 20))
			self_.passes = passes_;
		const char* broad[2] = { "BVH (refitted)", "spatial hash" };
		if (ImGui::Combo("broad phase", &broad_phase_, broad, 2))
			CreateSelfCollision();
		ImGui::Text("contacts %zu, passes %d, frozen %zu", stats_.contacts, stats_.passes, stats_.frozen);
		const auto* bvh = dynamic_cast<const opencloth::BvhBroadPhase*>(&self_.broad_phase());
		if (bvh) {
			const int depth = bvh->triangle_tree().depth();
			ImGui::Checkbox("show BVH", &show_bvh_);
			if (show_bvh_) {
				ImGui::SameLine();
				ImGui::SetNextItemWidth(120);
				ImGui::SliderInt("level", &bvh_level_, 0, depth);
				ImGui::TextDisabled("%zu nodes, depth %d; level %d: %d box(es) at most", bvh->triangle_tree().num_nodes(), depth,
				                    bvh_level_, 1 << std::min(bvh_level_, 30));
			}
		}
		ImGui::Text("self-collision: %.2f ms per substep", ms_);
	}

private:
	opencloth::SelfCollision self_;
	opencloth::SelfCollisionStats stats_;
	bool enabled_ = true;
	float thickness_ = 0.01f;
	int passes_ = 2;
	int broad_phase_ = 0;
	double ms_ = 0;
	bool show_bvh_ = false;
	int bvh_level_ = 3;
	std::vector<float> lines_;
};

}	// namespace

std::unique_ptr<Method> MakePbd() { return std::unique_ptr<Method>(new Pbd()); }
std::unique_ptr<Method> MakePbdSelfCollision() { return std::unique_ptr<Method>(new PbdSelfCollision()); }
