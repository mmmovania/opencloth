// Last modified: 22 December 2026
// app/methods/ipc_method.cpp: incremental potential contact (opencloth/ipc.h,
// #66), after Li et al., "Incremental Potential Contact" (SIGGRAPH 2020) and
// C-IPC (2021): implicit Euler's step as the minimum of the incremental
// potential with a barrier on every contact, by Newton's method and a line
// search that never lets two pieces of cloth meet. The cloth is the springs'
// (as the mass-spring methods' and XPBD's); its contacts with itself, the
// ground, the contact scenes' spheres and funnel, the 0.1 scene's ellipsoid
// and still table are the barrier's (the torus, a distance field, is
// pushed out after the step).
// Lagged friction with the obstacles (the scene's) and between the layers.
// The cloth only.
#include "methods.h"
#include "mass_spring_ui.h"
#include "real_slider.h"
#include "../cloth_method.h"

#include "opencloth/ipc.h"
#include <imgui.h>

#include <algorithm>
#include <chrono>

namespace {

class Ipc : public ClothMethod {
public:
	const char* Name() const override { return "IPC"; }
	const char* Description() const override {
		return "Incremental potential contact (Li et al. 2020): implicit Euler's step as the minimum of the incremental potential "
		       "with a barrier on every contact, by Newton's method and a line search that never lets the cloth pass through itself.";
	}

	void Step(opencloth::Real dt) override {
		const auto t0 = std::chrono::steady_clock::now();
		opencloth::ParticleData& p = cloth_.particles;
		const opencloth::Real h = dt / opencloth::Real(substeps_);
		AdvanceWind(dt);
		// the obstacles the barrier keeps off: the ground and the contact scenes' spheres
		solver_.dhat = opencloth::Real(dhat_);
		solver_.ground = InContactScene() ? contact_scene_.ground.height : ground_.height;
		solver_.ground_friction = InContactScene() ? contact_scene_.ground.friction : ground_.friction;
		solver_.self_friction = opencloth::Real(self_friction_);
		solver_.spheres.clear();
		if (InContactScene() && contact_scene_.sphere) {
			opencloth::IpcSphere s;
			s.centre = contact_scene_.centre;
			s.radius = contact_scene_.radius + contact_scene_.offset;
			s.friction = contact_scene_.friction;
			solver_.spheres.push_back(s);
		}
		// the 0.1 scene's ellipsoid, and a mesh: the funnel, or the still table
		solver_.ellipsoids.clear();
		if (!InContactScene() && scene.ellipsoid) {
			opencloth::IpcEllipsoid e;
			e.inverse = ellipsoid_.inverse;
			e.radius = 1 + opencloth::Real(scene.margin);
			e.friction = opencloth::Real(scene.friction);
			solver_.ellipsoids.push_back(e);
		}
		if (InContactScene() && !contact_scene_.funnel.triangles.empty())
			solver_.SetMesh(&contact_scene_.funnel, contact_scene_.friction);
		else if (const opencloth::TriangleMesh* still = StillShapeMesh())
			solver_.SetMesh(still, opencloth::Real(scene.friction));
		else
			solver_.SetMesh(nullptr, 0);
		// what the barrier does not know (the torus, a distance field) is pushed out after the step
		const bool push_out = !InContactScene() && scene.shape == 2;
		newton_ = cg_ = 0;
		converged_ = true;
		for (int s = 0; s < substeps_; s++) {
			const opencloth::Real until = opencloth::Real(s + 1) * h;
			// the sphere's spin over the substep
			if (!solver_.spheres.empty())
				solver_.spheres[0].omega = opencloth::Vec3(0, contact_scene_.SphereSpin(scene_time_ + until - h / 2), 0);
			// the held particles where they are at the substep's end
			if (InContactScene())
				contact_scene_.HoldAt(scene_time_ + until, p.x.data(), p.y.data(), p.z.data());
			// the wind and the mouse's spring as external forces
			const opencloth::Vec3Array* wind = WindForces();
			const int m = MouseIndex();
			const opencloth::Vec3Array* external = wind;
			if (m >= 0) {
				forces_.resize(p.size());
				if (wind) forces_ = *wind;
				const opencloth::Vec3 x(p.x[std::size_t(m)], p.y[std::size_t(m)], p.z[std::size_t(m)]);
				const opencloth::Vec3 v(p.vx[std::size_t(m)], p.vy[std::size_t(m)], p.vz[std::size_t(m)]);
				const opencloth::Vec3 f = mouse_spring_.ks * (MouseTarget() - x) + mouse_spring_.kd * v;
				forces_.x[std::size_t(m)] += f.x; forces_.y[std::size_t(m)] += f.y; forces_.z[std::size_t(m)] += f.z;
				external = &forces_;
			}
			stats_ = solver_.Step(p, h, external);
			newton_ += stats_.newton;
			cg_ += stats_.cg;
			converged_ = converged_ && stats_.converged;
			if (push_out)
				CollideScene(until, h);
		}
		ms_ = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
	}

protected:
	bool CanSimulateSoftBody() const override { return false; }
	bool PositionBased() const override { return true; }
	// its contacts are its own: the collision pass is not run for it
	bool CanCollide() const override { return false; }

	void InitSolver() override { Build(); }

	void Build() {
		solver_.dhat = opencloth::Real(dhat_);
		solver_.kappa = opencloth::Real(kappa_);
		solver_.Init(cloth_, opencloth::MakeSprings(cloth_, SceneSprings(stiffness_)));
	}

	void DrawSolverUI() override {
		ImGui::SliderInt("substeps", &substeps_, 1, 20);
		bool rebuild = false;
		rebuild |= ImGui::SliderFloat("dhat (m)", &dhat_, 0.001f, 0.05f, "%.3f", ImGuiSliderFlags_Logarithmic);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("The barrier acts on contacts closer than this: the cloth rests about half of it apart.");
		SliderReal("thickness (m)", &solver_.thickness, 0.0f, 0.02f, "%.4f");
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("C-IPC's offset: two pieces of the cloth stay at least this far apart (the barrier beyond it). At most "
			                  "about 0.7 of the cloth's spacing less dhat.");
		rebuild |= ImGui::SliderFloat("kappa (0: auto)", &kappa_, 0.0f, 100.0f, "%.3f");
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("The barrier's stiffness; 0 sets it from the masses (ten times a particle's weight at dhat / 2).");
		ImGui::SliderFloat("friction between layers", &self_friction_, 0.0f, 1.0f, "%.2f");
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Lagged friction (IPC): each contact's normal force from the step's start; the obstacles' friction is "
			                  "the scene's.");
		SliderReal("friction stick speed (m/s)", &solver_.epsilon_v, 1e-5f, 1e-1f, "%.5f", ImGuiSliderFlags_Logarithmic);
		SliderReal("tolerance (m/s)", &solver_.tolerance, 1e-5f, 1e-1f, "%.5f", ImGuiSliderFlags_Logarithmic);
		ImGui::SliderInt("Newton iterations (max)", &solver_.max_newton, 1, 100);
		ImGui::SliderInt("CG iterations (max)", &solver_.max_cg, 10, 1000);
		ImGui::TextUnformatted("Springs: stiffness ks (N/m)");
		rebuild |= SliderReal("ks struct", &stiffness_.ks_struct, 1.0f, 5000.0f, "%.0f", ImGuiSliderFlags_Logarithmic);
		rebuild |= SliderReal("ks shear", &stiffness_.ks_shear, 1.0f, 5000.0f, "%.0f", ImGuiSliderFlags_Logarithmic);
		rebuild |= SliderReal("ks bend", &stiffness_.ks_bend, 1.0f, 5000.0f, "%.0f", ImGuiSliderFlags_Logarithmic);
		if (rebuild)
			Build();
		SliderReal("gravity (m/s^2)", &solver_.gravity.y, -20.0f, 0.0f, "%.2f");
		MouseSliders(mouse_spring_);
		ImGui::Separator();
		ImGui::Text("Newton iterations %d, CG iterations %d per frame%s", newton_, cg_, converged_ ? "" : " (not converged)");
		ImGui::Text("contacts %zu, closest %.2f mm, smallest step %.3f", stats_.contacts, double(stats_.min_distance) * 1000.0,
		            double(stats_.min_step));
		ImGui::Text("solver: %.2f ms per frame", ms_);
		ImGui::TextDisabled("The ground, the spheres, the ellipsoid, the funnel and the table are the barrier's; the torus is pushed out after the step.");
		ImGui::Separator();
	}

private:
	int substeps_ = 2;
	float dhat_ = 0.01f, kappa_ = 0.0f, self_friction_ = 0.3f;
	opencloth::SpringStiffness stiffness_;		// ks 500/500/600 N/m (the contact scenes soften shear and bending)
	opencloth::MouseSpring mouse_spring_;
	opencloth::IpcSolver solver_;
	opencloth::IpcStats stats_;
	opencloth::Vec3Array forces_;
	int newton_ = 0, cg_ = 0;
	bool converged_ = true;
	double ms_ = 0;
};

}	// namespace

std::unique_ptr<Method> MakeIpc() { return std::unique_ptr<Method>(new Ipc()); }
