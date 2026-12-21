// Last modified: 21 December 2026
// app/methods/vbd_method.cpp: vertex block descent (opencloth/vbd.h, #32),
// after Chen, Liu, Yang and Yuksel (SIGGRAPH 2024): implicit Euler's step as
// the minimum of the incremental potential, found one particle at a time by
// a Newton step on its own 3 x 3 block, the particles coloured so that those
// of a colour do not depend on each other. The cloth is the mass-spring
// methods' springs, or StVK triangles (the soft body: StVK tetrahedra) with
// the bending springs; the obstacles are penalty energies with friction.
// Display > Vertex colours (VBD) shows the colours.
//
// "AVBD" is the same solver with 'augmented' on (Giles, Diaz and Yuksel,
// SIGGRAPH 2025, #62): the structural and shear springs hard (an
// inextensible cloth, a checkbox), the others ramped up to their ks, and the
// obstacles' contacts hard with a friction cone; 20 substeps of 2 iterations.
#include "methods.h"
#include "mass_spring_ui.h"
#include "real_slider.h"
#include "../cloth_method.h"
#include "../renderer.h"

#include "opencloth/ccd.h"
#include "opencloth/vbd.h"
#include <imgui.h>

#include <algorithm>
#include <chrono>
#include <cmath>

namespace {

class Vbd : public ClothMethod {
public:
	explicit Vbd(bool augmented) : augmented_(augmented) {
		solver_.augmented = augmented;
		if (augmented) substeps_ = 20;
	}
	const char* Name() const override { return augmented_ ? "AVBD" : "VBD"; }
	const char* Description() const override {
		if (augmented_)
			return "Augmented vertex block descent (Giles et al. 2025): VBD with an augmented Lagrangian, so that springs can be hard "
			       "(an inextensible cloth), stiff springs converge, and contacts are hard with Coulomb friction.";
		return "Vertex block descent (Chen et al. 2024): implicit Euler's step as the minimum of the incremental potential, "
		       "one particle at a time by a Newton step on its 3 x 3 block, the particles coloured to be independent.";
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
			solver_.Predict(p, h, WindForces());
			// the obstacles' contacts where the particles would go without
			// the elastic forces (y), as penalty energies in the solve
			const opencloth::Points start{ p.x.data(), p.y.data(), p.z.data() };
			const opencloth::Vec3Array& y = solver_.Inertia();
			solver_.contacts = SceneContacts(opencloth::Points{ y.x.data(), y.y.data(), y.z.data() }, &start);
			solver_.Solve(p, mouse, h);
			// what is still inside goes onto the surface, found where it is now
			for (const opencloth::Contact& c : SceneContacts(opencloth::Points{ q.x.data(), q.y.data(), q.z.data() }, &start))
				opencloth::ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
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
		const float spacing = Spacing();
		self_.Init(cloth_);
		self_.thickness = thickness_;
		self_.passes = passes_;
		self_.max_correction = 0.5f * spacing;
	}

	// the energies, from the rest shape (the cloth as it was made); keeps the
	// positions
	void Build() {
		opencloth::Cloth rest = cloth_;
		rest.particles = rest_;
		solver_.Clear();
		if (material_ == 0) {
			solver_.AddSprings(opencloth::MakeSprings(rest, SceneSprings(stiffness_)));
			// AVBD: the edges' springs (structural and shear; the soft body's
			// tetrahedra's edges) hard, the bending springs ramped
			if (augmented_ && inextensible_)
				for (std::size_t e = 0; e < cloth_.num_edges(); e++) solver_.springs[e].hard = true;
		} else if (SoftBody()) {
			solver_.AddTets(rest, opencloth::LameFromYoung(body_.young, body_.poisson), body_.beta);
		} else {
			solver_.AddTriangles(rest, opencloth::MembraneLameFromYoung(cloth_material_.young, cloth_material_.poisson), cloth_material_.beta);
			// the bending springs only
			opencloth::SpringStiffness k;
			k.ks_struct = k.ks_shear = 0;
			k.ks_bend = SceneBending(ks_bend_);
			k.kd_bend = -cloth_material_.beta * k.ks_bend;
			std::vector<opencloth::Spring> bend;
			for (const opencloth::Spring& s : opencloth::MakeSprings(rest, k))
				if (s.ks > 0) bend.push_back(s);
			solver_.AddSprings(bend);
		}
		solver_.Build(cloth_.particles.size());
	}

	// the largest stretch of the cloth's edges (the soft body's: its
	// tetrahedra's), (l - rest) / rest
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
		const char* materials[] = { "mass-spring (the springs)", "StVK (triangles or tetrahedra)" };
		rebuild |= ImGui::Combo("material", &material_, materials, 2);
		ImGui::SliderInt("substeps", &substeps_, 1, 50);
		ImGui::SliderInt("iterations", &iterations_, 1, 100);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Per substep: sweeps over the colours. Cut short, a step is still stable.");
		if (augmented_) {
			if (material_ == 0) {
				rebuild |= ImGui::Checkbox("inextensible (hard structural and shear springs)", &inextensible_);
				if (ImGui::IsItemHovered())
					ImGui::SetTooltip("Each a hard constraint l <= rest: no stretch at all, whatever ks; the bending springs stay springs.");
			}
			SliderReal("alpha (error left)", &solver_.avbd.alpha, 0.0f, 1.0f, "%.2f");
			if (ImGui::IsItemHovered()) ImGui::SetTooltip("The part of a hard constraint's error at the start of a step left for later.");
			SliderReal("beta (k ramp, N/m per m)", &solver_.avbd.beta, 1.0f, 1e6f, "%.3g", ImGuiSliderFlags_Logarithmic);
			SliderReal("gamma (warm start)", &solver_.avbd.gamma, 0.5f, 1.0f, "%.3f");
			SliderReal("k start (x m/h^2)", &solver_.avbd.k_start, 0.01f, 100.0f, "%.3g", ImGuiSliderFlags_Logarithmic);
		} else {
			SliderReal("Chebyshev rho", &solver_.rho, 0.0f, 0.99f, "%.2f");
			if (ImGui::IsItemHovered())
				ImGui::SetTooltip("The acceleration's estimate of the spectral radius (0: off). It gets nearer the minimum in the same iterations,\n"
				                  "but with a few iterations a step it overshoots and the cloth gains energy.");
		}
		const char* inits[] = { "previous position", "inertia", "inertia + acceleration", "adaptive" };
		int init = int(solver_.init);
		if (ImGui::Combo("initial guess", &init, inits, 4))
			solver_.init = opencloth::VbdInit(init);
		ImGui::Checkbox("Hessian blocks made positive semidefinite", &solver_.project_hessians);
		ImGui::Separator();
		if (material_ == 0) {
			rebuild |= SpringSliders(stiffness_);
			ImGui::TextDisabled("Rayleigh damping of each spring: beta = -kd/ks (s).");
		} else if (SoftBody()) {
			rebuild |= ImGui::SliderFloat("Young's modulus (Pa)", &body_.young, 1e3f, 1e7f, "%.3g", ImGuiSliderFlags_Logarithmic);
			rebuild |= ImGui::SliderFloat("Poisson's ratio", &body_.poisson, 0.0f, 0.49f, "%.2f");
			rebuild |= ImGui::SliderFloat("Rayleigh damping beta (s)", &body_.beta, 0.0f, 0.05f, "%.4f");
		} else {
			rebuild |= ImGui::SliderFloat("Young's modulus x thickness (N/m)", &cloth_material_.young, 10.0f, 1e5f, "%.3g",
			                              ImGuiSliderFlags_Logarithmic);
			rebuild |= ImGui::SliderFloat("Poisson's ratio", &cloth_material_.poisson, 0.0f, 0.49f, "%.2f");
			rebuild |= ImGui::SliderFloat("Rayleigh damping beta (s)", &cloth_material_.beta, 0.0f, 0.05f, "%.4f");
			rebuild |= ImGui::SliderFloat("ks bend (N/m)", &ks_bend_, 10.0f, 5000.0f, "%.0f", ImGuiSliderFlags_Logarithmic);
		}
		if (rebuild)
			Build();
		if (augmented_) {
			ImGui::TextDisabled("Contacts: hard, with the Coulomb friction cone.");
		} else {
			SliderReal("contact stiffness (N/m)", &solver_.contact_stiffness, 1e3f, 1e7f, "%.3g", ImGuiSliderFlags_Logarithmic);
			SliderReal("friction eps_v (m/s)", &solver_.friction_epsilon, 0.001f, 1.0f, "%.3f", ImGuiSliderFlags_Logarithmic);
			if (ImGui::IsItemHovered())
				ImGui::SetTooltip("Sliding slower than this is (smoothly) held by static friction.");
		}
		SliderReal("gravity (m/s^2)", &solver_.gravity.y, -20.0f, 0.0f, "%.2f");
		MouseSliders(mouse_spring_);
		ImGui::Text("%d colours; largest stretch: %.2f %%", solver_.NumColours(), double(stretch_) * 100.0);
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

	void DrawDisplayUI() override {
		ImGui::SeparatorText("Vertex colours (VBD)");
		ImGui::Checkbox("show the colours", &show_colours_);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("The particles of one colour share no spring or element: VBD moves them independently.");
	}

	bool DrawElements(Renderer& renderer, const std::vector<float>& xyz) override {
		if (!show_colours_)
			return false;
		const std::vector<int>& colour = solver_.Colour();
		if (colour.size() * 3 != xyz.size())
			return false;
		auto rgb = [&](int c, float* out) {
			// well apart on the hue circle (golden angle)
			const float hue = std::fmod(0.61803398875f * float(c), 1.0f) * 6.0f;
			const float x = 1.0f - std::fabs(std::fmod(hue, 2.0f) - 1.0f);
			const int sector = int(hue);
			const float r[6] = { 1, x, 0, 0, x, 1 }, g[6] = { x, 1, 1, x, 0, 0 }, b[6] = { 0, 0, x, 1, 1, x };
			out[0] = 0.15f + 0.8f * r[sector]; out[1] = 0.15f + 0.8f * g[sector]; out[2] = 0.15f + 0.8f * b[sector];
		};
		// each particle's cell of the surface in its colour: every triangle cut
		// into three, a corner's part bounded by the midpoints of its two
		// edges and the centre
		tri_xyz_.clear(); tri_nrm_.clear(); tri_rgb_.clear();
		auto at = [&](std::uint32_t i) { return glm::vec3(xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]); };
		for (std::size_t t = 0; t < cloth_.num_triangles(); t++) {
			const std::uint32_t* v = &cloth_.triangles[3 * t];
			const glm::vec3 x[3] = { at(v[0]), at(v[1]), at(v[2]) };
			const glm::vec3 nrm = glm::cross(x[1] - x[0], x[2] - x[0]), centre = (x[0] + x[1] + x[2]) / 3.0f;
			for (int k = 0; k < 3; k++) {
				const glm::vec3 a = x[k], ab = 0.5f * (x[k] + x[(k + 1) % 3]), ac = 0.5f * (x[k] + x[(k + 2) % 3]);
				float c[3];
				rgb(colour[v[k]], c);
				for (const glm::vec3& q : { a, ab, centre, a, centre, ac }) {
					tri_xyz_.insert(tri_xyz_.end(), { q.x, q.y, q.z });
					tri_nrm_.insert(tri_nrm_.end(), { nrm.x, nrm.y, nrm.z });
					tri_rgb_.insert(tri_rgb_.end(), { c[0], c[1], c[2] });
				}
			}
		}
		renderer.ColoredTriangles(tri_xyz_.data(), tri_nrm_.data(), tri_rgb_.data(), tri_xyz_.size() / 3);
		return true;
	}

private:
	// 10 substeps of 2 iterations, no Chebyshev acceleration; the springs of Verlet
	// (ks 500/500/600, kd -0.25), as XPBD's
	int substeps_ = 10, iterations_ = 2;
	int material_ = 0;
	opencloth::SpringStiffness stiffness_ = [] {
		opencloth::SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = -0.25f;
		return k;
	}();
	struct Material {
		float young, poisson, beta;
	};
	// a membrane of 1000 N/m, about as stiff as the springs (as corotated
	// FEM's cloth); the soft body's foam
	Material cloth_material_ = { 1000.0f, 0.3f, 0.0005f };
	Material body_ = { 3e4f, 0.33f, 0.002f };
	float ks_bend_ = 600.0f;
	opencloth::MouseSpring mouse_spring_;
	opencloth::VbdSolver solver_;
	opencloth::ParticleData rest_;
	opencloth::Real stretch_ = 0;

	bool self_collision_ = false;
	float thickness_ = 0.01f;
	int passes_ = 2;
	opencloth::SelfCollision self_;
	opencloth::SelfCollisionStats stats_;
	double self_ms_ = 0;

	bool show_colours_ = false;
	std::vector<float> tri_xyz_, tri_nrm_, tri_rgb_;

	bool augmented_ = false;
	bool inextensible_ = true;		// AVBD: the edges' springs hard
};

}	// namespace

std::unique_ptr<Method> MakeVbd() { return std::unique_ptr<Method>(new Vbd(false)); }
std::unique_ptr<Method> MakeAvbd() { return std::unique_ptr<Method>(new Vbd(true)); }
