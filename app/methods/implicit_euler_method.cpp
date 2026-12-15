// Last modified: 15 December 2026
// app/methods/implicit_euler_method.cpp: the mass-spring cloth with implicit
// (backward) Euler after Baraff and Witkin, as in the OpenCloth_ImplicitEuler
// demo: one linear solve (conjugate gradients) per step, stable at the full
// 1/60 s step.
#include "methods.h"
#include "mass_spring_ui.h"
#include "../cloth_method.h"

#include "opencloth/mass_spring.h"

namespace {

class ImplicitEulerMethod : public ClothMethod {
public:
	const char* Name() const override { return "Implicit Euler"; }
	const char* Description() const override {
		return "Mass-spring cloth, backward Euler (Baraff & Witkin), conjugate gradients; stable at large steps.";
	}

	void Step(opencloth::Real dt) override {
		opencloth::ParticleData& p = cloth_.particles;
		opencloth::MouseDrag mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.spring = mouse_spring_;
		const opencloth::Real h = dt / opencloth::Real(substeps_);
		for (int s = 0; s < substeps_; s++) {
			opencloth::ComputeForces(p, springs_, forces_, mouse, f_);
			solver_.Step(p, springs_, f_, mouse, h);
			CollideScene(p.x.data(), p.y.data(), p.z.data(), [&](std::size_t i) { Contact(i); });
			if (strain_limit_)
				opencloth::LimitStrain(p, springs_, h, max_stretch_);
		}
	}

protected:
	void InitSolver() override {
		springs_ = opencloth::MakeSprings(cloth_, stiffness_);
		f_.resize(cloth_.particles.size());
	}

	void DrawSolverUI() override {
		ImGui::SliderInt("substeps", &substeps_, 1, 20);
		ImGui::SliderInt("CG iterations (max)", &solver_.max_iterations, 1, 200);
		SliderReal("CG tolerance", &solver_.tolerance, 1e-5f, 0.1f, "%.5f", ImGuiSliderFlags_Logarithmic);
		if (SpringSliders(stiffness_))
			springs_ = opencloth::MakeSprings(cloth_, stiffness_);
		ForceSliders(forces_);
		StrainSliders(strain_limit_, max_stretch_);
		MouseSliders(mouse_spring_);
	}

private:
	// the defaults of OpenCloth_ImplicitEuler: no air drag, the springs' damping
	// does the work. Except: 2 substeps, not one step a frame, which lets the
	// falling cloth land 0.15 m deep in the ellipsoid and gain energy when it is
	// pushed out (test_stability)
	int substeps_ = 2;
	opencloth::SpringStiffness stiffness_ = [] {
		opencloth::SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = -2.0f;
		return k;
	}();
	opencloth::ForceParams forces_;
	opencloth::MouseSpring mouse_spring_;
	bool strain_limit_ = true;
	float max_stretch_ = 1.1f;

	opencloth::ImplicitEuler solver_;
	std::vector<opencloth::Spring> springs_;
	opencloth::Vec3Array f_;
};

}	// namespace

std::unique_ptr<Method> MakeImplicitEuler() { return std::unique_ptr<Method>(new ImplicitEulerMethod()); }
