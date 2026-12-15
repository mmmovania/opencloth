// Last modified: 15 December 2026
// app/methods/explicit_euler_method.cpp: the mass-spring cloth with explicit Euler,
// midpoint (RK2) or Runge-Kutta (RK4) integration, as in the
// OpenCloth_ExplicitEuler demo. Explicit methods need small steps, so each
// 1/60 s step is split into substeps.
#include "methods.h"
#include "mass_spring_ui.h"
#include "../cloth_method.h"

#include "opencloth/mass_spring.h"

namespace {

class ExplicitEuler : public ClothMethod {
public:
	const char* Name() const override { return "Explicit Euler"; }
	const char* Description() const override {
		return "Mass-spring cloth, explicit (forward) Euler, midpoint or RK4, in small substeps.";
	}

	void Step(float dt) override {
		opencloth::ParticleData& p = cloth_.particles;
		opencloth::MouseDrag mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.spring = mouse_spring_;
		const float h = dt / float(substeps_);
		auto compute_forces = [&]() { opencloth::ComputeForces(p, springs_, forces_, mouse, f_); };
		for (int s = 0; s < substeps_; s++) {
			compute_forces();
			if (integrator_ == 0)
				opencloth::IntegrateExplicitEuler(p, f_, h);
			else if (integrator_ == 1)
				opencloth::IntegrateMidpoint(p, f_, h, compute_forces);
			else
				opencloth::IntegrateRK4(p, f_, h, compute_forces);
			CollideScene(p.x.data(), p.y.data(), p.z.data(),
			             [&](std::size_t i) { p.vx[i] = p.vy[i] = p.vz[i] = 0; });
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
		const char* integrators[] = { "explicit Euler", "midpoint (RK2)", "Runge-Kutta (RK4)" };
		ImGui::Combo("integrator", &integrator_, integrators, 3);
		ImGui::SliderInt("substeps", &substeps_, 1, 200);
		if (SpringSliders(stiffness_))
			springs_ = opencloth::MakeSprings(cloth_, stiffness_);
		ForceSliders(forces_);
		StrainSliders(strain_limit_, max_stretch_);
		MouseSliders(mouse_spring_);
	}

private:
	// the defaults of OpenCloth_ExplicitEuler
	int integrator_ = 0;
	int substeps_ = 48;
	opencloth::SpringStiffness stiffness_;	// 500/-1, 500/-1, 600/-1
	opencloth::ForceParams forces_ = [] { opencloth::ForceParams f; f.damping = -1.25f; return f; }();
	opencloth::MouseSpring mouse_spring_;
	bool strain_limit_ = true;
	float max_stretch_ = 1.1f;

	std::vector<opencloth::Spring> springs_;
	opencloth::Vec3Array f_;
};

}	// namespace

std::unique_ptr<Method> MakeExplicitEuler() { return std::unique_ptr<Method>(new ExplicitEuler()); }
