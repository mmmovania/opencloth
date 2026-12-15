// Last modified: 15 December 2026
// app/methods/verlet_method.cpp: the mass-spring cloth with position Verlet
// integration, as in the OpenCloth_Verlet demo. Verlet keeps the previous
// positions instead of velocities: x_new = x + (x - x_last) + dt^2/m f.
#include "methods.h"
#include "mass_spring_ui.h"
#include "../cloth_method.h"

#include "opencloth/mass_spring.h"

namespace {

class Verlet : public ClothMethod {
public:
	const char* Name() const override { return "Verlet"; }
	const char* Description() const override {
		return "Mass-spring cloth, position Verlet: the velocity is in x - x_last.";
	}

	void Step(float dt) override {
		opencloth::ParticleData& p = cloth_.particles;
		opencloth::MouseDrag mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.spring = mouse_spring_;
		const float h = dt / float(substeps_);
		for (int s = 0; s < substeps_; s++) {
			opencloth::VerletVelocities(p, x_last_, h, v_);
			opencloth::ComputeForces(p, v_, springs_, forces_, mouse, f_);
			opencloth::IntegrateVerlet(p, x_last_, f_, h);
			CollideScene(p.x.data(), p.y.data(), p.z.data(), [&](std::size_t i) {
				x_last_.x[i] = p.x[i]; x_last_.y[i] = p.y[i]; x_last_.z[i] = p.z[i];	// stops it
			});
			if (strain_limit_)
				opencloth::LimitStrainPositions(p, springs_, max_stretch_);
		}
	}

protected:
	void InitSolver() override {
		springs_ = opencloth::MakeSprings(cloth_, stiffness_);
		const opencloth::ParticleData& p = cloth_.particles;
		x_last_.x = p.x; x_last_.y = p.y; x_last_.z = p.z;	// at rest
		f_.resize(p.size());
		v_.resize(p.size());
	}

	void MovePinned(int i, const opencloth::Vec3& p) override {
		ClothMethod::MovePinned(i, p);
		x_last_.set(i, p.x, p.y, p.z);
	}

	void DrawSolverUI() override {
		ImGui::SliderInt("substeps", &substeps_, 1, 200);
		if (SpringSliders(stiffness_))
			springs_ = opencloth::MakeSprings(cloth_, stiffness_);
		ForceSliders(forces_);
		StrainSliders(strain_limit_, max_stretch_);
		MouseSliders(mouse_spring_);
	}

private:
	// the defaults of OpenCloth_Verlet
	int substeps_ = 24;
	opencloth::SpringStiffness stiffness_ = [] {
		opencloth::SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = -0.25f;
		return k;
	}();
	opencloth::ForceParams forces_ = [] { opencloth::ForceParams f; f.damping = -1.25f; return f; }();
	opencloth::MouseSpring mouse_spring_;
	bool strain_limit_ = true;
	float max_stretch_ = 1.1f;

	std::vector<opencloth::Spring> springs_;
	opencloth::Vec3Array x_last_, v_, f_;
};

}	// namespace

std::unique_ptr<Method> MakeVerlet() { return std::unique_ptr<Method>(new Verlet()); }
