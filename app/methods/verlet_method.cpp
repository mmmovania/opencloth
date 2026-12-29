// Last modified: 29 December 2026
// app/methods/verlet_method.cpp: the mass-spring cloth with position Verlet
// integration, as in the OpenCloth_Verlet demo. Verlet keeps the previous
// positions instead of velocities: x_new = x + (x - x_last) + dt^2/m f.
// "auto substeps" (on by default) raises the substeps to
// opencloth::VerletStableStep: with 24, a cloth of more than about 40 quads
// per side is unstable (at 58 it needs 47); strain limiting keeps it from
// flying apart, but it never settles.
// With OGC's contact model (#96) the self-contacts are forces, capped for
// the explicit step (OgcContactEnergy::AddExplicit), within OGC's
// displacement bounds.
#include "methods.h"
#include "mass_spring_ui.h"
#include "../cloth_method.h"

#include "opencloth/grid_spring_verlet.h"		// VerletStableStep
#include "opencloth/mass_spring.h"

namespace {

class Verlet : public ClothMethod {
public:
	const char* Name() const override { return "Verlet"; }
	const char* Description() const override {
		return "Mass-spring cloth, position Verlet: the velocity is in x - x_last.";
	}

	void Step(opencloth::Real dt) override {
		opencloth::ParticleData& p = cloth_.particles;
		opencloth::MouseDrag mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.spring = mouse_spring_;
		FollowRates();
		const int substeps = EffectiveSubsteps(auto_substeps_, substeps_, required_);
		AdvanceWind(dt);
		const opencloth::Real h = dt / opencloth::Real(substeps);
		h_ = h;
		for (int s = 0; s < substeps; s++) {
			const opencloth::OgcContactEnergy* contacts = SubstepStart(h, &x_last_);		// the self-contacts as forces (#96), or none
			opencloth::VerletVelocities(p, x_last_, h, v_);
			forces_.external = WindForces(&v_);
			opencloth::ComputeForces(p, v_, springs_, forces_, mouse, f_);
			AddContactForces(contacts, h, &v_, f_);
			opencloth::IntegrateVerlet(p, x_last_, f_, h);
			CollideSceneVerlet(x_last_, opencloth::Real(s + 1) * h, h);
			if (strain_limit_)
				opencloth::LimitStrainPositions(p, springs_, max_stretch_);
			CollideSelf(h, &x_last_);
		}
	}

protected:
	int SelfContactsInSolver() const override { return kAsForces; }		// OGC's forces, capped (#96)
	void InitSolver() override {
		UpdateSprings();
		const opencloth::ParticleData& p = cloth_.particles;
		x_last_.x = p.x; x_last_.y = p.y; x_last_.z = p.z;	// at rest
		f_.resize(p.size());
		v_.resize(p.size());
	}

	void MovePinned(int i, const opencloth::Vec3& p) override {
		ClothMethod::MovePinned(i, p);
		x_last_.set(i, p.x, p.y, p.z);
	}

	// the collision pass moved the positions by delta over the step: Verlet's
	// velocity over its substep h is (x - x_last) / h, so x_last moves by
	// delta (1 - h / dt) for the velocity to change by delta / dt, as the
	// other methods' do
	void ApplyCorrection(const opencloth::Vec3Array& delta, opencloth::Real dt) override {
		opencloth::ParticleData& p = cloth_.particles;
		const opencloth::Real keep = opencloth::Real(1.0) - h_ / dt;
		for (std::size_t i = 0; i < p.size(); i++) {
			p.x[i] += delta.x[i]; p.y[i] += delta.y[i]; p.z[i] += delta.z[i];
			x_last_.x[i] += keep * delta.x[i]; x_last_.y[i] += keep * delta.y[i]; x_last_.z[i] += keep * delta.z[i];
		}
	}

	void DrawSolverUI() override {
		ImGui::SliderInt("substeps", &substeps_, 1, 200);
		AutoSubstepsUI(auto_substeps_, substeps_, required_);
		if (SpringSliders(stiffness_))
			UpdateSprings();
		ForceSliders(forces_);
		StrainSliders(strain_limit_, max_stretch_);
		MouseSliders(mouse_spring_);
	}

	// the springs, and the substeps they need (their rates followed as the
	// cloth folds: opencloth::SpringRateFollower)
	void UpdateSprings() {
		springs_ = opencloth::MakeSprings(cloth_, SceneSprings(stiffness_));
		required_ = RequiredSubsteps(double(opencloth::VerletStableStep(follower_.Start(cloth_.particles, springs_))));
	}
	void FollowRates() {
		if (follower_.Tick())
			required_ = RequiredSubsteps(double(opencloth::VerletStableStep(follower_.Update(cloth_.particles, springs_))));
	}

private:
	// the defaults of OpenCloth_Verlet
	int substeps_ = 24;
	bool auto_substeps_ = true;
	int required_ = 1;
	opencloth::SpringRateFollower follower_;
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
	opencloth::Real h_ = opencloth::Real(1.0) / opencloth::Real(60.0);		// the last substep
};

}	// namespace

std::unique_ptr<Method> MakeVerlet() { return std::unique_ptr<Method>(new Verlet()); }
