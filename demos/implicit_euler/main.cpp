// Last modified: 15 December 2026
// demos/implicit_euler: a mass-spring cloth stepped with implicit (backward)
// Euler, on opencloth_core. The cloth hangs from two corners and falls onto
// an ellipsoid; drag it with the left mouse button.
//
// Implicit Euler uses the forces at the end of the step. Linearised once, a
// step is the linear system (Baraff and Witkin 1998)
//     (M - h D - h^2 K) v_new = M v + h f - h D v
// solved with conjugate gradients. It stays stable with large steps (two
// substeps per 1/60 s here) at the price of damping the motion.
#include "../common/viewer.h"

#include "opencloth/mass_spring.h"
#include "opencloth/stepping.h"

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: implicit Euler", argc, argv))
		return 1;

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the springs of the 0.1 demo: ks 500/500/600, damping -2. No air drag:
	// the method damps enough by itself.
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = -2.0f;
	const std::vector<Spring> springs = MakeSprings(cloth, k);
	const ForceParams params;
	Vec3Array f;
	f.resize(p.size());
	ImplicitEuler solver;			// keeps the solver's buffers between steps

	const int substeps = 2;
	const float friction = 0.2f;
	FixedTimeStep stepper(1.0f / 60.0f, 5);

	while (viewer.NextFrame()) {
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);
		MouseDrag mouse;
		if (drag.index != -1 && p.inv_mass[drag.index] > 0) {
			mouse.index = drag.index;
			mouse.target = drag.target;
		}

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep()) {
			const float h = stepper.step / substeps;
			for (int s = 0; s < substeps; s++) {
				// the forces of the current state, then the new velocities and
				// positions (x += h v_new)
				ComputeForces(p, springs, params, mouse, f);
				solver.Step(p, springs, f, mouse, h);
				CollideGround(ground, p.x.data(), p.y.data(), p.z.data(), nullptr, nullptr, nullptr,
				              p.size(), [](std::size_t) {});
				CollideEllipsoid(ellipsoid, p.x.data(), p.y.data(), p.z.data(), p.size(), [&](std::size_t i) {
					const Vec3 x(p.x[i], p.y[i], p.z[i]);
					const Vec3 v = ContactVelocity(Vec3(p.vx[i], p.vy[i], p.vz[i]), ellipsoid.Normal(x), friction);
					p.set_velocity(i, v.x, v.y, v.z);
				});
				LimitStrain(p, springs, h, 1.1f);
			}
		}

		viewer.Draw(cloth, ellipsoid);
	}
	return 0;
}
