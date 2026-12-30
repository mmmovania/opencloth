// Last modified: 30 December 2026
// demos/implicit_euler: a mass-spring cloth stepped with implicit (backward)
// Euler, on opencloth_core. The cloth hangs from two corners and falls onto
// an ellipsoid; drag it with the left mouse button.
//
// It starts with Baraff and Witkin's figures (#97; opencloth/paper_scenes.h),
// drawn as the paper's, one implicit Euler step a frame: figure 1, a cloth
// falling on a round table, then P figure 2, a sheet held by two fixed
// particles falling on a cylinder, then P this scene. V the stretch colours,
// R restarts, the mouse drags.
//
// Implicit Euler uses the forces at the end of the step. Linearised once, a
// step is the linear system (Baraff and Witkin 1998)
//     (M - h D - h^2 K) v_new = M v + h f - h D v
// solved with conjugate gradients. It stays stable with large steps (two
// substeps per 1/60 s here) at the price of damping the motion.
#include "../common/paper_scene_view.h"
#include "../common/viewer.h"

#include "opencloth/contact.h"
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
	std::vector<Contact> contacts;		// the ground's and the ellipsoid's, each substep
	FixedTimeStep stepper(Real(1) / 60, 5);

	// Baraff and Witkin's figures first (P: the next, then this scene)
	PaperSceneRunner papers(viewer, { kBaraffTable, kBaraffCylinder });
	while (viewer.NextFrame()) {
		if (papers.Frame(viewer, "implicit Euler")) continue;		// a figure had the frame
		if (papers.Left()) cloth = DemoCloth();
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);
		MouseDrag mouse;
		if (drag.index != -1 && p.inv_mass[drag.index] > 0) {
			mouse.index = drag.index;
			mouse.target = drag.target;
		}

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep()) {
			const Real h = stepper.step / substeps;
			for (int s = 0; s < substeps; s++) {
				// the forces of the current state, then the new velocities and
				// positions (x += h v_new)
				ComputeForces(p, springs, params, mouse, f);
				solver.Step(p, springs, f, mouse, h);
				// out of the ground and the ellipsoid, as contacts
				// (opencloth/contact.h): a particle pushed out loses the part of
				// its velocity into the surface and slides along it with a
				// little friction
				contacts.clear();
				FindObstacleContacts(ground, &ellipsoid, friction, false, Points{ p.x.data(), p.y.data(), p.z.data() },
				                     p.size(), contacts);
				for (const Contact& c : contacts) {
					ApplyContactPosition(c, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data());
					ApplyContactVelocity(c, p.vx.data(), p.vy.data(), p.vz.data(), p.inv_mass.data());
				}
				LimitStrain(p, springs, h, 1.1f);
			}
		}

		viewer.Draw(cloth, ellipsoid);
	}
	return 0;
}
