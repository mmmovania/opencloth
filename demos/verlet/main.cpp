// Last modified: 30 December 2026
// demos/verlet: a mass-spring cloth stepped with position Verlet, on
// opencloth_core. The cloth hangs from two corners and falls onto an
// ellipsoid; drag it with the left mouse button.
//
// It starts with Provot's figures (#97; opencloth/paper_scenes.h), on this
// integrator: figures 2 and 4, three sheets hanging by two corners (elastic,
// 10 % on the structural springs, 10 % on the structural and shear springs:
// the elastic sheet's corner springs stretch by more than 100 %), and P
// figure 6, an elastic and a semi-rigid flag (5 %) in the wind; P again this
// scene. V the figure's grey mesh or the stretch, R restarts, the mouse drags.
//
// Verlet keeps the last position instead of the velocity:
//     x_new = x + (x - x_last) + h^2 f/m,  x_last = x
// It is more stable than explicit Euler for the same cost, and a collision
// only has to move positions. 24 substeps per 1/60 s step here.
#include "../common/paper_scene_view.h"
#include "../common/viewer.h"

#include "opencloth/contact.h"
#include "opencloth/mass_spring.h"
#include "opencloth/stepping.h"

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: Verlet", argc, argv))
		return 1;

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the springs of the 0.1 demo: ks 500/500/600, damping -0.25
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = -0.25f;
	const std::vector<Spring> springs = MakeSprings(cloth, k);
	ForceParams params;
	params.damping = -1.25f;		// air drag (1/s)

	// the state: positions (in p) and last positions, at rest
	Vec3Array x_last, v, f;
	x_last.x = p.x; x_last.y = p.y; x_last.z = p.z;
	v.resize(p.size());
	f.resize(p.size());

	const int substeps = 24;
	const float friction = 0.2f;
	std::vector<Contact> contacts;		// the ground's and the ellipsoid's, each substep
	FixedTimeStep stepper(Real(1) / 60, 5);

	// Provot's figures first (P: the next, then this scene)
	PaperSceneRunner papers(viewer, { kProvotSheets, kProvotFlags }, PaperIntegrator::kVerlet);
	while (viewer.NextFrame()) {
		if (papers.Frame(viewer, "Verlet")) continue;		// a figure had the frame
		if (papers.Left()) {
			cloth = DemoCloth();
			x_last.x = p.x; x_last.y = p.y; x_last.z = p.z;
		}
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
				// the forces need velocities (damping): v = (x - x_last) / h
				VerletVelocities(p, x_last, h, v);
				ComputeForces(p, v, springs, params, mouse, f);
				IntegrateVerlet(p, x_last, f, h);
				// out of the ground and the ellipsoid, as contacts
				// (opencloth/contact.h); the velocity x - x_last loses its part
				// into the surface: x_last is moved so that x - x_last slides along it
				contacts.clear();
				const Points x{ p.x.data(), p.y.data(), p.z.data() };
				FindObstacleContacts(ground, &ellipsoid, friction, false, x, p.size(), contacts);
				for (const Contact& c : contacts) {
					ApplyContactPosition(c, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data());
					ApplyContactVerlet(c, x, x_last.x.data(), x_last.y.data(), x_last.z.data(), p.inv_mass.data(), h);
				}
				// strain limiting on positions only: the velocity follows
				LimitStrainPositions(p, springs, 1.1f);
			}
		}

		viewer.Draw(cloth, ellipsoid);
	}
	return 0;
}
