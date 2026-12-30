// Last modified: 30 December 2026
// demos/explicit_euler: a mass-spring cloth stepped with explicit (forward)
// Euler, on opencloth_core. The cloth hangs from two corners and falls onto
// an ellipsoid; drag it with the left mouse button.
//
// It starts with Provot's figures (#97; opencloth/paper_scenes.h), on this
// integrator: figures 2 and 4, three sheets hanging by two corners (elastic,
// 10 % on the structural springs, 10 % on the structural and shear springs:
// the elastic sheet's corner springs stretch by more than 100 %), and P
// figure 6, an elastic and a semi-rigid flag (5 %) in the wind; P again this
// scene. V the figure's grey mesh or the stretch, R restarts, the mouse drags.
//
// Explicit Euler uses the forces at the start of a step for the whole step:
//     x += h v,  v += h f/m
// It is the simplest integrator and the least stable: stiff springs need
// small steps, so each 1/60 s step is split into 48 substeps here.
#include "../common/paper_scene_view.h"
#include "../common/viewer.h"

#include "opencloth/contact.h"
#include "opencloth/mass_spring.h"
#include "opencloth/stepping.h"

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: explicit Euler", argc, argv))
		return 1;

	// the scene: the cloth, the ellipsoid, the ground at y = 0
	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the springs along the edges and the bending triples, with the
	// stiffness and damping of the 0.1 demo (ks 500/500/600, kd -1)
	const std::vector<Spring> springs = MakeSprings(cloth, SpringStiffness());
	ForceParams params;
	params.damping = -1.25f;		// air drag (1/s)
	Vec3Array f;
	f.resize(p.size());

	const int substeps = 48;
	const float friction = 0.2f;	// along the ellipsoid
	std::vector<Contact> contacts;		// the ground's and the ellipsoid's, each substep
	FixedTimeStep stepper(Real(1) / 60, 5);

	// Provot's figures first (P: the next, then this scene)
	PaperSceneRunner papers(viewer, { kProvotSheets, kProvotFlags }, PaperIntegrator::kExplicitEuler);
	while (viewer.NextFrame()) {
		if (papers.Frame(viewer, "explicit Euler")) continue;		// a figure had the frame
		if (papers.Left()) cloth = DemoCloth();
		// the mouse: a spring from the particle under it to the mouse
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
				// f = gravity + air drag + springs + mouse
				ComputeForces(p, springs, params, mouse, f);
				// x += h v, v += h f/m
				IntegrateExplicitEuler(p, f, h);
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
				// no spring stretched by more than 10 % (Provot 1995)
				LimitStrain(p, springs, h, 1.1f);
			}
		}

		viewer.Draw(cloth, ellipsoid);
	}
	return 0;
}
