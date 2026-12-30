// Last modified: 30 December 2026
// demos/semi_implicit_euler: a mass-spring cloth stepped with semi-implicit
// (symplectic) Euler, on opencloth_core, as in the 0.1 demo
// OpenCloth_SemiImplicit. The cloth hangs from two corners and falls onto an
// ellipsoid; drag it with the left mouse button.
//
// It starts with Provot's figures (#97; opencloth/paper_scenes.h), on this
// integrator: figures 2 and 4, three sheets hanging by two corners (elastic,
// 10 % on the structural springs, 10 % on the structural and shear springs:
// the elastic sheet's corner springs stretch by more than 100 %), and P
// figure 6, an elastic and a semi-rigid flag (5 %) in the wind; P again this
// scene. V the figure's grey mesh or the stretch, R restarts, the mouse drags.
//
// Semi-implicit Euler updates the velocity first and moves the particles with
// the new one:
//     v += h f/m,  x += h v
// Explicit Euler (demos/explicit_euler) moves them with the old velocity.
// That one change keeps an undamped spring from gaining energy as long as
// h w <= 2, so 24 substeps are enough here where explicit Euler needs 48.
// It takes the same steps as position Verlet (demos/verlet), written with a
// velocity instead of the last position.
#include "../common/paper_scene_view.h"
#include "../common/viewer.h"

#include "opencloth/contact.h"
#include "opencloth/mass_spring.h"
#include "opencloth/stepping.h"

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: semi-implicit Euler", argc, argv))
		return 1;

	// the scene: the cloth, the ellipsoid, the ground at y = 0
	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the springs along the edges and the bending triples, with the
	// stiffness and damping of the 0.1 demo (ks 500/500/600, kd -0.25)
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = -0.25f;
	const std::vector<Spring> springs = MakeSprings(cloth, k);
	ForceParams params;
	params.damping = -1.25f;		// air drag (1/s)
	Vec3Array f;
	f.resize(p.size());

	const int substeps = 24;
	const float friction = 0.2f;	// along the ellipsoid
	std::vector<Contact> contacts;		// the ground's and the ellipsoid's, each substep
	FixedTimeStep stepper(Real(1) / 60, 5);

	// Provot's figures first (P: the next, then this scene)
	PaperSceneRunner papers(viewer, { kProvotSheets, kProvotFlags }, PaperIntegrator::kSemiImplicitEuler);
	while (viewer.NextFrame()) {
		if (papers.Frame(viewer, "semi-implicit Euler")) continue;		// a figure had the frame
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
				// v += h f/m, then x += h v with the new v
				IntegrateSemiImplicitEuler(p, f, h);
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
