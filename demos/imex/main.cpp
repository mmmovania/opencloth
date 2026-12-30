// Last modified: 30 December 2026
// demos/imex: a mass-spring cloth stepped with implicit-explicit (IMEX)
// integration, after Desbrun, Schröder and Barr, "Interactive Animation of
// Structured Deformable Objects" (Graphics Interface 1999), on opencloth_core,
// as in the 0.1 demo OpenCloth_IMEX. The cloth hangs from two corners and
// falls onto an ellipsoid; drag it with the left mouse button.
//
// It starts with the paper's figure 7 (#97; opencloth/paper_scenes.h):
// four cloths hanging by one corner, from soft to stiff springs, one IMEX
// step a frame, drawn as the figure (white panels, the springs as black
// lines). V the stretch colours, R restarts, the mouse drags; P this scene.
//
// IMEX treats the linear part of the springs implicitly and the rest
// explicitly. The linear part gives one constant matrix, A = M + h^2 L (L from
// the springs' stiffness), factored once when the demo starts. Each step:
//     predictor   dv = h A^-1 f         the forces filtered over the cloth
//     corrector   v += dv - w x (x - x_g)
//                 x += h v
// where w is the rotation the filter added (it treats every spring as if its
// rest length were zero), taken out about the centre of mass x_g.
#include "../common/paper_scene_view.h"
#include "../common/viewer.h"

#include "opencloth/contact.h"
#include "opencloth/imex.h"
#include "opencloth/mass_spring.h"
#include "opencloth/stepping.h"

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: IMEX", argc, argv))
		return 1;

	// the scene: the cloth, the ellipsoid, the ground at y = 0
	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the springs along the edges and the bending triples, with the
	// stiffness and damping of the 0.1 demo (ks 500/500/600, kd -2)
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = -2.0f;
	const std::vector<Spring> springs = MakeSprings(cloth, k);
	ForceParams params;
	params.damping = -1.25f;		// air drag (1/s)
	Vec3Array f;
	f.resize(p.size());

	const int substeps = 8;
	const float friction = 0.2f;	// along the ellipsoid
	std::vector<Contact> contacts;		// the ground's and the ellipsoid's, each substep
	FixedTimeStep stepper(Real(1) / 60, 5);

	// the filter A = M + h^2 L, factored once for the substep h
	Imex imex;
	imex.Init(p, springs, stepper.step / substeps);

	// the paper's figure first (P: this scene)
	PaperSceneRunner papers(viewer, { kImexPostures });
	while (viewer.NextFrame()) {
		if (papers.Frame(viewer, "IMEX")) continue;		// the figure had the frame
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
				// the filtered forces, the rotation they added taken out, x += h v
				imex.Step(p, f, h);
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
