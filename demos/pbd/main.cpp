// Last modified: 30 December 2026
// demos/pbd: position based dynamics (Mueller et al. 2007), on
// opencloth_core. The cloth hangs from two corners and falls onto an
// ellipsoid; drag it with the left mouse button.
//
// It starts with the XPBD paper's figure 6 (#97; opencloth/paper_scenes.h):
// a hanging cloth with 20, 40, 80 and 160 iterations a step, PBD above (a
// fixed stiffness per iteration), XPBD below, on the same springs: PBD's
// cloth hangs higher the more iterations it gets, XPBD's the same. The title
// gives how far each hangs below its corners. V the grey mesh or the
// stretch, R restarts, the mouse drags, P this scene.
//
// PBD has no springs and no forces but gravity. A step predicts the new
// positions from the velocities, moves them until the constraints hold
// (each edge at its rest length, each bending triple at its rest shape),
// and takes the velocities from how far the particles moved:
//     v = (x_predicted - x) / h
// It is unconditionally stable; stiffness depends on the iteration count.
#include "../common/paper_scene_view.h"
#include "../common/viewer.h"

#include "opencloth/contact.h"
#include "opencloth/pbd.h"
#include "opencloth/stepping.h"

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: position based dynamics", argc, argv))
		return 1;

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// distance constraints on the edges (stiffness 1), bending constraints on
	// the bending triples (0.5), solved 10 times a step, as in the 0.1 demo
	PbdSolver solver;
	solver.iterations = 10;
	solver.Init(cloth, 1.0f, 0.5f);
	Vec3Array& q = solver.predicted;

	// the mouse closes half the distance to the particle in a step
	const Real k_mouse = IterationStiffness(0.5f, solver.iterations);
	std::vector<Contact> contacts;		// the ground's and the ellipsoid's, each substep
	FixedTimeStep stepper(Real(1) / 60, 5);

	// XPBD's figure 6 first (P: this scene, then the figure again)
	PaperSceneRunner papers(viewer, { kXpbdIterations });
	while (viewer.NextFrame()) {
		if (papers.Frame(viewer, "PBD")) continue;		// the figure had the frame
		if (papers.Left()) cloth = DemoCloth();
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);
		PbdMouse mouse;
		if (drag.index != -1 && p.inv_mass[drag.index] > 0) {
			mouse.index = drag.index;
			mouse.target = drag.target;
			mouse.k_prime = k_mouse;
		}

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep()) {
			const Real h = stepper.step;
			// gravity and damping on the velocities, then q = x + h v
			solver.Predict(p, h);
			// the edges, the bending triples, the mouse and the ground, on q
			solver.Project(p, mouse, ground);
			// the ellipsoid pushes q out (its contacts, positions only;
			// opencloth/contact.h). The velocity comes from q in Finish(), so a
			// particle pushed out slides along the surface.
			contacts.clear();
			FindObstacleContacts(Ground(-1e30f), &ellipsoid, 0, false, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(),
			                     contacts);
			for (const Contact& c : contacts)
				ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
			// v = (q - x) / h, x = q
			solver.Finish(p, h);
		}

		viewer.Draw(cloth, ellipsoid);
	}
	return 0;
}
