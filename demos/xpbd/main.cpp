// Last modified: 30 December 2026
// demos/xpbd: extended position based dynamics (Macklin, Mueller and
// Chentanez 2016; "small steps", Macklin et al. 2019), on opencloth_core. The
// cloth hangs from two corners and falls onto an ellipsoid; drag it with the
// left mouse button.
//
// It starts with the XPBD paper's figure 6 (#97; opencloth/paper_scenes.h):
// a hanging cloth with 20, 40, 80 and 160 iterations a step, PBD above (a
// fixed stiffness per iteration), XPBD below, on the same springs: PBD's
// cloth hangs higher the more iterations it gets, XPBD's the same. The title
// gives how far each hangs below its corners. V the grey mesh or the
// stretch, R restarts, the mouse drags, P this scene.
//
// PBD's constraints have a stiffness per iteration, so the cloth gets stiffer
// the more iterations it is given. XPBD gives each constraint a compliance,
// the inverse of a real stiffness, and a Lagrange multiplier that adds up
// over a step's iterations:
//     dlambda = (-C - alpha~ lambda) / (sum w |grad C|^2 + alpha~),  alpha~ = 1 / (k h^2)
//     x += w grad C dlambda
// The constraints here are the springs of the mass-spring demos (ks 500, 500,
// 600 N/m), so the cloth stretches as much as theirs, whatever the iterations.
//
// Keys: Up and Down change the iterations per substep, Left and Right the
// substeps (the title shows both and the largest stretch). Few iterations of
// many small steps converge faster than many iterations of one step.
#include "../common/paper_scene_view.h"
#include "../common/viewer.h"

#include "opencloth/contact.h"
#include "opencloth/stepping.h"
#include "opencloth/xpbd.h"

#include <algorithm>
#include <cstdio>

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: XPBD", argc, argv))
		return 1;

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the springs of the mass-spring demos as constraints: compliance 1/ks,
	// damping beta = kd/ks
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = -0.25f;
	XpbdSolver solver;
	solver.Init(MakeSprings(cloth, k));
	Vec3Array& q = solver.predicted;
	int substeps = 10, iterations = 2;

	std::vector<Contact> contacts;
	FixedTimeStep stepper(Real(1) / 60, 5);
	char title[160];

	// XPBD's figure 6 first (P: this scene, then the figure again)
	PaperSceneRunner papers(viewer, { kXpbdIterations });
	while (viewer.NextFrame()) {
		if (papers.Frame(viewer, "XPBD")) continue;		// the figure had the frame
		if (papers.Left()) cloth = DemoCloth();
		if (viewer.KeyPressed(GLFW_KEY_UP)) iterations = std::min(100, iterations * 2);
		if (viewer.KeyPressed(GLFW_KEY_DOWN)) iterations = std::max(1, iterations / 2);
		if (viewer.KeyPressed(GLFW_KEY_RIGHT)) substeps = std::min(50, substeps * 2);
		if (viewer.KeyPressed(GLFW_KEY_LEFT)) substeps = std::max(1, substeps / 2);
		solver.iterations = iterations;

		const Drag& drag = viewer.UpdateDrag(p, 0.1f);
		MouseDrag mouse;		// a zero-length spring of 200 N/m, at most 100 N
		if (drag.index != -1 && p.inv_mass[drag.index] > 0) {
			mouse.index = drag.index;
			mouse.target = drag.target;
		}

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep()) {
			const Real h = stepper.step / substeps;
			for (int s = 0; s < substeps; s++) {
				// v += h g, q = x + h v; the multipliers start at 0
				solver.Predict(p, h);
				// the springs, the mouse and the ground, 'iterations' times, on q
				solver.Project(p, mouse, ground, h);
				// the ellipsoid pushes q out, with Coulomb friction on the slide
				const Points start{ p.x.data(), p.y.data(), p.z.data() };
				contacts.clear();
				FindObstacleContacts(Ground(-1e30f), &ellipsoid, 0.2f, false, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(),
				                     contacts);
				for (const Contact& c : contacts) {
					ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
					ApplyContactPositionFriction(c, start, h, q.x.data(), q.y.data(), q.z.data());
				}
				// v = (q - x) / h, x = q
				solver.Finish(p, h);
			}
		}

		viewer.Draw(cloth, ellipsoid);
		std::snprintf(title, sizeof(title), "OpenCloth demo: XPBD, %d substeps of %d iterations, largest stretch %.1f %% (arrows)", substeps,
		              iterations, double(solver.MaxStretch(p)) * 100.0);
		viewer.SetTitle(title);
	}
	return 0;
}
