// Last modified: 31 December 2026
// demos/avbd: augmented vertex block descent (Giles, Diaz and Yuksel,
// SIGGRAPH 2025), on opencloth_core. The cloth hangs from two corners and
// falls onto an ellipsoid; drag it with the left mouse button.
//
// VBD (demos/vbd) moves one particle at a time by a Newton step on its 3 x 3
// block. AVBD gives each constraint C a penalty k and a Lagrange multiplier
// lambda, the energy k/2 C^2 + lambda C, and after every iteration
//     lambda = k C + lambda,   k += beta |C|
// so a constraint can be hard, held by lambda whatever k is. Here the
// structural and shear springs are hard, |x_a - x_b| <= rest: the cloth does
// not stretch, however hard it is pulled, but folds freely. The bending
// springs stay springs. The ground and the ellipsoid are hard contacts with
// Coulomb friction.
//
// Keys: I switches the inextensible springs off and on (off: the springs of
// the mass-spring demos, 500 N/m), Up and Down change the iterations per
// substep, R restarts. The title shows the largest stretch.
//
// It starts with the paper's figure 5 (#97; opencloth/paper_scenes.h): a
// flag held at two corners to a pole, blown by gusts, VBD at 20 iterations
// (the attachments very stiff springs), AVBD at 5 and 20 (hard equality
// constraints), each panel's label how far the corners are off their
// points; the paper's pole of rigid segments is left out; P this scene. --flag-texture file.ppm puts a picture of your own on the flags
// (a binary PPM, P6) in place of the emblem.
#include "../common/paper_scene_view.h"
#include "../common/viewer.h"

#include "opencloth/contact.h"
#include "opencloth/stepping.h"
#include "opencloth/vbd.h"

#include <algorithm>
#include <cstdio>
#include <cstring>

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: AVBD", argc, argv))
		return 1;

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	bool inextensible = true;
	VbdSolver solver;
	solver.augmented = true;
	int substeps = 20, iterations = 2;
	auto restart = [&]() {
		cloth = DemoCloth();
		solver.Clear();
		SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = -0.25f;
		solver.AddSprings(MakeSprings(cloth, k));
		if (inextensible)		// the edges' springs come first
			for (std::size_t e = 0; e < cloth.num_edges(); e++) solver.springs[e].hard = true;
		solver.Build(cloth.particles.size());
	};
	restart();

	std::vector<Contact> inside;
	FixedTimeStep stepper(Real(1) / 60, 5);
	char title[200];

	// the paper's figure first (P: then this scene)
	for (int i = 1; i + 1 < argc; i++)
		if (!std::strcmp(argv[i], "--flag-texture")) PaperSceneView::FlagTexture() = argv[i + 1];
	PaperSceneRunner papers(viewer, { kAvbdFlag });
	while (viewer.NextFrame()) {
		if (papers.Frame(viewer, "AVBD")) continue;		// the figure had the frame
		if (papers.Left()) restart();
		if (viewer.KeyPressed(GLFW_KEY_I)) { inextensible = !inextensible; restart(); }
		if (viewer.KeyPressed(GLFW_KEY_R)) restart();
		if (viewer.KeyPressed(GLFW_KEY_UP)) iterations = std::min(100, iterations * 2);
		if (viewer.KeyPressed(GLFW_KEY_DOWN)) iterations = std::max(1, iterations / 2);
		solver.iterations = iterations;

		ParticleData& p = cloth.particles;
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
				// y, the initial guess; the multipliers warm started from the last step
				solver.Predict(p, h);
				// the ground's and the ellipsoid's contacts at y, hard, with friction
				const Vec3Array& y = solver.Inertia();
				solver.contacts.clear();
				FindObstacleContacts(ground, &ellipsoid, 0.2f, false, Points{ y.x.data(), y.y.data(), y.z.data() }, y.size(), solver.contacts);
				// 'iterations' sweeps over the colours, each followed by the dual step
				solver.Solve(p, mouse, h);
				// what is still inside goes onto the surface
				Vec3Array& q = solver.positions;
				inside.clear();
				FindObstacleContacts(ground, &ellipsoid, 0.2f, false, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(), inside);
				for (const Contact& c : inside)
					ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
				solver.Finish(p, h);
			}
		}

		viewer.Draw(cloth, ellipsoid);
		Real stretch = 0;
		for (std::size_t e = 0; e < cloth.num_edges(); e++)
			stretch = std::max(stretch, (p.distance(cloth.edges[2 * e], cloth.edges[2 * e + 1]) - cloth.edge_rest[e]) / cloth.edge_rest[e]);
		std::snprintf(title, sizeof(title), "OpenCloth demo: AVBD, %s, %d substeps of %d iterations, largest stretch %.2f %% (I, arrows, R)",
		              inextensible ? "inextensible" : "springs of 500 N/m", substeps, iterations, double(stretch) * 100.0);
		viewer.SetTitle(title);
	}
	return 0;
}
