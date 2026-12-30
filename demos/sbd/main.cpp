// Last modified: 30 December 2026
// demos/sbd: strain based dynamics (Mueller, Chentanez, Kim and Macklin, SCA
// 2014; the author's Game Engine Gems 3 chapter), on opencloth_core. The cloth
// hangs from two corners and falls onto an ellipsoid; drag it with the left
// mouse button.
//
// PBD keeps each edge at its rest length. SBD constrains each triangle's
// strain instead, in the cloth's own directions: with its rest edges Q in a
// frame along the warp (u) and the weft (v), and its edges P now,
//     F = P Q^-1 = [f_u f_v],   stretch |f_u| - 1, |f_v| - 1,
//     shear f_u . f_v / (|f_u| |f_v|),   area |f_u x f_v| - 1
// each projected as a PBD constraint with a stiffness of its own, so the
// cloth can give along one direction and not the other.
//
// Keys: U and V make the warp or the weft soft (stiffness 0.1) or stiff (1),
// S the shear, A the area constraint; R restarts. The title shows them.
//
// It starts with the paper's figure 3 (#97; opencloth/paper_scenes.h): three
// cloths on an irregular Delaunay mesh, each held by its top corners, its
// bottom left corner pulled out to the left by a handle, with x-stretch, y-stretch and
// shear stiffness (high, high, high), (high, high, low), (low, high, high);
// drawn as the figure (red, its triangles' edges, on white). V the stretch
// colours, R restarts, the mouse drags; P this scene.
#include "../common/paper_scene_view.h"
#include "../common/viewer.h"

#include "opencloth/contact.h"
#include "opencloth/sbd.h"
#include "opencloth/stepping.h"

#include <cstdio>

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: strain based dynamics", argc, argv))
		return 1;

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	SbdStiffness k;			// every strain mode 1, no area constraint, bending 0.5
	SbdSolver solver;
	auto restart = [&]() {
		cloth = DemoCloth();
		solver.Init(cloth, k);		// the warp along x, the weft along z
	};
	restart();

	std::vector<Contact> contacts;
	FixedTimeStep stepper(Real(1) / 60, 5);
	char title[200];

	// the paper's figure first (P: this scene)
	PaperSceneRunner papers(viewer, { kSbdStrains });
	while (viewer.NextFrame()) {
		if (papers.Frame(viewer, "SBD")) continue;		// the figure had the frame
		if (papers.Left()) restart();
		bool changed = false;
		if (viewer.KeyPressed(GLFW_KEY_U)) { k.stretch_u = k.stretch_u < 1 ? Real(1.0) : Real(0.1); changed = true; }
		if (viewer.KeyPressed(GLFW_KEY_V)) { k.stretch_v = k.stretch_v < 1 ? Real(1.0) : Real(0.1); changed = true; }
		if (viewer.KeyPressed(GLFW_KEY_S)) { k.shear_uv = k.shear_uv < 1 ? Real(1.0) : Real(0.05); changed = true; }
		if (viewer.KeyPressed(GLFW_KEY_A)) { k.area = k.area > 0 ? Real(0.0) : Real(1.0); changed = true; }
		if (changed) solver.SetStiffness(k);
		if (viewer.KeyPressed(GLFW_KEY_R)) restart();

		ParticleData& p = cloth.particles;
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);
		PbdMouse mouse;
		if (drag.index != -1 && p.inv_mass[drag.index] > 0) {
			mouse.index = drag.index;
			mouse.target = drag.target;
			mouse.k_prime = IterationStiffness(0.5f, solver.iterations);
		}

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep()) {
			const Real h = stepper.step;
			// gravity and damping, then the predicted positions (PBD's)
			solver.Predict(p, h);
			// each triangle's stretch, shear and area, the bending, the mouse and the ground, 10 times
			solver.Project(p, mouse, ground);
			// the ellipsoid pushes the predicted positions out
			Vec3Array& q = solver.predicted();
			contacts.clear();
			FindObstacleContacts(Ground(-1e30f), &ellipsoid, 0, false, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(), contacts);
			for (const Contact& c : contacts)
				ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
			solver.Finish(p, h);
		}

		viewer.Draw(cloth, ellipsoid);
		std::snprintf(title, sizeof(title), "OpenCloth demo: SBD, warp %s, weft %s, shear %s, area %s (U, V, S, A, R)",
		              k.stretch_u < 1 ? "soft" : "stiff", k.stretch_v < 1 ? "soft" : "stiff", k.shear_uv < 1 ? "soft" : "stiff", k.area > 0 ? "kept" : "free");
		viewer.SetTitle(title);
	}
	return 0;
}
