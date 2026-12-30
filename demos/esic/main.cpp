// Last modified: 30 December 2026
// demos/esic: inextensible cloth by fast projection (Goldenthal, Harmon,
// Fattal, Bercovier and Grinspun, "Efficient Simulation of Inextensible
// Cloth", SIGGRAPH 2007), on opencloth_core, in two scenes:
//   * the paper's figure 1 (the default, #97; opencloth/paper_scenes.h;
//     drag a patch with the left mouse button):
//     three 1 m square patches, each pinned at two corners 1 m apart, relax
//     under gravity at 10 %, 1 % and 0.1 % permissible strain, in the
//     figure's fabric with its label, or coloured by their stretch (blue
//     none, red 10 %)
//   * the other demos' scene: the cloth hangs from two corners and falls
//     onto an ellipsoid; drag it with the left mouse button
//
// The warp and weft edges are not springs but constraints,
//     C = |x_b - x_a|^2 / l - l = 0
// A step moves the cloth with its other forces first (gravity, and shear and
// bending springs, implicitly), to x_0; then, while some edge is stretched
// more than the permissible strain, one fast projection step:
//     (dC W dC^T) y = C,   x -= W dC^T y      (W = M^-1, dC at the current x)
// the shortest move onto the constraints' linearisation, one sparse
// (banded Cholesky) solve with a row per edge. The velocity is what the
// projection left, (x - x_start) / h; the contacts come last.
//
// Keys: P switches between the two scenes, R restarts. In figure 1, V
// switches between the fabric and the stretch colours. In the ellipsoid
// scene, T cycles the permissible strain (10 %, 1 %, 0.1 %, 0.01 %) and E
// switches the shear and bending springs between implicit and explicit
// Euler (explicit takes the substeps it needs to be stable). The title shows
// each patch's largest strain in figure 1; in the other scene the largest
// strain, the projection steps per step and the halvings (steps taken again
// as two halves when the projection did not converge).
#include "../common/paper_scene_view.h"
#include "../common/viewer.h"

#include "opencloth/contact.h"
#include "opencloth/fast_projection.h"
#include "opencloth/stepping.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: efficient simulation of inextensible cloth", argc, argv))
		return 1;

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	const Real tolerances[4] = { Real(0.1), Real(0.01), Real(0.001), Real(0.0001) };
	int tolerance = 2;			// 0.1 %
	bool explicit_springs = false;
	FastProjectionSolver solver;
	int substeps = 10;
	auto restart = [&]() {
		cloth = DemoCloth();
		solver.Clear();
		solver.AddCloth(cloth, SpringStiffness());		// shear 500 N/m, bending 600 N/m, kd -1
		solver.implicit = !explicit_springs;
		substeps = 10;
		if (explicit_springs) {		// the substeps that keep the explicit springs stable
			const Real stable = SemiImplicitStableStep(MaxSpringRates(cloth.particles, solver.springs));
			substeps = std::max(10, int(std::ceil(Real(1.0) / 60 / (Real(0.95) * stable))));
		}
	};
	restart();
	// figure 1, the default; P switches to the ellipsoid and back
	bool figure1 = true;
	std::unique_ptr<PaperScene> paper = MakePaperScene(kEsicPatches);
	Vec3 view_target;
	float view_distance, view_yaw, view_pitch;
	viewer.GetView(view_target, view_distance, view_yaw, view_pitch);		// the ellipsoid scene's camera
	ShowPaperScene(viewer, *paper);
	PaperSceneView view;		// the fabric, V the stretch

	std::vector<Contact> contacts;
	FixedTimeStep stepper(Real(1) / 60, 5);
	char title[240];
	Real strain = 0;
	double steps_per_step = 0;
	int halvings = 0;

	while (viewer.NextFrame()) {
		if (viewer.KeyPressed(GLFW_KEY_P)) {
			figure1 = !figure1;
			if (figure1) {
				paper = MakePaperScene(kEsicPatches);
				ShowPaperScene(viewer, *paper);
			} else {
				restart();
				viewer.SetView(view_target, view_distance, view_yaw, view_pitch);
			}
		}
		if (figure1) {
			if (viewer.KeyPressed(GLFW_KEY_R)) paper = MakePaperScene(kEsicPatches);
			if (viewer.KeyPressed(GLFW_KEY_V)) view.stretch = !view.stretch;
			// the mouse: the nearest particle of any patch under it, moved
			// towards the mouse while the button is held
			const ParticleData* parts[3];
			const std::size_t count = std::min(paper->pieces.size(), std::size_t(3));
			for (std::size_t k = 0; k < count; k++) parts[k] = &paper->pieces[k].particles;
			const Drag& grab = viewer.UpdateDrag(parts, count, 0.05f);
			if (grab.index != -1) paper->Grab(grab.piece, grab.index, grab.target);
			else paper->Release();
			stepper.AddTime(viewer.FrameSeconds());
			while (stepper.TakeStep()) paper->Step(stepper.step);
			view.Draw(viewer, *paper);
			if (paper->GrabbedPiece() >= 0) {
				const ParticleData& q = paper->pieces[std::size_t(paper->GrabbedPiece())].particles;
				const std::size_t i = std::size_t(paper->GrabbedIndex());
				viewer.DrawMouseSpring(Vec3(q.x[i], q.y[i], q.z[i]));
			}
			std::snprintf(title, sizeof(title), "OpenCloth demo: ESIC figure 1, largest strain at permissible %s (V %s, P the ellipsoid scene, R)",
			              paper->Status().c_str(), view.stretch ? "the fabric" : "the stretch");
			viewer.SetTitle(title);
			continue;
		}
		if (viewer.KeyPressed(GLFW_KEY_T)) { tolerance = (tolerance + 1) % 4; restart(); }
		if (viewer.KeyPressed(GLFW_KEY_E)) { explicit_springs = !explicit_springs; restart(); }
		if (viewer.KeyPressed(GLFW_KEY_R)) restart();
		solver.tolerance = tolerances[tolerance];

		ParticleData& p = cloth.particles;
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);
		MouseDrag mouse;		// a spring of 200 N/m, at most 100 N
		if (drag.index != -1 && p.inv_mass[drag.index] > 0) {
			mouse.index = drag.index;
			mouse.target = drag.target;
		}

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep()) {
			const Real h = stepper.step / substeps;
			int iterations = 0, steps = 0;
			halvings = 0;
			strain = 0;
			for (int s = 0; s < substeps; s++) {
				// the forces, fast projection, then (last) the ground and the
				// ellipsoid push the projected positions out, with friction;
				// a step that does not converge is taken again as two halves
				steps += solver.Step(p, h, nullptr, mouse, [&](const ParticleData& q0, Vec3Array& q, Real hh) {
					strain = std::max(strain, solver.MaxStrain(q));
					const Points start{ q0.x.data(), q0.y.data(), q0.z.data() };
					contacts.clear();
					FindObstacleContacts(ground, &ellipsoid, 0.2f, false, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(), contacts);
					for (const Contact& c : contacts) {
						ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), q0.inv_mass.data());
						ApplyContactPositionFriction(c, start, hh, q.x.data(), q.y.data(), q.z.data());
					}
				});
				iterations += solver.Iterations();
				halvings += solver.Halvings();
			}
			steps_per_step = double(iterations) / steps;
		}

		viewer.Draw(cloth, ellipsoid);
		std::snprintf(title, sizeof(title),
		              "OpenCloth demo: ESIC, permissible strain %g %%, %s springs, %d substeps: largest strain %.3f %%, %.1f projection "
		              "steps a step, %d halvings (P figure 1, T, E, R)",
		              double(tolerances[tolerance]) * 100.0, explicit_springs ? "explicit" : "implicit", substeps, double(strain) * 100.0,
		              steps_per_step, halvings);
		viewer.SetTitle(title);
	}
	return 0;
}
