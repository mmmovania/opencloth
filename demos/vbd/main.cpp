// Last modified: 31 December 2026
// demos/vbd: vertex block descent (Chen, Liu, Yang and Yuksel, SIGGRAPH
// 2024), on opencloth_core. The cloth hangs from two corners and falls onto
// an ellipsoid; drag it with the left mouse button.
//
// Implicit Euler's step is the minimum of the incremental potential
//     G(x) = sum m/(2 h^2) |x - y|^2 + E(x),   y = x_t + h v_t + h^2 g
// VBD goes through the particles one at a time and moves each to the minimum
// of G with the others held still, by a Newton step on its own 3 x 3 block:
//     f = -m/h^2 (x_i - y_i) - dE/dx_i,   H = m/h^2 I + d2E/dx_i^2,   x_i += H^-1 f
// The particles are coloured so that no spring or triangle has two of one
// colour: those of a colour do not depend on each other. The ellipsoid is a
// penalty energy with friction, found at y before the solve.
//
// Keys: M switches the material (the mass-spring demos' springs, or StVK
// triangles of 1000 N/m with the bending springs), Up and Down change the
// iterations per substep, C turns the Chebyshev acceleration (rho 0.9) on and
// off (it gets nearer the minimum in the same iterations, but with only a few
// a step it overshoots and the cloth swings more and more), R restarts. The title shows them, the colours and the largest stretch.
//
// It starts with the paper's figure 2 (#97; opencloth/paper_scenes.h) with
// two ribbons for its beams: clamps twist a pink and a blue ribbon round each
// other, three turns, with their contacts as OGC's energy in VBD's step; P
// this scene. V the stretch colours, R restarts.
#include "../common/paper_scene_view.h"
#include "../common/viewer.h"

#include "opencloth/contact.h"
#include "opencloth/stepping.h"
#include "opencloth/vbd.h"

#include <algorithm>
#include <cstdio>

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: VBD", argc, argv))
		return 1;

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	bool stvk = false;
	VbdSolver solver;
	int substeps = 10, iterations = 2;
	auto restart = [&]() {
		cloth = DemoCloth();
		solver.Clear();
		SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = -0.25f;		// Rayleigh beta = -kd/ks
		if (stvk) {
			solver.AddTriangles(cloth, MembraneLameFromYoung(1000, 0.3f), 0.0005f);
			k.ks_struct = k.ks_shear = 0;		// the bending springs only
			std::vector<Spring> bend;
			for (const Spring& s : MakeSprings(cloth, k))
				if (s.ks > 0) bend.push_back(s);
			solver.AddSprings(bend);
		} else {
			solver.AddSprings(MakeSprings(cloth, k));
		}
		solver.Build(cloth.particles.size());
	};
	restart();

	std::vector<Contact> inside;
	FixedTimeStep stepper(Real(1) / 60, 5);
	char title[200];

	// the paper's figure first (P: then this scene)
	PaperSceneRunner papers(viewer, { kVbdRibbons });
	while (viewer.NextFrame()) {
		if (papers.Frame(viewer, "VBD")) continue;		// the figure had the frame
		if (papers.Left()) restart();
		if (viewer.KeyPressed(GLFW_KEY_M)) { stvk = !stvk; restart(); }
		if (viewer.KeyPressed(GLFW_KEY_R)) restart();
		if (viewer.KeyPressed(GLFW_KEY_UP)) iterations = std::min(100, iterations * 2);
		if (viewer.KeyPressed(GLFW_KEY_DOWN)) iterations = std::max(1, iterations / 2);
		if (viewer.KeyPressed(GLFW_KEY_C)) solver.rho = solver.rho > 0 ? Real(0.0) : Real(0.9);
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
				// y, and the initial guess in solver.positions
				solver.Predict(p, h);
				// the ground's and the ellipsoid's contacts at y, as penalty energies
				const Vec3Array& y = solver.Inertia();
				solver.contacts.clear();
				FindObstacleContacts(ground, &ellipsoid, 0.2f, false, Points{ y.x.data(), y.y.data(), y.z.data() }, y.size(), solver.contacts);
				// 'iterations' sweeps over the colours
				solver.Solve(p, mouse, h);
				// what is still inside goes onto the surface
				Vec3Array& q = solver.positions;
				inside.clear();
				FindObstacleContacts(ground, &ellipsoid, 0.2f, false, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(), inside);
				for (const Contact& c : inside)
					ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
				// v = (q - x) / h, x = q
				solver.Finish(p, h);
			}
		}

		viewer.Draw(cloth, ellipsoid);
		Real stretch = 0;
		for (std::size_t e = 0; e < cloth.num_edges(); e++)
			stretch = std::max(stretch, (p.distance(cloth.edges[2 * e], cloth.edges[2 * e + 1]) - cloth.edge_rest[e]) / cloth.edge_rest[e]);
		std::snprintf(title, sizeof(title), "OpenCloth demo: VBD, %s, %d substeps of %d iterations%s, %d colours, largest stretch %.1f %% (M, arrows, C, R)",
		              stvk ? "StVK triangles" : "springs", substeps, iterations, solver.rho > 0 ? " (Chebyshev)" : "", solver.NumColours(),
		              double(stretch) * 100.0);
		viewer.SetTitle(title);
	}
	return 0;
}
