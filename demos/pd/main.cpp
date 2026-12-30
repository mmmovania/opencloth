// Last modified: 30 December 2026
// demos/pd: projective dynamics (Liu, Bargteil, O'Brien and Kavan 2013;
// Bouaziz, Martin, Liu, Kavan and Pauly 2014), on opencloth_core. The cloth
// hangs from two corners and falls onto an ellipsoid; drag it with the left
// mouse button.
//
// Implicit Euler's step is the minimum of
//     G(x) = sum m/(2 h^2) |x - y|^2 + sum w/2 |A x - p|^2,   y = x_t + h v_t + h^2 g
// with each p the projection of A x onto a constraint's set: a spring's
// vectors of its rest length, a triangle's rotations. Projective dynamics
// alternates
//     local    every p = the projection of A x       (each on its own)
//     global   (M/h^2 + sum w A^T A) x = M/h^2 y + sum w A^T p
// and the global matrix never changes: it is factored once (a banded
// Cholesky factorization), and each iteration is three solves.
//
// Keys: M switches the constraints (the mass-spring demos' springs, or
// strain constraints on the triangles, 1000 N/m, with the bending springs),
// Up and Down change the iterations per substep, C turns the Chebyshev
// acceleration (rho 0.9) on and off, R restarts. The title shows them and the
// largest stretch.
//
// It starts with the paper's figures (#97; opencloth/paper_scenes.h): figure
// 4, a hanging cloth with 4, 20, 40 and 80 iterations a step, PBD above (it
// hangs higher with more), PD below (the same); P figure 5, a sheet held by
// two sides sagging into a U on four irregular meshes, alike; P this scene.
// V the stretch colours, R restarts, the mouse drags.
#include "../common/paper_scene_view.h"
#include "../common/viewer.h"

#include "opencloth/contact.h"
#include "opencloth/energy.h"
#include "opencloth/pd.h"
#include "opencloth/stepping.h"

#include <algorithm>
#include <cstdio>

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: projective dynamics", argc, argv))
		return 1;

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	bool strain = false;
	PdSolver solver;
	int substeps = 10, iterations = 2;
	auto restart = [&]() {
		cloth = DemoCloth();
		solver.Clear();
		SpringStiffness k;			// ks 500, 500, 600 N/m
		if (strain) {
			solver.AddTriangles(cloth, MembraneLameFromYoung(1000, 0.3f).mu);
			k.ks_struct = k.ks_shear = 0;		// the bending springs only
		}
		solver.AddSprings(MakeSprings(cloth, k));
	};
	restart();

	std::vector<Contact> contacts;
	FixedTimeStep stepper(Real(1) / 60, 5);
	char title[200];

	// the paper's figures first (P: the next, then this scene)
	PaperSceneRunner papers(viewer, { kPdIterations, kPdMeshes });
	while (viewer.NextFrame()) {
		if (papers.Frame(viewer, "PD")) continue;		// a figure had the frame
		if (papers.Left()) restart();
		if (viewer.KeyPressed(GLFW_KEY_M)) { strain = !strain; restart(); }
		if (viewer.KeyPressed(GLFW_KEY_R)) restart();
		if (viewer.KeyPressed(GLFW_KEY_UP)) iterations = std::min(100, iterations * 2);
		if (viewer.KeyPressed(GLFW_KEY_DOWN)) iterations = std::max(1, iterations / 2);
		if (viewer.KeyPressed(GLFW_KEY_C)) solver.rho = solver.rho > 0 ? Real(0.0) : Real(0.9);
		solver.iterations = iterations;

		ParticleData& p = cloth.particles;
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);
		MouseDrag mouse;		// a spring of 200 N/m, at most 100 N, as a force on y
		if (drag.index != -1 && p.inv_mass[drag.index] > 0) {
			mouse.index = drag.index;
			mouse.target = drag.target;
		}

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep()) {
			const Real h = stepper.step / substeps;
			for (int s = 0; s < substeps; s++) {
				// y, and y as the first guess; the matrix factored the first time
				solver.Predict(p, h, nullptr, mouse);
				// 'iterations' local and global steps
				solver.Solve(p, h);
				// the ground and the ellipsoid push the positions out, with friction
				Vec3Array& q = solver.positions;
				const Points start{ p.x.data(), p.y.data(), p.z.data() };
				contacts.clear();
				FindObstacleContacts(ground, &ellipsoid, 0.2f, false, Points{ q.x.data(), q.y.data(), q.z.data() }, q.size(), contacts);
				for (const Contact& c : contacts) {
					ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
					ApplyContactPositionFriction(c, start, h, q.x.data(), q.y.data(), q.z.data());
				}
				// v = (q - x) / h, x = q
				solver.Finish(p, h);
			}
		}

		viewer.Draw(cloth, ellipsoid);
		Real stretch = 0;
		for (std::size_t e = 0; e < cloth.num_edges(); e++)
			stretch = std::max(stretch, (p.distance(cloth.edges[2 * e], cloth.edges[2 * e + 1]) - cloth.edge_rest[e]) / cloth.edge_rest[e]);
		std::snprintf(title, sizeof(title), "OpenCloth demo: PD, %s, %d substeps of %d iterations%s, largest stretch %.1f %% (M, arrows, C, R)",
		              strain ? "strain constraints" : "springs", substeps, iterations, solver.rho > 0 ? " (Chebyshev)" : "", double(stretch) * 100.0);
		viewer.SetTitle(title);
	}
	return 0;
}
