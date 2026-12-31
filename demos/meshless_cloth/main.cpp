// Last modified: 31 December 2026
// demos/meshless_cloth: the meshless cloth on opencloth_core
// (opencloth/meshless_cloth.h, #90), after W. Yuan, Y. Chen and
// A. Gagalowicz, "Meshless Virtual Cloth" (MIRAGE 2009) and Yuan et al.'s
// MLPG paper (CMES 2008). The demos' cloth, held at two corners, falls onto
// the ellipsoid.
//
// No springs and no triangles in the model: the cloth is a Kirchhoff-Love
// thin shell whose displacement is interpolated by radial basis functions
// (multiquadric, with a quadratic polynomial) in its own (u, v) plane, each
// particle's 21 nearest; membrane and bending stiffness come from the one
// continuum, integrated over each particle's cell (MLPG). Each particle's
// rotation (Higham's iteration) turns its cell's stiffness; two implicit
// Euler steps a frame, solved by conjugate gradients.
//
// Keys: Space corotation on or off (off, a turning cloth counts as
// deformed), B the bending stiffness (the shell's thickness 0.1, 1 or 5 mm),
// R restart. Left drag pulls a particle.
//
// It starts with the paper's figure (b) (#97; opencloth/paper_scenes.h): a
// sleeve, its two rims turned opposite ways, half a turn each, the sleeve
// twisting into an hourglass; from the side and down its axis, in a
// tartan; P this scene.
#include "../common/paper_scene_view.h"
#include "../common/viewer.h"

#include "opencloth/contact.h"
#include "opencloth/meshless_cloth.h"
#include "opencloth/stepping.h"

#include <cstdio>

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: meshless cloth", argc, argv))
		return 1;
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	const Real thicknesses[3] = { Real(0.0001), Real(0.001), Real(0.005) };
	int thickness = 1;

	Cloth cloth;
	MeshlessCloth solver;
	std::vector<float> colors;
	auto restart = [&]() {
		cloth = DemoCloth();		// 20 x 20 quads, 4 m, held at two corners
		solver.thickness = thicknesses[thickness];
		solver.Init(cloth.particles, 21, 21, Real(0.2));
		colors.assign(3 * cloth.particles.size(), 0.0f);
		for (std::size_t i = 0; i < cloth.particles.size(); i++) { colors[3 * i] = 0.85f; colors[3 * i + 1] = 0.45f; colors[3 * i + 2] = 0.25f; }
	};
	restart();
	viewer.SetView(Vec3(0, Real(2.5), Real(1.5)), 9.0f, 30.0f, 20.0f);

	std::vector<Contact> contacts;
	FixedTimeStep stepper(Real(1) / 60, 5);
	char title[200];
	// the paper's figure first (P: then this scene)
	PaperSceneRunner papers(viewer, { kMeshlessSleeve });
	while (viewer.NextFrame()) {
		if (papers.Frame(viewer, "meshless cloth")) continue;		// the figure had the frame
		if (papers.Left()) { restart(); viewer.SetView(Vec3(0, Real(2.5), Real(1.5)), 9.0f, 30.0f, 20.0f); }
		if (viewer.KeyPressed(GLFW_KEY_R)) restart();
		if (viewer.KeyPressed(GLFW_KEY_SPACE)) solver.corotated = !solver.corotated;
		if (viewer.KeyPressed(GLFW_KEY_B)) { thickness = (thickness + 1) % 3; restart(); }

		ParticleData& p = cloth.particles;
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);
		MouseDrag mouse;
		if (drag.index != -1 && p.inv_mass[drag.index] > 0) {
			mouse.index = drag.index;
			mouse.target = drag.target;
		}

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep()) {
			for (int s = 0; s < 2; s++) {
				solver.Step(p, Vec3(0, -Real(9.81), 0), mouse, stepper.step / 2);
				// the ground and the ellipsoid, as contacts that stop the velocity into them
				contacts.clear();
				FindObstacleContacts(ground, &ellipsoid, Real(0.05), false, Points{ p.x.data(), p.y.data(), p.z.data() }, p.size(), contacts);
				for (const Contact& c : contacts) {
					ApplyContactPosition(c, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data());
					ApplyContactVelocity(c, p.vx.data(), p.vy.data(), p.vz.data(), p.inv_mass.data());
				}
			}
		}

		viewer.DrawScene(ellipsoid);
		viewer.DrawSurface(cloth, colors);
		if (drag.index != -1)
			viewer.DrawMouseSpring(Vec3(p.x[drag.index], p.y[drag.index], p.z[drag.index]));
		std::snprintf(title, sizeof(title), "OpenCloth demo: meshless cloth, %g mm thick, corotation %s, %d CG iterations (Space, B, R)",
		              double(thicknesses[thickness] * 1000), solver.corotated ? "on" : "off", solver.LastIterations());
		viewer.SetTitle(title);
	}
	return 0;
}
