// Last modified: 17 December 2026
// demos/corotated_fem: corotated linear finite elements on opencloth_core
// (opencloth/corotated_fem.h, #57), in two scenes:
//
//   1  the 0.1 demo OpenCloth_CoRotated_Linear_FEM: a beam of 10 x 3 x 3
//      cubes of 10 cm, 450 tetrahedra, Young's modulus 5 MPa, Poisson's ratio
//      0.33, 1000 kg/m^3, plastic, held at its x = 0 end (after Erleben et
//      al., "Physics-Based Animation", chapter 10)
//   2  the cloth of the other demos as 800 triangle membranes (Etzmuss,
//      Keckeisen and Strasser, Pacific Graphics 2003), with bending springs
//
// Each element's rotation R is taken out (polar decomposition of its
// deformation gradient), the linear force computed in its rest frame and
// turned back: f = -R K (R^T x - x_rest). Implicit Euler (one step a frame for
// the beam, four for the cloth), solved with conjugate gradients.
//
// Keys: 1 and 2 the scenes, Space stiffness warping on or off (off, a turning
// element counts as deformed: the beam swells as it sags), P plasticity, R
// restart. Left drag pulls a particle.
#include "../common/viewer.h"

#include "opencloth/contact.h"
#include "opencloth/corotated_fem.h"
#include "opencloth/stepping.h"
#include "opencloth/tet_mesh.h"

#include <cstdio>

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: corotated FEM", argc, argv))
		return 1;
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	int scene = 1;
	for (int i = 1; i < argc; i++)
		if (std::string(argv[i]) == "--cloth") scene = 2;

	Cloth body;
	CorotatedFem fem;
	std::vector<std::uint32_t> surface_edges;
	std::vector<float> colors;
	auto restart = [&]() {
		if (scene == 1) {
			const TetBlockDesc d;		// the 0.1 demo's block
			body = MakeTetBlock(d);
			for (int j = 0; j <= d.nz; j++)
				for (int k = 0; k <= d.ny; k++)
					body.Pin(TetBlockIndex(d, 0, j, k));
			fem.plasticity = true;
			fem.mass_damping = 1;
			fem.InitTets(body, Real(5e6), Real(0.33));
			viewer.SetView(Vec3(Real(0.5), Real(0.6), 0), 2.5f, 20.0f, 15.0f);
		} else {
			body = DemoCloth();
			fem.plasticity = false;
			fem.mass_damping = Real(0.5);
			fem.InitTriangles(body, Real(1000.0), Real(0.3), Real(600.0), -Real(2.0));
			viewer.SetView(Vec3(0, Real(2.5), Real(1.5)), 9.0f, 30.0f, 20.0f);
		}
		surface_edges = UniqueTriangleEdges(body.triangles);
		colors.assign(3 * body.particles.size(), 0.0f);
		for (std::size_t i = 0; i < body.particles.size(); i++) { colors[3 * i] = 0.85f; colors[3 * i + 1] = 0.45f; colors[3 * i + 2] = 0.25f; }
	};
	restart();

	std::vector<Contact> contacts;
	FixedTimeStep stepper(Real(1) / 60, 5);
	std::vector<float> lines;
	char title[160];
	while (viewer.NextFrame()) {
		if (viewer.KeyPressed(GLFW_KEY_1)) { scene = 1; restart(); }
		if (viewer.KeyPressed(GLFW_KEY_2)) { scene = 2; restart(); }
		if (viewer.KeyPressed(GLFW_KEY_R)) restart();
		if (viewer.KeyPressed(GLFW_KEY_SPACE)) fem.stiffness_warping = !fem.stiffness_warping;
		if (viewer.KeyPressed(GLFW_KEY_P)) fem.plasticity = !fem.plasticity;

		ParticleData& p = body.particles;
		const Drag& drag = viewer.UpdateDrag(p, scene == 1 ? 0.05f : 0.1f);
		MouseDrag mouse;
		if (drag.index != -1 && p.inv_mass[drag.index] > 0) {
			mouse.index = drag.index;
			mouse.target = drag.target;
			mouse.spring.max_force = scene == 1 ? Real(2000.0) : Real(100.0);		// the beam weighs 90 kg
			mouse.spring.ks = scene == 1 ? Real(5000.0) : Real(200.0);
		}

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep()) {
			// implicit steps (the cloth 4 a frame, so that it does not land deep in
			// the ellipsoid): elastic, plastic and bending forces, gravity, the mouse
			const int substeps = scene == 1 ? 1 : 4;
			for (int s = 0; s < substeps; s++) {
				fem.Step(p, Vec3(0, -Real(9.81), 0), mouse, stepper.step / substeps);
				// the ground and the ellipsoid, as contacts that stop the velocity into them
				contacts.clear();
				FindObstacleContacts(ground, &ellipsoid, Real(0.2), false, Points{ p.x.data(), p.y.data(), p.z.data() }, p.size(), contacts);
				for (const Contact& c : contacts) {
					ApplyContactPosition(c, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data());
					ApplyContactVelocity(c, p.vx.data(), p.vy.data(), p.vz.data(), p.inv_mass.data());
				}
			}
		}

		viewer.DrawScene(ellipsoid);
		viewer.DrawSurface(body, colors);
		lines.clear();
		for (std::uint32_t i : surface_edges)
			lines.insert(lines.end(), { float(p.x[i]), float(p.y[i]), float(p.z[i]) });
		viewer.DrawLineList(lines, 0.15f, 0.15f, 0.2f);
		if (drag.index != -1)
			viewer.DrawMouseSpring(Vec3(p.x[drag.index], p.y[drag.index], p.z[drag.index]));
		std::snprintf(title, sizeof(title), "OpenCloth demo: corotated FEM, %s, stiffness warping %s%s (1, 2, Space, P, R)",
		              scene == 1 ? "450 tetrahedra" : "800 triangles", fem.stiffness_warping ? "on" : "off",
		              scene == 1 ? (fem.plasticity ? ", plastic" : ", elastic") : "");
		viewer.SetTitle(title);
	}
	return 0;
}
