// Last modified: 31 December 2026
// demos/meshless_fem: meshless finite elements on opencloth_core
// (opencloth/meshless_fem.h, #58), the scene of the 0.1 demo
// OpenCloth_MeshlessFEM: a block of 4 x 1 x 1 m sampled by 10 x 5 x 5 points
// ("phyxels"), Young's modulus 1.5 MPa, Poisson's ratio 0.4, 1000 kg/m^3,
// held at its x = 0 end (Mueller, Keiser, Nealen, Pauly, Gross and Alexa,
// "Point Based Animation of Elastic, Plastic and Melting Objects", SCA 2004).
//
// There is no mesh: each phyxel fits the displacements of its ten nearest
// neighbours by moving least squares, which gives its deformation gradient J,
// the strain J^T J - I, the stress and the forces on it and on them. Ten
// leapfrog steps a frame. The surface is drawn only to see the block; the
// phyxels do not use it.
//
// Keys: L the links to each phyxel's neighbours, J each phyxel's J (its
// columns: x red, y green, z blue), R restart. Left drag pulls a phyxel.
//
// It starts with the paper's figure 6 (#97; opencloth/paper_scenes.h), the
// effect of Poisson's ratio: two bars of phyxels, Poisson's ratio 0 and
// 0.49, their ends pulled apart to 1.2 times their length; with 0.49 the
// middle narrows (85 %) and the volume nearly stays (93 %), with 0 neither
// (100 %, 119 %). The third panel is the block at rest. P this scene.
#include "../common/paper_scene_view.h"
#include "../common/viewer.h"

#include "opencloth/contact.h"
#include "opencloth/meshless_fem.h"
#include "opencloth/stepping.h"
#include "opencloth/tet_mesh.h"

#include <cstdio>

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: meshless FEM", argc, argv))
		return 1;
	const Ellipsoid ellipsoid = DemoEllipsoid();		// not in this scene: only the ground
	const Ground ground;

	// the 0.1 demo's points: a 10 x 5 x 5 lattice (a block of 9 x 4 x 4 cells, so
	// that it also has a surface to draw)
	TetBlockDesc d;
	d.nx = 9; d.ny = 4; d.nz = 4;
	d.cell[0] = Real(4.0) / 9; d.cell[1] = d.cell[2] = Real(0.25);
	d.origin[0] = 0; d.origin[1] = Real(3.5); d.origin[2] = Real(-0.5);
	Cloth body;
	MeshlessFem fem;
	fem.young = Real(1.5e6);
	fem.poisson = Real(0.4);
	fem.volume_stiffness = 100;
	fem.damping = 500;		// N s/m on every phyxel, as the 0.1 demo
	std::vector<std::uint32_t> surface_edges;
	std::vector<float> colors;
	auto restart = [&]() {
		body = MakeTetBlock(d);
		for (int j = 0; j <= d.nz; j++)
			for (int k = 0; k <= d.ny; k++)
				body.Pin(TetBlockIndex(d, 0, j, k));
		fem.Init(body.particles, 1000);		// the 0.1 demo's masses: 34 t
		surface_edges = UniqueTriangleEdges(body.triangles);
		colors.assign(3 * body.particles.size(), 0.0f);
		for (std::size_t i = 0; i < body.particles.size(); i++) { colors[3 * i] = 0.85f; colors[3 * i + 1] = 0.45f; colors[3 * i + 2] = 0.25f; }
	};
	restart();
	viewer.SetView(Vec3(2, 3.5f, 0), 8.0f, 20.0f, 15.0f);

	bool links = false, jacobians = false;
	std::vector<MeshlessFem::PhyxelState> states;
	std::vector<Contact> contacts;
	FixedTimeStep stepper(Real(1) / 60, 5);
	std::vector<float> lines;
	char title[160];
	// the paper's figure 6 first (P: this scene, then the figure again)
	PaperSceneRunner papers(viewer, { kMeshlessPoisson });
	while (viewer.NextFrame()) {
		if (papers.Frame(viewer, "meshless FEM")) continue;		// the figure had the frame
		if (papers.Left()) { restart(); viewer.SetView(Vec3(2, 3.5f, 0), 8.0f, 20.0f, 15.0f); }
		if (viewer.KeyPressed(GLFW_KEY_R)) restart();
		if (viewer.KeyPressed(GLFW_KEY_L)) links = !links;
		if (viewer.KeyPressed(GLFW_KEY_J)) jacobians = !jacobians;

		ParticleData& p = body.particles;
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);
		MouseDrag mouse;
		if (drag.index != -1 && p.inv_mass[drag.index] > 0) {
			mouse.index = drag.index;
			mouse.target = drag.target;
			// the 0.1 demo's mouse spring, for phyxels of 100 to 200 kg
			mouse.spring.ks = Real(250000.0);
			mouse.spring.kd = -Real(1400.0);
			mouse.spring.max_force = Real(200000.0);
		}

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep()) {
			for (int s = 0; s < 10; s++) {
				fem.Step(p, Vec3(0, -Real(9.81), 0), mouse, stepper.step / 10);
				contacts.clear();
				FindObstacleContacts(ground, nullptr, Real(0.0), false, Points{ p.x.data(), p.y.data(), p.z.data() }, p.size(), contacts);
				for (const Contact& c : contacts) {
					ApplyContactPosition(c, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data());
					ApplyContactVelocity(c, p.vx.data(), p.vy.data(), p.vz.data(), p.inv_mass.data());
				}
			}
		}

		viewer.DrawScene(ellipsoid, false);
		viewer.DrawSurface(body, colors);
		lines.clear();
		if (links) {
			for (std::size_t i = 0; i < p.size(); i++)
				for (std::uint32_t j : fem.Neighbours(i))
					lines.insert(lines.end(), { float(p.x[i]), float(p.y[i]), float(p.z[i]), float(p.x[j]), float(p.y[j]), float(p.z[j]) });
			viewer.DrawLineList(lines, 0.1f, 0.6f, 0.9f);
		} else {
			for (std::uint32_t i : surface_edges)
				lines.insert(lines.end(), { float(p.x[i]), float(p.y[i]), float(p.z[i]) });
			viewer.DrawLineList(lines, 0.15f, 0.15f, 0.2f);
		}
		if (jacobians) {
			fem.PhyxelStates(p, states);
			for (int c = 0; c < 3; c++) {
				lines.clear();
				for (std::size_t i = 0; i < p.size(); i++) {
					const Vec3 a(p.x[i], p.y[i], p.z[i]), b = a + Real(0.15) * states[i].jacobian.c[c];
					lines.insert(lines.end(), { float(a.x), float(a.y), float(a.z), float(b.x), float(b.y), float(b.z) });
				}
				viewer.DrawLineList(lines, c == 0 ? 1.0f : 0.2f, c == 1 ? 1.0f : 0.2f, c == 2 ? 1.0f : 0.2f);
			}
		}
		if (drag.index != -1)
			viewer.DrawMouseSpring(Vec3(p.x[drag.index], p.y[drag.index], p.z[drag.index]));
		std::snprintf(title, sizeof(title), "OpenCloth demo: meshless FEM, %d phyxels%s%s (L, J, R)", int(p.size()),
		              links ? ", neighbour links" : "", jacobians ? ", Jacobians" : "");
		viewer.SetTitle(title);
	}
	return 0;
}
