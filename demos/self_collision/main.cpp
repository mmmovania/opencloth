// Last modified: 16 December 2026
// demos/self_collision: position based dynamics with self-collision (#49), on
// opencloth_core: the cloth never passes through itself. Three scenes (keys
// 1, 2, 3; --scene N on the command line):
//   1  the 0.1 demos' cloth on the ellipsoid: drag a corner over it and fold
//      the cloth onto itself
//   2  a ribbon 0.3 x 6 m falling onto the ground, folding over in a pile
//   3  a 1.5 x 3 m cloth dropped hanging onto the ellipsoid, folding over it
//      and piling up on the ground
// B shows the BVH over the triangles and V picks its level (the boxes of
// one level of the tree, from the root to the leaves); R restarts the scene.
//
// Each substep: PBD predicts the positions and projects the constraints, the
// ellipsoid pushes them out, and then opencloth::SelfCollision looks at how
// every particle moved, from where it was to where PBD put it: every vertex
// passing through a triangle, or edge through an edge, on the way or ending
// closer than the thickness (continuous collision detection, CCD), is pushed
// back apart; what still crosses after a few passes goes back to where it was
// (the fail-safe). The broad phase is a BVH over the triangles and one over
// the edges, refitted every substep. The 0.1 demo OpenCloth_PBD_SelfCollision_CCD
// (v0.1_demos/) does the same in one file; this one has it from the core
// (opencloth/ccd.h, broad_phase.h, contact.h, proximity.h).
#include "../common/viewer.h"

#include "opencloth/ccd.h"
#include "opencloth/contact.h"
#include "opencloth/pbd.h"
#include "opencloth/stepping.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>

using namespace opencloth;

namespace {

// the cloth of each scene
Cloth MakeScene(int scene) {
	if (scene == 1)
		return DemoCloth();
	GridDesc g;
	if (scene == 2) {		// a ribbon hanging down, a little tilted, held nowhere
		g.nx = 4; g.ny = 80;
		g.size_u = Real(0.3); g.size_v = 6;
		g.origin[0] = -Real(0.15); g.origin[1] = Real(6.4); g.origin[2] = 0;
		g.axis_v[0] = Real(0.1); g.axis_v[1] = -Real(0.99); g.axis_v[2] = Real(0.1);
	} else {				// a 1.5 x 3 m cloth hanging down above the ellipsoid, held nowhere
		g.nx = 15; g.ny = 30;
		g.size_u = Real(1.5); g.size_v = 3;
		g.origin[0] = -Real(0.75); g.origin[1] = Real(6.5); g.origin[2] = Real(0.1);
		g.axis_v[0] = Real(0.05); g.axis_v[1] = -Real(0.99); g.axis_v[2] = Real(0.15);
	}
	return MakeGrid(g);
}

}	// namespace

int main(int argc, char** argv) {
	int scene = 1;
	for (int i = 1; i + 1 < argc; i++)
		if (!std::strcmp(argv[i], "--scene")) scene = std::atoi(argv[i + 1]);
	if (scene < 1 || scene > 3) scene = 1;

	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: PBD with self-collision (1, 2, 3: scene; B: BVH; V: its level; R: restart)", argc, argv))
		return 1;

	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground(0, Real(0.5));		// a little friction, so the ribbon piles up
	Cloth cloth;
	PbdSolver solver;
	SelfCollision self;
	const int substeps = 2;
	auto restart = [&]() {
		cloth = MakeScene(scene);
		solver = PbdSolver();
		solver.iterations = 10;
		solver.Init(cloth, 1.0f, 0.5f);
		self.Init(cloth);		// a refitted BVH
		self.thickness = Real(0.01);
		self.max_correction = Real(0.02);
	};
	restart();

	const Real k_mouse = IterationStiffness(0.5f, solver.iterations);
	std::vector<Contact> contacts;
	std::vector<float> boxes;
	bool show_bvh = false;
	int level = 3;
	FixedTimeStep stepper(Real(1) / 60, 5);

	while (viewer.NextFrame()) {
		for (int k = 1; k <= 3; k++)
			if (viewer.KeyPressed(GLFW_KEY_0 + k)) { scene = k; restart(); }
		if (viewer.KeyPressed(GLFW_KEY_R)) restart();
		if (viewer.KeyPressed(GLFW_KEY_B)) show_bvh = !show_bvh;
		if (viewer.KeyPressed(GLFW_KEY_V)) level = (level + 1) % 12;

		ParticleData& p = cloth.particles;
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);
		PbdMouse mouse;
		if (drag.index != -1 && p.inv_mass[drag.index] > 0) {
			mouse.index = drag.index;
			mouse.target = drag.target;
			mouse.k_prime = k_mouse;
		}

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep()) {
			const Real h = stepper.step / substeps;
			Vec3Array& q = solver.predicted;
			for (int s = 0; s < substeps; s++) {
				// predict, then the constraints (and the ground)
				solver.Predict(p, h);
				solver.Project(p, mouse, ground);
				// the ellipsoid pushes q out (scenes 1 and 3)
				if (scene != 2) {
					contacts.clear();
					FindObstacleContacts(Ground(-1e30f), &ellipsoid, 0, false, Points{ q.x.data(), q.y.data(), q.z.data() },
					                     q.size(), contacts);
					for (const Contact& c : contacts)
						ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
				}
				// self-collision, from where the particles are (p) to where PBD
				// put them (q): pushed apart, or put back
				self.Resolve(Points{ p.x.data(), p.y.data(), p.z.data() }, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
				// v = (q - x) / h, x = q
				solver.Finish(p, h);
			}
		}

		viewer.Draw(cloth, ellipsoid, scene != 2);
		// one level of the BVH over the triangles: its boxes cover the triangles
		// and how far they move in a substep
		if (show_bvh) {
			const auto* bvh = dynamic_cast<const BvhBroadPhase*>(&self.broad_phase());
			if (bvh) {
				boxes.clear();
				const int depth = bvh->triangle_tree().depth(), shown = level < depth ? level : depth;
				bvh->triangle_tree().ForEachNode([&](const Box& b, int d, bool leaf) {
					if (d == shown || (leaf && d < shown)) AppendBoxLines(b, boxes);
				});
				viewer.DrawLineList(boxes, 0.4f, 0.9f, 0.8f);
			}
		}
	}
	return 0;
}
