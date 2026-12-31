// Last modified: 31 December 2026
// demos/ipc: incremental potential contact (Li et al. 2020), on
// opencloth_core. The cloth hangs from two corners and falls onto an
// ellipsoid; drag it with the left mouse button.
//
// It starts with the IPC paper's figure 14 (#97; opencloth/paper_scenes.h):
// a mat in the air, its left and right edges clamped and turned opposite
// ways, 8 turns in 16 s (N: 40 s), the clamps moving in as they turn; the
// mat coils into a rope against itself with no crossings. The left panel
// keeps the mat at 2 turns. The title gives the turns, the crossings and
// the Newton iterations. V the grey mesh or the stretch, R restarts, the
// mouse drags, P this scene.
//
// A step of IPC is one minimisation (opencloth/ipc.h): Newton on
//     E(x) = 1/(2h^2) |x - x^|_M^2 + springs(x) + kappa sum b(d)
// where x^ = x + h v + h^2 g and b is the barrier on each pair's distance d
// (point-triangle, edge-edge, and the obstacles), zero beyond dhat and
// infinite at 0. The line search never takes a step on which any pair
// would touch, so the cloth never passes through itself or the ellipsoid.
#include "../common/paper_scene_view.h"
#include "../common/viewer.h"

#include "opencloth/ipc.h"
#include "opencloth/stepping.h"

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: incremental potential contact", argc, argv))
		return 1;

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the 0.1 demo's springs; the ground and the ellipsoid as barriers
	// (the ellipsoid a centimetre larger, so the cloth is drawn on it)
	IpcSolver solver;
	solver.dhat = Real(0.01);
	solver.ground = ground.height;
	solver.ground_friction = Real(0.2);
	IpcEllipsoid e;
	e.inverse = ellipsoid.inverse;
	e.radius = ellipsoid.radius * Real(1.02);
	e.friction = Real(0.2);
	solver.ellipsoids.push_back(e);
	SpringStiffness k;
	solver.Init(cloth, MakeSprings(cloth, k));

	// the mouse's spring as an external force
	const MouseSpring mouse;
	Vec3Array forces;
	forces.resize(p.size());
	FixedTimeStep stepper(Real(1) / 60, 5);

	// IPC's figure 14 first (P: this scene, then the figure again)
	PaperSceneRunner papers(viewer, { kIpcTwist });
	while (viewer.NextFrame()) {
		if (papers.Frame(viewer, "IPC")) continue;		// the figure had the frame
		if (papers.Left()) {
			cloth = DemoCloth();
			solver.Init(cloth, MakeSprings(cloth, k));
		}
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep()) {
			const Vec3Array* external = nullptr;
			if (drag.index != -1 && p.inv_mass[drag.index] > 0) {
				const std::size_t m = std::size_t(drag.index);
				for (std::size_t i = 0; i < p.size(); i++) forces.x[i] = forces.y[i] = forces.z[i] = 0;
				const Vec3 x(p.x[m], p.y[m], p.z[m]), v(p.vx[m], p.vy[m], p.vz[m]);
				const Vec3 f = mouse.ks * (drag.target - x) + mouse.kd * v;
				forces.x[m] = f.x; forces.y[m] = f.y; forces.z[m] = f.z;
				external = &forces;
			}
			// one Newton solve a step, with the contacts inside it
			solver.Step(p, stepper.step, external);
		}

		viewer.Draw(cloth, ellipsoid);
	}
	return 0;
}
