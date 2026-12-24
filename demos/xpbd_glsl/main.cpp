// Last modified: 24 December 2026
// demos/xpbd_glsl: extended position based dynamics (Macklin, Mueller and
// Chentanez, "XPBD: Position-Based Simulation of Compliant Constrained
// Dynamics", MIG 2016; "Small Steps in Physics Simulation", Macklin et al.,
// SCA 2019) simulated in GLSL fragment shaders: the demo OpenCloth_Demo_xpbd
// on the GPU (OpenCloth_XPBD_GLSL(GPGPU)). The cloth hangs from two corners
// and falls onto an ellipsoid; drag it with the left mouse button.
//
// The springs of the mass-spring demos (ks 500, 500, 600 N/m, kd -0.25 N s/m)
// are distance constraints with compliance 1/ks and their Lagrange
// multipliers in textures. A fragment writes only its own particle, so the
// springs go in 12 groups that share no particle (each of the grid's 6 spring
// directions split by column or row), one pass a group: the CPU's sweep
// (opencloth::XpbdSolver) in another order. J switches to Jacobi, every spring
// at once from the iteration's start in one pass, under-relaxed. 10 substeps
// of 2 iterations a 1/60 s step. The passes and their shaders are in
// ../common/gpu_xpbd.h, shared with the OpenCloth app's GPU XPBD;
// opencloth::GridXpbd (core) is the same on the CPU, and the web app has it
// too (web/app/gpu_method.js).
//
// Keys: Up and Down change the iterations per substep, Left and Right the
// substeps, J Gauss-Seidel or Jacobi (the title shows them).
//
// Command line: --check N runs N steps on the GPU and on the CPU and prints
// the largest distance between them (exit code 1 above 10 cm); --jacobi
// starts with Jacobi. The GPU computes in float, the CPU in double.
#include "../common/viewer.h"
#include "../common/gpu_xpbd.h"
#include "../common/gpu_precompile.h"

#include "opencloth/grid_xpbd.h"
#include "opencloth/stepping.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>

using namespace opencloth;

int main(int argc, char** argv) {
	int check = 0;
	bool jacobi = false;
	for (int i = 1; i < argc; i++) {
		if (!std::strcmp(argv[i], "--check") && i + 1 < argc) check = std::atoi(argv[i + 1]);
		if (!std::strcmp(argv[i], "--jacobi")) jacobi = true;
	}

	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: XPBD in GLSL fragment shaders", argc, argv))
		return 1;
	viewer.ShowNotice();		// compiling shaders, until WarmUpNewPrograms() below

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the springs of the mass-spring demos as constraints; 10 substeps of 2 iterations
	GridXpbd params;
	params.Init(p, 20, Real(4.0) / 20);
	params.jacobi = jacobi;
	int substeps = 10;
	gpu_cloth::GpuCloth gpu;
	gpu.Create(cloth, params.side(), params.side());
	gpu_cloth::GpuXpbd xpbd;
	xpbd.Create(gpu);
	const gpu_obstacles::Obstacles obstacles = gpu_obstacles::Obstacles::Ellipsoid(ellipsoid);

	gpu_cloth::WarmUpNewPrograms();		// the shaders compiled now, not in the first steps
	viewer.EndNotice();

	if (check > 0) {
		// the same steps on the CPU (opencloth::GridXpbd), then compared
		Cloth ref = DemoCloth();
		GridXpbd cpu = params;
		auto collide = [&](Real* x, Real* y, Real* z, std::size_t n) {
			CollideGround(ground, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {});
			CollideEllipsoid(ellipsoid, x, y, z, n, [](std::size_t) {});
		};
		for (int k = 0; k < check; k++) {
			xpbd.Step(gpu, params, substeps, Real(1) / 60, -1, Vec3(), obstacles);
			for (int s = 0; s < substeps; s++)
				cpu.Step(ref.particles, Real(1) / 60 / substeps, -1, Vec3(), collide);
		}
		gpu.Read(p);
		Real worst = 0;
		const ParticleData& q = ref.particles;
		for (std::size_t i = 0; i < p.size(); i++)
			worst = std::max(worst, Length(Vec3(p.x[i] - q.x[i], p.y[i] - q.y[i], p.z[i] - q.z[i])));
		std::printf("%d steps (%s): GPU and CPU at most %.6f m apart\n", check, jacobi ? "Jacobi" : "Gauss-Seidel", double(worst));
		return worst < Real(0.1) ? 0 : 1;
	}

	FixedTimeStep stepper(Real(1) / 60, 5);
	char title[160];
	while (viewer.NextFrame()) {
		if (viewer.KeyPressed(GLFW_KEY_UP)) params.iterations = std::min(100, params.iterations * 2);
		if (viewer.KeyPressed(GLFW_KEY_DOWN)) params.iterations = std::max(1, params.iterations / 2);
		if (viewer.KeyPressed(GLFW_KEY_RIGHT)) substeps = std::min(50, substeps * 2);
		if (viewer.KeyPressed(GLFW_KEY_LEFT)) substeps = std::max(1, substeps / 2);
		if (viewer.KeyPressed(GLFW_KEY_J)) params.jacobi = !params.jacobi;

		// the positions come back to the CPU only for picking: 21 x 21 texels
		gpu.Read(p);
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep())
			xpbd.Step(gpu, params, substeps, stepper.step, drag.index, drag.target, obstacles);

		// the ground and the ellipsoid, then the cloth drawn from its textures
		viewer.DrawScene(ellipsoid);
		gpu.Draw(viewer.ViewProjection(), true, true, false);
		if (drag.index != -1)
			viewer.DrawMouseSpring(Vec3(p.x[drag.index], p.y[drag.index], p.z[drag.index]));
		std::snprintf(title, sizeof(title), "OpenCloth demo: XPBD in GLSL, %d substeps of %d iterations, %s, %d passes a step (arrows, J)", substeps,
		              params.iterations, params.jacobi ? "Jacobi" : "Gauss-Seidel", xpbd.passes);
		viewer.SetTitle(title);
	}
	return 0;
}
