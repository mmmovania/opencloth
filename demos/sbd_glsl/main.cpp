// Last modified: 24 December 2026
// demos/sbd_glsl: strain based dynamics (Mueller, Chentanez, Kim and Macklin,
// "Strain Based Dynamics", SCA 2014; M. M. Movania, "Simulating Soft Bodies
// Using Strain Based Dynamics", Game Engine Gems 3, 2016) simulated in GLSL
// fragment shaders: the demo OpenCloth_Demo_sbd on the GPU
// (OpenCloth_SBD_GLSL(GPGPU)). The cloth hangs from two corners and falls
// onto an ellipsoid; drag it with the left mouse button.
//
// SBD constrains each triangle's strain in the material's own directions:
// stretch along the warp and the weft, shear between them, optionally the
// area (stiffness per step 1, 1, 1, 0), with PBD's triangle bending (0.5) on
// the row and column triples. A fragment writes only its own particle, so the
// triangles go in 8 groups that share no particle (the quads of one column
// and row parity, one of their two triangles) and the triples in 6, one pass
// a group: the CPU's sweep (opencloth::SbdSolver) in another order. J
// switches to Jacobi, every constraint at once from the iteration's start in
// one pass, the corrections averaged. One step of 10 iterations a 1/60 s
// step, as the CPU demo. The passes and their shaders are in
// ../common/gpu_sbd.h, shared with the OpenCloth app's GPU SBD;
// opencloth::GridSbd (core) is the same on the CPU, and the web app has it
// too (web/app/gpu_method.js).
//
// Keys: Up and Down change the iterations per substep, Left and Right the
// substeps, J Gauss-Seidel or Jacobi (the title shows them).
//
// Command line: --check N runs N steps on the GPU and on the CPU and prints
// the largest distance between them (exit code 1 above 10 cm); --jacobi
// starts with Jacobi. The GPU computes in float, the CPU in double.
#include "../common/viewer.h"
#include "../common/gpu_sbd.h"
#include "../common/gpu_precompile.h"

#include "opencloth/grid_sbd.h"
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
	if (!viewer.Open("OpenCloth demo: SBD in GLSL fragment shaders", argc, argv))
		return 1;
	viewer.ShowNotice();		// compiling shaders, until WarmUpNewPrograms() below

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the CPU demo's: one step of 10 iterations
	GridSbd params;
	params.Init(p, 21, 21);
	params.jacobi = jacobi;
	int substeps = 1;
	gpu_cloth::GpuCloth gpu;
	gpu.Create(cloth, params.columns(), params.rows());
	gpu_cloth::GpuSbd sbd;
	sbd.Create(gpu, params);
	const gpu_obstacles::Obstacles obstacles = gpu_obstacles::Obstacles::Ellipsoid(ellipsoid);

	gpu_cloth::WarmUpNewPrograms();		// the shaders compiled now, not in the first steps
	viewer.EndNotice();

	if (check > 0) {
		// the same steps on the CPU (opencloth::GridSbd), then compared
		Cloth ref = DemoCloth();
		GridSbd cpu = params;
		auto collide = [&](Real* x, Real* y, Real* z, std::size_t n) {
			CollideGround(ground, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {});
			CollideEllipsoid(ellipsoid, x, y, z, n, [](std::size_t) {});
		};
		for (int k = 0; k < check; k++) {
			sbd.Step(gpu, params, substeps, Real(1) / 60, -1, Vec3(), obstacles);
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
		if (viewer.KeyPressed(GLFW_KEY_RIGHT)) substeps = std::min(32, substeps * 2);
		if (viewer.KeyPressed(GLFW_KEY_LEFT)) substeps = std::max(1, substeps / 2);
		if (viewer.KeyPressed(GLFW_KEY_J)) params.jacobi = !params.jacobi;

		// the positions come back to the CPU only for picking: 21 x 21 texels
		gpu.Read(p);
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep())
			sbd.Step(gpu, params, substeps, stepper.step, drag.index, drag.target, obstacles);

		// the ground and the ellipsoid, then the cloth drawn from its textures
		viewer.DrawScene(ellipsoid);
		gpu.Draw(viewer.ViewProjection(), true, true, false);
		if (drag.index != -1)
			viewer.DrawMouseSpring(Vec3(p.x[drag.index], p.y[drag.index], p.z[drag.index]));
		std::snprintf(title, sizeof(title), "OpenCloth demo: SBD in GLSL, %d substeps of %d iterations, %s, %d passes a step (arrows, J)", substeps,
		              params.iterations, params.jacobi ? "Jacobi" : "Gauss-Seidel", sbd.passes);
		viewer.SetTitle(title);
	}
	return 0;
}
