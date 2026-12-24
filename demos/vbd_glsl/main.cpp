// Last modified: 24 December 2026
// demos/vbd_glsl: vertex block descent (Chen, Liu, Yang and Yuksel, "Vertex
// Block Descent", SIGGRAPH 2024) simulated in GLSL fragment shaders: the demo
// OpenCloth_Demo_vbd on the GPU (OpenCloth_VBD_GLSL(GPGPU)). The cloth hangs
// from two corners and falls onto an ellipsoid; drag it with the left mouse
// button.
//
// Implicit Euler's step is the minimum of m/(2h^2)|x - y|^2 plus the cloth's
// energies. VBD moves one particle at a time to the minimum with the others
// held, by a Newton step on its own 3 x 3 block. The particles are coloured
// (i + 2 j) mod 5 so that no spring or triangle has two of a colour: one pass
// a colour moves all its particles at once, the CPU's sweep
// (opencloth::VbdSolver) in another order. The springs of the mass-spring
// demos with kd -0.25 (or, M, StVK triangles with the bending springs); the
// ellipsoid and the ground as penalty contacts; 10 substeps of 2 iterations a
// 1/60 s step, as the CPU VBD. The passes and their shaders are in
// ../common/gpu_vbd.h, shared with the OpenCloth app's GPU VBD;
// opencloth::GridVbd (core) is the same on the CPU, and the web app has it
// too (web/app/gpu_method.js).
//
// Built with OPENCLOTH_AVBD (OpenCloth_AVBD_GLSL(GPGPU)), or with --avbd, it
// is augmented VBD (Giles, Diaz and Yuksel, "Augmented Vertex Block Descent",
// SIGGRAPH 2025) as the CPU AVBD: the structural and shear springs hard (an
// inextensible cloth), the bending springs ramped, the contacts hard with the
// friction cone, each constraint's stiffness and multiplier in textures; 20
// substeps of 2 iterations.
//
// Keys: Up and Down change the iterations per substep, Left and Right the
// substeps, M the material (the title shows them).
//
// Command line: --check N runs N steps on the GPU and on the CPU and prints
// the largest distance between them (exit code 1 above 10 cm); --stvk starts
// with the StVK triangles; --soft (AVBD) the structural and shear springs
// ramped springs, not hard. The GPU computes in float, the CPU in double.
#include "../common/viewer.h"
#include "../common/gpu_vbd.h"
#include "../common/gpu_precompile.h"

#include "opencloth/grid_vbd.h"
#include "opencloth/stepping.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>

using namespace opencloth;

int main(int argc, char** argv) {
	int check = 0;
	bool stvk = false, soft = false;
#ifdef OPENCLOTH_AVBD
	bool augmented = true;
#else
	bool augmented = false;
#endif
	for (int i = 1; i < argc; i++) {
		if (!std::strcmp(argv[i], "--check") && i + 1 < argc) check = std::atoi(argv[i + 1]);
		if (!std::strcmp(argv[i], "--stvk")) stvk = true;
		if (!std::strcmp(argv[i], "--avbd")) augmented = true;
		if (!std::strcmp(argv[i], "--soft")) soft = true;
	}
	const char* name = augmented ? "AVBD" : "VBD";

	Viewer viewer;
	if (!viewer.Open(augmented ? "OpenCloth demo: augmented vertex block descent in GLSL fragment shaders"
	                           : "OpenCloth demo: vertex block descent in GLSL fragment shaders", argc, argv))
		return 1;
	viewer.ShowNotice();		// compiling shaders, until WarmUpNewPrograms() below

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the CPU VBD's: 10 substeps of 2 iterations (AVBD's: 20)
	GridVbd params;
	params.material = stvk ? 1 : 0;
	params.augmented = augmented;
	params.hard = !soft;
	params.Init(p, 21, 21, 1, Real(4.0) / 20);
	int substeps = augmented ? 20 : 10;
	gpu_cloth::GpuCloth gpu;
	gpu.Create(cloth, params.columns(), params.rows());
	gpu_cloth::GpuVbd vbd;
	vbd.Create(gpu, params);
	const gpu_obstacles::Obstacles obstacles = gpu_obstacles::Obstacles::Ellipsoid(ellipsoid);
	params.friction = obstacles.friction;

	gpu_cloth::WarmUpNewPrograms();		// the shaders compiled now, not in the first steps
	viewer.EndNotice();

	if (check > 0) {
		// the same steps on the CPU (opencloth::GridVbd), then compared
		Cloth ref = DemoCloth();
		GridVbd cpu = params;
		auto collide = [&](Real* x, Real* y, Real* z, std::size_t n) {
			CollideGround(ground, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {});
			CollideEllipsoid(ellipsoid, x, y, z, n, [](std::size_t) {});
		};
		for (int k = 0; k < check; k++) {
			vbd.Step(gpu, params, substeps, Real(1) / 60, -1, Vec3(), obstacles);
			for (int s = 0; s < substeps; s++)
				cpu.Step(ref.particles, Real(1) / 60 / substeps, -1, Vec3(), collide);
		}
		gpu.Read(p);
		Real worst = 0;
		const ParticleData& q = ref.particles;
		for (std::size_t i = 0; i < p.size(); i++)
			worst = std::max(worst, Length(Vec3(p.x[i] - q.x[i], p.y[i] - q.y[i], p.z[i] - q.z[i])));
		std::printf("%d steps (%s, %s): GPU and CPU at most %.6f m apart\n", check, name, stvk ? "StVK" : augmented && !soft ? "hard springs" : "springs",
		            double(worst));
		return worst < Real(0.1) ? 0 : 1;
	}

	FixedTimeStep stepper(Real(1) / 60, 5);
	char title[200];
	while (viewer.NextFrame()) {
		if (viewer.KeyPressed(GLFW_KEY_UP)) params.iterations = std::min(100, params.iterations * 2);
		if (viewer.KeyPressed(GLFW_KEY_DOWN)) params.iterations = std::max(1, params.iterations / 2);
		if (viewer.KeyPressed(GLFW_KEY_RIGHT)) substeps = std::min(50, substeps * 2);
		if (viewer.KeyPressed(GLFW_KEY_LEFT)) substeps = std::max(1, substeps / 2);
		if (viewer.KeyPressed(GLFW_KEY_M)) params.material = 1 - params.material;

		// the positions come back to the CPU only for picking: 21 x 21 texels
		gpu.Read(p);
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep())
			vbd.Step(gpu, params, substeps, stepper.step, drag.index, drag.target, obstacles);

		// the ground and the ellipsoid, then the cloth drawn from its textures
		viewer.DrawScene(ellipsoid);
		gpu.Draw(viewer.ViewProjection(), true, true, false);
		if (drag.index != -1)
			viewer.DrawMouseSpring(Vec3(p.x[drag.index], p.y[drag.index], p.z[drag.index]));
		std::snprintf(title, sizeof(title), "OpenCloth demo: %s in GLSL, %s, %d substeps of %d iterations, 5 colours, %d passes a step (arrows, M)",
		              name, params.material ? "StVK" : augmented && params.hard ? "hard springs" : "springs", substeps, params.iterations, vbd.passes);
		viewer.SetTitle(title);
	}
	return 0;
}
