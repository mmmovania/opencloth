// Last modified: 24 December 2026
// demos/imex_glsl: the mass-spring cloth with implicit-explicit (IMEX)
// integration (Desbrun, Schröder and Barr, "Interactive Animation of
// Structured Deformable Objects", Graphics Interface 1999) simulated in GLSL
// fragment shaders: the 0.1 demo OpenCloth_IMEX on the GPU
// (OpenCloth_IMEX_GLSL(GPGPU)). The cloth hangs from two corners and falls
// onto an ellipsoid; drag it with the left mouse button.
//
// Each substep filters the forces through A = M + h^2 L, solved by
// conjugate gradients in fragment shaders (the CPU factors it once; a
// fragment shader cannot back-substitute), removes the rotation the filter
// adds and applies the springs' damping exactly, spring group by spring
// group: 8 substeps a 1/60 s step with the 0.1 demo's springs (kd -2 N s/m).
// The passes and their shaders are in ../common/gpu_imex.h, shared with the
// OpenCloth app's GPU IMEX; opencloth::GridImex (core) is the same on the CPU,
// and the web app has it too (web/app/gpu_method.js).
//
// Command line: --check N runs N steps on the GPU and on the CPU and prints
// the largest distance between them (exit code 1 above 10 cm). The GPU
// computes in float, the CPU in double.
#include "../common/viewer.h"
#include "../common/gpu_imex.h"
#include "../common/gpu_precompile.h"

#include "opencloth/grid_imex.h"
#include "opencloth/stepping.h"

#include <cstdlib>
#include <cstring>

using namespace opencloth;

int main(int argc, char** argv) {
	int check = 0;
	for (int i = 1; i + 1 < argc; i++)
		if (!std::strcmp(argv[i], "--check")) check = std::atoi(argv[i + 1]);

	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: IMEX in GLSL fragment shaders", argc, argv))
		return 1;
	viewer.ShowNotice();		// compiling shaders, until WarmUpNewPrograms() below

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the 0.1 demo's springs: ks 500/500/600 N/m, kd -2 N s/m, air drag
	// -1.25 /s, strain limiting at 110 %; 8 substeps
	GridImex params;
	params.Init(p, 20, Real(4.0) / 20);
	const int substeps = 8;
	gpu_cloth::GpuCloth gpu;
	gpu.Create(cloth, params.side(), params.side());
	gpu_cloth::GpuImex imex;
	imex.Create(gpu);
	const gpu_obstacles::Obstacles obstacles = gpu_obstacles::Obstacles::Ellipsoid(ellipsoid, float(params.friction));

	gpu_cloth::WarmUpNewPrograms();		// the shaders compiled now, not in the first steps
	viewer.EndNotice();

	if (check > 0) {
		// the same steps on the CPU (opencloth::GridImex), then compared
		Cloth ref = DemoCloth();
		GridImex cpu = params;
		auto collide = [&](Real* x, Real* y, Real* z, std::size_t n) {
			CollideGround(ground, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {});
			CollideEllipsoid(ellipsoid, x, y, z, n, [](std::size_t) {});
		};
		for (int k = 0; k < check; k++) {
			imex.Step(gpu, params, substeps, Real(1) / 60, -1, Vec3(), obstacles);
			for (int s = 0; s < substeps; s++)
				cpu.Step(ref.particles, Real(1) / 60 / substeps, -1, Vec3(), collide);
		}
		gpu.Read(p);
		Real worst = 0;
		const ParticleData& q = ref.particles;
		for (std::size_t i = 0; i < p.size(); i++)
			worst = std::max(worst, Length(Vec3(p.x[i] - q.x[i], p.y[i] - q.y[i], p.z[i] - q.z[i])));
		std::printf("%d steps: GPU and CPU at most %.6f m apart\n", check, double(worst));
		return worst < Real(0.1) ? 0 : 1;
	}

	FixedTimeStep stepper(Real(1) / 60, 5);
	while (viewer.NextFrame()) {
		// the positions come back to the CPU only for picking: 21 x 21 texels
		gpu.Read(p);
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep())
			imex.Step(gpu, params, substeps, stepper.step, drag.index, drag.target, obstacles);

		// the ground and the ellipsoid, then the cloth drawn from its textures
		viewer.DrawScene(ellipsoid);
		gpu.Draw(viewer.ViewProjection(), true, true, false);
		if (drag.index != -1)
			viewer.DrawMouseSpring(Vec3(p.x[drag.index], p.y[drag.index], p.z[drag.index]));
	}
	return 0;
}
