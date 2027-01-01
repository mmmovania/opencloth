// Last modified: 1 January 2027
// demos/meshless_cloth_glsl: the meshless cloth (W. Yuan, Y. Chen and
// A. Gagalowicz, "Meshless Virtual Cloth", MIRAGE 2009; Yuan et al.'s MLPG
// paper, CMES 2008) simulated in GLSL fragment shaders: the demo
// cpu_meshless_cloth on the GPU (glsl_meshless_cloth,
// #90). The demos' cloth, held at two corners, falls onto the ellipsoid; drag
// it with the left mouse button.
//
// The cloth is a Kirchhoff-Love thin shell interpolated by radial basis
// functions in its own (u, v) plane (opencloth::MeshlessCloth, which builds
// the shape functions and each node's cell stiffness once, on the CPU). On
// the GPU, each node's rotation is a pass (Higham's iteration); then GPU
// Implicit Euler's passes: once a substep the matrix's blocks R K R^T added
// up for each pair of particles sharing a cell (meshless_cloth/assemble.frag,
// index lists, the blocks in textures), each product of the conjugate
// gradients reading them; the forces gathered from the cells that hold each
// particle. Two substeps of 50 conjugate gradient iterations a 1/60 s step.
// The passes are in ../common/gpu_implicit.h (CreateCells), shared with the
// OpenCloth app's GPU Meshless Cloth; MeshlessCloth::StepGpu is the same on
// the CPU, and the web app has it too (web/app/gpu_method.js).
//
// Command line: --check N runs N steps on the GPU and on the CPU and prints
// the largest distance between them (exit code 1 above 10 cm). The GPU
// computes in float, the CPU in double.
#include "../common/viewer.h"
#include "../common/gpu_implicit.h"
#include "../common/gpu_precompile.h"

#include "opencloth/meshless_cloth.h"
#include "opencloth/stepping.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>

using namespace opencloth;

int main(int argc, char** argv) {
	int check = 0;
	for (int i = 1; i + 1 < argc; i++)
		if (!std::strcmp(argv[i], "--check")) check = std::atoi(argv[i + 1]);

	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: meshless cloth in GLSL fragment shaders", argc, argv))
		return 1;
	viewer.ShowNotice();		// compiling shaders, until WarmUpNewPrograms() below

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;
	MeshlessCloth params;		// the apps' Meshless Cloth: 1000 N/m, 1 mm thick, mass damping 0.5 /s
	params.Init(p, 21, 21, Real(0.2));
	const MouseSpring mouse;
	const Vec3 gravity(0, -Real(9.81), 0);
	const int substeps = 2;

	gpu_cloth::GpuCloth gpu;
	gpu.Create(cloth, 21, 21);
	gpu_cloth::GpuImplicit implicit;
	implicit.Create(gpu);
	implicit.CreateCells(params, p);
	const gpu_obstacles::Obstacles obstacles = gpu_obstacles::Obstacles::Ellipsoid(ellipsoid, float(params.friction));

	gpu_cloth::WarmUpNewPrograms();		// the shaders compiled now, not in the first steps
	viewer.EndNotice();

	if (check > 0) {
		// the same steps on the CPU (MeshlessCloth::StepGpu), then compared
		Cloth ref = DemoCloth();
		MeshlessCloth cpu = params;
		auto collide = [&](Real* x, Real* y, Real* z, std::size_t n) {
			CollideGround(ground, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {});
			CollideEllipsoid(ellipsoid, x, y, z, n, [](std::size_t) {});
		};
		for (int k = 0; k < check; k++) {
			implicit.Step(gpu, params, gravity, mouse, substeps, Real(1) / 60, -1, Vec3(), obstacles);
			for (int s = 0; s < substeps; s++)
				cpu.StepGpu(ref.particles, gravity, mouse, Real(1) / 60 / substeps, -1, Vec3(), collide);
		}
		gpu.Read(p);
		Real worst = 0;
		const ParticleData& q = ref.particles;
		for (std::size_t i = 0; i < p.size(); i++)
			worst = std::max(worst, Length(Vec3(p.x[i] - q.x[i], p.y[i] - q.y[i], p.z[i] - q.z[i])));
		std::printf("%d steps (meshless cloth): GPU and CPU at most %.6f m apart (CPU residual %.2g)\n", check, double(worst), double(cpu.Residual()));
		return worst < Real(0.1) ? 0 : 1;
	}

	FixedTimeStep stepper(Real(1) / 60, 5);
	while (viewer.NextFrame()) {
		// the positions come back to the CPU only for picking: 21 x 21 texels
		gpu.Read(p);
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep())
			implicit.Step(gpu, params, gravity, mouse, substeps, stepper.step, drag.index, drag.target, obstacles);

		viewer.DrawScene(ellipsoid);
		gpu.Draw(viewer.ViewProjection(), true, true, false);
		if (drag.index != -1)
			viewer.DrawMouseSpring(Vec3(p.x[drag.index], p.y[drag.index], p.z[drag.index]));
	}
	return 0;
}
