// Last modified: 24 December 2026
// demos/pbd_glsl (OpenCloth_PBD_GLSL(GPGPU)): position-based cloth simulated
// in GLSL fragment shaders, after Simon Green, "Stupid OpenGL Shader Tricks",
// NVIDIA, Game Developers Conference 2003, which runs Thomas Jakobsen's
// Verlet with constraints ("Advanced Character Physics", GDC 2001) on the GPU.
// The cloth hangs from two corners and falls onto an ellipsoid; drag it with
// the left mouse button.
//
// The particles live in float textures, one texel per particle. Every pass
// draws one full-screen triangle into a framebuffer whose fragment shader
// computes one texel of the result (ping-pong between textures):
//   1. integrate: Verlet, x' = x + damping (x - x_prev) + g h^2
//   2. constraints, 'iterations' passes: each particle moves towards the rest
//      lengths of its structural, shear and bending neighbours, from the
//      positions of the last pass (Jacobi), and towards the mouse; then the
//      ground and the ellipsoid push it out
//   3. normals from the neighbours' positions
//   4. drawing: the vertex shader reads each vertex from the textures
// The GPU solver and its shaders are in ../common/gpu_cloth.h, shared with the
// OpenCloth app's GPU PBD method; opencloth::JacobiVerlet (core) is the
// same on the CPU, and the web app has it too (web/app/gpu_method.js).
//
// Command line: --check N runs N steps on the GPU and on the CPU and prints
// the largest distance between them (exit code 1 above 5 cm). The GPU computes
// in float, the CPU in double: about 1 mm apart before and after contact, up
// to a few cm while the cloth slides over the ellipsoid, which amplifies the
// rounding.
#include "../common/viewer.h"
#include "../common/gpu_cloth.h"
#include "../common/gpu_precompile.h"

#include "opencloth/jacobi_verlet.h"
#include "opencloth/stepping.h"

#include <cstdlib>
#include <cstring>
#include <utility>

using namespace opencloth;


int main(int argc, char** argv) {
	int check = 0;
	for (int i = 1; i + 1 < argc; i++)
		if (!std::strcmp(argv[i], "--check")) check = std::atoi(argv[i + 1]);

	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: PBD in GLSL fragment shaders (GDC 2003)", argc, argv))
		return 1;
	viewer.ShowNotice();		// compiling shaders, until WarmUpNewPrograms() below

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the paper's model with our neighbours: no masses, 4 substeps of 20 passes
	JacobiVerlet params;
	params.Init(p, 20, Real(4.0) / 20);
	const int substeps = 4;
	gpu_cloth::GpuCloth gpu;
	gpu.Create(cloth, params.side(), params.side());

	gpu_cloth::WarmUpNewPrograms();		// the shaders compiled now, not in the first steps
	viewer.EndNotice();

	if (check > 0) {
		// the same steps on the CPU (opencloth::JacobiVerlet), then compared
		Cloth ref = DemoCloth();
		JacobiVerlet cpu = params;
		auto collide = [&](Real* x, Real* y, Real* z, std::size_t n) {
			CollideGround(ground, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {});
			CollideEllipsoid(ellipsoid, x, y, z, n, [](std::size_t) {});
		};
		for (int k = 0; k < check; k++) {
			gpu.Step(params, substeps, Real(1) / 60, -1, Vec3(), gpu_obstacles::Obstacles::Ellipsoid(ellipsoid));
			for (int s = 0; s < substeps; s++)
				cpu.Step(ref.particles, Real(1) / 60 / substeps, -1, Vec3(), collide);
		}
		gpu.Read(p);
		Real worst = 0;
		const ParticleData& q = ref.particles;
		for (std::size_t i = 0; i < p.size(); i++)
			worst = std::max(worst, Length(Vec3(p.x[i] - q.x[i], p.y[i] - q.y[i], p.z[i] - q.z[i])));
		std::printf("%d steps: GPU and CPU at most %.6f m apart\n", check, double(worst));
		return worst < Real(0.05) ? 0 : 1;
	}

	FixedTimeStep stepper(Real(1) / 60, 5);
	while (viewer.NextFrame()) {
		// the positions come back to the CPU only for picking: 21 x 21 texels
		gpu.Read(p);
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep())
			gpu.Step(params, substeps, stepper.step, drag.index, drag.target, gpu_obstacles::Obstacles::Ellipsoid(ellipsoid));

		// the ground and the ellipsoid, then the cloth drawn from its textures
		viewer.DrawScene(ellipsoid);
		gpu.Draw(viewer.ViewProjection(), true, true, false);
		if (drag.index != -1)
			viewer.DrawMouseSpring(Vec3(p.x[drag.index], p.y[drag.index], p.z[drag.index]));
	}
	return 0;
}
