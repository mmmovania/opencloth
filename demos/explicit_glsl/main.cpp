// Last modified: 24 December 2026
// demos/explicit_glsl: the mass-spring cloth with explicit (forward) Euler
// (OpenCloth_ExplicitEuler_GLSL(GPGPU)) or, built with
// OPENCLOTH_SEMI_IMPLICIT, semi-implicit (symplectic) Euler
// (OpenCloth_SemiImplicit_GLSL(GPGPU)), simulated in GLSL fragment shaders:
// the 0.1 demos OpenCloth_ExplicitEuler and OpenCloth_SemiImplicit on the GPU.
// Every particle sums the forces of its own 12 springs (the point-centric
// layout of Georgii and Westermann, "Mass-Spring Systems on the GPU", 2005) and moves on its
// own. The cloth hangs from two corners and falls onto an ellipsoid; drag it
// with the left mouse button.
//
// Each substep is one pass for the forces, the velocities, the positions and
// the obstacles, and a pass of strain limiting (Provot 1995): explicit Euler
// takes 48 substeps a 1/60 s step with the 0.1 demo's springs (kd -1 N s/m),
// semi-implicit Euler 24 (kd -0.25). The passes and their shaders are in
// ../common/gpu_explicit.h, shared with the OpenCloth app's GPU Explicit
// Euler and GPU Semi-implicit Euler; opencloth::GridExplicitEuler (core) is
// the same on the CPU, and the web app has it too (web/app/gpu_method.js).
//
// Command line: --check N runs N steps on the GPU and on the CPU and prints
// the largest distance between them (exit code 1 above 10 cm). The GPU
// computes in float, the CPU in double.
#include "../common/viewer.h"
#include "../common/gpu_explicit.h"

#include "opencloth/grid_explicit_euler.h"
#include "opencloth/stepping.h"

#include <cstdlib>
#include <cstring>

using namespace opencloth;

#ifdef OPENCLOTH_SEMI_IMPLICIT
static const bool kSemiImplicit = true;
static const char* const kTitle = "OpenCloth demo: semi-implicit Euler in GLSL fragment shaders";
#else
static const bool kSemiImplicit = false;
static const char* const kTitle = "OpenCloth demo: explicit Euler in GLSL fragment shaders";
#endif

int main(int argc, char** argv) {
	int check = 0;
	for (int i = 1; i + 1 < argc; i++)
		if (!std::strcmp(argv[i], "--check")) check = std::atoi(argv[i + 1]);

	Viewer viewer;
	if (!viewer.Open(kTitle, argc, argv))
		return 1;

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the 0.1 demos' springs: ks 500/500/600 N/m, kd -1 N s/m (explicit) or
	// -0.25 (semi-implicit), air drag -1.25 /s, strain limiting at 110 %
	GridExplicitEuler params;
	params.semi_implicit = kSemiImplicit;
	if (kSemiImplicit)
		params.stiffness.kd_struct = params.stiffness.kd_shear = params.stiffness.kd_bend = -Real(0.25);
	params.Init(p, 20, Real(4.0) / 20);
	const int substeps = kSemiImplicit ? 24 : 48;
	gpu_cloth::GpuCloth gpu;
	gpu.Create(cloth, params.side(), params.side());
	gpu_cloth::GpuExplicit expl;
	expl.Create(gpu);
	const gpu_obstacles::Obstacles obstacles = gpu_obstacles::Obstacles::Ellipsoid(ellipsoid, float(params.friction));

	if (check > 0) {
		// the same steps on the CPU (opencloth::GridExplicitEuler), then compared
		Cloth ref = DemoCloth();
		GridExplicitEuler cpu = params;
		auto collide = [&](Real* x, Real* y, Real* z, std::size_t n) {
			CollideGround(ground, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {});
			CollideEllipsoid(ellipsoid, x, y, z, n, [](std::size_t) {});
		};
		for (int k = 0; k < check; k++) {
			expl.Step(gpu, params, substeps, Real(1) / 60, -1, Vec3(), obstacles);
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
			expl.Step(gpu, params, substeps, stepper.step, drag.index, drag.target, obstacles);

		// the ground and the ellipsoid, then the cloth drawn from its textures
		viewer.DrawScene(ellipsoid);
		gpu.Draw(viewer.ViewProjection(), true, true, false);
		if (drag.index != -1)
			viewer.DrawMouseSpring(Vec3(p.x[drag.index], p.y[drag.index], p.z[drag.index]));
	}
	return 0;
}
