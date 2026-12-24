// Last modified: 24 December 2026
// demos/explicit_glsl: the mass-spring cloth with explicit (forward) Euler
// (OpenCloth_ExplicitEuler_GLSL(GPGPU)) or, built with
// OPENCLOTH_SEMI_IMPLICIT, semi-implicit (symplectic) Euler
// (OpenCloth_SemiImplicit_GLSL(GPGPU)), with OPENCLOTH_MIDPOINT midpoint
// (RK2, OpenCloth_Midpoint_GLSL(GPGPU)) and with OPENCLOTH_RK4 classic
// Runge-Kutta (OpenCloth_RK4_GLSL(GPGPU)), simulated in GLSL fragment
// shaders: the 0.1 demos OpenCloth_ExplicitEuler (with its three integrators)
// and OpenCloth_SemiImplicit on the GPU.
// Every particle sums the forces of its own 12 springs (the point-centric
// layout of Georgii and Westermann, "Mass-Spring Systems on the GPU", 2005) and moves on its
// own. The cloth hangs from two corners and falls onto an ellipsoid; drag it
// with the left mouse button.
//
// Each substep is one pass for the forces, the velocities, the positions and
// the obstacles (midpoint: 2 passes, one a stage; RK4: 4), and a pass of
// strain limiting (Provot 1995): explicit Euler, midpoint and RK4 take 48
// substeps a 1/60 s step with the 0.1 demo's springs (kd -1 N s/m),
// semi-implicit Euler 24 (kd -0.25). The passes and their shaders are in
// ../common/gpu_explicit.h, shared with the OpenCloth app's GPU Explicit
// Euler, GPU Semi-implicit Euler, GPU Midpoint and GPU Runge-Kutta; opencloth::GridExplicitEuler (core) is
// the same on the CPU, and the web app has it too (web/app/gpu_method.js).
//
// Command line: --check N runs N steps on the GPU and on the CPU and prints
// the largest distance between them (exit code 1 above 10 cm). The GPU
// computes in float, the CPU in double.
#include "../common/viewer.h"
#include "../common/gpu_explicit.h"
#include "../common/gpu_precompile.h"

#include "opencloth/grid_explicit_euler.h"
#include "opencloth/stepping.h"

#include <cstdlib>
#include <cstring>

using namespace opencloth;

#if defined(OPENCLOTH_SEMI_IMPLICIT)
static const GridExplicitEuler::Integrator kIntegrator = GridExplicitEuler::kSemiImplicitEuler;
static const char* const kTitle = "OpenCloth demo: semi-implicit Euler in GLSL fragment shaders";
#elif defined(OPENCLOTH_MIDPOINT)
static const GridExplicitEuler::Integrator kIntegrator = GridExplicitEuler::kMidpoint;
static const char* const kTitle = "OpenCloth demo: midpoint (RK2) in GLSL fragment shaders";
#elif defined(OPENCLOTH_RK4)
static const GridExplicitEuler::Integrator kIntegrator = GridExplicitEuler::kRK4;
static const char* const kTitle = "OpenCloth demo: Runge-Kutta (RK4) in GLSL fragment shaders";
#else
static const GridExplicitEuler::Integrator kIntegrator = GridExplicitEuler::kExplicitEuler;
static const char* const kTitle = "OpenCloth demo: explicit Euler in GLSL fragment shaders";
#endif
static const bool kSemiImplicit = kIntegrator == GridExplicitEuler::kSemiImplicitEuler;

int main(int argc, char** argv) {
	int check = 0;
	for (int i = 1; i + 1 < argc; i++)
		if (!std::strcmp(argv[i], "--check")) check = std::atoi(argv[i + 1]);

	Viewer viewer;
	if (!viewer.Open(kTitle, argc, argv))
		return 1;
	viewer.ShowNotice();		// compiling shaders, until WarmUpNewPrograms() below

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the 0.1 demos' springs: ks 500/500/600 N/m, kd -1 N s/m (explicit, midpoint, RK4) or
	// -0.25 (semi-implicit), air drag -1.25 /s, strain limiting at 110 %
	GridExplicitEuler params;
	params.integrator = kIntegrator;
	if (kSemiImplicit)
		params.stiffness.kd_struct = params.stiffness.kd_shear = params.stiffness.kd_bend = -Real(0.25);
	params.Init(p, 20, Real(4.0) / 20);
	const int substeps = kSemiImplicit ? 24 : 48;
	gpu_cloth::GpuCloth gpu;
	gpu.Create(cloth, params.side(), params.side());
	gpu_cloth::GpuExplicit expl;
	expl.Create(gpu);
	const gpu_obstacles::Obstacles obstacles = gpu_obstacles::Obstacles::Ellipsoid(ellipsoid, float(params.friction));

	gpu_cloth::WarmUpNewPrograms();		// the shaders compiled now, not in the first steps
	viewer.EndNotice();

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
