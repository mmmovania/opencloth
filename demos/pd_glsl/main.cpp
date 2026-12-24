// Last modified: 24 December 2026
// demos/pd_glsl: projective dynamics (Liu, Bargteil, O'Brien and Kavan, "Fast
// Simulation of Mass-Spring Systems", SIGGRAPH Asia 2013; Bouaziz, Martin,
// Liu, Kavan and Pauly, "Projective Dynamics", SIGGRAPH 2014) simulated in
// GLSL fragment shaders, the global step by Jacobi sweeps with Chebyshev
// acceleration (Wang, "A Chebyshev Semi-Iterative Approach for Accelerating
// Projective and Position-based Dynamics", SIGGRAPH Asia 2015): the demo
// OpenCloth_Demo_pd on the GPU (OpenCloth_PD_GLSL(GPGPU)). The cloth hangs
// from two corners and falls onto an ellipsoid; drag it with the left mouse
// button.
//
// Implicit Euler's step is the minimum of m/(2h^2)|x - y|^2 plus the springs'
// energies. PD alternates a local step (each spring projected to its rest
// length) and a global step, one linear system with a constant matrix that
// the CPU (opencloth::PdSolver) factors once. A fragment pass cannot run its
// substitutions, so here each iteration is one pass: every particle's
// projections and one Jacobi sweep of the global step at once, then
// Chebyshev's blend with the iterate before last. The springs of the
// mass-spring demos (ks 500, 500, 600 N/m); 10 substeps of 10 iterations a
// 1/60 s step. The passes and their shaders are in ../common/gpu_pd.h, shared
// with the OpenCloth app's GPU PD; opencloth::GridPd (core) is the same on
// the CPU, and the web app has it too (web/app/gpu_method.js).
//
// Keys: Up and Down change the iterations per substep, Left and Right the
// substeps, C Chebyshev on or off, M the material (the springs, or each
// triangle's strain with the bending springs) (the title shows them).
//
// Command line: --check N runs N steps on the GPU and on the CPU and prints
// the largest distance between them (exit code 1 above 10 cm), and how far
// one step of GridPd (of 1/600 s and of 1/60 s, from the cloth swinging) is
// from PdSolver's (the exact global step) after 10, 100 and 1000 iterations:
// both go to implicit Euler's step. --strain starts with
// the strain material. The GPU computes in float, the CPU in double.
#include "../common/viewer.h"
#include "../common/gpu_pd.h"
#include "../common/gpu_precompile.h"

#include "opencloth/grid_pd.h"
#include "opencloth/pd.h"
#include "opencloth/stepping.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>

using namespace opencloth;

int main(int argc, char** argv) {
	int check = 0;
	bool strain = false;
	for (int i = 1; i < argc; i++) {
		if (!std::strcmp(argv[i], "--check") && i + 1 < argc) check = std::atoi(argv[i + 1]);
		if (!std::strcmp(argv[i], "--strain")) strain = true;
	}

	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: projective dynamics in GLSL fragment shaders", argc, argv))
		return 1;
	viewer.ShowNotice();		// compiling shaders, until WarmUpNewPrograms() below

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the springs of the mass-spring demos; 10 substeps of 10 iterations
	GridPd params;
	params.material = strain ? 1 : 0;
	params.Init(p, 21, 21, 1, Real(4.0) / 20);
	int substeps = 10;
	gpu_cloth::GpuCloth gpu;
	gpu.Create(cloth, params.columns(), params.rows());
	gpu_cloth::GpuPd pd;
	pd.Create(gpu, params);
	const gpu_obstacles::Obstacles obstacles = gpu_obstacles::Obstacles::Ellipsoid(ellipsoid);

	gpu_cloth::WarmUpNewPrograms();		// the shaders compiled now, not in the first steps
	viewer.EndNotice();

	if (check > 0) {
		// how far one step is from PdSolver's, the same constraints with the
		// global step solved exactly, as the iterations grow: from the cloth
		// swinging after a second (PdSolver, 10 substeps of 10 iterations, no
		// colliders), one step of 1/600 s (a substep here) and of 1/60 s
		const Cloth rest = DemoCloth();
		auto constraints = [&](PdSolver& s) {
			if (strain) {
				s.AddTriangles(rest, params.mu);
				SpringStiffness k;
				k.ks_struct = k.ks_shear = 0;
				k.ks_bend = params.stiffness.ks_bend;
				s.AddSprings(MakeSprings(rest, k));
			} else {
				s.AddSprings(MakeSprings(rest, params.stiffness));
			}
		};
		Cloth swinging = DemoCloth();
		{
			PdSolver s;
			constraints(s);
			for (int k = 0; k < 600; k++) {
				s.Predict(swinging.particles, Real(1) / 600);
				s.Solve(swinging.particles, Real(1) / 600);
				s.Finish(swinging.particles, Real(1) / 600);
			}
		}
		for (const Real h : { Real(1) / 600, Real(1) / 60 })
		for (int n : { 10, 100, 1000 }) {
			Cloth a = swinging, b = swinging;
			GridPd grid = params;
			grid.Init(rest.particles, 21, 21, 1, Real(4.0) / 20);
			grid.iterations = n;
			PdSolver exact;
			exact.iterations = n;
			constraints(exact);
			grid.Restart(a.particles, h);
			grid.Step(a.particles, h, -1, Vec3(), [](Real*, Real*, Real*, std::size_t) {});
			exact.Predict(b.particles, h);
			exact.Solve(b.particles, h);
			exact.Finish(b.particles, h);
			Real worst = 0;
			for (std::size_t i = 0; i < a.particles.size(); i++)
				worst = std::max(worst, Length(Vec3(a.particles.x[i] - b.particles.x[i], a.particles.y[i] - b.particles.y[i],
				                                    a.particles.z[i] - b.particles.z[i])));
			std::printf("one step of 1/%.0f s, %4d iterations: GridPd (Jacobi, Chebyshev rho %.3f) and PdSolver (exact global step) at most %.6f m apart\n",
			            double(1 / h), n, double(grid.Radius(a.particles, h)), double(worst));
		}
		// the same steps on the CPU (opencloth::GridPd), then compared
		Cloth ref = DemoCloth();
		GridPd cpu = params;
		auto collide = [&](Real* x, Real* y, Real* z, std::size_t n) {
			CollideGround(ground, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {});
			CollideEllipsoid(ellipsoid, x, y, z, n, [](std::size_t) {});
		};
		for (int k = 0; k < check; k++) {
			pd.Step(gpu, params, p, substeps, Real(1) / 60, -1, Vec3(), obstacles);
			for (int s = 0; s < substeps; s++)
				cpu.Step(ref.particles, Real(1) / 60 / substeps, -1, Vec3(), collide);
		}
		gpu.Read(p);
		Real worst = 0;
		const ParticleData& q = ref.particles;
		for (std::size_t i = 0; i < p.size(); i++)
			worst = std::max(worst, Length(Vec3(p.x[i] - q.x[i], p.y[i] - q.y[i], p.z[i] - q.z[i])));
		std::printf("%d steps (%s): GPU and CPU at most %.6f m apart\n", check, strain ? "strain" : "springs", double(worst));
		return worst < Real(0.1) ? 0 : 1;
	}

	FixedTimeStep stepper(Real(1) / 60, 5);
	char title[200];
	while (viewer.NextFrame()) {
		if (viewer.KeyPressed(GLFW_KEY_UP)) params.iterations = std::min(200, params.iterations * 2);
		if (viewer.KeyPressed(GLFW_KEY_DOWN)) params.iterations = std::max(1, params.iterations / 2);
		if (viewer.KeyPressed(GLFW_KEY_RIGHT)) substeps = std::min(50, substeps * 2);
		if (viewer.KeyPressed(GLFW_KEY_LEFT)) substeps = std::max(1, substeps / 2);
		if (viewer.KeyPressed(GLFW_KEY_C)) params.rho = params.rho < 0 ? Real(0) : -Real(1);
		if (viewer.KeyPressed(GLFW_KEY_M)) params.material = 1 - params.material;

		// the positions come back to the CPU only for picking: 21 x 21 texels
		gpu.Read(p);
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep())
			pd.Step(gpu, params, p, substeps, stepper.step, drag.index, drag.target, obstacles);

		// the ground and the ellipsoid, then the cloth drawn from its textures
		viewer.DrawScene(ellipsoid);
		gpu.Draw(viewer.ViewProjection(), true, true, false);
		if (drag.index != -1)
			viewer.DrawMouseSpring(Vec3(p.x[drag.index], p.y[drag.index], p.z[drag.index]));
		std::snprintf(title, sizeof(title), "OpenCloth demo: PD in GLSL, %s, %d substeps of %d iterations, Chebyshev %s (rho %.3f), %d passes a step (arrows, C, M)",
		              params.material ? "strain" : "springs", substeps, params.iterations, params.rho < 0 ? "off" : "on", double(pd.rho), pd.passes);
		viewer.SetTitle(title);
	}
	return 0;
}
