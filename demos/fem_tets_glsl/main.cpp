// Last modified: 26 December 2026
// demos/fem_tets_glsl: corotated linear finite elements on a soft body's
// tetrahedra (Mueller, Dorsey, McMillan, Jagnow and Cutler, "Stable Real-Time
// Deformations", SCA 2002; Erleben, Sporring, Henriksen and Dohlmann,
// "Physics-Based Animation", chapter 10) simulated in GLSL fragment shaders:
// the demo OpenCloth_Demo_corotated_fem's beam on the GPU
// (OpenCloth_CorotatedFEMTets_GLSL(GPGPU), #81). The 0.1 demo's beam of
// 10 x 3 x 3 cubes of 10 cm (450 tetrahedra, Young's modulus 5 MPa,
// Poisson's ratio 0.33, 1000 kg/m^3; no plasticity) held at its x = 0 end
// sags over the ground; drag it with the left mouse button.
//
// The particles are a texel each, row by row, and so are the tetrahedra
// (their corners and Dm^-1); each particle's tetrahedra are an index list.
// A step is GPU Implicit Euler's (one a frame, as the CPU demo's): each
// tetrahedron's rotation (a pass), then b and the conjugate gradients'
// products A w with each particle gathering its tetrahedra's corotated
// forces and blocks, R K R^T, from the positions: the matrix is never
// stored. The passes are in ../common/gpu_implicit.h (CreateTets), shared
// with the OpenCloth app's GPU Corotated FEM (tetrahedra);
// opencloth::ListCorotatedFem (core) is the same on the CPU, and the web app
// has it too (web/app/gpu_method.js).
//
// Command line: --check N runs N steps on the GPU and on the CPU and prints
// the largest distance between them (exit code 1 above 10 cm). The GPU
// computes in float, the CPU in double.
#include "../common/viewer.h"
#include "../common/gpu_implicit.h"
#include "../common/gpu_precompile.h"

#include "opencloth/list_corotated_fem.h"
#include "opencloth/stepping.h"
#include "opencloth/tet_mesh.h"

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
	if (!viewer.Open("OpenCloth demo: corotated FEM on tetrahedra in GLSL fragment shaders", argc, argv))
		return 1;
	viewer.ShowNotice();		// compiling shaders, until WarmUpNewPrograms() below

	const TetBlockDesc d;		// the 0.1 demo's beam
	Cloth body = MakeTetBlock(d);
	for (int j = 0; j <= d.nz; j++)
		for (int k = 0; k <= d.ny; k++)
			body.Pin(TetBlockIndex(d, 0, j, k));
	ParticleData& p = body.particles;
	ListCorotatedFem params;
	params.young = Real(5e6);
	params.poisson = Real(0.33);
	params.mass_damping = 1;
	params.iterations = 50;
	params.Init(body);
	const Vec3 gravity(0, -Real(9.81), 0);
	const int substeps = 1;

	gpu_cloth::GpuCloth gpu;
	gpu.CreateBody(body, 16);
	gpu_cloth::GpuImplicit implicit;
	implicit.Create(gpu);
	implicit.CreateTets(params, p);
	Ellipsoid none = DemoEllipsoid();
	none.radius = 0;		// the ground only
	const gpu_obstacles::Obstacles obstacles = gpu_obstacles::Obstacles::Ellipsoid(none);
	const Ground ground;

	gpu_cloth::WarmUpNewPrograms();		// the shaders compiled now, not in the first steps
	viewer.EndNotice();

	if (check > 0) {
		// the same steps on the CPU (opencloth::ListCorotatedFem), then compared
		Cloth ref = body;
		ListCorotatedFem cpu = params;
		auto collide = [&](Real* x, Real* y, Real* z, std::size_t n) { CollideGround(ground, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {}); };
		for (int k = 0; k < check; k++) {
			implicit.Step(gpu, params, gravity, substeps, Real(1) / 60, -1, Vec3(), obstacles);
			for (int s = 0; s < substeps; s++)
				cpu.Step(ref.particles, gravity, Real(1) / 60 / substeps, -1, Vec3(), collide);
		}
		gpu.Read(p);
		Real worst = 0;
		const ParticleData& q = ref.particles;
		for (std::size_t i = 0; i < p.size(); i++)
			worst = std::max(worst, Length(Vec3(p.x[i] - q.x[i], p.y[i] - q.y[i], p.z[i] - q.z[i])));
		std::printf("%d steps (corotated FEM, tetrahedra): GPU and CPU at most %.6f m apart (CPU residual %.2g)\n", check, double(worst),
		            double(cpu.Residual()));
		return worst < Real(0.1) ? 0 : 1;
	}

	viewer.SetView(Vec3(Real(0.5), Real(0.6), 0), 2.5f, 20.0f, 15.0f);
	const Ellipsoid ellipsoid = DemoEllipsoid();
	FixedTimeStep stepper(Real(1) / 60, 5);
	char title[200];
	while (viewer.NextFrame()) {
		// the positions come back to the CPU only for picking
		gpu.Read(p);
		const Drag& drag = viewer.UpdateDrag(p, 0.05f);
		const int dragged = drag.index != -1 && p.inv_mass[std::size_t(drag.index)] > 0 ? drag.index : -1;

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep())
			implicit.Step(gpu, params, gravity, substeps, stepper.step, dragged, drag.target, obstacles);

		viewer.DrawScene(ellipsoid, false);
		gpu.Draw(viewer.ViewProjection(), true, true, false);
		if (dragged != -1)
			viewer.DrawMouseSpring(Vec3(p.x[std::size_t(dragged)], p.y[std::size_t(dragged)], p.z[std::size_t(dragged)]));
		std::snprintf(title, sizeof(title), "OpenCloth demo: corotated FEM in GLSL, %d particles, %d tetrahedra, %d CG iterations a step",
		              int(p.size()), int(params.NumTets()), params.iterations);
		viewer.SetTitle(title);
	}
	return 0;
}
