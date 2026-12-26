// Last modified: 26 December 2026
// demos/meshless_glsl: meshless finite elements (Mueller, Keiser, Nealen,
// Pauly, Gross and Alexa, "Point Based Animation of Elastic, Plastic and
// Melting Objects", SCA 2004) simulated in GLSL fragment shaders: the demo
// OpenCloth_Demo_meshless_fem on the GPU (OpenCloth_MeshlessFEM_GLSL(GPGPU),
// #81). The 0.1 demo's block of 10 x 5 x 5 phyxels (4 x 1 x 1 m, Young's
// modulus 1.5 MPa, Poisson's ratio 0.4, 1000 kg/m^3) held at its x = 0 end
// sags over the ground; drag it with the left mouse button.
//
// The first GPU method that is not on a grid: the phyxels are a texel each,
// row by row, and each one's neighbours (its ten nearest at rest) and holders
// (the phyxels it is a neighbour of) are index lists in textures, with the
// moving least squares' vectors in their items. Each force evaluation is a
// pass for every phyxel's F (its deformation gradient fitted to its
// neighbours, the stress, the volume force) and a pass where every particle
// gathers what the phyxels push on it; ten leapfrog substeps a 1/60 s step.
// The passes and their shaders are in ../common/gpu_meshless.h, shared with
// the OpenCloth app's GPU Meshless FEM; opencloth::ListMeshlessFem (core) is
// the same on the CPU, and the web app has it too (web/app/gpu_method.js).
// The surface is drawn from the textures, its normals from each particle's
// surface triangles (an index list too).
//
// Command line: --check N runs N steps on the GPU and on the CPU and prints
// the largest distance between them (exit code 1 above 10 cm). The GPU
// computes in float, the CPU in double.
#include "../common/viewer.h"
#include "../common/gpu_meshless.h"
#include "../common/gpu_precompile.h"

#include "opencloth/list_meshless_fem.h"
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
	if (!viewer.Open("OpenCloth demo: meshless FEM in GLSL fragment shaders", argc, argv))
		return 1;
	viewer.ShowNotice();		// compiling shaders, until WarmUpNewPrograms() below

	// the 0.1 demo's points (demos/meshless_fem): a 10 x 5 x 5 lattice, the block's surface drawn
	TetBlockDesc d;
	d.nx = 9; d.ny = 4; d.nz = 4;
	d.cell[0] = Real(4.0) / 9; d.cell[1] = d.cell[2] = Real(0.25);
	d.origin[0] = 0; d.origin[1] = Real(3.5); d.origin[2] = Real(-0.5);
	auto make = [&]() {
		Cloth b = MakeTetBlock(d);
		for (int j = 0; j <= d.nz; j++)
			for (int k = 0; k <= d.ny; k++)
				b.Pin(TetBlockIndex(d, 0, j, k));
		return b;
	};
	Cloth body = make();
	ParticleData& p = body.particles;
	MeshlessFem fem;
	fem.young = Real(1.5e6);
	fem.poisson = Real(0.4);
	fem.volume_stiffness = 100;
	fem.damping = 500;		// N s/m on every phyxel, as the 0.1 demo
	fem.Init(p, 1000);		// the 0.1 demo's masses: 34 t
	ListMeshlessFem params;
	params.Init(fem, p);
	MouseSpring mouse;		// the 0.1 demo's, for phyxels of 100 to 200 kg
	mouse.ks = Real(250000.0);
	mouse.kd = -Real(1400.0);
	mouse.max_force = Real(200000.0);
	const Vec3 gravity(0, -Real(9.81), 0);
	const int substeps = 10;

	gpu_cloth::GpuCloth gpu;
	gpu.CreateBody(body, 16);
	gpu_cloth::GpuMeshless meshless;
	meshless.Create(gpu, params, p);
	Ellipsoid none = DemoEllipsoid();
	none.radius = 0;		// the ground only, as the 0.1 demo
	const gpu_obstacles::Obstacles obstacles = gpu_obstacles::Obstacles::Ellipsoid(none);
	const Ground ground;

	gpu_cloth::WarmUpNewPrograms();		// the shaders compiled now, not in the first steps
	viewer.EndNotice();

	if (check > 0) {
		// the same steps on the CPU (opencloth::ListMeshlessFem), then compared
		Cloth ref = body;
		ListMeshlessFem cpu = params;
		auto collide = [&](Real* x, Real* y, Real* z, std::size_t n) { CollideGround(ground, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {}); };
		MouseDrag no_mouse;
		for (int k = 0; k < check; k++) {
			meshless.Step(gpu, params, gravity, mouse, substeps, Real(1) / 60, -1, Vec3(), obstacles);
			for (int s = 0; s < substeps; s++)
				cpu.Step(ref.particles, gravity, no_mouse, Real(1) / 60 / substeps, collide);
		}
		gpu.Read(p);
		Real worst = 0;
		const ParticleData& q = ref.particles;
		for (std::size_t i = 0; i < p.size(); i++)
			worst = std::max(worst, Length(Vec3(p.x[i] - q.x[i], p.y[i] - q.y[i], p.z[i] - q.z[i])));
		std::printf("%d steps: GPU and CPU at most %.6f m apart\n", check, double(worst));
		return worst < Real(0.1) ? 0 : 1;
	}

	viewer.SetView(Vec3(2, 3.5f, 0), 8.0f, 20.0f, 15.0f);
	const Ellipsoid ellipsoid = DemoEllipsoid();
	FixedTimeStep stepper(Real(1) / 60, 5);
	char title[200];
	while (viewer.NextFrame()) {
		// the positions come back to the CPU only for picking
		gpu.Read(p);
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);
		const int dragged = drag.index != -1 && p.inv_mass[std::size_t(drag.index)] > 0 ? drag.index : -1;

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep())
			meshless.Step(gpu, params, gravity, mouse, substeps, stepper.step, dragged, drag.target, obstacles);

		viewer.DrawScene(ellipsoid, false);
		gpu.Draw(viewer.ViewProjection(), true, true, false);
		if (dragged != -1)
			viewer.DrawMouseSpring(Vec3(p.x[std::size_t(dragged)], p.y[std::size_t(dragged)], p.z[std::size_t(dragged)]));
		std::snprintf(title, sizeof(title), "OpenCloth demo: meshless FEM in GLSL, %d phyxels, %d leapfrog substeps, %d passes a step", int(p.size()),
		              substeps, meshless.passes);
		viewer.SetTitle(title);
	}
	return 0;
}
