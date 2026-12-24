// Last modified: 24 December 2026
// demos/spring_verlet_glsl (OpenCloth_MassSpring_Verlet_GLSL(GPGPU)):
// mass-spring cloth with position Verlet simulated in GLSL fragment shaders,
// after the 0.1 demo OpenCloth_Verlet_GLSL(GPGPU) (in the v0.4 tag). The cloth
// hangs from two corners and falls onto an ellipsoid; drag it with the left
// mouse button.
//
// The particles live in float textures, one texel per particle, with their
// masses. Every pass draws one full-screen triangle into a framebuffer whose
// fragment shader computes one texel of the result (ping-pong between
// textures); each of the 24 substeps of a 1/60 s step is two passes:
//   1. forces and Verlet: each particle sums gravity, air drag and its 12
//      springs (structural, shear and bending neighbours on the grid) from the
//      positions and velocities (x - x_prev) / h of the last substep, and
//      moves to 2 x - x_prev + f / m h^2
//   2. strain limiting (one Jacobi pass, x_prev moves with x), then the ground
//      and the ellipsoid push it out; the velocity loses its part into the
//      surface and some friction. This pass writes two textures at once, the
//      positions and the previous positions.
// Then a normals pass, and the vertex shader draws the cloth from the textures.
// The GPU solver and its shaders are in ../common/gpu_cloth.h, shared with the
// OpenCloth app's GPU Mass Spring Verlet method; opencloth::GridSpringVerlet
// (core) is the same on the CPU, and the web app has it too
// (web/app/gpu_method.js).
//
// Command line: --check N runs N steps on the GPU and on the CPU, without the
// ellipsoid, and prints the largest distance between them (exit code 1 above
// 5 cm). The GPU computes in float, the CPU in double; they stay as close as
// the CPU in float and in double do: 1.5 mm after 30 steps, about 2 cm after
// 120 as the cloth lands on the ground. The ellipsoid is left out because the
// slide over it is chaotic: on the CPU alone, moving one particle by 10 um
// puts the cloth 17 cm elsewhere 150 steps later.
#include "../common/viewer.h"
#include "../common/gpu_cloth.h"
#include "../common/gpu_precompile.h"

#include "opencloth/grid_spring_verlet.h"
#include "opencloth/stepping.h"

#include <cstdlib>
#include <cstring>

using namespace opencloth;


int main(int argc, char** argv) {
	int check = 0;
	for (int i = 1; i + 1 < argc; i++)
		if (!std::strcmp(argv[i], "--check")) check = std::atoi(argv[i + 1]);

	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: mass-spring Verlet in GLSL fragment shaders", argc, argv))
		return 1;
	viewer.ShowNotice();		// compiling shaders, until WarmUpNewPrograms() below

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the springs of the Verlet demo: ks 500/500/600 N/m, kd -0.25 N s/m, air
	// drag -1.25 1/s, strain limiting at 110 %; 24 substeps
	GridSpringVerlet params;
	params.Init(p, 20, Real(4.0) / 20);
	const int substeps = 24;
	gpu_cloth::GpuCloth gpu;
	gpu.Create(cloth, params.side(), params.side());

	gpu_cloth::WarmUpNewPrograms();		// the shaders compiled now, not in the first steps
	viewer.EndNotice();

	if (check > 0) {
		// the same steps on the CPU (opencloth::GridSpringVerlet), then compared;
		// the cloth swings down onto the ground (an ellipsoid of radius 0)
		Cloth ref = DemoCloth();
		const Ellipsoid none = DemoEllipsoid(0.0f);
		GridSpringVerlet cpu = params;
		auto collide = [&](Real* x, Real* y, Real* z, std::size_t n) {
			CollideGround(ground, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {});
			CollideEllipsoid(none, x, y, z, n, [](std::size_t) {});
		};
		for (int k = 0; k < check; k++) {
			gpu.StepSprings(params, substeps, Real(1) / 60, -1, Vec3(), gpu_obstacles::Obstacles::Ellipsoid(none, float(params.friction)));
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
			gpu.StepSprings(params, substeps, stepper.step, drag.index, drag.target, gpu_obstacles::Obstacles::Ellipsoid(ellipsoid, float(params.friction)));

		// the ground and the ellipsoid, then the cloth drawn from its textures
		viewer.DrawScene(ellipsoid);
		gpu.Draw(viewer.ViewProjection(), true, true, false);
		if (drag.index != -1)
			viewer.DrawMouseSpring(Vec3(p.x[drag.index], p.y[drag.index], p.z[drag.index]));
	}
	return 0;
}
