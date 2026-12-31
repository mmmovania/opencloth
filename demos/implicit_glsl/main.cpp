// Last modified: 31 December 2026
// demos/implicit_glsl (glsl_implicit_euler): mass-spring cloth
// with implicit (backward) Euler simulated in GLSL fragment shaders, after
// J. Rodriguez-Navarro and A. Susin, "Non structured meshes for Cloth GPU
// simulation using FEM", VRIPHYS 2006: their GPU implicit Euler and conjugate
// gradients, with Baraff and Witkin's springs instead of their finite
// elements. The cloth hangs from two corners and falls onto an ellipsoid; drag
// it with the left mouse button.
//
// Each of the 2 substeps of a 1/60 s step solves A v' = b with 50 conjugate
// gradient iterations, every one of them three passes: u = A p (the springs'
// 3x3 blocks computed in the shader, the matrix never stored), the four dot
// products r.r, p.u, r.u and u.u reduced to one texel together (two passes:
// each row's sum, then the rows'), and x, r and p
// updated in one pass into three textures. Then the positions and the
// colliders, and 4 passes of strain limiting. The passes and their shaders are
// in ../common/gpu_implicit.h, shared with the OpenCloth app's GPU Implicit
// Euler method; opencloth::GridImplicitEuler (core) is the same on the CPU,
// and the web app has it too (web/app/gpu_method.js).
//
// Built with OPENCLOTH_FEM (glsl_corotated_fem), or with
// --fem, the cloth is corotated linear finite elements instead (#52), the
// paper's own: each triangle a membrane of Young's modulus x thickness
// 1000 N/m and Poisson's ratio 0.3 (Etzmuss, Keckeisen and Strasser 2003),
// its rotation found once a step, with the bending springs; mass damping
// 0.5 /s, 4 substeps of 50 iterations, as the CPU Corotated FEM's cloth.
//
// Built with OPENCLOTH_ESIC (glsl_esic), or with --esic, the cloth is
// inextensible by fast projection instead (#99; Goldenthal, Harmon, Fattal,
// Bercovier and Grinspun, "Efficient Simulation of Inextensible Cloth",
// SIGGRAPH 2007), as the CPU ESIC demo: its structural edges constraints,
// the shear and bending springs in the implicit step above, then 4
// projections of 20 conjugate gradient iterations, each product two passes
// (W dC^T p at the particles, then dC of that at the edges); 2 substeps.
// Its --check: 2 um after a step, 0.5 mm after 30, the edges within about
// 0.5 %; then the slide over the ellipsoid parts them, as for implicit Euler.
//
// Command line: --check N runs N steps on the GPU and on the CPU and prints
// the largest distance between them (exit code 1 above 10 cm). The GPU computes
// in float, the CPU in double: 1 um after a step, 0.08 mm after 30, about 4 mm
// after 120 (the order of the sums sets it: 2 to 4 mm); then the slide over the ellipsoid amplifies the rounding (on the CPU
// alone, moving one particle by 10 um puts the cloth 1.7 cm elsewhere 300
// steps later), and after 300 steps they are a few centimetres apart.
#include "../common/viewer.h"
#include "../common/gpu_implicit.h"
#include "../common/gpu_precompile.h"

#include "opencloth/grid_implicit_euler.h"
#include "opencloth/stepping.h"

#include <cstdlib>
#include <cstring>

using namespace opencloth;


int main(int argc, char** argv) {
	int check = 0;
#ifdef OPENCLOTH_FEM
	bool fem = true;
#else
	bool fem = false;
#endif
#ifdef OPENCLOTH_ESIC
	bool esic = true;
#else
	bool esic = false;
#endif
	for (int i = 1; i < argc; i++) {
		if (!std::strcmp(argv[i], "--check") && i + 1 < argc) check = std::atoi(argv[i + 1]);
		if (!std::strcmp(argv[i], "--fem")) fem = true;
		if (!std::strcmp(argv[i], "--esic")) esic = true;
	}
	if (fem) esic = false;

	Viewer viewer;
	if (!viewer.Open(fem ? "OpenCloth demo: corotated FEM cloth in GLSL fragment shaders (VRIPHYS 2006)"
	                 : esic ? "OpenCloth demo: inextensible cloth by fast projection in GLSL fragment shaders (SIGGRAPH 2007)"
	                        : "OpenCloth demo: implicit Euler in GLSL fragment shaders (VRIPHYS 2006)", argc, argv))
		return 1;
	viewer.ShowNotice();		// compiling shaders, until WarmUpNewPrograms() below

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the implicit Euler demo's springs: ks 500/500/600 N/m, kd -2 N s/m, no
	// air drag, strain limiting at 110 %; 2 substeps of 50 iterations
	// (GPU Corotated FEM: the CPU Corotated FEM's cloth, 4 substeps)
	// (GPU ESIC: the CPU ESIC demo's soft springs, no strain limiting)
	GridImplicitEuler params;
	params.fem = fem;
	params.esic = esic;
	if (esic) {
		params.iterations = 20;
		params.newton_iterations = 4;
		params.projection_iterations = 20;
	}
	params.Init(p, 20, Real(4.0) / 20);
	const int substeps = fem ? 4 : 2;
	gpu_cloth::GpuCloth gpu;
	gpu.Create(cloth, params.side(), params.side());
	gpu_cloth::GpuImplicit implicit;
	implicit.Create(gpu);
	if (fem) implicit.CreateFem(p);
	if (esic) implicit.CreateEsic();

	gpu_cloth::WarmUpNewPrograms();		// the shaders compiled now, not in the first steps
	viewer.EndNotice();

	if (check > 0) {
		// the same steps on the CPU (opencloth::GridImplicitEuler), then compared
		Cloth ref = DemoCloth();
		GridImplicitEuler cpu = params;
		auto collide = [&](Real* x, Real* y, Real* z, std::size_t n) {
			CollideGround(ground, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {});
			CollideEllipsoid(ellipsoid, x, y, z, n, [](std::size_t) {});
		};
		for (int k = 0; k < check; k++) {
			implicit.Step(gpu, params, substeps, Real(1) / 60, -1, Vec3(), gpu_obstacles::Obstacles::Ellipsoid(ellipsoid, float(params.friction)));
			for (int s = 0; s < substeps; s++)
				cpu.Step(ref.particles, Real(1) / 60 / substeps, -1, Vec3(), collide);
		}
		gpu.Read(p);
		Real worst = 0;
		const ParticleData& q = ref.particles;
		for (std::size_t i = 0; i < p.size(); i++)
			worst = std::max(worst, Length(Vec3(p.x[i] - q.x[i], p.y[i] - q.y[i], p.z[i] - q.z[i])));
		std::printf("%d steps%s: GPU and CPU at most %.6f m apart\n", check, fem ? " (corotated FEM)" : esic ? " (ESIC)" : "", double(worst));
		if (esic) std::printf("the CPU's largest edge strain after the last step: %.5f\n", double(cpu.MaxEsicStrain()));
		return worst < Real(0.1) ? 0 : 1;
	}

	FixedTimeStep stepper(Real(1) / 60, 5);
	while (viewer.NextFrame()) {
		// the positions come back to the CPU only for picking: 21 x 21 texels
		gpu.Read(p);
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep())
			implicit.Step(gpu, params, substeps, stepper.step, drag.index, drag.target, gpu_obstacles::Obstacles::Ellipsoid(ellipsoid, float(params.friction)));

		// the ground and the ellipsoid, then the cloth drawn from its textures
		viewer.DrawScene(ellipsoid);
		gpu.Draw(viewer.ViewProjection(), true, true, false);
		if (drag.index != -1)
			viewer.DrawMouseSpring(Vec3(p.x[drag.index], p.y[drag.index], p.z[drag.index]));
	}
	return 0;
}
