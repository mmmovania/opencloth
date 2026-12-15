// Last modified: 15 December 2026
// demos/verlet: a mass-spring cloth stepped with position Verlet, on
// opencloth_core. The cloth hangs from two corners and falls onto an
// ellipsoid; drag it with the left mouse button.
//
// Verlet keeps the last position instead of the velocity:
//     x_new = x + (x - x_last) + h^2 f/m,  x_last = x
// It is more stable than explicit Euler for the same cost, and a collision
// only has to move positions. 24 substeps per 1/60 s step here.
#include "../common/viewer.h"

#include "opencloth/mass_spring.h"
#include "opencloth/stepping.h"

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: Verlet", argc, argv))
		return 1;

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the springs of the 0.1 demo: ks 500/500/600, damping -0.25
	SpringStiffness k;
	k.kd_struct = k.kd_shear = k.kd_bend = -0.25f;
	const std::vector<Spring> springs = MakeSprings(cloth, k);
	ForceParams params;
	params.damping = -1.25f;		// air drag (1/s)

	// the state: positions (in p) and last positions, at rest
	Vec3Array x_last, v, f;
	x_last.x = p.x; x_last.y = p.y; x_last.z = p.z;
	v.resize(p.size());
	f.resize(p.size());

	const int substeps = 24;
	const float friction = 0.2f;
	FixedTimeStep stepper(1.0f / 60.0f, 5);

	while (viewer.NextFrame()) {
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);
		MouseDrag mouse;
		if (drag.index != -1 && p.inv_mass[drag.index] > 0) {
			mouse.index = drag.index;
			mouse.target = drag.target;
		}

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep()) {
			const float h = stepper.step / substeps;
			for (int s = 0; s < substeps; s++) {
				// the forces need velocities (damping): v = (x - x_last) / h
				VerletVelocities(p, x_last, h, v);
				ComputeForces(p, v, springs, params, mouse, f);
				IntegrateVerlet(p, x_last, f, h);
				CollideGround(ground, p.x.data(), p.y.data(), p.z.data(), nullptr, nullptr, nullptr,
				              p.size(), [](std::size_t) {});
				// on the ellipsoid, the velocity x - x_last loses its part into
				// the surface: x_last is moved so that x - x_last slides along it
				CollideEllipsoid(ellipsoid, p.x.data(), p.y.data(), p.z.data(), p.size(), [&](std::size_t i) {
					const Vec3 x(p.x[i], p.y[i], p.z[i]), last(x_last.x[i], x_last.y[i], x_last.z[i]);
					const Vec3 d = ContactVelocity(x - last, ellipsoid.Normal(x), friction);
					x_last.set(i, x.x - d.x, x.y - d.y, x.z - d.z);
				});
				// strain limiting on positions only: the velocity follows
				LimitStrainPositions(p, springs, 1.1f);
			}
		}

		viewer.Draw(cloth, ellipsoid);
	}
	return 0;
}
