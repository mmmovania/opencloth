// Last modified: 17 December 2026
// demos/wind: the cloth of the other demos in the wind (opencloth/wind.h,
// #59), stepped with explicit Euler as the 0.1 demo OpenCloth_ExplicitEuler_Wind.
//
// The 0.1 demo added the wind to gravity, the same acceleration on every
// particle. Here each triangle feels the air by how it meets it: with u the
// air's velocity relative to the triangle, split into u_n across it and u_t
// along it, its force is
//     f = 1/2 rho_air A (C_n |u_n| u_n + C_t |u_t| u_t)
// a third on each corner. A sheet edge-on to the wind barely feels it; face-on
// it catches it like a sail. The air's velocity is the mean wind plus gusts, a
// random offset that wanders and is pulled back (an Ornstein-Uhlenbeck process).
//
// Keys: W wind on or off, G gusts on or off, Left and Right turn the wind,
// Up and Down change its speed. Left drag pulls a particle. The arrow above
// the held edge is the air's velocity.
#include "../common/viewer.h"

#include "opencloth/contact.h"
#include "opencloth/mass_spring.h"
#include "opencloth/stepping.h"
#include "opencloth/wind.h"

#include <cmath>
#include <cstdio>

using namespace opencloth;

int main(int argc, char** argv) {
	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: wind", argc, argv))
		return 1;

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	const std::vector<Spring> springs = MakeSprings(cloth, SpringStiffness());
	ForceParams params;
	params.damping = -1.25f;		// air drag (1/s)
	Vec3Array f, wind_forces;
	f.resize(p.size());
	params.external = &wind_forces;	// the wind, added to gravity, drag and the springs

	Wind wind;
	bool on = true, gusty = true;
	float speed = 3.0f, direction = 0.0f;		// m/s; degrees about y, 0 = along +z, off the held edge
	Gusts gusts(1);
	Vec3 air(0, 0, 0);

	const int substeps = 48;
	std::vector<Contact> contacts;
	FixedTimeStep stepper(Real(1) / 60, 5);
	std::vector<float> lines;
	char title[160];

	while (viewer.NextFrame()) {
		if (viewer.KeyPressed(GLFW_KEY_W)) on = !on;
		if (viewer.KeyPressed(GLFW_KEY_G)) gusty = !gusty;
		if (viewer.KeyPressed(GLFW_KEY_LEFT)) direction -= 15.0f;
		if (viewer.KeyPressed(GLFW_KEY_RIGHT)) direction += 15.0f;
		if (viewer.KeyPressed(GLFW_KEY_UP)) speed += 0.5f;
		if (viewer.KeyPressed(GLFW_KEY_DOWN)) speed = std::fmax(0.0f, speed - 0.5f);
		const float a = direction * 3.14159265f / 180.0f;
		wind.velocity = on ? Vec3(speed * std::sin(a), 0, speed * std::cos(a)) : Vec3(0, 0, 0);
		wind.gust_strength = on && gusty ? Real(1.0) : Real(0.0);

		const Drag& drag = viewer.UpdateDrag(p, 0.1f);
		MouseDrag mouse;
		if (drag.index != -1 && p.inv_mass[drag.index] > 0) {
			mouse.index = drag.index;
			mouse.target = drag.target;
		}

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep()) {
			air = gusts.Advance(wind, stepper.step);		// the gusts move on once a step
			const Real h = stepper.step / substeps;
			for (int s = 0; s < substeps; s++) {
				// the wind on every triangle, then f = gravity + air drag + springs + mouse + wind
				ComputeWindForces(cloth.triangles, p, nullptr, air, wind, wind_forces);
				ComputeForces(p, springs, params, mouse, f);
				IntegrateExplicitEuler(p, f, h);
				contacts.clear();
				FindObstacleContacts(ground, &ellipsoid, 0.2f, false, Points{ p.x.data(), p.y.data(), p.z.data() }, p.size(), contacts);
				for (const Contact& c : contacts) {
					ApplyContactPosition(c, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data());
					ApplyContactVelocity(c, p.vx.data(), p.vy.data(), p.vz.data(), p.inv_mass.data());
				}
				LimitStrain(p, springs, h, 1.1f);
			}
		}

		viewer.Draw(cloth, ellipsoid);
		// the air's velocity, 0.25 m per m/s, from half a metre above the held edge
		const Vec3 from(0, Real(5.5), 0), to = from + Real(0.25) * air;
		lines.assign({ float(from.x), float(from.y), float(from.z), float(to.x), float(to.y), float(to.z) });
		viewer.DrawLineList(lines, 0.4f, 0.8f, 1.0f);
		std::snprintf(title, sizeof(title), "OpenCloth demo: wind %s, %.1f m/s at %.0f deg%s (W, G, arrows)", on ? "on" : "off",
		              double(speed), double(direction), gusty ? ", gusty" : "");
		viewer.SetTitle(title);
	}
	return 0;
}
