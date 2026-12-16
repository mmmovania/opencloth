// Last modified: 16 December 2026
// demos/self_collision: position based dynamics with self-collision (#49), on
// opencloth_core: the cloth never passes through itself. Six scenes (keys 1
// to 6; --scene N on the command line):
//   1  a falling ribbon: 0.2 x 8 m, let go in a loose helix; it lands on its
//      end and coils into a pile (as the 0.1 demo OpenCloth_PBD_SelfCollision_CCD)
//   2  a cloth falls onto a sphere just over the ground; the sphere spins and,
//      by friction, winds the cloth's middle round into spiral folds
//   3  ten sheets, each turned a little from the last, fall onto a sphere and
//      the ground and stack up
//   4  a sheet held at its corners, and a larger one falling onto it and
//      draping over its edges
//   5  a twisting ribbon: its top held, its bottom turned round and round
//      (and raised), until it twists up into a tight rope
//   6  the 0.1 demos' cloth on the ellipsoid, to fold over by dragging
// B shows the BVH over the triangles and V picks its level (the boxes of one
// level of the tree, from the root to the leaves); R restarts the scene. The
// window's title shows the time a step takes and how many pairs are kept apart.
//
// Each substep:
// 1. PBD predicts the positions, and SelfCollision::Gather() finds the pairs
//    of cloth (vertex-triangle, edge-edge) closer than twice the thickness.
// 2. Ten iterations of the constraints, the ground and the obstacle, and the
//    gathered pairs kept apart (ApplyGathered()), all together, so that layers
//    of cloth stack up instead of sinking into each other.
// 3. Friction: Coulomb's, with the ground, the obstacle (a spinning sphere's
//    surface moves, and drags the cloth along) and between the gathered pairs.
// 4. SelfCollision::Resolve() looks at how every particle moved, from where
//    it was to where PBD put it: every vertex passing through a triangle, or
//    edge through an edge, on the way or ending closer than the thickness
//    (continuous collision detection), is pushed apart; what still crosses
//    goes back to where it was (the fail-safe).
// The broad phase is a BVH over the triangles and one over the edges,
// refitted every substep. Several pieces of cloth are one Cloth
// (Cloth::Append), so they collide with each other as with themselves.
#include "../common/viewer.h"

#include "opencloth/ccd.h"
#include "opencloth/contact.h"
#include "opencloth/pbd.h"
#include "opencloth/stepping.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

using namespace opencloth;

namespace {

const float kPi = 3.14159265f;

struct Scene {
	const char* name = "";
	Cloth cloth;
	std::vector<float> colors;			// per particle, for DrawSurface
	bool two_tone = false;				// the back in 'back' (the ribbons)
	float back[3] = { 0.9f, 0.5f, 0.2f };
	int substeps = 2;
	Real k_bend = Real(0.5);
	Real friction = 0;					// with the obstacle
	Real self_friction = Real(0.3);		// between pieces of cloth in contact
	// the obstacle: the ellipsoid of the demos, or a sphere (radius, centre), spinning about y
	int obstacle = 0;					// 0 none, 1 the demos' ellipsoid, 2 a sphere
	Vec3 centre;
	Real radius = 1, spin = 0;			// spin: rad/s about the vertical
	// kinematic particles (the twisting ribbon's lower end): turned about the
	// vertical through 'axis' at 'twist' rad/s, raised at 'rise' m/s for 'rise_time' s
	std::vector<int> kinematic;
	std::vector<Vec3> offsets;
	Vec3 axis;
	Real twist = 0, rise = 0, rise_time = 0;
	// the sphere, drawn: its points at radius 1 and colours (stripes, to see it spin)
	Cloth ball;
	std::vector<Vec3> ball_unit;
	std::vector<float> ball_colors;
	// the camera
	Vec3 target = Vec3(0, 1, 0);
	float distance = 7, yaw = 30, pitch = 20;
};

void Paint(Scene& s, std::size_t from, float r, float g, float b) {
	s.colors.resize(3 * s.cloth.num_particles());
	for (std::size_t i = from; i < s.cloth.num_particles(); i++) {
		s.colors[3 * i] = r; s.colors[3 * i + 1] = g; s.colors[3 * i + 2] = b;
	}
}

// a square sheet, level, centred on 'centre', turned by 'turn' about the vertical
Cloth Sheet(int quads, Real size, const Vec3& centre, Real turn = 0) {
	const Real c = std::cos(turn), n = std::sin(turn), h = size / 2;
	GridDesc g;
	g.nx = g.ny = quads;
	g.size_u = g.size_v = size;
	g.origin[0] = centre.x - h * (c - n); g.origin[1] = centre.y; g.origin[2] = centre.z - h * (n + c);
	g.axis_u[0] = c; g.axis_u[1] = 0; g.axis_u[2] = n;
	g.axis_v[0] = -n; g.axis_v[1] = 0; g.axis_v[2] = c;
	return MakeGrid(g);
}

// a ribbon hanging down from 'top' (its middle), 'width' wide and 'length' long
Cloth Ribbon(int across, int along, Real width, Real length, const Vec3& top, const Vec3& down = Vec3(0, -1, 0)) {
	GridDesc g;
	g.nx = across; g.ny = along;
	g.size_u = width; g.size_v = length;
	g.origin[0] = top.x - width / 2; g.origin[1] = top.y; g.origin[2] = top.z;
	g.axis_u[0] = 1; g.axis_u[1] = 0; g.axis_u[2] = 0;
	g.axis_v[0] = down.x; g.axis_v[1] = down.y; g.axis_v[2] = down.z;
	return MakeGrid(g);
}

Scene MakeScene(int number) {
	Scene s;
	if (number == 1) {
		// 8 m of ribbon, hanging from 8.4 m and let go: it lands on its lower
		// end and coils into a pile
		s.name = "a falling ribbon";
		const int along = 200;
		s.cloth = Ribbon(4, along, Real(0.2), 8, Vec3(0, Real(8.4), 0));
		// the rest lengths are taken: now a loose helix (as in the 0.1 demo), so
		// that the ribbon lands in loops and coils up
		ParticleData& p = s.cloth.particles;
		for (std::size_t i = 0; i < p.size(); i++) {
			const Real a = 2 * kPi * Real(1.5) * Real(i / 5) / along;
			p.x[i] += Real(0.3) * std::sin(a);
			p.z[i] += Real(0.3) * std::cos(a);
		}
		Paint(s, 0, 0.92f, 0.92f, 0.97f);
		s.two_tone = true;
		s.substeps = 2;
		s.k_bend = Real(0.3);
		s.target = Vec3(0, Real(0.15), 0); s.distance = 2.4f; s.yaw = 30; s.pitch = 35;
	} else if (number == 2) {
		// a cloth falls onto a sphere just over the ground; the ground holds its
		// border while the spinning sphere, by friction, winds its middle round
		// into spiral folds
		s.name = "a cloth on a spinning sphere";
		s.cloth = Sheet(36, Real(1.8), Vec3(0, Real(0.9), 0));
		Paint(s, 0, 0.9f, 0.35f, 0.3f);
		s.obstacle = 2;
		s.centre = Vec3(0, Real(0.4), 0);
		s.radius = Real(0.35);
		s.spin = Real(2.5);
		s.friction = Real(0.9);
		s.target = Vec3(0, Real(0.3), 0); s.distance = 3; s.pitch = 35;
	} else if (number == 3) {
		// ten sheets, one over the other, fall onto a small sphere and the ground
		s.name = "ten sheets";
		const float colors[10][3] = { { 0.86f, 0.32f, 0.3f }, { 0.3f, 0.55f, 0.86f }, { 0.38f, 0.74f, 0.42f }, { 0.93f, 0.72f, 0.25f },
		                              { 0.66f, 0.44f, 0.85f }, { 0.3f, 0.78f, 0.76f }, { 0.9f, 0.5f, 0.65f }, { 0.6f, 0.65f, 0.35f },
		                              { 0.55f, 0.57f, 0.9f }, { 0.85f, 0.55f, 0.3f } };
		for (int k = 0; k < 10; k++) {
			const std::size_t from = s.cloth.num_particles();
			s.cloth.Append(Sheet(12, Real(1.2), Vec3(0, Real(0.6) + Real(0.075) * k, 0), Real(0.157) * Real(k)));		// each turned by 9 degrees
			Paint(s, from, colors[k][0], colors[k][1], colors[k][2]);
		}
		s.obstacle = 2;
		s.centre = Vec3(0, Real(0.25), 0);
		s.radius = Real(0.3);
		s.friction = Real(0.6);
		s.self_friction = Real(0.5);
		s.k_bend = Real(0.02);
		s.substeps = 1;
		s.target = Vec3(0, Real(0.3), 0); s.distance = 3.9f; s.pitch = 25;
	} else if (number == 4) {
		// a sheet held at its corners; a larger one, turned by 45 degrees, falls
		// onto it and drapes over its edges
		s.name = "a cloth on another";
		const int held = 16;
		s.cloth = Sheet(held, Real(1.2), Vec3(0, 1, 0));
		const int row = held + 1;
		for (int i : { 0, held, held * row, held * row + held }) s.cloth.Pin(std::uint32_t(i));
		Paint(s, 0, 0.3f, 0.55f, 0.86f);
		const std::size_t from = s.cloth.num_particles();
		s.cloth.Append(Sheet(held, Real(0.4), Vec3(0, Real(1.3), 0), kPi / 4));
		Paint(s, from, 0.93f, 0.72f, 0.25f);
		s.k_bend = Real(0.2);
		s.target = Vec3(0, Real(0.75), 0); s.distance = 3.2f; s.pitch = 25;
	} else if (number == 5) {
		// a ribbon held at both ends; the lower end turns round and round, and
		// rises to give it slack, and the ribbon twists up into a tight rope,
		// its turns pressed against each other
		s.name = "a twisting ribbon";
		const int across = 6, along = 60;
		s.cloth = Ribbon(across, along, Real(0.24), Real(2.4), Vec3(0, Real(2.6), 0));
		const int row = across + 1;
		for (int i = 0; i < row; i++) {
			s.cloth.Pin(std::uint32_t(i));		// the top row, held
			const int b = along * row + i;		// the bottom row, turned
			s.cloth.Pin(std::uint32_t(b));
			s.kinematic.push_back(b);
		}
		s.axis = Vec3(0, Real(0.2), 0);
		for (int b : s.kinematic) {
			const ParticleData& p = s.cloth.particles;
			s.offsets.push_back(Vec3(p.x[std::size_t(b)], p.y[std::size_t(b)], p.z[std::size_t(b)]) - s.axis);
		}
		s.twist = Real(2.2);
		s.rise = Real(0.2);
		s.rise_time = 9;
		s.k_bend = Real(0.2);
		Paint(s, 0, 0.86f, 0.32f, 0.3f);
		s.two_tone = true;
		s.back[0] = 0.93f; s.back[1] = 0.85f; s.back[2] = 0.7f;
		s.substeps = 2;
		s.target = Vec3(0, Real(1.6), 0); s.distance = 3; s.pitch = 10;
	} else {
		s.name = "the cloth on the ellipsoid (drag it)";
		s.cloth = DemoCloth();
		Paint(s, 0, 0.9f, 0.5f, 0.3f);
		s.obstacle = 1;
		s.friction = 0;
		s.target = Vec3(0, Real(2.2), Real(0.8)); s.distance = 10; s.yaw = 55; s.pitch = 18;
	}
	return s;
}

// a sphere to draw: a grid wrapped round (longitude, latitude), striped
void MakeBall(Scene& s) {
	const int around = 32, down = 16;
	GridDesc g;
	g.nx = around; g.ny = down;
	s.ball = MakeGrid(g);
	s.ball_unit.clear();
	s.ball_colors.clear();
	for (int j = 0; j <= down; j++)
		for (int i = 0; i <= around; i++) {
			const float a = 2 * kPi * float(i) / float(around), b = kPi * float(j) / float(down);
			s.ball_unit.push_back(Vec3(std::sin(b) * std::cos(a), std::cos(b), std::sin(b) * std::sin(a)));
			const float grey = (i / 4) % 2 ? 0.75f : 0.55f;
			s.ball_colors.insert(s.ball_colors.end(), { grey, grey, grey + 0.03f });
		}
}

// the sphere where it is, turned by the time it has spun
void PlaceBall(Scene& s, Real time) {
	const Real a = s.spin * time, c = std::cos(a), n = std::sin(a);
	ParticleData& p = s.ball.particles;
	for (std::size_t k = 0; k < s.ball_unit.size(); k++) {
		const Vec3& u = s.ball_unit[k];
		p.x[k] = s.centre.x + s.radius * (c * u.x + n * u.z);
		p.y[k] = s.centre.y + s.radius * u.y;
		p.z[k] = s.centre.z + s.radius * (-n * u.x + c * u.z);
	}
}

// the obstacle as an ellipsoid (the demos', or a sphere turned by the time it has spun)
Ellipsoid Obstacle(const Scene& s, Real time) {
	if (s.obstacle == 1)
		return DemoEllipsoid();
	Ellipsoid e;
	const Real a = s.spin * time, c = std::cos(a), n = std::sin(a), r = s.radius;
	// scale r, turn about y by a, move to the centre (column major), and back
	const Real t[16] = { r * c, 0, -r * n, 0, 0, r, 0, 0, r * n, 0, r * c, 0, s.centre.x, s.centre.y, s.centre.z, 1 };
	const Real i[16] = { c / r, 0, n / r, 0, 0, 1 / r, 0, 0, -n / r, 0, c / r, 0, 0, 0, 0, 1 };
	for (int k = 0; k < 16; k++) { e.transform.m[k] = t[k]; e.inverse.m[k] = i[k]; }
	const Vec3 back = e.inverse.Transform(s.centre, 0);		// the inverse's translation: -R^T S^-1 centre
	e.inverse.m[12] = -back.x; e.inverse.m[13] = -back.y; e.inverse.m[14] = -back.z;
	e.radius = Real(1.02);		// a little off the surface
	return e;
}

}	// namespace

int main(int argc, char** argv) {
	int number = 1;
	for (int i = 1; i + 1 < argc; i++)
		if (!std::strcmp(argv[i], "--scene")) number = std::atoi(argv[i + 1]);
	if (number < 1 || number > 6) number = 1;

	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: PBD with self-collision (1-6: scene; B: BVH; V: its level; R: restart)", argc, argv))
		return 1;

	const Ground ground(0, Real(0.8));		// friction: the ribbon piles up, the cloth's border holds
	Scene scene;
	const int iterations = 10;
	PbdSolver solver;
	SelfCollision self;
	Real time = 0;
	auto restart = [&]() {
		scene = MakeScene(number);
		if (scene.obstacle == 2)
			MakeBall(scene);
		solver = PbdSolver();
		solver.iterations = iterations;		// the stiffness for 10 iterations...
		solver.k_damp = number == 6 ? solver.k_damp : 0;		// no global damping across separate pieces
		solver.Init(scene.cloth, 1, scene.k_bend);
		solver.iterations = 1;		// ...done one at a time, with the contacts in between
		self.Init(scene.cloth);		// a refitted BVH
		self.thickness = Real(0.01);
		self.max_correction = Real(0.02);
		time = 0;
		viewer.SetView(scene.target, scene.distance, scene.yaw, scene.pitch);
		std::printf("scene %d: %s, %zu particles\n", number, scene.name, scene.cloth.num_particles());
	};
	restart();

	const Real k_mouse = IterationStiffness(0.5f, iterations);
	std::vector<Contact> contacts, touching;		// touching: two per particle (the ground, the obstacle)
	std::vector<float> boxes;
	bool show_bvh = false;
	// timing and counts for the window's title, over 30 frames
	SelfCollisionStats stats;
	double step_ms = 0, resolve_ms = 0;
	std::size_t frozen = 0;
	int frames = 0;
	int level = 3;
	FixedTimeStep stepper(Real(1) / 60, 5);

	while (viewer.NextFrame()) {
		for (int k = 1; k <= 6; k++)
			if (viewer.KeyPressed(GLFW_KEY_0 + k)) { number = k; restart(); }
		if (viewer.KeyPressed(GLFW_KEY_R)) restart();
		if (viewer.KeyPressed(GLFW_KEY_B)) show_bvh = !show_bvh;
		if (viewer.KeyPressed(GLFW_KEY_V)) level = (level + 1) % 16;

		ParticleData& p = scene.cloth.particles;
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);
		PbdMouse mouse;
		if (drag.index != -1 && p.inv_mass[drag.index] > 0) {
			mouse.index = drag.index;
			mouse.target = drag.target;
			mouse.k_prime = k_mouse;
		}

		stepper.AddTime(viewer.FrameSeconds());
		const auto frame_start = std::chrono::steady_clock::now();
		while (stepper.TakeStep()) {
			const Real h = stepper.step / scene.substeps;
			Vec3Array& q = solver.predicted;
			for (int s = 0; s < scene.substeps; s++) {
				time += h;
				// the twisting ribbon's lower end, turned and raised (held particles
				// move with the positions; Finish() gives them no velocity)
				const Real a = scene.twist * time, c = std::cos(a), n = std::sin(a);
				const Real up = scene.rise * (time < scene.rise_time ? time : scene.rise_time);
				for (std::size_t k = 0; k < scene.kinematic.size(); k++) {
					const Vec3& o = scene.offsets[k];
					const std::size_t i = std::size_t(scene.kinematic[k]);
					p.x[i] = scene.axis.x + c * o.x + n * o.z;
					p.y[i] = scene.axis.y + o.y + up;
					p.z[i] = scene.axis.z - n * o.x + c * o.z;
				}
				// predict; gather the pairs of cloth closer than twice the thickness
				solver.Predict(p, h);
				const Points xs{ p.x.data(), p.y.data(), p.z.data() }, qs{ q.x.data(), q.y.data(), q.z.data() };
				self.Gather(xs, qs, self.thickness);
				const Ellipsoid e = Obstacle(scene, time);
				// the iterations: the constraints, the ground and the obstacle, and
				// the gathered pairs kept apart, all together, so that layers of
				// cloth stack up. Every particle that touched the ground or the
				// obstacle on the way keeps its contact for the friction afterwards
				// (which takes back the sliding along them; a spinning sphere's
				// surface moves)
				touching.assign(2 * q.size(), Contact());
				for (int it = 0; it < iterations; it++) {
					solver.Project(p, mouse, Ground(-Real(1e30)));
					contacts.clear();
					FindObstacleContacts(ground, nullptr, 0, false, qs, q.size(), contacts);
					const std::size_t on_ground = contacts.size();
					if (scene.obstacle)
						FindObstacleContacts(Ground(-Real(1e30)), &e, scene.friction, false, qs, q.size(), contacts);
					for (std::size_t k = 0; k < contacts.size(); k++) {
						Contact& con = contacts[k];
						if (k >= on_ground) {
							const Vec3 r = con.target - scene.centre;
							con.velocity = Vec3(scene.spin * r.z, 0, -scene.spin * r.x);		// spinning about y
						}
						ApplyContactPosition(con, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
						Contact& t = touching[2 * std::size_t(con.i[0]) + (k >= on_ground ? 1 : 0)];
						const Real pushed = t.count ? t.distance : 0;		// how far, over all the iterations
						t = con;
						t.distance += pushed;
					}
					self.ApplyGathered(q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
				}
				for (const Contact& con : touching)
					if (con.count)
						ApplyContactPositionFriction(con, xs, h, q.x.data(), q.y.data(), q.z.data());
				self.ApplyGatheredFriction(xs, scene.self_friction, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
				// self-collision, from where the particles are (p) to where PBD
				// put them (q): pushed apart, or put back
				const auto t0 = std::chrono::steady_clock::now();
				stats = self.Resolve(xs, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
				resolve_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
				frozen += stats.frozen;
				// v = (q - x) / h, x = q
				solver.Finish(p, h);
			}
		}
		step_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - frame_start).count();
		if (++frames == 30) {
			char title[256];
			std::snprintf(title, sizeof(title), "%d: %s | %zu particles | step %.1f ms (Resolve %.1f) | pairs %zu + %zu | put back %zu",
			              number, scene.name, scene.cloth.num_particles(), step_ms / frames, resolve_ms / frames,
			              self.gathered().size(), stats.contacts, frozen);
			viewer.SetTitle(title);
			step_ms = resolve_ms = 0;
			frozen = 0;
			frames = 0;
		}

		viewer.DrawScene(Obstacle(scene, time), scene.obstacle == 1);
		if (scene.obstacle == 2) {
			PlaceBall(scene, time);
			viewer.DrawSurface(scene.ball, scene.ball_colors);
		}
		viewer.DrawSurface(scene.cloth, scene.colors, scene.two_tone ? scene.back : nullptr);
		if (drag.index != -1)
			viewer.DrawMouseSpring(Vec3(p.x[drag.index], p.y[drag.index], p.z[drag.index]));
		// one level of the BVH over the triangles: its boxes cover the triangles
		// and how far they move in a substep
		if (show_bvh) {
			const auto* bvh = dynamic_cast<const BvhBroadPhase*>(&self.broad_phase());
			if (bvh) {
				boxes.clear();
				const int depth = bvh->triangle_tree().depth(), shown = level < depth ? level : depth;
				bvh->triangle_tree().ForEachNode([&](const Box& b, int d, bool leaf) {
					if (d == shown || (leaf && d < shown)) AppendBoxLines(b, boxes);
				});
				viewer.DrawLineList(boxes, 0.2f, 0.6f, 0.9f);
			}
		}
	}
	return 0;
}
