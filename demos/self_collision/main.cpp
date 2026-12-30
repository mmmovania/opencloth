// Last modified: 30 December 2026
// demos/self_collision: position based dynamics with self-collision (#49), on
// opencloth_core: the cloth never passes through itself. Ten scenes (keys 1
// to 9, and 0 for the tenth; --scene N on the command line):
//   1  a falling ribbon: 0.2 x 8 m, let go in a loose helix; it lands on its
//      end and coils into a pile (as the 0.1 demo OpenCloth_PBD_SelfCollision_CCD)
//   2  a cloth falls onto a sphere just over the ground; the sphere spins and,
//      by friction, winds the cloth's middle round into spiral folds
//   3  ten sheets, each turned a little from the last, fall onto a sphere and
//      the ground and stack up
//   4  a sheet held at its corners, and a smaller one falling onto it
//   5  a twisting ribbon: both ends held in place, the top still and the
//      bottom turned round and round, until it twists up
//   6  a tight ribbon held by two cylinders, at its top and bottom, turning
//      the opposite ways in place: it winds into a braid between them, and
//      the turning stops once the braid is tight (the ribbon 4 % longer
//      than at rest: [ and ] change it)
//   7  a cylinder drops into a ribbon hanging as a U, then turns about the
//      vertical and winds the two strands round each other (a swing wound up)
//   8  the 0.1 demos' cloth on the ellipsoid, to fold over by dragging
//   9  a cloth falls onto a table, a triangle mesh collider (#30)
//   10 a cloth falls onto a torus, a signed distance field built from its mesh (#30)
// B shows the BVH over the triangles and V picks its level (the boxes of one
// level of the tree, from the root to the leaves); R restarts the scene. The
// window's title shows the time a step takes and how many pairs are kept apart
// (scene 6: also the turns and how much longer the ribbon is).
//
// Each substep:
// 1. PBD predicts the positions, and SelfCollision::Gather() finds the pairs
//    of cloth (vertex-triangle, edge-edge) closer than twice the thickness.
// 2. Ten iterations of the constraints, the ground and the obstacles (a
//    sphere or ellipsoid, capsules, a triangle mesh or a distance field), and the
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
#include "opencloth/mesh_collider.h"
#include "opencloth/pbd.h"
#include "opencloth/stepping.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <memory>
#include <string>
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
	// capsules (rollers): moving at 'velocity' and spinning at 'spin' rad/s about the vertical through 'pivot'
	struct Roller {
		Capsule shape;
		Vec3 velocity, pivot;
		Real spin = 0;
	};
	std::vector<Roller> rollers;
	// a still shape: a triangle mesh collider, or a signed distance field (and
	// the mesh drawn for it)
	std::shared_ptr<MeshCollider> mesh;
	std::shared_ptr<SdfCollider> sdf;
	TriangleMesh shape;
	Real shape_margin = Real(0.01);		// how far the particles keep off it: half the spacing, so that the
										// triangles between them do not cut its sharp edges
	// what moves by itself, every substep at 'time': held particles (their
	// predicted positions, q) and the rollers
	std::function<void(Scene&, Vec3Array& q, Real time)> animate;
	Real tight = Real(0.04);			// scene 6: how much longer than at rest the ribbon is when the turning stops
	std::string status;					// what animate reports, for the title
	// the sphere, drawn: its points at radius 1 and colours (stripes, to see it spin)
	Cloth ball;
	std::vector<Vec3> ball_unit;
	std::vector<float> ball_colors;
	// the camera
	Vec3 target = Vec3(0, 1, 0);
	float distance = 7, yaw = 30, pitch = 20;
};

Vec3 At(const ParticleData& p, int i) { return Vec3(p.x[std::size_t(i)], p.y[std::size_t(i)], p.z[std::size_t(i)]); }
void Put(Vec3Array& q, int i, const Vec3& v) { q.set(std::size_t(i), v.x, v.y, v.z); }

// v turned by a about the vertical through the origin
Vec3 TurnAboutY(const Vec3& v, Real a) {
	const Real c = std::cos(a), n = std::sin(a);
	return Vec3(c * v.x + n * v.z, v.y, -n * v.x + c * v.z);
}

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
		// a sheet held at its corners; a smaller one, turned by 45 degrees,
		// falls onto it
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
		// a ribbon held at both ends, in place: the top still, the bottom turned
		// round and round about the vertical, until the ribbon twists up
		s.name = "a twisting ribbon";
		const int across = 3, along = 39;
		s.cloth = Ribbon(across, along, Real(0.18), Real(2.37), Vec3(0, Real(2.55), 0));
		const int row = across + 1;
		std::vector<int> turned;
		std::vector<Vec3> start;
		for (int i = 0; i < row; i++) {
			s.cloth.Pin(std::uint32_t(i));		// the top row, held
			const int b = along * row + i;		// the bottom row, turned
			s.cloth.Pin(std::uint32_t(b));
			turned.push_back(b);
			start.push_back(At(s.cloth.particles, b));
		}
		const Real omega = Real(2.2);
		s.animate = [turned, start, omega](Scene&, Vec3Array& q, Real time) {
			for (std::size_t k = 0; k < turned.size(); k++)
				Put(q, turned[k], TurnAboutY(start[k], omega * time));
		};
		Paint(s, 0, 0.86f, 0.32f, 0.3f);
		s.two_tone = true;
		s.back[0] = 0.93f; s.back[1] = 0.85f; s.back[2] = 0.7f;
		s.self_friction = Real(0.35);
		s.target = Vec3(0, Real(1.35), 0); s.distance = 3.4f; s.pitch = 10;
	} else if (number == 6) {
		// a ribbon gripped at its top and bottom by two cylinders (capsules), its
		// ends held just off them (held on their axes, the particles beside the
		// ends were pushed out of the capsules every iteration and those quads
		// stretched without bound); the cylinders turn the opposite ways about
		// the vertical, in place, and wind the ribbon into a braid between them.
		// The ribbon is short and starts tight, its ends its length apart. A
		// ribbon of width w twisted by t between ends L apart needs edges
		// sqrt(L^2 + (t w / 2)^2) long, so with the ends fixed every turn
		// stretches it; the scene measures each substep how much longer the
		// ribbon is than at rest (its edges along its length, on average), and
		// once that passes 'tight' (4 %; [ and ] change it) the turning eases to
		// a stop over half a second and stays stopped: the braid is tight. (The
		// largest edge stretch, near the ends, runs far ahead of it: past 10 %
		// within half a turn.) (Before, the bottom cylinder rose to give the twist its
		// slack, for three turns.)
		s.name = "a ribbon twisted tight between two cylinders";
		const int across = 13, along = 14;
		const Real top = Real(1.45), bottom = Real(0.36), width = Real(0.2), radius = Real(0.09);
		const Real off = Real(1.02) * radius + Real(0.005);		// the capsules' contact radius and a little more
		const Real length = (top - off) - (bottom + off);
		s.cloth = Ribbon(across, along, width, length, Vec3(0, top - off, 0));
		const int row = across + 1;
		std::vector<int> held;
		std::vector<Vec3> start;
		std::vector<Real> sense;
		for (int i = 0; i < row; i++)
			for (int j : { 0, along }) {
				const int k = j * row + i;
				s.cloth.Pin(std::uint32_t(k));
				held.push_back(k);
				start.push_back(At(s.cloth.particles, k));
				sense.push_back(j == 0 ? 1 : -1);		// the top one way, the bottom the other
			}
		const Real half = width / 2 + Real(0.04), omega = 2, ease = Real(0.5);
		for (Real y : { top, bottom }) {
			Scene::Roller r;
			r.shape = Capsule{ Vec3(-half, y, 0), Vec3(half, y, 0), radius };
			r.pivot = Vec3(0, y, 0);
			s.rollers.push_back(r);
		}
		// the turning's state: each end's angle, the last time, and when it was found tight (-1: not yet)
		struct Turning { Real angle = 0, last = 0, tight_at = -1, stretch = 0; };
		auto state = std::make_shared<Turning>();
		const Real du = width / Real(across), dv = length / Real(along);
		s.animate = [held, start, sense, omega, ease, half, top, bottom, state, across, along, row, du, dv](Scene& sc, Vec3Array& q, Real time) {
			Turning& t = *state;
			if (time < t.last) *state = Turning();		// a restart
			// how tight the ribbon is: its edges along its length, stretched on
			// average (the ribbon's own length over its rest length, less 1),
			// and the most any edge is
			Real mean = 0, most = 0;
			for (int j = 0; j < along; j++)
				for (int i = 0; i <= across; i++) {
					const std::size_t k = std::size_t(j * row + i), n = k + std::size_t(row);
					const Real e = Length(Vec3(q.x[n] - q.x[k], q.y[n] - q.y[k], q.z[n] - q.z[k])) / dv - 1;
					mean += e;
					most = std::max(most, e);
				}
			mean /= Real(along * row);
			t.stretch = mean;
			if (t.tight_at < 0 && mean > sc.tight) t.tight_at = time;
			// the rate: eased in over 'ease', eased out over 'ease' once tight
			Real rate = omega * std::min(Real(1), time / ease);
			if (t.tight_at >= 0) rate *= std::max(Real(0), 1 - (time - t.tight_at) / ease);
			t.angle += rate * std::max(Real(0), time - t.last);
			t.last = time;
			for (std::size_t k = 0; k < held.size(); k++) Put(q, held[k], TurnAboutY(start[k], sense[k] * t.angle));
			for (std::size_t k = 0; k < 2; k++) {
				Scene::Roller& r = sc.rollers[k];
				const Real turn = (k == 0 ? 1 : -1) * t.angle, y = k == 0 ? top : bottom;
				r.shape.a = TurnAboutY(Vec3(-half, y, 0), turn);
				r.shape.b = TurnAboutY(Vec3(half, y, 0), turn);
				r.spin = (k == 0 ? 1 : -1) * rate;
			}
			char text[160];
			std::snprintf(text, sizeof(text), " | %.2f turns, ribbon %.1f %% longer (tight at %.0f %%%s), an edge at most %.0f %%",
			              double(2 * t.angle / (2 * kPi)), double(mean) * 100, double(sc.tight) * 100, t.tight_at >= 0 ? ": stopped" : "",
			              double(most) * 100);
			sc.status = text;
		};
		Paint(s, 0, 0.9f, 0.4f, 0.38f);
		s.two_tone = true;
		s.back[0] = 0.75f; s.back[1] = 0.25f; s.back[2] = 0.25f;
		s.friction = Real(0.6);
		s.self_friction = Real(0.4);
		s.substeps = 2;
		s.target = Vec3(0, Real(0.9), 0); s.distance = Real(2.4); s.pitch = 12;
	} else if (number == 7) {
		// a ribbon hangs as a deep U from two anchors; a cylinder drops into the
		// sling, settles, then turns about the vertical, the band of ribbon under
		// it held, and winds the two strands round each other like a swing
		// wound up; the anchors move in a little to give slack
		s.name = "a cylinder winds up a ribbon sling";
		const int across = 11, along = 79;
		const Real spacing = Real(0.024), span = 1, top = Real(1.9), dip = Real(0.76);
		GridDesc g;
		g.nx = across; g.ny = along;
		s.cloth = MakeGrid(g);
		ParticleData& p = s.cloth.particles;
		const int row = across + 1;
		for (int j = 0; j <= along; j++)
			for (int i = 0; i < row; i++) {
				const Real u = Real(j) / along;
				p.set_position(std::size_t(j * row + i), -span / 2 + span * u, top - dip * std::sin(kPi * u), (Real(i) - Real(across) / 2) * spacing);
			}
		s.cloth.ComputeRestLengths();		// the U at rest
		std::vector<int> ends;
		for (int i = 0; i < row; i++)
			for (int j : { 0, along }) {
				s.cloth.Pin(std::uint32_t(j * row + i));
				ends.push_back(j * row + i);
			}
		const Real radius = Real(0.09), half = Real(0.3), drop_from = Real(1.75), rest = Real(1.16);
		Scene::Roller r;
		r.shape = Capsule{ Vec3(0, drop_from, -half), Vec3(0, drop_from, half), radius };
		s.rollers.push_back(r);
		struct Wind {
			int phase = 0;						// 0 falling, 1 settling, 2 winding
			Real landed = 0, started = 0;
			std::vector<int> band;				// the ribbon under the cylinder, held while it winds
			std::vector<Vec3> band_start;
		};
		auto w = std::make_shared<Wind>();
		const int middle = along / 2, grip = 3;
		const Real omega = 2, rise = Real(0.02), most_rise = Real(0.25), draw_in = Real(0.04), least_span = Real(0.36);
		s.animate = [=](Scene& sc, Vec3Array& q, Real time) {
			Scene::Roller& c = sc.rollers[0];
			ParticleData& pd = sc.cloth.particles;
			if (w->phase == 0) {		// falling (scripted)
				Real y = drop_from - Real(4.9) * time * time;
				if (y <= rest) { y = rest; w->phase = 1; w->landed = time; }
				c.shape.a = Vec3(0, y, -half); c.shape.b = Vec3(0, y, half);
				c.velocity = Vec3(0, y > rest ? -Real(9.8) * time : 0, 0);
			} else if (w->phase == 1) {		// settling in the sling
				c.velocity = Vec3(0, 0, 0);
				if (time - w->landed > Real(0.5)) {
					w->phase = 2;
					w->started = time;
					for (int j = middle - grip; j <= middle + grip; j++)
						for (int i = 0; i < row; i++) {
							const int k = j * row + i;
							pd.inv_mass[std::size_t(k)] = 0;
							w->band.push_back(k);
							w->band_start.push_back(At(pd, k));
						}
				}
			} else {		// winding, about the vertical
				const Real t = time - w->started, a = omega * t;
				const Real up = rise * t < most_rise ? rise * t : most_rise;
				for (std::size_t k = 0; k < w->band.size(); k++)
					Put(q, w->band[k], TurnAboutY(w->band_start[k], a) + Vec3(0, up, 0));
				const Real y = rest + up;
				c.shape.a = TurnAboutY(Vec3(0, y, -half), a);
				c.shape.b = TurnAboutY(Vec3(0, y, half), a);
				c.pivot = Vec3(0, y, 0);
				c.spin = omega;
				c.velocity = Vec3(0, rise * t < most_rise ? rise : 0, 0);
				// the anchors move in, to give the strands slack to wrap round each other
				const Real x = span / 2 - draw_in * t > least_span / 2 ? span / 2 - draw_in * t : least_span / 2;
				for (int k : ends) {
					const Vec3 e = At(pd, k);
					Put(q, k, Vec3(e.x < 0 ? -x : x, top, e.z));
				}
			}
		};
		Paint(s, 0, 0.92f, 0.42f, 0.4f);
		s.two_tone = true;
		s.back[0] = 0.7f; s.back[1] = 0.22f; s.back[2] = 0.22f;
		s.friction = Real(0.9);
		s.self_friction = Real(0.4);
		s.target = Vec3(0, Real(1.3), 0); s.distance = Real(2.8); s.pitch = 12;
	} else if (number == 9) {
		// a cloth falls onto a table, a triangle mesh (its top and legs are
		// boxes): it drapes over the edges and corners, and the legs
		s.name = "a cloth on a table (triangle mesh)";
		const Real top = Real(0.75), w = Real(0.6), d = Real(0.4), leg = Real(0.03);
		s.shape = BoxMesh(Vec3(-w, top - Real(0.04), -d), Vec3(w, top, d));
		for (Real x : { -w + Real(0.05), w - Real(0.05) - 2 * leg })
			for (Real z : { -d + Real(0.05), d - Real(0.05) - 2 * leg })
				s.shape.Append(BoxMesh(Vec3(x, 0, z), Vec3(x + 2 * leg, top - Real(0.04), z + 2 * leg)));
		s.mesh = std::make_shared<MeshCollider>();
		s.mesh->Build(s.shape);
		s.cloth = Sheet(40, Real(2), Vec3(0, Real(1.1), 0), Real(0.35));
		s.shape_margin = Real(0.025);
		Paint(s, 0, 0.35f, 0.62f, 0.5f);
		s.friction = Real(0.5);
		s.target = Vec3(0, Real(0.55), 0); s.distance = Real(3.2); s.yaw = 35; s.pitch = 28;
	} else if (number == 10) {
		// a cloth falls onto a torus, a signed distance field built from its
		// mesh: it sags into the hole and folds round the tube
		s.name = "a cloth on a torus (signed distance field)";
		s.shape = TorusMesh(Vec3(0, Real(0.25), 0), Real(0.45), Real(0.2), 64, 32);
		s.sdf = std::make_shared<SdfCollider>();
		s.sdf->BuildFromMesh(s.shape, Real(0.02), Real(0.1));
		s.cloth = Sheet(30, Real(1.2), Vec3(0, Real(0.8), 0), Real(0.2));
		s.shape_margin = Real(0.015);
		Paint(s, 0, 0.62f, 0.45f, 0.85f);
		s.friction = Real(0.4);
		s.target = Vec3(0, Real(0.3), 0); s.distance = Real(2.6); s.yaw = 30; s.pitch = 35;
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

// a capsule to draw: rings round the x axis (its length 2 half), a round end
// at each side; its points in its own frame, and stripes along it
struct CapsuleMesh {
	Cloth mesh;
	std::vector<Vec3> local;
	std::vector<float> colors;
};

CapsuleMesh MakeCapsuleMesh(Real half, Real radius) {
	const int around = 24, cap = 8, rings = 2 * (cap + 1);
	CapsuleMesh m;
	GridDesc g;
	g.nx = around; g.ny = rings - 1;
	m.mesh = MakeGrid(g);
	for (int j = 0; j < rings; j++) {
		// the left end from its tip to the rim, then the right end from its rim to its tip
		const bool left = j <= cap;
		const Real f = kPi / 2 * Real(left ? cap - j : j - cap - 1) / cap;
		const Real x = left ? -half - radius * std::sin(f) : half + radius * std::sin(f), rho = radius * std::cos(f);
		for (int i = 0; i <= around; i++) {
			const Real a = 2 * kPi * Real(i) / around;
			m.local.push_back(Vec3(x, rho * std::cos(a), rho * std::sin(a)));
			const float grey = (i / 3) % 2 ? 0.78f : 0.62f;
			m.colors.insert(m.colors.end(), { grey, grey, grey + 0.04f });
		}
	}
	return m;
}

// the mesh along the capsule's segment, its own y as near the vertical as it can be
void PlaceCapsuleMesh(CapsuleMesh& m, const Capsule& c) {
	const Vec3 centre = Real(0.5) * (c.a + c.b);
	Vec3 ex = c.b - c.a;
	ex = (Real(1) / Length(ex)) * ex;
	Vec3 ey = Vec3(0, 1, 0) - Dot(Vec3(0, 1, 0), ex) * ex;
	ey = Length(ey) > Real(1e-6) ? (Real(1) / Length(ey)) * ey : Vec3(1, 0, 0);
	const Vec3 ez = Cross(ex, ey);
	ParticleData& p = m.mesh.particles;
	for (std::size_t k = 0; k < m.local.size(); k++) {
		const Vec3 v = centre + m.local[k].x * ex + m.local[k].y * ey + m.local[k].z * ez;
		p.set_position(k, v.x, v.y, v.z);
	}
}

// a triangle mesh to draw: flat, every triangle its own three vertices (a
// box's faces stay sharp), or smooth, the vertices shared (a torus)
Cloth ShapeCloth(const TriangleMesh& mesh, bool flat, std::vector<float>& colors) {
	Cloth c;
	colors.clear();
	if (flat) {
		c.particles.resize(mesh.triangles.size());
		for (std::size_t k = 0; k < mesh.triangles.size(); k++) {
			const Vec3& v = mesh.vertices[mesh.triangles[k]];
			c.particles.set_position(k, v.x, v.y, v.z);
			c.triangles.push_back(std::uint32_t(k));
		}
	} else {
		c.particles.resize(mesh.vertices.size());
		for (std::size_t k = 0; k < mesh.vertices.size(); k++) c.particles.set_position(k, mesh.vertices[k].x, mesh.vertices[k].y, mesh.vertices[k].z);
		c.triangles = mesh.triangles;
	}
	for (std::size_t k = 0; k < c.particles.size(); k++) colors.insert(colors.end(), { 0.62f, 0.6f, 0.58f });
	return c;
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
	if (number < 1 || number > 10) number = 1;

	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: PBD with self-collision (1-9, 0: scene; B: BVH; V: its level; R: restart)", argc, argv))
		return 1;

	const Ground ground(0, Real(0.8));		// friction: the ribbon piles up, the cloth's border holds
	Scene scene;
	std::vector<CapsuleMesh> roller_meshes;
	Cloth shape;		// the still shape (table, torus), drawn
	std::vector<float> shape_colors;
	const int iterations = 10;
	PbdSolver solver;
	SelfCollision self;
	Real time = 0;
	Real tight = Real(0.04);		// scene 6's, kept across restarts ([ and ])
	auto restart = [&]() {
		scene = MakeScene(number);
		scene.tight = tight;
		if (scene.obstacle == 2)
			MakeBall(scene);
		shape = ShapeCloth(scene.shape, !scene.sdf, shape_colors);
		roller_meshes.clear();
		for (const Scene::Roller& r : scene.rollers)
			roller_meshes.push_back(MakeCapsuleMesh(Length(r.shape.b - r.shape.a) / 2, r.shape.radius));
		solver = PbdSolver();
		solver.iterations = iterations;		// the stiffness for 10 iterations...
		solver.k_damp = scene.obstacle == 1 ? solver.k_damp : 0;		// no global damping across separate pieces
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
		for (int k = 1; k <= 10; k++)
			if (viewer.KeyPressed(GLFW_KEY_0 + k % 10)) { number = k; restart(); }		// 0: scene 10
		if (viewer.KeyPressed(GLFW_KEY_R)) restart();
		if (viewer.KeyPressed(GLFW_KEY_B)) show_bvh = !show_bvh;
		if (viewer.KeyPressed(GLFW_KEY_V)) level = (level + 1) % 16;
		if (viewer.KeyPressed(GLFW_KEY_LEFT_BRACKET)) scene.tight = tight = std::max(Real(0.01), tight - Real(0.01));		// scene 6
		if (viewer.KeyPressed(GLFW_KEY_RIGHT_BRACKET)) scene.tight = tight = std::min(Real(0.1), tight + Real(0.01));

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
				// predict; gather the pairs of cloth closer than twice the thickness
				solver.Predict(p, h);
				if (scene.animate)		// held particles where they go, the rollers
					scene.animate(scene, q, time);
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
					for (std::size_t k = on_ground; k < contacts.size(); k++) {
						const Vec3 r = contacts[k].target - scene.centre;
						contacts[k].velocity = Vec3(scene.spin * r.z, 0, -scene.spin * r.x);		// spinning about y
					}
					for (const Scene::Roller& roller : scene.rollers) {
						Capsule shape = roller.shape;
						shape.radius *= Real(1.02);		// a little off the surface
						Contact con;
						for (std::size_t i = 0; i < q.size(); i++)
							if (p.inv_mass[i] > 0 && CapsuleContact(shape, int(i), qs(int(i)), scene.friction, con)) {
								const Vec3 r = con.target - roller.pivot;
								con.velocity = roller.velocity + Vec3(roller.spin * r.z, 0, -roller.spin * r.x);
								contacts.push_back(con);
							}
					}
					// the still shapes: the mesh from where each particle was (so a fast
					// one cannot pass through a thin part), the field where it is now
					if (scene.mesh)
						scene.mesh->FindContacts(xs, qs, q.size(), scene.shape_margin, scene.friction, contacts);
					if (scene.sdf)
						scene.sdf->FindContacts(qs, q.size(), scene.shape_margin, scene.friction, contacts);
					for (std::size_t k = 0; k < contacts.size(); k++) {
						Contact& con = contacts[k];
						if (p.inv_mass[std::size_t(con.i[0])] <= 0)
							continue;		// held: it goes where the scene puts it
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
			char title[384];
			std::snprintf(title, sizeof(title), "%d: %s | %zu particles | step %.1f ms (Resolve %.1f) | pairs %zu + %zu | put back %zu%s",
			              number, scene.name, scene.cloth.num_particles(), step_ms / frames, resolve_ms / frames,
			              self.gathered().size(), stats.contacts, frozen, scene.status.c_str());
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
		for (std::size_t k = 0; k < scene.rollers.size(); k++) {
			PlaceCapsuleMesh(roller_meshes[k], scene.rollers[k].shape);
			viewer.DrawSurface(roller_meshes[k].mesh, roller_meshes[k].colors);
		}
		if (!scene.shape.triangles.empty())
			viewer.DrawSurface(shape, shape_colors);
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
