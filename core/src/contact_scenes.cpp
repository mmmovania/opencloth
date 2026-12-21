// Last modified: 21 December 2026
// opencloth/contact_scenes.cpp: see contact_scenes.h
#include "opencloth/contact_scenes.h"

#include <algorithm>
#include <cmath>

namespace opencloth {

namespace {

const Real kPi = Real(3.14159265358979);

// a square cloth of 'size' m, level at height y, centred over (0, 0) and
// turned by 'turn' about the vertical
Cloth LevelCloth(int quads, Real size, Real y, Real gsm, Real turn = 0) {
	const Real c = std::cos(turn), s = std::sin(turn), h = size / 2;
	GridDesc g;
	g.nx = g.ny = quads;
	g.size_u = g.size_v = size;
	g.axis_u[0] = c; g.axis_u[1] = 0; g.axis_u[2] = s;
	g.axis_v[0] = -s; g.axis_v[1] = 0; g.axis_v[2] = c;
	g.origin[0] = -h * (c - s);
	g.origin[1] = y;
	g.origin[2] = -h * (s + c);
	g.gsm = gsm;
	return MakeGrid(g);
}

// the unit vector along v, or zero
Vec3 Direction(const Vec3& v) {
	const Real len = Length(v);
	return len > 0 ? v / len : Vec3(0, 0, 0);
}

// v turned by 'angle' about the unit vector a (Rodrigues)
Vec3 Turn(const Vec3& v, const Vec3& a, Real angle) {
	const Real c = std::cos(angle), s = std::sin(angle);
	return c * v + s * Cross(a, v) + (Real(1.0) - c) * Dot(a, v) * a;
}

}	// namespace

const char* ContactSceneName(int kind) {
	switch (kind) {
	case 1: return "drape on a sphere";
	case 2: return "cloth on a rotating sphere";
	case 3: return "twisted cloth";
	case 4: return "cloth through a funnel";
	case 5: return "layers on a rotating sphere";
	default: return "?";
	}
}

TriangleMesh FunnelMesh(Real r_top, Real y_top, Real r_neck, Real y_neck, int around, int rings) {
	TriangleMesh m;
	for (int k = 0; k <= rings; k++) {
		const Real t = Real(k) / Real(rings);
		const Real r = r_top + t * (r_neck - r_top), y = y_top + t * (y_neck - y_top);
		for (int a = 0; a < around; a++) {
			const Real angle = 2 * kPi * Real(a) / Real(around);
			m.vertices.push_back(Vec3(r * std::cos(angle), y, r * std::sin(angle)));
		}
	}
	for (int k = 0; k < rings; k++)
		for (int a = 0; a < around; a++) {
			const std::uint32_t i0 = std::uint32_t(k * around + a), i1 = std::uint32_t(k * around + (a + 1) % around);
			const std::uint32_t j0 = i0 + std::uint32_t(around), j1 = i1 + std::uint32_t(around);
			// counter-clockwise seen from outside the cone
			m.triangles.insert(m.triangles.end(), { i0, i1, j0, i1, j1, j0 });
		}
	return m;
}

ContactScene MakeContactScene(int kind, int quads, Real gsm) {
	ContactScene s;
	s.kind = std::min(std::max(kind, 1), kNumContactScenes);
	switch (ContactSceneKind(s.kind)) {
	case ContactSceneKind::Drape:
		s.cloth = LevelCloth(quads, Real(2.0), Real(1.7), gsm);
		s.sphere = true;
		s.centre = Vec3(0, 1, 0);
		s.radius = Real(0.5);
		s.friction = Real(0.3);
		s.duration = 5;
		s.look_at = Vec3(0, Real(0.8), 0);
		s.view_distance = Real(4.2);
		s.view_pitch = 25;
		break;
	case ContactSceneKind::RotatingSphere:
		s.cloth = LevelCloth(quads, Real(3.0), Real(0.8), gsm);
		s.sphere = true;
		s.centre = Vec3(0, Real(0.35), 0);
		s.radius = Real(0.35);
		s.friction = Real(0.8);
		s.spin = Real(3.0);
		s.spin_from = 1;
		s.duration = 8;
		s.look_at = Vec3(0, Real(0.3), 0);
		s.view_distance = Real(5.5);
		s.view_pitch = 40;
		break;
	case ContactSceneKind::Twist: {
		// a ribbon 1 m long and a quarter of that wide, twice as many quads
		// along it as 'quads' and half as many across
		const int along = 2 * quads, across = std::max(2, quads / 2);
		GridDesc g;
		g.nx = along;
		g.ny = across;
		g.size_u = 1;
		g.size_v = Real(0.25);
		g.origin[0] = -Real(0.5);
		g.origin[1] = Real(1.5);
		g.origin[2] = -Real(0.125);
		g.gsm = gsm;
		s.cloth = MakeGrid(g);
		s.axis_point = Vec3(0, Real(1.5), 0);
		s.axis = Vec3(1, 0, 0);
		s.duration = 8;
		s.twist = kPi / 8;					// each end half a turn in 8 s, a full turn between them
		s.squeeze = Real(0.2) / s.duration;	// 0.2 m in each, so the ends end 0.6 m apart
		for (int j = 0; j <= across; j++)
			for (int i : { 0, along }) {
				const std::uint32_t k = GridIndex(along, i, j);
				s.cloth.Pin(k);
				s.held.push_back(k);
				const ParticleData& p = s.cloth.particles;
				s.held_start.push_back(Vec3(p.x[k], p.y[k], p.z[k]));
			}
		s.look_at = Vec3(0, Real(1.3), 0);
		s.view_distance = Real(1.8);
		s.view_yaw = 25;
		s.view_pitch = 20;
		break;
	}
	case ContactSceneKind::Layers:
		// three cloths, each turned 15 degrees from the one below and 6 cm above it
		s.layers = 3;
		s.cloth = LevelCloth(quads, Real(2.0), Real(0.9), gsm);
		for (int k = 1; k < s.layers; k++)
			s.cloth.Append(LevelCloth(quads, Real(2.0), Real(0.9) + Real(0.06) * Real(k), gsm, kPi / 12 * Real(k)));
		s.sphere = true;
		s.centre = Vec3(0, Real(0.35), 0);
		s.radius = Real(0.35);
		s.friction = Real(0.8);
		s.spin = Real(3.0);
		s.spin_from = Real(1.5);
		s.duration = 8;
		s.look_at = Vec3(0, Real(0.3), 0);
		s.view_distance = Real(4.5);
		s.view_pitch = 40;
		break;
	case ContactSceneKind::Funnel: {
		s.cloth = LevelCloth(quads, Real(1.0), Real(2.0), gsm);
		s.neck = Real(0.7);
		s.funnel = FunnelMesh(Real(0.8), Real(1.6), Real(0.25), s.neck);
		s.funnel_collider.Build(s.funnel);
		s.friction = Real(0.1);
		s.duration = 7;
		// the middle particle (the nearest one for an odd number of quads),
		// pulled down at 0.3 m/s from 2 m to 0.35 m (5.5 s)
		const std::uint32_t k = GridIndex(quads, quads / 2, quads / 2);
		s.cloth.Pin(k);
		s.held.push_back(k);
		const ParticleData& p = s.cloth.particles;
		s.held_start.push_back(Vec3(p.x[k], p.y[k], p.z[k]));
		s.pull = Vec3(0, -Real(0.3), 0);
		s.pull_distance = Real(1.65);
		s.look_at = Vec3(0, Real(1.0), 0);
		s.view_distance = Real(3.6);
		s.view_pitch = 40;
		break;
	}
	}
	s.ground = Ground(0, s.friction);
	return s;
}

Real ContactScene::SphereSpin(Real time) const {
	const Real t = time - spin_from;
	return t <= 0 ? Real(0.0) : spin * std::min(t, Real(1.0));		// up to speed over a second
}

Real ContactScene::SphereAngle(Real time) const {
	const Real t = time - spin_from;
	if (t <= 0) return 0;
	return t < 1 ? spin * t * t / 2 : spin * (t - Real(0.5));
}

Vec3 ContactScene::SphereVelocity(const Vec3& x, Real time) const {
	const Real w = SphereSpin(time);
	const Vec3 r = x - centre;
	return Vec3(w * r.z, 0, -w * r.x);		// (0, w, 0) x r
}

// how far the pull has moved the held particles at 'time'
Real ContactScene::Pulled(Real time) const {
	return std::min(std::max(time, Real(0.0)) * Length(pull), pull_distance);
}

Vec3 ContactScene::HeldPosition(std::size_t k, Real time) const {
	const Vec3 r = held_start[k] - axis_point;
	const Real d = Dot(r, axis);
	const Real side = d < 0 ? -Real(1.0) : Real(1.0);
	return axis_point + (d - side * squeeze * time) * axis + Turn(r - d * axis, axis, side * twist * time) + Pulled(time) * Direction(pull);
}

void ContactScene::MoveHeld(Real time, ParticleData& p) const {
	for (std::size_t k = 0; k < held.size(); k++) {
		const Vec3 x = HeldPosition(k, time);
		const Vec3 r = held_start[k] - axis_point;
		const Real side = Dot(r, axis) < 0 ? -Real(1.0) : Real(1.0);
		const bool pulling = Pulled(time) < pull_distance;
		const Vec3 v = -side * squeeze * axis + side * twist * Cross(axis, x - axis_point) + (pulling ? pull : Vec3(0, 0, 0));
		p.set_position(held[k], x.x, x.y, x.z);
		p.set_velocity(held[k], v.x, v.y, v.z);
	}
}

void ContactScene::HoldAt(Real time, Real* x, Real* y, Real* z) const {
	for (std::size_t k = 0; k < held.size(); k++) {
		const Vec3 to = HeldPosition(k, time);
		x[held[k]] = to.x; y[held[k]] = to.y; z[held[k]] = to.z;
	}
}

void ContactScene::FindContacts(const Points& x, const Points* start, std::size_t n, Real time, std::vector<Contact>& out) const {
	Contact c;
	for (std::size_t i = 0; i < n; i++) {
		Vec3 at = x(int(i));
		if (GroundContact(ground, int(i), at, c)) {
			out.push_back(c);
			at = c.target;		// the sphere's contact from where the ground put it
		}
		if (!sphere)
			continue;
		const Vec3 r = at - centre;
		const Real len = Length(r), keep = radius + offset;
		if (!(len < keep))
			continue;
		c = Contact();
		c.count = 1;
		c.i[0] = int(i);
		c.w[0] = 1;
		c.n = len > 0 ? r / len : Vec3(0, 1, 0);
		c.target = centre + keep * c.n;
		c.distance = len - keep;
		c.friction = friction;
		c.velocity = SphereVelocity(c.target, time);
		out.push_back(c);
	}
	if (!funnel.triangles.empty())
		funnel_collider.FindContacts(start ? *start : x, x, n, offset, friction, out);
}

}	// namespace opencloth
