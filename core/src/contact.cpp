// Last modified: 16 December 2026
// src/contact.cpp: see opencloth/contact.h
#include "opencloth/contact.h"

#include <cmath>

namespace opencloth {

bool GroundContact(const Ground& g, int i, const Vec3& x, Contact& c) {
	if (!(x.y < g.height))
		return false;
	c = Contact();
	c.count = 1;
	c.i[0] = i;
	c.w[0] = 1;
	c.n = Vec3(0, 1, 0);
	c.target = Vec3(x.x, g.height, x.z);
	c.distance = x.y - g.height;
	c.friction = g.friction;
	return true;
}

bool EllipsoidContact(const Ellipsoid& e, int i, const Vec3& x, Real friction, bool stop, Contact& c) {
	Vec3 p = x;
	if (!e.Collide(p))
		return false;
	c = Contact();
	c.count = 1;
	c.i[0] = i;
	c.w[0] = 1;
	c.target = p;
	c.n = e.Normal(p);
	c.distance = -Length(p - x);
	c.friction = friction;
	c.stop = stop;
	return true;
}

bool CapsuleContact(const Capsule& capsule, int i, const Vec3& x, Real friction, Contact& c) {
	const Vec3 ab = capsule.b - capsule.a;
	const Real length2 = Dot(ab, ab);
	Real t = length2 > 0 ? Dot(x - capsule.a, ab) / length2 : 0;
	t = t < 0 ? 0 : (t > 1 ? 1 : t);
	const Vec3 closest = capsule.a + t * ab;
	const Vec3 d = x - closest;
	const Real length = Length(d);
	if (!(length < capsule.radius))
		return false;
	Vec3 n;
	if (length > Real(1e-5) * capsule.radius) {
		n = (Real(1) / length) * d;
	} else {		// on the segment: any direction across it
		n = Cross(ab, std::fabs(ab.x) < std::fabs(ab.y) ? Vec3(1, 0, 0) : Vec3(0, 1, 0));
		const Real l = Length(n);
		n = l > 0 ? (Real(1) / l) * n : Vec3(0, 1, 0);
	}
	c = Contact();
	c.count = 1;
	c.i[0] = i;
	c.w[0] = 1;
	c.n = n;
	c.target = closest + capsule.radius * n;
	c.distance = length - capsule.radius;
	c.friction = friction;
	return true;
}

void FindObstacleContacts(const Ground& ground, const Ellipsoid* ellipsoid, Real friction, bool stop,
                          const Points& x, std::size_t n, std::vector<Contact>& out) {
	Contact c;
	for (std::size_t k = 0; k < n; k++) {
		const int i = int(k);
		Vec3 p = x(i);
		if (GroundContact(ground, i, p, c)) {
			out.push_back(c);
			p = c.target;
		}
		if (ellipsoid && EllipsoidContact(*ellipsoid, i, p, friction, stop, c))
			out.push_back(c);
	}
}

void ApplyContactPosition(const Contact& c, Real* x, Real* y, Real* z, const Real* inv_mass, Real thickness,
                          Real max_correction) {
	if (c.count == 1) {
		const int i = c.i[0];
		x[i] = c.target.x; y[i] = c.target.y; z[i] = c.target.z;
		return;
	}
	Real separation = 0, denom = 0;
	for (int k = 0; k < c.count; k++) {
		const int i = c.i[k];
		separation += c.w[k] * Dot(c.n, Vec3(x[i], y[i], z[i]));
		denom += c.w[k] * c.w[k] * inv_mass[i];
	}
	// aim a little beyond the thickness, so that rounding does not report it again
	const Real delta = Real(1.01) * thickness - separation;
	if (delta <= 0 || denom <= Real(1e-12))
		return;
	const Real s = delta / denom;
	for (int k = 0; k < c.count; k++) {
		const int i = c.i[k];
		Real f = s * c.w[k] * inv_mass[i];
		if (f > max_correction) f = max_correction;
		else if (f < -max_correction) f = -max_correction;
		x[i] += f * c.n.x; y[i] += f * c.n.y; z[i] += f * c.n.z;
	}
}

void ApplyContactPositionFriction(const Contact& c, const Points& start, Real h, Real* x, Real* y, Real* z) {
	if (c.count != 1 || c.friction <= 0)
		return;
	const int i = c.i[0];
	const Vec3 d = Vec3(x[i], y[i], z[i]) - start(i) - h * c.velocity;		// the motion relative to the surface
	const Vec3 slide = d - Dot(d, c.n) * c.n;
	const Real length = Length(slide), most = c.friction * (c.distance < 0 ? -c.distance : 0);
	const Real f = length <= most ? Real(1) : most / length;		// sticks, or slides on less far
	x[i] -= f * slide.x; y[i] -= f * slide.y; z[i] -= f * slide.z;
}

namespace {
// the velocity response on the contact's particles' velocities v[k]
void Respond(const Contact& c, Vec3 v[4], const Real* inv_mass) {
	if (c.count == 1) {
		v[0] = c.stop ? c.velocity : ContactVelocity(v[0] - c.velocity, c.n, c.friction) + c.velocity;
		return;
	}
	Vec3 rel(0, 0, 0);
	Real denom = 0;
	for (int k = 0; k < c.count; k++) {
		rel += c.w[k] * v[k];
		denom += c.w[k] * c.w[k] * inv_mass[c.i[k]];
	}
	const Real vn = Dot(c.n, rel);
	if (vn >= 0 || denom <= Real(1e-12))
		return;
	// the impulse that ends the approach, shared in proportion to w[k] / m
	Vec3 change = -vn * c.n;
	// Coulomb friction: the sliding shrinks by at most friction times that
	const Vec3 slide = rel - vn * c.n;
	const Real len = Length(slide);
	if (len > 0)
		change -= (c.friction * -vn >= len ? Real(1) : c.friction * -vn / len) * slide;
	for (int k = 0; k < c.count; k++)
		v[k] += (c.w[k] * inv_mass[c.i[k]] / denom) * change;
}
}	// namespace

void ApplyContactVelocity(const Contact& c, Real* vx, Real* vy, Real* vz, const Real* inv_mass) {
	Vec3 v[4];
	for (int k = 0; k < c.count; k++)
		v[k] = Vec3(vx[c.i[k]], vy[c.i[k]], vz[c.i[k]]);
	Respond(c, v, inv_mass);
	for (int k = 0; k < c.count; k++) {
		vx[c.i[k]] = v[k].x; vy[c.i[k]] = v[k].y; vz[c.i[k]] = v[k].z;
	}
}

void ApplyContactVerlet(const Contact& c, const Points& x, Real* lx, Real* ly, Real* lz, const Real* inv_mass, Real h) {
	if (c.count == 1) {
		// in displacements per step, as the Verlet methods always had it
		const int i = c.i[0];
		const Vec3 p = x(i), u = h * c.velocity;
		const Vec3 d = c.stop ? u : ContactVelocity(p - Vec3(lx[i], ly[i], lz[i]) - u, c.n, c.friction) + u;
		lx[i] = p.x - d.x; ly[i] = p.y - d.y; lz[i] = p.z - d.z;
		return;
	}
	Vec3 v[4];
	for (int k = 0; k < c.count; k++) {
		const int i = c.i[k];
		v[k] = (x(i) - Vec3(lx[i], ly[i], lz[i])) / h;
	}
	Respond(c, v, inv_mass);
	for (int k = 0; k < c.count; k++) {
		const int i = c.i[k];
		const Vec3 last = x(i) - h * v[k];
		lx[i] = last.x; ly[i] = last.y; lz[i] = last.z;
	}
}

}	// namespace opencloth
