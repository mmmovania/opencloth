// Last modified: 24 December 2026
// src/grid_vbd.cpp: see opencloth/grid_vbd.h
#include "opencloth/grid_vbd.h"

#include "opencloth/grid_triangles.h"
#include "opencloth/jacobi_verlet.h"	// kGridNeighbours

#include <algorithm>
#include <cmath>

namespace opencloth {

namespace {
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
}	// namespace

GridVbd::GridVbd() {
	stiffness.kd_struct = stiffness.kd_shear = stiffness.kd_bend = -Real(0.25);		// VBD's (vbd_method.cpp)
}

Real GridVbd::SpringKs(int kind) const {
	const Real ks = kind == 0 ? stiffness.ks_struct : kind == 1 ? stiffness.ks_shear : stiffness.ks_bend;
	if (material == 1 && kind != 2) return 0;		// StVK: the bending springs alone
	return ks > 0 ? ks : Real(0);
}

Real GridVbd::SpringBeta(int kind) const {
	const Real ks = SpringKs(kind), kd = kind == 0 ? stiffness.kd_struct : kind == 1 ? stiffness.kd_shear : stiffness.kd_bend;
	if (!(ks > 0)) return 0;
	return material == 1 ? triangle_beta : -kd / ks;		// StVK's bending springs: the membrane's beta (vbd_method.cpp)
}

void GridVbd::Init(const ParticleData& p, int columns, int rows, int layers, Real spacing) {
	columns_ = columns;
	rows_ = rows;
	layers_ = layers;
	rest_[0] = spacing;
	rest_[1] = spacing * std::sqrt(Real(2));
	rest_[2] = 2 * spacing;
	if (!(lame.mu > 0)) lame = MembraneLameFromYoung(Real(1000), Real(0.3));		// VBD's cloth
	const std::size_t n = p.size();
	start_.resize(n);
	for (std::size_t i = 0; i < n; i++) start_[i] = Pos(p, i);		// at rest: x_prev = x
	y_ = x_ = start_;
	contacts_.assign(n, Contact());
	last_h_ = 0;
	GridTriangleRests(p, columns, rows, layers, tri_, area_);
}

void GridVbd::Update(const ParticleData& p, int ci, int cj, int layer, Real h, int drag, const Vec3& target) {
	const int C = columns_, R = rows_;
	const std::size_t i = std::size_t((layer * R + cj) * C + ci);
	const Vec3 x = x_[i], dx = x - start_[i];
	const Real inertia = p.mass[i] / (h * h);
	Vec3 f = -inertia * (x - y_[i]);
	Mat3 hess(inertia);
	// the springs (vbd/solve.frag's loop over kNeighbours)
	for (int k = 0; k < 12; k++) {
		const int ni = ci + kGridNeighbours[k][0], nj = cj + kGridNeighbours[k][1], kind = kGridNeighbours[k][2];
		const Real ks = SpringKs(kind);
		if (!(ks > 0) || ni < 0 || nj < 0 || ni >= C || nj >= R)
			continue;
		const std::size_t o = std::size_t((layer * R + nj) * C + ni);
		const Vec3 u = x - x_[o];
		const Real l = Length(u);
		if (!(l > Real(1e-12)))
			continue;
		const Vec3 n = u / l;
		f -= (ks * (l - rest_[kind])) * n;
		hess += DistanceHessian(u, rest_[kind], ks, true);
		const Real beta = SpringBeta(kind);
		if (beta > 0) {		// along the spring: beta ks n n^T on the ends' relative displacement
			const Mat3 damp = ks * OuterProduct(n, n);
			f -= (beta / h) * (damp * (dx - (x_[o] - start_[o])));
			hess += (beta / h) * damp;
		}
	}
	// the StVK triangles (one in each of the 8 groups that holds the particle)
	if (material == 1)
		for (int g = 0; g < 8; g++) {
			const int pi = (g / 2) % 2, pj = g / 4, t = g % 2;
			int c[3], first = 0;
			if (!GridGroupTriangle(C, R, ci, cj, layer, pi, pj, t, c, &first))
				continue;
			const std::size_t qk = std::size_t(first);
			TriangleRest rest;
			const Real* d = Triangle(qk, t);
			rest.dm_inv[0][0] = d[0]; rest.dm_inv[0][1] = d[1]; rest.dm_inv[1][0] = d[2]; rest.dm_inv[1][1] = d[3];
			rest.area = Area(qk, t);
			if (!(rest.area > 0))
				continue;
			Vec3 xs[3], ds[3], g3, damp_dx;
			Mat3 he, damp;
			for (int m = 0; m < 3; m++) {
				xs[m] = x_[std::size_t(c[m])];
				ds[m] = xs[m] - start_[std::size_t(c[m])];
			}
			const int o = std::size_t(c[0]) == i ? 0 : std::size_t(c[1]) == i ? 1 : 2;
			const bool damped = triangle_beta > 0;
			StvkVertex(rest, lame, xs, o, g3, he, damped ? ds : nullptr, &damp_dx, &damp);
			if (project_hessians) he = ProjectPositiveSemidefinite(he);
			f -= g3;
			hess += he;
			if (damped) {
				f -= (triangle_beta / h) * damp_dx;
				hess += (triangle_beta / h) * damp;
			}
		}
	// the mouse: a zero-length spring, its force at most max_force
	if (int(i) == drag) {
		const Vec3 d = x - target;
		const Real len = Length(d), ks = mouse.ks;
		if (ks * len <= mouse.max_force) {
			f -= ks * d;
			hess += Mat3(ks);
		} else {
			const Vec3 nrm = d / len;
			f -= mouse.max_force * nrm;
			hess += (mouse.max_force / len) * (Mat3(Real(1.0)) - OuterProduct(nrm, nrm));
		}
	}
	// its contact: a penalty energy with friction
	const Contact& ct = contacts_[i];
	if (ct.on) {
		const Real depth = Dot(ct.n, ct.target - x);
		if (depth > 0) {
			const Real lambda = contact_stiffness * depth;
			const Mat3 nn = OuterProduct(ct.n, ct.n), tangent = Mat3(Real(1.0)) - nn;
			f += lambda * ct.n;
			hess += contact_stiffness * nn;
			if (friction > 0) {
				const Vec3 u = tangent * dx;		// the surface still
				const Real ul = Length(u), eps = friction_epsilon * h;
				const Real f1_over = ul >= eps ? Real(1.0) / ul : Real(2.0) / eps - ul / (eps * eps);
				const Real k = friction * lambda * f1_over;
				f -= k * u;
				hess += k * tangent;
			}
		}
	}
	const Real det = Determinant(hess);
	if (!(std::fabs(det) > Real(1e-20) * inertia * inertia * inertia))
		return;
	x_[i] = x + Inverse(hess) * f;
}

void GridVbd::Step(ParticleData& p, Real h, int drag, const Vec3& target, const GridCollide& collide) {
	const std::size_t n = p.size();
	// 1. y (pbd/integrate.frag with damping h / h_last), the initial guess
	const Real ratio = last_h_ > 0 ? h / last_h_ : Real(1);
	for (std::size_t i = 0; i < n; i++) {
		const Vec3 x = Pos(p, i);
		Vec3 y = x;
		if (p.inv_mass[i] != 0)
			y = x + (ratio * (x - start_[i]) + (h * h) * gravity);
		else if ((int)i == drag)
			y = target;
		start_[i] = x;
		y_[i] = y;
	}
	last_h_ = h;
	x_ = y_;
	// 2. the contacts at y (vbd/contacts.frag): y pushed out
	{
		std::vector<Real> cx(n), cy(n), cz(n);
		for (std::size_t i = 0; i < n; i++) { cx[i] = y_[i].x; cy[i] = y_[i].y; cz[i] = y_[i].z; }
		collide(cx.data(), cy.data(), cz.data(), n);
		for (std::size_t i = 0; i < n; i++) {
			const Vec3 d = Vec3(cx[i], cy[i], cz[i]) - y_[i];
			const Real l = Length(d);
			contacts_[i].on = l > 0;
			contacts_[i].target = Vec3(cx[i], cy[i], cz[i]);
			contacts_[i].n = l > 0 ? d / l : Vec3(0, 1, 0);
		}
	}
	// 3. the iterations, a colour at a time (vbd/solve.frag)
	for (int it = 0; it < iterations; it++)
		for (int colour = 0; colour < kColours; colour++)
			for (int layer = 0; layer < layers_; layer++)
				for (int cj = 0; cj < rows_; cj++)
					for (int ci = 0; ci < columns_; ci++) {
						const std::size_t i = std::size_t((layer * rows_ + cj) * columns_ + ci);
						if (Colour(ci, cj) == colour && p.inv_mass[i] > 0)
							Update(p, ci, cj, layer, h, drag, target);
					}
	for (std::size_t i = 0; i < n; i++) { p.x[i] = x_[i].x; p.y[i] = x_[i].y; p.z[i] = x_[i].z; }
	// 4. the colliders (in the last pass on the GPU)
	collide(p.x.data(), p.y.data(), p.z.data(), n);
	for (std::size_t i = 0; i < n; i++) {
		p.vx[i] = (p.x[i] - start_[i].x) / h;
		p.vy[i] = (p.y[i] - start_[i].y) / h;
		p.vz[i] = (p.z[i] - start_[i].z) / h;
	}
}

}	// namespace opencloth
