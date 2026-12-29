// Last modified: 29 December 2026
// src/grid_vbd.cpp: see opencloth/grid_vbd.h
#include "opencloth/grid_vbd.h"

#include "opencloth/grid_triangles.h"
#include "opencloth/jacobi_verlet.h"	// kGridNeighbours

#include <algorithm>
#include <cmath>

namespace opencloth {

namespace {
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
// AVBD: the slots' offsets and kinds (vbd/avbd.glsl's kSlots), and kGridNeighbours[k]'s slot
// and whether the particle owns it (else the neighbour does)
const int kSlotOffset[6][3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 1, 1, 1 }, { 1, -1, 1 }, { 2, 0, 2 }, { 0, 2, 2 } };
const int kSlotOf[12] = { 0, 1, 0, 1, 3, 2, 3, 2, 4, 5, 4, 5 };
const bool kOwnedBy[12] = { true, false, false, true, true, false, false, true, true, false, false, true };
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
	spring_k_.assign(kSlots * n, Real(0));
	spring_lambda_.assign(kSlots * n, Real(0));
	spring_c0_.assign(kSlots * n, Real(0));
	contact_state_.assign(n, ContactState());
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
		Real k_spring = ks;
		if (augmented) {		// AVBD: the spring's state, in its owner's slot
			const std::size_t slot = (kOwnedBy[k] ? i : o) * kSlots + std::size_t(kSlotOf[k]);
			if (hard && kind < 2) {		// C = l - rest - alpha C_start, pulling only, no damping
				if (!(l > Real(1e-9)))
					continue;
				const Real kh = spring_k_[slot], lam = kh * (l - rest_[kind] - avbd.alpha * spring_c0_[slot]) + spring_lambda_[slot];
				if (!(lam > 0))
					continue;
				f -= lam * n;
				hess += kh * OuterProduct(n, n);
				const Real geo = std::fabs(lam) / l;
				hess.c[0].x += geo * std::sqrt(std::fmax(Real(0), 1 - n.x * n.x));
				hess.c[1].y += geo * std::sqrt(std::fmax(Real(0), 1 - n.y * n.y));
				hess.c[2].z += geo * std::sqrt(std::fmax(Real(0), 1 - n.z * n.z));
				continue;
			}
			k_spring = spring_k_[slot];		// ramped up to ks
		}
		f -= (k_spring * (l - rest_[kind])) * n;
		hess += DistanceHessian(u, rest_[kind], k_spring, true);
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
	// its contacts with the cloth itself (OGC's energy, #96)
	if (self_contacts)
		self_contacts->Add(int(i), Points{ pass_x_.data(), pass_y_.data(), pass_z_.data() },
		                   Points{ start_x_.data(), start_y_.data(), start_z_.data() }, f, hess);
	// its contact: a penalty energy with friction
	const Contact& ct = contacts_[i];
	const ContactState& st = contact_state_[i];
	if (augmented && st.k_n > 0) {		// AVBD: a hard inequality C = n . (x - target) - alpha C_start >= 0
		const Real ln = st.k_n * (Dot(ct.n, x - ct.target) - avbd.alpha * st.c0) + st.lambda_n;
		if (ln < 0) {		// pushing
			const Mat3 nn = OuterProduct(ct.n, ct.n), tangent = Mat3(Real(1.0)) - nn;
			f -= ln * ct.n;
			hess += st.k_n * nn;
			if (friction > 0) {		// on the sliding, lambda_t in the cone
				const Vec3 u = tangent * dx;		// the surface still
				Vec3 lt = st.k_t * u + st.lambda_t;
				const Real bound = -friction * ln, l = Length(lt);
				Real kt = st.k_t;
				if (l > bound) {		// sliding: on the cone, the secant stiffness (eq. 14)
					lt = (bound / l) * lt;
					const Real ul = Length(u);
					kt = ul > Real(1e-12) ? std::fmin(st.k_t, bound / ul) : st.k_t;
				}
				f -= lt;
				hess += kt * tangent;
			}
		}
	} else if (!augmented && ct.on) {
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
	// AVBD: the warm start (vbd/avbd_springs.frag and avbd_contacts.frag)
	if (augmented) {
		SpringState(p, start_, h, true);
		ContactStates(p, h, true);
	}
	// 3. the iterations, a colour at a time (vbd/solve.frag), and AVBD's dual step after each
	if (self_contacts) {
		start_x_.resize(n); start_y_.resize(n); start_z_.resize(n);
		for (std::size_t i = 0; i < n; i++) { start_x_[i] = start_[i].x; start_y_[i] = start_[i].y; start_z_[i] = start_[i].z; }
	}
	for (int it = 0; it < iterations; it++) {
		for (int colour = 0; colour < kColours; colour++) {
			if (self_contacts) {		// the self-contacts at the pass's start
				pass_x_.resize(n); pass_y_.resize(n); pass_z_.resize(n);
				for (std::size_t i = 0; i < n; i++) { pass_x_[i] = x_[i].x; pass_y_[i] = x_[i].y; pass_z_[i] = x_[i].z; }
			}
			for (int layer = 0; layer < layers_; layer++)
				for (int cj = 0; cj < rows_; cj++)
					for (int ci = 0; ci < columns_; ci++) {
						const std::size_t i = std::size_t((layer * rows_ + cj) * columns_ + ci);
						if (Colour(ci, cj) == colour && p.inv_mass[i] > 0)
							Update(p, ci, cj, layer, h, drag, target);
					}
		}
		if (augmented) {
			SpringState(p, x_, h, false);
			ContactStates(p, h, false);
		}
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

void GridVbd::SpringState(const ParticleData& p, const std::vector<Vec3>& x, Real h, bool warm) {
	const int C = columns_, R = rows_;
	for (int layer = 0; layer < layers_; layer++)
		for (int cj = 0; cj < R; cj++)
			for (int ci = 0; ci < C; ci++) {
				const std::size_t i = std::size_t((layer * R + cj) * C + ci);
				for (int s = 0; s < kSlots; s++) {
					const std::size_t slot = i * kSlots + std::size_t(s);
					const int ni = ci + kSlotOffset[s][0], nj = cj + kSlotOffset[s][1], kind = kSlotOffset[s][2];
					const Real ks = SpringKs(kind);
					Real& k = spring_k_[slot];
					Real& lam = spring_lambda_[slot];
					if (warm) spring_c0_[slot] = 0;
					if (!(ks > 0) || ni < 0 || nj < 0 || ni >= C || nj >= R) {
						k = lam = 0;
						continue;
					}
					const std::size_t o = std::size_t((layer * R + nj) * C + ni);
					const Real l = Length(x[i] - x[o]);
					const bool is_hard = hard && kind < 2;
					Real lk = 0;
					if (warm) {
						const Real k0 = avbd.k_start * Real(0.5) * (p.mass[i] + p.mass[o]) / (h * h);
						if (is_hard) {
							lk = avbd.alpha * avbd.gamma * lam;
							k = std::fmin(avbd.k_max, std::fmax(avbd.gamma * k, k0));
							spring_c0_[slot] = l - rest_[kind];
						} else {
							k = std::fmin(ks, std::fmax(avbd.gamma * k, k0));
						}
					} else if (is_hard) {
						const Real c = l - rest_[kind] - avbd.alpha * spring_c0_[slot], lnew = k * c + lam;
						lk = std::fmax(Real(0), lnew);
						if (lnew > 0) k = std::fmin(avbd.k_max, k + avbd.beta * std::fabs(c));
					} else if (k < ks) {
						k = std::fmin(ks, k + avbd.beta * std::fabs(l - rest_[kind]));
					}
					lam = lk;
				}
			}
}

void GridVbd::ContactStates(const ParticleData& p, Real h, bool warm) {
	for (std::size_t i = 0; i < contacts_.size(); i++) {
		ContactState& st = contact_state_[i];
		const Contact& ct = contacts_[i];
		if (warm) {
			if (!ct.on) {
				st = ContactState();
				continue;
			}
			const Real k0 = avbd.k_start * p.mass[i] / (h * h);
			if (st.k_n > 0) {		// it had a contact: warm started (gamma alone, VbdSolver's)
				st.k_n = std::fmax(avbd.gamma * st.k_n, k0);
				st.lambda_n *= avbd.gamma;
				st.k_t = std::fmax(avbd.gamma * st.k_t, k0);
				st.lambda_t = avbd.gamma * st.lambda_t;
			} else {
				st.k_n = st.k_t = k0;
				st.lambda_n = 0;
				st.lambda_t = Vec3(0, 0, 0);
			}
			st.c0 = std::fmin(Real(0), Dot(ct.n, start_[i] - ct.target));
			continue;
		}
		if (!(st.k_n > 0))
			continue;
		const Vec3 x = x_[i];
		const Real cn = Dot(ct.n, x - ct.target) - avbd.alpha * st.c0, ln = st.k_n * cn + st.lambda_n;
		st.lambda_n = std::fmin(Real(0), ln);
		if (ln < 0) st.k_n = std::fmin(avbd.k_max, st.k_n + avbd.beta * std::fabs(cn));
		if (!(friction > 0))
			continue;
		const Vec3 u = (Mat3(Real(1.0)) - OuterProduct(ct.n, ct.n)) * (x - start_[i]);		// the surface still
		Vec3 lt = st.k_t * u + st.lambda_t;
		const Real bound = -friction * st.lambda_n, l = Length(lt);
		if (l > bound)
			lt = l > 0 ? (bound / l) * lt : Vec3(0, 0, 0);		// sliding: on the cone
		else
			st.k_t = std::fmin(avbd.k_max, st.k_t + avbd.beta * Length(u));		// sticking
		st.lambda_t = lt;
	}
}

}	// namespace opencloth
