// Last modified: 17 December 2026
// opencloth/corotated_fem.cpp: see opencloth/corotated_fem.h.
#include "opencloth/corotated_fem.h"

#include "opencloth/interaction.h"

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

namespace opencloth {

namespace {
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
inline Vec3 Vel(const ParticleData& p, std::size_t i) { return Vec3(p.vx[i], p.vy[i], p.vz[i]); }
inline Vec3 Row(const Mat3& m, int r) {
	return r == 0 ? Vec3(m.c[0].x, m.c[1].x, m.c[2].x) : r == 1 ? Vec3(m.c[0].y, m.c[1].y, m.c[2].y) : Vec3(m.c[0].z, m.c[1].z, m.c[2].z);
}
inline Real Sum(const std::vector<Vec3>& a, const std::vector<Vec3>& b) {
	Real s = 0;
	for (std::size_t i = 0; i < a.size(); i++)
		s += Dot(a[i], b[i]);
	return s;
}
}	// namespace

void CorotatedFem::AddElement(const std::uint32_t* v, int n, const ParticleData& p, Real young, Real poisson) {
	Element e;
	e.n = n;
	for (int i = 0; i < n; i++) e.v[i] = v[i];
	for (int i = 0; i < 6; i++) e.plastic[i] = 0;
	const Vec3 x0 = Pos(p, v[0]), x1 = Pos(p, v[1]), x2 = Pos(p, v[2]);
	int d;		// the element's dimension
	if (n == 4) {
		d = 3;
		const Vec3 x3 = Pos(p, v[3]);
		const Mat3 dm(x1 - x0, x2 - x0, x3 - x0);
		const Real det = Determinant(dm);
		if (!(det > 0))
			throw std::invalid_argument("opencloth::CorotatedFem: a tetrahedron with no positive volume");
		e.dm_inv = Inverse(dm);
		e.size = det / Real(6.0);
		e.rest[0] = x0; e.rest[1] = x1; e.rest[2] = x2; e.rest[3] = x3;
		e.r = e.frame = Mat3(Real(1.0));
	} else {
		d = 2;
		// the rest frame: t along x1 - x0, s at right angles to it in the plane
		const Vec3 e1 = x1 - x0, e2 = x2 - x0;
		const Real l1 = Length(e1);
		const Vec3 t = e1 / l1;
		const Real e2t = Dot(e2, t);
		const Vec3 side = e2 - e2t * t;
		const Real e2s = Length(side);
		if (!(l1 > 0 && e2s > Real(1e-9) * l1))
			throw std::invalid_argument("opencloth::CorotatedFem: a degenerate triangle");
		const Vec3 s = side / e2s;
		// Dm = [[l1, e2t], [0, e2s]] (columns: the rest edges in the frame)
		e.dm_inv = Mat3(Vec3(1 / l1, 0, 0), Vec3(-e2t / (l1 * e2s), 1 / e2s, 0), Vec3(0, 0, 0));
		e.size = Real(0.5) * l1 * e2s;
		e.rest[0] = Vec3(0, 0, 0); e.rest[1] = Vec3(l1, 0, 0); e.rest[2] = Vec3(e2t, e2s, 0);
		e.r = e.frame = Mat3(t, s, Vec3(0, 0, 0));		// the rest frame
	}
	// shape function gradients: b_(j+1) is row j of Dm^-1, b_0 minus their sum
	e.b[0] = Vec3(0, 0, 0);
	for (int j = 0; j < d; j++) {
		e.b[j + 1] = Row(e.dm_inv, j);
		e.b[0] -= e.b[j + 1];
	}
	const Lame m = d == 3 ? LameFromYoung(young, poisson) : MembraneLameFromYoung(young, poisson);
	const Mat3 id = d == 3 ? Mat3(Real(1.0)) : Mat3(Vec3(1, 0, 0), Vec3(0, 1, 0), Vec3(0, 0, 0));
	for (int i = 0; i < n; i++)
		for (int j = 0; j < n; j++)
			e.k[i][j] = e.size * (m.lambda * OuterProduct(e.b[i], e.b[j]) + m.mu * OuterProduct(e.b[j], e.b[i]) +
			                      (m.mu * Dot(e.b[i], e.b[j])) * id);
	lame_ = m;
	elements_.push_back(e);
}

void CorotatedFem::InitTets(const Cloth& body, Real young, Real poisson) {
	elements_.clear();
	bend_.clear();
	tets_ = true;
	for (std::size_t t = 0; t < body.num_tets(); t++)
		AddElement(&body.tets[4 * t], 4, body.particles, young, poisson);
	BuildPattern(body.particles.size());
}

void CorotatedFem::InitTriangles(const Cloth& cloth, Real young_thickness, Real poisson, Real ks_bend, Real kd_bend) {
	elements_.clear();
	bend_.clear();
	tets_ = false;
	for (std::size_t t = 0; t < cloth.num_triangles(); t++)
		AddElement(&cloth.triangles[3 * t], 3, cloth.particles, young_thickness, poisson);
	for (std::size_t b = 0; b < cloth.num_bending(); b++) {
		Spring s;
		s.a = int(cloth.bending[3 * b]);
		s.b = int(cloth.bending[3 * b + 1]);
		s.rest = cloth.bending_rest[b];
		s.ks = ks_bend;
		s.kd = kd_bend;
		bend_.push_back(s);
	}
	BuildPattern(cloth.particles.size());
}

void CorotatedFem::BuildPattern(std::size_t n) {
	std::vector<std::set<std::uint32_t>> cols(n);
	for (std::size_t i = 0; i < n; i++)
		cols[i].insert(std::uint32_t(i));
	for (const Element& e : elements_)
		for (int i = 0; i < e.n; i++)
			for (int j = 0; j < e.n; j++)
				cols[e.v[i]].insert(e.v[j]);
	for (const Spring& s : bend_) {
		cols[s.a].insert(std::uint32_t(s.b));
		cols[s.b].insert(std::uint32_t(s.a));
	}
	start_.assign(n + 1, 0);
	col_.clear();
	for (std::size_t i = 0; i < n; i++) {
		start_[i] = std::uint32_t(col_.size());
		col_.insert(col_.end(), cols[i].begin(), cols[i].end());
	}
	start_[n] = std::uint32_t(col_.size());
	auto slot = [&](std::uint32_t i, std::uint32_t j) {
		const auto first = col_.begin() + start_[i], last = col_.begin() + start_[i + 1];
		return std::uint32_t(std::lower_bound(first, last, j) - col_.begin());
	};
	diag_.resize(n);
	for (std::size_t i = 0; i < n; i++)
		diag_[i] = slot(std::uint32_t(i), std::uint32_t(i));
	for (Element& e : elements_)
		for (int i = 0; i < e.n; i++)
			for (int j = 0; j < e.n; j++)
				e.slot[i][j] = slot(e.v[i], e.v[j]);
	bend_slot_.clear();
	for (const Spring& s : bend_) {
		const std::uint32_t a = std::uint32_t(s.a), b = std::uint32_t(s.b);
		bend_slot_.insert(bend_slot_.end(), { slot(a, a), slot(a, b), slot(b, a), slot(b, b) });
	}
	kmat_.assign(col_.size(), Mat3());
	dmat_.assign(col_.size(), Mat3());
	f0_.assign(n, Vec3(0, 0, 0));
}

void CorotatedFem::UpdateRotations(const ParticleData& p) {
	for (Element& e : elements_) {
		if (!stiffness_warping) {		// no rotation: I (tetrahedra) or the rest frame (triangles)
			e.r = e.frame;
			continue;
		}
		const Vec3 x0 = Pos(p, e.v[0]);
		if (e.n == 4) {
			const Mat3 ds(Pos(p, e.v[1]) - x0, Pos(p, e.v[2]) - x0, Pos(p, e.v[3]) - x0);
			e.r = PolarRotation(ds * e.dm_inv);
		} else {
			const Vec3 d1 = Pos(p, e.v[1]) - x0, d2 = Pos(p, e.v[2]) - x0;
			Vec3 f[2], r[2];
			for (int j = 0; j < 2; j++)		// F = Ds Dm^-1: column j is d1 Dm^-1(0, j) + d2 Dm^-1(1, j)
				f[j] = d1 * e.dm_inv.c[j].x + d2 * e.dm_inv.c[j].y;
			PolarRotation(f, r);
			e.r = Mat3(r[0], r[1], Vec3(0, 0, 0));
		}
	}
}

// K' = R K R^T into the block matrix, f0 = -R K xr
void CorotatedFem::Assemble(const ParticleData& p) {
	std::fill(kmat_.begin(), kmat_.end(), Mat3());
	std::fill(f0_.begin(), f0_.end(), Vec3(0, 0, 0));
	(void)p;
	for (const Element& e : elements_) {
		const Mat3 rt = Transpose(e.r);
		for (int i = 0; i < e.n; i++) {
			Vec3 kx(0, 0, 0);
			for (int j = 0; j < e.n; j++) {
				kx += e.k[i][j] * e.rest[j];
				kmat_[e.slot[i][j]] += e.r * e.k[i][j] * rt;
			}
			f0_[e.v[i]] -= e.r * kx;
		}
	}
}

// the 0.1 demo's plasticity, per tetrahedron: the total strain of the
// unrotated displacement, its elastic part beyond 'yield' creeping into the
// plastic strain (at most 'max_plastic'), and the plastic strain's force
void CorotatedFem::AddPlasticity(const ParticleData& p, Real h, std::vector<Vec3>& f) {
	const Real d0 = lame_.lambda + 2 * lame_.mu, d1 = lame_.lambda, d2 = lame_.mu;
	for (Element& e : elements_) {
		if (e.n != 4) continue;
		Real total[6] = { 0, 0, 0, 0, 0, 0 };
		const Mat3 rt = Transpose(e.r);
		for (int j = 0; j < 4; j++) {
			const Vec3 u = rt * Pos(p, e.v[j]) - e.rest[j];
			const Real b = e.b[j].x, c = e.b[j].y, d = e.b[j].z;
			total[0] += b * u.x;
			total[1] += c * u.y;
			total[2] += d * u.z;
			total[3] += c * u.x + b * u.y;
			total[4] += d * u.x + b * u.z;
			total[5] += d * u.y + c * u.z;
		}
		Real elastic[6], norm = 0;
		for (int i = 0; i < 6; i++) {
			elastic[i] = total[i] - e.plastic[i];
			norm += elastic[i] * elastic[i];
		}
		if (std::sqrt(norm) > yield) {
			const Real amount = h * std::min(creep, Real(1.0) / h);
			for (int i = 0; i < 6; i++)
				e.plastic[i] += amount * elastic[i];
		}
		Real pnorm = 0;
		for (int i = 0; i < 6; i++) pnorm += e.plastic[i] * e.plastic[i];
		pnorm = std::sqrt(pnorm);
		if (pnorm > max_plastic)
			for (int i = 0; i < 6; i++) e.plastic[i] *= max_plastic / pnorm;
		const Real* ep = e.plastic;
		for (int n = 0; n < 4; n++) {
			const Real b = e.b[n].x, c = e.b[n].y, d = e.b[n].z;
			const Vec3 fp(b * d0 * ep[0] + b * d1 * ep[1] + b * d1 * ep[2] + c * d2 * ep[3] + d * d2 * ep[4],
			              c * d1 * ep[0] + c * d0 * ep[1] + c * d1 * ep[2] + b * d2 * ep[3] + d * d2 * ep[5],
			              d * d1 * ep[0] + d * d1 * ep[1] + d * d0 * ep[2] + b * d2 * ep[4] + c * d2 * ep[5]);
			f[e.v[n]] += e.r * (e.size * fp);
		}
	}
}

void CorotatedFem::MultiplyA(const ParticleData& p, const std::vector<Vec3>& x, std::vector<Vec3>& y) const {
	const std::size_t n = p.size();
	for (std::size_t i = 0; i < n; i++) {
		Vec3 s(0, 0, 0);
		if (p.inv_mass[i] > 0)
			for (std::uint32_t k = start_[i]; k < start_[i + 1]; k++)
				s += dmat_[k] * x[col_[k]];		// dmat_ holds all of A by now
		y[i] = s;
	}
}

void CorotatedFem::Step(ParticleData& p, const Vec3& gravity, const MouseDrag& mouse, Real h, const Vec3Array* external) {
	const std::size_t n = p.size();
	UpdateRotations(p);
	Assemble(p);

	// the forces: gravity, elastic -K'x - f0, plastic, bending springs, mouse
	std::vector<Vec3>& f = rhs_;
	f.assign(n, Vec3(0, 0, 0));
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] > 0)
			f[i] = p.mass[i] * gravity;
		if (external && p.inv_mass[i] > 0)
			f[i] += Vec3(external->x[i], external->y[i], external->z[i]);
		Vec3 kx(0, 0, 0);
		for (std::uint32_t k = start_[i]; k < start_[i + 1]; k++)
			kx += kmat_[k] * Pos(p, col_[k]);
		f[i] -= kx + f0_[i];
	}
	if (plasticity && tets_)
		AddPlasticity(p, h, f);

	// A = M (1 + h alpha) + (h beta + h^2) K', in dmat_
	const Real c = h * stiffness_damping + h * h;
	for (std::size_t k = 0; k < kmat_.size(); k++)
		dmat_[k] = c * kmat_[k];
	for (std::size_t i = 0; i < n; i++)
		dmat_[diag_[i]] += Mat3(p.mass[i] * (1 + h * mass_damping));
	// bending springs: force, A += -h D - h^2 J (J = -H, the clamped Hessian)
	std::vector<Vec3>& dv = z_;		// -h D v of the springs and the mouse, for b
	dv.assign(n, Vec3(0, 0, 0));
	for (std::size_t s = 0; s < bend_.size(); s++) {
		const Spring& sp = bend_[s];
		const Vec3 d = Pos(p, sp.a) - Pos(p, sp.b);
		const Real l = Length(d);
		if (l < Real(1e-6)) continue;
		const Vec3 nrm = d / l, dvel = Vel(p, sp.a) - Vel(p, sp.b);
		const Vec3 force = (-sp.ks * (l - sp.rest) + sp.kd * Dot(dvel, d) / l) * nrm;
		if (p.inv_mass[sp.a] > 0) f[sp.a] += force;
		if (p.inv_mass[sp.b] > 0) f[sp.b] -= force;
		const Mat3 blk = (h * h) * DistanceHessian(d, sp.rest, sp.ks, true) - (h * sp.kd) * OuterProduct(nrm, nrm);
		const std::uint32_t* sl = &bend_slot_[4 * s];
		dmat_[sl[0]] += blk; dmat_[sl[3]] += blk;
		dmat_[sl[1]] -= blk; dmat_[sl[2]] -= blk;
		// the damping force is in f at the old velocity: take h D v back out of b
		const Mat3 dd = sp.kd * OuterProduct(nrm, nrm);
		dv[sp.a] -= h * (dd * (Vel(p, sp.a) - Vel(p, sp.b)));
		dv[sp.b] -= h * (dd * (Vel(p, sp.b) - Vel(p, sp.a)));
	}
	if (mouse.index != -1) {
		const std::size_t m = std::size_t(mouse.index);
		f[m] += mouse.spring.Force(Pos(p, m), Vel(p, m), mouse.target);
		Mat3 kx, kv;
		MouseJacobians(mouse, Pos(p, m), kx, kv);
		dmat_[diag_[m]] -= h * kv + h * h * kx;
		dv[m] -= h * (kv * Vel(p, m));
	}
	// b = M v + h f - h D v, over the free particles
	std::vector<Vec3> b(n);
	for (std::size_t i = 0; i < n; i++)
		b[i] = p.inv_mass[i] > 0 ? p.mass[i] * Vel(p, i) + h * f[i] + dv[i] : Vec3(0, 0, 0);

	// preconditioned conjugate gradients for v, from the current velocities
	pre_.resize(n);
	for (std::size_t i = 0; i < n; i++)
		pre_[i] = p.inv_mass[i] > 0 ? Inverse(dmat_[diag_[i]]) : Mat3();
	v_.resize(n);
	for (std::size_t i = 0; i < n; i++)
		v_[i] = p.inv_mass[i] > 0 ? Vel(p, i) : Vec3(0, 0, 0);
	r_.resize(n); z_.resize(n); d_.resize(n); q_.resize(n);
	MultiplyA(p, v_, q_);
	for (std::size_t i = 0; i < n; i++) {
		r_[i] = b[i] - q_[i];
		z_[i] = pre_[i] * r_[i];
		d_[i] = z_[i];
	}
	const Real bb = Sum(b, b), limit = tolerance * tolerance * bb;
	Real rz = Sum(r_, z_);
	iterations_ = 0;
	while (iterations_ < max_iterations && Sum(r_, r_) > limit) {
		MultiplyA(p, d_, q_);
		const Real dq = Sum(d_, q_);
		if (!(std::fabs(dq) > 0)) break;
		const Real alpha = rz / dq;
		for (std::size_t i = 0; i < n; i++) {
			v_[i] += alpha * d_[i];
			r_[i] -= alpha * q_[i];
			z_[i] = pre_[i] * r_[i];
		}
		const Real rz_new = Sum(r_, z_);
		const Real beta = rz_new / rz;
		rz = rz_new;
		for (std::size_t i = 0; i < n; i++)
			d_[i] = z_[i] + beta * d_[i];
		iterations_++;
	}
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) continue;
		p.vx[i] = v_[i].x; p.vy[i] = v_[i].y; p.vz[i] = v_[i].z;
		p.x[i] += h * v_[i].x; p.y[i] += h * v_[i].y; p.z[i] += h * v_[i].z;
	}
}

void CorotatedFem::ElasticForces(const ParticleData& p, Vec3Array& f) {
	UpdateRotations(p);
	Assemble(p);
	const std::size_t n = p.size();
	f.resize(n);
	for (std::size_t i = 0; i < n; i++) {
		Vec3 kx(0, 0, 0);
		for (std::uint32_t k = start_[i]; k < start_[i + 1]; k++)
			kx += kmat_[k] * Pos(p, col_[k]);
		const Vec3 fi = -(kx + f0_[i]);
		f.x[i] = fi.x; f.y[i] = fi.y; f.z[i] = fi.z;
	}
}

Real CorotatedFem::ElasticEnergy(const ParticleData& p) {
	UpdateRotations(p);
	Real energy = 0;
	for (const Element& e : elements_) {
		const Mat3 rt = Transpose(e.r);
		Vec3 u[4];
		for (int i = 0; i < e.n; i++)
			u[i] = rt * Pos(p, e.v[i]) - e.rest[i];
		for (int i = 0; i < e.n; i++)
			for (int j = 0; j < e.n; j++)
				energy += Real(0.5) * Dot(u[i], e.k[i][j] * u[j]);
	}
	return energy;
}

void CorotatedFem::ElementStates(const ParticleData& p, std::vector<ElementState>& out) const {
	out.resize(elements_.size());
	for (std::size_t k = 0; k < elements_.size(); k++) {
		const Element& e = elements_[k];
		ElementState& st = out[k];
		st.corners = e.n;
		for (int i = 0; i < e.n; i++) st.v[i] = e.v[i];
		const Vec3 x0 = Pos(p, e.v[0]);
		Real s[3][3];		// R^T F, d x d
		int d;
		if (e.n == 4) {
			d = 3;
			const Mat3 f = Mat3(Pos(p, e.v[1]) - x0, Pos(p, e.v[2]) - x0, Pos(p, e.v[3]) - x0) * e.dm_inv;
			st.rotation = PolarRotation(f);
			st.volume_ratio = Determinant(f);
			const Mat3& q = st.rotation;
			st.angle = std::acos(std::fmax(-Real(1.0), std::fmin(Real(1.0), (q.c[0].x + q.c[1].y + q.c[2].z - 1) / 2)));
			const Mat3 rf = Transpose(st.rotation) * f;
			for (int i = 0; i < 3; i++)
				for (int j = 0; j < 3; j++)
					s[i][j] = Row(rf, i).x * (j == 0) + Row(rf, i).y * (j == 1) + Row(rf, i).z * (j == 2);
		} else {
			d = 2;
			const Vec3 d1 = Pos(p, e.v[1]) - x0, d2 = Pos(p, e.v[2]) - x0;
			Vec3 f[2], r[2];
			for (int j = 0; j < 2; j++)
				f[j] = d1 * e.dm_inv.c[j].x + d2 * e.dm_inv.c[j].y;
			PolarRotation(f, r);
			st.rotation = Mat3(r[0], r[1], Vec3(0, 0, 0));
			st.volume_ratio = Length(Cross(f[0], f[1]));
			// the turn from the rest frame (t, s, n) to the current one (r0, r1, r0 x r1):
			// the trace of R_current R_rest^T is the sum of the axes' dot products
			const Vec3 t = e.frame.c[0], sd = e.frame.c[1];
			const Real trace = Dot(r[0], t) + Dot(r[1], sd) + Dot(Cross(r[0], r[1]), Cross(t, sd));
			st.angle = std::acos(std::fmax(-Real(1.0), std::fmin(Real(1.0), (trace - 1) / 2)));
			for (int i = 0; i < 2; i++)
				for (int j = 0; j < 2; j++)
					s[i][j] = Dot(r[i], f[j]);
		}
		// the corotated strain and the linear stress
		Real eps[3][3] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } }, tr = 0, norm = 0;
		for (int i = 0; i < d; i++)
			for (int j = 0; j < d; j++) {
				eps[i][j] = Real(0.5) * (s[i][j] + s[j][i]) - (i == j ? Real(1.0) : Real(0.0));
				norm += eps[i][j] * eps[i][j];
			}
		for (int i = 0; i < d; i++) tr += eps[i][i];
		st.strain = std::sqrt(norm);
		Real sig[3][3];
		for (int i = 0; i < 3; i++)
			for (int j = 0; j < 3; j++)
				sig[i][j] = 2 * lame_.mu * eps[i][j] + (i == j && i < d ? lame_.lambda * tr : Real(0.0));
		const Real vm2 = sig[0][0] * sig[0][0] + sig[1][1] * sig[1][1] + sig[2][2] * sig[2][2] - sig[0][0] * sig[1][1] -
		                 sig[1][1] * sig[2][2] - sig[2][2] * sig[0][0] +
		                 3 * (sig[0][1] * sig[0][1] + sig[1][2] * sig[1][2] + sig[0][2] * sig[0][2]);
		st.stress = std::sqrt(std::fmax(vm2, Real(0.0)));
		Real pl = 0;
		for (int i = 0; i < 6; i++) pl += e.plastic[i] * e.plastic[i];
		st.plastic = std::sqrt(pl);
	}
}

}	// namespace opencloth
