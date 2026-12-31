// Last modified: 31 December 2026
// opencloth/mass_spring.cpp: see opencloth/mass_spring.h. The expressions keep
// the operation order of the demos' GLM code (for example (d*m)*v, not d*(m*v)),
// so that the results are the same to the last bit.
#include "opencloth/mass_spring.h"
#include "opencloth/profile.h"

#include "opencloth/energy.h"
#include <algorithm>
#include <cmath>

namespace opencloth {

namespace {

inline Vec3 Get(const std::vector<Real>& x, const std::vector<Real>& y, const std::vector<Real>& z, std::size_t i) {
	return Vec3(x[i], y[i], z[i]);
}
inline void Put(std::vector<Real>& x, std::vector<Real>& y, std::vector<Real>& z, std::size_t i, const Vec3& v) {
	x[i] = v.x; y[i] = v.y; z[i] = v.z;
}
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Get(p.x, p.y, p.z, i); }
inline Vec3 Vel(const ParticleData& p, std::size_t i) { return Get(p.vx, p.vy, p.vz, i); }
inline Vec3 At(const Vec3Array& a, std::size_t i) { return Get(a.x, a.y, a.z, i); }
inline void SetPos(ParticleData& p, std::size_t i, const Vec3& v) { Put(p.x, p.y, p.z, i, v); }
inline void SetVel(ParticleData& p, std::size_t i, const Vec3& v) { Put(p.vx, p.vy, p.vz, i, v); }
inline void Set(Vec3Array& a, std::size_t i, const Vec3& v) { Put(a.x, a.y, a.z, i, v); }

// velocities (vx, vy, vz) from an array or from the particles. The arrays are
// read and written through raw pointers, so that the spring loop does not
// reload them after every store to f (the arithmetic is unchanged).
void ComputeForcesImpl(const ParticleData& p, const Real* vx, const Real* vy, const Real* vz,
                       const std::vector<Spring>& springs, const ForceParams& params, const MouseDrag& mouse,
                       Vec3Array& f) {
	OPENCLOTH_PROFILE("ComputeForces");
	const std::size_t n = p.size();
	if (f.size() != n)
		f.resize(n);
	const Real* x = p.x.data();
	const Real* y = p.y.data();
	const Real* z = p.z.data();
	const Real* mass = p.mass.data();
	const Real* inv_mass = p.inv_mass.data();
	Real* fx = f.x.data();
	Real* fy = f.y.data();
	Real* fz = f.z.data();
	for (std::size_t i = 0; i < n; i++) {
		Vec3 fi(0, 0, 0);
		if (inv_mass[i] > 0)
			fi += params.gravity * mass[i];
		if (params.damping != Real(0.0))
			fi += params.damping * mass[i] * Vec3(vx[i], vy[i], vz[i]);
		if (params.external && inv_mass[i] > 0)
			fi += At(*params.external, i);
		fx[i] = fi.x; fy[i] = fi.y; fz[i] = fi.z;
	}
	for (const Spring& s : springs) {
		const int a = s.a, b = s.b;
		const Vec3 delta_p(x[a] - x[b], y[a] - y[b], z[a] - z[b]);
		const Vec3 delta_v(vx[a] - vx[b], vy[a] - vy[b], vz[a] - vz[b]);
		const Real dist = Length(delta_p);
		const Real left = -s.ks * (dist - s.rest);
		const Real right = s.kd * (Dot(delta_v, delta_p) / dist);
		// Normalize(delta_p), with the length it would compute again
		const Vec3 force = (left + right) * (delta_p * (Real(1.0) / dist));
		if (inv_mass[a] > 0) {
			fx[a] += force.x; fy[a] += force.y; fz[a] += force.z;
		}
		if (inv_mass[b] > 0) {
			fx[b] -= force.x; fy[b] -= force.y; fz[b] -= force.z;
		}
	}
	if (mouse.index != -1) {
		const std::size_t m = (std::size_t)mouse.index;
		Set(f, m, At(f, m) + mouse.spring.Force(Pos(p, m), Vec3(vx[m], vy[m], vz[m]), mouse.target));
	}
}

}	// namespace

std::vector<Spring> MakeSprings(const Cloth& cloth, const SpringStiffness& k) {
	std::vector<Spring> springs;
	springs.reserve(cloth.num_edges() + cloth.num_bending());
	for (std::size_t e = 0; e < cloth.num_edges(); e++) {
		const bool shear = (cloth.edge_kind[e] == EdgeKind::Shear);
		Spring s;
		s.a = (int)cloth.edges[2 * e];
		s.b = (int)cloth.edges[2 * e + 1];
		s.rest = cloth.edge_rest[e];
		s.ks = shear ? k.ks_shear : k.ks_struct;
		s.kd = shear ? k.kd_shear : k.kd_struct;
		springs.push_back(s);
	}
	for (std::size_t b = 0; b < cloth.num_bending(); b++) {
		Spring s;
		s.a = (int)cloth.bending[3 * b];
		s.b = (int)cloth.bending[3 * b + 1];
		s.rest = cloth.bending_rest[b];
		s.ks = k.ks_bend;
		s.kd = k.kd_bend;
		springs.push_back(s);
	}
	return springs;
}

void ComputeForces(const ParticleData& p, const Vec3Array& v, const std::vector<Spring>& springs,
                   const ForceParams& params, const MouseDrag& mouse, Vec3Array& f) {
	ComputeForcesImpl(p, v.x.data(), v.y.data(), v.z.data(), springs, params, mouse, f);
}

void ComputeForces(const ParticleData& p, const std::vector<Spring>& springs,
                   const ForceParams& params, const MouseDrag& mouse, Vec3Array& f) {
	ComputeForcesImpl(p, p.vx.data(), p.vy.data(), p.vz.data(), springs, params, mouse, f);
}

// ---------------------------------------------------------------- explicit

void IntegrateExplicitEuler(ParticleData& p, const Vec3Array& f, Real dt) {
	OPENCLOTH_PROFILE("Integrate");
	for (std::size_t i = 0; i < p.size(); i++) {
		const Vec3 old_v = Vel(p, i);
		SetVel(p, i, Vel(p, i) + At(f, i) * (dt / p.mass[i]));
		SetPos(p, i, Pos(p, i) + dt * old_v);
	}
}

void IntegrateSemiImplicitEuler(ParticleData& p, const Vec3Array& f, Real dt) {
	OPENCLOTH_PROFILE("Integrate");
	for (std::size_t i = 0; i < p.size(); i++) {
		SetVel(p, i, Vel(p, i) + At(f, i) * (dt / p.mass[i]));
		SetPos(p, i, Pos(p, i) + dt * Vel(p, i));
	}
}

namespace {
struct State {
	Vec3Array x, v;
	explicit State(const ParticleData& p) {
		x.x = p.x; x.y = p.y; x.z = p.z;
		v.x = p.vx; v.y = p.vy; v.z = p.vz;
	}
};
}	// namespace

void IntegrateMidpoint(ParticleData& p, Vec3Array& f, Real dt, const std::function<void()>& compute_forces) {
	OPENCLOTH_PROFILE("IntegrateMidpoint");
	const Real half = dt / Real(2.0);
	const State s0(p);
	const std::size_t n = p.size();
	for (std::size_t i = 0; i < n; i++) {
		SetPos(p, i, At(s0.x, i) + half * At(s0.v, i));
		SetVel(p, i, At(s0.v, i) + At(f, i) * (half / p.mass[i]));
	}
	compute_forces();
	for (std::size_t i = 0; i < n; i++) {
		const Vec3 v_mid = Vel(p, i);
		SetVel(p, i, At(s0.v, i) + At(f, i) * (dt / p.mass[i]));
		SetPos(p, i, At(s0.x, i) + dt * v_mid);
	}
}

void IntegrateRK4(ParticleData& p, Vec3Array& f, Real dt, const std::function<void()>& compute_forces) {
	OPENCLOTH_PROFILE("IntegrateRK4");
	const State s0(p);
	const std::size_t n = p.size();
	std::vector<Vec3> kx[4], kv[4];
	const Real c[3] = { Real(0.5), Real(0.5), Real(1.0) };
	for (int s = 0; s < 4; s++) {
		if (s > 0) {
			for (std::size_t i = 0; i < n; i++) {
				SetPos(p, i, At(s0.x, i) + (c[s - 1] * dt) * kx[s - 1][i]);
				SetVel(p, i, At(s0.v, i) + (c[s - 1] * dt) * kv[s - 1][i]);
			}
			compute_forces();
		}
		kx[s].resize(n);
		kv[s].resize(n);
		for (std::size_t i = 0; i < n; i++) {
			kx[s][i] = Vel(p, i);
			kv[s][i] = At(f, i) / p.mass[i];
		}
	}
	for (std::size_t i = 0; i < n; i++) {
		SetPos(p, i, At(s0.x, i) + (dt / Real(6.0)) * (kx[0][i] + Real(2.0) * kx[1][i] + Real(2.0) * kx[2][i] + kx[3][i]));
		SetVel(p, i, At(s0.v, i) + (dt / Real(6.0)) * (kv[0][i] + Real(2.0) * kv[1][i] + Real(2.0) * kv[2][i] + kv[3][i]));
	}
}

// ---------------------------------------------------------------- Verlet

void IntegrateVerlet(ParticleData& p, Vec3Array& x_last, const Vec3Array& f, Real dt) {
	OPENCLOTH_PROFILE("Integrate");
	for (std::size_t i = 0; i < p.size(); i++) {
		const Vec3 x = Pos(p, i);
		SetPos(p, i, x + (x - At(x_last, i)) + (dt * dt / p.mass[i]) * At(f, i));
		Set(x_last, i, x);
	}
}

void VerletVelocities(const ParticleData& p, const Vec3Array& x_last, Real dt, Vec3Array& v) {
	const std::size_t n = p.size();
	if (v.size() != n)
		v.resize(n);
	for (std::size_t i = 0; i < n; i++)
		Set(v, i, (Pos(p, i) - At(x_last, i)) / dt);
}

// ---------------------------------------------------------------- implicit

namespace {
inline Real Sum(const std::vector<Vec3>& a, const std::vector<Vec3>& b) {
	Real sum = 0;
	for (std::size_t i = 0; i < a.size(); i++)
		sum += Dot(a[i], b[i]);
	return sum;
}
}	// namespace

void MouseJacobians(const MouseDrag& mouse, const Vec3& x, Mat3& kx, Mat3& kv) {
	const Vec3 d = x - mouse.target;
	const Real len = Length(d);
	const MouseSpring& s = mouse.spring;
	if (len < Real(1e-6)) {
		kx = Mat3(-s.ks);
		kv = Mat3(Real(0.0));
		return;
	}
	const Vec3 dir = d / len;
	const Mat3 nnt = OuterProduct(dir, dir);
	if (len * s.ks <= s.max_force)
		kx = Mat3(-s.ks);	// rest length 0: -ks times identity
	else					// limited force: constant size, only its direction changes
		kx = -(s.max_force / len) * (Mat3(Real(1.0)) - nnt);
	kv = s.kd * nnt;
}

void ImplicitEuler::MultiplyA(const ParticleData& p, const std::vector<Spring>& springs,
                              const std::vector<Vec3>& x, std::vector<Vec3>& y) const {
	const std::size_t n = p.size();
	for (std::size_t i = 0; i < n; i++)
		y[i] = diag_[i] * x[i];
	for (std::size_t s = 0; s < springs.size(); s++) {
		const int a = springs[s].a, b = springs[s].b;
		y[a] += off_[s] * x[b];		// block (a,b) = block (b,a)
		y[b] += off_[s] * x[a];
	}
	OgcAddProduct(terms_, h_ * h_, p.inv_mass.data(), x, y);		// the self-contacts' blocks (none without them)
	for (std::size_t i = 0; i < n; i++)
		if (p.inv_mass[i] == 0)
			y[i] = Vec3(0, 0, 0);
}

void ImplicitEuler::Step(ParticleData& p, const std::vector<Spring>& springs, const Vec3Array& f,
                         const MouseDrag& mouse, Real h) {
	OPENCLOTH_PROFILE("ImplicitEuler::Step");
	const std::size_t n = p.size();
	const std::size_t ns = springs.size();
	kx_.resize(ns); kv_.resize(ns); off_.resize(ns);
	diag_.resize(n);
	b_.resize(n); r_.resize(n); d_.resize(n); q_.resize(n); x_.resize(n);

	// per spring Jacobians: df/dx is minus the spring energy's Hessian
	// (opencloth/energy.h), clamped: no term under compression, so that A stays
	// positive definite
	for (std::size_t s = 0; s < ns; s++) {
		const Vec3 d = Pos(p, springs[s].a) - Pos(p, springs[s].b);
		const Real l = Length(d);
		if (l < Real(1e-6)) { kx_[s] = Mat3(Real(0.0)); kv_[s] = Mat3(Real(0.0)); continue; }
		const Vec3 nrm = d / l;
		kx_[s] = -DistanceHessian(d, springs[s].rest, springs[s].ks, true);
		kv_[s] = springs[s].kd * OuterProduct(nrm, nrm);
	}

	// diagonal of A and b = M v + h f - h D v
	for (std::size_t i = 0; i < n; i++) {
		diag_[i] = Mat3(Real(1.0)) * p.mass[i];
		b_[i] = p.mass[i] * Vel(p, i) + h * At(f, i);
	}
	for (std::size_t s = 0; s < ns; s++) {
		const int a = springs[s].a, b = springs[s].b;
		off_[s] = h * kv_[s] + h * h * kx_[s];		// for MultiplyA
		diag_[a] -= off_[s];
		diag_[b] -= off_[s];
		const Vec3 dv = kv_[s] * (Vel(p, a) - Vel(p, b));
		b_[a] -= h * dv;
		b_[b] += h * dv;
	}
	// the mouse spring, implicit like the others; its mouse end is not a
	// particle, so it only adds to its particle's diagonal block
	if (mouse.index != -1) {
		const std::size_t m = (std::size_t)mouse.index;
		Mat3 kx, kv;
		MouseJacobians(mouse, Pos(p, m), kx, kv);
		diag_[m] -= h * kv + h * h * kx;
		b_[m] -= h * (kv * Vel(p, m));
	}
	// the self-contacts (#96): their push in b, their blocks in A (MultiplyA)
	h_ = h;
	terms_.clear();
	if (self_contacts)
		self_contacts->ImplicitTerms(Points{ p.x.data(), p.y.data(), p.z.data() }, Points{ p.vx.data(), p.vy.data(), p.vz.data() }, h, terms_);
	OgcAddForces(terms_, h, p.inv_mass.data(), b_);
	for (std::size_t i = 0; i < n; i++)
		if (p.inv_mass[i] == 0)
			b_[i] = Vec3(0, 0, 0);

	// conjugate gradients from the current velocities
	for (std::size_t i = 0; i < n; i++)
		x_[i] = (p.inv_mass[i] == 0) ? Vec3(0, 0, 0) : Vel(p, i);
	MultiplyA(p, springs, x_, q_);
	for (std::size_t i = 0; i < n; i++) {
		r_[i] = b_[i] - q_[i];
		d_[i] = r_[i];
	}
	Real delta_new = Sum(r_, r_);
	const Real delta0 = Sum(b_, b_);
	const Real tol2 = tolerance * tolerance;
	for (int it = 0; it < max_iterations && delta_new > tol2 * delta0; it++) {
		MultiplyA(p, springs, d_, q_);
		const Real alpha = delta_new / Sum(d_, q_);
		for (std::size_t i = 0; i < n; i++) {
			x_[i] += alpha * d_[i];
			r_[i] -= alpha * q_[i];
		}
		const Real delta_old = delta_new;
		delta_new = Sum(r_, r_);
		const Real beta = delta_new / delta_old;
		for (std::size_t i = 0; i < n; i++)
			d_[i] = r_[i] + beta * d_[i];
	}

	for (std::size_t i = 0; i < n; i++) {
		SetVel(p, i, x_[i]);
		SetPos(p, i, Pos(p, i) + h * x_[i]);
	}
}

// ---------------------------------------------------------------- strain limit

namespace {
template <bool kVelocities>
void LimitStrainImpl(ParticleData& p, const std::vector<Spring>& springs, Real dt, Real max_stretch) {
	OPENCLOTH_PROFILE("LimitStrain");
	Real* x = p.x.data();
	Real* y = p.y.data();
	Real* z = p.z.data();
	Real* vx = p.vx.data();
	Real* vy = p.vy.data();
	Real* vz = p.vz.data();
	const Real* inv_mass = p.inv_mass.data();
	// moves particle i by d (and its velocity by d / dt)
	auto move = [&](int i, const Vec3& d) {
		x[i] += d.x; y[i] += d.y; z[i] += d.z;
		if (kVelocities) {
			const Vec3 dv = d / dt;
			vx[i] += dv.x; vy[i] += dv.y; vz[i] += dv.z;
		}
	};
	for (const Spring& s : springs) {
		const int a = s.a, b = s.b;
		Vec3 delta_p(x[a] - x[b], y[a] - y[b], z[a] - z[b]);
		const Real length = Length(delta_p);
		const Real max_length = s.rest * max_stretch;
		if (!(length > max_length))
			continue;
		Real dist = length - max_length;
		dist /= Real(2.0);
		delta_p = delta_p * (Real(1.0) / length);	// Normalize(delta_p), with the length it would compute again
		delta_p *= dist;
		if (inv_mass[a] == 0) {
			move(b, Real(2.0) * delta_p);
		} else if (inv_mass[b] == 0) {
			move(a, -(Real(2.0) * delta_p));
		} else {
			move(a, -delta_p);
			move(b, delta_p);
		}
	}
}
}	// namespace

void LimitStrain(ParticleData& p, const std::vector<Spring>& springs, Real dt, Real max_stretch) {
	LimitStrainImpl<true>(p, springs, dt, max_stretch);
}

void LimitStrainPositions(ParticleData& p, const std::vector<Spring>& springs, Real max_stretch) {
	LimitStrainImpl<false>(p, springs, Real(0.0), max_stretch);
}

// ---------------------------------------------------------------- stable explicit steps

namespace {
// MaxSpringRates' fixed start, not orthogonal to the top mode
Vec3 FixedStart(std::size_t i) {
	return Vec3(Real((i * 7919) % 101) / 101 - Real(0.5), Real((i * 104729) % 97) / 97 - Real(0.5),
	            Real((i * 1299709) % 89) / 89 - Real(0.5));
}
// 'iterations' power iterations on M^-1 D (which 0) or M^-1 K (which 1) from
// v, which ends as the last unit vector; the last norm (0 if none)
Real PowerIterate(const ParticleData& p, const std::vector<Spring>& springs, int which, std::vector<Vec3>& v, int iterations) {
	const std::size_t n = p.size();
	std::vector<Vec3> w(n);
	// the springs' unit directions (zero length: none), the same in every iteration
	std::vector<Vec3> dir(springs.size());
	std::vector<char> has_dir(springs.size());
	for (std::size_t k = 0; k < springs.size(); k++) {
		const Vec3 d = Pos(p, springs[k].a) - Pos(p, springs[k].b);
		const Real l = Length(d);
		has_dir[k] = l != 0;
		if (has_dir[k]) dir[k] = d / l;
	}
	Real lambda = 0;
	for (int it = 0; it < iterations; it++) {
		for (Vec3& x : w) x = Vec3();
		for (std::size_t k = 0; k < springs.size(); k++) {
			if (!has_dir[k]) continue;
			const Spring& s = springs[k];
			const Vec3& d = dir[k];
			const Real c = which == 0 ? std::fabs(s.kd) : s.ks;
			const Vec3 f = (c * Dot(d, v[s.a] - v[s.b])) * d;
			w[s.a] += f;
			w[s.b] -= f;
		}
		Real norm = 0;
		for (std::size_t i = 0; i < n; i++) {
			w[i] = p.inv_mass[i] * w[i];
			norm += Dot(w[i], w[i]);
		}
		norm = std::sqrt(norm);
		if (norm == 0) break;
		lambda = norm;
		for (std::size_t i = 0; i < n; i++) v[i] = w[i] / norm;
	}
	return lambda;
}
}	// namespace

SpringRates MaxSpringRates(const ParticleData& p, const std::vector<Spring>& springs, int iterations) {
	SpringRates rates;
	for (int which = 0; which < 2; which++) {		// 0 damping, 1 stiffness
		std::vector<Vec3> v(p.size());
		for (std::size_t i = 0; i < v.size(); i++) v[i] = FixedStart(i);
		(which == 0 ? rates.damping : rates.stiffness) = PowerIterate(p, springs, which, v, iterations);
	}
	return rates;
}

SpringRates SpringRateBound(const ParticleData& p, const std::vector<Spring>& springs) {
	std::vector<Real> d(p.size(), Real(0)), k(p.size(), Real(0));
	for (const Spring& s : springs) {
		const Real wa = p.inv_mass[s.a], wb = p.inv_mass[s.b], both = std::sqrt(wa * wb);
		d[s.a] += std::fabs(s.kd) * (wa + both);
		d[s.b] += std::fabs(s.kd) * (wb + both);
		k[s.a] += std::fabs(s.ks) * (wa + both);
		k[s.b] += std::fabs(s.ks) * (wb + both);
	}
	SpringRates r;
	for (std::size_t i = 0; i < p.size(); i++) {
		r.damping = std::max(r.damping, d[i]);
		r.stiffness = std::max(r.stiffness, k[i]);
	}
	return r;
}

const SpringRates& SpringRateFollower::Start(const ParticleData& p, const std::vector<Spring>& springs) {
	steps_ = 0;
	for (int which = 0; which < 2; which++) {
		std::vector<Vec3>& v = mode_[which];
		v.resize(p.size());
		for (std::size_t i = 0; i < v.size(); i++) v[i] = FixedStart(i);
		(which == 0 ? rates_.damping : rates_.stiffness) = PowerIterate(p, springs, which, v, 100);
	}
	return rates_;
}

const SpringRates& SpringRateFollower::Update(const ParticleData& p, const std::vector<Spring>& springs) {
	if (mode_[0].size() != p.size())
		return Start(p, springs);
	for (int which = 0; which < 2; which++) {
		// the last top mode (unit) and a tenth of the fixed start (scaled to unit)
		std::vector<Vec3>& v = mode_[which];
		Real fixed = 0;
		for (std::size_t i = 0; i < v.size(); i++) fixed += Dot(FixedStart(i), FixedStart(i));
		const Real scale = fixed > 0 ? Real(0.1) / std::sqrt(fixed) : 0;
		for (std::size_t i = 0; i < v.size(); i++) v[i] += scale * FixedStart(i);
		(which == 0 ? rates_.damping : rates_.stiffness) = PowerIterate(p, springs, which, v, iterations);
	}
	return rates_;
}

void StiffestMode(const SpringRates& r, Real& re0, Real& im0, Real& re1, Real& im1) {
	const Real half = r.damping / 2, disc = half * half - r.stiffness;
	if (disc >= 0) {		// overdamped: two real roots
		re0 = -half - std::sqrt(disc); re1 = -half + std::sqrt(disc);
		im0 = im1 = 0;
	} else {				// a complex pair
		re0 = re1 = -half;
		im0 = std::sqrt(-disc); im1 = -im0;
	}
}

Real ExplicitStableStep(const SpringRates& r) {
	Real re0, im0, re1, im1;
	StiffestMode(r, re0, im0, re1, im1);
	if (im0 == 0)
		return re0 < 0 ? 2 / -re0 : Real(1e30);
	return r.stiffness > 0 ? r.damping / r.stiffness : Real(1e30);
}

Real SemiImplicitStableStep(const SpringRates& r) {
	const Real d = r.damping, w2 = r.stiffness;
	if (w2 <= 0)
		return d > 0 ? 2 / d : Real(1e30);
	return (std::sqrt(d * d + 4 * w2) - d) / w2;
}

}	// namespace opencloth
