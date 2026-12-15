// Last modified: 15 December 2026
// opencloth/mass_spring.cpp: see opencloth/mass_spring.h. The expressions keep
// the operation order of the demos' GLM code (for example (d*m)*v, not d*(m*v)),
// so that the results are the same to the last bit.
#include "opencloth/mass_spring.h"

namespace opencloth {

namespace {

inline Vec3 Get(const std::vector<float>& x, const std::vector<float>& y, const std::vector<float>& z, std::size_t i) {
	return Vec3(x[i], y[i], z[i]);
}
inline void Put(std::vector<float>& x, std::vector<float>& y, std::vector<float>& z, std::size_t i, const Vec3& v) {
	x[i] = v.x; y[i] = v.y; z[i] = v.z;
}
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Get(p.x, p.y, p.z, i); }
inline Vec3 Vel(const ParticleData& p, std::size_t i) { return Get(p.vx, p.vy, p.vz, i); }
inline Vec3 At(const Vec3Array& a, std::size_t i) { return Get(a.x, a.y, a.z, i); }
inline void SetPos(ParticleData& p, std::size_t i, const Vec3& v) { Put(p.x, p.y, p.z, i, v); }
inline void SetVel(ParticleData& p, std::size_t i, const Vec3& v) { Put(p.vx, p.vy, p.vz, i, v); }
inline void Set(Vec3Array& a, std::size_t i, const Vec3& v) { Put(a.x, a.y, a.z, i, v); }

// velocities from an array or from the particles
template <class VelocityOf>
void ComputeForcesImpl(const ParticleData& p, VelocityOf vel, const std::vector<Spring>& springs,
                       const ForceParams& params, const MouseDrag& mouse, Vec3Array& f) {
	const std::size_t n = p.size();
	if (f.size() != n)
		f.resize(n);
	for (std::size_t i = 0; i < n; i++) {
		Vec3 fi(0, 0, 0);
		if (p.inv_mass[i] > 0)
			fi += params.gravity * p.mass[i];
		if (params.damping != 0.0f)
			fi += params.damping * p.mass[i] * vel(i);
		Set(f, i, fi);
	}
	for (std::size_t s = 0; s < springs.size(); s++) {
		const int a = springs[s].a, b = springs[s].b;
		const Vec3 delta_p = Pos(p, a) - Pos(p, b);
		const Vec3 delta_v = vel(a) - vel(b);
		const float dist = Length(delta_p);
		const float left = -springs[s].ks * (dist - springs[s].rest);
		const float right = springs[s].kd * (Dot(delta_v, delta_p) / dist);
		const Vec3 force = (left + right) * Normalize(delta_p);
		if (p.inv_mass[a] > 0)
			Set(f, a, At(f, a) + force);
		if (p.inv_mass[b] > 0)
			Set(f, b, At(f, b) - force);
	}
	if (mouse.index != -1) {
		const std::size_t m = (std::size_t)mouse.index;
		Set(f, m, At(f, m) + mouse.spring.Force(Pos(p, m), vel(m), mouse.target));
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
	ComputeForcesImpl(p, [&](std::size_t i) { return At(v, i); }, springs, params, mouse, f);
}

void ComputeForces(const ParticleData& p, const std::vector<Spring>& springs,
                   const ForceParams& params, const MouseDrag& mouse, Vec3Array& f) {
	ComputeForcesImpl(p, [&](std::size_t i) { return Vel(p, i); }, springs, params, mouse, f);
}

// ---------------------------------------------------------------- explicit

void IntegrateExplicitEuler(ParticleData& p, const Vec3Array& f, float dt) {
	for (std::size_t i = 0; i < p.size(); i++) {
		const Vec3 old_v = Vel(p, i);
		SetVel(p, i, Vel(p, i) + At(f, i) * (dt / p.mass[i]));
		SetPos(p, i, Pos(p, i) + dt * old_v);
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

void IntegrateMidpoint(ParticleData& p, Vec3Array& f, float dt, const std::function<void()>& compute_forces) {
	const float half = dt / 2.0f;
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

void IntegrateRK4(ParticleData& p, Vec3Array& f, float dt, const std::function<void()>& compute_forces) {
	const State s0(p);
	const std::size_t n = p.size();
	std::vector<Vec3> kx[4], kv[4];
	const float c[3] = { 0.5f, 0.5f, 1.0f };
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
		SetPos(p, i, At(s0.x, i) + (dt / 6.0f) * (kx[0][i] + 2.0f * kx[1][i] + 2.0f * kx[2][i] + kx[3][i]));
		SetVel(p, i, At(s0.v, i) + (dt / 6.0f) * (kv[0][i] + 2.0f * kv[1][i] + 2.0f * kv[2][i] + kv[3][i]));
	}
}

// ---------------------------------------------------------------- Verlet

void IntegrateVerlet(ParticleData& p, Vec3Array& x_last, const Vec3Array& f, float dt) {
	for (std::size_t i = 0; i < p.size(); i++) {
		const Vec3 x = Pos(p, i);
		SetPos(p, i, x + (x - At(x_last, i)) + (dt * dt / p.mass[i]) * At(f, i));
		Set(x_last, i, x);
	}
}

void VerletVelocities(const ParticleData& p, const Vec3Array& x_last, float dt, Vec3Array& v) {
	const std::size_t n = p.size();
	if (v.size() != n)
		v.resize(n);
	for (std::size_t i = 0; i < n; i++)
		Set(v, i, (Pos(p, i) - At(x_last, i)) / dt);
}

// ---------------------------------------------------------------- implicit

namespace {
inline float Sum(const std::vector<Vec3>& a, const std::vector<Vec3>& b) {
	float sum = 0;
	for (std::size_t i = 0; i < a.size(); i++)
		sum += Dot(a[i], b[i]);
	return sum;
}

// Jacobians of the mouse spring at x: kx = df/dx, kv = df/dv
void MouseJacobians(const MouseDrag& mouse, const Vec3& x, Mat3& kx, Mat3& kv) {
	const Vec3 d = x - mouse.target;
	const float len = Length(d);
	const MouseSpring& s = mouse.spring;
	if (len < 1e-6f) {
		kx = Mat3(-s.ks);
		kv = Mat3(0.0f);
		return;
	}
	const Vec3 dir = d / len;
	const Mat3 nnt = OuterProduct(dir, dir);
	if (len * s.ks <= s.max_force)
		kx = Mat3(-s.ks);	// rest length 0: -ks times identity
	else					// limited force: constant size, only its direction changes
		kx = -(s.max_force / len) * (Mat3(1.0f) - nnt);
	kv = s.kd * nnt;
}
}	// namespace

void ImplicitEuler::MultiplyA(const ParticleData& p, const std::vector<Spring>& springs, float h,
                              const std::vector<Vec3>& x, std::vector<Vec3>& y) const {
	const std::size_t n = p.size();
	for (std::size_t i = 0; i < n; i++)
		y[i] = diag_[i] * x[i];
	for (std::size_t s = 0; s < springs.size(); s++) {
		const int a = springs[s].a, b = springs[s].b;
		const Mat3 off = h * kv_[s] + h * h * kx_[s];	// block (a,b) = block (b,a)
		y[a] += off * x[b];
		y[b] += off * x[a];
	}
	for (std::size_t i = 0; i < n; i++)
		if (p.inv_mass[i] == 0)
			y[i] = Vec3(0, 0, 0);
}

void ImplicitEuler::Step(ParticleData& p, const std::vector<Spring>& springs, const Vec3Array& f,
                         const MouseDrag& mouse, float h) {
	const std::size_t n = p.size();
	const std::size_t ns = springs.size();
	kx_.resize(ns); kv_.resize(ns);
	diag_.resize(n);
	b_.resize(n); r_.resize(n); d_.resize(n); q_.resize(n); x_.resize(n);
	const Mat3 identity(1.0f);

	// per spring Jacobians
	for (std::size_t s = 0; s < ns; s++) {
		const Vec3 d = Pos(p, springs[s].a) - Pos(p, springs[s].b);
		const float l = Length(d);
		if (l < 1e-6f) { kx_[s] = Mat3(0.0f); kv_[s] = Mat3(0.0f); continue; }
		const Vec3 nrm = d / l;
		const Mat3 nnt = OuterProduct(nrm, nrm);
		float t = 1.0f - springs[s].rest / l;
		if (t < 0.0f)
			t = 0.0f;	// no term under compression, so that A stays positive definite
		kx_[s] = -springs[s].ks * (nnt + t * (identity - nnt));
		kv_[s] = springs[s].kd * nnt;
	}

	// diagonal of A and b = M v + h f - h D v
	for (std::size_t i = 0; i < n; i++) {
		diag_[i] = Mat3(1.0f) * p.mass[i];
		b_[i] = p.mass[i] * Vel(p, i) + h * At(f, i);
	}
	for (std::size_t s = 0; s < ns; s++) {
		const int a = springs[s].a, b = springs[s].b;
		const Mat3 blk = h * kv_[s] + h * h * kx_[s];
		diag_[a] -= blk;
		diag_[b] -= blk;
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
	for (std::size_t i = 0; i < n; i++)
		if (p.inv_mass[i] == 0)
			b_[i] = Vec3(0, 0, 0);

	// conjugate gradients from the current velocities
	for (std::size_t i = 0; i < n; i++)
		x_[i] = (p.inv_mass[i] == 0) ? Vec3(0, 0, 0) : Vel(p, i);
	MultiplyA(p, springs, h, x_, q_);
	for (std::size_t i = 0; i < n; i++) {
		r_[i] = b_[i] - q_[i];
		d_[i] = r_[i];
	}
	float delta_new = Sum(r_, r_);
	const float delta0 = Sum(b_, b_);
	const float tol2 = tolerance * tolerance;
	for (int it = 0; it < max_iterations && delta_new > tol2 * delta0; it++) {
		MultiplyA(p, springs, h, d_, q_);
		const float alpha = delta_new / Sum(d_, q_);
		for (std::size_t i = 0; i < n; i++) {
			x_[i] += alpha * d_[i];
			r_[i] -= alpha * q_[i];
		}
		const float delta_old = delta_new;
		delta_new = Sum(r_, r_);
		const float beta = delta_new / delta_old;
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
void LimitStrainImpl(ParticleData& p, const std::vector<Spring>& springs, float dt, float max_stretch) {
	for (std::size_t s = 0; s < springs.size(); s++) {
		const int a = springs[s].a, b = springs[s].b;
		Vec3 delta_p = Pos(p, a) - Pos(p, b);
		float dist = Length(delta_p);
		const float max_length = springs[s].rest * max_stretch;
		if (!(dist > max_length))
			continue;
		dist -= max_length;
		dist /= 2.0f;
		delta_p = Normalize(delta_p);
		delta_p *= dist;
		if (p.inv_mass[a] == 0) {
			SetPos(p, b, Pos(p, b) + 2.0f * delta_p);
			if (kVelocities) SetVel(p, b, Vel(p, b) + 2.0f * delta_p / dt);
		} else if (p.inv_mass[b] == 0) {
			SetPos(p, a, Pos(p, a) - 2.0f * delta_p);
			if (kVelocities) SetVel(p, a, Vel(p, a) - 2.0f * delta_p / dt);
		} else {
			SetPos(p, a, Pos(p, a) - delta_p);
			if (kVelocities) SetVel(p, a, Vel(p, a) - delta_p / dt);
			SetPos(p, b, Pos(p, b) + delta_p);
			if (kVelocities) SetVel(p, b, Vel(p, b) + delta_p / dt);
		}
	}
}
}	// namespace

void LimitStrain(ParticleData& p, const std::vector<Spring>& springs, float dt, float max_stretch) {
	LimitStrainImpl<true>(p, springs, dt, max_stretch);
}

void LimitStrainPositions(ParticleData& p, const std::vector<Spring>& springs, float max_stretch) {
	LimitStrainImpl<false>(p, springs, 0.0f, max_stretch);
}

}	// namespace opencloth
