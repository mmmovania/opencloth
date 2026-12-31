// Last modified: 31 December 2026
// opencloth/pbd.cpp: see opencloth/pbd.h. The expressions keep the operation
// order of the PositionBasedDynamics demo's GLM code.
#include "opencloth/pbd.h"
#include "opencloth/profile.h"

#include "opencloth/energy.h"
#include "opencloth/interaction.h"

#include <cmath>

namespace opencloth {

namespace {
inline Vec3 At(const std::vector<Real>& x, const std::vector<Real>& y, const std::vector<Real>& z, std::size_t i) {
	return Vec3(x[i], y[i], z[i]);
}
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return At(p.x, p.y, p.z, i); }
inline Vec3 Vel(const ParticleData& p, std::size_t i) { return At(p.vx, p.vy, p.vz, i); }
inline Vec3 Get(const Vec3Array& a, std::size_t i) { return At(a.x, a.y, a.z, i); }
inline void Set(Vec3Array& a, std::size_t i, const Vec3& v) { a.x[i] = v.x; a.y[i] = v.y; a.z[i] = v.z; }
inline void SetVel(ParticleData& p, std::size_t i, const Vec3& v) { p.vx[i] = v.x; p.vy[i] = v.y; p.vz[i] = v.z; }

// The two projections on raw arrays (the predicted positions x, y, z and the
// inverse masses w), inlined into Project()'s loops: the call per constraint,
// which reloaded the vectors' pointers each time, was about a fifth of PBD's
// instructions.
// The arithmetic is ProjectDistance's and ProjectBending's, operation for
// operation.
inline Vec3 At(const Real* x, const Real* y, const Real* z, int i) { return Vec3(x[i], y[i], z[i]); }
inline void Put(Real* x, Real* y, Real* z, int i, const Vec3& v) { x[i] = v.x; y[i] = v.y; z[i] = v.z; }

inline void DistanceStep(Real* x, Real* y, Real* z, const Real* w, const DistanceConstraint& c, Real epsilon) {
	// C = |x_a - x_b| - rest, dC/dx_a = n, dC/dx_b = -n (opencloth/energy.h)
	const DistanceTerm t = EvalDistance(At(x, y, z, c.a) - At(x, y, z, c.b), c.rest);
	if (t.length <= epsilon)
		return;
	const Real w1 = w[c.a];
	const Real w2 = w[c.b];
	const Real inv_mass = w1 + w2;
	if (inv_mass <= epsilon)
		return;
	const Vec3 dp = (Real(1.0) / inv_mass) * t.c * t.n * c.k_prime;
	if (w1 > Real(0.0))
		Put(x, y, z, c.a, At(x, y, z, c.a) - dp * w1);
	if (w2 > Real(0.0))
		Put(x, y, z, c.b, At(x, y, z, c.b) + dp * w2);
}

inline void BendingStep(Real* x, Real* y, Real* z, const Real* w, const BendingConstraint& c, Real epsilon) {
	const Real global_k = 0;	// a fraction of the global damping, unused
	const Vec3 centre = (At(x, y, z, c.a) + At(x, y, z, c.b) + At(x, y, z, c.c)) / Real(3.0);
	const Vec3 dir_centre = At(x, y, z, c.c) - centre;
	const Real dist_centre = Length(dir_centre);
	if (dist_centre < epsilon)
		return;
	const Real diff = Real(1.0) - ((global_k + c.rest) / dist_centre);
	const Vec3 dir_force = dir_centre * diff;
	if (w[c.a] > Real(0.0))
		Put(x, y, z, c.a, At(x, y, z, c.a) + c.k_prime * ((Real(2.0) * w[c.a]) / c.w) * dir_force);
	if (w[c.b] > Real(0.0))
		Put(x, y, z, c.b, At(x, y, z, c.b) + c.k_prime * ((Real(2.0) * w[c.b]) / c.w) * dir_force);
	if (w[c.c] > Real(0.0))
		Put(x, y, z, c.c, At(x, y, z, c.c) + -c.k_prime * ((Real(4.0) * w[c.c]) / c.w) * dir_force);
}
}	// namespace

Real IterationStiffness(Real k, int iterations) {
	Real k_prime = Real(1.0) - std::pow(Real(1.0) - k, Real(1.0) / (Real)iterations);
	if (k_prime > Real(1.0))
		k_prime = Real(1.0);
	return k_prime;
}

void PbdSolver::Init(const Cloth& cloth, Real k_stretch, Real k_bend) {
	const ParticleData& p = cloth.particles;
	const std::size_t n = p.size();
	predicted.x = p.x; predicted.y = p.y; predicted.z = p.z;
	r_.resize(n);

	distance.clear();
	for (std::size_t e = 0; e < cloth.num_edges(); e++) {
		DistanceConstraint c;
		c.a = (int)cloth.edges[2 * e];
		c.b = (int)cloth.edges[2 * e + 1];
		c.rest = cloth.edge_rest[e];
		c.k_prime = IterationStiffness(k_stretch, iterations);
		distance.push_back(c);
	}
	bending.clear();
	for (std::size_t t = 0; t < cloth.num_bending(); t++) {
		BendingConstraint c;
		c.a = (int)cloth.bending[3 * t];
		c.b = (int)cloth.bending[3 * t + 1];
		c.c = (int)cloth.bending[3 * t + 2];
		c.w = p.inv_mass[c.a] + p.inv_mass[c.b] + 2 * p.inv_mass[c.c];
		const Vec3 centre = (Pos(p, c.a) + Pos(p, c.b) + Pos(p, c.c)) / Real(3.0);
		c.rest = Length(Pos(p, c.c) - centre);
		c.k_prime = IterationStiffness(k_bend, iterations);
		bending.push_back(c);
	}
}

void PbdSolver::InitSprings(const Cloth& cloth, const std::vector<Spring>& springs, Real h) {
	const ParticleData& p = cloth.particles;
	predicted.x = p.x; predicted.y = p.y; predicted.z = p.z;
	r_.resize(p.size());
	distance.clear();
	bending.clear();
	for (const Spring& s : springs) {
		DistanceConstraint c;
		c.a = s.a; c.b = s.b; c.rest = s.rest; c.ks = s.ks; c.k_prime = 0;
		distance.push_back(c);
	}
	SetSpringStiffness(p, h);
}

void PbdSolver::SetSpringStiffness(const ParticleData& p, Real h) {
	for (DistanceConstraint& c : distance) {
		if (c.ks <= 0) continue;
		const Real w = p.inv_mass[c.a] + p.inv_mass[c.b];
		const Real k = w > 0 ? w / (w + Real(1) / (c.ks * h * h)) : Real(0);
		c.k_prime = IterationStiffness(k, iterations);
	}
}

void PbdSolver::Predict(ParticleData& p, Real dt, const Vec3Array* external) {
	OPENCLOTH_PROFILE("PbdSolver::Predict");
	const std::size_t n = p.size();
	if (predicted.size() != n)
		predicted.resize(n);
	if (r_.size() != n)
		r_.resize(n);

	// velocity damping, gravity (on particles that can move), centre of mass;
	// the damping over dt as much as over damping_step, compounded (the
	// same numbers when dt is the step)
	const Real steps = dt / damping_step;
	const Real scale = steps == Real(1) ? velocity_damping : std::pow(velocity_damping, steps);
	const Real pull = steps == Real(1) ? k_damp : Real(1) - std::pow(Real(1) - k_damp, steps);
	Vec3 xcm(0, 0, 0), vcm(0, 0, 0);
	Real sum_m = 0;
	for (std::size_t i = 0; i < n; i++) {
		Vec3 v = Vel(p, i);
		v *= scale;
		const Vec3 f = (p.inv_mass[i] > 0) ? gravity : Vec3(0, 0, 0);
		v = v + f * dt;
		if (external && p.inv_mass[i] > 0)
			v += Vec3(external->x[i], external->y[i], external->z[i]) * (p.inv_mass[i] * dt);
		SetVel(p, i, v);
		xcm += (Pos(p, i) * p.mass[i]);
		vcm += (v * p.mass[i]);
		sum_m += p.mass[i];
	}
	xcm = xcm / sum_m;
	vcm = vcm / sum_m;

	// angular momentum and inertia about the centre of mass
	Mat3 inertia(Real(0.0));
	Vec3 l(0, 0, 0);
	for (std::size_t i = 0; i < n; i++) {
		const Vec3 r = Pos(p, i) - xcm;
		Set(r_, i, r);
		l += Cross(r, p.mass[i] * Vel(p, i));
		const Mat3 t(0, -r.z, r.y,
		             r.z, 0, -r.x,
		             -r.y, r.x, 0);
		inertia += (t * Transpose(t)) * p.mass[i];
	}
	const Vec3 w = Inverse(inertia) * l;	// angular velocity

	// damping: pull every velocity towards the rigid motion of the cloth
	for (std::size_t i = 0; i < n; i++) {
		const Vec3 del_v = vcm + Cross(w, Get(r_, i)) - Vel(p, i);
		SetVel(p, i, Vel(p, i) + pull * del_v);
	}

	// predicted positions
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] <= Real(0.0))
			Set(predicted, i, Pos(p, i));
		else
			Set(predicted, i, Pos(p, i) + (Vel(p, i) * dt));
	}
}

void PbdSolver::ProjectDistance(const ParticleData& p, const DistanceConstraint& c) {
	DistanceStep(predicted.x.data(), predicted.y.data(), predicted.z.data(), p.inv_mass.data(), c, epsilon);
}

void PbdSolver::ProjectBending(const ParticleData& p, const BendingConstraint& c) {
	BendingStep(predicted.x.data(), predicted.y.data(), predicted.z.data(), p.inv_mass.data(), c, epsilon);
}

void PbdSolver::Project(const ParticleData& p, const PbdMouse& mouse, const Ground& ground) {
	OPENCLOTH_PROFILE("PbdSolver::Project");
	const Real* w = p.inv_mass.data();
	for (int it = 0; it < iterations; it++) {
		Real* x = predicted.x.data();
		Real* y = predicted.y.data();
		Real* z = predicted.z.data();
		for (const DistanceConstraint& c : distance)
			DistanceStep(x, y, z, w, c, epsilon);
		for (const BendingConstraint& c : bending)
			BendingStep(x, y, z, w, c, epsilon);
		if (mouse.index != -1 && p.inv_mass[mouse.index] > Real(0.0)) {
			const std::size_t m = (std::size_t)mouse.index;
			Vec3 x = Get(predicted, m);
			if (ProjectToTarget(x, mouse.target, Real(0.0), mouse.k_prime, epsilon))
				Set(predicted, m, x);
		}
		CollideGround(ground, predicted.x.data(), predicted.y.data(), predicted.z.data(),
		              nullptr, nullptr, nullptr, predicted.size(), [](std::size_t) {});
		if (after_iteration) after_iteration();
	}
}

void PbdSolver::Finish(ParticleData& p, Real dt) {
	OPENCLOTH_PROFILE("PbdSolver::Finish");
	const Real inv_dt = Real(1.0) / dt;
	for (std::size_t i = 0; i < p.size(); i++) {
		SetVel(p, i, (Get(predicted, i) - Pos(p, i)) * inv_dt);
		p.x[i] = predicted.x[i]; p.y[i] = predicted.y[i]; p.z[i] = predicted.z[i];
	}
}

}	// namespace opencloth
