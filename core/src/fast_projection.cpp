// Last modified: 31 December 2026
// opencloth/fast_projection.cpp: see opencloth/fast_projection.h.
#include "opencloth/fast_projection.h"
#include "opencloth/profile.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>

namespace opencloth {

namespace {
inline Vec3 Get(const Vec3Array& a, std::size_t i) { return Vec3(a.x[i], a.y[i], a.z[i]); }
inline void Set(Vec3Array& a, std::size_t i, const Vec3& v) { a.x[i] = v.x; a.y[i] = v.y; a.z[i] = v.z; }
}	// namespace

void FastProjectionSolver::Clear() {
	constraints.clear();
	springs.clear();
	dirty_ = true;
}

void FastProjectionSolver::AddConstraint(int a, int b, Real rest) {
	constraints.push_back(FpConstraint{ a, b, rest });
	dirty_ = true;
}

void FastProjectionSolver::AddSprings(const std::vector<Spring>& s) {
	for (const Spring& sp : s)
		if (sp.ks != 0 || sp.kd != 0) springs.push_back(sp);
}

void FastProjectionSolver::AddCloth(const Cloth& cloth, const SpringStiffness& k) {
	std::vector<Spring> soft;
	const std::vector<Spring> all = MakeSprings(cloth, k);
	// MakeSprings: one spring per edge (in edge order), then the bending ones
	for (std::size_t s = 0; s < all.size(); s++) {
		if (s < cloth.num_edges() && cloth.edge_kind[s] == EdgeKind::Structural)
			AddConstraint(int(cloth.edges[2 * s]), int(cloth.edges[2 * s + 1]), cloth.edge_rest[s]);
		else
			soft.push_back(all[s]);
	}
	AddSprings(soft);
}

// the rows in the order of their lower particle, and the pairs of rows that
// share a particle: the matrix's off-diagonal entries
void FastProjectionSolver::Build(std::size_t num_particles) {
	const std::size_t m = constraints.size();
	row_.resize(m);
	for (std::size_t c = 0; c < m; c++) row_[c] = int(c);
	auto key = [&](int c) {
		const FpConstraint& k = constraints[std::size_t(c)];
		return std::make_pair(std::min(k.a, k.b), std::max(k.a, k.b));
	};
	std::stable_sort(row_.begin(), row_.end(), [&](int x, int y) { return key(x) < key(y); });
	std::vector<std::vector<std::pair<int, Real>>> at(num_particles);		// particle -> (row, sign)
	for (std::size_t r = 0; r < m; r++) {
		const FpConstraint& k = constraints[std::size_t(row_[r])];
		at[std::size_t(k.a)].push_back(std::make_pair(int(r), -Real(1.0)));
		at[std::size_t(k.b)].push_back(std::make_pair(int(r), Real(1.0)));
	}
	pairs_.clear();
	bandwidth_ = 0;
	for (std::size_t i = 0; i < num_particles; i++)
		for (std::size_t s = 0; s < at[i].size(); s++)
			for (std::size_t t = s + 1; t < at[i].size(); t++) {
				const int r0 = at[i][s].first, r1 = at[i][t].first;
				if (r0 == r1) continue;
				pairs_.push_back(Pair{ std::max(r0, r1), std::min(r0, r1), int(i), at[i][s].second * at[i][t].second });
				bandwidth_ = std::max(bandwidth_, std::size_t(std::abs(r0 - r1)));
			}
	c_.assign(m, 0);
	y_.assign(m, 0);
	lambda_.assign(m, 0);
	force_.assign(m, 0);
	grad_.assign(m, Vec3(0, 0, 0));
	num_particles_ = num_particles;
	dirty_ = false;
}

void FastProjectionSolver::Predict(const ParticleData& p, Real h, const Vec3Array* external, const MouseDrag& mouse) {
	OPENCLOTH_PROFILE("FastProjection::Predict");
	const std::size_t n = p.size();
	ForceParams params;
	params.gravity = gravity;
	params.damping = damping;
	params.external = external;
	f_.resize(n);
	ComputeForces(p, springs, params, mouse, f_);
	positions.resize(n);
	if (implicit) {
		// implicit Euler on a copy: it sets v~ and x + h v~ (pinned: x)
		scratch_ = p;
		implicit_.Step(scratch_, springs, f_, mouse, h);
		positions.x = scratch_.x; positions.y = scratch_.y; positions.z = scratch_.z;
		return;
	}
	for (std::size_t i = 0; i < n; i++) {
		Vec3 x(p.x[i], p.y[i], p.z[i]);
		if (p.inv_mass[i] > 0) {
			const Vec3 v = Vec3(p.vx[i], p.vy[i], p.vz[i]) + (h * p.inv_mass[i]) * Get(f_, i);
			x = x + h * v;
		}
		Set(positions, i, x);
	}
}

// C(x_j) = |d|^2 / L - L and dC/dx_b = 2 d / L for each row, at the
// positions (L = l (1 + strain_limit)); the largest |len - L| / l of the rows
// with a free end,
// and |C|^2 in merit_
Real FastProjectionSolver::Evaluate(const ParticleData& p) {
	Real most = 0;
	merit_ = 0;
	for (std::size_t r = 0; r < row_.size(); r++) {
		const FpConstraint& k = constraints[std::size_t(row_[r])];
		const std::size_t a = std::size_t(k.a), b = std::size_t(k.b);
		if (!(p.inv_mass[a] > 0) && !(p.inv_mass[b] > 0)) {
			c_[r] = 0;
			grad_[r] = Vec3(0, 0, 0);
			continue;
		}
		const Vec3 d = Get(positions, b) - Get(positions, a);
		const Real len2 = Dot(d, d), held = k.rest * (1 + strain_limit);		// L
		c_[r] = len2 / held - held;
		merit_ += c_[r] * c_[r];
		grad_[r] = (Real(2.0) / held) * d;
		most = std::max(most, std::fabs(std::sqrt(len2) - held) / k.rest);
	}
	return most;
}

bool FastProjectionSolver::Project(const ParticleData& p, Real h) {
	OPENCLOTH_PROFILE("FastProjection::Project");
	if (dirty_ || num_particles_ != p.size()) Build(p.size());
	const std::size_t m = row_.size();
	std::fill(lambda_.begin(), lambda_.end(), Real(0.0));
	Real strain = Evaluate(p);
	const Real limit = strain_limit > 0 ? std::max(std::min(tolerance, strain_limit / 10), Real(1e-4)) : tolerance;
	int j = 0;
	while (strain > limit && j < max_iterations) {
		// (dC W dC^T) y = C (eq. 7 with y = h^2 dlambda): a row's diagonal is
		// (w_a + w_b) |g|^2; two rows sharing particle k add w_k s_r s_s g_r.g_s
		matrix_.Init(m, bandwidth_);
		for (std::size_t r = 0; r < m; r++) {
			const FpConstraint& k = constraints[std::size_t(row_[r])];
			const Real w = p.inv_mass[std::size_t(k.a)] + p.inv_mass[std::size_t(k.b)];
			matrix_.Add(r, r, w > 0 ? w * Dot(grad_[r], grad_[r]) : Real(1.0));		// two pinned ends: y = 0
			y_[r] = c_[r];
		}
		for (const Pair& q : pairs_) {
			const Real w = p.inv_mass[std::size_t(q.particle)];
			if (w > 0) matrix_.Add(std::size_t(q.r), std::size_t(q.s), q.sign * w * Dot(grad_[std::size_t(q.r)], grad_[std::size_t(q.s)]));
		}
		if (!matrix_.Factor()) break;		// dependent directions: not converged
		matrix_.Solve(y_.data());
		// dx = -W dC^T y (eq. 5): dC/dx_a = -g, dC/dx_b = g
		dx_.resize(p.size());
		for (std::size_t r = 0; r < m; r++) {
			const FpConstraint& k = constraints[std::size_t(row_[r])];
			const std::size_t a = std::size_t(k.a), b = std::size_t(k.b);
			const Vec3 g = y_[r] * grad_[r];
			if (p.inv_mass[a] > 0) Set(dx_, a, Get(dx_, a) + p.inv_mass[a] * g);
			if (p.inv_mass[b] > 0) Set(dx_, b, Get(dx_, b) - p.inv_mass[b] * g);
		}
		// x_j+1 = x_j + alpha dx. The step solves the linearised constraints,
		// so |C|^2 falls along it at first; near dependent directions (a taut
		// row: case Q3) the full step can overshoot and the iterations bounce.
		// Halving alpha until |C|^2 falls keeps them going downhill.
		const Real before = merit_;
		Real alpha = 1;
		for (std::size_t i = 0; i < p.size(); i++) Set(positions, i, Get(positions, i) + Get(dx_, i));
		strain = Evaluate(p);
		for (int tries = 0; tries < 8 && !(merit_ < before); tries++) {
			alpha *= Real(0.5);
			for (std::size_t i = 0; i < p.size(); i++) Set(positions, i, Get(positions, i) - alpha * Get(dx_, i));
			strain = Evaluate(p);
		}
		for (std::size_t r = 0; r < m; r++) lambda_[r] += alpha * y_[r];
		j++;
		if (!std::isfinite(strain) || !(merit_ < before)) break;		// no progress: not converged
	}
	iterations_ = (in_step_ ? iterations_ : 0) + j;
	// the force at an end: |dC^T lambda| = |g| lambda, lambda = (sum y) / h^2
	for (std::size_t r = 0; r < m; r++)
		force_[std::size_t(row_[r])] = Length(grad_[r]) * lambda_[r] / (h * h);
	converged_ = strain <= limit;
	return converged_;
}

void FastProjectionSolver::Finish(ParticleData& p, Real h) {
	OPENCLOTH_PROFILE("FastProjection::Finish");
	const Real inv_h = Real(1.0) / h;
	for (std::size_t i = 0; i < p.size(); i++) {
		// a pinned particle keeps its velocity and goes where the caller put it
		if (p.inv_mass[i] > 0) {
			p.vx[i] = (positions.x[i] - p.x[i]) * inv_h;
			p.vy[i] = (positions.y[i] - p.y[i]) * inv_h;
			p.vz[i] = (positions.z[i] - p.z[i]) * inv_h;
		}
		p.x[i] = positions.x[i]; p.y[i] = positions.y[i]; p.z[i] = positions.z[i];
	}
}

int FastProjectionSolver::StepPart(ParticleData& p, Real h, const Vec3Array* external, const MouseDrag& mouse,
                                   const ContactFilter& contacts, int depth) {
	Predict(p, h, external, mouse);
	// Predict() and Project() leave p as it was, so a step that does not
	// converge is simply taken again as two halves (paper, appendix A, Q3)
	if (!Project(p, h) && depth < max_halvings) {
		halvings_++;
		const int first = StepPart(p, h / 2, external, mouse, contacts, depth + 1);
		return first + StepPart(p, h / 2, external, mouse, contacts, depth + 1);
	}
	if (contacts) contacts(p, positions, h);
	Finish(p, h);
	return 1;
}

int FastProjectionSolver::Step(ParticleData& p, Real h, const Vec3Array* external, const MouseDrag& mouse,
                               const ContactFilter& contacts) {
	iterations_ = 0;
	halvings_ = 0;
	in_step_ = true;
	const int steps = StepPart(p, h, external, mouse, contacts, 0);
	in_step_ = false;
	return steps;
}

Real FastProjectionSolver::MaxStrain(const Vec3Array& x) const {
	Real most = 0;
	for (const FpConstraint& k : constraints)
		most = std::max(most, std::fabs(Length(Get(x, std::size_t(k.b)) - Get(x, std::size_t(k.a))) - k.rest) / k.rest);
	return most;
}

Real FastProjectionSolver::MaxStrain(const ParticleData& p) const {
	Real most = 0;
	for (const FpConstraint& k : constraints) {
		const std::size_t a = std::size_t(k.a), b = std::size_t(k.b);
		if (!(p.inv_mass[a] > 0) && !(p.inv_mass[b] > 0)) continue;
		most = std::max(most, std::fabs(p.distance(a, b) - k.rest) / k.rest);
	}
	return most;
}

}	// namespace opencloth
