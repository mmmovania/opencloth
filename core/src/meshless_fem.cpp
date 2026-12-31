// Last modified: 31 December 2026
// opencloth/meshless_fem.cpp: see opencloth/meshless_fem.h. The numbers in
// comments are the equations of Mueller et al. 2004.
#include "opencloth/meshless_fem.h"
#include "opencloth/profile.h"

#include "opencloth/energy.h"
#include "opencloth/interaction.h"

#include <algorithm>
#include <cmath>
#include <utility>

namespace opencloth {

namespace {
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
inline Vec3 Vel(const ParticleData& p, std::size_t i) { return Vec3(p.vx[i], p.vy[i], p.vz[i]); }
const Real kPi = Real(3.14159265358979323846);

}	// namespace

// sigma = C e for an isotropic material: d0 = (1 - nu) E / ((1 + nu)(1 - 2 nu)),
// d1 = nu E / ((1 + nu)(1 - 2 nu)), d2 = E / (2 (1 + nu)), as the demo's D
Mat3 IsotropicStress(const Mat3& e, Real young, Real poisson) {
	const Real d15 = young / (1 + poisson) / (1 - 2 * poisson);
	const Real d0 = (1 - poisson) * d15, d1 = poisson * d15, d2 = young / 2 / (1 + poisson);
	const Real exx = e.c[0].x, eyy = e.c[1].y, ezz = e.c[2].z;
	Mat3 s;
	s.c[0].x = d0 * exx + d1 * eyy + d1 * ezz;
	s.c[1].y = d1 * exx + d0 * eyy + d1 * ezz;
	s.c[2].z = d1 * exx + d1 * eyy + d0 * ezz;
	s.c[0].y = s.c[1].x = d2 * e.c[0].y;
	s.c[1].z = s.c[2].y = d2 * e.c[1].z;
	s.c[2].x = s.c[0].z = d2 * e.c[2].x;
	return s;
}

std::vector<std::vector<std::uint32_t>> NearestNeighbours(const ParticleData& p, int k) {
	const std::size_t n = p.size();
	std::vector<std::vector<std::uint32_t>> out(n);
	std::vector<std::pair<Real, std::uint32_t>> dist;
	for (std::size_t i = 0; i < n; i++) {
		dist.clear();
		const Vec3 xi = Pos(p, i);
		for (std::size_t j = 0; j < n; j++)
			if (j != i) dist.push_back(std::make_pair(Length(Pos(p, j) - xi), std::uint32_t(j)));
		const std::size_t kk = std::min(std::size_t(std::max(k, 0)), dist.size());
		std::partial_sort(dist.begin(), dist.begin() + std::ptrdiff_t(kk), dist.end());
		for (std::size_t m = 0; m < kk; m++) out[i].push_back(dist[m].second);
	}
	return out;
}

void MeshlessFem::Init(ParticleData& p, Real density, int k, Real total_mass) {
	Init(p, density, NearestNeighbours(p, k), total_mass);
}

void MeshlessFem::Init(ParticleData& p, Real density, const std::vector<std::vector<std::uint32_t>>& neighbours, Real total_mass) {
	const std::size_t n = p.size();
	rest_.resize(n);
	for (std::size_t i = 0; i < n; i++) rest_[i] = Pos(p, i);
	neighbours_ = neighbours;
	neighbours_.resize(n);
	weight_.assign(n, {});
	d_.assign(n, {});
	di_.assign(n, Vec3(0, 0, 0));
	volume_.assign(n, 0);
	// r: the mean distance to the neighbours, h = 3 r the support (section 3.2)
	std::vector<Real> r(n), h(n);
	for (std::size_t i = 0; i < n; i++) {
		Real sum = 0;
		for (std::uint32_t j : neighbours_[i]) sum += Length(rest_[j] - rest_[i]);
		r[i] = neighbours_[i].empty() ? Real(1.0) : sum / Real(neighbours_[i].size());
		h[i] = 3 * r[i];
	}
	spacing_ = 0;
	for (std::size_t i = 0; i < n; i++) spacing_ += r[i] / Real(n);
	if (!(spacing_ > 0)) spacing_ = 1;
	// the kernel weights (equation 9)
	for (std::size_t i = 0; i < n; i++) {
		const Real factor = Real(315.0) / (64 * kPi * std::pow(h[i], Real(9.0))), h2 = h[i] * h[i];
		for (std::uint32_t j : neighbours_[i]) {
			const Vec3 x = rest_[j] - rest_[i];
			weight_[i].push_back(factor * std::pow(h2 - Dot(x, x), Real(3.0)));
		}
	}
	// the masses, from the common scaling factor (last paragraph of section 3.2)
	Real scale = 0;
	std::size_t counted = 0;
	for (std::size_t i = 0; i < n; i++) {
		Real sum = 0;
		for (std::size_t m = 0; m < neighbours_[i].size(); m++)
			sum += std::pow(r[neighbours_[i][m]], Real(3.0)) * weight_[i][m];
		if (sum > 0) { scale += 1 / sum; counted++; }
	}
	scale = counted ? scale / Real(counted) : Real(1.0);
	std::vector<Real> mass(n);
	Real total = 0;
	for (std::size_t i = 0; i < n; i++) {
		mass[i] = scale * std::pow(r[i], Real(3.0)) * density;
		total += mass[i];
	}
	// densities and volumes (equation 10)
	for (std::size_t i = 0; i < n; i++) {
		Real rho = 0;
		for (std::size_t m = 0; m < neighbours_[i].size(); m++)
			rho += mass[neighbours_[i][m]] * weight_[i][m];
		volume_[i] = rho > 0 ? mass[i] / rho : Real(0.0);		// no neighbours: no force
	}
	const Real factor = total_mass > 0 ? total_mass / total : Real(1.0);
	for (std::size_t i = 0; i < n; i++) {
		volume_[i] *= factor;
		const bool fixed = p.inv_mass[i] == 0;
		p.set_mass(i, mass[i] * factor);
		if (fixed) p.inv_mass[i] = 0;
	}
	// the moment matrices and d_j (equations 14, 20, 21)
	for (std::size_t i = 0; i < n; i++) {
		Mat3 a;
		for (std::size_t m = 0; m < neighbours_[i].size(); m++) {
			const Vec3 x = rest_[neighbours_[i][m]] - rest_[i];
			a += OuterProduct(x, x * weight_[i][m]);
		}
		const Real tr = a.c[0].x + a.c[1].y + a.c[2].z;
		const Mat3 inv = std::fabs(Determinant(a)) > Real(1e-6) * tr * tr * tr
		                     ? Inverse(a)
		                     : Inverse(a + Mat3(Real(1e-3) * tr + Real(1e-12)));		// nearly singular (section 3.3): regularised
		for (std::size_t m = 0; m < neighbours_[i].size(); m++) {
			const Vec3 dj = inv * ((rest_[neighbours_[i][m]] - rest_[i]) * weight_[i][m]);
			d_[i].push_back(dj);
			di_[i] -= dj;
		}
	}
	force_.assign(n, Vec3(0, 0, 0));
	acc0_.assign(n, Vec3(0, 0, 0));
}

// J = I + sum_j (u_j - u_i) d_j^T (equations 1 and 15)
Mat3 MeshlessFem::Jacobian(const ParticleData& p, std::size_t i) const {
	Mat3 j(Real(1.0));
	const Vec3 ui = Pos(p, i) - rest_[i];
	for (std::size_t m = 0; m < neighbours_[i].size(); m++) {
		const std::uint32_t k = neighbours_[i][m];
		j += OuterProduct(Pos(p, k) - rest_[k] - ui, d_[i][m]);
	}
	return j;
}

void MeshlessFem::Forces(const ParticleData& p, const Vec3& gravity, const MouseDrag& mouse, const Vec3Array* external) {
	const std::size_t n = p.size();
	for (std::size_t i = 0; i < n; i++) {
		force_[i] = p.inv_mass[i] > 0 ? p.mass[i] * gravity : Vec3(0, 0, 0);
		if (external && p.inv_mass[i] > 0) force_[i] += Vec3(external->x[i], external->y[i], external->z[i]);
		force_[i] -= (damping + mass_damping * p.mass[i]) * Vel(p, i);
	}
	for (std::size_t i = 0; i < n; i++) {
		const Mat3 j = Jacobian(p, i);
		const Mat3 e = Transpose(j) * j - Mat3(Real(1.0));		// equation 3
		const Mat3 sigma = IsotropicStress(e, young, poisson);
		const Mat3 fe = (-2 * volume_[i]) * (j * sigma);		// equation 18
		// volume conservation (equation 22): F_v = -V k_v (det J - 1) cof J, the
		// gradient of V k_v (det J - 1)^2 / 2. cof J's columns are the cross
		// products of J's columns; the 0.1 demo took them as its rows (the
		// transpose, the same for a symmetric J but not for a turned one).
		const Vec3 ju = j.c[0], jv = j.c[1], jw = j.c[2];
		const Mat3 cof(Cross(jv, jw), Cross(jw, ju), Cross(ju, jv));
		const Mat3 fv = (-volume_[i] * volume_stiffness * (Determinant(j) - 1)) * cof;
		const Mat3 f = fe + fv;
		for (std::size_t m = 0; m < neighbours_[i].size(); m++)
			force_[neighbours_[i][m]] += f * d_[i][m];
		force_[i] += f * di_[i];
	}
	if (mouse.index != -1) {
		const std::size_t m = std::size_t(mouse.index);
		force_[m] += mouse.spring.Force(Pos(p, m), Vel(p, m), mouse.target);
	}
}

void MeshlessFem::Step(ParticleData& p, const Vec3& gravity, const MouseDrag& mouse, Real h, const Vec3Array* external) {
	OPENCLOTH_PROFILE("MeshlessFem::Step");
	const std::size_t n = p.size();
	// x += h v + h^2/2 a, with a from the forces now
	Forces(p, gravity, mouse, external);
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) continue;
		acc0_[i] = force_[i] / p.mass[i];
		const Vec3 x = Pos(p, i) + h * Vel(p, i) + acc0_[i] * (h * h * Real(0.5));
		p.x[i] = x.x; p.y[i] = x.y; p.z[i] = x.z;
	}
	// v += h/2 (a + a_new)
	Forces(p, gravity, mouse, external);
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) continue;
		const Vec3 v = Vel(p, i) + (force_[i] / p.mass[i] + acc0_[i]) * (h * Real(0.5));
		p.vx[i] = v.x; p.vy[i] = v.y; p.vz[i] = v.z;
	}
}

SpringRates MeshlessFem::Rates(const ParticleData& p, int iterations) {
	SpringRates r;
	const std::size_t n = p.size();
	if (n == 0 || rest_.size() != n) return r;
	for (std::size_t i = 0; i < n; i++)
		if (p.inv_mass[i] > 0) r.damping = std::fmax(r.damping, damping * p.inv_mass[i] + mass_damping);
	// the elastic and volume forces only: no velocities (no damping), no
	// gravity, mouse or external forces (they do not depend on x)
	ParticleData q = p;
	std::fill(q.vx.begin(), q.vx.end(), Real(0.0));
	std::fill(q.vy.begin(), q.vy.end(), Real(0.0));
	std::fill(q.vz.begin(), q.vz.end(), Real(0.0));
	Forces(q, Vec3(0, 0, 0), MouseDrag(), nullptr);
	const std::vector<Vec3> f0 = force_;
	// a fixed start, not orthogonal to the stiffest mode in practice
	std::vector<Vec3> v(n), w(n);
	Real norm = 0;
	for (std::size_t i = 0; i < n; i++) {
		const Real s = Real(i) + 1;
		v[i] = p.inv_mass[i] > 0 ? Vec3(std::sin(12.9898f * s), std::sin(78.233f * s), std::sin(37.719f * s)) : Vec3(0, 0, 0);
		norm += Dot(v[i], v[i]);
	}
	if (!(norm > 0)) return r;
	for (std::size_t i = 0; i < n; i++) v[i] = v[i] / std::sqrt(norm);
	// a small step for the difference: about the square root of the
	// precision, relative to the phyxel spacing
	const Real eps = spacing_ * (sizeof(Real) == sizeof(float) ? Real(1e-3) : Real(1e-6));
	Real lambda = 0;
	for (int it = 0; it < iterations; it++) {
		for (std::size_t i = 0; i < n; i++) {
			q.x[i] = p.x[i] + eps * v[i].x; q.y[i] = p.y[i] + eps * v[i].y; q.z[i] = p.z[i] + eps * v[i].z;
		}
		Forces(q, Vec3(0, 0, 0), MouseDrag(), nullptr);
		norm = 0;
		for (std::size_t i = 0; i < n; i++) {
			// M^-1 K v = -M^-1 (f(x + eps v) - f(x)) / eps
			w[i] = p.inv_mass[i] > 0 ? (f0[i] - force_[i]) * (p.inv_mass[i] / eps) : Vec3(0, 0, 0);
			norm += Dot(w[i], w[i]);
		}
		lambda = std::sqrt(norm);		// |A v| with |v| = 1
		if (!(lambda > 0)) break;
		for (std::size_t i = 0; i < n; i++) v[i] = w[i] / lambda;
	}
	r.stiffness = lambda;
	return r;
}

void MeshlessFem::PhyxelStates(const ParticleData& p, std::vector<PhyxelState>& out) const {
	out.resize(rest_.size());
	for (std::size_t i = 0; i < rest_.size(); i++) {
		PhyxelState& st = out[i];
		st.jacobian = Jacobian(p, i);
		st.rotation = PolarRotation(st.jacobian);
		const Mat3 e = Transpose(st.jacobian) * st.jacobian - Mat3(Real(1.0));
		Real norm = 0;
		for (int c = 0; c < 3; c++) norm += Dot(e.c[c], e.c[c]);
		st.strain = Real(0.5) * std::sqrt(norm);
		const Mat3 s = IsotropicStress(e, young, poisson);
		const Real vm2 = s.c[0].x * s.c[0].x + s.c[1].y * s.c[1].y + s.c[2].z * s.c[2].z - s.c[0].x * s.c[1].y - s.c[1].y * s.c[2].z -
		                 s.c[2].z * s.c[0].x + 3 * (s.c[1].x * s.c[1].x + s.c[2].y * s.c[2].y + s.c[0].z * s.c[0].z);
		st.stress = std::sqrt(std::fmax(vm2, Real(0.0)));
		st.volume_ratio = Determinant(st.jacobian);
		const Mat3& q = st.rotation;
		st.angle = std::acos(std::fmax(-Real(1.0), std::fmin(Real(1.0), (q.c[0].x + q.c[1].y + q.c[2].z - 1) / 2)));
	}
}

}	// namespace opencloth
