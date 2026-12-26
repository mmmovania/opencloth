// Last modified: 26 December 2026
// opencloth/list_corotated_fem.cpp: see opencloth/list_corotated_fem.h.
#include "opencloth/list_corotated_fem.h"

#include "opencloth/energy.h"
#include "opencloth/grid_implicit_euler.h"		// GpuConjugateGradients, MouseBlockTimes

#include <stdexcept>

namespace opencloth {

namespace {
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
inline Vec3 Vel(const ParticleData& p, std::size_t i) { return Vec3(p.vx[i], p.vy[i], p.vz[i]); }
}	// namespace

void ListCorotatedFem::Init(const Cloth& body) {
	const ParticleData& p = body.particles;
	const std::size_t n = p.size(), nt = body.num_tets();
	corners_ = body.tets;
	dm_inv_.resize(nt);
	volume_.resize(nt);
	rot_.assign(nt, Mat3(Real(1.0)));
	lists_.assign(n, {});
	for (std::size_t t = 0; t < nt; t++) {
		const std::uint32_t* v = &corners_[4 * t];
		const Vec3 x0 = Pos(p, v[0]);
		const Mat3 dm(Pos(p, v[1]) - x0, Pos(p, v[2]) - x0, Pos(p, v[3]) - x0);
		const Real det = Determinant(dm);
		if (!(det > 0))
			throw std::invalid_argument("opencloth::ListCorotatedFem: a tetrahedron with no positive volume");
		dm_inv_[t] = Inverse(dm);
		volume_[t] = det / Real(6.0);
		for (int c = 0; c < 4; c++)
			lists_[v[c]].push_back(Item{ std::uint32_t(t), c });		// t increasing: the GPU's order
	}
	rest_.resize(n);
	for (std::size_t i = 0; i < n; i++) rest_[i] = Pos(p, i);
}

Vec3 ListCorotatedFem::Tetrahedra(const ParticleData& p, std::size_t o, const std::vector<Vec3>* w) const {
	const Lame lame = LameFromYoung(young, poisson);
	Vec3 sum(0, 0, 0);
	for (const Item& it : lists_[o]) {
		const std::uint32_t* v = &corners_[4 * it.tet];
		const Mat3& dm = dm_inv_[it.tet];
		const Mat3& r = rot_[it.tet];
		const Mat3 rt = Transpose(r);
		const Real vol = volume_[it.tet];
		const Mat3 rows = Transpose(dm);		// its columns: Dm^-1's rows
		Vec3 b[4];
		b[1] = rows.c[0]; b[2] = rows.c[1]; b[3] = rows.c[2];
		b[0] = -(b[1] + b[2] + b[3]);
		const Vec3 x0 = Pos(p, v[0]), r0 = rest_[v[0]], bo = b[it.corner];
		Vec3 s(0, 0, 0);
		for (int j = 0; j < 4; j++) {
			const Vec3 u = w ? rt * (*w)[v[j]] : rt * (Pos(p, v[j]) - x0) - (rest_[v[j]] - r0);
			s += vol * (lame.lambda * Dot(b[j], u) * bo + lame.mu * Dot(bo, u) * b[j] + lame.mu * Dot(bo, b[j]) * u);
		}
		sum += r * s;
	}
	return w ? sum : -sum;
}

void ListCorotatedFem::Step(ParticleData& p, const Vec3& gravity, Real h, int drag, const Vec3& target, const GridCollide& collide) {
	const std::size_t n = p.size(), nt = NumTets();
	b_.resize(n); x_.resize(n); r_.resize(n); p_.resize(n); u_.resize(n); vel_.resize(n); scratch_.resize(n);
	// the rotations (fem/tet_rotation.frag)
	for (std::size_t t = 0; t < nt; t++) {
		const std::uint32_t* v = &corners_[4 * t];
		const Vec3 x0 = Pos(p, v[0]);
		rot_[t] = PolarRotation(Mat3(Pos(p, v[1]) - x0, Pos(p, v[2]) - x0, Pos(p, v[3]) - x0) * dm_inv_[t]);
	}
	// b = M v + h f - h (df/dv) v (implicit_euler/b.frag with TETS)
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) { b_[i] = Vec3(0, 0, 0); continue; }
		const Vec3 xi = Pos(p, i), vi = Vel(p, i);
		Vec3 f = p.mass[i] * gravity + Tetrahedra(p, i, nullptr), dv(0, 0, 0);
		if (int(i) == drag) {
			f += mouse.Force(xi, vi, target);
			const Vec3 dm = xi - target;
			const Real len = Length(dm);
			if (len >= Real(1e-6))
				dv += (mouse.kd * Dot(dm / len, vi)) * (dm / len);
		}
		b_[i] = p.mass[i] * vi + h * f - h * dv;
	}
	// A w (implicit_euler/multiply.frag with TETS)
	const Real c = h * stiffness_damping + h * h;
	auto multiply = [&](const std::vector<Vec3>& w, std::vector<Vec3>& y) {
		for (std::size_t i = 0; i < n; i++) {
			if (p.inv_mass[i] == 0) { y[i] = Vec3(0, 0, 0); continue; }
			y[i] = p.mass[i] * (1 + h * mass_damping) * w[i] + c * Tetrahedra(p, i, &w);
			if (int(i) == drag)
				y[i] -= MouseBlockTimes(mouse, Pos(p, i), target, h, w[i]);
		}
	};
	for (std::size_t i = 0; i < n; i++)
		x_[i] = p.inv_mass[i] == 0 ? Vec3(0, 0, 0) : Vel(p, i);
	residual_ = GpuConjugateGradients(b_, x_, r_, p_, u_, iterations, tolerance, multiply);
	// x' = x + h v'; a pinned particle stays or follows the mouse (implicit_euler/integrate.frag)
	for (std::size_t i = 0; i < n; i++) {
		Vec3 x = Pos(p, i);
		if (p.inv_mass[i] != 0) {
			x += h * x_[i];
			vel_[i] = x_[i];
		} else {
			if (int(i) == drag) x = target;
			vel_[i] = Vec3(0, 0, 0);
		}
		p.x[i] = x.x; p.y[i] = x.y; p.z[i] = x.z;
	}
	const Real rest[3] = { 0, 0, 0 };
	GridEndStep(p, 0, rest, h, collide, friction, false, 1, 0, vel_, scratch_, b_);
	for (std::size_t i = 0; i < n; i++) { p.vx[i] = vel_[i].x; p.vy[i] = vel_[i].y; p.vz[i] = vel_[i].z; }
}

}	// namespace opencloth
