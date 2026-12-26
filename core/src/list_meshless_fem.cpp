// Last modified: 26 December 2026
// opencloth/list_meshless_fem.cpp: see opencloth/list_meshless_fem.h.
#include "opencloth/list_meshless_fem.h"

#include "opencloth/colliders.h"
#include "opencloth/energy.h"

#include <cmath>

namespace opencloth {

namespace {
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
inline Vec3 Vel(const ParticleData& p, std::size_t i) { return Vec3(p.vx[i], p.vy[i], p.vz[i]); }
}	// namespace

void ListMeshlessFem::Init(const MeshlessFem& fem, const ParticleData& p) {
	const std::size_t n = p.size();
	young = fem.young;
	poisson = fem.poisson;
	volume_stiffness = fem.volume_stiffness;
	damping = fem.damping;
	mass_damping = fem.mass_damping;
	neighbours_.assign(n, {});
	holders_.assign(n, {});
	rest_.resize(n);
	di_.resize(n);
	volume_.resize(n);
	for (std::size_t k = 0; k < n; k++) {
		rest_[k] = fem.Rest(k);
		di_[k] = fem.Di(k);
		volume_[k] = fem.Volume(k);
		const std::vector<std::uint32_t>& nb = fem.Neighbours(k);
		for (std::size_t m = 0; m < nb.size(); m++) {
			neighbours_[k].push_back(Item{ nb[m], fem.D(k, m) });
			holders_[nb[m]].push_back(Item{ std::uint32_t(k), fem.D(k, m) });		// k increasing: the GPU's order
		}
	}
	stress_.assign(n, Mat3());
	a0_.assign(n, Vec3(0, 0, 0));
	a1_.assign(n, Vec3(0, 0, 0));
	x0_.assign(n, Vec3(0, 0, 0));
}

void ListMeshlessFem::Accelerations(const ParticleData& p, const Vec3& gravity, const MouseDrag& mouse, std::vector<Vec3>& a) {
	const std::size_t n = p.size();
	// 1. each phyxel's F_k (meshless/stress.frag)
	for (std::size_t k = 0; k < n; k++) {
		const Vec3 uk = Pos(p, k) - rest_[k];
		Mat3 j(Real(1.0));
		for (const Item& it : neighbours_[k])
			j += OuterProduct(Pos(p, it.index) - rest_[it.index] - uk, it.d);
		const Mat3 e = Transpose(j) * j - Mat3(Real(1.0));
		const Mat3 fe = (-2 * volume_[k]) * (j * IsotropicStress(e, young, poisson));
		const Vec3 ju = j.c[0], jv = j.c[1], jw = j.c[2];
		const Mat3 cof(Cross(jv, jw), Cross(jw, ju), Cross(ju, jv));
		stress_[k] = fe + (-volume_[k] * volume_stiffness * (Determinant(j) - 1)) * cof;
	}
	// 2. each particle's force, gathered (meshless/forces.frag)
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) {
			a[i] = Vec3(0, 0, 0);
			continue;
		}
		const Vec3 v = Vel(p, i);
		Vec3 f = p.mass[i] * gravity - (damping + mass_damping * p.mass[i]) * v + stress_[i] * di_[i];
		for (const Item& it : holders_[i])
			f += stress_[it.index] * it.d;
		if (int(i) == mouse.index)
			f += mouse.spring.Force(Pos(p, i), v, mouse.target);
		a[i] = f / p.mass[i];
	}
}

void ListMeshlessFem::Step(ParticleData& p, const Vec3& gravity, const MouseDrag& mouse, Real h, const GridCollide& collide) {
	const std::size_t n = p.size();
	Accelerations(p, gravity, mouse, a0_);
	for (std::size_t i = 0; i < n; i++) {		// meshless/move.frag
		if (p.inv_mass[i] == 0) continue;
		const Vec3 x = Pos(p, i) + h * Vel(p, i) + a0_[i] * (h * h * Real(0.5));
		p.x[i] = x.x; p.y[i] = x.y; p.z[i] = x.z;
	}
	Accelerations(p, gravity, mouse, a1_);
	for (std::size_t i = 0; i < n; i++) {		// meshless/velocity.frag
		if (p.inv_mass[i] == 0) continue;
		const Vec3 v = Vel(p, i) + (a0_[i] + a1_[i]) * (h * Real(0.5));
		p.vx[i] = v.x; p.vy[i] = v.y; p.vz[i] = v.z;
	}
	// the obstacles: pushed out, the velocity into the surface stops, along it kept at 1 - friction
	for (std::size_t i = 0; i < n; i++) x0_[i] = Pos(p, i);
	collide(p.x.data(), p.y.data(), p.z.data(), n);
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) {		// pinned particles stay (meshless/velocity.frag)
			p.x[i] = x0_[i].x; p.y[i] = x0_[i].y; p.z[i] = x0_[i].z;
			continue;
		}
		const Vec3 push = Pos(p, i) - x0_[i];
		const Real len = Length(push);
		if (len > 0) {
			const Vec3 v = ContactVelocity(Vel(p, i), push / len, friction);
			p.vx[i] = v.x; p.vy[i] = v.y; p.vz[i] = v.z;
		}
	}
}

}	// namespace opencloth
