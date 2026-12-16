// Last modified: 16 December 2026
// src/jacobi_verlet.cpp: see opencloth/jacobi_verlet.h
#include "opencloth/jacobi_verlet.h"

#include <cmath>

namespace opencloth {

const int kGridNeighbours[12][3] = {
	{ 1, 0, 0 }, { 0, -1, 0 }, { -1, 0, 0 }, { 0, 1, 0 },
	{ 1, -1, 1 }, { -1, -1, 1 }, { -1, 1, 1 }, { 1, 1, 1 },
	{ 2, 0, 2 }, { 0, -2, 2 }, { -2, 0, 2 }, { 0, 2, 2 },
};

void JacobiVerlet::Init(const ParticleData& p, int quads, Real spacing) {
	side_ = quads + 1;
	rest_[0] = spacing;
	rest_[1] = spacing * std::sqrt(Real(2));
	rest_[2] = 2 * spacing;
	px_ = p.x; py_ = p.y; pz_ = p.z;
	nx_.assign(p.size(), 0); ny_.assign(p.size(), 0); nz_.assign(p.size(), 0);
}

void JacobiVerlet::Step(ParticleData& p, Real h, int drag, const Vec3& target, const Collide& collide) {
	const std::size_t n = p.size();
	// 1. integrate
	for (std::size_t i = 0; i < n; i++) {
		Real x = p.x[i], y = p.y[i], z = p.z[i];
		if (p.inv_mass[i] != 0) {
			x += damping * (x - px_[i]) + gravity.x * h * h;
			y += damping * (y - py_[i]) + gravity.y * h * h;
			z += damping * (z - pz_[i]) + gravity.z * h * h;
		} else if ((int)i == drag) {
			x = target.x; y = target.y; z = target.z;		// a pinned particle follows the mouse
		}
		px_[i] = p.x[i]; py_[i] = p.y[i]; pz_[i] = p.z[i];
		p.x[i] = x; p.y[i] = y; p.z[i] = z;
	}
	// 2. constraints
	for (int it = 0; it < iterations; it++) {
		for (std::size_t i = 0; i < n; i++) {
			const Real xi = p.x[i], yi = p.y[i], zi = p.z[i];
			nx_[i] = xi; ny_[i] = yi; nz_[i] = zi;
			if (p.inv_mass[i] == 0)
				continue;
			const int ci = int(i) % side_, cj = int(i) / side_;
			Real sx = 0, sy = 0, sz = 0, count = 0;
			for (const auto& nb : kGridNeighbours) {
				const int ni = ci + nb[0], nj = cj + nb[1], kind = nb[2];
				if (!enabled[kind] || ni < 0 || nj < 0 || ni >= side_ || nj >= side_)
					continue;
				const std::size_t j = std::size_t(nj) * side_ + ni;
				const Real dx = p.x[j] - xi, dy = p.y[j] - yi, dz = p.z[j] - zi;
				const Real l = std::sqrt(dx * dx + dy * dy + dz * dz);
				count += 1;
				if (l == 0)
					continue;
				// half the error each, all of it if the neighbour is pinned
				const Real c = stiffness[kind] * (l - rest_[kind]) / l * (p.inv_mass[j] == 0 ? Real(1) : Real(0.5));
				sx += c * dx; sy += c * dy; sz += c * dz;
			}
			if ((int)i == drag) {
				sx += mouse_stiffness * (target.x - xi);
				sy += mouse_stiffness * (target.y - yi);
				sz += mouse_stiffness * (target.z - zi);
				count += 1;
			}
			if (count > 0) {
				const Real w = relaxation / count;
				nx_[i] = xi + w * sx; ny_[i] = yi + w * sy; nz_[i] = zi + w * sz;
			}
		}
		collide(nx_.data(), ny_.data(), nz_.data(), n);
		p.x = nx_; p.y = ny_; p.z = nz_;
	}
	for (std::size_t i = 0; i < n; i++) {
		p.vx[i] = (p.x[i] - px_[i]) / h;
		p.vy[i] = (p.y[i] - py_[i]) / h;
		p.vz[i] = (p.z[i] - pz_[i]) / h;
	}
}

}	// namespace opencloth
