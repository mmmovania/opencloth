// Last modified: 17 December 2026
// opencloth/cloth.cpp: see opencloth/cloth.h
#include "opencloth/cloth.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <unordered_set>

namespace opencloth {

// ---------------------------------------------------------------- particles
void ParticleData::resize(std::size_t n) {
	x.assign(n, Real(0.0)); y.assign(n, Real(0.0)); z.assign(n, Real(0.0));
	vx.assign(n, Real(0.0)); vy.assign(n, Real(0.0)); vz.assign(n, Real(0.0));
	mass.assign(n, Real(0.0));
	inv_mass.assign(n, Real(0.0));
}

void ParticleData::set_mass(std::size_t i, Real m) {
	mass[i] = m;
	inv_mass[i] = (m > Real(0.0)) ? Real(1.0) / m : Real(0.0);
}

Real ParticleData::distance(std::size_t a, std::size_t b) const {
	const Real dx = x[a] - x[b], dy = y[a] - y[b], dz = z[a] - z[b];
	return std::sqrt(dx*dx + dy*dy + dz*dz);
}

// ---------------------------------------------------------------- mesh
void Cloth::Pin(std::uint32_t i) {
	if (IsPinned(i))
		return;
	pinned.push_back(i);
	particles.inv_mass[i] = Real(0.0);
}

void Cloth::Unpin(std::uint32_t i) {
	auto it = std::find(pinned.begin(), pinned.end(), i);
	if (it == pinned.end())
		return;
	pinned.erase(it);
	const Real m = particles.mass[i];
	particles.inv_mass[i] = (m > Real(0.0)) ? Real(1.0) / m : Real(0.0);
}

bool Cloth::IsPinned(std::uint32_t i) const {
	return std::find(pinned.begin(), pinned.end(), i) != pinned.end();
}

void Cloth::ComputeRestLengths() {
	edge_rest.resize(edge_kind.size());
	for (std::size_t e = 0; e < edge_rest.size(); e++)
		edge_rest[e] = particles.distance(edges[2*e], edges[2*e + 1]);
	bending_rest.resize(bending.size() / 3);
	for (std::size_t b = 0; b < bending_rest.size(); b++)
		bending_rest[b] = particles.distance(bending[3*b], bending[3*b + 1]);
}

std::vector<std::uint32_t> UniqueTriangleEdges(const std::vector<std::uint32_t>& triangles) {
	std::vector<std::uint32_t> out;
	std::unordered_set<std::uint64_t> seen;
	for (std::size_t t = 0; t + 2 < triangles.size(); t += 3) {
		for (int k = 0; k < 3; k++) {
			std::uint32_t a = triangles[t + k], b = triangles[t + (k + 1) % 3];
			if (a > b) std::swap(a, b);
			if (seen.insert((std::uint64_t(a) << 32) | b).second) {
				out.push_back(a);
				out.push_back(b);
			}
		}
	}
	return out;
}

// ---------------------------------------------------------------- grid
void Cloth::Append(const Cloth& other) {
	const std::uint32_t offset = std::uint32_t(num_particles());
	const ParticleData& q = other.particles;
	ParticleData& p = particles;
	p.x.insert(p.x.end(), q.x.begin(), q.x.end());
	p.y.insert(p.y.end(), q.y.begin(), q.y.end());
	p.z.insert(p.z.end(), q.z.begin(), q.z.end());
	p.vx.insert(p.vx.end(), q.vx.begin(), q.vx.end());
	p.vy.insert(p.vy.end(), q.vy.begin(), q.vy.end());
	p.vz.insert(p.vz.end(), q.vz.begin(), q.vz.end());
	p.mass.insert(p.mass.end(), q.mass.begin(), q.mass.end());
	p.inv_mass.insert(p.inv_mass.end(), q.inv_mass.begin(), q.inv_mass.end());
	for (std::uint32_t i : other.edges) edges.push_back(i + offset);
	edge_rest.insert(edge_rest.end(), other.edge_rest.begin(), other.edge_rest.end());
	edge_kind.insert(edge_kind.end(), other.edge_kind.begin(), other.edge_kind.end());
	for (std::uint32_t i : other.triangles) triangles.push_back(i + offset);
	for (std::uint32_t i : other.bending) bending.push_back(i + offset);
	bending_rest.insert(bending_rest.end(), other.bending_rest.begin(), other.bending_rest.end());
	for (std::uint32_t i : other.tets) tets.push_back(i + offset);
	for (std::uint32_t i : other.pinned) pinned.push_back(i + offset);
}

Cloth MakeGrid(const GridDesc& d) {
	if (d.nx < 1 || d.ny < 1)
		throw std::invalid_argument("opencloth::MakeGrid: nx and ny must be at least 1");
	const int nx = d.nx, ny = d.ny;
	const int u = nx + 1, v = ny + 1;		// particles along u and v
	Cloth c;
	ParticleData& p = c.particles;
	p.resize(std::size_t(u) * v);

	// positions, row by row (j), particle i along each row
	for (int j = 0; j <= ny; j++) {
		const Real fv = Real(j) / ny * d.size_v;
		for (int i = 0; i <= nx; i++) {
			const Real fu = Real(i) / nx * d.size_u;
			p.set_position(GridIndex(nx, i, j),
				d.origin[0] + fu*d.axis_u[0] + fv*d.axis_v[0],
				d.origin[1] + fu*d.axis_u[1] + fv*d.axis_v[1],
				d.origin[2] + fu*d.axis_u[2] + fv*d.axis_v[2]);
		}
	}

	// lumped masses: a quarter of every quad's mass to each of its corners
	const Real density = d.gsm / Real(1000.0);		// kg/m^2
	const Real quad_mass = density * (d.size_u / nx) * (d.size_v / ny);
	for (int j = 0; j < ny; j++)
		for (int i = 0; i < nx; i++)
			for (std::uint32_t corner : { GridIndex(nx, i, j), GridIndex(nx, i + 1, j),
			                               GridIndex(nx, i, j + 1), GridIndex(nx, i + 1, j + 1) })
				p.mass[corner] += Real(0.25) * quad_mass;
	for (std::size_t i = 0; i < p.size(); i++)
		p.set_mass(i, p.mass[i]);

	// edges in the demos' order: horizontal (along u, row by row), vertical
	// (along v, column by column), then both diagonals of each quad
	auto add_edge = [&](std::uint32_t a, std::uint32_t b, EdgeKind kind) {
		c.edges.push_back(a);
		c.edges.push_back(b);
		c.edge_kind.push_back(kind);
	};
	for (int j = 0; j < v; j++)
		for (int i = 0; i < u - 1; i++)
			add_edge(GridIndex(nx, i, j), GridIndex(nx, i + 1, j), EdgeKind::Structural);
	for (int i = 0; i < u; i++)
		for (int j = 0; j < v - 1; j++)
			add_edge(GridIndex(nx, i, j), GridIndex(nx, i, j + 1), EdgeKind::Structural);
	if (d.shear)
		for (int j = 0; j < v - 1; j++)
			for (int i = 0; i < u - 1; i++) {
				add_edge(GridIndex(nx, i, j), GridIndex(nx, i + 1, j + 1), EdgeKind::Shear);
				add_edge(GridIndex(nx, i, j + 1), GridIndex(nx, i + 1, j), EdgeKind::Shear);
			}

	// two triangles per quad, i0 i1 / i2 i3 being its corners (i along u, j along v)
	for (int j = 0; j < ny; j++) {
		for (int i = 0; i < nx; i++) {
			const std::uint32_t i0 = GridIndex(nx, i, j), i1 = i0 + 1;
			const std::uint32_t i2 = GridIndex(nx, i, j + 1), i3 = i2 + 1;
			const bool split_12 = (d.diagonal == Diagonal::Alternating) && ((i + j) % 2 != 0);
			const std::uint32_t t[6] = { i0, i2, i1, i1, i2, i3 };		// split along i1-i2
			const std::uint32_t s[6] = { i0, i2, i3, i0, i3, i1 };		// split along i0-i3
			const std::uint32_t* q = split_12 ? t : s;
			c.triangles.insert(c.triangles.end(), q, q + 6);
		}
	}

	// bending triples in the PBD demos' order: along v (column by column), then along u
	if (d.bend) {
		for (int i = 0; i <= nx; i++)
			for (int j = 0; j < ny - 1; j++) {
				c.bending.push_back(GridIndex(nx, i, j));
				c.bending.push_back(GridIndex(nx, i, j + 2));
				c.bending.push_back(GridIndex(nx, i, j + 1));
			}
		for (int i = 0; i < nx - 1; i++)
			for (int j = 0; j <= ny; j++) {
				c.bending.push_back(GridIndex(nx, i, j));
				c.bending.push_back(GridIndex(nx, i + 2, j));
				c.bending.push_back(GridIndex(nx, i + 1, j));
			}
	}

	c.ComputeRestLengths();
	return c;
}

}	// namespace opencloth
