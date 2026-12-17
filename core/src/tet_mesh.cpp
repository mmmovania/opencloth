// Last modified: 17 December 2026
// opencloth/tet_mesh.cpp: see opencloth/tet_mesh.h.
#include "opencloth/tet_mesh.h"

#include "opencloth/vec3.h"

#include <algorithm>
#include <array>
#include <map>
#include <stdexcept>

namespace opencloth {

namespace {
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
}

Cloth MakeTetBlock(const TetBlockDesc& d) {
	if (d.nx < 1 || d.ny < 1 || d.nz < 1)
		throw std::invalid_argument("opencloth::MakeTetBlock: nx, ny and nz must be at least 1");
	Cloth c;
	ParticleData& p = c.particles;
	p.resize(std::size_t(d.nx + 1) * (d.ny + 1) * (d.nz + 1));
	for (int i = 0; i <= d.nx; i++)
		for (int j = 0; j <= d.nz; j++)
			for (int k = 0; k <= d.ny; k++)
				p.set_position(TetBlockIndex(d, i, j, k), d.origin[0] + d.cell[0] * i, d.origin[1] + d.cell[1] * k,
				               d.origin[2] + d.cell[2] * j);
	// the cube (i, j, k): p0..p7 and the five tetrahedra of the 0.1 demo
	auto add = [&](std::uint32_t a, std::uint32_t b, std::uint32_t e, std::uint32_t f) {
		c.tets.push_back(a); c.tets.push_back(b); c.tets.push_back(e); c.tets.push_back(f);
	};
	for (int i = 0; i < d.nx; i++)
		for (int j = 0; j < d.nz; j++)
			for (int k = 0; k < d.ny; k++) {
				const std::uint32_t p0 = TetBlockIndex(d, i, j, k), p1 = p0 + 1;
				const std::uint32_t p3 = TetBlockIndex(d, i + 1, j, k), p2 = p3 + 1;
				const std::uint32_t p7 = TetBlockIndex(d, i + 1, j + 1, k), p6 = p7 + 1;
				const std::uint32_t p4 = TetBlockIndex(d, i, j + 1, k), p5 = p4 + 1;
				if ((i + j + k) % 2 == 1) {
					add(p1, p2, p6, p3); add(p3, p6, p4, p7); add(p1, p4, p6, p5); add(p1, p3, p4, p0); add(p1, p6, p4, p3);
				} else {
					add(p2, p0, p5, p1); add(p2, p7, p0, p3); add(p2, p5, p7, p6); add(p0, p7, p5, p4); add(p2, p0, p7, p5);
				}
			}
	// the demo's corner orders all give positive volumes; should one not, its
	// last two corners are swapped (the volume changes sign)
	for (std::size_t t = 0; t < c.num_tets(); t++)
		if (TetVolume(p, c.tets, t) < 0)
			std::swap(c.tets[4 * t + 2], c.tets[4 * t + 3]);
	c.triangles = TetSurface(c.tets);
	c.edges = TetEdges(c.tets);
	c.edge_kind.assign(c.edges.size() / 2, EdgeKind::Structural);
	c.ComputeRestLengths();
	SetMassesFromDensity(c, d.density);
	return c;
}

std::vector<std::uint32_t> TetSurface(const std::vector<std::uint32_t>& tets) {
	// a positive tetrahedron (a, b, c, d) has d on the side (b - a) x (c - a)
	// points to, so its faces seen from outside are (a, c, b), (a, b, d),
	// (a, d, c) and (b, c, d)
	struct Face { std::array<std::uint32_t, 3> v; int count; std::size_t order; };
	std::map<std::array<std::uint32_t, 3>, Face> faces;
	std::size_t order = 0;
	for (std::size_t t = 0; t + 3 < tets.size(); t += 4) {
		const std::uint32_t a = tets[t], b = tets[t + 1], c = tets[t + 2], d = tets[t + 3];
		const std::array<std::uint32_t, 3> fs[4] = { { a, c, b }, { a, b, d }, { a, d, c }, { b, c, d } };
		for (const auto& f : fs) {
			std::array<std::uint32_t, 3> key = f;
			std::sort(key.begin(), key.end());
			auto it = faces.find(key);
			if (it == faces.end())
				faces.emplace(key, Face{ f, 1, order++ });
			else
				it->second.count++;
		}
	}
	std::vector<const Face*> once;
	for (const auto& kv : faces)
		if (kv.second.count == 1)
			once.push_back(&kv.second);
	std::sort(once.begin(), once.end(), [](const Face* x, const Face* y) { return x->order < y->order; });
	std::vector<std::uint32_t> out;
	for (const Face* f : once)
		out.insert(out.end(), f->v.begin(), f->v.end());
	return out;
}

std::vector<std::uint32_t> TetEdges(const std::vector<std::uint32_t>& tets) {
	std::map<std::pair<std::uint32_t, std::uint32_t>, bool> seen;
	std::vector<std::uint32_t> out;
	for (std::size_t t = 0; t + 3 < tets.size(); t += 4)
		for (int i = 0; i < 4; i++)
			for (int j = i + 1; j < 4; j++) {
				const std::uint32_t a = std::min(tets[t + i], tets[t + j]), b = std::max(tets[t + i], tets[t + j]);
				if (seen.emplace(std::make_pair(a, b), true).second) {
					out.push_back(a);
					out.push_back(b);
				}
			}
	return out;
}

Real TetVolume(const ParticleData& p, const std::vector<std::uint32_t>& tets, std::size_t t) {
	const Vec3 x0 = Pos(p, tets[4 * t]);
	return Dot(Pos(p, tets[4 * t + 1]) - x0, Cross(Pos(p, tets[4 * t + 2]) - x0, Pos(p, tets[4 * t + 3]) - x0)) / Real(6.0);
}

Real TotalVolume(const Cloth& body) {
	Real v = 0;
	for (std::size_t t = 0; t < body.num_tets(); t++)
		v += TetVolume(body.particles, body.tets, t);
	return v;
}

void SetMassesFromDensity(Cloth& body, Real density) {
	ParticleData& p = body.particles;
	std::vector<Real> m(p.size(), Real(0.0));
	for (std::size_t t = 0; t < body.num_tets(); t++) {
		const Real share = density * TetVolume(p, body.tets, t) * Real(0.25);
		for (int k = 0; k < 4; k++)
			m[body.tets[4 * t + k]] += share;
	}
	for (std::size_t i = 0; i < p.size(); i++) {
		p.set_mass(i, m[i]);
		if (body.IsPinned(std::uint32_t(i)))
			p.inv_mass[i] = 0;
	}
}

}	// namespace opencloth
