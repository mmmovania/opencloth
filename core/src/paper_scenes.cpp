// Last modified: 30 December 2026
// opencloth/paper_scenes.cpp: see paper_scenes.h
#include "opencloth/paper_scenes.h"

#include "opencloth/fast_projection.h"
#include "opencloth/mass_spring.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace opencloth {

const char* PaperSceneName(int id) {
	switch (id) {
	case kEsicPatches: return "ESIC figure 1: patches at 10 %, 1 % and 0.1 % strain";
	default: return "";
	}
}

const char* PaperSceneReference(int id) {
	switch (id) {
	case kEsicPatches:
		return "Goldenthal, Harmon, Fattal, Bercovier and Grinspun, Efficient Simulation of Inextensible Cloth, SIGGRAPH 2007";
	default: return "";
	}
}

Cloth MakeEsicPatch(const Vec3& top, int quads, Real gsm, Real strain, Real gap) {
	const int n = quads + 1;
	GridDesc g;
	g.nx = g.ny = quads;
	g.size_u = g.size_v = 1;
	g.origin[0] = top.x - Real(0.5); g.origin[1] = top.y; g.origin[2] = top.z;
	g.axis_u[0] = 1; g.axis_u[1] = 0; g.axis_u[2] = 0;
	g.axis_v[0] = 0; g.axis_v[1] = -1; g.axis_v[2] = 0;
	g.gsm = gsm;
	Cloth cloth = MakeGrid(g);		// the rest lengths of the flat 1 m square
	// the top row bowed out of the plane, x = t gap, z = A sin(pi t), with A
	// such that its length is 1 + strain: every edge starts at l (1 + strain)
	const Real pi = Real(3.14159265358979), arc = 1 + strain;
	auto length = [&](Real a) {
		Real s = 0, px = 0, pz = 0;
		for (int k = 1; k <= 400; k++) {
			const Real t = Real(k) / 400, x = t * gap, z = a * std::sin(pi * t);
			s += std::sqrt((x - px) * (x - px) + (z - pz) * (z - pz));
			px = x; pz = z;
		}
		return s;
	};
	Real lo = 0, hi = 1;
	for (int it = 0; it < 50; it++) {
		const Real mid = (lo + hi) / 2;
		(length(mid) < arc ? lo : hi) = mid;
	}
	const int samples = 2000;
	std::vector<Real> px(samples + 1), pz(samples + 1), cum(samples + 1, 0);
	for (int k = 0; k <= samples; k++) {
		const Real t = Real(k) / samples;
		px[std::size_t(k)] = t * gap;
		pz[std::size_t(k)] = lo * std::sin(pi * t);
		if (k)
			cum[std::size_t(k)] = cum[std::size_t(k - 1)] + std::sqrt((px[std::size_t(k)] - px[std::size_t(k - 1)]) * (px[std::size_t(k)] - px[std::size_t(k - 1)]) +
			                                                         (pz[std::size_t(k)] - pz[std::size_t(k - 1)]) * (pz[std::size_t(k)] - pz[std::size_t(k - 1)]));
	}
	ParticleData& p = cloth.particles;
	for (int i = 0; i < n; i++) {
		const Real target = Real(i) / Real(quads) * cum[samples];
		const std::size_t k = std::size_t(std::lower_bound(cum.begin(), cum.end(), target) - cum.begin());
		const std::size_t s = std::min(k, std::size_t(samples));
		for (int j = 0; j < n; j++) {
			const std::size_t q = std::size_t(j * n + i);
			p.set_position(q, top.x - gap / 2 + px[s], top.y - Real(j) / Real(quads) * arc, top.z + pz[s]);
		}
	}
	cloth.Pin(0);
	cloth.Pin(std::uint32_t(quads));
	return cloth;
}

Real EdgeStretch(const Cloth& cloth, std::size_t e) {
	const ParticleData& p = cloth.particles;
	const std::uint32_t a = cloth.edges[2 * e], b = cloth.edges[2 * e + 1];
	const Real len = Length(Vec3(p.x[a] - p.x[b], p.y[a] - p.y[b], p.z[a] - p.z[b]));
	return std::max(Real(0), len / cloth.edge_rest[e] - 1);
}

Real MaxStructuralStretch(const Cloth& cloth) {
	Real m = 0;
	for (std::size_t e = 0; e < cloth.num_edges(); e++) {
		if (cloth.edge_kind[e] != EdgeKind::Structural) continue;
		if (cloth.IsPinned(cloth.edges[2 * e]) && cloth.IsPinned(cloth.edges[2 * e + 1])) continue;
		m = std::max(m, EdgeStretch(cloth, e));
	}
	return m;
}

void ParticleStretch(const Cloth& cloth, std::vector<float>& out) {
	out.assign(cloth.num_particles(), 0.0f);
	for (std::size_t e = 0; e < cloth.num_edges(); e++) {
		if (cloth.edge_kind[e] != EdgeKind::Structural) continue;
		const float s = float(EdgeStretch(cloth, e));
		float& a = out[cloth.edges[2 * e]];
		float& b = out[cloth.edges[2 * e + 1]];
		a = std::max(a, s);
		b = std::max(b, s);
	}
}

std::string PaperScene::Status() const {
	std::string s;
	char buf[96];
	for (std::size_t k = 0; k < pieces.size(); k++) {
		std::snprintf(buf, sizeof(buf), "%s%s: %.1f %%", k ? ", " : "", labels[k].c_str(), double(MaxStructuralStretch(pieces[k])) * 100.0);
		s += buf;
	}
	return s;
}

namespace {

// ---------------------------------------------------------------- ESIC figure 1
// After the OpenCloth fast projection page (fastProjection.js): 17 x 17
// particles, 0.25 kg, shear and bending springs of 800 and 150 1/s^2 per unit
// mass, explicit, two steps of 1/120 s a frame; every edge held at l (1 + e)
class EsicPatches : public PaperScene {
public:
	EsicPatches() {
		const Real strain[3] = { Real(0.1), Real(0.01), Real(0.001) };
		const char* names[3] = { "10 %", "1 %", "0.1 %" };
		const int quads = 16;
		const Real m = Real(0.25) / Real((quads + 1) * (quads + 1));		// the page's particle mass
		SpringStiffness k;
		k.ks_shear = 800 * m;
		k.ks_bend = 150 * m;
		k.kd_shear = k.kd_bend = -4 * m;
		for (int c = 0; c < 3; c++) {
			pieces.push_back(MakeEsicPatch(Vec3(Real(1.35) * Real(c - 1), Real(2.2), 0), quads, 250, strain[c], 1));
			labels.push_back(names[c]);
			std::vector<float> uv;
			for (int j = 0; j <= quads; j++)
				for (int i = 0; i <= quads; i++) uv.insert(uv.end(), { float(i) / float(quads), float(j) / float(quads) });
			uvs.push_back(uv);
			FastProjectionSolver& s = solvers_[c];
			s.AddCloth(pieces.back(), k);
			s.implicit = false;
			s.damping = -Real(0.15);
			s.strain_limit = strain[c];
			s.max_iterations = 8;
		}
		look_at = Vec3(0, Real(1.5), 0);
		distance = 4.5f;
		color_scale = Real(0.1);
	}
	void Step(Real dt) override {
		const Real h = dt / 2;
		for (int c = 0; c < 3; c++)
			for (int s = 0; s < 2; s++)
				solvers_[c].Step(pieces[std::size_t(c)].particles, h);
		time += dt;
	}

private:
	FastProjectionSolver solvers_[3];
};

}	// namespace

std::unique_ptr<PaperScene> MakePaperScene(int id) {
	switch (id) {
	case kEsicPatches: return std::unique_ptr<PaperScene>(new EsicPatches());
	default: return nullptr;
	}
}

}	// namespace opencloth
