// Last modified: 31 December 2026
// opencloth/pd.cpp: see opencloth/pd.h.
#include "opencloth/pd.h"
#include "opencloth/profile.h"

#include "opencloth/ogc.h"

#include "opencloth/energy.h"

#include <algorithm>
#include <set>
#include <cmath>
#include <cstdlib>

namespace opencloth {

namespace {
inline Vec3 Get(const Vec3Array& a, std::size_t i) { return Vec3(a.x[i], a.y[i], a.z[i]); }
inline void Set(Vec3Array& a, std::size_t i, const Vec3& v) { a.x[i] = v.x; a.y[i] = v.y; a.z[i] = v.z; }
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
}	// namespace

void PdSolver::Clear() {
	springs.clear();
	elements.clear();
	dirty_ = true;
}

void PdSolver::AddSprings(const std::vector<Spring>& s) {
	for (const Spring& sp : s)
		if (sp.ks > 0) springs.push_back(PdSpring{ sp.a, sp.b, sp.rest, sp.ks });
	dirty_ = true;
}

void PdSolver::AddTriangles(const Cloth& cloth, Real mu) {
	const ParticleData& p = cloth.particles;
	for (std::size_t t = 0; t < cloth.num_triangles(); t++) {
		PdElement e = PdElement();
		e.corners = 3;
		for (int k = 0; k < 3; k++) e.v[k] = int(cloth.triangles[3 * t + std::size_t(k)]);
		TriangleRest rest;
		if (!MakeTriangleRest(Pos(p, std::size_t(e.v[0])), Pos(p, std::size_t(e.v[1])), Pos(p, std::size_t(e.v[2])), rest))
			continue;
		for (int j = 0; j < 2; j++) {
			e.c[0][j] = -(rest.dm_inv[0][j] + rest.dm_inv[1][j]);
			e.c[1][j] = rest.dm_inv[0][j];
			e.c[2][j] = rest.dm_inv[1][j];
		}
		e.weight = 2 * mu * rest.area;
		elements.push_back(e);
	}
	dirty_ = true;
}

void PdSolver::AddTets(const Cloth& cloth, Real mu) {
	const ParticleData& p = cloth.particles;
	for (std::size_t t = 0; t < cloth.num_tets(); t++) {
		PdElement e = PdElement();
		e.corners = 4;
		for (int k = 0; k < 4; k++) e.v[k] = int(cloth.tets[4 * t + std::size_t(k)]);
		TetRest rest;
		if (!MakeTetRest(Pos(p, std::size_t(e.v[0])), Pos(p, std::size_t(e.v[1])), Pos(p, std::size_t(e.v[2])), Pos(p, std::size_t(e.v[3])),
		                 rest))
			continue;
		for (int j = 0; j < 3; j++) {
			// Dm^-1 (row i, column j) is column j's component i
			const Real d[3] = { rest.dm_inv.c[j].x, rest.dm_inv.c[j].y, rest.dm_inv.c[j].z };
			e.c[0][j] = -(d[0] + d[1] + d[2]);
			for (int i = 0; i < 3; i++) e.c[i + 1][j] = d[i];
		}
		e.weight = 2 * mu * rest.volume;
		elements.push_back(e);
	}
	dirty_ = true;
}

// Reverse Cuthill-McKee over the free particles (rows[i] >= 0) joined by the
// entries: each component from its particle of fewest neighbours (the lowest
// index on a tie), breadth first, the neighbours in order of how many they
// have (then index), the whole order reversed. The particles in their new
// row order.
std::vector<int> PdSolver::RowOrder(std::size_t n, const std::vector<Entry>& entries, const std::vector<int>& rows) {
	std::vector<std::vector<int>> around(n);
	for (const Entry& en : entries)
		if (en.a != en.b && rows[std::size_t(en.a)] >= 0 && rows[std::size_t(en.b)] >= 0) {
			around[std::size_t(en.a)].push_back(en.b);
			around[std::size_t(en.b)].push_back(en.a);
		}
	for (std::vector<int>& a : around) {
		std::sort(a.begin(), a.end());
		a.erase(std::unique(a.begin(), a.end()), a.end());
	}
	auto fewer = [&](int x, int y) {
		const std::size_t dx = around[std::size_t(x)].size(), dy = around[std::size_t(y)].size();
		return dx != dy ? dx < dy : x < y;
	};
	for (std::vector<int>& a : around) std::sort(a.begin(), a.end(), fewer);
	std::vector<int> order;
	std::vector<char> seen(n, 0);
	for (;;) {
		int start = -1;
		for (std::size_t i = 0; i < n; i++)
			if (rows[i] >= 0 && !seen[i] && (start < 0 || fewer(int(i), start))) start = int(i);
		if (start < 0) break;
		std::size_t head = order.size();
		order.push_back(start);
		seen[std::size_t(start)] = 1;
		for (; head < order.size(); head++)
			for (int b : around[std::size_t(order[head])])
				if (!seen[std::size_t(b)]) {
					seen[std::size_t(b)] = 1;
					order.push_back(b);
				}
	}
	std::reverse(order.begin(), order.end());
	return order;
}

bool PdSolver::Factor(const ParticleData& p, Real h) {
	const std::size_t n = p.size();
	index_.assign(n, -1);
	particle_.clear();
	for (std::size_t i = 0; i < n; i++)
		if (p.inv_mass[i] > 0) {
			index_[i] = int(particle_.size());
			particle_.push_back(int(i));
		}
	// the matrix's entries, (particle, particle, value) with a <= b counted once
	std::vector<Entry>& entries = entries_;
	entries.clear();
	for (const PdSpring& s : springs) {
		entries.push_back(Entry{ s.a, s.a, s.weight });
		entries.push_back(Entry{ s.b, s.b, s.weight });
		entries.push_back(Entry{ s.a, s.b, -s.weight });
	}
	for (const PdElement& e : elements) {
		const int cols = e.corners - 1;
		for (int k = 0; k < e.corners; k++)
			for (int l = k; l < e.corners; l++) {
				Real v = 0;
				for (int j = 0; j < cols; j++) v += e.c[k][j] * e.c[l][j];
				entries.push_back(Entry{ e.v[k], e.v[l], e.weight * v });
			}
	}
	// the bandwidth, over the free particles' rows; a mesh whose particles
	// are in no order (a Delaunay sheet's) is reordered (RowOrder) when that
	// narrows the band
	auto bandwidth = [&]() {
		std::size_t bw = 0;
		for (const Entry& en : entries) {
			const int ra = index_[std::size_t(en.a)], rb = index_[std::size_t(en.b)];
			if (ra >= 0 && rb >= 0) bw = std::max(bw, std::size_t(std::abs(ra - rb)));
		}
		return bw;
	};
	std::size_t bw = bandwidth();
	{
		const std::vector<int> natural = index_;
		const std::vector<int> order = RowOrder(n, entries, index_);
		for (std::size_t r = 0; r < order.size(); r++) index_[std::size_t(order[r])] = int(r);
		const std::size_t reordered = bandwidth();
		if (reordered < bw) {
			bw = reordered;
			particle_ = order;
		} else {
			index_ = natural;
		}
	}
	matrix_.Init(particle_.size(), bw);
	for (std::size_t r = 0; r < particle_.size(); r++)
		matrix_.Add(r, r, p.mass[std::size_t(particle_[r])] / (h * h));
	for (const Entry& en : entries) {
		const int ra = index_[std::size_t(en.a)], rb = index_[std::size_t(en.b)];
		if (ra >= 0 && rb >= 0)
			matrix_.Add(std::size_t(ra), std::size_t(rb), en.v);
	}
	mass_ = p.mass;
	h_ = h;
	dirty_ = false;
	factorizations_++;
	return matrix_.Factor();
}

bool PdSolver::Predict(const ParticleData& p, Real h, const Vec3Array* external, const MouseDrag& mouse) {
	OPENCLOTH_PROFILE("PdSolver::Predict");
	const std::size_t n = p.size();
	bool ok = true;
	bool refactor = dirty_ || h != h_ || mass_ != p.mass || index_.size() != n;
	for (std::size_t i = 0; i < n && !refactor; i++)
		refactor = (p.inv_mass[i] > 0) != (index_[i] >= 0);
	if (refactor) ok = Factor(p, h);
	y_.resize(n);
	for (std::size_t i = 0; i < n; i++) {
		Vec3 x = Pos(p, i);
		if (p.inv_mass[i] > 0) {
			Vec3 a = gravity;
			if (external) a += Get(*external, i) * p.inv_mass[i];
			if (int(i) == mouse.index) a += mouse.spring.Force(x, Vec3(p.vx[i], p.vy[i], p.vz[i]), mouse.target) * p.inv_mass[i];
			x = x + h * Vec3(p.vx[i], p.vy[i], p.vz[i]) + (h * h) * a;
		}
		Set(y_, i, x);
	}
	positions = y_;
	return ok;
}

void PdSolver::Columns(const PdElement& e, const Vec3Array& x, Vec3 f[3]) const {
	for (int j = 0; j < e.corners - 1; j++) {
		f[j] = Vec3(0, 0, 0);
		for (int k = 0; k < e.corners; k++) f[j] += e.c[k][j] * Get(x, std::size_t(e.v[k]));
	}
}

// the local step: each constraint's projection p at x, as w A^T (p - A y)
// into b (per particle). The global step then solves for x - y, which is
// small, rather than for x: in float that keeps the rounding of
// m/h^2 y + w A^T p (large, nearly cancelling) out of the positions. The
// pinned particles' x - y is 0, so they drop out.
void PdSolver::Project(const Vec3Array& x) {
	OPENCLOTH_PROFILE("PdSolver::LocalStep");
	const std::size_t n = x.size();
	bx_.assign(n, 0); by_.assign(n, 0); bz_.assign(n, 0);
	auto add = [&](int i, const Vec3& v) { bx_[std::size_t(i)] += v.x; by_[std::size_t(i)] += v.y; bz_[std::size_t(i)] += v.z; };
	for (std::size_t k = 0; k < springs.size(); k++) {
		const PdSpring& s = springs[k];
		const Vec3 d = Get(x, std::size_t(s.a)) - Get(x, std::size_t(s.b));
		const Real l = Length(d);
		const Vec3 target = l > Real(1e-12) ? (s.rest / l) * d : Vec3(s.rest, 0, 0);
		const Vec3 r = s.weight * (target - spring_ay_[k]);
		add(s.a, r);
		add(s.b, -r);
	}
	for (std::size_t k = 0; k < elements.size(); k++) {
		const PdElement& e = elements[k];
		const Vec3* fy = &element_ay_[3 * k];
		Vec3 f[3], r[3];
		Columns(e, x, f);
		if (e.corners == 3) {
			PolarRotation(f, r);
		} else {
			const Mat3 rot = PolarRotation(Mat3(f[0], f[1], f[2]));
			for (int j = 0; j < 3; j++) r[j] = rot.c[j];
		}
		for (int c = 0; c < e.corners; c++) {
			Vec3 sum(0, 0, 0);
			for (int j = 0; j < e.corners - 1; j++) sum += e.c[c][j] * (r[j] - fy[j]);
			add(e.v[c], e.weight * sum);
		}
	}
}

void PdSolver::Solve(const ParticleData& p, Real /*h*/) {
	OPENCLOTH_PROFILE("PdSolver::Solve");
	const std::size_t n = p.size(), m = particle_.size();
	rx_.resize(m); ry_.resize(m); rz_.resize(m);
	// A y, for every iteration's right-hand side
	spring_ay_.resize(springs.size());
	for (std::size_t k = 0; k < springs.size(); k++)
		spring_ay_[k] = Get(y_, std::size_t(springs[k].a)) - Get(y_, std::size_t(springs[k].b));
	element_ay_.resize(3 * elements.size());
	for (std::size_t k = 0; k < elements.size(); k++)
		Columns(elements[k], y_, &element_ay_[3 * k]);
	const bool chebyshev = rho > 0, contacts = self_contacts && self_contacts->size() > 0;
	if (chebyshev) { prev1_ = positions; prev2_ = positions; }
	const Points start{ p.x.data(), p.y.data(), p.z.data() };
	if (contacts) {
		// the pattern: the springs', the elements' and every pair's blocks
		std::vector<std::set<std::uint32_t>> cols(n);
		for (const Entry& en : entries_) { cols[std::size_t(en.a)].insert(std::uint32_t(en.b)); cols[std::size_t(en.b)].insert(std::uint32_t(en.a)); }
		for (std::size_t k = 0; k < self_contacts->size(); k++) {
			const int* q = self_contacts->PairParticles(k);
			for (int a = 0; a < 4; a++)
				for (int b = 0; b < 4; b++) cols[std::size_t(q[a])].insert(std::uint32_t(q[b]));
		}
		pattern_.Build(std::move(cols));
		cg_iterations_ = 0;
	}
	Real omega = 1;
	for (int it = 0; it < iterations; it++) {
		Project(positions);
		if (contacts) {
			SolveWithContacts(p, start);
		} else {
		for (std::size_t r = 0; r < m; r++) {
			const std::size_t i = std::size_t(particle_[r]);
			rx_[r] = bx_[i]; ry_[r] = by_[i]; rz_[r] = bz_[i];
		}
		// (M / h^2 + L) (x - y) = sum w A^T (p - A y)
		matrix_.Solve(rx_.data(), ry_.data(), rz_.data());
		for (std::size_t r = 0; r < m; r++) {
			const std::size_t i = std::size_t(particle_[r]);
			positions.x[i] = y_.x[i] + rx_[r]; positions.y[i] = y_.y[i] + ry_[r]; positions.z[i] = y_.z[i] + rz_[r];
		}
		}
		if (!chebyshev) {
			if (after_iteration) after_iteration();
			continue;
		}
		const int k = it - chebyshev_delay;		// Wang 2015: from the delay on
		omega = k < 0 ? Real(1.0) : (k == 0 ? Real(2.0) / (Real(2.0) - rho * rho) : Real(4.0) / (Real(4.0) - rho * rho * omega));
		for (std::size_t i = 0; i < n; i++) {
			if (!(p.inv_mass[i] > 0)) continue;
			const Vec3 x = omega * (Get(positions, i) - Get(prev2_, i)) + Get(prev2_, i);
			Set(prev2_, i, Get(prev1_, i));
			Set(prev1_, i, x);
			Set(positions, i, x);
		}
		if (after_iteration) {
			after_iteration();
			prev1_ = positions;		// the iterate as the caller left it
		}
	}
}

void PdSolver::SolveWithContacts(const ParticleData& p, const Points& start) {
	const std::size_t n = p.size();
	const Points x{ positions.x.data(), positions.y.data(), positions.z.data() };
	std::vector<OgcProjection> terms;
	self_contacts->Projections(x, start, terms);
	// the matrix: M / h^2, the springs' and elements' entries (times I), the terms' w_k w_l M
	blocks_.assign(pattern_.Blocks(), Mat3());
	for (std::size_t i = 0; i < n; i++) blocks_[pattern_.diag[i]] = Mat3(p.mass[i] / (h_ * h_));
	for (const Entry& en : entries_) {
		const std::uint32_t a = std::uint32_t(en.a), b = std::uint32_t(en.b);
		blocks_[pattern_.Slot(a, b)] += Mat3(en.v);
		if (a != b) blocks_[pattern_.Slot(b, a)] += Mat3(en.v);
	}
	rhs_.resize(n);
	for (std::size_t i = 0; i < n; i++) rhs_[i] = Vec3(bx_[i], by_[i], bz_[i]);
	for (const OgcProjection& t : terms) {
		Vec3 zy(0, 0, 0);
		for (int k = 0; k < 4; k++) zy += t.w[k] * Get(y_, std::size_t(t.i[k]));
		const Vec3 r = t.m * (t.target - zy);
		for (int k = 0; k < 4; k++) {
			rhs_[std::size_t(t.i[k])] += t.w[k] * r;
			for (int l = 0; l < 4; l++)
				blocks_[pattern_.Slot(std::uint32_t(t.i[k]), std::uint32_t(t.i[l]))] += (t.w[k] * t.w[l]) * t.m;
		}
	}
	// from the iterate: u = x - y (0 for the pinned)
	u_.resize(n);
	for (std::size_t i = 0; i < n; i++) u_[i] = p.inv_mass[i] > 0 ? Get(positions, i) - Get(y_, i) : Vec3(0, 0, 0);
	cg_iterations_ += BlockJacobiPcg(pattern_, blocks_, p.inv_mass, rhs_, u_, Real(1e-4), 100, pcg_);
	for (std::size_t i = 0; i < n; i++)
		if (p.inv_mass[i] > 0) Set(positions, i, Get(y_, i) + u_[i]);
}

void PdSolver::Finish(ParticleData& p, Real h) {
	OPENCLOTH_PROFILE("PdSolver::Finish");
	const Real inv_h = Real(1.0) / h;
	for (std::size_t i = 0; i < p.size(); i++) {
		// a pinned particle keeps its velocity (zero, or the rate the caller
		// moves it at) and goes where the caller put it in 'positions'
		if (p.inv_mass[i] > 0) {
			p.vx[i] = (positions.x[i] - p.x[i]) * inv_h;
			p.vy[i] = (positions.y[i] - p.y[i]) * inv_h;
			p.vz[i] = (positions.z[i] - p.z[i]) * inv_h;
		}
		p.x[i] = positions.x[i]; p.y[i] = positions.y[i]; p.z[i] = positions.z[i];
	}
}

Real PdSolver::ElasticEnergy(const Vec3Array& x) const {
	Real g = 0;
	for (const PdSpring& s : springs) {
		const Real c = Length(Get(x, std::size_t(s.a)) - Get(x, std::size_t(s.b))) - s.rest;
		g += Real(0.5) * s.weight * c * c;
	}
	for (const PdElement& e : elements) {
		Vec3 f[3], r[3];
		Columns(e, x, f);
		if (e.corners == 3) {
			PolarRotation(f, r);
		} else {
			const Mat3 rot = PolarRotation(Mat3(f[0], f[1], f[2]));
			for (int j = 0; j < 3; j++) r[j] = rot.c[j];
		}
		for (int j = 0; j < e.corners - 1; j++) {
			const Vec3 d = f[j] - r[j];
			g += Real(0.5) * e.weight * Dot(d, d);
		}
	}
	return g;
}

Real PdSolver::IncrementalPotential(const ParticleData& p, const Vec3Array& x, Real h) const {
	Real g = ElasticEnergy(x);
	for (std::size_t i = 0; i < p.size(); i++)
		if (p.inv_mass[i] > 0) {
			const Vec3 d = Get(x, i) - Get(y_, i);
			g += p.mass[i] / (2 * h * h) * Dot(d, d);
		}
	return g;
}

void PdSolver::PotentialGradient(const ParticleData& p, const Vec3Array& x, Real h, Vec3Array& out) const {
	const std::size_t n = p.size();
	out.resize(n);
	auto add = [&](int i, const Vec3& v) { Set(out, std::size_t(i), Get(out, std::size_t(i)) + v); };
	for (std::size_t i = 0; i < n; i++)
		if (p.inv_mass[i] > 0) Set(out, i, (p.mass[i] / (h * h)) * (Get(x, i) - Get(y_, i)));
	for (const PdSpring& s : springs) {
		const Vec3 d = Get(x, std::size_t(s.a)) - Get(x, std::size_t(s.b));
		const Real l = Length(d);
		if (!(l > 0)) continue;
		const Vec3 g = (s.weight * (l - s.rest) / l) * d;
		add(s.a, g);
		add(s.b, -g);
	}
	// |F - R(F)|^2 / 2: its gradient with respect to F is F - R (R's own change
	// does not count: R is the nearest rotation), then through F = sum x_k c_k^T
	for (const PdElement& e : elements) {
		Vec3 f[3], r[3];
		Columns(e, x, f);
		if (e.corners == 3) {
			PolarRotation(f, r);
		} else {
			const Mat3 rot = PolarRotation(Mat3(f[0], f[1], f[2]));
			for (int j = 0; j < 3; j++) r[j] = rot.c[j];
		}
		for (int k = 0; k < e.corners; k++) {
			Vec3 sum(0, 0, 0);
			for (int j = 0; j < e.corners - 1; j++) sum += e.c[k][j] * (f[j] - r[j]);
			add(e.v[k], e.weight * sum);
		}
	}
	for (std::size_t i = 0; i < n; i++)
		if (!(p.inv_mass[i] > 0)) Set(out, i, Vec3(0, 0, 0));
}

Real PdSolver::MaxStretch(const ParticleData& p) const {
	Real most = 0;
	for (const PdSpring& s : springs)
		if (s.rest > 0) most = std::fmax(most, (Length(Pos(p, std::size_t(s.a)) - Pos(p, std::size_t(s.b))) - s.rest) / s.rest);
	return most;
}

}	// namespace opencloth
