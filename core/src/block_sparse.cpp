// Last modified: 29 December 2026
// opencloth/block_sparse.cpp: see opencloth/block_sparse.h.
#include "opencloth/block_sparse.h"

#include <algorithm>
#include <cmath>

namespace opencloth {

namespace {
inline Real Sum(const std::vector<Vec3>& a, const std::vector<Vec3>& b) {
	Real s = 0;
	for (std::size_t i = 0; i < a.size(); i++)
		s += Dot(a[i], b[i]);
	return s;
}
}	// namespace

void BlockPattern::Build(std::vector<std::set<std::uint32_t>> cols) {
	const std::size_t n = cols.size();
	start.assign(n + 1, 0);
	col.clear();
	for (std::size_t i = 0; i < n; i++) {
		cols[i].insert(std::uint32_t(i));
		start[i] = std::uint32_t(col.size());
		col.insert(col.end(), cols[i].begin(), cols[i].end());
	}
	start[n] = std::uint32_t(col.size());
	diag.resize(n);
	for (std::size_t i = 0; i < n; i++)
		diag[i] = Slot(std::uint32_t(i), std::uint32_t(i));
}

std::uint32_t BlockPattern::Slot(std::uint32_t i, std::uint32_t j) const {
	const auto first = col.begin() + start[i], last = col.begin() + start[i + 1];
	return std::uint32_t(std::lower_bound(first, last, j) - col.begin());
}

void BlockPattern::Multiply(const std::vector<Mat3>& a, const std::vector<Real>& inv_mass, const std::vector<Vec3>& x, std::vector<Vec3>& y) const {
	const std::size_t n = Rows();
	for (std::size_t i = 0; i < n; i++) {
		Vec3 s(0, 0, 0);
		if (inv_mass[i] > 0)
			for (std::uint32_t k = start[i]; k < start[i + 1]; k++)
				s += a[k] * x[col[k]];
		y[i] = s;
	}
}

int BlockJacobiPcg(const BlockPattern& pattern, const std::vector<Mat3>& a, const std::vector<Real>& inv_mass,
                   const std::vector<Vec3>& b, std::vector<Vec3>& x, Real tolerance, int max_iterations, PcgScratch& s,
                   const BlockExtra* extra) {
	const std::size_t n = pattern.Rows();
	const bool more = extra && extra->add, more_diag = more && extra->diag.size() == n;
	s.pre.resize(n);
	for (std::size_t i = 0; i < n; i++)
		s.pre[i] = inv_mass[i] > 0 ? Inverse(more_diag ? a[pattern.diag[i]] + extra->diag[i] : a[pattern.diag[i]]) : Mat3();
	s.r.resize(n); s.z.resize(n); s.d.resize(n); s.q.resize(n);
	pattern.Multiply(a, inv_mass, x, s.q);
	if (more) extra->add(x, s.q);
	for (std::size_t i = 0; i < n; i++) {
		s.r[i] = b[i] - s.q[i];
		s.z[i] = s.pre[i] * s.r[i];
		s.d[i] = s.z[i];
	}
	const Real bb = Sum(b, b), limit = tolerance * tolerance * bb;
	Real rz = Sum(s.r, s.z);
	int iterations = 0;
	while (iterations < max_iterations && Sum(s.r, s.r) > limit) {
		pattern.Multiply(a, inv_mass, s.d, s.q);
		if (more) extra->add(s.d, s.q);
		const Real dq = Sum(s.d, s.q);
		if (!(std::fabs(dq) > 0)) break;
		const Real alpha = rz / dq;
		for (std::size_t i = 0; i < n; i++) {
			x[i] += alpha * s.d[i];
			s.r[i] -= alpha * s.q[i];
			s.z[i] = s.pre[i] * s.r[i];
		}
		const Real rz_new = Sum(s.r, s.z);
		const Real beta = rz_new / rz;
		rz = rz_new;
		for (std::size_t i = 0; i < n; i++)
			s.d[i] = s.z[i] + beta * s.d[i];
		iterations++;
	}
	return iterations;
}

}	// namespace opencloth
