// Last modified: 27 December 2026
// opencloth/banded_cholesky.h: a symmetric positive definite matrix whose
// non-zeros lie within 'bandwidth' of the diagonal, factored once as L L^T
// and then solved for any number of right-hand sides.
//
// A grid cloth numbers its particles row by row, so a spring joins particles
// at most two rows apart: the matrices of springs on it (M + h^2 K for one
// coordinate) are banded with bandwidth 2 (nx + 1). Factoring costs
// n b^2 / 2 and a solve 2 n b, against n^3 and n^2 for a dense inverse:
// for a 20 x 20 cloth (n = 441, b = 42) a solve is about 37 000 operations
// instead of 194 000, and the gap grows with the cloth.
//
// Used by IMEX (opencloth/imex.h) and projective dynamics (opencloth/pd.h).
#pragma once

#include "opencloth/real.h"

#include <cstddef>
#include <vector>

namespace opencloth {

class BandedCholesky {
public:
	// an n x n matrix of zeros, with non-zeros allowed where |i - j| <= bandwidth
	void Init(std::size_t n, std::size_t bandwidth);
	// A(i, j) += v and A(j, i) += v (once for i == j); |i - j| <= bandwidth
	void Add(std::size_t i, std::size_t j, Real v);
	// L L^T = A, in place. False if A is not positive definite (a pivot <= 0).
	bool Factor();
	// x = A^-1 b, in place, after Factor()
	void Solve(Real* b) const;
	// the same for three right-hand sides at once (x, y and z), with the same
	// results as three Solve()s: one pass over L instead of three
	void Solve(Real* bx, Real* by, Real* bz) const;

	std::size_t size() const { return n_; }
	std::size_t bandwidth() const { return bw_; }

private:
	std::size_t n_ = 0, bw_ = 0;
	std::vector<Real> a_;	// row i holds A(i, i - bw) .. A(i, i): (bw + 1) entries
	Real& At(std::size_t i, std::size_t j) { return a_[i * (bw_ + 1) + (bw_ - (i - j))]; }		// j <= i
	Real At(std::size_t i, std::size_t j) const { return a_[i * (bw_ + 1) + (bw_ - (i - j))]; }
};

}	// namespace opencloth
