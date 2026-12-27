// Last modified: 27 December 2026
// opencloth/banded_cholesky.cpp: see opencloth/banded_cholesky.h.
#include "opencloth/banded_cholesky.h"

#include <algorithm>
#include <cmath>

namespace opencloth {

void BandedCholesky::Init(std::size_t n, std::size_t bandwidth) {
	n_ = n;
	bw_ = std::min(bandwidth, n ? n - 1 : 0);
	a_.assign(n_ * (bw_ + 1), Real(0.0));
}

void BandedCholesky::Add(std::size_t i, std::size_t j, Real v) {
	if (j > i) std::swap(i, j);
	At(i, j) += v;
}

bool BandedCholesky::Factor() {
	for (std::size_t i = 0; i < n_; i++) {
		const std::size_t first = i > bw_ ? i - bw_ : 0;
		for (std::size_t j = first; j <= i; j++) {
			// A(i, j) - sum over k < j of L(i, k) L(j, k), both within the band
			Real sum = At(i, j);
			const std::size_t k0 = std::max(first, j > bw_ ? j - bw_ : 0);
			for (std::size_t k = k0; k < j; k++)
				sum -= At(i, k) * At(j, k);
			if (j == i) {
				if (!(sum > 0))
					return false;
				At(i, i) = std::sqrt(sum);
			} else {
				At(i, j) = sum / At(j, j);
			}
		}
	}
	return true;
}

void BandedCholesky::Solve(Real* b) const {
	// L y = b
	for (std::size_t i = 0; i < n_; i++) {
		Real sum = b[i];
		for (std::size_t k = i > bw_ ? i - bw_ : 0; k < i; k++)
			sum -= At(i, k) * b[k];
		b[i] = sum / At(i, i);
	}
	// L^T x = y
	for (std::size_t i = n_; i-- > 0;) {
		Real sum = b[i];
		const std::size_t last = std::min(n_ - 1, i + bw_);
		for (std::size_t k = i + 1; k <= last; k++)
			sum -= At(k, i) * b[k];
		b[i] = sum / At(i, i);
	}
}

void BandedCholesky::Solve(Real* bx, Real* by, Real* bz) const {
	// Solve()'s loops, each L(i, k) loaded once for the three; row i of the
	// storage holds L(i, j) at (i + 1) bw + j (see At())
	const Real* a = a_.data();
	// L y = b
	for (std::size_t i = 0; i < n_; i++) {
		const Real* row = a + (i + 1) * bw_;
		Real sx = bx[i], sy = by[i], sz = bz[i];
		for (std::size_t k = i > bw_ ? i - bw_ : 0; k < i; k++) {
			const Real l = row[k];
			sx -= l * bx[k]; sy -= l * by[k]; sz -= l * bz[k];
		}
		const Real d = row[i];
		bx[i] = sx / d; by[i] = sy / d; bz[i] = sz / d;
	}
	// L^T x = y
	for (std::size_t i = n_; i-- > 0;) {
		Real sx = bx[i], sy = by[i], sz = bz[i];
		const std::size_t last = std::min(n_ - 1, i + bw_);
		for (std::size_t k = i + 1; k <= last; k++) {
			const Real l = a[(k + 1) * bw_ + i];
			sx -= l * bx[k]; sy -= l * by[k]; sz -= l * bz[k];
		}
		const Real d = a[(i + 1) * bw_ + i];
		bx[i] = sx / d; by[i] = sy / d; bz[i] = sz / d;
	}
}

}	// namespace opencloth
