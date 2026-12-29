// Last modified: 29 December 2026
// opencloth/block_sparse.h: a sparse symmetric matrix of 3 x 3 blocks, one
// row of blocks per particle, and block-Jacobi preconditioned conjugate
// gradients on it: the implicit solve of opencloth::CorotatedFem (#57) and
// opencloth::MeshlessCloth (#90).
//
// Row i holds blocks start[i] .. start[i + 1] - 1, in increasing column
// col[k]; diag[i] is its diagonal block. The pattern is built once from each
// row's columns; a solver fills the values (or keeps several arrays of values
// over the same pattern, as CorotatedFem's K' and A).
#pragma once

#include "opencloth/vec3.h"

#include <cstdint>
#include <functional>
#include <set>
#include <vector>

namespace opencloth {

struct BlockPattern {
	std::vector<std::uint32_t> start, col, diag;

	// the pattern of rows whose columns are 'cols' (each row's own column is added)
	void Build(std::vector<std::set<std::uint32_t>> cols);
	// the place of block (i, j), which must be in the pattern
	std::uint32_t Slot(std::uint32_t i, std::uint32_t j) const;
	std::size_t Rows() const { return diag.size(); }
	std::size_t Blocks() const { return col.size(); }
	// y = A x over the free rows (inv_mass > 0); 0 in the others
	void Multiply(const std::vector<Mat3>& a, const std::vector<Real>& inv_mass, const std::vector<Vec3>& x, std::vector<Vec3>& y) const;
};

// what a solver adds to A without a place in its pattern (#96: the
// self-contacts' blocks, between particles the pattern does not join):
// 'add' does y += (its part) x over the free rows, 'diag' its diagonal blocks
// (for the preconditioner; empty: none)
struct BlockExtra {
	std::vector<Mat3> diag;
	std::function<void(const std::vector<Vec3>& x, std::vector<Vec3>& y)> add;
};

// the scratch vectors of BlockJacobiPcg, kept between solves
struct PcgScratch {
	std::vector<Vec3> r, z, d, q;
	std::vector<Mat3> pre;
};

// Solves A x = b for the free rows (inv_mass > 0; the others stay 0) with
// conjugate gradients preconditioned by the inverses of A's diagonal blocks,
// from x, until |r| <= tolerance |b| or max_iterations. Returns the iterations.
// With 'extra', A is the pattern's blocks plus extra's.
int BlockJacobiPcg(const BlockPattern& pattern, const std::vector<Mat3>& a, const std::vector<Real>& inv_mass,
                   const std::vector<Vec3>& b, std::vector<Vec3>& x, Real tolerance, int max_iterations, PcgScratch& s,
                   const BlockExtra* extra = nullptr);

}	// namespace opencloth
