// Last modified: 17 December 2026
// opencloth/tet_mesh.h: volumetric (soft) bodies made of tetrahedra (#56).
// A body is a Cloth with tetrahedra (Cloth::tets): its surface in
// 'triangles', facing outwards, and the tetrahedra's edges in 'edges', so
// that collision, picking, drawing, springs and distance constraints work on
// it as on a cloth. The finite element methods (#57, #58) use the tetrahedra.
//
//   MakeTetBlock()     a box of nx x ny x nz cubes, five tetrahedra each, as
//                      the 0.1 demo OpenCloth_CoRotated_Linear_FEM builds it
//   TetSurface()       the faces that belong to one tetrahedron only
//   TetVolume(), TotalVolume(), SetMassesFromDensity()
#pragma once

#include "opencloth/cloth.h"

#include <cstdint>
#include <vector>

namespace opencloth {

// A box of nx x ny x nz cubes (x, y, z), cell[0] x cell[1] x cell[2] metres
// each, its corner (0, 0, 0) at 'origin'. Particle (i, j, k), i along x, j
// along z and k along y, has index (i (nz + 1) + j) (ny + 1) + k: the order of
// the 0.1 demo, so that its results can be compared. Each cube becomes five
// tetrahedra, split one way or the other by the parity of i + j + k so that
// neighbouring cubes share their faces' diagonals. The defaults are the 0.1
// demo's block: 10 x 3 x 3 cubes of 10 cm, from (0, 0.5, -0.15).
struct TetBlockDesc {
	int nx = 10, ny = 3, nz = 3;
	Real cell[3] = { Real(0.1), Real(0.1), Real(0.1) };
	Real origin[3] = { Real(0.0), Real(0.5), -Real(0.15) };
	Real density = Real(1000.0);		// kg/m^3, for the lumped masses
};

// the box: positions, zero velocities, the tetrahedra (positive volume), the
// surface (outwards), the tetrahedra's edges (EdgeKind::Structural, rest
// lengths from the positions) and lumped masses; nothing pinned
Cloth MakeTetBlock(const TetBlockDesc& desc);

// index of particle (i, j, k) of a block (i along x, j along z, k along y)
inline std::uint32_t TetBlockIndex(const TetBlockDesc& d, int i, int j, int k) {
	return std::uint32_t((i * (d.nz + 1) + j) * (d.ny + 1) + k);
}

// The faces that belong to only one tetrahedron, three indices each, ordered
// so that their normals (x1 - x0) x (x2 - x0) point out of the body (the
// tetrahedra must have positive volume). Faces in order of first appearance.
std::vector<std::uint32_t> TetSurface(const std::vector<std::uint32_t>& tets);
// the unique edges of the tetrahedra, as (lower, higher) index pairs
std::vector<std::uint32_t> TetEdges(const std::vector<std::uint32_t>& tets);

// the signed volume of tetrahedron t at the current positions (positive when
// not inverted)
Real TetVolume(const ParticleData& p, const std::vector<std::uint32_t>& tets, std::size_t t);
Real TotalVolume(const Cloth& body);
// lumped masses: each tetrahedron gives a quarter of density x its volume to
// each corner. Pinned particles keep inverse mass 0.
void SetMassesFromDensity(Cloth& body, Real density);

}	// namespace opencloth
