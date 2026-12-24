// Last modified: 24 December 2026
// opencloth/grid_triangles.h: the triangles of the GPU methods' grids, as
// MakeGrid makes them and the fragment shaders find them
// (shaders/common/triangles.glsl): grids of 'columns' x 'rows' particles one
// above the other (particle (i, j) of grid 'layer' at index
// (layer * rows + j) * columns + i), each quad split along alternating
// diagonals. Used by opencloth::GridSbd, opencloth::GridPd and
// opencloth::GridVbd.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/energy.h"		// MakeTriangleRest

#include <vector>

namespace opencloth {

// the quad of particle (i, j) (j within its grid) whose first corner has the
// column and row parities (pi, pj), its triangle t's corners in MakeGrid's
// order (collision/cloth_mesh.glsl's quad()), and 'first' (if given) the
// quad's first corner (where the methods keep its data); false if there is no
// such quad (corners then -1) or the triangle lacks the particle
inline bool GridGroupTriangle(int columns, int rows, int i, int j, int layer, int pi, int pj, int t, int corners[3], int* first = nullptr) {
	corners[0] = corners[1] = corners[2] = -1;
	const int qi = i % 2 == pi ? i : i - 1, qj = j % 2 == pj ? j : j - 1;
	if (qi < 0 || qj < 0 || qi + 1 >= columns || qj + 1 >= rows)
		return false;
	const int k = (layer * rows + qj) * columns + qi, i0 = k, i1 = k + 1, i2 = k + columns, i3 = i2 + 1;
	if (first) *first = k;
	const int tri[2][3] = { { i0, i2, i1 }, { i1, i2, i3 } }, other[2][3] = { { i0, i2, i3 }, { i0, i3, i1 } };
	const int* c = (qi + qj) % 2 != 0 ? tri[t] : other[t];
	const int me = (layer * rows + j) * columns + i;
	for (int m = 0; m < 3; m++) corners[m] = c[m];
	return c[0] == me || c[1] == me || c[2] == me;
}

// each quad's two triangles' rest shape (MakeTriangleRest, from the
// positions), at the quad's first corner k: dm[8 k + 4 t ..] its triangle t's
// Dm^-1 ([0][0], [0][1], [1][0], [1][1]), area[2 k + t] its area; 0 where
// there is none or it is degenerate. GPU PD's and GPU VBD's textures.
inline void GridTriangleRests(const ParticleData& p, int columns, int rows, int layers, std::vector<Real>& dm, std::vector<Real>& area) {
	dm.assign(8 * p.size(), 0);
	area.assign(2 * p.size(), 0);
	auto pos = [&p](int i) { return Vec3(p.x[std::size_t(i)], p.y[std::size_t(i)], p.z[std::size_t(i)]); };
	for (int layer = 0; layer < layers; layer++)
		for (int j = 0; j + 1 < rows; j++)
			for (int i = 0; i + 1 < columns; i++)
				for (int t = 0; t < 2; t++) {
					int c[3];
					GridGroupTriangle(columns, rows, i, j, layer, i % 2, j % 2, t, c);		// the quad's triangle t
					TriangleRest rest;
					if (!MakeTriangleRest(pos(c[0]), pos(c[1]), pos(c[2]), rest))
						continue;
					const std::size_t k = std::size_t((layer * rows + j) * columns + i);
					Real* d = &dm[8 * k + 4 * std::size_t(t)];
					d[0] = rest.dm_inv[0][0]; d[1] = rest.dm_inv[0][1]; d[2] = rest.dm_inv[1][0]; d[3] = rest.dm_inv[1][1];
					area[2 * k + std::size_t(t)] = rest.area;
				}
}

}	// namespace opencloth
