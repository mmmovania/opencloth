// Last modified: 24 December 2026
// opencloth/grid_triangles.h: the triangles of the GPU methods' grids, as
// MakeGrid makes them and the fragment shaders find them
// (shaders/common/triangles.glsl): grids of 'columns' x 'rows' particles one
// above the other (particle (i, j) of grid 'layer' at index
// (layer * rows + j) * columns + i), each quad split along alternating
// diagonals. Used by opencloth::GridSbd and opencloth::GridPd.
#pragma once

namespace opencloth {

// the quad of particle (i, j) (j within its grid) whose first corner has the
// column and row parities (pi, pj), its triangle t's corners in MakeGrid's
// order (collision/cloth_mesh.glsl's quad()); false if there is no such quad
// (corners then -1) or the triangle lacks the particle
inline bool GridGroupTriangle(int columns, int rows, int i, int j, int layer, int pi, int pj, int t, int corners[3]) {
	corners[0] = corners[1] = corners[2] = -1;
	const int qi = i % 2 == pi ? i : i - 1, qj = j % 2 == pj ? j : j - 1;
	if (qi < 0 || qj < 0 || qi + 1 >= columns || qj + 1 >= rows)
		return false;
	const int k = (layer * rows + qj) * columns + qi, i0 = k, i1 = k + 1, i2 = k + columns, i3 = i2 + 1;
	const int tri[2][3] = { { i0, i2, i1 }, { i1, i2, i3 } }, other[2][3] = { { i0, i2, i3 }, { i0, i3, i1 } };
	const int* c = (qi + qj) % 2 != 0 ? tri[t] : other[t];
	const int me = (layer * rows + j) * columns + i;
	for (int m = 0; m < 3; m++) corners[m] = c[m];
	return c[0] == me || c[1] == me || c[2] == me;
}

}	// namespace opencloth
