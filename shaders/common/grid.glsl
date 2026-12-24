// Last modified: 24 December 2026
// shaders/common/grid.glsl: how the GPU cloth lies in its textures, included
// by the passes that read a particle's neighbours. Particle j * columns + i is
// at texel (i, j); 'grid' is (columns, rows of one layer), and a cloth of
// several grids (the three layers of contact scene 5) has them one above the
// other, so that texel rows from layer * grid.y on are that layer's.
uniform ivec2 grid;
// a particle's springs or constraints on the grid: (di, dj, kind), kind 0
// structural (the first 4), 1 shear (the next 4), 2 bending (the last 4); the
// strain limits take the first 8
const ivec3 kNeighbours[12] = ivec3[12](
	ivec3(1, 0, 0), ivec3(0, -1, 0), ivec3(-1, 0, 0), ivec3(0, 1, 0),
	ivec3(1, -1, 1), ivec3(-1, -1, 1), ivec3(-1, 1, 1), ivec3(1, 1, 1),
	ivec3(2, 0, 2), ivec3(0, -2, 2), ivec3(-2, 0, 2), ivec3(0, 2, 2));
// the texel rows of c's layer: (first, last + 1), found once per fragment
// (integer division is slow on GPUs; the neighbours' tests below have none)
ivec2 layer_rows(ivec2 c) { int first = (c.y / grid.y) * grid.y; return ivec2(first, first + grid.y); }
// whether texel n is not a neighbour on the grid of a texel whose layer's
// rows are 'rows': off its sides, or in another layer
bool off_layer(ivec2 rows, ivec2 n) { return n.x < 0 || n.x >= grid.x || n.y < rows.x || n.y >= rows.y; }
// texel n moved onto the layer of rows 'rows' (for one-sided differences at the border)
ivec2 on_layer(ivec2 rows, ivec2 n) { return ivec2(clamp(n.x, 0, grid.x - 1), clamp(n.y, rows.x, rows.y - 1)); }
