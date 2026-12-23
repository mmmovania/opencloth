// Last modified: 23 December 2026
// shaders/common/grid.glsl: how the GPU cloth lies in its textures, included
// by the passes that read a particle's neighbours. Particle j * columns + i is
// at texel (i, j); 'grid' is (columns, rows of one layer), and a cloth of
// several grids (the three layers of contact scene 5) has them one above the
// other, so that texel rows from layer * grid.y on are that layer's.
uniform ivec2 grid;
// whether texel n is not a neighbour on the grid of texel c: off its sides,
// or in another layer
bool off_grid(ivec2 c, ivec2 n) { return n.x < 0 || n.y < 0 || n.x >= grid.x || n.y / grid.y != c.y / grid.y; }
// texel n moved onto c's layer (for one-sided differences at the border)
ivec2 on_layer(ivec2 c, ivec2 n) {
	int first = (c.y / grid.y) * grid.y;
	return ivec2(clamp(n.x, 0, grid.x - 1), clamp(n.y, first, first + grid.y - 1));
}
