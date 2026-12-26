// Last modified: 26 December 2026
// shaders/common/lists.glsl: index lists (#81), for the GPU methods beyond
// the grid. A body's particle i is at texel (i % grid.x, i / grid.x) (no
// grid's neighbours to find by offsets); each of its lists is a "heads"
// texture, at its texel (first item, item count), and an "items" texture of
// every particle's items one after another, item k at texel
// (k % kItemsWidth, k / kItemsWidth), each a vec4 (an index, three numbers):
// demos/common/gpu_cloth.h's IndexLists, web/app/gpu_method.js's indexLists().
// A shader reads its particle's list, and nothing is ever added into another
// particle's texel: what a scatter would add, the receiver gathers.
const int kItemsWidth = 256;
ivec2 item_texel(int k) { return ivec2(k % kItemsWidth, k / kItemsWidth); }
ivec2 particle_texel(int i, int width) { return ivec2(i % width, i / width); }
