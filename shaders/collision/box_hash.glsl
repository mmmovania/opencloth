// Last modified: 24 December 2026
// shaders/collision/box_hash.glsl: the self-collision's broad phase on the
// GPU (#76), opencloth::HashBroadPhase's: each primitive (the vertices, the
// triangles and the edges, kinds 0, 1 and 2) entered into every cell of
// side hash_cell its box overlaps (collision/boxes.glsl; at most 2 x 2 x 2:
// the cell is as wide as the widest box), as a pair (key, value) with key
// slot * 3 + kind (slot: collision/hash.glsl's hash of the cell) and value
// primitive * 8 + corner (which of the 8 cells from its box's lowest), sorted
// by key, each key's first in hash_starts (box_keys.frag, the bitonic sort,
// LowerBound). A query visits the cells its box overlaps and, in each, the
// primitives of a kind entered there (box_run): those entered from another
// cell of the same slot are skipped (box_entry), and a pair of boxes that
// share several cells is taken only in the cell of the lowest corner of
// their overlap (box_pair), so each pair once, as the CPU's stamps do.
#include "collision/hash.glsl"
int box_key(ivec3 cell, int kind) { return hash_slot(cell) * 3 + kind; }
ivec3 box_corner(int corner) { return ivec3(corner & 1, (corner >> 1) & 1, (corner >> 2) & 1); }
// sorted entries first to last + 1 of the primitives of 'kind' in 'cell''s slot
ivec2 box_run(ivec3 cell, int kind) { int key = box_key(cell, kind); return ivec2(hash_start(key), hash_start(key + 1)); }
// whether the entry (corner) of a primitive with box b was entered from 'cell'
bool box_entry(Box b, int corner, ivec3 cell) { return hash_cell_of(b.lo) + box_corner(corner) == cell; }
// whether boxes a and b overlap and 'cell' is where the pair is taken
bool box_pair(Box a, Box b, ivec3 cell) { return overlaps(a, b) && hash_cell_of(max(a.lo, b.lo)) == cell; }
