// Last modified: 23 December 2026
// shaders/collision/hash.glsl: the GPU spatial hash (#76), with the hash of
// the CPU's opencloth::SpatialHash (broad_phase.h): space in cubic cells of
// side 'hash_cell', each cell hashed to one of 'hash_size' slots.
// hash_keys.frag writes each particle's (slot, particle) pair, the bitonic
// sort orders the pairs by slot, and LowerBound gives each slot's first pair
// (hash_starts): slot s's particles are the sorted pairs hash_start(s) to
// hash_start(s + 1) - 1. A slot can hold particles of several cells (the
// hash's collisions): a query keeps only those whose own cell is the one it
// looks in.
uniform float hash_cell;
uniform int hash_size;
uniform sampler2D hash_pairs, hash_starts;	// the sorted (slot, particle) pairs; each slot's first
uniform sampler2D hash_x;					// the positions it was built from (for a query: a particle's cell)

ivec3 hash_cell_of(vec3 p) { return ivec3(floor(p / hash_cell)); }
int hash_slot(ivec3 c) {
	uint h = (uint(c.x) * 92837111u) ^ (uint(c.y) * 689287499u) ^ (uint(c.z) * 283923481u);
	return int(h % uint(hash_size));
}
int hash_start(int slot) {
	int w = textureSize(hash_starts, 0).x;
	return int(texelFetch(hash_starts, ivec2(slot % w, slot / w), 0).r);
}
int hash_particle(int k) {		// the particle of sorted pair k
	int w = textureSize(hash_pairs, 0).x;
	return int(texelFetch(hash_pairs, ivec2(k % w, k / w), 0).g);
}
