// Last modified: 24 December 2026
// shaders/collision/self_contacts.glsl: the cloth's own contacts (#76), as
// opencloth::SelfCollision gathers them on the CPU (core/src/ccd.cpp:
// Gather), for one particle at a time: a fragment writes only its own
// particle, so it finds every contact it is in and adds up its share.
//
// The cloth: grids of grid.x x grid.y particles one after another
// (common/grid.glsl), each quad split along alternating diagonals as
// MakeGrid's; its edges those of the triangles (MakeCollisionMesh: the
// quads' sides and one diagonal each). A contact (proximity.glsl, on the
// positions where the pairs are gathered, gather_tex; turned to the side
// the pair was on at the step's start, start_tex) is a vertex closer than
// 'thickness' to a triangle not its own, or an edge to an edge sharing no
// particle; the edges of a pair in the order of their particles. The
// particle meets them in three roles: as the vertex (the triangles whose
// boxes overlap its own), as a triangle's corner (the vertices whose boxes
// overlap its triangles') and as an edge's end (the edges whose boxes overlap
// its edges'), the others found through the box hash (collision/box_hash.glsl,
// opencloth::HashBroadPhase's broad phase), each pair once.
//
// The including shader defines (after including this)
//   void use(ivec4 i, vec4 w, vec3 n, float distance, float share);
// called for each contact the particle is in: i the four particles, w their
// weights, n the normal, distance the separation where gathered, share the
// particle's own weight (w at its place).
uniform sampler2D gather_tex, start_tex;
uniform float thickness;
void use(ivec4 i, vec4 w, vec3 n, float distance, float share);
#include "collision/cloth_mesh.glsl"
#include "collision/boxes.glsl"
#include "collision/box_hash.glsl"
#include "collision/proximity.glsl"

void vt(int v, ivec3 t, int p) {
	vec4 w;
	vec3 n;
	float distance;
	if (!vertex_triangle(particle(gather_tex, v), particle(gather_tex, t.x), particle(gather_tex, t.y), particle(gather_tex, t.z),
	                     particle(start_tex, v), particle(start_tex, t.x), particle(start_tex, t.y), particle(start_tex, t.z),
	                     thickness, w, n, distance)) return;
	ivec4 i = ivec4(v, t);
	use(i, w, n, distance, p == i.x ? w.x : p == i.y ? w.y : p == i.z ? w.z : w.w);
}
void ee(ivec2 a, ivec2 b, int p) {
	if (b.x < a.x || (b.x == a.x && b.y < a.y)) { ivec2 c = a; a = b; b = c; }		// in the order of their particles
	vec4 w;
	vec3 n;
	float distance;
	if (!edge_edge(particle(gather_tex, a.x), particle(gather_tex, a.y), particle(gather_tex, b.x), particle(gather_tex, b.y),
	               particle(start_tex, a.x), particle(start_tex, a.y), particle(start_tex, b.x), particle(start_tex, b.y),
	               thickness, w, n, distance)) return;
	ivec4 i = ivec4(a, b);
	use(i, w, n, distance, p == i.x ? w.x : p == i.y ? w.y : p == i.z ? w.z : w.w);
}

// every contact particle p is in
void contacts(int p) {
	// its own triangles and edges: those of the quads round it (whose first
	// corners are it and the three before it) that have it
	ivec3 tri[8];
	ivec2 edge[8];
	int triangles = 0, edges = 0;
	ivec2 g = ivec2(p % grid.x, p / grid.x);
	for (int dj = -1; dj <= 0; dj++)
		for (int di = -1; di <= 0; di++) {
			ivec2 o = g + ivec2(di, dj);
			if (o.x < 0 || o.y < 0 || o.y / grid.y != g.y / grid.y) continue;
			int k = o.y * grid.x + o.x;
			ivec3 t0, t1;
			if (quad(k, t0, t1)) {
				if (in3(t0, p)) tri[triangles++] = t0;
				if (in3(t1, p)) tri[triangles++] = t1;
			}
			ivec2 e[3];
			owned_edges(k, e);
			for (int m = 0; m < 3; m++)
				if (e[m].x == p || e[m].y == p) edge[edges++] = e[m];
		}
	// 1. p, the vertex, against the triangles whose boxes overlap its own
	Box bp = particle_box(p);
	ivec3 lo = hash_cell_of(bp.lo), hi = hash_cell_of(bp.hi);
	for (int z = lo.z; z <= hi.z; z++)
		for (int y = lo.y; y <= hi.y; y++)
			for (int x = lo.x; x <= hi.x; x++) {
				ivec3 cell = ivec3(x, y, z);
				ivec2 run = box_run(cell, 1);
				for (int s = run.x; s < run.y; s++) {
					int v = hash_particle(s);
					ivec3 t;
					triangle_of(v / 8, t);
					if (in3(t, p)) continue;
					Box bt = triangle_box(t);
					if (box_entry(bt, v % 8, cell) && box_pair(bp, bt, cell)) vt(p, t, p);
				}
			}
	// 2. p's own triangles against the vertices whose boxes overlap theirs
	for (int m = 0; m < triangles; m++) {
		Box bt = triangle_box(tri[m]);
		lo = hash_cell_of(bt.lo); hi = hash_cell_of(bt.hi);
		for (int z = lo.z; z <= hi.z; z++)
			for (int y = lo.y; y <= hi.y; y++)
				for (int x = lo.x; x <= hi.x; x++) {
					ivec3 cell = ivec3(x, y, z);
					ivec2 run = box_run(cell, 0);
					for (int s = run.x; s < run.y; s++) {
						int v = hash_particle(s), r = v / 8;
						if (in3(tri[m], r)) continue;
						Box br = particle_box(r);
						if (box_entry(br, v % 8, cell) && box_pair(bt, br, cell)) vt(r, tri[m], p);
					}
				}
	}
	// 3. p's own edges against the edges whose boxes overlap theirs
	for (int a = 0; a < edges; a++) {
		Box ba = edge_box(edge[a]);
		lo = hash_cell_of(ba.lo); hi = hash_cell_of(ba.hi);
		for (int z = lo.z; z <= hi.z; z++)
			for (int y = lo.y; y <= hi.y; y++)
				for (int x = lo.x; x <= hi.x; x++) {
					ivec3 cell = ivec3(x, y, z);
					ivec2 run = box_run(cell, 2);
					for (int s = run.x; s < run.y; s++) {
						int v = hash_particle(s);
						ivec2 b;
						edge_of(v / 8, b);
						if (shares(edge[a], b)) continue;
						Box bb = edge_box(b);
						if (box_entry(bb, v % 8, cell) && box_pair(ba, bb, cell)) ee(edge[a], b, p);
					}
				}
	}
}
