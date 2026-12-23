// Last modified: 23 December 2026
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
// particle meets them in three roles: as the vertex (the triangles of the
// quads whose first corner is near), as a triangle's corner (the vertices
// near its own triangles) and as an edge's end (the edges near its own
// edges, each owned by its first particle), the others found through the
// spatial hash (collision/hash.glsl) in the 27 cells round it.
//
// The including shader defines (after including this)
//   void use(ivec4 i, vec4 w, vec3 n, float distance, float share);
// called for each contact the particle is in: i the four particles, w their
// weights, n the normal, distance the separation where gathered, share the
// particle's own weight (w at its place).
uniform sampler2D gather_tex, start_tex;
uniform float thickness;
void use(ivec4 i, vec4 w, vec3 n, float distance, float share);
#include "common/grid.glsl"
#include "collision/hash.glsl"
#include "collision/proximity.glsl"

vec3 particle(sampler2D t, int k) { int w = textureSize(t, 0).x; return texelFetch(t, ivec2(k % w, k / w), 0).xyz; }

// the two triangles of the quad whose first corner is k (false: k on its
// grid's last column or row), the corners in MakeGrid's order
bool quad(int k, out ivec3 t0, out ivec3 t1) {
	int i = k % grid.x, local = (k / grid.x) % grid.y;
	t0 = t1 = ivec3(0);
	if (i + 1 >= grid.x || local + 1 >= grid.y) return false;
	int i0 = k, i1 = k + 1, i2 = k + grid.x, i3 = i2 + 1;
	if ((i + local) % 2 != 0) { t0 = ivec3(i0, i2, i1); t1 = ivec3(i1, i2, i3); }
	else { t0 = ivec3(i0, i2, i3); t1 = ivec3(i0, i3, i1); }
	return true;
}
// the edges particle k owns (each edge by its first particle): along its
// row, along its column, its quad's diagonal; (-1, -1) where there is none
void owned_edges(int k, out ivec2 e[3]) {
	int i = k % grid.x, local = (k / grid.x) % grid.y;
	bool right = i + 1 < grid.x, up = local + 1 < grid.y;
	e[0] = right ? ivec2(k, k + 1) : ivec2(-1);
	e[1] = up ? ivec2(k, k + grid.x) : ivec2(-1);
	e[2] = !(right && up) ? ivec2(-1) : (i + local) % 2 != 0 ? ivec2(k + 1, k + grid.x) : ivec2(k, k + grid.x + 1);
}
bool in3(ivec3 t, int k) { return t.x == k || t.y == k || t.z == k; }
bool shares(ivec2 a, ivec2 b) { return a.x == b.x || a.x == b.y || a.y == b.x || a.y == b.y; }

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
	ivec3 home = hash_cell_of(particle(hash_x, p));
	for (int dz = -1; dz <= 1; dz++)
		for (int dy = -1; dy <= 1; dy++)
			for (int dx = -1; dx <= 1; dx++) {
				ivec3 cell = home + ivec3(dx, dy, dz);
				int slot = hash_slot(cell), last = hash_start(slot + 1);
				for (int s = hash_start(slot); s < last; s++) {
					int r = hash_particle(s);
					if (hash_cell_of(particle(hash_x, r)) != cell) continue;	// another cell in the slot
					// 1. p, the vertex, against the triangles of r's quad
					ivec3 t0, t1;
					if (quad(r, t0, t1)) {
						if (!in3(t0, p)) vt(p, t0, p);
						if (!in3(t1, p)) vt(p, t1, p);
					}
					// 2. r, the vertex, against p's own triangles
					for (int m = 0; m < triangles; m++)
						if (!in3(tri[m], r)) vt(r, tri[m], p);
					// 3. p's own edges against the edges r owns
					ivec2 e[3];
					owned_edges(r, e);
					for (int a = 0; a < edges; a++)
						for (int b = 0; b < 3; b++)
							if (e[b].x >= 0 && !shares(edge[a], e[b])) ee(edge[a], e[b], p);
				}
			}
}
