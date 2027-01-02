// Last modified: 2 January 2027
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
// 'reach' to a triangle not its own, or an edge to an edge sharing no
// particle; the edges of a pair in the order of their particles. The
// particle meets them in three roles: as the vertex (the triangles whose
// boxes overlap its own), as a triangle's corner (the vertices whose boxes
// overlap its triangles') and as an edge's end (the edges whose boxes overlap
// its edges'), the others found through the box hash (collision/box_hash.glsl,
// opencloth::HashBroadPhase's broad phase) or, with BVH defined, the linear
// BVH (collision/bvh.glsl, #40; opencloth::BvhBroadPhase's), each pair once.
//
// The search (contacts) runs once a substep, in self_gather.frag, which
// keeps each particle's contacts as codes (contact_code: the role, which of
// its own triangles or edges, the other primitive) in the LIST_LAYERS
// layers of a texture array (4 values a layer: the number, then up to
// 4 LIST_LAYERS - 1 codes: 31 with 8 layers, 15 in the web app's 4; a
// second search the next 4 LIST_LAYERS, for those with more: 63 and 31 in
// all); the passes after it (the pushes apart, the
// friction, the velocity sweeps) take them from there (gathered_contacts),
// each contact's proximity computed again from the same positions, so the
// same as the search found, in the same order: as the CPU gathers once and
// applies the gathered pairs. A particle with more searches again.
//
// The including shader defines (after including this)
//   void use(ivec4 i, vec4 w, vec3 n, float distance, float share);
// called for each contact the particle is in: i the four particles, w their
// weights, n the normal, distance the separation where gathered, share the
// particle's own weight (w at its place).
// A contact is a pair within 'reach' at gather_tex (the side from
// start_tex): the thickness for the position-based self-collision; twice it
// for the force-based methods' (gathered ahead, collision/self_velocity.frag).
// With evaluate_now (the force-based methods' sweeps) use() gets the pair
// where it is now instead (now_tex, the side from from_tex, any distance):
// the search found it, the gathered codes name it.
// (CONTACT_ENERGY, collision/ogc_energy.glsl: the includer's own textures
// under these names, the search left out: the lists alone)
#ifndef CONTACT_ENERGY
uniform sampler2D gather_tex, start_tex;
uniform sampler2D now_tex, from_tex;
#endif
// self_gather.frag's codes: the 2 LIST_LAYERS layers of a texture array,
// the search's first LIST_LAYERS (the number of contacts, then the first
// kListCodes codes), then (#91) the second search's (SECOND_LIST: the next
// kMoreCodes, for a particle with more). LIST_LAYERS: the outputs of a pass,
// 8 (63 codes in all); the web app's 4 (31), as WebGL2 promises only 4
// (its passes draw into textures, copied into the array's layers).
#ifndef LIST_LAYERS
#define LIST_LAYERS 8
#endif
uniform highp sampler2DArray lists;
vec4 list_layer(ivec2 c, int k) { return texelFetch(lists, ivec3(c, k), 0); }
int list_width() { return textureSize(lists, 0).x; }
const int kListCodes = 4 * LIST_LAYERS - 1, kMoreCodes = 4 * LIST_LAYERS;
uniform float thickness, reach;
uniform int evaluate_now;
bool searching = false;	// in contacts(): a pair is a contact if within reach where gathered
int contact_code = 0;	// the contact vt() or ee() is testing: (other * 8 + own) * 4 + role
void use(ivec4 i, vec4 w, vec3 n, float distance, float share);
#include "collision/cloth_mesh.glsl"
#ifndef CONTACT_ENERGY
// the boxes span where the pairs start and where they are gathered: the
// same textures (16 samplers at most in a WebGL2 fragment shader)
#define BOX_TEXTURES
#define box_a start_tex
#define box_b gather_tex
#include "collision/boxes.glsl"
#ifdef BVH
#include "collision/bvh.glsl"
#else
#include "collision/box_hash.glsl"
#endif
#endif
#include "collision/proximity.glsl"
// with CCD defined (#92, collision/self_ccd.frag): a contact is a pair that
// meets on its way from start_tex to gather_tex (collision/ccd.glsl), or
// ends there closer than the thickness
#ifdef CCD
#include "collision/ccd.glsl"
#endif
// the particle's own boxes as the search takes them: as they are, or as
// the includer defines OWN_BOX (self_bound.frag: grown by a query radius
// of the particle's own)
#ifndef OWN_BOX
#define OWN_BOX(b) (b)
#endif
// with OGC defined, Offset Geometric Contact's contact sets (#96,
// collision/ogc.glsl): a vertex only with the piece of a triangle whose
// block holds it, taken from the piece's owner triangle; two edges only by
// their insides; a particle with no weight in a contact not in it. The
// sweeps take a vertex's contact again on the same piece (ogc_evaluate),
// the piece found again where the pair was gathered.
#ifdef OGC
#include "collision/ogc.glsl"
#endif

// vertex v against triangle t (number tid), for particle p
void vt(int v, ivec3 t, int tid, int p) {
	vec4 w;
	vec3 n;
	float distance;
#ifdef CCD
	if (!vertex_triangle_ccd(particle(start_tex, v), particle(start_tex, t.x), particle(start_tex, t.y), particle(start_tex, t.z),
	                         particle(gather_tex, v), particle(gather_tex, t.x), particle(gather_tex, t.y), particle(gather_tex, t.z),
	                         thickness, w, n, distance)) return;
	ivec4 ci = ivec4(v, t);
	use(ci, w, n, distance, p == ci.x ? w.x : p == ci.y ? w.y : p == ci.z ? w.z : w.w);
	return;
#endif
#ifdef OGC
	bool at_gather = searching || evaluate_now == 0;
	if (!vertex_triangle(particle(gather_tex, v), particle(gather_tex, t.x), particle(gather_tex, t.y), particle(gather_tex, t.z),
	                     particle(start_tex, v), particle(start_tex, t.x), particle(start_tex, t.y), particle(start_tex, t.z),
	                     at_gather ? reach : 1e30, w, n, distance)) return;
	if (at_gather && !ogc_vertex_triangle(v, t, tid, w)) return;
	if (evaluate_now != 0) { vec4 w0 = w; vec3 n0 = n; ogc_evaluate(v, t, w0, n0, w, n, distance); }
	ivec4 i = ivec4(v, t);
	float share = p == i.x ? w.x : p == i.y ? w.y : p == i.z ? w.z : w.w;
	if (share != 0.0) use(i, w, n, distance, share);
#else
	if ((searching || evaluate_now == 0) &&
	    !vertex_triangle(particle(gather_tex, v), particle(gather_tex, t.x), particle(gather_tex, t.y), particle(gather_tex, t.z),
	                     particle(start_tex, v), particle(start_tex, t.x), particle(start_tex, t.y), particle(start_tex, t.z),
	                     reach, w, n, distance)) return;
	if (evaluate_now != 0 &&
	    !vertex_triangle(particle(now_tex, v), particle(now_tex, t.x), particle(now_tex, t.y), particle(now_tex, t.z),
	                     particle(from_tex, v), particle(from_tex, t.x), particle(from_tex, t.y), particle(from_tex, t.z),
	                     1e30, w, n, distance)) return;
	ivec4 i = ivec4(v, t);
	use(i, w, n, distance, p == i.x ? w.x : p == i.y ? w.y : p == i.z ? w.z : w.w);
#endif
}
#ifdef OGC
// OGC's two edges (opencloth::OgcEdgeEdge): both closest points w inside the
// edges; with ogc_edge_slack > 0 (#91, the in-solver contacts' search: the
// pairs that may become OGC's within the substep) also the lines' closest
// points within the slack of both edges (along each), or nearly parallel edges
uniform float ogc_edge_slack;
bool ogc_edges(ivec2 a, ivec2 b, vec4 w) {
	if (w.x != 0.0 && w.y != 0.0 && w.z != 0.0 && w.w != 0.0) return true;
	if (!(ogc_edge_slack > 0.0)) return false;
	vec3 p1 = particle(gather_tex, a.x), q1 = particle(gather_tex, b.x);
	vec3 d1 = particle(gather_tex, a.y) - p1, d2 = particle(gather_tex, b.y) - q1, r0 = p1 - q1;
	float a11 = dot(d1, d1), a22 = dot(d2, d2), a12 = dot(d1, d2), den = a11 * a22 - a12 * a12;
	if (den <= 1e-6 * a11 * a22) return true;
	float s = (a12 * dot(d2, r0) - a22 * dot(d1, r0)) / den, t = (a11 * dot(d2, r0) - a12 * dot(d1, r0)) / den;
	float m1 = ogc_edge_slack / sqrt(a11), m2 = ogc_edge_slack / sqrt(a22);
	return s >= -m1 && s <= 1.0 + m1 && t >= -m2 && t <= 1.0 + m2;
}
#endif
void ee(ivec2 a, ivec2 b, int p) {
	if (b.x < a.x || (b.x == a.x && b.y < a.y)) { ivec2 c = a; a = b; b = c; }		// in the order of their particles
	vec4 w;
	vec3 n;
	float distance;
#ifdef CCD
	if (!edge_edge_ccd(particle(start_tex, a.x), particle(start_tex, a.y), particle(start_tex, b.x), particle(start_tex, b.y),
	                   particle(gather_tex, a.x), particle(gather_tex, a.y), particle(gather_tex, b.x), particle(gather_tex, b.y),
	                   thickness, w, n, distance)) return;
	ivec4 ci = ivec4(a, b);
	use(ci, w, n, distance, p == ci.x ? w.x : p == ci.y ? w.y : p == ci.z ? w.z : w.w);
	return;
#endif
	if ((searching || evaluate_now == 0) &&
	    !edge_edge(particle(gather_tex, a.x), particle(gather_tex, a.y), particle(gather_tex, b.x), particle(gather_tex, b.y),
	               particle(start_tex, a.x), particle(start_tex, a.y), particle(start_tex, b.x), particle(start_tex, b.y),
	               reach, w, n, distance)) return;
#ifdef OGC
	if ((searching || evaluate_now == 0) && !ogc_edges(a, b, w)) return;		// a closest point at an end
#endif
	if (evaluate_now != 0 &&
	    !edge_edge(particle(now_tex, a.x), particle(now_tex, a.y), particle(now_tex, b.x), particle(now_tex, b.y),
	               particle(from_tex, a.x), particle(from_tex, a.y), particle(from_tex, b.x), particle(from_tex, b.y),
	               1e30, w, n, distance)) return;
	ivec4 i = ivec4(a, b);
	float share = p == i.x ? w.x : p == i.y ? w.y : p == i.z ? w.z : w.w;
#ifdef OGC
	if (share == 0.0) return;
#endif
	use(i, w, n, distance, share);
}

// particle p's own triangles and edges: those of the quads round it (whose
// first corners are it and the three before it) that have it
ivec3 own_tri[8];
int own_tri_id[8];		// their numbers (triangle_of's)
ivec2 own_edge[8];
int own_triangles = 0, own_edges = 0;
void own_primitives(int p) {
	own_triangles = own_edges = 0;
	ivec2 g = ivec2(p % grid.x, p / grid.x);
	for (int dj = -1; dj <= 0; dj++)
		for (int di = -1; di <= 0; di++) {
			ivec2 o = g + ivec2(di, dj);
			if (o.x < 0 || o.y < 0 || o.y / grid.y != g.y / grid.y) continue;
			int k = o.y * grid.x + o.x;
			ivec3 t0, t1;
			if (quad(k, t0, t1)) {
				if (in3(t0, p)) { own_tri_id[own_triangles] = 2 * k; own_tri[own_triangles++] = t0; }
				if (in3(t1, p)) { own_tri_id[own_triangles] = 2 * k + 1; own_tri[own_triangles++] = t1; }
			}
			ivec2 e[3];
			owned_edges(k, e);
			for (int m = 0; m < 3; m++)
				if (e[m].x == p || e[m].y == p) own_edge[own_edges++] = e[m];
		}
}

// the three roles, for a pair the broad phase found: (1) p, the vertex,
// against triangle 'id' (t); (2) p's own triangle m against vertex r; (3)
// p's own edge a against edge 'id' (eb)
void vertex_role(int p, int id, ivec3 t) { contact_code = (id * 8) * 4 + 1; vt(p, t, id, p); }
void triangle_role(int p, int r, int m) { contact_code = (r * 8 + m) * 4 + 2; vt(r, own_tri[m], own_tri_id[m], p); }
void edge_role(int p, int id, ivec2 eb, int a) { contact_code = (id * 8 + a) * 4 + 3; ee(own_edge[a], eb, p); }

#if defined(UNTANGLE)
// the untangling's search (#94, collision/untangle.frag): the edge-triangle
// pairs particle p is in, its edges against the triangles and its triangles
// against the edges whose boxes overlap (sharing no particle), each passed
// to crossing(edge, triangle, p) once
void crossing(ivec2 e, ivec3 t, int p);
#ifdef BVH
const int kBvhStack = 64;
void untangle_leaf(int p, int q, Box b, Box bt[8], Box be[8]) {
	int n = bvh_count / 6;
	if (q >= n && q < 3 * n) {
		ivec3 t;
		if (!triangle_of(q - n, t)) return;
		for (int a = 0; a < own_edges; a++)
			if (!in3(t, own_edge[a].x) && !in3(t, own_edge[a].y) && overlaps(be[a], b)) crossing(own_edge[a], t, p);
	} else if (q >= 3 * n) {
		ivec2 eb;
		if (!edge_of(q - 3 * n, eb)) return;
		for (int m = 0; m < own_triangles; m++)
			if (!in3(own_tri[m], eb.x) && !in3(own_tri[m], eb.y) && overlaps(bt[m], b)) crossing(eb, own_tri[m], p);
	}
}
void contacts(int p) {
	own_primitives(p);
	Box ring = particle_box(p), bt[8], be[8];
	for (int m = 0; m < own_triangles; m++) { bt[m] = triangle_box(own_tri[m]); ring = join(ring, bt[m]); }
	for (int a = 0; a < own_edges; a++) be[a] = edge_box(own_edge[a]);
	int stack[kBvhStack];
	int top = 0;
	if (bvh_count == 1) {
		Box b = bvh_leaf(0);
		if (overlaps(ring, b)) untangle_leaf(p, bvh_primitive(0), b, bt, be);
	} else if (overlaps(ring, bvh_node_box(0))) {
		stack[top++] = 0;
	}
	for (int visits = 0; top > 0 && visits < bvh_count; visits++) {
		ivec4 node = bvh_node(stack[--top]);
		for (int k = 0; k < 2; k++) {
			int child = k == 0 ? node.x : node.y;
			if (child < 0) {
				int s = -1 - child;
				Box b = bvh_leaf(s);
				if (overlaps(ring, b)) untangle_leaf(p, bvh_primitive(s), b, bt, be);
			} else if (top < kBvhStack && overlaps(ring, bvh_node_box(child))) {
				stack[top++] = child;
			}
		}
	}
}
#else
const int kMaxCells = 4;
void contacts(int p) {
	own_primitives(p);
	Box ring = particle_box(p), bt[8], be[8];
	for (int m = 0; m < own_triangles; m++) { bt[m] = triangle_box(own_tri[m]); ring = join(ring, bt[m]); }
	for (int a = 0; a < own_edges; a++) be[a] = edge_box(own_edge[a]);
	ivec3 lo = hash_cell_of(ring.lo), hi = min(hash_cell_of(ring.hi), hash_cell_of(ring.lo) + (kMaxCells - 1));
	for (int z = lo.z; z <= hi.z; z++)
		for (int y = lo.y; y <= hi.y; y++)
			for (int x = lo.x; x <= hi.x; x++) {
				ivec3 cell = ivec3(x, y, z);
				// its edges against the triangles
				ivec2 run = box_run(cell, 1);
				for (int s = run.x; s < run.y; s++) {
					int v = hash_particle(s), id = v / 8;
					ivec3 t;
					triangle_of(id, t);
					Box b = triangle_box(t);
					if (!box_entry(b, v % 8, cell)) continue;
					for (int a = 0; a < own_edges; a++)
						if (!in3(t, own_edge[a].x) && !in3(t, own_edge[a].y) && box_pair(be[a], b, cell)) crossing(own_edge[a], t, p);
				}
				// its triangles against the edges
				run = box_run(cell, 2);
				for (int s = run.x; s < run.y; s++) {
					int v = hash_particle(s), id = v / 8;
					ivec2 eb;
					edge_of(id, eb);
					Box b = edge_box(eb);
					if (!box_entry(b, v % 8, cell)) continue;
					for (int m = 0; m < own_triangles; m++)
						if (!in3(own_tri[m], eb.x) && !in3(own_tri[m], eb.y) && box_pair(bt[m], b, cell)) crossing(eb, own_tri[m], p);
				}
			}
}
#endif
#elif defined(CONTACT_ENERGY)
void contacts(int p) {}		// no search: a particle with more contacts than the lists hold keeps the first
#elif defined(BVH)
// the search through the BVH (#40, collision/bvh.glsl): one walk down the
// tree with the box round p's own triangles (its own box and its edges' are
// inside it), a stack of nodes still to look into; at each leaf whose box
// overlaps it, the primitive (collision/boxes.glsl's numbering): a vertex
// against p's triangles whose boxes overlap its own, a triangle against p,
// the vertex, if their boxes overlap, an edge against p's edges whose boxes
// overlap its own. Each leaf is reached once, so each pair once, with no
// test such as the hash's box_pair. A stack fuller than kBvhStack (a tree
// deeper than any Morton code gives) skips the subtree.
const int kBvhStack = 64;
void bvh_leaf_pairs(int p, int q, Box b, Box bp, Box bt[8], Box be[8]) {
	int n = bvh_count / 6;
	if (q < n) {
		for (int m = 0; m < own_triangles; m++)
			if (!in3(own_tri[m], q) && overlaps(bt[m], b)) triangle_role(p, q, m);
	} else if (q < 3 * n) {
		ivec3 t;
		if (overlaps(bp, b) && triangle_of(q - n, t) && !in3(t, p)) vertex_role(p, q - n, t);
	} else {
		ivec2 eb;
		if (!edge_of(q - 3 * n, eb)) return;
		for (int a = 0; a < own_edges; a++)
			if (!shares(own_edge[a], eb) && overlaps(be[a], b)) edge_role(p, q - 3 * n, eb, a);
	}
}
void contacts(int p) {
	searching = true;
	own_primitives(p);
	Box bp = OWN_BOX(particle_box(p)), ring = bp, bt[8], be[8];
	for (int m = 0; m < own_triangles; m++) { bt[m] = OWN_BOX(triangle_box(own_tri[m])); ring = join(ring, bt[m]); }
	for (int a = 0; a < own_edges; a++) be[a] = OWN_BOX(edge_box(own_edge[a]));
	int stack[kBvhStack];
	int top = 0;
	if (bvh_count == 1) {
		Box b = bvh_leaf(0);
		if (overlaps(ring, b)) bvh_leaf_pairs(p, bvh_primitive(0), b, bp, bt, be);
	} else if (overlaps(ring, bvh_node_box(0))) {
		stack[top++] = 0;
	}
	// at most every internal node once (a tree read before it was built, as
	// when the programs are first drawn to compile them, could send the walk
	// round in a loop for ever: a hang, a lost device)
	for (int visits = 0; top > 0 && visits < bvh_count; visits++) {
		ivec4 node = bvh_node(stack[--top]);
		for (int k = 0; k < 2; k++) {
			int child = k == 0 ? node.x : node.y;
			if (child < 0) {
				int s = -1 - child;
				Box b = bvh_leaf(s);
				if (overlaps(ring, b)) bvh_leaf_pairs(p, bvh_primitive(s), b, bp, bt, be);
			} else if (top < kBvhStack && overlaps(ring, bvh_node_box(child))) {
				stack[top++] = child;
			}
		}
	}
	searching = false;
}
#else
// the search: every contact particle p is in, through the box hash. One
// scan of the cells its own triangles' boxes overlap (its own box and its
// edges' are inside them): there, (1) p, the vertex, against the
// triangles whose boxes overlap its own, (2) its triangles against the
// vertices whose boxes overlap theirs, (3) its edges against the edges
// whose boxes overlap theirs; each pair in one cell (box_pair)
const int kMaxCells = 4;
void contacts(int p) {
	searching = true;
	own_primitives(p);
	Box bp = OWN_BOX(particle_box(p)), ring = bp, bt[8], be[8];
	for (int m = 0; m < own_triangles; m++) { bt[m] = OWN_BOX(triangle_box(own_tri[m])); ring = join(ring, bt[m]); }
	for (int a = 0; a < own_edges; a++) be[a] = OWN_BOX(edge_box(own_edge[a]));
	ivec3 lo = hash_cell_of(ring.lo), hi = hash_cell_of(ring.hi), plo = hash_cell_of(bp.lo), phi = hash_cell_of(bp.hi);
	// at most kMaxCells a side: the cell is as wide as the widest box, so the
	// ring of a particle's triangles spans 3 at most; a particle far faster
	// than the cell allows (an unstable step) loses its contacts beyond, and
	// the pass cannot loop over millions of cells (a hang, a lost device)
	hi = min(hi, lo + (kMaxCells - 1));
	for (int z = lo.z; z <= hi.z; z++)
		for (int y = lo.y; y <= hi.y; y++)
			for (int x = lo.x; x <= hi.x; x++) {
				ivec3 cell = ivec3(x, y, z);
				// 1. p, the vertex, against the triangles (only in its own box's cells)
				if (all(greaterThanEqual(cell, plo)) && all(lessThanEqual(cell, phi))) {
					ivec2 run = box_run(cell, 1);
					for (int s = run.x; s < run.y; s++) {
						int v = hash_particle(s), id = v / 8;
						ivec3 t;
						triangle_of(id, t);
						if (in3(t, p)) continue;
						Box b = triangle_box(t);
						if (!box_entry(b, v % 8, cell) || !box_pair(bp, b, cell)) continue;
						vertex_role(p, id, t);
					}
				}
				// 2. its triangles against the vertices
				ivec2 run = box_run(cell, 0);
				for (int s = run.x; s < run.y; s++) {
					int v = hash_particle(s), r = v / 8;
					Box b = particle_box(r);
					if (!box_entry(b, v % 8, cell)) continue;
					for (int m = 0; m < own_triangles; m++) {
						if (in3(own_tri[m], r) || !box_pair(bt[m], b, cell)) continue;
						triangle_role(p, r, m);
					}
				}
				// 3. its edges against the edges
				run = box_run(cell, 2);
				for (int s = run.x; s < run.y; s++) {
					int v = hash_particle(s), id = v / 8;
					ivec2 eb;
					edge_of(id, eb);
					Box b = edge_box(eb);
					if (!box_entry(b, v % 8, cell)) continue;
					for (int a = 0; a < own_edges; a++) {
						if (shares(own_edge[a], eb) || !box_pair(be[a], b, cell)) continue;
						edge_role(p, id, eb, a);
					}
				}
			}
	searching = false;
}
#endif

// the contacts self_gather.frag kept for particle p (its texel in the
// layers of 'lists': the number, then the codes; past kListCodes the second
// search's, from layer LIST_LAYERS), each tested again as the search did;
// more than both hold: the search again
void gathered_contacts(int p) {
	int w = list_width();
	ivec2 c = ivec2(p % w, p / w);
	vec4 layer = list_layer(c, 0);
	int count = int(layer.x);
#ifdef CONTACT_ENERGY
	count = min(count, kListCodes + kMoreCodes);
#else
	if (count > kListCodes + kMoreCodes) { contacts(p); return; }
#endif
	own_primitives(p);
	for (int k = 1; k <= count; k++) {
		if (k % 4 == 0) layer = list_layer(c, k / 4);		// the second list's go on from layer LIST_LAYERS
		int m = k % 4;
		int code = int(m == 0 ? layer.x : m == 1 ? layer.y : m == 2 ? layer.z : layer.w);
		int role = code % 4, own = (code / 4) % 8, other = code / 32;
		if (role == 1) { ivec3 t; triangle_of(other, t); vt(p, t, other, p); }
		else if (role == 2) vt(other, own_tri[own], own_tri_id[own], p);
		else { ivec2 eb; edge_of(other, eb); ee(own_edge[own], eb, p); }
	}
}
