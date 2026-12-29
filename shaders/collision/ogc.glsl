// Last modified: 29 December 2026
// shaders/collision/ogc.glsl: Offset Geometric Contact's contact sets (#96;
// Chen, Hsu, Liu, Macklin, Yang and Yuksel, SIGGRAPH 2025), as
// opencloth/ogc.h has them on the CPU, for the GPU cloth's grids
// (cloth_mesh.glsl): a vertex in contact with the piece of a triangle
// closest to it (a corner, an edge or the inside) only if it is inside the
// piece's block (Eqs. 8 to 10), and only from the piece's owner, the lowest
// numbered triangle it is in (triangle_of's numbering: quad k's 2k and
// 2k + 1), so that each particle of a pair tells on its own, with no other
// fragment, which triangle's contact it is. Included by self_contacts.glsl
// with OGC defined, after proximity.glsl; the positions those the pairs are
// gathered at (gather_tex).

// The grid's topology by arithmetic (#91; no triangle walk, no lists): quad
// (i, j) (its first corner k = particle (i, j), j within its grid) has the
// diagonal (i, j)-(i+1, j+1) when i + j is even, (i+1, j)-(i, j+1) when odd
// (cloth_mesh.glsl's quad()), its triangles numbered 2k and 2k + 1. So a
// corner with i + j even has all 8 neighbours (the 4 sides', the 4 quads'
// diagonals, where the quads are), one with i + j odd the 4 sides' only.
ivec2 grid_place(int u) { return ivec2(u % grid.x, (u / grid.x) % grid.y); }
bool has_quad(int i, int j) { return i >= 0 && j >= 0 && i + 1 < grid.x && j + 1 < grid.y; }
// the lowest numbered triangle corner u is in: of the quads round it, the
// lowest numbered one's first triangle with u
int vertex_owner(int u) {
	ivec2 g = grid_place(u);
	int odd = (g.x + g.y) % 2;
	if (has_quad(g.x - 1, g.y - 1)) return 2 * (u - grid.x - 1) + odd;		// u its last corner: t0 holds it when even, t1 when odd
	if (has_quad(g.x, g.y - 1)) return 2 * (u - grid.x);					// u its third corner: t0 either way
	if (has_quad(g.x - 1, g.y)) return 2 * (u - 1) + odd;					// u its second corner
	return 2 * u;															// u its first corner
}
// corner u's neighbour m (0 to 7: the sides' 4, then the quads' diagonals);
// false if it has none
bool vertex_neighbour(int u, int m, out int v) {
	ivec2 g = grid_place(u);
	v = -1;
	if (m == 0 && g.x > 0) v = u - 1;
	else if (m == 1 && g.x + 1 < grid.x) v = u + 1;
	else if (m == 2 && g.y > 0) v = u - grid.x;
	else if (m == 3 && g.y + 1 < grid.y) v = u + grid.x;
	else if (m >= 4 && (g.x + g.y) % 2 == 0) {
		if (m == 4 && has_quad(g.x, g.y)) v = u + grid.x + 1;
		else if (m == 5 && has_quad(g.x - 1, g.y)) v = u + grid.x - 1;
		else if (m == 6 && has_quad(g.x, g.y - 1)) v = u - grid.x + 1;
		else if (m == 7 && has_quad(g.x - 1, g.y - 1)) v = u - grid.x - 1;
	}
	return v >= 0;
}
// whether x is in corner u's block (Eq. 8): (x - x_u) . (x_u - x_u') >= 0
// for every neighbour u' (stops at the first that fails)
bool in_vertex_block(int u, vec3 x) {
	vec3 xu = particle(gather_tex, u), d = x - xu;
	for (int m = 0; m < 8; m++) {
		int v;
		if (vertex_neighbour(u, m, v) && dot(d, xu - particle(gather_tex, v)) < 0.0) return false;
	}
	return true;
}
// edge (a, b)'s owner (its lowest numbered triangle) and the far corner of
// each of its triangles (-1: none), by its kind: along a row, along a
// column, or a quad's diagonal
void edge_triangles(int a, int b, out int owner, out int far0, out int far1) {
	int lo = min(a, b), hi = max(a, b);
	ivec2 g = grid_place(lo);
	int odd = (g.x + g.y) % 2;
	far0 = far1 = -1;
	owner = 1 << 30;
	if (hi - lo == 1) {						// along a row: the quads below and above
		if (has_quad(g.x, g.y - 1)) { int k = lo - grid.x; owner = 2 * k + 1 - odd; far0 = odd == 0 ? k + 1 : k; }
		if (has_quad(g.x, g.y)) { owner = min(owner, 2 * lo + 1 - odd); far1 = odd != 0 ? lo + grid.x : lo + grid.x + 1; }
	} else if (hi - lo == grid.x) {			// along a column: the quads left and right
		if (has_quad(g.x - 1, g.y)) { int k = lo - 1; owner = 2 * k + 1; far0 = odd == 0 ? k + grid.x : k; }
		if (has_quad(g.x, g.y)) { owner = min(owner, 2 * lo); far1 = odd != 0 ? lo + 1 : lo + grid.x + 1; }
	} else if (hi - lo == grid.x + 1) {		// quad lo's diagonal (i + j even)
		owner = 2 * lo; far0 = lo + grid.x; far1 = lo + 1;
	} else {								// quad lo - 1's diagonal (i + j odd)
		int k = lo - 1;
		owner = 2 * k; far0 = k; far1 = k + grid.x + 1;
	}
}
// whether x is in edge (a, b)'s block (Eq. 9; its foot inside the edge
// given): (x - foot) . (foot - x_o) >= 0 for the far corner o of each of
// its triangles
bool in_edge_block(vec3 x, vec3 foot, int far0, int far1) {
	if (far0 >= 0 && dot(x - foot, foot - particle(gather_tex, far0)) < 0.0) return false;
	if (far1 >= 0 && dot(x - foot, foot - particle(gather_tex, far1)) < 0.0) return false;
	return true;
}
// vertex v against triangle t (number tid), found within reach at gather_tex
// with the weights w (vertex_triangle's: 1, then minus the corners'):
// whether OGC has the contact (opencloth::OgcVertexTriangle)
bool ogc_vertex_triangle(int v, ivec3 t, int tid, vec4 w) {
	int piece[3];
	int count = 0;
	if (w.y != 0.0) piece[count++] = t.x;
	if (w.z != 0.0) piece[count++] = t.y;
	if (w.w != 0.0) piece[count++] = t.z;
	// the owner first (arithmetic), then the block (texture reads)
	if (count == 1) return vertex_owner(piece[0]) == tid && in_vertex_block(piece[0], particle(gather_tex, v));
	if (count == 2) {
		int owner, far0, far1;
		edge_triangles(piece[0], piece[1], owner, far0, far1);
		if (owner != tid) return false;
		vec3 foot = -(w.y * particle(gather_tex, t.x) + w.z * particle(gather_tex, t.y) + w.w * particle(gather_tex, t.z));
		return in_edge_block(particle(gather_tex, v), foot, far0, far1);
	}
	return true;		// the inside: its own block
}
// the contact (vertex v, triangle t, the piece in w0's corners, its normal
// there n0) where it is now (now_tex; the side from from_tex if they touch),
// on the same piece (opencloth::OgcEvaluate)
void ogc_evaluate(int v, ivec3 t, vec4 w0, vec3 n0, out vec4 w, out vec3 n, out float distance) {
	vec3 xp = particle(now_tex, v), a = particle(now_tex, t.x), b = particle(now_tex, t.y), c = particle(now_tex, t.z);
	int count = (w0.y != 0.0 ? 1 : 0) + (w0.z != 0.0 ? 1 : 0) + (w0.w != 0.0 ? 1 : 0);
	if (count == 3) {
		vertex_triangle(xp, a, b, c, particle(from_tex, v), particle(from_tex, t.x), particle(from_tex, t.y), particle(from_tex, t.z),
		                1e30, w, n, distance);
		return;
	}
	// a corner or an edge: its first corner (in t's order) and the second, as
	// masks over t's corners (no arrays: they would be indexed at run time)
	vec3 m0 = w0.y != 0.0 ? vec3(1.0, 0.0, 0.0) : w0.z != 0.0 ? vec3(0.0, 1.0, 0.0) : vec3(0.0, 0.0, 1.0);
	vec3 m1 = count == 2 ? (m0.x != 0.0 && w0.z != 0.0 ? vec3(0.0, 1.0, 0.0) : vec3(0.0, 0.0, 1.0)) : m0;
	vec3 p0 = m0.x * a + m0.y * b + m0.z * c, q = p0;
	float s = 0.0;
	if (count == 2) {
		vec3 ab = m1.x * a + m1.y * b + m1.z * c - p0;
		float len2 = dot(ab, ab);
		s = len2 > 1e-20 ? clamp(dot(xp - p0, ab) / len2, 0.0, 1.0) : 0.0;
		q = p0 + s * ab;
	}
	vec3 wc = count == 2 ? -(1.0 - s) * m0 - s * m1 : -m0;
	w = vec4(1.0, wc);
	vec3 d = xp - q;
	float len = length(d);
	n = len > 1e-12 ? d / len : n0;
	if (len <= 1e-12) {
		vec3 s0 = particle(from_tex, v) + wc.x * particle(from_tex, t.x) + wc.y * particle(from_tex, t.y) + wc.z * particle(from_tex, t.z);
		if (dot(n, s0) < 0.0) n = -n;
	}
	distance = dot(n, d);
}
