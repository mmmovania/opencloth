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

// the triangles round particle u (those of the quads with it as a corner)
// and their numbers; how many
int triangles_round(int u, out ivec3 tri[8], out int id[8]) {
	int count = 0;
	ivec2 g = ivec2(u % grid.x, u / grid.x);
	for (int dj = -1; dj <= 0; dj++)
		for (int di = -1; di <= 0; di++) {
			ivec2 o = g + ivec2(di, dj);
			if (o.x < 0 || o.y < 0 || o.y / grid.y != g.y / grid.y) continue;
			int k = o.y * grid.x + o.x;
			ivec3 t0, t1;
			if (!quad(k, t0, t1)) continue;
			if (in3(t0, u)) { tri[count] = t0; id[count++] = 2 * k; }
			if (in3(t1, u)) { tri[count] = t1; id[count++] = 2 * k + 1; }
		}
	return count;
}
// whether x is in corner u's block (Eq. 8): (x - x_u) . (x_u - x_u') >= 0
// for every neighbour u' (each a corner of a triangle round u); its owner
bool in_vertex_block(int u, vec3 x, out int owner) {
	ivec3 tri[8];
	int id[8];
	int count = triangles_round(u, tri, id);
	vec3 xu = particle(gather_tex, u), d = x - xu;
	owner = 1 << 30;
	bool inside = true;
	for (int m = 0; m < count; m++) {
		owner = min(owner, id[m]);
		ivec3 t = tri[m];
		if (t.x != u && dot(d, xu - particle(gather_tex, t.x)) < 0.0) inside = false;
		if (t.y != u && dot(d, xu - particle(gather_tex, t.y)) < 0.0) inside = false;
		if (t.z != u && dot(d, xu - particle(gather_tex, t.z)) < 0.0) inside = false;
	}
	return inside;
}
// whether x is in edge (a, b)'s block (Eq. 9; its foot inside the edge
// given): (x - foot) . (foot - x_o) >= 0 for the far corner o of each
// triangle on it; its owner
bool in_edge_block(int a, int b, vec3 x, vec3 foot, out int owner) {
	ivec3 tri[8];
	int id[8];
	int count = triangles_round(a, tri, id);
	owner = 1 << 30;
	bool inside = true;
	for (int m = 0; m < count; m++) {
		ivec3 t = tri[m];
		if (!in3(t, b)) continue;
		owner = min(owner, id[m]);
		int o = t.x != a && t.x != b ? t.x : t.y != a && t.y != b ? t.y : t.z;
		if (dot(x - foot, foot - particle(gather_tex, o)) < 0.0) inside = false;
	}
	return inside;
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
	vec3 x = particle(gather_tex, v);
	int owner;
	if (count == 1) return in_vertex_block(piece[0], x, owner) && owner == tid;
	if (count == 2) {
		vec3 foot = -(w.y * particle(gather_tex, t.x) + w.z * particle(gather_tex, t.y) + w.w * particle(gather_tex, t.z));
		return in_edge_block(piece[0], piece[1], x, foot, owner) && owner == tid;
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
