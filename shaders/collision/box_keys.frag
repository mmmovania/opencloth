// Last modified: 24 December 2026
// shaders/collision/box_keys.frag: the box hash's pairs (#76,
// box_hash.glsl): texel e of the pairs texture ('pairs_w' wide) is corner
// e % 8 of primitive q = e / 8, the vertices first (q < n), then the
// triangles (2 a particle: n <= q < 3n), then the edges (3 a particle:
// 3n <= q < 6n), n = 'particles'. A corner past the box's last cell on some
// axis, a triangle or an edge that does not exist (a grid's last column or
// row) and the texels past 48 n get a key above every real one, so that the
// sort puts them last.
#include "collision/cloth_mesh.glsl"
#include "collision/boxes.glsl"
#include "collision/box_hash.glsl"
uniform int particles, pairs_w;
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int e = c.y * pairs_w + c.x, q = e / 8, corner = e % 8, n = particles;
	int kind = 0, prim = q;
	bool ok = true;
	Box b = Box(vec3(0.0), vec3(0.0));
	if (q < n) {
		b = particle_box(q);
	} else if (q < 3 * n) {
		kind = 1; prim = q - n;
		ivec3 t;
		ok = triangle_of(prim, t);
		if (ok) b = triangle_box(t);
	} else if (q < 6 * n) {
		kind = 2; prim = q - 3 * n;
		ivec2 edge;
		ok = edge_of(prim, edge);
		if (ok) b = edge_box(edge);
	} else {
		ok = false;
	}
	ivec3 cell = hash_cell_of(b.lo) + box_corner(corner);
	if (!ok || any(greaterThan(cell, hash_cell_of(b.hi)))) {
		frag = vec4(1e30, float(e), 0.0, 0.0);
		return;
	}
	frag = vec4(float(box_key(cell, kind)), float(prim * 8 + corner), 0.0, 0.0);
}
