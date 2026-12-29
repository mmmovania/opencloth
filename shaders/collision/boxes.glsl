// Last modified: 29 December 2026
// shaders/collision/boxes.glsl: the self-collision's bounding boxes (#76),
// as opencloth::ParticleBoxes and BroadPhase::PrimitiveBoxes make them on
// the CPU: a particle's box spans its positions in box_a and box_b (the
// step's start and end; the same texture for a box about one position),
// grown by box_margin; a triangle's or an edge's box joins its particles'.
// The primitives, numbered as both broad phases number them: the vertices
// first (q < n), then the triangles (2 a particle: n <= q < 3n), then the
// edges (3 a particle: 3n <= q < 6n), n the particles (primitive_box).
// The includer includes collision/cloth_mesh.glsl first.
// (BOX_TEXTURES: box_a and box_b name two of the includer's own textures,
// one sampler fewer each; self_contacts.glsl's start_tex and gather_tex)
#ifndef BOX_TEXTURES
uniform sampler2D box_a, box_b;
#endif
uniform float box_margin;
struct Box { vec3 lo, hi; };
Box particle_box(int k) {
	vec3 a = particle(box_a, k), b = particle(box_b, k);
	return Box(min(a, b) - box_margin, max(a, b) + box_margin);
}
Box join(Box a, Box b) { return Box(min(a.lo, b.lo), max(a.hi, b.hi)); }
Box grown(Box b, float g) { return Box(b.lo - g, b.hi + g); }
Box triangle_box(ivec3 t) { return join(join(particle_box(t.x), particle_box(t.y)), particle_box(t.z)); }
Box edge_box(ivec2 e) { return join(particle_box(e.x), particle_box(e.y)); }
// Box::Overlaps
bool overlaps(Box a, Box b) { return all(lessThanEqual(a.lo, b.hi)) && all(lessThanEqual(b.lo, a.hi)); }
// primitive q's kind (0 vertex, 1 triangle, 2 edge), its number among its
// kind and its box; false for a triangle or an edge the grid has not (a
// grid's last column or row), or q >= 6 n
bool primitive_box(int q, int n, out int kind, out int prim, out Box b) {
	kind = 0;
	prim = q;
	b = Box(vec3(0.0), vec3(0.0));
	if (q < n) {
		b = particle_box(q);
		return true;
	}
	if (q < 3 * n) {
		kind = 1; prim = q - n;
		ivec3 t;
		bool ok = triangle_of(prim, t);
		if (ok) b = triangle_box(t);
		return ok;
	}
	if (q < 6 * n) {
		kind = 2; prim = q - 3 * n;
		ivec2 edge;
		bool ok = edge_of(prim, edge);
		if (ok) b = edge_box(edge);
		return ok;
	}
	return false;
}
