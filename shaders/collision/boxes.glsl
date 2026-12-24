// Last modified: 24 December 2026
// shaders/collision/boxes.glsl: the self-collision's bounding boxes (#76),
// as opencloth::ParticleBoxes and BroadPhase::PrimitiveBoxes make them on
// the CPU: a particle's box spans its positions in box_a and box_b (the
// step's start and end; the same texture for a box about one position),
// grown by box_margin; a triangle's or an edge's box joins its particles'.
// The includer includes collision/cloth_mesh.glsl first.
uniform sampler2D box_a, box_b;
uniform float box_margin;
struct Box { vec3 lo, hi; };
Box particle_box(int k) {
	vec3 a = particle(box_a, k), b = particle(box_b, k);
	return Box(min(a, b) - box_margin, max(a, b) + box_margin);
}
Box join(Box a, Box b) { return Box(min(a.lo, b.lo), max(a.hi, b.hi)); }
Box triangle_box(ivec3 t) { return join(join(particle_box(t.x), particle_box(t.y)), particle_box(t.z)); }
Box edge_box(ivec2 e) { return join(particle_box(e.x), particle_box(e.y)); }
// Box::Overlaps
bool overlaps(Box a, Box b) { return all(lessThanEqual(a.lo, b.hi)) && all(lessThanEqual(b.lo, a.hi)); }
