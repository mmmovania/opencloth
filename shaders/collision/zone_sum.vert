// Last modified: 1 January 2027
// shaders/collision/zone_sum.vert: the rigid impact zones' sums (#93), one
// point a particle drawn into its zone's texel (its label's) with additive
// blending: what opencloth::SelfCollision::MoveZones sums over a zone's
// members, relative to the zone's root's start x_L (so that the sums of a
// zone far from the origin keep float's digits): with r = x0 - x_L, the
// motion d = x - x0 and m the mass (0 for a pinned particle, which the CPU
// leaves out of the sums too),
//   part 0: (m, m r), (m d, pinned), (m r x d, 1)   (three outputs)
//   part 1: m (rx rx, ry ry, rz rz, rx ry), m (rx rz, ry rz, 0, 0)
// from which collision/zone_move.frag gets the centre, the mean motion, the
// angular momentum about the centre and the inertia.
uniform sampler2D label_tex, x_tex, start_tex, pin_tex;
uniform int part;
flat out vec4 v0, v1, v2;
vec4 at(sampler2D t, int k) { int w = textureSize(t, 0).x; return texelFetch(t, ivec2(k % w, k / w), 0); }
void main() {
	int p = gl_VertexID, w = textureSize(label_tex, 0).x;
	int l = int(at(label_tex, p).r);
	vec2 pm = at(pin_tex, p).rg;
	bool pinned = pm.r > 0.5 || pm.g <= 0.0;
	float m = pinned ? 0.0 : pm.g;
	vec3 x0 = at(start_tex, p).xyz, r = x0 - at(start_tex, l).xyz, d = at(x_tex, p).xyz - x0;
	if (part == 0) {
		v0 = vec4(m, m * r);
		v1 = vec4(m * d, pinned ? 1.0 : 0.0);
		v2 = vec4(m * cross(r, d), 1.0);
	} else {
		v0 = m * vec4(r.x * r.x, r.y * r.y, r.z * r.z, r.x * r.y);
		v1 = m * vec4(r.x * r.z, r.y * r.z, 0.0, 0.0);
		v2 = vec4(0.0);
	}
	vec2 size = vec2(textureSize(label_tex, 0)), texel = vec2(float(l % w), float(l / w)) + 0.5;
	gl_Position = vec4(texel / size * 2.0 - 1.0, 0.0, 1.0);
	gl_PointSize = 1.0;
}
