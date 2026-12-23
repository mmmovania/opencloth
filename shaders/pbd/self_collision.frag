// Last modified: 23 December 2026
// shaders/pbd/self_collision.frag: GPU PBD, pass 2c (#76): the cloth kept
// off itself, particle against triangle, both sides moving.
//
// A contact: particle r lies over triangle t (not its own; its projection
// inside), closer than 'thickness' to the plane on its side, or through it
// by at most 'max_depth'. Its side is the one it was on at the substep's
// start (prev_tex) if it lay over the triangle then; one that came from
// beside the triangle is on the side it is on now (round the edge, not
// through). The contact asks for r at 'thickness' on that side (the push P
// along the normal), and for no velocity towards the triangle relative to
// its point under r, with Coulomb's friction ('friction' times what the push
// and that took) along it (the velocity change V). As PBD shares a
// constraint's correction (Mueller et al. 2007), with w each particle's
// inverse mass (1 free, 0 pinned) and b the barycentric coordinates of r's
// projection: r moves by P w_r / D and corner i by -P b_i w_i / D, with
// D = w_r + sum b_i^2 w_i; the velocity changes the same way.
//
// A fragment writes only its own particle, so it gathers both of its roles:
// as r against the triangles near it, and as a corner of its own triangles
// against the particles near them; the mean of what the contacts ask,
// moving it by at most 'thickness' a pass. The previous positions change
// with the positions, so that a push does not become a velocity (prev_tex is
// written too). The other particles and the triangles are found through the
// spatial hash of start_tex (collision/hash.glsl), in the 27 cells around the
// particle: each quad's two triangles from the particle at its first corner.
// opencloth::GridSelfCollision is the same on the CPU (all the triangles), to
// check this against.
uniform sampler2D x_tex, prev_tex, start_tex, pin_tex;
uniform float thickness, max_depth, friction;
#include "common/grid.glsl"
#include "collision/hash.glsl"
layout(location = 0) out vec4 frag;
layout(location = 1) out vec4 frag_prev;

vec3 at(sampler2D t, int k) { int w = textureSize(t, 0).x; return texelFetch(t, ivec2(k % w, k / w), 0).xyz; }
float weight(int k) { int w = textureSize(pin_tex, 0).x; return texelFetch(pin_tex, ivec2(k % w, k / w), 0).r > 0.5 ? 0.0 : 1.0; }

// whether q lies over triangle a b c (its projection inside), with the
// projection's barycentric coordinates b (of b and c) and the triangle's unit
// normal n; false for a degenerate triangle
bool over(vec3 q, vec3 a, vec3 b, vec3 c, out vec2 bary, out vec3 n) {
	vec3 e1 = b - a, e2 = c - a, r = q - a;
	n = cross(e1, e2);
	float area2 = length(n);
	bary = vec2(-1.0);
	if (area2 == 0.0) return false;
	n /= area2;
	float d00 = dot(e1, e1), d01 = dot(e1, e2), d11 = dot(e2, e2), d20 = dot(r, e1), d21 = dot(r, e2);
	float den = d00 * d11 - d01 * d01;
	bary = vec2(d11 * d20 - d01 * d21, d00 * d21 - d01 * d20) / den;
	return bary.x >= 0.0 && bary.y >= 0.0 && bary.x + bary.y <= 1.0;
}

// the contact of particle r with triangle t, if any: the push P and the
// velocity change V that r alone would take, and b (r's projection's
// barycentric coordinates, of t.x, t.y, t.z)
bool contact(int r, ivec3 t, out vec3 P, out vec3 V, out vec3 b) {
	P = V = b = vec3(0.0);
	vec3 q = at(x_tex, r), q1 = at(prev_tex, r);
	vec3 a = at(x_tex, t.x), bb = at(x_tex, t.y), cc = at(x_tex, t.z), n, n_then;
	vec3 a1 = at(prev_tex, t.x), b1 = at(prev_tex, t.y), c1 = at(prev_tex, t.z);
	vec2 bary, then;
	if (!over(q, a, bb, cc, bary, n)) return false;
	float s = dot(q - a, n), side = s >= 0.0 ? 1.0 : -1.0;
	if (over(q1, a1, b1, c1, then, n_then))
		side = dot(q1 - a1, n_then) >= 0.0 ? 1.0 : -1.0;
	float depth = side * s;
	if (depth >= thickness || depth < -max_depth) return false;
	b = vec3(1.0 - bary.x - bary.y, bary.x, bary.y);
	P = (side * thickness - s) * n;
	// the velocity towards the triangle, relative to its point under r; and
	// Coulomb's friction along it
	vec3 u = b.x * (a - a1) + b.y * (bb - b1) + b.z * (cc - c1);
	vec3 rel = (q - q1) - u, along = rel - dot(rel, n) * n;
	float away = side * dot(rel, n), pressed = abs(side * thickness - s) + max(-away, 0.0);
	if (away < 0.0) V -= away * side * n;
	float l = length(along), most = friction * pressed;
	if (l > 0.0) V -= along * min(1.0, most / l);
	return true;
}

// the two triangles of the quad whose first corner is k (false: k on its
// grid's last column or row), the diagonals alternating as MakeGrid's
bool quad(int k, out ivec3 t0, out ivec3 t1) {
	int i = k % grid.x, local = (k / grid.x) % grid.y;
	t0 = t1 = ivec3(0);
	if (i + 1 >= grid.x || local + 1 >= grid.y) return false;
	int i0 = k, i1 = k + 1, i2 = k + grid.x, i3 = i2 + 1;
	if ((i + local) % 2 != 0) { t0 = ivec3(i0, i2, i1); t1 = ivec3(i1, i2, i3); }
	else { t0 = ivec3(i0, i2, i3); t1 = ivec3(i0, i3, i1); }
	return true;
}
bool has(ivec3 t, int k) { return t.x == k || t.y == k || t.z == k; }

void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 here = texelFetch(x_tex, c, 0), before = texelFetch(prev_tex, c, 0);
	frag = here;
	frag_prev = before;
	if (texelFetch(pin_tex, c, 0).r > 0.5) return;
	int w = textureSize(x_tex, 0).x, p = c.y * w + c.x;
	// its own triangles: those of the four quads round it that have it
	ivec3 own[8];
	int owned = 0;
	ivec2 g = ivec2(p % grid.x, p / grid.x);
	for (int dj = -1; dj <= 0; dj++)
		for (int di = -1; di <= 0; di++) {
			ivec2 o = g + ivec2(di, dj);
			ivec3 t0, t1;
			if (o.x < 0 || o.y < 0 || (o.y / grid.y) != (g.y / grid.y) || !quad(o.y * grid.x + o.x, t0, t1)) continue;
			if (has(t0, p)) own[owned++] = t0;
			if (has(t1, p)) own[owned++] = t1;
		}
	vec3 sum = vec3(0.0), dv = vec3(0.0);
	float count = 0.0;
	ivec3 home = hash_cell_of(texelFetch(start_tex, c, 0).xyz);
	for (int dz = -1; dz <= 1; dz++)
		for (int dy = -1; dy <= 1; dy++)
			for (int dx = -1; dx <= 1; dx++) {
				ivec3 cell = home + ivec3(dx, dy, dz);
				int slot = hash_slot(cell), last = hash_start(slot + 1);
				for (int e = hash_start(slot); e < last; e++) {
					int r = hash_particle(e);
					if (r == p || hash_cell_of(at(start_tex, r)) != cell) continue;	// another cell in the slot
					vec3 P, V, b;
					// 1. p against the triangles of the quad whose first corner r is
					ivec3 t[2];
					if (quad(r, t[0], t[1]))
						for (int k = 0; k < 2; k++) {
							if (has(t[k], p) || !contact(p, t[k], P, V, b)) continue;
							float D = 1.0 + dot(b * b, vec3(weight(t[k].x), weight(t[k].y), weight(t[k].z)));
							sum += P / D;
							dv += V / D;
							count += 1.0;
						}
					// 2. r against p's own triangles: p's share as a corner
					float wr = weight(r);
					for (int k = 0; k < owned; k++) {
						if (has(own[k], r) || !contact(r, own[k], P, V, b)) continue;
						vec3 wt = vec3(weight(own[k].x), weight(own[k].y), weight(own[k].z));
						float D = wr + dot(b * b, wt);
						if (D <= 0.0) continue;
						float share = own[k].x == p ? b.x : own[k].y == p ? b.y : b.z;
						sum -= P * (share / D);
						dv -= V * (share / D);
						count += 1.0;
					}
				}
			}
	if (count > 0.0) {
		vec3 move = sum / count;
		float l = length(move);
		if (l > thickness) move *= thickness / l;		// at most the thickness a pass
		vec3 x = here.xyz + move;
		frag = vec4(x, here.w);
		frag_prev = vec4(x - ((here.xyz - before.xyz) + dv / count), before.w);
	}
}
