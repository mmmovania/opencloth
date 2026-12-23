// Last modified: 23 December 2026
// shaders/pbd/self_collision.frag: GPU PBD, pass 2c (#76): the cloth kept
// off itself. Each free particle is pushed out of every triangle that is not
// its own and over which it lies, when it is closer than 'thickness' to the
// triangle's plane on its side, or has passed through the triangle by at
// most 'max_depth'; to 'thickness' on that side along the triangle's normal,
// the mean of the pushes. Its side is the one it was on at the substep's
// start (prev_tex) if it lay over the triangle then; one that came from
// beside the triangle is on the side it is on now (it went round the edge,
// not through). Its velocity relative to
// the triangle (Verlet's x - x_prev, less the triangle's at the point under
// it) loses what moves it towards the triangle, so that the push does not
// become a velocity, and Coulomb's friction ('friction' times what the push
// and that took) slows it along the triangle: prev_tex is written too. The
// triangles are found
// through the spatial hash of start_tex (collision/hash.glsl): each quad's
// two triangles from the particle at its first corner, in the 27 cells
// around the particle. opencloth::GridSelfCollision is the same on the CPU
// (all the triangles), to check this against.
uniform sampler2D x_tex, prev_tex, start_tex, pin_tex;
uniform float thickness, max_depth, friction;
#include "common/grid.glsl"
#include "collision/hash.glsl"
layout(location = 0) out vec4 frag;
layout(location = 1) out vec4 frag_prev;

vec3 at(sampler2D t, int k) { int w = textureSize(t, 0).x; return texelFetch(t, ivec2(k % w, k / w), 0).xyz; }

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

void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 here = texelFetch(x_tex, c, 0), before = texelFetch(prev_tex, c, 0);
	frag = here;
	frag_prev = before;
	if (texelFetch(pin_tex, c, 0).r > 0.5) return;
	int w = textureSize(x_tex, 0).x, p = c.y * w + c.x;
	vec3 q = here.xyz, q0 = texelFetch(start_tex, c, 0).xyz, q1 = before.xyz, v = q - q1;
	vec3 sum = vec3(0.0), dv = vec3(0.0);
	float count = 0.0;
	ivec3 home = hash_cell_of(q0);
	for (int dz = -1; dz <= 1; dz++)
		for (int dy = -1; dy <= 1; dy++)
			for (int dx = -1; dx <= 1; dx++) {
				ivec3 cell = home + ivec3(dx, dy, dz);
				int slot = hash_slot(cell), last = hash_start(slot + 1);
				for (int e = hash_start(slot); e < last; e++) {
					int k = hash_particle(e);
					if (hash_cell_of(at(start_tex, k)) != cell) continue;	// another cell in the slot
					// the quad whose first corner k is: two triangles, the
					// diagonals alternating as MakeGrid's
					int i = k % grid.x, local = (k / grid.x) % grid.y;
					if (i + 1 >= grid.x || local + 1 >= grid.y) continue;
					int i0 = k, i1 = k + 1, i2 = k + grid.x, i3 = i2 + 1;
					bool odd = (i + local) % 2 != 0;
					for (int second = 0; second < 2; second++) {
						ivec3 t = odd ? (second == 0 ? ivec3(i0, i2, i1) : ivec3(i1, i2, i3))
						              : (second == 0 ? ivec3(i0, i2, i3) : ivec3(i0, i3, i1));
						if (t.x == p || t.y == p || t.z == p) continue;
						vec3 a = at(x_tex, t.x), b = at(x_tex, t.y), cc = at(x_tex, t.z), n, n_then;
						vec2 bary, then;
						if (!over(q, a, b, cc, bary, n)) continue;
						float s = dot(q - a, n), side = s >= 0.0 ? 1.0 : -1.0;
						vec3 a1 = at(prev_tex, t.x);
						if (over(q1, a1, at(prev_tex, t.y), at(prev_tex, t.z), then, n_then))
							side = dot(q1 - a1, n_then) >= 0.0 ? 1.0 : -1.0;
						float depth = side * s;
						if (depth >= thickness || depth < -max_depth) continue;
						sum += (side * thickness - s) * n;
						// the velocity towards the triangle, relative to its point under q
						vec3 u = (1.0 - bary.x - bary.y) * (a - a1) + bary.x * (b - at(prev_tex, t.y)) + bary.y * (cc - at(prev_tex, t.z));
						vec3 rel = v - u, along = rel - dot(rel, n) * n;
						float away = side * dot(rel, n), pressed = abs(side * thickness - s) + max(-away, 0.0);
						if (away < 0.0) dv -= away * side * n;
						// Coulomb's friction along the triangle
						float l = length(along), most = friction * pressed;
						if (l > 0.0) dv -= along * min(1.0, most / l);
						count += 1.0;
					}
				}
			}
	if (count > 0.0) {
		vec3 x = q + sum / count;
		frag = vec4(x, here.w);
		frag_prev = vec4(x - (v + dv / count), before.w);
	}
}
