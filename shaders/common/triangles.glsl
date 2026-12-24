// Last modified: 24 December 2026
// shaders/common/triangles.glsl: the grid's triangles (MakeGrid's alternating
// diagonals, as collision/cloth_mesh.glsl's quad()) found from a particle and
// a group, included (after common/grid.glsl) by GPU SBD's and GPU PD's passes;
// opencloth::GridGroupTriangle (core) and gridGroupTriangle (web/app/core.js)
// are the same on the CPU.

// the quad of particle c whose first corner has column and row parities p,
// and its triangle t's corners (MakeGrid's order): false if there is none or
// it lacks c; 'first' the quad's first corner (where a method keeps the
// quad's data, as GPU SBD's Q^-1)
bool group_triangle(ivec2 c, ivec2 rows, ivec2 p, int t, out ivec2 q[3], out ivec2 first) {
	int local = c.y - rows.x;
	int qi = c.x % 2 == p.x ? c.x : c.x - 1, qj = local % 2 == p.y ? local : local - 1;
	first = ivec2(qi, rows.x + qj);
	q[0] = q[1] = q[2] = ivec2(-1);
	if (qi < 0 || qj < 0 || qi + 1 >= grid.x || qj + 1 >= grid.y)
		return false;
	ivec2 i0 = first, i1 = first + ivec2(1, 0), i2 = first + ivec2(0, 1), i3 = first + ivec2(1, 1);
	if ((qi + qj) % 2 != 0) {
		if (t == 0) { q[0] = i0; q[1] = i2; q[2] = i1; } else { q[0] = i1; q[1] = i2; q[2] = i3; }
	} else {
		if (t == 0) { q[0] = i0; q[1] = i2; q[2] = i3; } else { q[0] = i0; q[1] = i3; q[2] = i1; }
	}
	return q[0] == c || q[1] == c || q[2] == c;
}
