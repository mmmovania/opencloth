// Last modified: 24 December 2026
// shaders/collision/cloth_mesh.glsl: the GPU cloth's collision mesh (#76),
// as MakeGrid and MakeCollisionMesh make it on the CPU: grids of
// grid.x x grid.y particles one after another (common/grid.glsl), each quad
// split along alternating diagonals, the edges those of the triangles (the
// quads' sides and one diagonal each). Included by the self-collision's
// shaders (self_contacts.glsl) and the box hash (box_keys.frag).
#include "common/grid.glsl"

// particle k's xyz in a texture with a texel a particle
vec3 particle(sampler2D t, int k) { int w = textureSize(t, 0).x; return texelFetch(t, ivec2(k % w, k / w), 0).xyz; }

// the two triangles of the quad whose first corner is k (false: k on its
// grid's last column or row), the corners in MakeGrid's order
bool quad(int k, out ivec3 t0, out ivec3 t1) {
	int i = k % grid.x, local = (k / grid.x) % grid.y;
	t0 = t1 = ivec3(0);
	if (i + 1 >= grid.x || local + 1 >= grid.y) return false;
	int i0 = k, i1 = k + 1, i2 = k + grid.x, i3 = i2 + 1;
	if ((i + local) % 2 != 0) { t0 = ivec3(i0, i2, i1); t1 = ivec3(i1, i2, i3); }
	else { t0 = ivec3(i0, i2, i3); t1 = ivec3(i0, i3, i1); }
	return true;
}
// the edges particle k owns (each edge by its first particle): along its
// row, along its column, its quad's diagonal; (-1, -1) where there is none
void owned_edges(int k, out ivec2 e[3]) {
	int i = k % grid.x, local = (k / grid.x) % grid.y;
	bool right = i + 1 < grid.x, up = local + 1 < grid.y;
	e[0] = right ? ivec2(k, k + 1) : ivec2(-1);
	e[1] = up ? ivec2(k, k + grid.x) : ivec2(-1);
	e[2] = !(right && up) ? ivec2(-1) : (i + local) % 2 != 0 ? ivec2(k + 1, k + grid.x) : ivec2(k, k + grid.x + 1);
}
// triangle number t (the quad of particle t / 2, its triangle t % 2) and edge
// number e (particle e / 3's owned edge e % 3): the box hash's primitives
bool triangle_of(int t, out ivec3 tri) { ivec3 t0, t1; bool ok = quad(t / 2, t0, t1); tri = t % 2 == 0 ? t0 : t1; return ok; }
bool edge_of(int e, out ivec2 edge) { ivec2 es[3]; owned_edges(e / 3, es); int m = e % 3; edge = m == 0 ? es[0] : m == 1 ? es[1] : es[2]; return edge.x >= 0; }
bool in3(ivec3 t, int k) { return t.x == k || t.y == k || t.z == k; }
bool shares(ivec2 a, ivec2 b) { return a.x == b.x || a.x == b.y || a.y == b.x || a.y == b.y; }
