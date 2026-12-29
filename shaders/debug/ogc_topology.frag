// Last modified: 29 December 2026
// shaders/debug/ogc_topology.frag: collision/ogc.glsl's grid topology by
// arithmetic (#91, #96), for OpenCloth_GpuChecks to check against
// opencloth::OgcTopology (built from the CPU's mesh) at every particle: its
// owner triangle (its corners' sum and sum of squares) and neighbours
// (their number, sum and sum of squares); and for each edge it owns
// (cloth_mesh.glsl's owned_edges) its owner's corners' sum and sum of
// squares, its far corners' sum and least (-1 none).
#include "collision/cloth_mesh.glsl"
uniform sampler2D gather_tex;		// unused: ogc.glsl reads it
uniform sampler2D now_tex, from_tex;
#include "collision/proximity.glsl"
#include "collision/ogc.glsl"
layout(location = 0) out vec4 vertex_out;		// (owner's corners' sum, their squares' sum, the neighbours' number, their sum)
layout(location = 1) out vec4 squares_out;		// (the neighbours' squares' sum, 0, 0, 0)
layout(location = 2) out vec4 edge0_out;		// each owned edge: (owner's corners' sum, their squares', far0 + far1, the least far corner); -1s: none
layout(location = 3) out vec4 edge1_out;
layout(location = 4) out vec4 edge2_out;
vec2 corners(int t) { ivec3 c; triangle_of(t, c); return vec2(c.x + c.y + c.z, c.x * c.x + c.y * c.y + c.z * c.z); }
vec4 edge_out(ivec2 e) {
	if (e.x < 0) return vec4(-1.0);
	int owner, far0, far1;
	edge_triangles(e.x, e.y, owner, far0, far1);
	int least = far0 < 0 ? far1 : far1 < 0 ? far0 : min(far0, far1);
	return vec4(corners(owner), float(far0 + far1), float(least));
}
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int u = c.y * grid.x + c.x;
	float count = 0.0, sum = 0.0, squares = 0.0;
	for (int m = 0; m < 8; m++) {
		int v;
		if (vertex_neighbour(u, m, v)) { count += 1.0; sum += float(v); squares += float(v) * float(v); }
	}
	vertex_out = vec4(corners(vertex_owner(u)), count, sum);
	squares_out = vec4(squares, 0.0, 0.0, 0.0);
	ivec2 e[3];
	owned_edges(u, e);
	edge0_out = edge_out(e[0]);
	edge1_out = edge_out(e[1]);
	edge2_out = edge_out(e[2]);
}
