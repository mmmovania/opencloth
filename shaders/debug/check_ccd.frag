// Last modified: 1 January 2027
// shaders/debug/check_ccd.frag: demos/gpu_checks' check of collision/ccd.glsl
// (#92) against core/src/ccd.cpp: each fragment one case, its eight points in
// a row of 'points' (at 8 col + j: the four starts, then the four ends), a
// vertex and a triangle in the first half of the rows, two edges in the rest
// (case row < edge_rows: vertex-triangle). Outputs (hit, the separation at
// the end, the first weight, 0) and the normal.
#include "collision/proximity.glsl"
#include "collision/ccd.glsl"
uniform sampler2D points;
uniform float thickness;
uniform int edge_rows;
layout(location = 0) out vec4 result;
layout(location = 1) out vec4 normal;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x[8];
	for (int j = 0; j < 8; j++) x[j] = texelFetch(points, ivec2(8 * c.x + j, c.y), 0).xyz;
	vec4 w;
	vec3 n;
	float distance;
	bool hit = c.y < edge_rows ? vertex_triangle_ccd(x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7], thickness, w, n, distance)
	                           : edge_edge_ccd(x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7], thickness, w, n, distance);
	result = vec4(hit ? 1.0 : 0.0, distance, w.x, 0.0);
	normal = vec4(n, 0.0);
}
