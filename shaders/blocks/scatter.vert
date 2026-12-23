// Last modified: 23 December 2026
// shaders/blocks/scatter.vert: scatter-add (#74), the vertex shader: each contribution a point on its texel
// contribution k (texel k of 'values', row by row) drawn as a point on the
// texel its target index names (texel k of 'targets', r; negative: none)
uniform sampler2D values, targets;
uniform int source_w;
uniform ivec2 target_size;
out vec4 value;
void main() {
	ivec2 s = ivec2(gl_VertexID % source_w, gl_VertexID / source_w);
	float t = texelFetch(targets, s, 0).r;
	value = texelFetch(values, s, 0);
	int i = int(t);
	vec2 texel = vec2(float(i % target_size.x), float(i / target_size.x)) + 0.5;
	gl_Position = t < 0.0 ? vec4(2.0, 2.0, 2.0, 1.0) : vec4(texel / vec2(target_size) * 2.0 - 1.0, 0.0, 1.0);
	gl_PointSize = 1.0;
}
