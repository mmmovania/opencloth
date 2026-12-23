// Last modified: 23 December 2026
// shaders/linear_algebra/sum_rows.frag: the dot products, second of two
// passes: one fragment (a 1 x 1 target) adds up the 'rows' sums of
// reduce_rows.frag
uniform sampler2D src;
uniform int rows;
layout(location = 0) out vec4 frag;
void main() {
	vec4 sum = vec4(0.0);
	for (int j = 0; j < rows; j++)
		sum += texelFetch(src, ivec2(0, j), 0);
	frag = sum;
}
