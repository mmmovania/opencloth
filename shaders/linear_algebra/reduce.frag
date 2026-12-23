// Last modified: 23 December 2026
// shaders/linear_algebra/reduce.frag: the dot products: one level of the reduction, 2 x 2 texels
// summed into one
uniform sampler2D src;
uniform ivec2 size;			// the input's
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = 2 * ivec2(gl_FragCoord.xy);
	vec4 sum = vec4(0.0);
	for (int j = 0; j < 2; j++)
		for (int i = 0; i < 2; i++) {
			ivec2 t = c + ivec2(i, j);
			if (t.x < size.x && t.y < size.y)
				sum += texelFetch(src, t, 0);
		}
	frag = sum;
}
