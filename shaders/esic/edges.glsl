// Last modified: 31 December 2026
// shaders/esic/edges.glsl: GPU ESIC's constraints (#99; opencloth::
// GridImplicitEuler with 'esic', after Goldenthal et al. 2007): each
// structural edge at its lower corner, the edge right (x) and the edge up
// (y) of texel c; C = |x_b - x_a|^2 / L - L, dC/dx_b = 2 (x_b - x_a) / L =
// -dC/dx_a ('L' the held length, l (1 + e))
uniform float L;
// the edge from c along a (0 right, 1 up) on c's layer: its other end, or false
bool edge_end(ivec2 rows, ivec2 c, int a, out ivec2 n) {
	n = c + (a == 0 ? ivec2(1, 0) : ivec2(0, 1));
	return !off_layer(rows, n);
}
