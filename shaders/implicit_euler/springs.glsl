// Last modified: 23 December 2026
// shaders/implicit_euler/springs.glsl: GPU Implicit Euler (Rodriguez-Navarro and Susin, VRIPHYS 2006): the grid and
// the springs' 3x3 blocks times a vector, included by implicit_b and implicit_multiply
const ivec3 kNeighbours[12] = ivec3[12](
	ivec3(1, 0, 0), ivec3(0, -1, 0), ivec3(-1, 0, 0), ivec3(0, 1, 0),
	ivec3(1, -1, 1), ivec3(-1, -1, 1), ivec3(-1, 1, 1), ivec3(1, 1, 1),
	ivec3(2, 0, 2), ivec3(0, -2, 2), ivec3(-2, 0, 2), ivec3(0, 2, 2));
bool Outside(ivec2 n, int side) { return any(lessThan(n, ivec2(0))) || any(greaterThanEqual(n, ivec2(side))); }
// (h df/dv + h^2 df/dx) w of a spring along d: df/dx = -ks (n n^T + t (I - n n^T)),
// t = max(0, 1 - rest / l), df/dv = kd n n^T
vec3 BlockTimes(vec3 d, float rest, float ks, float kd, float h, vec3 w) {
	float l = length(d);
	if (l < 1e-6)
		return vec3(0.0);
	vec3 n = d / l;
	float t = max(1.0 - rest / l, 0.0);
	vec3 along = dot(n, w) * n;
	return (h * kd - h * h * ks) * along - (h * h * ks * t) * (w - along);
}
// the same for the mouse spring (ks, kd, max force), towards 'target'
vec3 MouseBlockTimes(vec3 mouse, vec3 x, vec3 target, float h, vec3 w) {
	vec3 d = x - target;
	float len = length(d);
	if (len < 1e-6)
		return (-h * h * mouse.x) * w;
	vec3 n = d / len;
	vec3 along = dot(n, w) * n;
	vec3 kx = len * mouse.x <= mouse.z ? -mouse.x * w : -(mouse.z / len) * (w - along);
	return h * mouse.y * along + h * h * kx;
}
