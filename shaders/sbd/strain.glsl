// Last modified: 30 December 2026
// shaders/sbd/strain.glsl: GPU SBD (Mueller, Chentanez, Kim and Macklin, SCA
// 2014), what its passes share, included by sbd/triangles.frag,
// sbd/bending.frag and sbd/jacobi.frag (after common/grid.glsl and
// common/drag.glsl and common/triangles.glsl):
//   - the grid's bending triples, found from a particle and a group:
//     group_triple (its triangles: common/triangles.glsl's group_triangle)
//   - project_triangle: one triangle's strain constraints one after another
//     (stretch along the warp, along the weft, shear, area), as
//     opencloth::GridSbd::ProjectTriangle (SbdSolver::ProjectElement); each
//     corner computes it from the same texels and keeps its own corner
//   - bend: PBD's triangle bending of a triple (PbdSolver::ProjectBending)
//   - finish: the mouse and the obstacles after an iteration's constraints
//     (w adding up the pushes, for the friction)
// With SELF_CONTACTS (#96, OGC's contact model) finish also takes the cloth's
// contacts with itself, OGC's as hard constraints (collision/
// ogc_constraint.glsl, as GPU XPBD's) from the positions at the substep's
// start (start_tex), and keeps the particle within its displacement bound.
uniform sampler2D x_tex, pin_tex;		// the positions, the pins and masses
uniform vec2 k_stretch;				// per iteration: along the warp (u), the weft (v)
uniform float k_shear, k_area, k_bend, mouse_stiffness;
uniform bool modified_stretch;		// C = |f_i| - 1 (else S_ii - 1)
uniform bool normalized_shear;		// C = S_uv / (|f_u| |f_v|) (else S_uv)
float inverse_mass(ivec2 c) { vec2 pin = texelFetch(pin_tex, c, 0).rg; return pin.r > 0.5 ? 0.0 : 1.0 / pin.g; }

// the triple along 'axis' (0 a row, 1 a column) whose start's coordinate is f
// mod 3 that holds c: its start, end and middle; false if there is none
bool group_triple(ivec2 c, ivec2 rows, int axis, int f, out ivec2 q[3]) {
	int at = axis == 0 ? c.x : c.y - rows.x, extent = axis == 0 ? grid.x : grid.y;
	int s = at - (at + 3 - f) % 3;		// both operands of % kept positive: GLSL leaves % of a negative undefined
	ivec2 step = axis == 0 ? ivec2(1, 0) : ivec2(0, 1);
	q[0] = c - (at - s) * step;
	q[1] = q[0] + 2 * step;
	q[2] = q[0] + step;
	return s >= 0 && s + 2 < extent;
}

// one triangle's constraints on its corners' positions q, inverse masses w,
// Q^-1's columns c = (c0.x, c0.y, c1.x, c1.y): grad_1 = c_a[0] ga + c_b[0] gb,
// grad_2 = c_a[1] ga + c_b[1] gb, grad_0 = -grad_1 - grad_2
void solve(inout vec3 q[3], float w[3], vec3 g[3], float C, float k) {
	if (k <= 0.0) return;
	float sum = w[0] * dot(g[0], g[0]) + w[1] * dot(g[1], g[1]) + w[2] * dot(g[2], g[2]);
	if (!(sum > 1e-12)) return;
	float s = -k * C / sum;
	for (int j = 0; j < 3; j++) q[j] += (s * w[j]) * g[j];
}
void gradient(vec4 c, int a, vec3 ga, int b, vec3 gb, out vec3 g[3]) {
	vec2 ca = a == 0 ? c.xy : c.zw, cb = b == 0 ? c.xy : c.zw;
	g[1] = ca.x * ga + cb.x * gb;
	g[2] = ca.y * ga + cb.y * gb;
	g[0] = vec3(0.0) - g[1] - g[2];
}
void columns(vec3 q[3], vec4 c, out vec3 f0, out vec3 f1) {
	vec3 e1 = q[1] - q[0], e2 = q[2] - q[0];
	f0 = c.x * e1 + c.y * e2;
	f1 = c.z * e1 + c.w * e2;
}
void project_triangle(inout vec3 q[3], float w[3], vec4 c) {
	vec3 f[2], g[3];
	for (int i = 0; i < 2; i++) {		// stretch along each material axis
		columns(q, c, f[0], f[1]);
		float len = length(f[i]);
		if (!(len > 1e-12)) continue;
		if (modified_stretch) {
			gradient(c, i, f[i] / len, i, vec3(0.0), g);
			solve(q, w, g, len - 1.0, k_stretch[i]);
		} else {
			gradient(c, i, 2.0 * f[i], i, vec3(0.0), g);
			solve(q, w, g, len * len - 1.0, k_stretch[i]);
		}
	}
	columns(q, c, f[0], f[1]);		// shear
	float sab = dot(f[0], f[1]);
	if (normalized_shear) {
		float la = length(f[0]), lb = length(f[1]);
		if (la > 1e-12 && lb > 1e-12) {
			float C = sab / (la * lb);
			gradient(c, 0, f[1] / (la * lb) - (C / (la * la)) * f[0], 1, f[0] / (la * lb) - (C / (lb * lb)) * f[1], g);
			solve(q, w, g, C, k_shear);
		}
	} else {
		gradient(c, 0, f[1], 1, f[0], g);
		solve(q, w, g, sab, k_shear);
	}
	if (k_area > 0.0) {		// area
		columns(q, c, f[0], f[1]);
		vec3 m = cross(f[0], f[1]);
		float len = length(m);
		if (len > 1e-12) {
			vec3 n = m / len;
			gradient(c, 0, cross(f[1], n), 1, cross(n, f[0]), g);
			solve(q, w, g, len - 1.0, k_area);
		}
	}
}
// a triple's bending: its corners' moves d (start, end, middle)
void bend(vec3 q[3], float w[3], float rest, out vec3 d[3]) {
	d[0] = d[1] = d[2] = vec3(0.0);
	float W = w[0] + w[1] + 2.0 * w[2];
	vec3 dir = q[2] - (q[0] + q[1] + q[2]) / 3.0;
	float dist = length(dir);
	if (dist < 1e-7 || !(W > 0.0))
		return;
	vec3 force = dir * (1.0 - rest / dist);
	d[0] = k_bend * ((2.0 * w[0]) / W) * force;
	d[1] = k_bend * ((2.0 * w[1]) / W) * force;
	d[2] = -k_bend * ((4.0 * w[2]) / W) * force;
}
#include "collision/obstacles.glsl"
#ifdef SELF_CONTACTS
uniform sampler2D start_tex;		// the positions at the substep's start
#include "collision/ogc_constraint.glsl"
#endif
// after an iteration's constraints: the mouse on the dragged free particle
// (PBD's, a fraction of the way), (SELF_CONTACTS) the self-contacts, then the
// obstacles push x out, w adding up the pushes; (SELF_CONTACTS) x within its bound
void finish(ivec2 c, float wc, inout vec3 x, inout float w) {
	if (c == drag_texel && wc > 0.0) {
		vec3 d = x - drag_target;
		float len = length(d);
		if (len > 1e-7)
			x -= (len * (d / len)) * mouse_stiffness;
	}
#ifdef SELF_CONTACTS
	int contacts;		// OGC's, as GPU XPBD's
	x += ogc_correction(c.y * grid.x + c.x, wc, contacts);
#endif
	float mu;
	vec3 surface, pushed = push_out(x, surface, mu);
	w += length(pushed - x);
	x = pushed;
#ifdef SELF_CONTACTS
	if (wc > 0.0) x = ogc_bounded(c, x);		// within its bound from the start
#endif
}
