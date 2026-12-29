// Last modified: 29 December 2026
// shaders/implicit_euler/b.frag: GPU Implicit Euler, the right-hand side b
// 1. b = M v + h f - h (df/dv) v (pin_tex: r pinned, g mass)
// Compiled with FEM, GPU Corotated FEM's (#52): f also has the corotated
// membranes' forces (fem/membrane.glsl); the springs with ks and kd 0 (all
// but the bending ones) are skipped. Compiled with TETS, GPU Corotated FEM
// on a soft body (#81): no springs (no grid), f has the corotated tetrahedra's
// forces (fem/tetrahedra.glsl). Compiled with CELLS, GPU Meshless Cloth
// (#90): no springs, f has the meshless shell's cells' forces
// (meshless_cloth/cells.glsl). Compiled with SELF_CONTACTS (#96, OGC's
// contact model): f also has the cloth's contacts with itself (collision/
// ogc_implicit.glsl, the search's lists).
#include "implicit_euler/springs.glsl"
uniform sampler2D x_tex, v_tex, pin_tex;
#include "common/grid.glsl"
uniform vec3 rest, ks, kd, gravity, mouse;
uniform float damping, h;
#include "common/drag.glsl"
#ifdef FEM
#include "common/triangles.glsl"
#include "fem/membrane.glsl"
#endif
// (lists.glsl outside the #ifdefs: an include is put in once, the first time)
#include "common/lists.glsl"
#ifdef TETS
#include "fem/tetrahedra.glsl"
#endif
#ifdef CELLS
#include "meshless_cloth/cells.glsl"
#endif
#ifdef SELF_CONTACTS
#include "collision/ogc_implicit.glsl"
#endif
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	ivec2 rows = layer_rows(c);		// c's layer
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	if (pin.r > 0.5) { frag = vec4(0.0); return; }
	vec3 x = texelFetch(x_tex, c, 0).xyz, v = texelFetch(v_tex, c, 0).xyz;
	float m = pin.g;
	vec3 f = m * (gravity + damping * v), dv = vec3(0.0);
#if defined(TETS)
	f += tetrahedra(c, x_tex, x_tex, false);
#elif defined(CELLS)
	f += cells(c, x_tex, x_tex, false);
#else
	for (int k = 0; k < 12; k++) {
		ivec2 n = c + kNeighbours[k].xy;
		int kind = kNeighbours[k].z;
		if (off_layer(rows, n) || (ks[kind] == 0.0 && kd[kind] == 0.0))
			continue;
		vec3 d = x - texelFetch(x_tex, n, 0).xyz, w = v - texelFetch(v_tex, n, 0).xyz;
		float l = length(d);
		if (l < 1e-6)
			continue;
		vec3 nrm = d / l;
		f += (-ks[kind] * (l - rest[kind]) + kd[kind] * dot(w, nrm)) * nrm;
		dv += (kd[kind] * dot(nrm, w)) * nrm;
	}
#endif
#ifdef FEM
	f += membranes(c, rows, x_tex, x_tex, false);
#endif
	if (c == drag_texel) {
		vec3 d = x - drag_target;
		float len = length(d);
		if (len >= 1e-6) {
			vec3 dir = d / len;
			f += (-mouse.x * min(len, mouse.z / mouse.x) + mouse.y * dot(v, dir)) * dir;
			dv += (mouse.y * dot(dir, v)) * dir;
		}
	}
#ifdef SELF_CONTACTS
	int count;
	f += ogc_implicit(c.y * grid.x + c.x, count);
#endif
	frag = vec4(m * v + h * f - h * dv, 0.0);
}
