// Last modified: 1 January 2027
// shaders/implicit_euler/multiply.frag: GPU Implicit Euler, the product A w (the matrix is never stored)
// u = A w: M w minus the springs' blocks times the differences
// Compiled with FEM, GPU Corotated FEM's (#52): M (1 + h alpha) w plus
// (h beta + h^2) times the corotated membranes' K' w (fem/membrane.glsl); the
// springs with ks and kd 0 (all but the bending ones) are skipped. Compiled
// with TETS, GPU Corotated FEM on a soft body (#81): M (1 + h alpha) w plus
// (h beta + h^2) times the corotated tetrahedra's K' w (fem/tetrahedra.glsl),
// no springs. Compiled with CELLS, GPU Meshless Cloth (#90): the same with
// the meshless shell's R K R^T w, its blocks assembled once a substep
// (meshless_cloth/cells.glsl's cells_product).
// Compiled with SELF_CONTACTS (#96, OGC's contact model): plus h^2 times the
// cloth's contacts' blocks times w (collision/ogc_implicit.glsl; v_tex, the
// velocities, for their friction).
#include "implicit_euler/springs.glsl"
uniform sampler2D x_tex, w_tex, pin_tex;
#include "common/grid.glsl"
uniform vec3 rest, ks, kd, mouse;
uniform float h;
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
#if defined(FEM) || defined(TETS) || defined(CELLS)
uniform vec2 damping;		// alpha (1/s), beta (s)
#endif
#ifdef SELF_CONTACTS
uniform sampler2D v_tex;
#define OGC_PRODUCT w_tex
#include "collision/ogc_implicit.glsl"
#endif
layout(location = 0) out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	ivec2 rows = layer_rows(c);		// c's layer
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	if (pin.r > 0.5) { frag = vec4(0.0); return; }
	vec3 x = texelFetch(x_tex, c, 0).xyz, w = texelFetch(w_tex, c, 0).xyz;
#ifdef FEM
	vec3 sum = pin.g * (1.0 + h * damping.x) * w + (h * damping.y + h * h) * membranes(c, rows, x_tex, w_tex, true);
#elif defined(TETS)
	vec3 sum = pin.g * (1.0 + h * damping.x) * w + (h * damping.y + h * h) * tetrahedra(c, x_tex, w_tex, true);
#elif defined(CELLS)
	vec3 sum = pin.g * (1.0 + h * damping.x) * w + (h * damping.y + h * h) * cells_product(c, w_tex);
#else
	vec3 sum = pin.g * w;
#endif
#if !defined(TETS) && !defined(CELLS)
	for (int k = 0; k < 12; k++) {
		ivec2 n = c + kNeighbours[k].xy;
		int kind = kNeighbours[k].z;
		if (off_layer(rows, n) || (ks[kind] == 0.0 && kd[kind] == 0.0))
			continue;
		sum -= BlockTimes(x - texelFetch(x_tex, n, 0).xyz, rest[kind], ks[kind], kd[kind], h, w - texelFetch(w_tex, n, 0).xyz);
	}
#endif
	if (c == drag_texel)
		sum -= MouseBlockTimes(mouse, x, drag_target, h, w);
#ifdef SELF_CONTACTS
	int count;
	sum += (h * h) * ogc_implicit(c.y * grid.x + c.x, count);
#endif
	frag = vec4(sum, 0.0);
}
