// Last modified: 29 December 2026
// shaders/pd/iterate.frag: GPU PD (projective dynamics, Bouaziz et al. 2014;
// Liu et al. 2013), one iteration (Wang 2015): the local step's projections
// and one Jacobi sweep of the global step at once, then Chebyshev's blend, as
// opencloth::GridPd::Sweep and Step. For a free particle i, from the iterate
// x^k (x_tex):
//   b_i  = sum over its springs   w (rest (x_i - x_l) / |x_i - x_l| - (y_i - y_l))
//        + sum over its triangles w sum_j c_i[j] (R_j - F(y)_j)     (R: F(x)'s nearest rotation)
//   A_ii = m_i / h^2 + sum w + sum w |c_i|^2,  A_il = -w (springs), w c_i . c_l (triangles)
//   x^_i = y_i + (b_i - sum_{l != i, free} A_il (x_l - y_l)) / A_ii
//   x^(k+1)_i = omega (x^_i - x^(k-1)_i) + x^(k-1)_i                 (before_tex: x^(k-1))
// A pinned particle stays at y. The last iteration ('last') then pushes the
// positions out of the obstacles, w their push (for the friction).
// With SELF_CONTACTS (#96, OGC's contact model) the particle's contacts with
// the cloth itself are projective terms too (collision/ogc_projection.glsl,
// at x^k): their 3 x 3 block joins A_ii (so the sweep solves a 3 x 3 system),
// their parts join b and the neighbours' sum. A particle with contacts takes
// the sweep's x^ as it is (omega 1): the spectral radius Chebyshev's omega
// comes from is the springs', not the contacts'. Every iteration ends with
// the particle within its displacement bound from the substep's start
// (start_tex; collision/ogc_bounds.glsl), after the obstacles.
#include "common/grid.glsl"
#include "common/triangles.glsl"
#include "common/rotation.glsl"
uniform sampler2D x_tex, before_tex, y_tex, pin_tex;
uniform sampler2D tri0_tex, tri1_tex, area_tex;		// each quad's triangles' Dm^-1 and areas, at its first corner
uniform vec3 rest;			// the springs' rest lengths: structural, shear, bending
uniform vec3 spring_w;		// their weights (ks, N/m; 0: none)
uniform float triangle_w;	// the triangles' weight per area, 2 mu (0: none)
uniform float h, omega;
uniform bool last;
#include "collision/obstacles.glsl"
#ifdef SELF_CONTACTS
uniform sampler2D start_tex;		// the substep's start
#include "collision/ogc_projection.glsl"
#endif
layout(location = 0) out vec4 frag;
bool free_particle(ivec2 t) { return texelFetch(pin_tex, t, 0).r < 0.5; }
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 y = texelFetch(y_tex, c, 0).xyz, x;
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	if (pin.r > 0.5) {
		x = y;
	} else {
		ivec2 rows = layer_rows(c);
		vec3 xi = texelFetch(x_tex, c, 0).xyz, b = vec3(0.0), off = vec3(0.0);
		float diag = pin.g / (h * h);
		for (int k = 0; k < 12; k++) {		// the springs
			ivec2 n = c + kNeighbours[k].xy;
			float w = spring_w[kNeighbours[k].z];
			if (!(w > 0.0) || off_layer(rows, n))
				continue;
			vec3 xl = texelFetch(x_tex, n, 0).xyz, yl = texelFetch(y_tex, n, 0).xyz;
			vec3 d = xi - xl;
			float len = length(d);
			vec3 target = len > 1e-12 ? (rest[kNeighbours[k].z] / len) * d : vec3(0.0);
			b += w * (target - (y - yl));
			diag += w;
			if (free_particle(n))
				off -= w * (xl - yl);
		}
		if (triangle_w > 0.0)
			for (int g = 0; g < 8; g++) {		// the triangles holding c: one in each group
				ivec2 q[3], first;
				int t = g % 2;
				if (!group_triangle(c, rows, ivec2((g / 2) % 2, g / 4), t, q, first))
					continue;
				float w = triangle_w * (t == 0 ? texelFetch(area_tex, first, 0).x : texelFetch(area_tex, first, 0).y);
				if (!(w > 0.0))
					continue;
				vec4 dm = t == 0 ? texelFetch(tri0_tex, first, 0) : texelFetch(tri1_tex, first, 0);
				vec2 cc[3];		// vertex m's part of F's columns
				cc[0] = vec2(-(dm.x + dm.z), -(dm.y + dm.w));
				cc[1] = dm.xy;
				cc[2] = dm.zw;
				vec3 xs[3], ys[3], f[2], fy[2], r[2];
				for (int m = 0; m < 3; m++) { xs[m] = texelFetch(x_tex, q[m], 0).xyz; ys[m] = texelFetch(y_tex, q[m], 0).xyz; }
				for (int j = 0; j < 2; j++) {
					f[j] = vec3(0.0);
					fy[j] = vec3(0.0);
					for (int m = 0; m < 3; m++) { f[j] += cc[m][j] * xs[m]; fy[j] += cc[m][j] * ys[m]; }
				}
				polar_rotation(f, r);
				int o = q[0] == c ? 0 : q[1] == c ? 1 : 2;
				vec3 sum = vec3(0.0);
				for (int j = 0; j < 2; j++) sum += cc[o][j] * (r[j] - fy[j]);
				b += w * sum;
				diag += w * (cc[o].x * cc[o].x + cc[o].y * cc[o].y);
				for (int m = 0; m < 3; m++)
					if (m != o && free_particle(q[m]))
						off += (w * (cc[o].x * cc[m].x + cc[o].y * cc[m].y)) * (xs[m] - ys[m]);
			}
		vec3 before = texelFetch(before_tex, c, 0).xyz;
#ifdef SELF_CONTACTS
		mat3 ca;
		vec3 cb, coff;
		if (ogc_projection(c.y * grid.x + c.x, ca, cb, coff) > 0)
			x = y + inverse(mat3(diag) + ca) * (b + cb - off - coff);
		else
#endif
		x = omega * ((y + (b - off) / diag) - before) + before;
	}
	float w = 0.0;
	if (last) {		// the obstacles (gpu_obstacles.h), the push in w
		float mu;
		vec3 surface, pushed = push_out(x, surface, mu);
		w = length(pushed - x);
		x = pushed;
	}
#ifdef SELF_CONTACTS
	if (pin.r < 0.5) x = ogc_bounded(c, x);
#endif
	frag = vec4(x, w);
}
