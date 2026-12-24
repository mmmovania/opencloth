// Last modified: 24 December 2026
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
#include "common/grid.glsl"
#include "common/triangles.glsl"
uniform sampler2D x_tex, before_tex, y_tex, pin_tex;
uniform sampler2D tri0_tex, tri1_tex, area_tex;		// each quad's triangles' Dm^-1 and areas, at its first corner
uniform vec3 rest;			// the springs' rest lengths: structural, shear, bending
uniform vec3 spring_w;		// their weights (ks, N/m; 0: none)
uniform float triangle_w;	// the triangles' weight per area, 2 mu (0: none)
uniform float h, omega;
uniform bool last;
#include "collision/obstacles.glsl"
layout(location = 0) out vec4 frag;
// a unit vector perpendicular to u
vec3 any_perpendicular(vec3 u) { return normalize(cross(u, abs(u.x) < 0.6 ? vec3(1.0, 0.0, 0.0) : vec3(0.0, 1.0, 0.0))); }
// the 3 x 2 F's nearest rotation (opencloth::PolarRotation: F^T F's
// eigenvectors in closed form)
void polar_rotation(vec3 f[2], out vec3 r[2]) {
	float a = dot(f[0], f[0]), b = dot(f[0], f[1]), d = dot(f[1], f[1]);
	float angle = (b == 0.0 && a == d) ? 0.0 : 0.5 * atan(2.0 * b, a - d);		// GLSL leaves atan(0, 0) undefined; atan2 gives 0
	float c = cos(angle), s = sin(angle);
	vec3 u0 = c * f[0] + s * f[1], u1 = -s * f[0] + c * f[1];
	float l0 = length(u0);
	u0 = l0 > 0.0 ? u0 / l0 : vec3(1.0, 0.0, 0.0);
	u1 = u1 - dot(u1, u0) * u0;
	float l1 = length(u1);
	u1 = l1 > 1e-9 * (l0 + 1e-30) ? u1 / l1 : any_perpendicular(u0);
	r[0] = c * u0 - s * u1;
	r[1] = s * u0 + c * u1;
}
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
		x = omega * ((y + (b - off) / diag) - before) + before;
	}
	float w = 0.0;
	if (last) {		// the obstacles (gpu_obstacles.h), the push in w
		float mu;
		vec3 surface, pushed = push_out(x, surface, mu);
		w = length(pushed - x);
		x = pushed;
	}
	frag = vec4(x, w);
}
