// Last modified: 16 December 2026
// demos/common/gpu_implicit.h: implicit (backward) Euler for the mass-spring
// cloth in GLSL fragment shaders, after J. Rodriguez-Navarro and A. Susin,
// "Non structured meshes for Cloth GPU simulation using FEM", VRIPHYS 2006:
// their GPU implicit Euler and conjugate gradients (section 4), here with
// Baraff and Witkin's springs instead of their finite elements. Shared by the
// demo demos/implicit_glsl (OpenCloth_ImplicitEuler_GLSL(GPGPU)) and the
// OpenCloth app's GPU Implicit Euler method; the web app has the same in
// web/app/gpu_method.js, and opencloth::GridImplicitEuler computes the same on
// the CPU (see its header for the equations). OpenGL 3.3 core, GLEW.
//
// It runs on a gpu_cloth::GpuCloth, which holds the positions (and draws them);
// this adds the velocities and the vectors of the solver, all float textures of
// side x side texels. A step of h seconds is these passes:
//   1. b = M v + h f - h (df/dv) v, from the positions and velocities
//   2. u = A v, then x = v, r = b - u, p = r (one pass into three textures)
//   3. the reduction of r.r and b.b to one texel
//   4. 'iterations' times: u = A p; r.r, p.u, r.u, u.u reduced to one texel
//      together (log2 side passes, each adding up 2 x 2 texels); x, r and p
//      updated in one pass into three textures, with alpha and beta computed
//      in the shader from that texel, and no change once r.r <= tolerance^2 b.b.
//      A p sums the 3x3 blocks of each particle's 12 springs, computed from the
//      positions in the shader: the matrix is never stored.
//   5. x' = x + h v', then the colliders (into two textures: x and v)
//   6. 'strain_passes' passes of strain limiting (into x and v)
// and a normals pass. Nothing is read back: the CPU only sends the passes.
#pragma once

#include "gpu_cloth.h"
#include "opencloth/grid_implicit_euler.h"

#include <vector>

namespace gpu_cloth {

// the springs' 3x3 blocks times a vector, and the grid, for the shaders below
#define OPENCLOTH_GLSL_SPRINGS R"(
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
)"

// 1. b = M v + h f - h (df/dv) v (pin_tex: r pinned, g mass)
const char* kImplicitB = "#version 330 core\n" OPENCLOTH_GLSL_SPRINGS R"(
uniform sampler2D x_tex, v_tex, pin_tex;
uniform int side;
uniform vec3 rest, ks, kd, gravity, mouse;
uniform float damping, h;
uniform ivec2 drag_texel;
uniform vec3 drag_target;
out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	if (pin.r > 0.5) { frag = vec4(0.0); return; }
	vec3 x = texelFetch(x_tex, c, 0).xyz, v = texelFetch(v_tex, c, 0).xyz;
	float m = pin.g;
	vec3 f = m * (gravity + damping * v), dv = vec3(0.0);
	for (int k = 0; k < 12; k++) {
		ivec2 n = c + kNeighbours[k].xy;
		int kind = kNeighbours[k].z;
		if (Outside(n, side))
			continue;
		vec3 d = x - texelFetch(x_tex, n, 0).xyz, w = v - texelFetch(v_tex, n, 0).xyz;
		float l = length(d);
		if (l < 1e-6)
			continue;
		vec3 nrm = d / l;
		f += (-ks[kind] * (l - rest[kind]) + kd[kind] * dot(w, nrm)) * nrm;
		dv += (kd[kind] * dot(nrm, w)) * nrm;
	}
	if (c == drag_texel) {
		vec3 d = x - drag_target;
		float len = length(d);
		if (len >= 1e-6) {
			vec3 dir = d / len;
			f += (-mouse.x * min(len, mouse.z / mouse.x) + mouse.y * dot(v, dir)) * dir;
			dv += (mouse.y * dot(dir, v)) * dir;
		}
	}
	frag = vec4(m * v + h * f - h * dv, 0.0);
})";

// u = A w: M w minus the springs' blocks times the differences
const char* kMultiplyA = "#version 330 core\n" OPENCLOTH_GLSL_SPRINGS R"(
uniform sampler2D x_tex, w_tex, pin_tex;
uniform int side;
uniform vec3 rest, ks, kd, mouse;
uniform float h;
uniform ivec2 drag_texel;
uniform vec3 drag_target;
out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	if (pin.r > 0.5) { frag = vec4(0.0); return; }
	vec3 x = texelFetch(x_tex, c, 0).xyz, w = texelFetch(w_tex, c, 0).xyz;
	vec3 sum = pin.g * w;
	for (int k = 0; k < 12; k++) {
		ivec2 n = c + kNeighbours[k].xy;
		int kind = kNeighbours[k].z;
		if (Outside(n, side))
			continue;
		sum -= BlockTimes(x - texelFetch(x_tex, n, 0).xyz, rest[kind], ks[kind], kd[kind], h, w - texelFetch(w_tex, n, 0).xyz);
	}
	if (c == drag_texel)
		sum -= MouseBlockTimes(mouse, x, drag_target, h, w);
	frag = vec4(sum, 0.0);
})";

// 2. the start: x = v (0 if pinned), r = b - A v, p = r
const char* kCgStart = R"(#version 330 core
uniform sampler2D b_tex, u_tex, v_tex, pin_tex;
layout(location = 0) out vec4 x_out;
layout(location = 1) out vec4 r_out;
layout(location = 2) out vec4 p_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	bool pinned = texelFetch(pin_tex, c, 0).r > 0.5;
	vec3 r = texelFetch(b_tex, c, 0).xyz - texelFetch(u_tex, c, 0).xyz;
	x_out = vec4(pinned ? vec3(0.0) : texelFetch(v_tex, c, 0).xyz, 0.0);
	r_out = vec4(r, 0.0);
	p_out = vec4(r, 0.0);
})";

// 3./4. the first reduction: products, and the sum of 2 x 2 texels.
// mode 0: (r.r, p.u, r.u, u.u); mode 1: (r.r, p.p, 0, 0), with b bound as p
const char* kReduceFirst = R"(#version 330 core
uniform sampler2D r_tex, p_tex, u_tex;
uniform int size, mode;		// the input's side
out vec4 frag;
void main() {
	ivec2 c = 2 * ivec2(gl_FragCoord.xy);
	vec4 sum = vec4(0.0);
	for (int j = 0; j < 2; j++)
		for (int i = 0; i < 2; i++) {
			ivec2 t = c + ivec2(i, j);
			if (t.x >= size || t.y >= size)
				continue;
			vec3 r = texelFetch(r_tex, t, 0).xyz, p = texelFetch(p_tex, t, 0).xyz;
			if (mode == 1) {
				sum += vec4(dot(r, r), dot(p, p), 0.0, 0.0);
			} else {
				vec3 u = texelFetch(u_tex, t, 0).xyz;
				sum += vec4(dot(r, r), dot(p, u), dot(r, u), dot(u, u));
			}
		}
	frag = sum;
})";
const char* kReduce = R"(#version 330 core
uniform sampler2D src;
uniform int size;
out vec4 frag;
void main() {
	ivec2 c = 2 * ivec2(gl_FragCoord.xy);
	vec4 sum = vec4(0.0);
	for (int j = 0; j < 2; j++)
		for (int i = 0; i < 2; i++) {
			ivec2 t = c + ivec2(i, j);
			if (t.x < size && t.y < size)
				sum += texelFetch(src, t, 0);
		}
	frag = sum;
})";

// 4. the update of x, r and p: alpha = r.r / p.u, the new r.r = r.r - 2 alpha
// r.u + alpha^2 u.u, beta = new r.r / r.r (the paper's equations 16 to 19)
const char* kCgUpdate = R"(#version 330 core
uniform sampler2D x_tex, r_tex, p_tex, u_tex, sums, norms;
uniform float tol2;
layout(location = 0) out vec4 x_out;
layout(location = 1) out vec4 r_out;
layout(location = 2) out vec4 p_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz, r = texelFetch(r_tex, c, 0).xyz, p = texelFetch(p_tex, c, 0).xyz;
	vec4 s = texelFetch(sums, ivec2(0), 0);		// r.r, p.u, r.u, u.u
	float bb = texelFetch(norms, ivec2(0), 0).y;
	if (s.x > tol2 * bb && s.y > 0.0) {		// otherwise converged: no change
		vec3 u = texelFetch(u_tex, c, 0).xyz;
		float alpha = s.x / s.y;
		float beta = (s.x - 2.0 * alpha * s.z + alpha * alpha * s.w) / s.x;
		x += alpha * p;
		r -= alpha * u;
		p = r + beta * p;
	}
	x_out = vec4(x, 0.0);
	r_out = vec4(r, 0.0);
	p_out = vec4(p, 0.0);
})";

// 5. x' = x + h v', then the ground and the ellipsoid: pushed out, the
// velocity loses its part into the surface and 'friction' of the rest
const char* kImplicitIntegrate = R"(#version 330 core
uniform sampler2D x_tex, v_tex, pin_tex;
uniform float h, friction;
uniform ivec2 drag_texel;
uniform vec3 drag_target;
uniform mat4 ellipsoid, ellipsoid_inverse;
uniform float radius;
layout(location = 0) out vec4 x_out;
layout(location = 1) out vec4 v_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz, v = texelFetch(v_tex, c, 0).xyz;
	if (texelFetch(pin_tex, c, 0).r > 0.5) {
		v = vec3(0.0);
		if (c == drag_texel)
			x = drag_target;		// a pinned particle follows the mouse
	} else {
		x += h * v;
	}
	vec3 pushed = x;
	pushed.y = max(pushed.y, 0.0);
	vec3 local = (ellipsoid_inverse * vec4(pushed, 1.0)).xyz;
	float dist = length(local);
	if (dist < radius && dist > 0.0)
		pushed += (ellipsoid * vec4(local * ((radius - dist) / dist), 0.0)).xyz;
	vec3 push = pushed - x;
	if (dot(push, push) > 0.0) {
		vec3 n = normalize(push);
		float vn = dot(v, n);
		v = (1.0 - friction) * (v - vn * n) + max(vn, 0.0) * n;
	}
	x_out = vec4(pushed, 1.0);
	v_out = vec4(v, 0.0);
})";

// 6. one pass of strain limiting; the velocity changes by the correction / h
const char* kImplicitStrain = R"(#version 330 core
uniform sampler2D x_tex, v_tex, pin_tex;
uniform int side;
uniform vec3 rest;
uniform float max_stretch, h;
layout(location = 0) out vec4 x_out;
layout(location = 1) out vec4 v_out;
const ivec3 kNeighbours[8] = ivec3[8](
	ivec3(1, 0, 0), ivec3(0, -1, 0), ivec3(-1, 0, 0), ivec3(0, 1, 0),
	ivec3(1, -1, 1), ivec3(-1, -1, 1), ivec3(-1, 1, 1), ivec3(1, 1, 1));
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz, v = texelFetch(v_tex, c, 0).xyz;
	if (texelFetch(pin_tex, c, 0).r < 0.5) {
		vec3 correction = vec3(0.0);
		float stretched = 0.0;
		for (int k = 0; k < 8; k++) {
			ivec2 n = c + kNeighbours[k].xy;
			if (any(lessThan(n, ivec2(0))) || any(greaterThanEqual(n, ivec2(side))))
				continue;
			vec3 d = texelFetch(x_tex, n, 0).xyz - x;
			float l = length(d), limit = max_stretch * rest[kNeighbours[k].z];
			if (l > limit) {
				float share = texelFetch(pin_tex, n, 0).r > 0.5 ? 1.0 : 0.5;
				correction += (share * (l - limit) / l) * d;
				stretched += 1.0;
			}
		}
		if (stretched > 0.0) {
			x += correction / stretched;
			v += correction / (stretched * h);
		}
	}
	x_out = vec4(x, 1.0);
	v_out = vec4(v, 0.0);
})";

#undef OPENCLOTH_GLSL_SPRINGS

struct GpuImplicit {
	Target vel, vel_spare, b, u, cg[2][3], norms;	// cg: x, r, p, twice (ping-pong)
	std::vector<Target> levels;						// the reduction, down to 1 x 1
	std::vector<int> sizes;							// their sides
	GLuint b_pass = 0, multiply = 0, start = 0, reduce_first = 0, reduce = 0, update = 0, integrate = 0, strain = 0;
	int side = 0;

	// the velocities start at 0
	void Create(const GpuCloth& gpu) {
		side = gpu.side;
		const std::vector<float> zero(4 * std::size_t(side) * std::size_t(side), 0.0f);
		for (Target* t : { &vel, &vel_spare, &b, &u })
			t->Create(side, zero.data());
		for (auto& set : cg)
			for (Target& t : set)
				t.Create(side, zero.data());
		for (int s = side; s > 1;) {
			s = (s + 1) / 2;
			sizes.push_back(s);
			levels.emplace_back();
			levels.back().Create(s, nullptr);
		}
		norms.Create(1, nullptr);
		b_pass = Program(kPassVertex, kImplicitB);
		multiply = Program(kPassVertex, kMultiplyA);
		start = Program(kPassVertex, kCgStart);
		reduce_first = Program(kPassVertex, kReduceFirst);
		reduce = Program(kPassVertex, kReduce);
		update = Program(kPassVertex, kCgUpdate);
		integrate = Program(kPassVertex, kImplicitIntegrate);
		strain = Program(kPassVertex, kImplicitStrain);
	}

	void Release() {
		std::vector<Target*> all = { &vel, &vel_spare, &b, &u, &norms };
		for (auto& set : cg)
			for (Target& t : set)
				all.push_back(&t);
		for (Target& t : levels)
			all.push_back(&t);
		for (Target* t : all) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
		}
		for (GLuint p : { b_pass, multiply, start, reduce_first, reduce, update, integrate, strain })
			glDeleteProgram(p);
		*this = GpuImplicit();
	}

	// one step of 'substeps' substeps with opencloth::GridImplicitEuler's parameters
	void Step(GpuCloth& gpu, const opencloth::GridImplicitEuler& g, int substeps, opencloth::Real dt, int drag,
	          const opencloth::Vec3& target, const opencloth::Ellipsoid& e) {
		glDisable(GL_DEPTH_TEST);
		const float h = float(dt / substeps);
		const int ti = drag < 0 ? -1 : drag % side, tj = drag < 0 ? -1 : drag / side;
		float m[16], inv[16];
		for (int k = 0; k < 16; k++) { m[k] = float(e.transform.m[k]); inv[k] = float(e.inverse.m[k]); }
		auto loc = [](GLuint p, const char* name) { return glGetUniformLocation(p, name); };
		// the springs' uniforms of the two passes that use them
		for (GLuint p : { b_pass, multiply }) {
			glUseProgram(p);
			glUniform1i(loc(p, "side"), side);
			glUniform3f(loc(p, "rest"), float(g.rest()[0]), float(g.rest()[1]), float(g.rest()[2]));
			glUniform3f(loc(p, "ks"), float(g.ks(0)), float(g.ks(1)), float(g.ks(2)));
			glUniform3f(loc(p, "kd"), float(g.kd(0)), float(g.kd(1)), float(g.kd(2)));
			glUniform3f(loc(p, "mouse"), float(g.mouse.ks), float(g.mouse.kd), float(g.mouse.max_force));
			glUniform1f(loc(p, "h"), h);
			glUniform2i(loc(p, "drag_texel"), ti, tj);
			glUniform3f(loc(p, "drag_target"), float(target.x), float(target.y), float(target.z));
		}
		glUseProgram(b_pass);
		glUniform3f(loc(b_pass, "gravity"), float(g.forces.gravity.x), float(g.forces.gravity.y), float(g.forces.gravity.z));
		glUniform1f(loc(b_pass, "damping"), float(g.forces.damping));
		glUseProgram(update);
		glUniform1f(loc(update, "tol2"), float(g.tolerance * g.tolerance));
		glUseProgram(integrate);
		glUniform1f(loc(integrate, "h"), h);
		glUniform1f(loc(integrate, "friction"), float(g.friction));
		glUniform2i(loc(integrate, "drag_texel"), ti, tj);
		glUniform3f(loc(integrate, "drag_target"), float(target.x), float(target.y), float(target.z));
		glUniformMatrix4fv(loc(integrate, "ellipsoid"), 1, GL_FALSE, m);
		glUniformMatrix4fv(loc(integrate, "ellipsoid_inverse"), 1, GL_FALSE, inv);
		glUniform1f(loc(integrate, "radius"), float(e.radius));
		glUseProgram(strain);
		glUniform1i(loc(strain, "side"), side);
		glUniform3f(loc(strain, "rest"), float(g.rest()[0]), float(g.rest()[1]), float(g.rest()[2]));
		glUniform1f(loc(strain, "max_stretch"), float(g.max_stretch));
		glUniform1f(loc(strain, "h"), h);

		const GLuint pins = gpu.pins.texture;
		for (int s = 0; s < substeps; s++) {
			const GLuint x = gpu.cur.texture;
			// 1. b; 2. u = A v, then x, r, p
			gpu.Pass(b_pass, b, { { "x_tex", x }, { "v_tex", vel.texture }, { "pin_tex", pins } });
			gpu.Pass(multiply, u, { { "x_tex", x }, { "w_tex", vel.texture }, { "pin_tex", pins } });
			int k = 0;
			gpu.PassN(start, { &cg[k][0], &cg[k][1], &cg[k][2] },
			          { { "b_tex", b.texture }, { "u_tex", u.texture }, { "v_tex", vel.texture }, { "pin_tex", pins } });
			// 3. r.r and b.b
			Reduce(gpu, 1, cg[k][1].texture, b.texture, 0, &norms);
			// 4. the iterations
			for (int it = 0; it < g.iterations; it++) {
				gpu.Pass(multiply, u, { { "x_tex", x }, { "w_tex", cg[k][2].texture }, { "pin_tex", pins } });
				Reduce(gpu, 0, cg[k][1].texture, cg[k][2].texture, u.texture, nullptr);
				gpu.PassN(update, { &cg[1 - k][0], &cg[1 - k][1], &cg[1 - k][2] },
				          { { "x_tex", cg[k][0].texture }, { "r_tex", cg[k][1].texture }, { "p_tex", cg[k][2].texture },
				            { "u_tex", u.texture }, { "sums", levels.back().texture }, { "norms", norms.texture } });
				k = 1 - k;
			}
			// 5. positions and the colliders, into the spare position texture and vel_spare
			gpu.PassN(integrate, { &gpu.spare, &vel_spare },
			          { { "x_tex", x }, { "v_tex", cg[k][0].texture }, { "pin_tex", pins } });
			std::swap(gpu.cur, gpu.spare);
			std::swap(vel, vel_spare);
			// 6. strain limiting
			for (int pass = 0; g.strain_limit && pass < g.strain_passes; pass++) {
				gpu.PassN(strain, { &gpu.spare, &vel_spare },
				          { { "x_tex", gpu.cur.texture }, { "v_tex", vel.texture }, { "pin_tex", pins } });
				std::swap(gpu.cur, gpu.spare);
				std::swap(vel, vel_spare);
			}
		}
		gpu.Normals();
	}

	// the dot products of mode 0 (r, p, u) or 1 (r, b) down to one texel, the
	// last level written into 'last' if given
	void Reduce(GpuCloth& gpu, int mode, GLuint r, GLuint p, GLuint u_tex, Target* last) {
		auto loc = [](GLuint prog, const char* name) { return glGetUniformLocation(prog, name); };
		const std::size_t n = levels.size();
		glUseProgram(reduce_first);
		glUniform1i(loc(reduce_first, "size"), side);
		glUniform1i(loc(reduce_first, "mode"), mode);
		Target* out = (n == 1 && last) ? last : &levels[0];
		gpu.PassN(reduce_first, { out }, { { "r_tex", r }, { "p_tex", p }, { "u_tex", u_tex ? u_tex : p } }, sizes[0], sizes[0]);
		for (std::size_t k = 1; k < n; k++) {
			glUseProgram(reduce);
			glUniform1i(loc(reduce, "size"), sizes[k - 1]);
			out = (k == n - 1 && last) ? last : &levels[k];
			gpu.PassN(reduce, { out }, { { "src", levels[k - 1].texture } }, sizes[k], sizes[k]);
		}
	}
};

}	// namespace gpu_cloth
