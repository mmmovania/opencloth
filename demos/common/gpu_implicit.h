// Last modified: 23 December 2026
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
//      together (two passes: each row's sum, then the rows'; log2 side
//      passes of 2 x 2 texels above 16384 particles); x, r and p
//      updated in one pass into three textures, with alpha and beta computed
//      in the shader from that texel, and no change once r.r <= tolerance^2 b.b.
//      A p sums the 3x3 blocks of each particle's 12 springs, computed from the
//      positions in the shader: the matrix is never stored.
//   5. x' = x + h v', then the obstacles (into two textures: x and v)
//   6. 'strain_passes' passes of strain limiting (into x and v)
// and a normals pass. Nothing is read back: the CPU only sends the passes.
// A pass costs about 10 us of overhead on desktop GPUs, more than the work at
// these sizes, so the passes are few: 4 an iteration, the CG's three textures
// in fixed framebuffers (no reattaching), the uniform locations cached.
#pragma once

#include "gpu_cloth.h"
#include "opencloth/grid_implicit_euler.h"

#include <vector>

namespace gpu_cloth {

// the passes' fragment shaders: shaders/implicit_euler/ and
// shaders/linear_algebra/, through gpu_shaders.h (the same files as the web app's)

struct GpuImplicit {
	Target vel, vel_spare, b, u, cg[2][3], norms, row_sums;	// cg: x, r, p, twice (ping-pong)
	std::vector<Target> levels;						// the reduction, down to 1 x 1
	std::vector<int> widths, heights;				// their sizes
	GLuint b_pass = 0, multiply = 0, start = 0, reduce_first = 0, reduce = 0, reduce_rows = 0, sum_rows = 0, update = 0, integrate = 0, strain = 0;
	GLuint cg_framebuffer[2] = { 0, 0 };				// x, r, p of each set attached once
	int width = 0, height = 0, rows = 0;			// as the GpuCloth's

	// the velocities start at 0
	void Create(const GpuCloth& gpu) {
		width = gpu.width;
		height = gpu.height;
		rows = gpu.rows;
		const std::vector<float> zero(4 * std::size_t(width) * std::size_t(height), 0.0f);
		for (Target* t : { &vel, &vel_spare, &b, &u })
			t->Create(width, height, zero.data());
		for (auto& set : cg)
			for (Target& t : set)
				t.Create(width, height, zero.data());
		// the reduction: each level half the last's width and height, down to 1 x 1
		for (int w = width, h = height; w > 1 || h > 1;) {
			w = (w + 1) / 2;
			h = (h + 1) / 2;
			widths.push_back(w);
			heights.push_back(h);
			levels.emplace_back();
			levels.back().Create(w, h, nullptr);
		}
		norms.Create(1, 1, nullptr);
		b_pass = Program(kPassVertex, gpu_shaders::kImplicitEulerB);
		multiply = Program(kPassVertex, gpu_shaders::kImplicitEulerMultiply);
		start = Program(kPassVertex, gpu_shaders::kLinearAlgebraCgStart);
		reduce_first = Program(kPassVertex, gpu_shaders::kLinearAlgebraReduceFirst);
		reduce = Program(kPassVertex, gpu_shaders::kLinearAlgebraReduce);
		reduce_rows = Program(kPassVertex, gpu_shaders::kLinearAlgebraReduceRows);
		sum_rows = Program(kPassVertex, gpu_shaders::kLinearAlgebraSumRows);
		row_sums.Create(1, height, nullptr);
		glGenFramebuffers(2, cg_framebuffer);
		for (int k = 0; k < 2; k++) {
			glBindFramebuffer(GL_FRAMEBUFFER, cg_framebuffer[k]);
			for (int m = 0; m < 3; m++)
				glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + m), GL_TEXTURE_2D, cg[k][m].texture, 0);
		}
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		update = Program(kPassVertex, gpu_shaders::kLinearAlgebraCgUpdate);
		integrate = Program(kPassVertex, gpu_shaders::kImplicitEulerIntegrate);
		strain = Program(kPassVertex, gpu_shaders::kImplicitEulerStrainLimit);
	}

	void Release() {
		std::vector<Target*> all = { &vel, &vel_spare, &b, &u, &norms, &row_sums };
		for (auto& set : cg)
			for (Target& t : set)
				all.push_back(&t);
		for (Target& t : levels)
			all.push_back(&t);
		for (Target* t : all) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
		}
		for (GLuint p : { b_pass, multiply, start, reduce_first, reduce, reduce_rows, sum_rows, update, integrate, strain })
			glDeleteProgram(p);
		glDeleteFramebuffers(2, cg_framebuffer);
		*this = GpuImplicit();
	}

	// one step of 'substeps' substeps with opencloth::GridImplicitEuler's parameters
	// ... with the obstacles 'o' (gpu_obstacles.h; the 0.1 demos': Obstacles::Ellipsoid(e, friction))
	void Step(GpuCloth& gpu, const opencloth::GridImplicitEuler& g, int substeps, opencloth::Real dt, int drag,
	          const opencloth::Vec3& target, const gpu_obstacles::Obstacles& o) {
		glDisable(GL_DEPTH_TEST);
		gpu.Forget();		// the drawing and the panel used OpenGL since the last step
		const float h = float(dt / substeps);
		const int ti = drag < 0 ? -1 : drag % width, tj = drag < 0 ? -1 : drag / width;
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		// the springs' uniforms of the two passes that use them
		for (GLuint p : { b_pass, multiply }) {
			gpu.Use(p);
			glUniform2i(loc(p, "grid"), width, rows);
			glUniform3f(loc(p, "rest"), float(g.rest()[0]), float(g.rest()[1]), float(g.rest()[2]));
			glUniform3f(loc(p, "ks"), float(g.ks(0)), float(g.ks(1)), float(g.ks(2)));
			glUniform3f(loc(p, "kd"), float(g.kd(0)), float(g.kd(1)), float(g.kd(2)));
			glUniform3f(loc(p, "mouse"), float(g.mouse.ks), float(g.mouse.kd), float(g.mouse.max_force));
			glUniform1f(loc(p, "h"), h);
			glUniform2i(loc(p, "drag_texel"), ti, tj);
			glUniform3f(loc(p, "drag_target"), float(target.x), float(target.y), float(target.z));
		}
		gpu.Use(b_pass);
		glUniform3f(loc(b_pass, "gravity"), float(g.forces.gravity.x), float(g.forces.gravity.y), float(g.forces.gravity.z));
		glUniform1f(loc(b_pass, "damping"), float(g.forces.damping));
		gpu.Use(update);
		glUniform1f(loc(update, "tol2"), float(g.tolerance * g.tolerance));
		gpu.Use(integrate);
		glUniform1f(loc(integrate, "h"), h);
		glUniform2i(loc(integrate, "drag_texel"), ti, tj);
		glUniform3f(loc(integrate, "drag_target"), float(target.x), float(target.y), float(target.z));
		o.Set(integrate, loc);
		const GLint held_time = loc(integrate, "held_time");
		gpu.Use(strain);
		glUniform2i(loc(strain, "grid"), width, rows);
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
			gpu.PassTo(cg_framebuffer[k], 3, start,
			          { { "b_tex", b.texture }, { "u_tex", u.texture }, { "v_tex", vel.texture }, { "pin_tex", pins } });
			// 3. r.r and b.b
			Reduce(gpu, 1, cg[k][1].texture, b.texture, 0, &norms);
			// 4. the iterations
			for (int it = 0; it < g.iterations; it++) {
				gpu.Pass(multiply, u, { { "x_tex", x }, { "w_tex", cg[k][2].texture }, { "pin_tex", pins } });
				Reduce(gpu, 0, cg[k][1].texture, cg[k][2].texture, u.texture, nullptr);
				gpu.PassTo(cg_framebuffer[1 - k], 3, update,
				          { { "x_tex", cg[k][0].texture }, { "r_tex", cg[k][1].texture }, { "p_tex", cg[k][2].texture },
				            { "u_tex", u.texture }, { "sums", levels.back().texture }, { "norms", norms.texture } });
				k = 1 - k;
			}
			// 5. positions and the obstacles, into the spare position texture and
			// vel_spare; the held particles where they are at the substep's end
			gpu.Use(integrate);
			glUniform1f(held_time, o.time + float(s + 1) * h);
			gpu.PassN(integrate, { &gpu.spare, &vel_spare },
			          { { "x_tex", x }, { "v_tex", cg[k][0].texture }, { "pin_tex", pins }, { "held_tex", gpu.held.texture } });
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
	// last level written into 'last' if given: in two passes up to
	// kTwoPasses particles, in log2 passes of 2 x 2 texels for larger cloths
	static const std::size_t kTwoPasses = 16384;
	void Reduce(GpuCloth& gpu, int mode, GLuint r, GLuint p, GLuint u_tex, Target* last) {
		auto loc = [&](GLuint prog, const char* name) { return gpu.Uniform(prog, name); };
		const std::size_t n = levels.size();
		// a cloth of the apps' sizes: two passes, the rows, then their sums
		if (std::size_t(width) * std::size_t(height) <= kTwoPasses) {
			gpu.Use(reduce_rows);
			glUniform2i(loc(reduce_rows, "size"), width, height);
			glUniform1i(loc(reduce_rows, "mode"), mode);
			gpu.PassTo(row_sums.framebuffer, 1, reduce_rows, { { "r_tex", r }, { "p_tex", p }, { "u_tex", u_tex ? u_tex : p } }, 1, height);
			gpu.Use(sum_rows);
			glUniform1i(loc(sum_rows, "rows"), height);
			Target* out = last ? last : &levels.back();
			gpu.PassTo(out->framebuffer, 1, sum_rows, { { "src", row_sums.texture } }, 1, 1);
			return;
		}
		gpu.Use(reduce_first);
		glUniform2i(loc(reduce_first, "size"), width, height);
		glUniform1i(loc(reduce_first, "mode"), mode);
		Target* out = (n == 1 && last) ? last : &levels[0];
		gpu.PassN(reduce_first, { out }, { { "r_tex", r }, { "p_tex", p }, { "u_tex", u_tex ? u_tex : p } }, widths[0], heights[0]);
		for (std::size_t k = 1; k < n; k++) {
			gpu.Use(reduce);
			glUniform2i(loc(reduce, "size"), widths[k - 1], heights[k - 1]);
			out = (k == n - 1 && last) ? last : &levels[k];
			gpu.PassN(reduce, { out }, { { "src", levels[k - 1].texture } }, widths[k], heights[k]);
		}
	}
};

}	// namespace gpu_cloth
