// Last modified: 24 December 2026
// demos/common/gpu_reduce.h: sums over a GpuCloth's textures down to one
// texel, for the GPU methods with a linear system or a global quantity: the
// conjugate gradients' dot products (GPU Implicit Euler, GPU IMEX) and GPU
// IMEX's corrector (the centre of mass, the angular momentum, the inertia
// tensor). The shaders are shaders/linear_algebra/reduce*.frag and
// sum_rows.frag; web/app/gpu_method.js has the same (makeReduction,
// reduceTo).
#pragma once

#include "gpu_cloth.h"

#include <vector>

namespace gpu_cloth {

struct GpuReduction {
	std::vector<Target> levels;				// down to 1 x 1, each half the last's width and height
	std::vector<int> widths, heights;		// their sizes
	Target row_sums;						// 1 x height: the two-pass path's rows
	GLuint reduce_first = 0, reduce = 0, reduce_rows = 0, sum_rows = 0;
	int width = 0, height = 0;				// the input's

	void Create(int w, int h) {
		width = w;
		height = h;
		for (int lw = w, lh = h; lw > 1 || lh > 1;) {
			lw = (lw + 1) / 2;
			lh = (lh + 1) / 2;
			widths.push_back(lw);
			heights.push_back(lh);
			levels.emplace_back();
			levels.back().Create(lw, lh, nullptr);
		}
		row_sums.Create(1, h, nullptr);
		reduce_first = Program(kPassVertex, gpu_shaders::kLinearAlgebraReduceFirst);
		reduce = Program(kPassVertex, gpu_shaders::kLinearAlgebraReduce);
		reduce_rows = Program(kPassVertex, gpu_shaders::kLinearAlgebraReduceRows);
		sum_rows = Program(kPassVertex, gpu_shaders::kLinearAlgebraSumRows);
	}
	void Release() {
		std::vector<Target*> all = { &row_sums };
		for (Target& t : levels)
			all.push_back(&t);
		for (Target* t : all) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
		}
		for (GLuint p : { reduce_first, reduce, reduce_rows, sum_rows })
			glDeleteProgram(p);
		*this = GpuReduction();
	}
	// the last level's texture (the sums, if Reduce had no 'last')
	GLuint result() const { return levels.back().texture; }

	// mode 0: the dot products (r.r, p.u, r.u, u.u); 1: (r.r, b.b, 0, 0) with b
	// as p; 2: the sum of r's texels. Down to one texel, written into 'last'
	// if given: in two passes up to kTwoPasses particles, in log2 passes of
	// 2 x 2 texels for larger cloths
	static const std::size_t kTwoPasses = 16384;
	void Reduce(GpuCloth& gpu, int mode, GLuint r, GLuint p, GLuint u_tex, Target* last) {
		auto loc = [&](GLuint prog, const char* name) { return gpu.Uniform(prog, name); };
		if (!p) p = r;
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
