// Last modified: 23 December 2026
// demos/common/gpu_blocks.h: the building blocks of the GPU collision and
// solvers of 0.6 (#74), in GLSL fragment shaders (OpenGL 3.3 core, GLEW). A
// fragment shader writes only its own texel and reads any; these give it what
// it lacks:
//   - ScatterAdd: many contributions added into the texels they name, by
//     drawing each as a point with additive blending into a float texture (the
//     GPU adds them up), or, where float textures cannot be blended (WebGL2
//     without EXT_float_blend), by sorting the contributions by their texel
//     and summing each texel's run (Gather).
//   - BitonicSort: (key, value) pairs in a texture sorted by key in
//     log2(n) (log2(n) + 1) / 2 passes (Batcher 1968); the base of the spatial
//     hash. LowerBound: for each texel k of a table, the first sorted pair with
//     key >= k (a cell's first particle), by binary search.
//   - Field3D: a grid of samples (opencloth::SdfCollider's) in a 3D texture,
//     interpolated by hand from texelFetch (shaders/collision/field3d.glsl), since float
//     textures are not filtered everywhere; the gradient by central differences.
// The shaders are in shaders/ (blocks/, collision/field3d.glsl), the same files as the web app's, through gpu_shaders.h.
// demos/gpu_checks checks each against the CPU; the web app has the same in
// web/app/gpu_blocks.js.
#pragma once

#include "gpu_cloth.h"
#include "gpu_shaders.h"
#include "opencloth/mesh_collider.h"

#include <cmath>
#include <vector>

namespace gpu_blocks {

using gpu_cloth::Program;
using gpu_cloth::kPassVertex;

// an w x h texture of float texels (1, 2 or 4 channels), with a framebuffer
struct Texture {
	GLuint texture = 0, framebuffer = 0;
	int w = 0, h = 0;
	void Create(int w_, int h_, int channels, const float* data) {
		w = w_; h = h_;
		const GLenum internal = channels == 1 ? GL_R32F : channels == 2 ? GL_RG32F : GL_RGBA32F;
		const GLenum format = channels == 1 ? GL_RED : channels == 2 ? GL_RG : GL_RGBA;
		glGenTextures(1, &texture);
		glBindTexture(GL_TEXTURE_2D, texture);
		glTexImage2D(GL_TEXTURE_2D, 0, GLint(internal), w, h, 0, format, GL_FLOAT, data);
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
		glGenFramebuffers(1, &framebuffer);
		glBindFramebuffer(GL_FRAMEBUFFER, framebuffer);
		glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, texture, 0);
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
	}
	void Release() {
		glDeleteTextures(1, &texture);
		glDeleteFramebuffers(1, &framebuffer);
		*this = Texture();
	}
	// the texels back on the CPU, 'channels' floats each
	std::vector<float> Read(int channels) const {
		std::vector<float> out(std::size_t(w) * std::size_t(h) * std::size_t(channels));
		glBindFramebuffer(GL_FRAMEBUFFER, framebuffer);
		glPixelStorei(GL_PACK_ALIGNMENT, 1);
		glReadPixels(0, 0, w, h, channels == 1 ? GL_RED : channels == 2 ? GL_RG : GL_RGBA, GL_FLOAT, out.data());
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		return out;
	}
};

// draws the full-screen triangle with 'program' into 'target'
inline void Pass(GLuint program, GLuint vao, const Texture& target) {
	glBindFramebuffer(GL_FRAMEBUFFER, target.framebuffer);
	glViewport(0, 0, target.w, target.h);
	glUseProgram(program);
	glBindVertexArray(vao);
	glDrawArrays(GL_TRIANGLES, 0, 3);
}
inline void Bind(GLuint program, const char* name, int unit, GLuint texture, GLenum kind = GL_TEXTURE_2D) {
	glActiveTexture(GLenum(GL_TEXTURE0 + unit));
	glBindTexture(kind, texture);
	glUniform1i(glGetUniformLocation(program, name), unit);
}

// ---------------------------------------------------------------- 3D fields
// a grid of samples (an SdfCollider's) in a 3D texture, read by collision/field3d.glsl
struct Field3D {
	GLuint texture = 0;
	int nx = 0, ny = 0, nz = 0;
	float cell = 1, origin[3] = { 0, 0, 0 };
	void Create(const opencloth::SdfCollider& sdf) {
		nx = sdf.nx(); ny = sdf.ny(); nz = sdf.nz();
		cell = float(sdf.cell());
		origin[0] = float(sdf.origin().x); origin[1] = float(sdf.origin().y); origin[2] = float(sdf.origin().z);
		std::vector<float> v(sdf.values().begin(), sdf.values().end());
		glGenTextures(1, &texture);
		glBindTexture(GL_TEXTURE_3D, texture);
		glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
		glTexImage3D(GL_TEXTURE_3D, 0, GL_R32F, nx, ny, nz, 0, GL_RED, GL_FLOAT, v.data());
		glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
		glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
		glBindTexture(GL_TEXTURE_3D, 0);
	}
	// binds the texture to 'unit' and sets collision/field3d.glsl's uniforms of 'program'
	void Use(GLuint program, int unit) const {
		Bind(program, "field_tex", unit, texture, GL_TEXTURE_3D);
		glUniform3f(glGetUniformLocation(program, "field_origin"), origin[0], origin[1], origin[2]);
		glUniform1f(glGetUniformLocation(program, "field_cell"), cell);
		glUniform3i(glGetUniformLocation(program, "field_dims"), nx, ny, nz);
	}
	void Release() { glDeleteTextures(1, &texture); *this = Field3D(); }
};

// ---------------------------------------------------------------- the blocks
struct Blocks {
	GLuint vao = 0, scatter = 0, gather = 0, bitonic = 0, lower_bound = 0;
	Texture spare;			// ping-pong for the sort

	void Create() {
		glGenVertexArrays(1, &vao);
		scatter = Program(gpu_shaders::kBlocksScatterVertex, gpu_shaders::kBlocksScatterFragment);
		gather = Program(kPassVertex, gpu_shaders::kBlocksGather);
		bitonic = Program(kPassVertex, gpu_shaders::kBlocksBitonic);
		lower_bound = Program(kPassVertex, gpu_shaders::kBlocksLowerBound);
	}
	void Release() {
		for (GLuint p : { scatter, gather, bitonic, lower_bound }) glDeleteProgram(p);
		glDeleteVertexArrays(1, &vao);
		spare.Release();
		*this = Blocks();
	}

	// adds the 'count' contributions of 'values' (RGBA, row by row) into the
	// texels of 'target' (RGBA) that 'targets' (r) names; 'clear' first
	void ScatterAdd(Texture& target, const Texture& values, const Texture& targets, int count, bool clear) {
		glBindFramebuffer(GL_FRAMEBUFFER, target.framebuffer);
		glViewport(0, 0, target.w, target.h);
		if (clear) {
			glClearColor(0, 0, 0, 0);
			glClear(GL_COLOR_BUFFER_BIT);
		}
		glUseProgram(scatter);
		Bind(scatter, "values", 0, values.texture);
		Bind(scatter, "targets", 1, targets.texture);
		glUniform1i(glGetUniformLocation(scatter, "source_w"), values.w);
		glUniform2i(glGetUniformLocation(scatter, "target_size"), target.w, target.h);
		glEnable(GL_BLEND);
		glBlendFunc(GL_ONE, GL_ONE);
		glBlendEquation(GL_FUNC_ADD);
		glBindVertexArray(vao);
		glDrawArrays(GL_POINTS, 0, count);
		glDisable(GL_BLEND);
	}

	// sorts the (key, value) pairs of 'pairs' (RG, a power of two texels;
	// padding keys above every real one) by key, then value; returns the passes
	int Sort(Texture& pairs) {
		const int n = pairs.w * pairs.h;
		if (spare.w != pairs.w || spare.h != pairs.h) {
			spare.Release();
			spare.Create(pairs.w, pairs.h, 2, nullptr);
		}
		glUseProgram(bitonic);
		const GLint lk = glGetUniformLocation(bitonic, "k"), lj = glGetUniformLocation(bitonic, "j");
		int passes = 0;
		for (int k = 2; k <= n; k <<= 1)
			for (int j = k >> 1; j > 0; j >>= 1) {
				glUseProgram(bitonic);
				Bind(bitonic, "pairs", 0, pairs.texture);
				glUniform1i(lk, k);
				glUniform1i(lj, j);
				Pass(bitonic, vao, spare);
				std::swap(pairs, spare);
				passes++;
			}
		return passes;
	}

	// texel k of 'table' (R): the first of the 'count' sorted pairs with key >= k
	void LowerBound(Texture& table, const Texture& sorted, int count) {
		glUseProgram(lower_bound);
		Bind(lower_bound, "sorted", 0, sorted.texture);
		glUniform1i(glGetUniformLocation(lower_bound, "count"), count);
		glUniform1i(glGetUniformLocation(lower_bound, "table_w"), table.w);
		Pass(lower_bound, vao, table);
	}

	// the fallback of ScatterAdd: 'sorted' (target, contribution) pairs sorted
	// by target, 'starts' their LowerBound over 'target's texels; each target
	// sums its run of at most 'max_run'
	void Gather(Texture& target, const Texture& values, const Texture& sorted, const Texture& starts, int count, int max_run) {
		glUseProgram(gather);
		Bind(gather, "values", 0, values.texture);
		Bind(gather, "sorted", 1, sorted.texture);
		Bind(gather, "starts", 2, starts.texture);
		glUniform1i(glGetUniformLocation(gather, "source_w"), values.w);
		glUniform1i(glGetUniformLocation(gather, "count"), count);
		glUniform1i(glGetUniformLocation(gather, "max_run"), max_run);
		Pass(gather, vao, target);
	}
};

}	// namespace gpu_blocks
