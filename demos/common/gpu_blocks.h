// Last modified: 31 December 2026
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
//   - SpatialHash (#76): the particles in cubic cells, hashed to slots, sorted
//     by slot (BitonicSort) with each slot's first (LowerBound): for each
//     particle the others near it, in the 27 cells around it
//     (shaders/collision/hash.glsl).
//   - BoxHash (#76): the self-collision's broad phase, opencloth::HashBroadPhase
//     on the GPU: the cloth's vertices, triangles and edges in the cells their
//     bounding boxes overlap, with the same hash, sort and lower bound
//     (shaders/collision/box_hash.glsl, box_keys.frag); for each particle the
//     primitives whose boxes overlap its own and its triangles' and edges'.
//   - BoxBvh (#40): the other broad phase, opencloth::BvhBroadPhase's on the
//     GPU: a linear BVH over the same primitives built after Karras (HPG
//     2012): Morton codes, the bitonic sort, every internal node on its own,
//     the nodes' boxes from a sparse table of the sorted leaves' boxes
//     (shaders/collision/bvh.glsl, bvh_*.frag); a particle walks the tree.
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

// the smallest square power-of-two texture side holding n texels
inline int SideFor(int n) {
	int side = 1;
	while (side * side < n) side <<= 1;
	return side;
}

// draws the full-screen triangle with 'program' into 'target'
inline void Pass(GLuint program, GLuint vao, const Texture& target) {
	glBindFramebuffer(GL_FRAMEBUFFER, target.framebuffer);
	glViewport(0, 0, target.w, target.h);
	glUseProgram(program);
	glBindVertexArray(vao);
	glDrawArrays(GL_TRIANGLES, 0, 3);
	gpu_cloth::GpuProfiler::Get().Mark(program);
}
inline void Bind(GLuint program, const char* name, int unit, GLuint texture, GLenum kind = GL_TEXTURE_2D) {
	glActiveTexture(GLenum(GL_TEXTURE0 + unit));
	glBindTexture(kind, texture);
	glUniform1i(glGetUniformLocation(program, name), unit);
}

// ---------------------------------------------------------------- 3D fields
// in gpu_obstacles.h, which every GPU method includes (through gpu_cloth.h)
using gpu_obstacles::Field3D;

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
		gpu_cloth::GpuProfiler::Get().Mark(scatter);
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

// ---------------------------------------------------------------- the spatial hash
// the particles of a positions texture (xyz, particle j * width + i at texel
// (i, j)) in cubic cells of side 'cell', each cell hashed to one of
// 'slots' slots (the pairs texture's texels, a power of two at least the
// particles): the pairs (slot, particle) sorted by slot, and each slot's first
// pair (starts). A shader that includes collision/hash.glsl reads them
// through Use(); the cells must be at least as wide as the distance it looks.
struct SpatialHash {
	Texture pairs, starts;
	GLuint keys = 0;
	int count = 0, slots = 0;
	float cell = 1;

	void Create(int particles) {
		const int side = SideFor(particles);
		count = particles;
		slots = side * side;
		pairs.Create(side, side, 2, nullptr);
		const int table = SideFor(slots + 1);		// slot s's run ends at slot s + 1's start
		starts.Create(table, table, 1, nullptr);
		keys = Program(kPassVertex, gpu_shaders::kCollisionHashKeys);
	}
	void Release() {
		pairs.Release();
		starts.Release();
		glDeleteProgram(keys);
		*this = SpatialHash();
	}

	// the pairs and starts of the positions in 'x' (a texture with a texel a
	// particle); returns the passes it took
	int Build(Blocks& b, GLuint x, float cell_) {
		cell = cell_;
		glUseProgram(keys);
		Bind(keys, "x_tex", 0, x);
		glUniform1i(glGetUniformLocation(keys, "count"), count);
		glUniform1i(glGetUniformLocation(keys, "pairs_w"), pairs.w);
		Uniforms(keys);
		Pass(keys, b.vao, pairs);
		const int passes = b.Sort(pairs);
		b.LowerBound(starts, pairs, slots);
		return passes + 2;
	}

	// the uniforms of collision/hash.glsl in 'program' (in use), the two
	// textures on texture units 'unit' and 'unit' + 1; and if given the
	// positions it was built from (hash_x, for a particle's own cell) on 'unit' + 2
	void Use(GLuint program, int unit, GLuint x = 0) {
		Bind(program, "hash_pairs", unit, pairs.texture);
		Bind(program, "hash_starts", unit + 1, starts.texture);
		if (x) Bind(program, "hash_x", unit + 2, x);
		Uniforms(program);
	}

private:
	void Uniforms(GLuint program) const {
		glUniform1f(glGetUniformLocation(program, "hash_cell"), cell);
		glUniform1i(glGetUniformLocation(program, "hash_size"), slots);
	}
};

// ---------------------------------------------------------------- the box hash
// The self-collision's broad phase (#76; shaders/collision/box_hash.glsl):
// the 'particles' particles' boxes (spanning their positions in two textures,
// grown by a margin), the triangles' and the edges' (their particles'
// joined), each entered into the at most 2 x 2 x 2 cells of side 'cell' it
// overlaps: 48 entries a particle (8 cells of its box, its 2 triangles' and
// its 3 edges'), unused ones last. The cell must be at least as wide as the
// widest box, or a box's cells past the second on an axis are left out.
struct BoxHash {
	Texture pairs, starts;
	GLuint keys = 0;
	int particles = 0, slots = 0;
	float cell = 1;

	void Create(int particles_) {
		particles = particles_;
		const int side = SideFor(48 * particles);
		slots = side * side;
		pairs.Create(side, side, 2, nullptr);
		const int table = SideFor(3 * slots + 1);		// key slot * 3 + kind; key k's run ends at k + 1's start
		starts.Create(table, table, 1, nullptr);
		keys = Program(kPassVertex, gpu_shaders::kCollisionBoxKeys);
	}
	void Release() {
		pairs.Release();
		starts.Release();
		glDeleteProgram(keys);
		*this = BoxHash();
	}

	// the boxes of the particles' positions in a and b (a texture with a texel
	// a particle; b may be a) grown by 'margin', of the cloth's grids of
	// columns x rows; returns the passes it took
	int Build(Blocks& blk, GLuint a, GLuint b, int columns, int rows, float margin, float cell_) {
		cell = cell_;
		glUseProgram(keys);
		Bind(keys, "box_a", 0, a);
		Bind(keys, "box_b", 1, b);
		glUniform1f(glGetUniformLocation(keys, "box_margin"), margin);
		glUniform2i(glGetUniformLocation(keys, "grid"), columns, rows);
		glUniform1i(glGetUniformLocation(keys, "particles"), particles);
		glUniform1i(glGetUniformLocation(keys, "pairs_w"), pairs.w);
		Uniforms(keys);
		Pass(keys, blk.vao, pairs);
		const int passes = blk.Sort(pairs);
		blk.LowerBound(starts, pairs, slots);
		return passes + 2;
	}

	// the hash's uniforms in 'program' (in use): its two textures on texture
	// units 'unit' and 'unit' + 1, the boxes' textures (a, b) on 'unit_a' and
	// 'unit_b' (units the caller binds), their margin
	void Use(GLuint program, int unit, int unit_a, int unit_b, float margin) {
		Bind(program, "hash_pairs", unit, pairs.texture);
		Bind(program, "hash_starts", unit + 1, starts.texture);
		glUniform1i(glGetUniformLocation(program, "box_a"), unit_a);
		glUniform1i(glGetUniformLocation(program, "box_b"), unit_b);
		glUniform1f(glGetUniformLocation(program, "box_margin"), margin);
		Uniforms(program);
	}

private:
	void Uniforms(GLuint program) const {
		glUniform1f(glGetUniformLocation(program, "hash_cell"), cell);
		glUniform1i(glGetUniformLocation(program, "hash_size"), slots);
	}
};

// ---------------------------------------------------------------- the BVH
// The self-collision's other broad phase (#40; shaders/collision/bvh.glsl):
// a linear BVH over the 'particles' particles' boxes (as BoxHash's), the
// triangles' and the edges' (6 leaves a particle, bvh_count), built in
// 1 + the sort's + 1 + (1 + log2(leaves)) + 1 passes (Build), or refitted
// to new positions in the last 2 + log2(leaves) (Refit): the
// leaves' Morton codes (bvh_keys.frag), the bitonic sort, the internal
// nodes (bvh_nodes.frag, Karras 2012), the sparse table of the sorted
// leaves' boxes (bvh_table.frag, a level a pass) and the nodes' boxes
// (bvh_boxes.frag). Unlike the hash it takes boxes of any size.
struct BoxBvh {
	Texture pairs, nodes, boxes, table[2];
	GLuint keys = 0, build = 0, level = 0, join = 0;
	int particles = 0, leaves = 0, levels = 0, final_table = 0;

	void Create(int particles_) {
		particles = particles_;
		leaves = 6 * particles;
		levels = 1;
		while ((1 << levels) <= leaves) levels++;		// levels 0 .. floor(log2(leaves))
		const int side = SideFor(leaves);
		pairs.Create(side, side, 2, nullptr);
		nodes.Create(SideFor(leaves), SideFor(leaves), 4, nullptr);
		boxes.Create(SideFor(2 * leaves), SideFor(2 * leaves), 4, nullptr);
		for (Texture& t : table) t.Create(SideFor(2 * leaves * levels), SideFor(2 * leaves * levels), 4, nullptr);
		keys = Program(kPassVertex, gpu_shaders::kCollisionBvhKeys);
		build = Program(kPassVertex, gpu_shaders::kCollisionBvhNodes);
		level = Program(kPassVertex, gpu_shaders::kCollisionBvhTable);
		join = Program(kPassVertex, gpu_shaders::kCollisionBvhBoxes);
	}
	void Release() {
		for (Texture* t : { &pairs, &nodes, &boxes, &table[0], &table[1] }) t->Release();
		for (GLuint p : { keys, build, level, join }) glDeleteProgram(p);
		*this = BoxBvh();
	}

	// the tree of the boxes of the particles' positions in a and b (as
	// BoxHash::Build), the codes in cells of 'quantum'; returns the passes
	int Build(Blocks& blk, GLuint a, GLuint b, int columns, int rows, float margin, float quantum) {
		glUseProgram(keys);
		Boxes(keys, a, b, columns, rows, margin);
		glUniform1i(glGetUniformLocation(keys, "particles"), particles);
		glUniform1i(glGetUniformLocation(keys, "pairs_w"), pairs.w);
		glUniform1f(glGetUniformLocation(keys, "bvh_quantum"), quantum);
		Pass(keys, blk.vao, pairs);
		int passes = 1 + blk.Sort(pairs);
		glUseProgram(build);
		Bind(build, "bvh_pairs", 2, pairs.texture);
		glUniform1i(glGetUniformLocation(build, "bvh_count"), leaves);
		glUniform1i(glGetUniformLocation(build, "out_w"), nodes.w);
		Pass(build, blk.vao, nodes);
		return passes + 1 + Refit(blk, a, b, columns, rows, margin);
	}
	// the same tree (its leaves' order and nodes kept) with the boxes of new
	// positions: the sparse table and the nodes' boxes again, 1 + log2(the
	// leaves) passes instead of the sort's hundred-odd. A tree built where
	// the cloth was stays right, only looser as the cloth moves on.
	int Refit(Blocks& blk, GLuint a, GLuint b, int columns, int rows, float margin) {
		for (int k = 0; k < levels; k++) {		// table[k % 2] from table[(k + 1) % 2]
			glUseProgram(level);
			Boxes(level, a, b, columns, rows, margin);
			Bind(level, "bvh_pairs", 2, pairs.texture);
			Bind(level, "bvh_table", 3, table[(k + 1) % 2].texture);
			glUniform1i(glGetUniformLocation(level, "bvh_count"), leaves);
			glUniform1i(glGetUniformLocation(level, "level"), k);
			glUniform1i(glGetUniformLocation(level, "out_w"), table[0].w);
			Pass(level, blk.vao, table[k % 2]);
		}
		final_table = (levels - 1) % 2;
		glUseProgram(join);
		Bind(join, "bvh_nodes", 2, nodes.texture);
		Bind(join, "bvh_table", 3, table[final_table].texture);
		glUniform1i(glGetUniformLocation(join, "bvh_count"), leaves);
		glUniform1i(glGetUniformLocation(join, "out_w"), boxes.w);
		Pass(join, blk.vao, boxes);
		return levels + 1;
	}

	// the boxes' uniforms of 'p' (in use): the positions on units 0 and 1
	static void Boxes(GLuint p, GLuint a, GLuint b, int columns, int rows, float margin) {
		Bind(p, "box_a", 0, a);
		Bind(p, "box_b", 1, b);
		glUniform1f(glGetUniformLocation(p, "box_margin"), margin);
		glUniform2i(glGetUniformLocation(p, "grid"), columns, rows);
	}
	// its uniforms in 'program' (in use): its four textures on units 'unit'
	// to 'unit' + 3, the boxes' textures (a, b) on 'unit_a' and 'unit_b'
	// (units the caller binds), their margin
	void Use(GLuint program, int unit, int unit_a, int unit_b, float margin) const {
		Bind(program, "bvh_pairs", unit, pairs.texture);
		Bind(program, "bvh_nodes", unit + 1, nodes.texture);
		Bind(program, "bvh_table", unit + 2, table[final_table].texture);
		Bind(program, "bvh_boxes", unit + 3, boxes.texture);
		glUniform1i(glGetUniformLocation(program, "bvh_count"), leaves);
		glUniform1i(glGetUniformLocation(program, "box_a"), unit_a);
		glUniform1i(glGetUniformLocation(program, "box_b"), unit_b);
		glUniform1f(glGetUniformLocation(program, "box_margin"), margin);
	}
};

}	// namespace gpu_blocks
