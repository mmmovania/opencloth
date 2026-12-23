// Last modified: 23 December 2026
// demos/common/gpu_self_collision.h: the GPU cloth kept off itself (#76), for
// GPU PBD: once a frame the positions are copied (the sides each particle is
// on are taken there) and put into the spatial hash (gpu_blocks.h); in each
// substep, after every fifth constraint pass and the last, one pass of
// shaders/pbd/self_collision.frag pushes each particle out of the triangles
// it is closer than the thickness to, or has passed through since the
// frame's start, and takes out the velocity towards them (it writes the
// previous positions too). opencloth::GridSelfCollision is the same on the CPU;
// demos/gpu_checks checks the two against each other. The web app has the
// same in web/app/gpu_method.js.
//
// The hash is built once a frame, so its cells are as wide as
// GridSelfCollision::Reach: the quad's diagonal, the depth, and how far the
// particles may move in a frame ('motion', 0.3 of the spacing: 3 cm in the
// contact scenes, 1.8 m/s).
#pragma once

#include "gpu_blocks.h"
#include "opencloth/grid_self_collision.h"

namespace gpu_cloth {

struct GpuSelfCollision {
	opencloth::GridSelfCollision params;
	gpu_blocks::Blocks blocks;
	gpu_blocks::SpatialHash hash;
	Target start;
	GLuint program = 0, copy = 0;
	float cell = 1;
	int every = 5;			// a pass after every this many constraint passes, and after the last
	int passes = 0;			// the last frame's: the copy, the hash, and the passes

	// for 'gpu' (created), its grids 'columns' x 'rows', particles 'spacing' apart
	void Create(const GpuCloth& gpu, int columns, int rows, opencloth::Real spacing) {
		params.columns = columns;
		params.rows = rows;
		blocks.Create();
		hash.Create(gpu.width * gpu.height);
		start.Create(gpu.width, gpu.height, nullptr);
		program = Program(kPassVertex, gpu_shaders::kPbdSelfCollision);
		copy = Program(kPassVertex, gpu_shaders::kCommonCopy);
		Resize(spacing);
	}
	// the cells for 'spacing', after the thickness or the depth changed
	void Resize(opencloth::Real spacing) { cell = float(params.Reach(spacing, opencloth::Real(0.3) * spacing)); }
	void Release() {
		if (!program) return;
		blocks.Release();
		hash.Release();
		glDeleteTextures(1, &start.texture);
		glDeleteFramebuffers(1, &start.framebuffer);
		glDeleteProgram(program);
		glDeleteProgram(copy);
		*this = GpuSelfCollision();
	}

	// at the frame's start: the positions now, and their hash
	void BeginFrame(GpuCloth& gpu) {
		gpu.Forget();
		gpu.Pass(copy, start, { { "src", gpu.cur.texture } });
		passes = 1 + hash.Build(blocks, start.texture, cell);
		gpu.Forget();		// the hash used OpenGL outside the GpuCloth's passes
	}
	// after constraint pass k of 'iterations': a pass every 'every' of them
	// and after the last, so that the constraints and the contacts settle
	// together
	void AfterConstraints(GpuCloth& gpu, int k, int iterations) {
		if ((k + 1) % every == 0 || k + 1 == iterations) Pass(gpu);
	}
	// one pass on gpu.cur
	void Pass(GpuCloth& gpu) {
		gpu.Use(program);
		hash.Use(program, 4);		// units 4 and 5; Pass2 binds 0 to 3
		glUniform1f(gpu.Uniform(program, "thickness"), float(params.thickness));
		glUniform1f(gpu.Uniform(program, "max_depth"), float(params.max_depth));
		glUniform1f(gpu.Uniform(program, "friction"), float(params.friction));
		glUniform2i(gpu.Uniform(program, "grid"), params.columns, params.rows);
		gpu.Pass2(program, gpu.spare, gpu.spare2, { { "x_tex", gpu.cur.texture }, { "prev_tex", gpu.prev.texture },
		                                           { "start_tex", start.texture }, { "pin_tex", gpu.pins.texture } });
		std::swap(gpu.cur, gpu.spare);		// the positions, and the previous ones with the
		std::swap(gpu.prev, gpu.spare2);	// velocity towards the triangles taken out
		gpu.Forget();		// the hash's textures were bound outside the GpuCloth's passes
		passes++;
	}
};

}	// namespace gpu_cloth
