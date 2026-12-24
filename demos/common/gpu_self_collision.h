// Last modified: 24 December 2026
// demos/common/gpu_self_collision.h: the GPU cloth kept off itself (#76), as
// the CPU methods' collision pass does it (opencloth::CollisionPass::Apply,
// step 2; core/src/ccd.cpp), in fragment shaders:
//   - once a frame: the positions copied, and the cloth's vertices, triangles
//     and edges put into the box hash (gpu_blocks.h BoxHash;
//     shaders/collision/box_hash.glsl), opencloth::HashBroadPhase's broad
//     phase: each particle finds the primitives whose boxes overlap its own
//     and its triangles' and edges'
//   - in each substep, after the solver: the positions where the pairs are
//     gathered copied (gather), the search for the contacts once
//     (shaders/collision/self_gather.frag: SelfCollision::Gather, each
//     particle's contacts kept as codes in four textures, 'lists'), then
//     'iterations' pushes apart (self_push.frag: ApplyGathered, the
//     obstacles kept after each) and the friction between the layers
//     (self_friction.frag: ApplyGatheredFriction), both from those codes
// A contact is a vertex closer than the thickness to a triangle not its own,
// or an edge to an edge (shaders/collision/proximity.glsl, proximity.cpp's
// tests), the side from the substep's start (the previous positions). A
// fragment writes only its own particle, so these are the Jacobi form of
// the CPU's: opencloth::SelfCollision with 'jacobi' on computes the same,
// and demos/gpu_checks checks the two against each other. The web app has
// the same in web/app/gpu_method.js.
//
// The hash is built once a frame, so a particle's box is its position grown
// by the thickness and how far it may move in a frame ('motion', 0.3 of the
// spacing: 3 cm in the contact scenes, 1.8 m/s); its cells are as wide as
// the widest box, a triangle's (a quad's diagonal, stretched up to 50 %, and
// those margins).
#pragma once

#include "gpu_blocks.h"

#include <cmath>

namespace gpu_cloth {

struct GpuSelfCollision {
	// the CPU's settings (ClothMethod::collision; CollisionPass)
	float thickness = 0.01f;		// kept between the layers (m); at most 0.2 of the spacing, as the CPU's
	int iterations = 4;				// times the pairs are pushed apart
	float friction = 0.3f;			// Coulomb's, between the layers
	float max_correction = 0.1f;	// the furthest one pair moves a particle in one push (m)

	int columns = 0, rows = 0;
	float spacing = 0.1f;
	gpu_blocks::Blocks blocks;
	gpu_blocks::BoxHash hash;
	Target hash_x, gather;			// the positions the hash was built from; where the pairs are gathered
	Target lists[4];				// each particle's contacts: their number, then up to 15 codes
	GLuint search = 0, push = 0, rub = 0, copy = 0;
	float cell = 1, margin = 0;
	int passes = 0;					// the last frame's: the copies, the hash, the pushes and the friction

	// for 'gpu' (created), its grids 'columns' x 'rows', particles 'spacing' apart
	void Create(const GpuCloth& gpu, int columns_, int rows_, float spacing_) {
		columns = columns_;
		rows = rows_;
		spacing = spacing_;
		blocks.Create();
		hash.Create(gpu.width * gpu.height);
		hash_x.Create(gpu.width, gpu.height, nullptr);
		gather.Create(gpu.width, gpu.height, nullptr);
		for (Target& t : lists) t.Create(gpu.width, gpu.height, nullptr);
		search = Program(kPassVertex, gpu_shaders::kCollisionSelfGather);
		push = Program(kPassVertex, gpu_shaders::kCollisionSelfPush);
		rub = Program(kPassVertex, gpu_shaders::kCollisionSelfFriction);
		copy = Program(kPassVertex, gpu_shaders::kCommonCopy);
	}
	void Release() {
		if (!push) return;
		blocks.Release();
		hash.Release();
		for (Target* t : { &hash_x, &gather, &lists[0], &lists[1], &lists[2], &lists[3] }) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
		}
		for (GLuint p : { search, push, rub, copy }) glDeleteProgram(p);
		*this = GpuSelfCollision();
	}
	// the thickness used: at most 0.2 of the spacing (CollisionPass::Thickness)
	float Thickness() const { return std::fmin(thickness, 0.2f * spacing); }

	// at the frame's start: the positions now, and their hash
	void BeginFrame(GpuCloth& gpu) {
		gpu.Forget();
		gpu.Pass(copy, hash_x, { { "src", gpu.cur.texture } });
		margin = Thickness() + 0.3f * spacing;
		cell = float(1.5 * std::sqrt(2.0)) * spacing + 2 * margin;
		passes = 1 + hash.Build(blocks, hash_x.texture, hash_x.texture, columns, rows, margin, cell);
		gpu.Forget();		// the hash used OpenGL outside the GpuCloth's passes
	}

	// after a substep's solver, on gpu.cur (gpu.prev: the substep's start):
	// the search, the pushes apart, the obstacles 'o' kept after each, then the friction
	void Substep(GpuCloth& gpu, const gpu_obstacles::Obstacles& o) {
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		gpu.Pass(copy, gather, { { "src", gpu.cur.texture } });
		for (GLuint p : { search, push, rub }) {
			gpu.Use(p);
			hash.Use(p, 4, 6, 6, margin);		// units 4, 5; the boxes about hash_x on 6; the passes bind 0 to 3, the field 15
			gpu_blocks::Bind(p, "box_a", 6, hash_x.texture);
			glUniform2i(loc(p, "grid"), columns, rows);
			glUniform1f(loc(p, "thickness"), Thickness());
		}
		gpu.Forget();		// the hash's textures were bound outside the GpuCloth's passes
		gpu.PassN(search, { &lists[0], &lists[1], &lists[2], &lists[3] },
		          { { "gather_tex", gather.texture }, { "start_tex", gpu.prev.texture } });
		// the codes on units 8 to 11 for the pushes and the friction
		static const char* const names[4] = { "list0", "list1", "list2", "list3" };
		for (GLuint p : { push, rub }) {
			gpu.Use(p);
			for (int k = 0; k < 4; k++) gpu_blocks::Bind(p, names[k], 8 + k, lists[k].texture);
		}
		glUniform1f(loc(rub, "friction"), friction);
		gpu.Use(push);
		glUniform1f(loc(push, "max_correction"), max_correction);
		o.Set(push, loc);
		gpu.Forget();		// the hash's textures were bound outside the GpuCloth's passes
		for (int k = 0; k < iterations; k++) {
			gpu.Pass(push, gpu.spare, { { "x_tex", gpu.cur.texture }, { "pin_tex", gpu.pins.texture },
			                            { "gather_tex", gather.texture }, { "start_tex", gpu.prev.texture } });
			std::swap(gpu.cur, gpu.spare);
		}
		if (friction > 0) {
			gpu.Pass(rub, gpu.spare, { { "x_tex", gpu.cur.texture }, { "pin_tex", gpu.pins.texture },
			                           { "gather_tex", gather.texture }, { "start_tex", gpu.prev.texture } });
			std::swap(gpu.cur, gpu.spare);
		}
		passes += 2 + iterations + (friction > 0 ? 1 : 0);
	}
};

}	// namespace gpu_cloth
