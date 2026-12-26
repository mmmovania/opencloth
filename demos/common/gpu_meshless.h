// Last modified: 26 December 2026
// demos/common/gpu_meshless.h: GPU Meshless FEM (#81), meshless finite
// elements (Mueller et al., "Point Based Animation of Elastic, Plastic and
// Melting Objects", SCA 2004; opencloth/meshless_fem.h) in GLSL fragment
// shaders, on a body that is not a grid (GpuCloth::CreateBody(): the soft
// body's particles, the phyxels, a texel each). Each phyxel's neighbours and
// each particle's holders (the phyxels it is a neighbour of) are index lists
// (shaders/common/lists.glsl) with the moving least squares' vectors d_j in
// their items, from opencloth::ListMeshlessFem, which computes the same on the
// CPU. A substep is leapfrog, as MeshlessFem::Step:
//   1. meshless/stress.frag   each phyxel's F = -2 V J sigma - V k_v (det J - 1) cof J (3 outputs)
//   2. meshless/forces.frag   each particle gathers its forces (its holders'
//                             F d and its own), gravity, damping, the mouse: a0
//   3. meshless/move.frag     x' = x + h v + h^2/2 a0
//   4. 1. and 2. again at x': a1
//   5. meshless/velocity.frag v' = v + h/2 (a0 + a1), the obstacles (x, v: 2 outputs)
// then, once a step, the normals from the surface triangles. Nothing is read back.
#pragma once

#include "gpu_cloth.h"
#include "opencloth/list_meshless_fem.h"

#include <array>
#include <utility>
#include <vector>

namespace gpu_cloth {

struct GpuMeshless {
	Target vel, vel_spare, a0, a1, f[3], rest, di;
	IndexLists neighbours, holders;
	GLuint stress = 0, forces = 0, move = 0, velocity = 0;
	int passes = 0;

	// the lists and the rest data of the twin t (Init from the body's MeshlessFem), on gpu's body
	void Create(const GpuCloth& gpu, const opencloth::ListMeshlessFem& t, const opencloth::ParticleData& p) {
		const int w = gpu.width, h = gpu.height;
		const std::size_t texels = std::size_t(w) * std::size_t(h), n = p.size();
		std::vector<float> v(4 * texels, 0.0f), r(4 * texels, 0.0f), d(4 * texels, 0.0f);
		for (std::size_t i = 0; i < n; i++) {
			v[4 * i] = float(p.vx[i]); v[4 * i + 1] = float(p.vy[i]); v[4 * i + 2] = float(p.vz[i]);
			r[4 * i] = float(t.Rest(i).x); r[4 * i + 1] = float(t.Rest(i).y); r[4 * i + 2] = float(t.Rest(i).z);
			r[4 * i + 3] = float(t.Volume(i));
			d[4 * i] = float(t.Di(i).x); d[4 * i + 1] = float(t.Di(i).y); d[4 * i + 2] = float(t.Di(i).z);
		}
		vel.Create(w, h, v.data());
		vel_spare.Create(w, h, v.data());
		for (Target* x : { &a0, &a1, &f[0], &f[1], &f[2] }) x->Create(w, h, nullptr);
		rest.Create(w, h, r.data());
		di.Create(w, h, d.data());
		auto lists = [&](const std::vector<std::vector<opencloth::ListMeshlessFem::Item>>& from) {
			std::vector<std::vector<std::array<float, 4>>> out(from.size());
			for (std::size_t i = 0; i < from.size(); i++)
				for (const opencloth::ListMeshlessFem::Item& it : from[i])
					out[i].push_back({ float(it.index), float(it.d.x), float(it.d.y), float(it.d.z) });
			return out;
		};
		neighbours.Create(w, h, lists(t.Neighbours()));
		holders.Create(w, h, lists(t.Holders()));
		stress = Program(kPassVertex, gpu_shaders::kMeshlessStress);
		forces = Program(kPassVertex, gpu_shaders::kMeshlessForces);
		move = Program(kPassVertex, gpu_shaders::kMeshlessMove);
		velocity = Program(kPassVertex, gpu_shaders::kMeshlessVelocity);
	}

	void Release() {
		for (Target* t : { &vel, &vel_spare, &a0, &a1, &f[0], &f[1], &f[2], &rest, &di }) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
			*t = Target();
		}
		neighbours.Release();
		holders.Release();
		for (GLuint p : { stress, forces, move, velocity })
			if (p) glDeleteProgram(p);
		*this = GpuMeshless();
	}

	// 'substeps' leapfrog substeps of dt / substeps with the twin's material
	// (t), gravity, the mouse spring pulling particle 'drag' towards 'target'
	// and the obstacles o (their friction in the 0.1 scene: t.friction)
	void Step(GpuCloth& gpu, const opencloth::ListMeshlessFem& t, const opencloth::Vec3& gravity, const opencloth::MouseSpring& mouse,
	          int substeps, float dt, int drag, const opencloth::Vec3& target, const gpu_obstacles::Obstacles& o) {
		gpu.Forget();
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		const float h = dt / float(substeps);
		const int dx = drag < 0 ? -1 : drag % gpu.width, dy = drag < 0 ? -1 : drag / gpu.width;
		gpu.Use(stress);
		glUniform2i(loc(stress, "grid"), gpu.width, gpu.height);
		glUniform3f(loc(stress, "material"), float(t.young), float(t.poisson), float(t.volume_stiffness));
		gpu.Use(forces);
		glUniform2i(loc(forces, "grid"), gpu.width, gpu.height);
		glUniform3f(loc(forces, "gravity"), float(gravity.x), float(gravity.y), float(gravity.z));
		glUniform2f(loc(forces, "damping"), float(t.damping), float(t.mass_damping));
		glUniform3f(loc(forces, "mouse"), float(mouse.ks), float(mouse.kd), float(mouse.max_force));
		glUniform2i(loc(forces, "drag_texel"), dx, dy);
		glUniform3f(loc(forces, "drag_target"), float(target.x), float(target.y), float(target.z));
		gpu.Use(move);
		glUniform1f(loc(move, "h"), h);
		gpu.Use(velocity);
		glUniform1f(loc(velocity, "h"), h);
		gpu_obstacles::Obstacles ob = o;
		if (!ob.coulomb) ob.friction = float(t.friction);
		ob.Set(velocity, loc);
		const GLuint pins = gpu.pins.texture;
		passes = 0;
		// passes 1 and 2: the accelerations into 'a' at the positions now
		auto accelerations = [&](Target& a) {
			gpu.PassN(stress, { &f[0], &f[1], &f[2] }, { { "x_tex", gpu.cur.texture }, { "rest_tex", rest.texture },
			                                           { "heads_tex", neighbours.heads.texture }, { "items_tex", neighbours.items.texture } });
			gpu.Pass(forces, a, { { "x_tex", gpu.cur.texture }, { "v_tex", vel.texture }, { "pin_tex", pins }, { "f0_tex", f[0].texture },
			                      { "f1_tex", f[1].texture }, { "f2_tex", f[2].texture }, { "di_tex", di.texture },
			                      { "heads_tex", holders.heads.texture }, { "items_tex", holders.items.texture } });
			passes += 2;
		};
		for (int s = 0; s < substeps; s++) {
			accelerations(a0);
			gpu.Pass(move, gpu.spare, { { "x_tex", gpu.cur.texture }, { "v_tex", vel.texture }, { "a_tex", a0.texture }, { "pin_tex", pins } });
			std::swap(gpu.cur, gpu.spare);
			accelerations(a1);
			gpu.PassN(velocity, { &gpu.spare, &vel_spare }, { { "x_tex", gpu.cur.texture }, { "v_tex", vel.texture }, { "a0_tex", a0.texture },
			                                                   { "a1_tex", a1.texture }, { "pin_tex", pins } });
			std::swap(gpu.cur, gpu.spare);
			std::swap(vel, vel_spare);
			passes += 2;
		}
		gpu.Normals();
		passes++;
	}
};

}	// namespace gpu_cloth
