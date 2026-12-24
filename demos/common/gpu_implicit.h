// Last modified: 24 December 2026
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
//
// GPU Corotated FEM (#52; g.fem, after CreateFem()): the same passes with
// the cloth's triangles as corotated linear membranes, as Rodriguez-Navarro
// and Susin's own GPU FEM: before 1., fem/rotation.frag finds each triangle's
// rotation once a step (four textures: two triangles a quad, two columns
// each); b.frag and multiply.frag are compiled with FEM, adding each
// particle's membranes (fem/membrane.glsl, from the rest shape's textures,
// GPU PD's: each quad's triangles' Dm^-1 and areas); the springs are the
// bending ones alone, and there is no strain limiting.
// A pass costs about 10 us of overhead on desktop GPUs, more than the work at
// these sizes, so the passes are few: 4 an iteration, the CG's three textures
// in fixed framebuffers (no reattaching), the uniform locations cached.
#pragma once

#include "gpu_cloth.h"
#include "gpu_reduce.h"
#include "opencloth/grid_implicit_euler.h"
#include "opencloth/grid_triangles.h"

#include <vector>

namespace gpu_cloth {

// the passes' fragment shaders: shaders/implicit_euler/ and
// shaders/linear_algebra/, through gpu_shaders.h (the same files as the web app's)

struct GpuImplicit {
	Target vel, vel_spare, b, u, cg[2][3], norms;	// cg: x, r, p, twice (ping-pong)
	GpuReduction reduction;						// the dot products, down to 1 x 1 (gpu_reduce.h)
	GLuint b_pass = 0, multiply = 0, start = 0, update = 0, integrate = 0, strain = 0;
	Target tri[2], area, rot[4];					// GPU Corotated FEM: the rest shape, the rotations
	GLuint rotation = 0, b_fem = 0, multiply_fem = 0;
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
		reduction.Create(width, height);
		norms.Create(1, 1, nullptr);
		b_pass = Program(kPassVertex, gpu_shaders::kImplicitEulerB);
		multiply = Program(kPassVertex, gpu_shaders::kImplicitEulerMultiply);
		start = Program(kPassVertex, gpu_shaders::kLinearAlgebraCgStart);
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

	// GPU Corotated FEM's textures and passes, the rest shape from the
	// positions p (the GpuCloth's grids, any rectangle and layers: as
	// opencloth::GridImplicitEuler's for one square grid)
	void CreateFem(const opencloth::ParticleData& p) {
		const std::size_t n = std::size_t(width) * std::size_t(height);
		std::vector<opencloth::Real> dm, ar;
		opencloth::GridTriangleRests(p, width, rows, rows > 0 ? height / rows : 1, dm, ar);
		std::vector<float> t0(4 * n, 0.0f), t1(4 * n, 0.0f), a(4 * n, 0.0f);
		for (std::size_t k = 0; k < n && k < p.size(); k++) {
			for (int c = 0; c < 4; c++) {
				t0[4 * k + std::size_t(c)] = float(dm[8 * k + std::size_t(c)]);
				t1[4 * k + std::size_t(c)] = float(dm[8 * k + 4 + std::size_t(c)]);
			}
			a[4 * k] = float(ar[2 * k]);
			a[4 * k + 1] = float(ar[2 * k + 1]);
		}
		tri[0].Create(width, height, t0.data());
		tri[1].Create(width, height, t1.data());
		area.Create(width, height, a.data());
		for (Target& t : rot) t.Create(width, height, nullptr);
		rotation = Program(kPassVertex, gpu_shaders::kFemRotation);
		b_fem = Program(kPassVertex, WithDefine(gpu_shaders::kImplicitEulerB, "FEM").c_str());
		multiply_fem = Program(kPassVertex, WithDefine(gpu_shaders::kImplicitEulerMultiply, "FEM").c_str());
	}

	void Release() {
		std::vector<Target*> all = { &vel, &vel_spare, &b, &u, &norms };
		if (rotation)
			for (Target* t : { &tri[0], &tri[1], &area, &rot[0], &rot[1], &rot[2], &rot[3] }) all.push_back(t);
		for (auto& set : cg)
			for (Target& t : set)
				all.push_back(&t);
		reduction.Release();
		for (Target* t : all) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
		}
		for (GLuint p : { b_pass, multiply, start, update, integrate, strain, rotation, b_fem, multiply_fem })
			if (p) glDeleteProgram(p);
		glDeleteFramebuffers(2, cg_framebuffer);
		*this = GpuImplicit();
	}

	// one step of 'substeps' substeps with opencloth::GridImplicitEuler's parameters
	// ... with the obstacles 'o' (gpu_obstacles.h; the 0.1 demos': Obstacles::Ellipsoid(e, friction))
	void Step(GpuCloth& gpu, const opencloth::GridImplicitEuler& g, int substeps, opencloth::Real dt, int drag,
	          const opencloth::Vec3& target, const gpu_obstacles::Obstacles& o,
	          const SubstepHooks* hooks = nullptr) {
		glDisable(GL_DEPTH_TEST);
		gpu.Forget();		// the drawing and the panel used OpenGL since the last step
		const float h = float(dt / substeps);
		const int ti = drag < 0 ? -1 : drag % width, tj = drag < 0 ? -1 : drag / width;
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		const bool fem = g.fem && rotation;
		const GLuint bp = fem ? b_fem : b_pass, mp = fem ? multiply_fem : multiply;
		// the springs' uniforms of the two passes that use them
		for (GLuint p : { bp, mp }) {
			gpu.Use(p);
			glUniform2i(loc(p, "grid"), width, rows);
			glUniform3f(loc(p, "rest"), float(g.rest()[0]), float(g.rest()[1]), float(g.rest()[2]));
			glUniform3f(loc(p, "ks"), float(g.ks(0)), float(g.ks(1)), float(g.ks(2)));
			glUniform3f(loc(p, "kd"), float(g.kd(0)), float(g.kd(1)), float(g.kd(2)));
			glUniform3f(loc(p, "mouse"), float(g.mouse.ks), float(g.mouse.kd), float(g.mouse.max_force));
			glUniform1f(loc(p, "h"), h);
			glUniform2i(loc(p, "drag_texel"), ti, tj);
			glUniform3f(loc(p, "drag_target"), float(target.x), float(target.y), float(target.z));
			if (fem) glUniform2f(loc(p, "lame"), float(g.lame().mu), float(g.lame().lambda));
		}
		gpu.Use(bp);
		glUniform3f(loc(bp, "gravity"), float(g.forces.gravity.x), float(g.forces.gravity.y), float(g.forces.gravity.z));
		glUniform1f(loc(bp, "damping"), float(g.forces.damping));
		if (fem) {
			gpu.Use(mp);
			glUniform2f(loc(mp, "damping"), float(g.mass_damping), float(g.stiffness_damping));
			gpu.Use(rotation);
			glUniform2i(loc(rotation, "grid"), width, rows);
		}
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
			if (hooks && hooks->begin) hooks->begin(s);
			const GLuint x = gpu.cur.texture;
			// GPU Corotated FEM: the triangles' rotations
			if (fem)
				gpu.PassN(rotation, { &rot[0], &rot[1], &rot[2], &rot[3] }, { { "x_tex", x }, { "tri0_tex", tri[0].texture }, { "tri1_tex", tri[1].texture } });
			// u = A w (with the membranes' textures for GPU Corotated FEM)
			auto product = [&](GLuint w) {
				if (fem)
					gpu.Pass(mp, u, { { "x_tex", x }, { "w_tex", w }, { "pin_tex", pins }, { "tri0_tex", tri[0].texture }, { "tri1_tex", tri[1].texture },
					                  { "area_tex", area.texture }, { "rot00_tex", rot[0].texture }, { "rot01_tex", rot[1].texture },
					                  { "rot10_tex", rot[2].texture }, { "rot11_tex", rot[3].texture } });
				else
					gpu.Pass(mp, u, { { "x_tex", x }, { "w_tex", w }, { "pin_tex", pins } });
			};
			// 1. b; 2. u = A v, then x, r, p
			if (fem)
				gpu.Pass(bp, b, { { "x_tex", x }, { "v_tex", vel.texture }, { "pin_tex", pins }, { "tri0_tex", tri[0].texture }, { "tri1_tex", tri[1].texture },
				                  { "area_tex", area.texture }, { "rot00_tex", rot[0].texture }, { "rot01_tex", rot[1].texture },
				                  { "rot10_tex", rot[2].texture }, { "rot11_tex", rot[3].texture } });
			else
				gpu.Pass(bp, b, { { "x_tex", x }, { "v_tex", vel.texture }, { "pin_tex", pins } });
			product(vel.texture);
			int k = 0;
			gpu.PassTo(cg_framebuffer[k], 3, start,
			          { { "b_tex", b.texture }, { "u_tex", u.texture }, { "v_tex", vel.texture }, { "pin_tex", pins } });
			// 3. r.r and b.b
			reduction.Reduce(gpu, 1, cg[k][1].texture, b.texture, 0, &norms);
			// 4. the iterations
			for (int it = 0; it < g.iterations; it++) {
				product(cg[k][2].texture);
				reduction.Reduce(gpu, 0, cg[k][1].texture, cg[k][2].texture, u.texture, nullptr);
				gpu.PassTo(cg_framebuffer[1 - k], 3, update,
				          { { "x_tex", cg[k][0].texture }, { "r_tex", cg[k][1].texture }, { "p_tex", cg[k][2].texture },
				            { "u_tex", u.texture }, { "sums", reduction.result() }, { "norms", norms.texture } });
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
			for (int pass = 0; g.strain_limit && !fem && pass < g.strain_passes; pass++) {
				gpu.PassN(strain, { &gpu.spare, &vel_spare },
				          { { "x_tex", gpu.cur.texture }, { "v_tex", vel.texture }, { "pin_tex", pins } });
				std::swap(gpu.cur, gpu.spare);
				std::swap(vel, vel_spare);
			}
			if (hooks && hooks->end) hooks->end(s);
		}
		gpu.Normals();
	}
};

}	// namespace gpu_cloth
