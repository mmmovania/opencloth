// Last modified: 31 December 2026
// demos/common/gpu_imex.h: implicit-explicit (IMEX) integration of the
// mass-spring cloth (Desbrun, Schröder and Barr, Graphics Interface 1999) in
// GLSL fragment shaders, on a GpuCloth (gpu_cloth.h): the passes of the demo
// demos/imex_glsl (glsl_imex) and of the OpenCloth app's GPU
// IMEX. opencloth::GridImex (core) is the same on the CPU, operation for
// operation (its header has the equations); the web app has it in
// web/app/gpu_method.js, from the same shaders.
//
// The positions are the GpuCloth's (cur, spare), the velocities two textures
// of their own. A substep is:
//   1. shaders/imex/forces.frag: the forces (b; and m x, m for the corrector)
//   2. with implicit damping, 12 passes of imex/damping.frag: the springs'
//      damping applied exactly, one group of springs that share no particle
//      a pass
//   3. the filter A y = b, A = M + h^2 L, by conjugate gradients from the
//      last substep's y: imex/multiply.frag (A w, A never stored) and the CG
//      passes of GPU Implicit Euler (linear_algebra/cg_start.frag,
//      cg_update.frag, the reductions of gpu_reduce.h)
//   4. with the corrector: the centre of mass (a reduction), each
//      particle's angular momentum and inertia about it, or about the held
//      particles (GridImex::pivot, opencloth::HeldPivot) (imex/moments.frag,
//      three reductions), the rotation w = I^-1 dL (imex/rotation.frag, one
//      fragment)
//   5. imex/integrate.frag: v += h y - w x (x - x_g), x += h v, the obstacles
//      (with a SelfInSolver, #96: the self-contacts before x, each particle's
//      on its own block, compiled with SELF_CONTACTS)
//   6. 'strain_passes' Jacobi passes of strain limiting
//      (implicit_euler/strain_limit.frag)
// then, once a step, the normals. Nothing is read back.
#pragma once

#include "gpu_cloth.h"
#include "gpu_reduce.h"
#include "opencloth/grid_imex.h"

#include <vector>

namespace gpu_cloth {

struct GpuImex {
	Target vel, vel_spare, b, mass, u, cg[2][3], norms;		// cg: y, r, p, twice (ping-pong)
	Target moments[3], mass_sum, l_sum, diag_sum, off_sum, rot;	// the corrector
	GpuReduction reduction;
	GLuint forces = 0, damping = 0, multiply = 0, start = 0, update = 0, moments_pass = 0, rotation = 0, integrate = 0, strain = 0;
	GLuint integrate_self = 0;		// with SELF_CONTACTS, made when first used
	GLuint cg_framebuffer[2] = { 0, 0 };		// y, r, p of each set attached once
	int last = 0;								// the set holding the last substep's y
	int width = 0, height = 0, rows = 0;		// as the GpuCloth's

	// the velocities and the filter's last solution start at 0
	void Create(const GpuCloth& gpu) {
		width = gpu.width;
		height = gpu.height;
		rows = gpu.rows;
		const std::vector<float> zero(4 * std::size_t(width) * std::size_t(height), 0.0f);
		for (Target* t : { &vel, &vel_spare, &b, &mass, &u, &moments[0], &moments[1], &moments[2] })
			t->Create(width, height, zero.data());
		for (auto& set : cg)
			for (Target& t : set)
				t.Create(width, height, zero.data());
		for (Target* t : { &norms, &mass_sum, &l_sum, &diag_sum, &off_sum })
			t->Create(1, 1, nullptr);
		rot.Create(2, 1, nullptr);
		reduction.Create(width, height);
		glGenFramebuffers(2, cg_framebuffer);
		for (int k = 0; k < 2; k++) {
			glBindFramebuffer(GL_FRAMEBUFFER, cg_framebuffer[k]);
			for (int m = 0; m < 3; m++)
				glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + m), GL_TEXTURE_2D, cg[k][m].texture, 0);
		}
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		forces = Program(kPassVertex, gpu_shaders::kImexForces);
		damping = Program(kPassVertex, gpu_shaders::kImexDamping);
		multiply = Program(kPassVertex, gpu_shaders::kImexMultiply);
		start = Program(kPassVertex, gpu_shaders::kLinearAlgebraCgStart);
		update = Program(kPassVertex, gpu_shaders::kLinearAlgebraCgUpdate);
		moments_pass = Program(kPassVertex, gpu_shaders::kImexMoments);
		rotation = Program(kPassVertex, gpu_shaders::kImexRotation);
		integrate = Program(kPassVertex, gpu_shaders::kImexIntegrate);
		strain = Program(kPassVertex, gpu_shaders::kImplicitEulerStrainLimit);
		last = 0;
	}

	void Release() {
		std::vector<Target*> all = { &vel, &vel_spare, &b, &mass, &u, &norms, &mass_sum, &l_sum, &diag_sum, &off_sum, &rot };
		for (Target& t : moments)
			all.push_back(&t);
		for (auto& set : cg)
			for (Target& t : set)
				all.push_back(&t);
		for (Target* t : all) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
		}
		reduction.Release();
		for (GLuint p : { forces, damping, multiply, start, update, moments_pass, rotation, integrate, strain, integrate_self })
			glDeleteProgram(p);
		glDeleteFramebuffers(2, cg_framebuffer);
		*this = GpuImex();
	}
	// the filter's last solution y (the filtered force per kg)
	GLuint Solution() const { return cg[last][0].texture; }

	// one step of dt in 'substeps' substeps with g's parameters, the dragged
	// particle (-1: none) and the mouse, and the obstacles 'o' (gpu_obstacles.h);
	// with 'in_solver' (#96, OGC's contact model; gpu_cloth.h's SelfInSolver)
	// the self-contacts in 5., each particle's on its own block
	// (imex/integrate.frag with SELF_CONTACTS), its 'begin' at a substep's
	// start, its 'end' after 6. (the bounds), instead of 'hooks'
	void Step(GpuCloth& gpu, const opencloth::GridImex& g, int substeps, opencloth::Real dt, int drag,
	          const opencloth::Vec3& target, const gpu_obstacles::Obstacles& o,
	          const SubstepHooks* hooks = nullptr, const SelfInSolver* in_solver = nullptr) {
		if (in_solver && !integrate_self)
			integrate_self = Program(kPassVertex, WithDefine(gpu_shaders::kImexIntegrate, "SELF_CONTACTS").c_str());
		const GLuint integrate = in_solver ? integrate_self : this->integrate;		// this step's
		glDisable(GL_DEPTH_TEST);
		gpu.Forget();		// the drawing and the panel used OpenGL since the last step
		const float h = float(dt / substeps);
		const int ti = drag < 0 ? -1 : drag % width, tj = drag < 0 ? -1 : drag / width;
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		const float kd_forces = g.implicit_damping ? 0.0f : 1.0f;		// with implicit damping, not in f
		gpu.Use(forces);
		glUniform2i(loc(forces, "grid"), width, rows);
		glUniform3f(loc(forces, "rest"), float(g.rest()[0]), float(g.rest()[1]), float(g.rest()[2]));
		glUniform3f(loc(forces, "ks"), float(g.ks(0)), float(g.ks(1)), float(g.ks(2)));
		glUniform3f(loc(forces, "kd"), kd_forces * float(g.kd(0)), kd_forces * float(g.kd(1)), kd_forces * float(g.kd(2)));
		glUniform3f(loc(forces, "gravity"), float(g.forces.gravity.x), float(g.forces.gravity.y), float(g.forces.gravity.z));
		glUniform1f(loc(forces, "damping"), float(g.forces.damping));
		glUniform3f(loc(forces, "mouse"), float(g.mouse.ks), float(g.mouse.kd), float(g.mouse.max_force));
		glUniform2i(loc(forces, "drag_texel"), ti, tj);
		glUniform3f(loc(forces, "drag_target"), float(target.x), float(target.y), float(target.z));
		gpu.Use(damping);
		glUniform2i(loc(damping, "grid"), width, rows);
		glUniform1f(loc(damping, "h"), h);
		const GLint dir_loc = loc(damping, "dir"), group_loc = loc(damping, "group"), k_loc = loc(damping, "k");
		gpu.Use(multiply);
		glUniform2i(loc(multiply, "grid"), width, rows);
		glUniform3f(loc(multiply, "ks"), float(g.ks(0)), float(g.ks(1)), float(g.ks(2)));
		glUniform1f(loc(multiply, "h"), h);
		gpu.Use(update);
		glUniform1f(loc(update, "tol2"), float(g.tolerance * g.tolerance));
		// the corrector's pivot: the held particles as GridImex found them (HeldPivot)
		const opencloth::HeldPivot held = g.pivot();
		gpu.Use(moments_pass);
		glUniform1f(loc(moments_pass, "h"), h);
		glUniform1i(loc(moments_pass, "pivot_mode"), int(held.mode));
		glUniform3f(loc(moments_pass, "pivot"), float(held.point.x), float(held.point.y), float(held.point.z));
		gpu.Use(rotation);
		glUniform1i(loc(rotation, "pivot_mode"), int(held.mode));
		glUniform3f(loc(rotation, "pivot"), float(held.point.x), float(held.point.y), float(held.point.z));
		glUniform3f(loc(rotation, "axis"), float(held.axis.x), float(held.axis.y), float(held.axis.z));
		gpu.Use(integrate);
		glUniform1f(loc(integrate, "h"), h);
		glUniform1i(loc(integrate, "correct"), g.correct_rotation ? 1 : 0);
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
			if (in_solver) in_solver->begin(vel.texture);		// the self-contacts' pairs ahead
			const bool debug = GpuCloth::DebugNow() = GpuCloth::DebugSteps() > 0 && o.time + float(s) * h >= GpuCloth::DebugAt();		// #98: each stage's numbers
			if (debug) {
				std::printf("[debug-steps] GPU IMEX at %.4f s, substep %d of %d (h %.4g s)%s\n", double(o.time + float(s) * h), s + 1, substeps, double(h),
				            in_solver ? ", OGC's contacts in the integration" : "");
				gpu.DebugLine("positions at the start", gpu.cur);
				gpu.DebugLine("velocities at the start", vel);
			}
			const GLuint x = gpu.cur.texture;
			// 1. the forces (and m x, m for the corrector)
			if (g.correct_rotation)
				gpu.PassN(forces, { &b, &mass }, { { "x_tex", x }, { "v_tex", vel.texture }, { "pin_tex", pins } });
			else
				gpu.PassN(forces, { &b }, { { "x_tex", x }, { "v_tex", vel.texture }, { "pin_tex", pins } });
			// 2. the springs' damping, group by group
			for (int dir = 0; g.implicit_damping && dir < 6; dir++) {
				const int* d = opencloth::kGridSpringDirections[dir];
				const float k = -float(g.kd(d[2]));
				if (k <= 0)
					continue;
				for (int group = 0; group < 2; group++) {
					gpu.Use(damping);
					glUniform3i(dir_loc, d[0], d[1], d[2]);
					glUniform1i(group_loc, group);
					glUniform1f(k_loc, k);
					gpu.Pass(damping, vel_spare, { { "x_tex", x }, { "v_tex", vel.texture }, { "pin_tex", pins } });
					std::swap(vel, vel_spare);
				}
			}
			// 3. A y = b from the last y: u = A y, then y (0 if pinned), r = b - u, p = r
			int k = last;
			gpu.Pass(multiply, u, { { "w_tex", cg[k][0].texture }, { "pin_tex", pins } });
			gpu.PassTo(cg_framebuffer[1 - k], 3, start,
			           { { "b_tex", b.texture }, { "u_tex", u.texture }, { "v_tex", cg[k][0].texture }, { "pin_tex", pins } });
			k = 1 - k;
			reduction.Reduce(gpu, 1, cg[k][1].texture, b.texture, 0, &norms);
			for (int it = 0; it < g.iterations; it++) {
				gpu.Pass(multiply, u, { { "w_tex", cg[k][2].texture }, { "pin_tex", pins } });
				reduction.Reduce(gpu, 0, cg[k][1].texture, cg[k][2].texture, u.texture, nullptr);
				gpu.PassTo(cg_framebuffer[1 - k], 3, update,
				           { { "x_tex", cg[k][0].texture }, { "r_tex", cg[k][1].texture }, { "p_tex", cg[k][2].texture },
				             { "u_tex", u.texture }, { "sums", reduction.result() }, { "norms", norms.texture } });
				k = 1 - k;
			}
			last = k;
			const GLuint y = cg[k][0].texture;
			if (debug) gpu.DebugLine("the solve's y (CG)", cg[k][0]);
			// 4. the corrector's rotation
			if (g.correct_rotation) {
				reduction.Reduce(gpu, 2, mass.texture, 0, 0, &mass_sum);
				gpu.PassN(moments_pass, { &moments[0], &moments[1], &moments[2] },
				          { { "x_tex", x }, { "y_tex", y }, { "b_tex", b.texture }, { "pin_tex", pins }, { "mass_tex", mass_sum.texture } });
				reduction.Reduce(gpu, 2, moments[0].texture, 0, 0, &l_sum);
				reduction.Reduce(gpu, 2, moments[1].texture, 0, 0, &diag_sum);
				reduction.Reduce(gpu, 2, moments[2].texture, 0, 0, &off_sum);
				gpu.PassN(rotation, { &rot },
				          { { "mass_tex", mass_sum.texture }, { "l_tex", l_sum.texture }, { "diag_tex", diag_sum.texture }, { "off_tex", off_sum.texture } },
				          2, 1);
			}
			// 5. velocities, positions, the obstacles; the held particles where
			// they are at the substep's end
			gpu.Use(integrate);
			glUniform1f(held_time, o.time + float(s + 1) * h);
			if (in_solver) in_solver->bind(integrate, 14);		// past the pass's textures, before the field's 15
			gpu.PassN(integrate, { &gpu.spare, &vel_spare },
			          { { "x_tex", x }, { "v_tex", vel.texture }, { "y_tex", y }, { "pin_tex", pins }, { "rot_tex", rot.texture },
			            { "held_tex", gpu.held.texture } });
			std::swap(gpu.cur, gpu.spare);
			std::swap(vel, vel_spare);
			if (debug) {
				gpu.DebugLine("positions after integrating", gpu.cur);
				gpu.DebugLine("velocities after integrating", vel);
			}
			// 6. strain limiting
			for (int pass = 0; g.strain_limit && pass < g.strain_passes; pass++) {
				gpu.PassN(strain, { &gpu.spare, &vel_spare },
				          { { "x_tex", gpu.cur.texture }, { "v_tex", vel.texture }, { "pin_tex", pins } });
				std::swap(gpu.cur, gpu.spare);
				std::swap(vel, vel_spare);
			}
			if (hooks && hooks->end) hooks->end(s);
			if (in_solver) in_solver->end();		// the bounds
			if (debug) {
				gpu.DebugLine("velocities at the end", vel);
				GpuCloth::DebugSteps()--;
				GpuCloth::DebugNow() = false;
			}
		}
		gpu.Normals();
	}
};

}	// namespace gpu_cloth
