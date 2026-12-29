// Last modified: 29 December 2026
// demos/common/gpu_xpbd.h: extended position based dynamics (Macklin,
// Mueller and Chentanez, "XPBD: Position-Based Simulation of Compliant
// Constrained Dynamics", MIG 2016; "Small Steps in Physics Simulation",
// Macklin et al., SCA 2019) on the grid's springs in GLSL fragment shaders,
// on a GpuCloth (gpu_cloth.h): the passes of the demo demos/xpbd_glsl
// (OpenCloth_XPBD_GLSL(GPGPU)) and of the OpenCloth app's GPU XPBD.
// opencloth::GridXpbd (core) is the same on the CPU, operation for operation
// (its header has the equations); the web app has it in web/app/gpu_method.js,
// from the same shaders.
//
// The positions are the GpuCloth's: cur, prev (the substep's start, x_n, and
// Verlet's velocity), spare. The multipliers are two textures of their own,
// each twice (ping-pong): lambda 0 holds a particle's springs of directions 0
// to 3 (the springs it starts), lambda 1 those of 4 and 5 and the mouse's. A
// substep is:
//   1. pbd/integrate.frag (GPU PBD's, damping h / h_last): the prediction,
//      x' = x + (h / h_last) (x - x_prev) + g h^2; the multipliers cleared
//   2. 'iterations' times either 12 passes of xpbd/group.frag, one group of
//      springs that share no particle a pass (Gauss-Seidel), or one pass of
//      xpbd/jacobi.frag (Jacobi); the last pass of an iteration adds the mouse
//      and the obstacles
//   3. 'self' if given (the self-collision on the positions,
//      gpu_self_collision.h), then in a contact scene pbd/friction.frag
// then, once a step, the normals. Nothing is read back.
//
// With a SelfInSolver (gpu_cloth.h; #96, OGC's contact model) the cloth's
// contacts with itself are hard constraints in the iterations instead of 3.'s
// pushes: after 1. its 'begin' searches the pairs within reach of where the
// particles go into the lists; the last pass of each iteration, compiled with
// SELF_CONTACTS (xpbd/spring.glsl, collision/ogc_constraint.glsl), gets them
// from its 'bind', moves each particle by the mean of its contacts'
// corrections and keeps it within its displacement bound; its 'end' then
// takes 3.'s place (the bounds of the next substep).
#pragma once

#include "gpu_cloth.h"
#include "opencloth/grid_imex.h"		// kGridSpringDirections
#include "opencloth/grid_xpbd.h"

#include <functional>
#include <vector>

namespace gpu_cloth {

struct GpuXpbd {
	Target lambda[2][2];				// [texture][ping-pong]: lambda 0, lambda 1
	int live[2] = { 0, 0 };				// which of each holds the multipliers
	GLuint group = 0, jacobi = 0;
	GLuint group_self = 0, jacobi_self = 0;		// with SELF_CONTACTS, compiled when first used
	int width = 0, height = 0, rows = 0;
	float last_h = 0;					// the last substep's (0: none yet, at rest)
	int passes = 0;						// a step's, for the panel

	void Create(const GpuCloth& gpu) {
		width = gpu.width;
		height = gpu.height;
		rows = gpu.rows;
		const std::vector<float> zero(4 * std::size_t(width) * std::size_t(height), 0.0f);
		for (auto& t : lambda)
			for (Target& p : t)
				p.Create(width, height, zero.data());
		group = Program(kPassVertex, gpu_shaders::kXpbdGroup);
		jacobi = Program(kPassVertex, gpu_shaders::kXpbdJacobi);
		last_h = 0;
	}
	void Release() {
		for (auto& t : lambda)
			for (Target& p : t) {
				glDeleteTextures(1, &p.texture);
				glDeleteFramebuffers(1, &p.framebuffer);
			}
		for (GLuint prog : { group, jacobi, group_self, jacobi_self })
			glDeleteProgram(prog);
		*this = GpuXpbd();
	}

	// one step of dt in 'substeps' substeps with g's parameters, the dragged
	// particle (-1: none) and the mouse, the obstacles 'o' (gpu_obstacles.h;
	// in a contact scene Coulomb's friction after the iterations), and 'self'
	// after the iterations if given, or 'in_solver' (OGC's contacts as
	// constraints in the iterations) if given
	void Step(GpuCloth& gpu, const opencloth::GridXpbd& g, int substeps, opencloth::Real dt, int drag, const opencloth::Vec3& target,
	          const gpu_obstacles::Obstacles& o, const std::function<void()>& self = nullptr, const SelfInSolver* in_solver = nullptr) {
		if (in_solver && !group_self) {
			group_self = Program(kPassVertex, WithDefine(gpu_shaders::kXpbdGroup, "SELF_CONTACTS").c_str());
			jacobi_self = Program(kPassVertex, WithDefine(gpu_shaders::kXpbdJacobi, "SELF_CONTACTS").c_str());
		}
		const GLuint group = in_solver ? group_self : this->group, jacobi = in_solver ? jacobi_self : this->jacobi;		// this step's
		glDisable(GL_DEPTH_TEST);
		gpu.Forget();		// the drawing and the panel used OpenGL since the last step
		const float h = float(dt / substeps);
		const int ti = drag < 0 ? -1 : drag % width, tj = drag < 0 ? -1 : drag / width;
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		const GLuint integrate = gpu.integrate, friction = gpu.friction;
		gpu.Use(integrate);
		glUniform3f(loc(integrate, "gravity"), float(g.gravity.x), float(g.gravity.y), float(g.gravity.z));
		glUniform1f(loc(integrate, "damping"), last_h > 0 ? h / last_h : 1.0f);		// Verlet's velocity of the last substep's h
		glUniform1f(loc(integrate, "h"), h);
		glUniform2i(loc(integrate, "drag_texel"), ti, tj);
		glUniform3f(loc(integrate, "drag_target"), float(target.x), float(target.y), float(target.z));
		o.Set(integrate, loc);
		const GLint held_time = loc(integrate, "held_time");
		float alpha[3], gamma[3], on[3];
		for (int k = 0; k < 3; k++) {
			on[k] = g.ks(k) > 0 ? 1.0f : 0.0f;
			alpha[k] = on[k] > 0 ? float(g.Alpha(k, h)) : 0.0f;
			gamma[k] = on[k] > 0 ? float(g.Gamma(k, h)) : 0.0f;
		}
		const float mouse_alpha = g.mouse.ks > 0 ? float(1 / (g.mouse.ks * opencloth::Real(h) * h)) : 0.0f;
		const float mouse_limit = float(g.mouse.max_force) * h * h;
		const GLuint solver = g.jacobi ? jacobi : group;
		gpu.Use(solver);
		glUniform2i(loc(solver, "grid"), width, rows);
		glUniform3f(loc(solver, "rest"), float(g.rest()[0]), float(g.rest()[1]), float(g.rest()[2]));
		glUniform3f(loc(solver, "alpha"), alpha[0], alpha[1], alpha[2]);
		glUniform3f(loc(solver, "gamma"), gamma[0], gamma[1], gamma[2]);
		glUniform3f(loc(solver, "on"), on[0], on[1], on[2]);
		glUniform2f(loc(solver, "mouse"), mouse_alpha, mouse_limit);
		glUniform2i(loc(solver, "drag_texel"), ti, tj);
		glUniform3f(loc(solver, "drag_target"), float(target.x), float(target.y), float(target.z));
		o.Set(solver, loc);
		if (g.jacobi)
			glUniform1f(loc(solver, "relaxation"), float(g.relaxation));
		const GLint d_loc = loc(group, "d"), group_loc = loc(group, "group"), last_loc = loc(group, "last");
		const bool rub = o.coulomb && o.friction > 0;
		if (rub) {
			gpu.Use(friction);
			o.Set(friction, loc);
			glUniform1f(loc(friction, "h"), h);
			glUniform1f(loc(friction, "slack"), 1e-4f + 0.05f * o.offset);
		}
		// the group passes run: those of the kinds with stiffness, and always
		// the last (dir 5, group 1), which adds the mouse and the obstacles
		std::vector<int> groups;
		for (int dir = 0; dir < 6; dir++)
			for (int k = 0; k < 2; k++)
				if (on[opencloth::kGridSpringDirections[dir][2]] > 0 || (dir == 5 && k == 1))
					groups.push_back(2 * dir + k);

		const GLuint pins = gpu.pins.texture;
		passes = 0;
		static const float zero[4] = { 0, 0, 0, 0 };
		for (int s = 0; s < substeps; s++) {
			// 1. the prediction into the spare texture; the current one becomes
			// the previous (x_n); the held particles where they are at the
			// substep's end; the multipliers 0
			gpu.Use(integrate);
			glUniform1f(held_time, o.time + float(s + 1) * h);
			gpu.Pass(integrate, gpu.spare, { { "x_tex", gpu.cur.texture }, { "prev_tex", gpu.prev.texture }, { "pin_tex", pins }, { "held_tex", gpu.held.texture } });
			std::swap(gpu.prev, gpu.cur);
			std::swap(gpu.cur, gpu.spare);
			for (int t = 0; t < 2; t++) {
				gpu.BindFramebuffer(lambda[t][live[t]].framebuffer);
				glClearBufferfv(GL_COLOR, 0, zero);
			}
			passes++;
			if (in_solver) in_solver->begin(gpu.cur.texture);		// the self-contacts' pairs, within reach of the prediction
			// 2. the iterations
			for (int it = 0; it < g.iterations; it++) {
				if (g.jacobi) {
					if (in_solver) { gpu.Use(jacobi); in_solver->bind(jacobi, 13); }		// the lists and bounds on units the pass leaves
					Target &l0 = lambda[0][live[0]], &l1 = lambda[1][live[1]];
					gpu.PassN(jacobi, { &gpu.spare, &lambda[0][1 - live[0]], &lambda[1][1 - live[1]] },
					          { { "x_tex", gpu.cur.texture }, { "start_tex", gpu.prev.texture }, { "pin_tex", pins },
					            { "lambda0_tex", l0.texture }, { "lambda1_tex", l1.texture } });
					std::swap(gpu.cur, gpu.spare);
					live[0] = 1 - live[0];
					live[1] = 1 - live[1];
					passes++;
					continue;
				}
				for (std::size_t k = 0; k < groups.size(); k++) {
					const int dir = groups[k] / 2, t = dir < 4 ? 0 : 1;
					gpu.Use(group);
					glUniform1i(d_loc, dir);
					glUniform1i(group_loc, groups[k] % 2);
					glUniform1i(last_loc, k + 1 == groups.size() ? 1 : 0);
					if (in_solver && k + 1 == groups.size()) in_solver->bind(group, 13);
					gpu.PassN(group, { &gpu.spare, &lambda[t][1 - live[t]] },
					          { { "x_tex", gpu.cur.texture }, { "start_tex", gpu.prev.texture }, { "pin_tex", pins },
					            { "lambda_tex", lambda[t][live[t]].texture } });
					std::swap(gpu.cur, gpu.spare);
					live[t] = 1 - live[t];
					passes++;
				}
			}
			// 3. the self-collision (in the solver: the bounds), then the friction with the obstacles
			if (in_solver)
				in_solver->end();
			else if (self)
				self();
			if (rub) {
				gpu.Pass(friction, gpu.spare, { { "x_tex", gpu.cur.texture }, { "prev_tex", gpu.prev.texture }, { "pin_tex", pins } });
				std::swap(gpu.cur, gpu.spare);
				passes++;
			}
		}
		last_h = h;
		gpu.Normals();
	}
};

}	// namespace gpu_cloth
