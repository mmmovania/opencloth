// Last modified: 29 December 2026
// demos/common/gpu_explicit.h: the mass-spring cloth with explicit (forward)
// Euler, semi-implicit (symplectic) Euler, midpoint (RK2) or Runge-Kutta
// (RK4) in GLSL fragment shaders, on a GpuCloth (gpu_cloth.h): the passes of
// the demos demos/explicit_glsl (OpenCloth_ExplicitEuler_GLSL(GPGPU),
// OpenCloth_SemiImplicit_GLSL(GPGPU), OpenCloth_Midpoint_GLSL(GPGPU),
// OpenCloth_RK4_GLSL(GPGPU)) and of the OpenCloth app's GPU Explicit Euler,
// GPU Semi-implicit Euler, GPU Midpoint and GPU Runge-Kutta.
// opencloth::GridExplicitEuler (core) is the same on the CPU, operation for
// operation; the web app has it in web/app/gpu_method.js, from the same shaders.
//
// The positions are the GpuCloth's (cur, spare), the velocities two textures
// of their own (vel, vel_spare); each pass writes both (two render targets).
// A substep is:
//   1. explicit and semi-implicit Euler: shaders/explicit_euler/step.frag,
//      each particle's force (its 12 springs, gravity, air drag, the mouse:
//      mass_spring/forces.glsl), its new velocity and position, then the
//      obstacles (collision/respond.glsl). Midpoint and RK4: a pass of
//      shaders/explicit_euler/stage.frag for each of their 2 or 4 stages,
//      into the next state to evaluate and the running sum (four render
//      targets, stage[] ping-pong; midpoint needs no sum), the last stage
//      into the new state and through the obstacles
//   2. 'strain_passes' Jacobi passes of strain limiting
//      (implicit_euler/strain_limit.frag, the velocity changed by the
//      correction / h), as GPU Implicit Euler's
// then, once a step, the normals. Nothing is read back.
// With 'in_solver' (#96, OGC's contact model: gpu_cloth.h's SelfInSolver)
// the passes are compiled with SELF_CONTACTS, each force with the particle's
// contacts with the cloth itself, capped for the explicit step (collision/
// ogc_implicit.glsl's OGC_FORCE): begin at the substep's start (the search),
// bind before the passes (the lists on unit 14), end after the strain limit
// (the displacement bounds).
#pragma once

#include "gpu_cloth.h"
#include "opencloth/grid_explicit_euler.h"

#include <vector>

namespace gpu_cloth {

struct GpuExplicit {
	Target vel, vel_spare;
	// midpoint, RK4: the next state to evaluate (x, v) and the running sum
	// (x, v), twice; made at the first step that needs them
	Target stage[2][4];
	GLuint step = 0, strain = 0, stages = 0;
	GLuint step_self = 0, stages_self = 0;		// with SELF_CONTACTS (#96), made the first time
	int width = 0, height = 0, rows = 0;		// as the GpuCloth's

	// the velocities start at 0
	void Create(const GpuCloth& gpu) {
		width = gpu.width;
		height = gpu.height;
		rows = gpu.rows;
		const std::vector<float> zero(4 * std::size_t(width) * std::size_t(height), 0.0f);
		vel.Create(width, height, zero.data());
		vel_spare.Create(width, height, zero.data());
		step = Program(kPassVertex, gpu_shaders::kExplicitEulerStep);
		stages = Program(kPassVertex, gpu_shaders::kExplicitEulerStage);
		strain = Program(kPassVertex, gpu_shaders::kImplicitEulerStrainLimit);
	}
	void Release() {
		for (Target* t : { &vel, &vel_spare })
			Delete(*t);
		for (auto& set : stage)
			for (Target& t : set)
				if (t.texture) Delete(t);
		glDeleteProgram(step);
		glDeleteProgram(stages);
		glDeleteProgram(strain);
		for (GLuint q : { step_self, stages_self })
			if (q) glDeleteProgram(q);
		*this = GpuExplicit();
	}
	static void Delete(Target& t) {
		glDeleteTextures(1, &t.texture);
		glDeleteFramebuffers(1, &t.framebuffer);
	}

	// one step of dt in 'substeps' substeps with g's parameters (integrator:
	// which method), the dragged particle (-1: none) and the mouse, and the
	// obstacles 'o' (gpu_obstacles.h)
	void Step(GpuCloth& gpu, const opencloth::GridExplicitEuler& g, int substeps, opencloth::Real dt, int drag,
	          const opencloth::Vec3& target, const gpu_obstacles::Obstacles& o,
	          const SubstepHooks* hooks = nullptr, const SelfInSolver* in_solver = nullptr) {
		glDisable(GL_DEPTH_TEST);
		typedef opencloth::GridExplicitEuler G;
		const bool staged = g.integrator == G::kMidpoint || g.integrator == G::kRK4;
		if (in_solver && !step_self) {
			step_self = Program(kPassVertex, WithDefine(gpu_shaders::kExplicitEulerStep, "SELF_CONTACTS").c_str());
			stages_self = Program(kPassVertex, WithDefine(gpu_shaders::kExplicitEulerStage, "SELF_CONTACTS").c_str());
		}
		const GLuint step = in_solver ? step_self : this->step, stages = in_solver ? stages_self : this->stages;
		if (staged && !stage[0][0].texture)
			for (auto& set : stage)
				for (Target& t : set)
					t.Create(width, height, nullptr);
		gpu.Forget();		// the drawing, the panel (and making textures) used OpenGL since the last step
		const float h = float(dt / substeps);
		const int ti = drag < 0 ? -1 : drag % width, tj = drag < 0 ? -1 : drag / width;
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		const GLuint first = staged ? stages : step;
		gpu.Use(first);
		glUniform2i(loc(first, "grid"), width, rows);
		glUniform3f(loc(first, "rest"), float(g.rest()[0]), float(g.rest()[1]), float(g.rest()[2]));
		glUniform3f(loc(first, "ks"), float(g.ks(0)), float(g.ks(1)), float(g.ks(2)));
		glUniform3f(loc(first, "kd"), float(g.kd(0)), float(g.kd(1)), float(g.kd(2)));
		glUniform3f(loc(first, "gravity"), float(g.forces.gravity.x), float(g.forces.gravity.y), float(g.forces.gravity.z));
		glUniform1f(loc(first, "damping"), float(g.forces.damping));
		glUniform3f(loc(first, "mouse"), float(g.mouse.ks), float(g.mouse.kd), float(g.mouse.max_force));
		glUniform1f(loc(first, "h"), h);
		if (!staged)
			glUniform1i(loc(step, "semi_implicit"), g.integrator == G::kSemiImplicitEuler ? 1 : 0);
		glUniform2i(loc(first, "drag_texel"), ti, tj);
		glUniform3f(loc(first, "drag_target"), float(target.x), float(target.y), float(target.z));
		o.Set(first, loc);
		const GLint held_time = loc(first, "held_time");
		gpu.Use(strain);
		glUniform2i(loc(strain, "grid"), width, rows);
		glUniform3f(loc(strain, "rest"), float(g.rest()[0]), float(g.rest()[1]), float(g.rest()[2]));
		glUniform1f(loc(strain, "max_stretch"), float(g.max_stretch));
		glUniform1f(loc(strain, "h"), h);

		// the stages: the next state at x0 + ch k, the sum + w k (RK4) or the
		// new state x0 + w k (midpoint's second stage), as stage.frag says
		const bool rk4 = g.integrator == G::kRK4;
		const int count = rk4 ? 4 : 2;
		const float ch[4] = { h / 2, h / 2, h, 0 };
		const float rk4_w[4] = { h / 6, h / 3, h / 3, h / 6 }, mid_w[2] = { 0, h };
		const GLint ch_loc = loc(stages, "ch"), w_loc = loc(stages, "w"), sum_loc = loc(stages, "read_sum"), last_loc = loc(stages, "last");

		const GLuint pins = gpu.pins.texture;
		for (int s = 0; s < substeps; s++) {
			if (hooks && hooks->begin) hooks->begin(s);
			if (in_solver) in_solver->begin(vel.texture);		// the self-contacts' pairs ahead
			// 1. forces, velocities and positions, the obstacles; the held
			// particles where they are at the substep's end
			gpu.Use(first);
			glUniform1f(held_time, o.time + float(s + 1) * h);
			if (in_solver) in_solver->bind(first, 14);		// the lists, past every pass's textures
			if (!staged) {
				gpu.PassN(step, { &gpu.spare, &vel_spare },
				          { { "x_tex", gpu.cur.texture }, { "v_tex", vel.texture }, { "pin_tex", pins }, { "held_tex", gpu.held.texture } });
			} else {
				const GLuint x0 = gpu.cur.texture, v0 = vel.texture;
				for (int k = 0; k < count; k++) {
					glUniform1f(ch_loc, ch[k]);
					glUniform1f(w_loc, rk4 ? rk4_w[k] : mid_w[k]);
					glUniform1i(sum_loc, rk4 && k > 0 ? 1 : 0);
					glUniform1i(last_loc, k == count - 1 ? 1 : 0);
					const Target* in = stage[(k + 1) % 2];		// what the last stage wrote
					const GLuint ex = k == 0 ? x0 : in[0].texture, ev = k == 0 ? v0 : in[1].texture;
					if (k == count - 1) {		// into the new state
						if (rk4)
							gpu.PassN(stages, { &gpu.spare, &vel_spare },
							          { { "pin_tex", pins }, { "x_tex", ex }, { "v_tex", ev }, { "sx_tex", in[2].texture }, { "sv_tex", in[3].texture }, { "held_tex", gpu.held.texture } });
						else
							gpu.PassN(stages, { &gpu.spare, &vel_spare },
							          { { "pin_tex", pins }, { "x_tex", ex }, { "v_tex", ev }, { "x0_tex", x0 }, { "v0_tex", v0 }, { "held_tex", gpu.held.texture } });
					} else {
						Target* out = stage[k % 2];
						if (!rk4)		// midpoint: no sum
							gpu.PassN(stages, { &out[0], &out[1] },
							          { { "pin_tex", pins }, { "x_tex", ex }, { "v_tex", ev }, { "x0_tex", x0 }, { "v0_tex", v0 } });
						else if (k == 0)
							gpu.PassN(stages, { &out[0], &out[1], &out[2], &out[3] },
							          { { "pin_tex", pins }, { "x_tex", ex }, { "v_tex", ev }, { "x0_tex", x0 }, { "v0_tex", v0 } });
						else
							gpu.PassN(stages, { &out[0], &out[1], &out[2], &out[3] },
							          { { "pin_tex", pins }, { "x_tex", ex }, { "v_tex", ev }, { "x0_tex", x0 }, { "v0_tex", v0 },
							            { "sx_tex", in[2].texture }, { "sv_tex", in[3].texture } });
					}
				}
			}
			std::swap(gpu.cur, gpu.spare);
			std::swap(vel, vel_spare);
			// 2. strain limiting
			for (int pass = 0; g.strain_limit && pass < g.strain_passes; pass++) {
				gpu.PassN(strain, { &gpu.spare, &vel_spare },
				          { { "x_tex", gpu.cur.texture }, { "v_tex", vel.texture }, { "pin_tex", pins } });
				std::swap(gpu.cur, gpu.spare);
				std::swap(vel, vel_spare);
			}
			if (hooks && hooks->end) hooks->end(s);
			if (in_solver) in_solver->end();		// the bounds
		}
		gpu.Normals();
	}
};

}	// namespace gpu_cloth
