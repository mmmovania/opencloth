// Last modified: 24 December 2026
// demos/common/gpu_explicit.h: the mass-spring cloth with explicit (forward)
// or semi-implicit (symplectic) Euler in GLSL fragment shaders, on a GpuCloth
// (gpu_cloth.h): the passes of the demos demos/explicit_glsl
// (OpenCloth_ExplicitEuler_GLSL(GPGPU), OpenCloth_SemiImplicit_GLSL(GPGPU)) and
// of the OpenCloth app's GPU Explicit Euler and GPU Semi-implicit Euler.
// opencloth::GridExplicitEuler (core) is the same on the CPU, operation for
// operation; the web app has it in web/app/gpu_method.js, from the same shaders.
//
// The positions are the GpuCloth's (cur, spare), the velocities two textures
// of their own (vel, vel_spare); each pass writes both (two render targets).
// A substep is:
//   1. shaders/explicit_euler/step.frag: each particle's force (its 12
//      springs, gravity, air drag, the mouse: mass_spring/forces.glsl), its
//      new velocity and position, then the obstacles (collision/respond.glsl)
//   2. 'strain_passes' Jacobi passes of strain limiting
//      (implicit_euler/strain_limit.frag, the velocity changed by the
//      correction / h), as GPU Implicit Euler's
// then, once a step, the normals. Nothing is read back.
#pragma once

#include "gpu_cloth.h"
#include "opencloth/grid_explicit_euler.h"

#include <vector>

namespace gpu_cloth {

struct GpuExplicit {
	Target vel, vel_spare;
	GLuint step = 0, strain = 0;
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
		strain = Program(kPassVertex, gpu_shaders::kImplicitEulerStrainLimit);
	}
	void Release() {
		for (Target* t : { &vel, &vel_spare }) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
		}
		glDeleteProgram(step);
		glDeleteProgram(strain);
		*this = GpuExplicit();
	}

	// one step of dt in 'substeps' substeps with g's parameters (semi_implicit:
	// which Euler), the dragged particle (-1: none) and the mouse, and the
	// obstacles 'o' (gpu_obstacles.h)
	void Step(GpuCloth& gpu, const opencloth::GridExplicitEuler& g, int substeps, opencloth::Real dt, int drag,
	          const opencloth::Vec3& target, const gpu_obstacles::Obstacles& o) {
		glDisable(GL_DEPTH_TEST);
		gpu.Forget();		// the drawing and the panel used OpenGL since the last step
		const float h = float(dt / substeps);
		const int ti = drag < 0 ? -1 : drag % width, tj = drag < 0 ? -1 : drag / width;
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		gpu.Use(step);
		glUniform2i(loc(step, "grid"), width, rows);
		glUniform3f(loc(step, "rest"), float(g.rest()[0]), float(g.rest()[1]), float(g.rest()[2]));
		glUniform3f(loc(step, "ks"), float(g.ks(0)), float(g.ks(1)), float(g.ks(2)));
		glUniform3f(loc(step, "kd"), float(g.kd(0)), float(g.kd(1)), float(g.kd(2)));
		glUniform3f(loc(step, "gravity"), float(g.forces.gravity.x), float(g.forces.gravity.y), float(g.forces.gravity.z));
		glUniform1f(loc(step, "damping"), float(g.forces.damping));
		glUniform3f(loc(step, "mouse"), float(g.mouse.ks), float(g.mouse.kd), float(g.mouse.max_force));
		glUniform1f(loc(step, "h"), h);
		glUniform1i(loc(step, "semi_implicit"), g.semi_implicit ? 1 : 0);
		glUniform2i(loc(step, "drag_texel"), ti, tj);
		glUniform3f(loc(step, "drag_target"), float(target.x), float(target.y), float(target.z));
		o.Set(step, loc);
		const GLint held_time = loc(step, "held_time");
		gpu.Use(strain);
		glUniform2i(loc(strain, "grid"), width, rows);
		glUniform3f(loc(strain, "rest"), float(g.rest()[0]), float(g.rest()[1]), float(g.rest()[2]));
		glUniform1f(loc(strain, "max_stretch"), float(g.max_stretch));
		glUniform1f(loc(strain, "h"), h);

		const GLuint pins = gpu.pins.texture;
		for (int s = 0; s < substeps; s++) {
			// 1. forces, velocities and positions, the obstacles; the held
			// particles where they are at the substep's end
			gpu.Use(step);
			glUniform1f(held_time, o.time + float(s + 1) * h);
			gpu.PassN(step, { &gpu.spare, &vel_spare },
			          { { "x_tex", gpu.cur.texture }, { "v_tex", vel.texture }, { "pin_tex", pins }, { "held_tex", gpu.held.texture } });
			std::swap(gpu.cur, gpu.spare);
			std::swap(vel, vel_spare);
			// 2. strain limiting
			for (int pass = 0; g.strain_limit && pass < g.strain_passes; pass++) {
				gpu.PassN(strain, { &gpu.spare, &vel_spare },
				          { { "x_tex", gpu.cur.texture }, { "v_tex", vel.texture }, { "pin_tex", pins } });
				std::swap(gpu.cur, gpu.spare);
				std::swap(vel, vel_spare);
			}
		}
		gpu.Normals();
	}
};

}	// namespace gpu_cloth
