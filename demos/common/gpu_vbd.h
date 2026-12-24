// Last modified: 24 December 2026
// demos/common/gpu_vbd.h: vertex block descent (Chen, Liu, Yang and Yuksel,
// "Vertex Block Descent", SIGGRAPH 2024) in GLSL fragment shaders, on a
// GpuCloth (gpu_cloth.h): the passes of the demo demos/vbd_glsl
// (OpenCloth_VBD_GLSL(GPGPU)) and of the OpenCloth app's GPU VBD.
// opencloth::GridVbd (core) is the same on the CPU, operation for operation
// (its header has the steps); the web app has it in web/app/gpu_method.js,
// from the same shaders.
//
// The positions are the GpuCloth's: cur, prev (x_t, and Verlet's velocity),
// spare; y a texture of its own; each particle's contact three (target and
// whether there is one, normal and friction, the surface's velocity). The
// StVK membrane's rest shape is three textures as GPU PD's (each quad's
// triangles' Dm^-1 and areas). A substep is:
//   1. pbd/integrate.frag (GPU PBD's, damping h / h_last): y, the initial
//      guess; the current positions become the previous
//   2. vbd/contacts.frag: each particle's contact at y
//   3. 'iterations' times 5 passes of vbd/solve.frag, one a colour
//      ((i + 2 j) mod 5): its particles' Newton steps; the very last pass
//      pushes every particle out of the obstacles
//   4. 'self' if given (the self-collision on the positions,
//      gpu_self_collision.h); the friction with the obstacles was the solve's
// then, once a step, the normals. Nothing is read back.
#pragma once

#include "gpu_cloth.h"
#include "opencloth/grid_vbd.h"

#include <algorithm>
#include <functional>
#include <vector>

namespace gpu_cloth {

struct GpuVbd {
	Target y, contact[3];			// y; each particle's contact
	Target tri[2], area;			// the StVK membrane's rest shape
	GLuint contacts = 0, solve = 0;
	int width = 0, height = 0, rows = 0;
	float last_h = 0;				// the last substep's (0: none yet, at rest)
	int passes = 0;					// a step's, for the panel

	// the rest shape from g (Init with the GpuCloth's grids)
	void Create(const GpuCloth& gpu, const opencloth::GridVbd& g) {
		width = gpu.width;
		height = gpu.height;
		rows = gpu.rows;
		const std::size_t n = std::size_t(width) * std::size_t(height);
		std::vector<float> t0(4 * n, 0.0f), t1(4 * n, 0.0f), a(4 * n, 0.0f);
		for (std::size_t k = 0; k < n; k++) {
			for (int c = 0; c < 4; c++) {
				t0[4 * k + std::size_t(c)] = float(g.Triangle(k, 0)[c]);
				t1[4 * k + std::size_t(c)] = float(g.Triangle(k, 1)[c]);
			}
			a[4 * k] = float(g.Area(k, 0));
			a[4 * k + 1] = float(g.Area(k, 1));
		}
		tri[0].Create(width, height, t0.data());
		tri[1].Create(width, height, t1.data());
		area.Create(width, height, a.data());
		y.Create(width, height, nullptr);
		for (Target& t : contact) t.Create(width, height, nullptr);
		contacts = Program(kPassVertex, gpu_shaders::kVbdContacts);
		solve = Program(kPassVertex, gpu_shaders::kVbdSolve);
		last_h = 0;
	}
	void Release() {
		for (Target* t : { &y, &contact[0], &contact[1], &contact[2], &tri[0], &tri[1], &area }) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
		}
		glDeleteProgram(contacts);
		glDeleteProgram(solve);
		*this = GpuVbd();
	}

	// one step of dt in 'substeps' substeps with g's parameters, the dragged
	// particle (-1: none) and the mouse, the obstacles 'o' (gpu_obstacles.h),
	// and 'self' after the iterations if given
	void Step(GpuCloth& gpu, const opencloth::GridVbd& g, int substeps, opencloth::Real dt, int drag, const opencloth::Vec3& target,
	          const gpu_obstacles::Obstacles& o, const std::function<void()>& self = nullptr) {
		glDisable(GL_DEPTH_TEST);
		gpu.Forget();		// the drawing and the panel used OpenGL since the last step
		const float h = float(dt / substeps);
		const int ti = drag < 0 ? -1 : drag % width, tj = drag < 0 ? -1 : drag / width;
		auto loc = [&gpu](GLuint prog, const char* name) { return gpu.Uniform(prog, name); };
		const GLuint integrate = gpu.integrate;
		gpu.Use(integrate);
		glUniform3f(loc(integrate, "gravity"), float(g.gravity.x), float(g.gravity.y), float(g.gravity.z));
		glUniform1f(loc(integrate, "damping"), last_h > 0 ? h / last_h : 1.0f);		// Verlet's velocity of the last substep's h
		glUniform1f(loc(integrate, "h"), h);
		glUniform2i(loc(integrate, "drag_texel"), ti, tj);
		glUniform3f(loc(integrate, "drag_target"), float(target.x), float(target.y), float(target.z));
		glUniform3f(loc(integrate, "mouse_spring"), 0.0f, 0.0f, 0.0f);		// the mouse is the solve's
		o.Set(integrate, loc);
		const GLint held_time = loc(integrate, "held_time");
		gpu.Use(contacts);
		o.Set(contacts, loc);
		gpu.Use(solve);
		glUniform2i(loc(solve, "grid"), width, rows);
		glUniform3f(loc(solve, "rest"), float(g.Rest()[0]), float(g.Rest()[1]), float(g.Rest()[2]));
		glUniform3f(loc(solve, "spring_ks"), float(g.SpringKs(0)), float(g.SpringKs(1)), float(g.SpringKs(2)));
		glUniform3f(loc(solve, "spring_beta"), float(g.SpringBeta(0)), float(g.SpringBeta(1)), float(g.SpringBeta(2)));
		glUniform1i(loc(solve, "triangles"), g.material == 1 ? 1 : 0);
		glUniform1f(loc(solve, "triangle_beta"), float(g.triangle_beta));
		glUniform2f(loc(solve, "lame"), float(g.lame.mu), float(g.lame.lambda));
		glUniform1f(loc(solve, "h"), h);
		glUniform1f(loc(solve, "contact_k"), float(g.contact_stiffness));
		glUniform1f(loc(solve, "friction_eps"), float(g.friction_epsilon));
		glUniform2f(loc(solve, "mouse"), float(g.mouse.ks), float(g.mouse.max_force));
		glUniform2i(loc(solve, "drag_texel"), ti, tj);
		glUniform3f(loc(solve, "drag_target"), float(target.x), float(target.y), float(target.z));
		o.Set(solve, loc);
		const GLint colour_loc = loc(solve, "colour"), last_loc = loc(solve, "last");
		const int iterations = std::max(1, g.iterations);

		const GLuint pins = gpu.pins.texture;
		passes = 0;
		for (int s = 0; s < substeps; s++) {
			// 1. y; the current positions become the previous (x_t)
			gpu.Use(integrate);
			glUniform1f(held_time, o.time + float(s + 1) * h);
			gpu.Pass(integrate, y, { { "x_tex", gpu.cur.texture }, { "prev_tex", gpu.prev.texture }, { "pin_tex", pins }, { "held_tex", gpu.held.texture } });
			std::swap(gpu.prev, gpu.cur);
			// 2. the contacts at y
			gpu.PassN(contacts, { &contact[0], &contact[1], &contact[2] }, { { "y_tex", y.texture } });
			passes += 2;
			// 3. the colours: the first pass from y into cur, then cur and spare in turn
			GLuint now = y.texture;
			for (int it = 0; it < iterations; it++)
				for (int colour = 0; colour < opencloth::GridVbd::kColours; colour++) {
					const bool first = it == 0 && colour == 0;
					gpu.Use(solve);
					glUniform1i(colour_loc, colour);
					glUniform1i(last_loc, it + 1 == iterations && colour + 1 == opencloth::GridVbd::kColours ? 1 : 0);
					Target& out = first ? gpu.cur : gpu.spare;
					gpu.Pass(solve, out, { { "x_tex", now }, { "start_tex", gpu.prev.texture }, { "y_tex", y.texture }, { "pin_tex", pins },
					                       { "contact0_tex", contact[0].texture }, { "contact1_tex", contact[1].texture },
					                       { "contact2_tex", contact[2].texture }, { "tri0_tex", tri[0].texture }, { "tri1_tex", tri[1].texture },
					                       { "area_tex", area.texture } });
					if (!first) std::swap(gpu.cur, gpu.spare);
					now = gpu.cur.texture;
					passes++;
				}
			// 4. the self-collision
			if (self)
				self();
		}
		last_h = h;
		gpu.Normals();
	}
};

}	// namespace gpu_cloth
