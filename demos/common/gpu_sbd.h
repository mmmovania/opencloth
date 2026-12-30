// Last modified: 30 December 2026
// demos/common/gpu_sbd.h: strain based dynamics (Mueller, Chentanez, Kim and
// Macklin, "Strain Based Dynamics", SCA 2014; M. M. Movania, "Simulating
// Soft Bodies Using Strain Based Dynamics", Game Engine Gems 3, 2016) on the
// grid's triangles in GLSL fragment shaders, on a GpuCloth (gpu_cloth.h):
// the passes of the demo demos/sbd_glsl (glsl_sbd) and of
// the OpenCloth app's GPU SBD. opencloth::GridSbd (core) is the same on the
// CPU, operation for operation (its header has the steps); the web app has it
// in web/app/gpu_method.js, from the same shaders.
//
// The positions are the GpuCloth's: cur, prev (the substep's start and
// Verlet's velocity), spare. Three textures of the rest shape: each quad's two
// triangles' Q^-1 (at the quad's first corner) and each bending triple's
// rest distance (at its start). A substep is:
//   1. pbd/integrate.frag (GPU PBD's, damping d h / h_last): the prediction
//   2. 'iterations' times either 8 passes of sbd/triangles.frag (one group of
//      triangles that share no particle a pass) and 6 of sbd/bending.frag
//      (one group of triples a pass; Gauss-Seidel), or one pass of
//      sbd/jacobi.frag (Jacobi); the last pass of an iteration adds the mouse
//      and the obstacles
//   3. 'self' if given (the self-collision on the positions,
//      gpu_self_collision.h), then in a contact scene pbd/friction.frag
// With 'in_solver' (#96, OGC's contact model) the passes that end an
// iteration (the last bending pass, or the Jacobi pass) are compiled with
// SELF_CONTACTS: OGC's contacts as hard constraints there, as GPU XPBD's
// (sbd/strain.glsl's finish), within the displacement bounds, instead of 'self'
// then, once a step, the normals. Nothing is read back.
#pragma once

#include "gpu_cloth.h"
#include "opencloth/grid_sbd.h"

#include <cmath>
#include <functional>
#include <vector>

namespace gpu_cloth {

struct GpuSbd {
	Target tri[2], rest;			// the rest shape: each quad's triangles' Q^-1, the triples' rest distances
	GLuint triangles = 0, bending = 0, jacobi = 0;
	int width = 0, height = 0, rows = 0;
	float last_h = 0;				// the last substep's (0: none yet, at rest)
	int passes = 0;					// a step's, for the panel

	// the rest shape from g (Init with the GpuCloth's grids)
	void Create(const GpuCloth& gpu, const opencloth::GridSbd& g) {
		width = gpu.width;
		height = gpu.height;
		rows = gpu.rows;
		const std::size_t n = std::size_t(width) * std::size_t(height);
		std::vector<float> t0(4 * n, 0.0f), t1(4 * n, 0.0f), r(4 * n, 0.0f);
		for (std::size_t k = 0; k < n; k++)
			for (int c = 0; c < 4; c++) {
				t0[4 * k + std::size_t(c)] = float(g.Triangle(k, 0)[c]);
				t1[4 * k + std::size_t(c)] = float(g.Triangle(k, 1)[c]);
				if (c < 2) r[4 * k + std::size_t(c)] = float(g.BendRest(k, c));
			}
		tri[0].Create(width, height, t0.data());
		tri[1].Create(width, height, t1.data());
		rest.Create(width, height, r.data());
		triangles = Program(kPassVertex, gpu_shaders::kSbdTriangles);
		bending = Program(kPassVertex, gpu_shaders::kSbdBending);
		jacobi = Program(kPassVertex, gpu_shaders::kSbdJacobi);
		last_h = 0;
	}
	void Release() {
		for (Target* t : { &tri[0], &tri[1], &rest }) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
		}
		for (GLuint p : { triangles, bending, jacobi, bending_self, jacobi_self }) glDeleteProgram(p);
		*this = GpuSbd();
	}

	// one step of dt in 'substeps' substeps with g's parameters, the dragged
	// particle (-1: none) and the mouse, the obstacles 'o' (gpu_obstacles.h;
	// in a contact scene Coulomb's friction after the iterations), and 'self'
	// after the iterations if given
	GLuint bending_self = 0, jacobi_self = 0;		// with SELF_CONTACTS (#96), made the first time
	void Step(GpuCloth& gpu, const opencloth::GridSbd& g, int substeps, opencloth::Real dt, int drag, const opencloth::Vec3& target,
	          const gpu_obstacles::Obstacles& o, const std::function<void()>& self = nullptr, const SelfInSolver* in_solver = nullptr) {
		glDisable(GL_DEPTH_TEST);
		if (in_solver && !bending_self) {
			bending_self = Program(kPassVertex, WithDefine(gpu_shaders::kSbdBending, "SELF_CONTACTS").c_str());
			jacobi_self = Program(kPassVertex, WithDefine(gpu_shaders::kSbdJacobi, "SELF_CONTACTS").c_str());
		}
		const GLuint bending = in_solver ? bending_self : this->bending, jacobi = in_solver ? jacobi_self : this->jacobi;		// this step's
		gpu.Forget();		// the drawing and the panel used OpenGL since the last step
		const float h = float(dt / substeps);
		const int ti = drag < 0 ? -1 : drag % width, tj = drag < 0 ? -1 : drag / width;
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		const GLuint integrate = gpu.integrate, friction = gpu.friction;
		// PBD's velocity damping over h (without its pull towards the rigid
		// motion), times h / h_last for Verlet's velocity of the last substep
		const float kept = float(std::pow(double(g.velocity_damping), double(h / g.damping_step)));
		gpu.Use(integrate);
		glUniform3f(loc(integrate, "gravity"), float(g.gravity.x), float(g.gravity.y), float(g.gravity.z));
		glUniform1f(loc(integrate, "damping"), kept * (last_h > 0 ? h / last_h : 1.0f));
		glUniform1f(loc(integrate, "h"), h);
		glUniform2i(loc(integrate, "drag_texel"), ti, tj);
		glUniform3f(loc(integrate, "drag_target"), float(target.x), float(target.y), float(target.z));
		o.Set(integrate, loc);
		const GLint held_time = loc(integrate, "held_time");
		for (GLuint p : g.jacobi ? std::vector<GLuint>{ jacobi } : std::vector<GLuint>{ triangles, bending }) {
			gpu.Use(p);
			glUniform2i(loc(p, "grid"), width, rows);
			glUniform2f(loc(p, "k_stretch"), float(g.KStretch(0)), float(g.KStretch(1)));
			glUniform1f(loc(p, "k_shear"), float(g.KShear()));
			glUniform1f(loc(p, "k_area"), float(g.KArea()));
			glUniform1f(loc(p, "k_bend"), float(g.KBend()));
			glUniform1f(loc(p, "mouse_stiffness"), float(g.KMouse()));
			glUniform1i(loc(p, "modified_stretch"), g.modified_stretch ? 1 : 0);
			glUniform1i(loc(p, "normalized_shear"), g.normalized_shear ? 1 : 0);
			glUniform2i(loc(p, "drag_texel"), ti, tj);
			glUniform3f(loc(p, "drag_target"), float(target.x), float(target.y), float(target.z));
			o.Set(p, loc);
		}
		if (g.jacobi)
			glUniform1f(loc(jacobi, "relaxation"), float(g.relaxation));
		const GLint parity_loc = loc(triangles, "parity"), t_loc = loc(triangles, "t");
		const GLint axis_loc = loc(bending, "axis"), phase_loc = loc(bending, "phase"), last_loc = loc(bending, "last");
		const bool rub = o.coulomb && o.friction > 0;
		if (rub) {
			gpu.Use(friction);
			o.Set(friction, loc);
			glUniform1f(loc(friction, "h"), h);
			glUniform1f(loc(friction, "slack"), 1e-4f + 0.05f * o.offset);
		}
		// the bending passes run when it has stiffness; the last always (the
		// mouse and the obstacles)
		const int first_bending = g.KBend() > 0 ? 0 : 5;

		const GLuint pins = gpu.pins.texture;
		passes = 0;
		for (int s = 0; s < substeps; s++) {
			// 1. the prediction into the spare texture; the current one becomes
			// the previous; the held particles where they are at the substep's end
			gpu.Use(integrate);
			glUniform1f(held_time, o.time + float(s + 1) * h);
			gpu.Pass(integrate, gpu.spare, { { "x_tex", gpu.cur.texture }, { "prev_tex", gpu.prev.texture }, { "pin_tex", pins }, { "held_tex", gpu.held.texture } });
			std::swap(gpu.prev, gpu.cur);
			std::swap(gpu.cur, gpu.spare);
			passes++;
			if (in_solver) {		// the self-contacts' pairs, within reach of the prediction
				in_solver->begin(gpu.cur.texture);
				gpu.Use(g.jacobi ? jacobi : bending);
				in_solver->bind(g.jacobi ? jacobi : bending, 13);		// the lists and bounds on units the passes leave
			}
			// 2. the iterations
			for (int it = 0; it < g.iterations; it++) {
				if (g.jacobi) {
					gpu.Pass(jacobi, gpu.spare, { { "x_tex", gpu.cur.texture }, { "pin_tex", pins }, { "tri0_tex", tri[0].texture },
					                              { "tri1_tex", tri[1].texture }, { "rest_tex", rest.texture }, { "start_tex", gpu.prev.texture } });
					std::swap(gpu.cur, gpu.spare);
					passes++;
					continue;
				}
				for (int k = 0; k < 8; k++) {
					gpu.Use(triangles);
					glUniform2i(parity_loc, (k / 2) % 2, k / 4);
					glUniform1i(t_loc, k % 2);
					gpu.Pass(triangles, gpu.spare, { { "x_tex", gpu.cur.texture }, { "pin_tex", pins }, { "tri_tex", tri[k % 2].texture } });
					std::swap(gpu.cur, gpu.spare);
					passes++;
				}
				for (int k = first_bending; k < 6; k++) {
					gpu.Use(bending);
					glUniform1i(axis_loc, k < 3 ? 1 : 0);		// along the columns first, as MakeGrid's triples
					glUniform1i(phase_loc, k % 3);
					glUniform1i(last_loc, k == 5 ? 1 : 0);
					gpu.Pass(bending, gpu.spare, { { "x_tex", gpu.cur.texture }, { "pin_tex", pins }, { "rest_tex", rest.texture }, { "start_tex", gpu.prev.texture } });
					std::swap(gpu.cur, gpu.spare);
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
