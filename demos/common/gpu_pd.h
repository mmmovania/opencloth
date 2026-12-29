// Last modified: 29 December 2026
// demos/common/gpu_pd.h: projective dynamics (Liu, Bargteil, O'Brien and
// Kavan, SIGGRAPH Asia 2013; Bouaziz, Martin, Liu, Kavan and Pauly, SIGGRAPH
// 2014) in GLSL fragment shaders with the global step by Jacobi sweeps and
// Chebyshev acceleration (Wang, SIGGRAPH Asia 2015), on a GpuCloth
// (gpu_cloth.h): the passes of the demo demos/pd_glsl
// (OpenCloth_PD_GLSL(GPGPU)) and of the OpenCloth app's GPU PD.
// opencloth::GridPd (core) is the same on the CPU, operation for operation
// (its header has the equations); the web app has it in
// web/app/gpu_method.js, from the same shaders.
//
// The positions are the GpuCloth's: cur, prev (the substep's start and
// Verlet's velocity), spare, and one more of its own ('extra') for
// Chebyshev's three iterates; y a texture of its own. Three textures of the
// rest shape: each quad's two triangles' Dm^-1 and their areas (the strain
// material). A substep is:
//   1. pbd/integrate.frag (GPU PBD's, damping h / h_last, the mouse as a
//      force): y; the current positions become the previous (x_n)
//   2. 'iterations' passes of pd/iterate.frag, x^(k+1) from x^k and x^(k-1)
//      (x^0 = x^-1 = y), each the local step and one Jacobi sweep and
//      Chebyshev's omega (computed here); the last adds the obstacles
//   3. 'self' if given (the self-collision on the positions,
//      gpu_self_collision.h), then in a contact scene pbd/friction.frag
// then, once a step, the normals. Nothing is read back.
//
// With a SelfInSolver (gpu_cloth.h; #96, OGC's contact model) the cloth's
// contacts with itself are projective terms in the global step instead of
// 3.'s pushes: after 1. its 'begin' searches the pairs within reach of y into
// the lists; every iteration, pd/iterate.frag compiled with SELF_CONTACTS
// (collision/ogc_projection.glsl) gets them from its 'bind', adds each
// particle's contact terms to its row and keeps it within its displacement
// bound; its 'end' then takes 3.'s place (the bounds of the next substep).
#pragma once

#include "gpu_cloth.h"
#include "opencloth/grid_pd.h"

#include <algorithm>
#include <functional>
#include <vector>

namespace gpu_cloth {

struct GpuPd {
	Target y, extra;				// y; Chebyshev's third iterate
	Target tri[2], area;			// the rest shape
	GLuint iterate = 0;
	GLuint iterate_self = 0;		// with SELF_CONTACTS, compiled when first used
	int width = 0, height = 0, rows = 0;
	float last_h = 0;				// the last substep's (0: none yet, at rest)
	float rho = 0;					// the spectral radius of the last step, for the panel
	int passes = 0;					// a step's, for the panel

	// the rest shape from g (Init with the GpuCloth's grids)
	void Create(const GpuCloth& gpu, const opencloth::GridPd& g) {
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
		extra.Create(width, height, nullptr);
		iterate = Program(kPassVertex, gpu_shaders::kPdIterate);
		last_h = 0;
	}
	void Release() {
		for (Target* t : { &y, &extra, &tri[0], &tri[1], &area }) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
		}
		glDeleteProgram(iterate);
		glDeleteProgram(iterate_self);
		*this = GpuPd();
	}

	// one step of dt in 'substeps' substeps with g's parameters (p: the
	// particles' masses, for the spectral radius), the dragged particle (-1:
	// none) and the mouse, the obstacles 'o' (gpu_obstacles.h; in a contact
	// scene Coulomb's friction after the iterations), and 'self' after the
	// iterations if given, or 'in_solver' (OGC's contacts as projective terms
	// in the iterations) if given
	void Step(GpuCloth& gpu, const opencloth::GridPd& g, const opencloth::ParticleData& p, int substeps, opencloth::Real dt, int drag,
	          const opencloth::Vec3& target, const gpu_obstacles::Obstacles& o, const std::function<void()>& self = nullptr,
	          const SelfInSolver* in_solver = nullptr) {
		if (in_solver && !iterate_self)
			iterate_self = Program(kPassVertex, WithDefine(gpu_shaders::kPdIterate, "SELF_CONTACTS").c_str());
		const GLuint iterate = in_solver ? iterate_self : this->iterate;		// this step's
		glDisable(GL_DEPTH_TEST);
		gpu.Forget();		// the drawing and the panel used OpenGL since the last step
		const float h = float(dt / substeps);
		const int ti = drag < 0 ? -1 : drag % width, tj = drag < 0 ? -1 : drag / width;
		auto loc = [&gpu](GLuint prog, const char* name) { return gpu.Uniform(prog, name); };
		const GLuint integrate = gpu.integrate, friction = gpu.friction;
		gpu.Use(integrate);
		glUniform3f(loc(integrate, "gravity"), float(g.gravity.x), float(g.gravity.y), float(g.gravity.z));
		glUniform1f(loc(integrate, "damping"), last_h > 0 ? h / last_h : 1.0f);		// Verlet's velocity of the last substep's h
		glUniform1f(loc(integrate, "h"), h);
		glUniform2i(loc(integrate, "drag_texel"), ti, tj);
		glUniform3f(loc(integrate, "drag_target"), float(target.x), float(target.y), float(target.z));
		glUniform3f(loc(integrate, "mouse_spring"), float(g.mouse.ks), float(g.mouse.kd), float(g.mouse.max_force));
		o.Set(integrate, loc);
		const GLint held_time = loc(integrate, "held_time");
		gpu.Use(iterate);
		glUniform2i(loc(iterate, "grid"), width, rows);
		glUniform3f(loc(iterate, "rest"), float(g.Rest()[0]), float(g.Rest()[1]), float(g.Rest()[2]));
		glUniform3f(loc(iterate, "spring_w"), float(g.SpringWeight(0)), float(g.SpringWeight(1)), float(g.SpringWeight(2)));
		glUniform1f(loc(iterate, "triangle_w"), float(g.TriangleWeight()));
		glUniform1f(loc(iterate, "h"), h);
		o.Set(iterate, loc);
		const GLint omega_loc = loc(iterate, "omega"), last_loc = loc(iterate, "last");
		const bool rub = o.coulomb && o.friction > 0;
		if (rub) {
			gpu.Use(friction);
			o.Set(friction, loc);
			glUniform1f(loc(friction, "h"), h);
			glUniform1f(loc(friction, "slack"), 1e-4f + 0.05f * o.offset);
		}
		rho = float(g.Radius(p, opencloth::Real(h)));
		// Chebyshev's omega for each iteration (the same every substep)
		const int iterations = std::max(1, g.iterations);		// at least one (GridPd's too)
		std::vector<float> omegas(static_cast<std::size_t>(iterations));
		opencloth::Real omega = 1;
		for (int it = 0; it < iterations; it++) {
			omega = opencloth::GridPd::Omega(it, g.chebyshev_delay, opencloth::Real(rho), omega);
			omegas[std::size_t(it)] = float(omega);
		}

		const GLuint pins = gpu.pins.texture;
		passes = 0;
		for (int s = 0; s < substeps; s++) {
			// 1. y; the current positions become the previous; the held
			// particles where they are at the substep's end
			gpu.Use(integrate);
			glUniform1f(held_time, o.time + float(s + 1) * h);
			gpu.Pass(integrate, y, { { "x_tex", gpu.cur.texture }, { "prev_tex", gpu.prev.texture }, { "pin_tex", pins }, { "held_tex", gpu.held.texture } });
			std::swap(gpu.prev, gpu.cur);
			passes++;
			if (in_solver) in_solver->begin(y.texture);		// the self-contacts' pairs, within reach of y
			// 2. the iterations: x^0 = x^-1 = y, the iterates in cur, spare
			// and extra in turn (prev, the substep's start, untouched)
			Target* ring[3] = { &gpu.cur, &gpu.spare, &extra };
			GLuint now = y.texture, before = y.texture;
			int out = 0;
			for (int it = 0; it < iterations; it++) {
				gpu.Use(iterate);
				glUniform1f(omega_loc, omegas[std::size_t(it)]);
				glUniform1i(last_loc, it + 1 == iterations ? 1 : 0);
				if (in_solver) {		// the lists and bounds on units the pass leaves, x_t as start_tex
					in_solver->bind(iterate, 13);
					gpu.Pass(iterate, *ring[out], { { "x_tex", now }, { "before_tex", before }, { "y_tex", y.texture }, { "pin_tex", pins },
					                                 { "tri0_tex", tri[0].texture }, { "tri1_tex", tri[1].texture }, { "area_tex", area.texture },
					                                 { "start_tex", gpu.prev.texture } });
				} else
				gpu.Pass(iterate, *ring[out], { { "x_tex", now }, { "before_tex", before }, { "y_tex", y.texture }, { "pin_tex", pins },
				                                 { "tri0_tex", tri[0].texture }, { "tri1_tex", tri[1].texture }, { "area_tex", area.texture } });
				before = now;
				now = ring[out]->texture;
				out = (out + 1) % 3;
				passes++;
			}
			// the last iterate becomes the current positions
			const int final_slot = (out + 2) % 3;
			if (final_slot == 1) std::swap(gpu.cur, gpu.spare);
			else if (final_slot == 2) std::swap(gpu.cur, extra);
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
