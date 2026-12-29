// Last modified: 29 December 2026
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
// StVK membrane's rest shape is two textures (each quad's triangles' Dm^-1;
// the solve finds the areas from them). A substep is:
//   1. pbd/integrate.frag (GPU PBD's, damping h / h_last): y, the initial
//      guess; the current positions become the previous
//   2. vbd/contacts.frag: each particle's contact at y
//   3. 'iterations' times 5 passes of vbd/solve.frag, one a colour
//      ((i + 2 j) mod 5): its particles' Newton steps; the very last pass
//      pushes every particle out of the obstacles
//   4. 'self' if given (the self-collision on the positions,
//      gpu_self_collision.h); the friction with the obstacles was the solve's
// then, once a step, the normals. Nothing is read back.
//
// With g.augmented, GPU AVBD (Giles, Diaz and Yuksel 2025): the state of
// shaders/vbd/avbd.glsl in two sets of textures that take turns (each
// spring's lambda, k and error at the start, four textures; each particle's
// contact's, two); after 2., vbd/avbd_springs.frag and avbd_contacts.frag
// warm start it; in 3. vbd/solve.frag compiled with AVBD reads it, and after
// each iteration the two shaders again make the dual step; the push out is a
// pass of its own after the last (the VBD solve of no colour), so that the
// dual step sees the positions before it, as VbdSolver's.
//
// With a SelfEnergy (#96: OGC's contact model), the cloth's contacts with
// itself are energies in the solve (vbd/solve.frag with SELF_CONTACTS,
// collision/ogc_energy.glsl): after 2. its 'begin' searches the pairs
// within reach of where the particles go (y) into the lists, each solve
// pass of a colour its 'bind' gives the program the lists and the energy's
// uniforms, and its 'end' takes the place of 4. (the bounds; no pushes).
#pragma once

#include "gpu_cloth.h"
#include "opencloth/grid_vbd.h"

#include <algorithm>
#include <functional>
#include <string>
#include <vector>

namespace gpu_cloth {

// the self-contacts as energies in the solve (gpu_self_collision.h's EnergyBegin, EnergyBind, EnergyEnd)
struct SelfEnergy {
	std::function<void(GLuint y)> begin;
	std::function<void(GLuint program, int unit)> bind;		// the program in use, the lists' texture unit
	std::function<void()> end;
};

struct GpuVbd {
	Target y, contact[3];			// y; each particle's contact
	Target tri[2];					// the StVK membrane's rest shape
	Target spring[2][4], state[2][2];	// AVBD's state, two sets in turn
	int now_state = 0;
	GLuint contacts = 0, solve = 0, solve_avbd = 0, avbd_springs = 0, avbd_contacts = 0;
	GLuint solve_self = 0, solve_avbd_self = 0;		// with SELF_CONTACTS, compiled when first used
	int width = 0, height = 0, rows = 0;
	float last_h = 0;				// the last substep's (0: none yet, at rest)
	int passes = 0;					// a step's, for the panel

	// the rest shape from g (Init with the GpuCloth's grids)
	void Create(const GpuCloth& gpu, const opencloth::GridVbd& g) {
		width = gpu.width;
		height = gpu.height;
		rows = gpu.rows;
		const std::size_t n = std::size_t(width) * std::size_t(height);
		std::vector<float> t0(4 * n, 0.0f), t1(4 * n, 0.0f);
		for (std::size_t k = 0; k < n; k++)
			for (int c = 0; c < 4; c++) {
				// a triangle that is not there (Area 0) all zeros, as the solve tells it
				t0[4 * k + std::size_t(c)] = g.Area(k, 0) > 0 ? float(g.Triangle(k, 0)[c]) : 0.0f;
				t1[4 * k + std::size_t(c)] = g.Area(k, 1) > 0 ? float(g.Triangle(k, 1)[c]) : 0.0f;
			}
		tri[0].Create(width, height, t0.data());
		tri[1].Create(width, height, t1.data());
		y.Create(width, height, nullptr);
		for (Target& t : contact) t.Create(width, height, nullptr);
		const std::vector<float> zero(4 * n, 0.0f);
		for (int k = 0; k < 2; k++) {
			for (Target& t : spring[k]) t.Create(width, height, zero.data());
			for (Target& t : state[k]) t.Create(width, height, zero.data());
		}
		now_state = 0;
		contacts = Program(kPassVertex, gpu_shaders::kVbdContacts);
		solve = Program(kPassVertex, gpu_shaders::kVbdSolve);
		solve_avbd = Program(kPassVertex, WithDefine(gpu_shaders::kVbdSolve, "AVBD").c_str());
		avbd_springs = Program(kPassVertex, gpu_shaders::kVbdAvbdSprings);
		avbd_contacts = Program(kPassVertex, gpu_shaders::kVbdAvbdContacts);
		last_h = 0;
	}
	void Release() {
		std::vector<Target*> all = { &y, &contact[0], &contact[1], &contact[2], &tri[0], &tri[1] };
		for (int k = 0; k < 2; k++) {
			for (Target& t : spring[k]) all.push_back(&t);
			for (Target& t : state[k]) all.push_back(&t);
		}
		for (Target* t : all) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
		}
		for (GLuint prog : { contacts, solve, solve_avbd, avbd_springs, avbd_contacts, solve_self, solve_avbd_self })
			if (prog) glDeleteProgram(prog);
		*this = GpuVbd();
	}

	// one step of dt in 'substeps' substeps with g's parameters, the dragged
	// particle (-1: none) and the mouse, the obstacles 'o' (gpu_obstacles.h),
	// and 'self' after the iterations if given
	void Step(GpuCloth& gpu, const opencloth::GridVbd& g, int substeps, opencloth::Real dt, int drag, const opencloth::Vec3& target,
	          const gpu_obstacles::Obstacles& o, const std::function<void()>& self = nullptr, const SelfEnergy* energy = nullptr) {
		if (energy && !solve_self) {
			solve_self = Program(kPassVertex, WithDefine(gpu_shaders::kVbdSolve, "SELF_CONTACTS").c_str());
			solve_avbd_self = Program(kPassVertex, WithDefine(WithDefine(gpu_shaders::kVbdSolve, "AVBD").c_str(), "SELF_CONTACTS").c_str());
		}
		const GLuint plain = solve, plain_avbd = solve_avbd;
		if (energy) { solve = solve_self; solve_avbd = solve_avbd_self; }		// this step's colour passes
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
		for (GLuint sp : { solve, solve_avbd }) {
			gpu.Use(sp);
			glUniform2i(loc(sp, "grid"), width, rows);
			glUniform3f(loc(sp, "rest"), float(g.Rest()[0]), float(g.Rest()[1]), float(g.Rest()[2]));
			glUniform3f(loc(sp, "spring_ks"), float(g.SpringKs(0)), float(g.SpringKs(1)), float(g.SpringKs(2)));
			glUniform3f(loc(sp, "spring_beta"), float(g.SpringBeta(0)), float(g.SpringBeta(1)), float(g.SpringBeta(2)));
			glUniform1i(loc(sp, "triangles"), g.material == 1 ? 1 : 0);
			glUniform1f(loc(sp, "triangle_beta"), float(g.triangle_beta));
			glUniform2f(loc(sp, "lame"), float(g.lame.mu), float(g.lame.lambda));
			glUniform1f(loc(sp, "h"), h);
			glUniform1f(loc(sp, "contact_k"), float(g.contact_stiffness));
			glUniform1f(loc(sp, "friction_eps"), float(g.friction_epsilon));
			glUniform2f(loc(sp, "mouse"), float(g.mouse.ks), float(g.mouse.max_force));
			glUniform2i(loc(sp, "drag_texel"), ti, tj);
			glUniform3f(loc(sp, "drag_target"), float(target.x), float(target.y), float(target.z));
		}
		gpu.Use(solve);
		o.Set(solve, loc);		// the push out (AVBD's solve has no obstacles)
		const bool aug = g.augmented;
		const opencloth::AvbdParams& a = g.avbd;
		auto set_avbd = [&](GLuint prog) {
			gpu.Use(prog);
			glUniform4f(loc(prog, "avbd"), float(a.alpha), float(a.beta), float(a.gamma), float(a.k_start));
			glUniform1f(loc(prog, "k_max"), float(a.k_max));
			glUniform1f(loc(prog, "h"), h);
		};
		if (aug) {
			set_avbd(solve_avbd);
			glUniform1i(loc(solve_avbd, "hard"), g.hard ? 1 : 0);
			set_avbd(avbd_springs);
			glUniform2i(loc(avbd_springs, "grid"), width, rows);
			glUniform3f(loc(avbd_springs, "rest"), float(g.Rest()[0]), float(g.Rest()[1]), float(g.Rest()[2]));
			glUniform3f(loc(avbd_springs, "spring_ks"), float(g.SpringKs(0)), float(g.SpringKs(1)), float(g.SpringKs(2)));
			glUniform1i(loc(avbd_springs, "hard"), g.hard ? 1 : 0);
			set_avbd(avbd_contacts);
		}
		const GLint last_loc = loc(solve, "last");
		const int iterations = std::max(1, g.iterations);
		// AVBD: the state's warm start (warm) or dual step from the positions x
		auto state_passes = [&](bool warm, GLuint x) {
			Target* sp = spring[now_state];
			Target* st = state[now_state];
			Target* sq = spring[1 - now_state];
			Target* sr = state[1 - now_state];
			gpu.Use(avbd_springs);
			glUniform1i(loc(avbd_springs, "warm"), warm ? 1 : 0);
			gpu.PassN(avbd_springs, { &sq[0], &sq[1], &sq[2], &sq[3] },
			          { { "x_tex", x }, { "pin_tex", gpu.pins.texture }, { "spring0_tex", sp[0].texture }, { "spring1_tex", sp[1].texture },
			            { "spring2_tex", sp[2].texture }, { "spring3_tex", sp[3].texture } });
			gpu.Use(avbd_contacts);
			glUniform1i(loc(avbd_contacts, "warm"), warm ? 1 : 0);
			gpu.PassN(avbd_contacts, { &sr[0], &sr[1] },
			          { { "x_tex", x }, { "start_tex", gpu.prev.texture }, { "pin_tex", gpu.pins.texture }, { "contact0_tex", contact[0].texture },
			            { "contact1_tex", contact[1].texture }, { "contact2_tex", contact[2].texture }, { "state0_tex", st[0].texture },
			            { "state1_tex", st[1].texture } });
			now_state = 1 - now_state;
			passes += 2;
		};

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
			if (energy) energy->begin(y.texture);		// the self-contacts' pairs, within reach of y
			if (aug) state_passes(true, gpu.prev.texture);		// AVBD's warm start, at x_t
			// 3. the colours: the first pass from y into cur, then cur and spare in turn
			GLuint now = y.texture;
			// a solve pass of 'colour' (kColours: none, the push out alone, AVBD's after its iterations)
			auto solve_pass = [&](int colour, bool last_pass, bool first) {
				const GLuint prog = aug && colour < opencloth::GridVbd::kColours ? solve_avbd : solve;
				gpu.Use(prog);
				glUniform1i(loc(prog, "colour"), colour);
				if (prog == solve) glUniform1i(last_loc, last_pass ? 1 : 0);
				Target& out = first ? gpu.cur : gpu.spare;
				const Target* sp = spring[now_state];
				const Target* st = state[now_state];
				if (energy) {		// the lists on a unit the pass's textures leave (VBD's 0 to 8 and the field's 15; AVBD's 0 to 14)
					energy->bind(prog, prog == solve ? 14 : 15);
					gpu.Forget();
				}
				if (prog == solve)
					gpu.Pass(prog, out, { { "x_tex", now }, { "start_tex", gpu.prev.texture }, { "y_tex", y.texture }, { "pin_tex", pins },
					                      { "contact0_tex", contact[0].texture }, { "contact1_tex", contact[1].texture },
					                      { "contact2_tex", contact[2].texture }, { "tri0_tex", tri[0].texture }, { "tri1_tex", tri[1].texture } });
				else gpu.Pass(prog, out, { { "x_tex", now }, { "start_tex", gpu.prev.texture }, { "y_tex", y.texture }, { "pin_tex", pins },
				                       { "contact0_tex", contact[0].texture }, { "contact1_tex", contact[1].texture },
				                       { "contact2_tex", contact[2].texture }, { "tri0_tex", tri[0].texture }, { "tri1_tex", tri[1].texture },
				                       { "spring0_tex", sp[0].texture }, { "spring1_tex", sp[1].texture },
				                       { "spring2_tex", sp[2].texture }, { "spring3_tex", sp[3].texture }, { "state0_tex", st[0].texture },
				                       { "state1_tex", st[1].texture } });
				if (!first) std::swap(gpu.cur, gpu.spare);
				now = gpu.cur.texture;
				passes++;
			};
			for (int it = 0; it < iterations; it++) {
				for (int colour = 0; colour < opencloth::GridVbd::kColours; colour++)
					solve_pass(colour, !aug && it + 1 == iterations && colour + 1 == opencloth::GridVbd::kColours, it == 0 && colour == 0);
				if (aug) state_passes(false, now);		// AVBD's dual step
			}
			if (aug) solve_pass(opencloth::GridVbd::kColours, true, false);		// the push out
			// 4. the self-collision (with the energy: the bounds)
			if (energy) energy->end();
			else if (self) self();
		}
		solve = plain;
		solve_avbd = plain_avbd;
		last_h = h;
		gpu.Normals();
	}
};

}	// namespace gpu_cloth
