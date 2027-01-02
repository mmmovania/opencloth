// Last modified: 2 January 2027
// demos/common/gpu_self_collision.h: the GPU cloth kept off itself (#76), as
// the CPU methods' collision pass does it (opencloth::CollisionPass::Apply,
// step 2; core/src/ccd.cpp), in fragment shaders:
//   - in each substep, after the solver: the displacement limit
//     (shaders/collision/self_limit.frag: at most max_speed h from the
//     substep's start), the positions where the pairs are gathered copied
//     (gather), the cloth's vertices, triangles and edges put into the box
//     hash with boxes over their paths in the substep, from the substep's
//     start to there (gpu_blocks.h BoxHash; shaders/collision/box_hash.glsl),
//     opencloth::HashBroadPhase's broad phase: each particle finds the
//     primitives whose boxes overlap its own and its triangles' and edges'
//     (as the CPU's collision pass, whose boxes span each substep), the
//     search for the contacts once
//     (shaders/collision/self_gather.frag: SelfCollision::Gather, each
//     particle's contacts kept as codes in the 16 layers of a texture array,
//     'lists': their number, then up to 31; a second search the next 32,
//     for the particles with more, #91), then
//     'iterations' pushes apart (self_push.frag: ApplyGathered, the
//     obstacles kept after each) and the friction between the layers
//     (self_friction.frag: ApplyGatheredFriction), both from those codes
//   - with CCD on, the displacement bounds off and the proximity tests (#92):
//     'ccd_passes' passes of continuous collision detection after either
//     mode's self-collision (Ccd(): shaders/collision/self_ccd.frag,
//     collision/ccd.glsl; SelfCollision::Resolve's passes in Jacobi form)
//     and, with the impact zones on (#93), the rigid impact zones and the
//     last fail-safe (Zones(): zone_label.frag, zone_sum.vert, zone_move.frag,
//     zone_failsafe.frag; Resolve's steps 2 and 3)
//   - untangling (#94): while the cloth is through itself (Tangled(): its
//     edge-triangle crossings counted every few frames, read back), each
//     substep's self-collision is replaced by passes of intersection contour
//     minimization (Untangle(): collision/untangle.frag, collision/icm.glsl)
// A contact is a vertex closer than the thickness to a triangle not its own,
// or an edge to an edge (shaders/collision/proximity.glsl, proximity.cpp's
// tests), the side from the substep's start (the previous positions). A
// fragment writes only its own particle, so these are the Jacobi form of
// the CPU's: opencloth::SelfCollision with 'jacobi' on computes the same,
// and demos/gpu_checks checks the two against each other. The web app has
// the same in web/app/gpu_method.js.
//
// The hash enters a box in at most 2 x 2 x 2 cells, so its cells are as wide
// as the widest box, a triangle's: a quad's diagonal stretched up to 50 %,
// the thickness and the path, at most max_speed h (the limit keeps it so).
// Built once a frame instead (as before 28 December 2026), with 0.3 of the
// spacing of motion allowed a frame (0.9 m/s on the funnel's cloth, which
// falls at 6 m/s), the pairs of faster particles were lost.
#pragma once

#include "gpu_blocks.h"
#include "gpu_stages.h"
#include "opencloth/ogc.h"		// kOgcEdgeSlack

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace gpu_cloth {

struct GpuSelfCollision {
	// the CPU's settings (ClothMethod::collision; CollisionPass)
	float thickness = 0.01f;		// kept between the layers (m); at most 0.2 of the spacing, as the CPU's
	int iterations = 4;				// times the pairs are pushed apart
	float friction = 0.3f;			// Coulomb's, between the layers
	float max_correction = 0.1f;	// the furthest one pair moves a particle in one push (m)

	int columns = 0, rows = 0;
	float spacing = 0.1f;
	gpu_blocks::Blocks blocks;
	gpu_blocks::BoxHash hash;
	// the broad phase: 0 the box hash, 1 the linear BVH (#40; made and its
	// programs compiled when first chosen)
	int broad_phase = 0;
	gpu_blocks::BoxBvh bvh;
	bool bvh_built = false;			// this frame: refitted after the first build
	// the contact model: the proximity tests, or Offset Geometric Contact's
	// sets (#96; OGC defined in self_contacts.glsl, collision/ogc.glsl)
	bool ogc = false;
	// the search, the pushes, the friction, the sweeps and the second search
	// for each broad phase (+1 the BVH) and contact model (+2 OGC), each set
	// compiled when first chosen
	GLuint variant[4][5] = {};
	Target hash_x, gather;			// the positions the hash was built from; where the pairs are gathered
	// the displacement bounds after Offset Geometric Contact (#95; Chen et
	// al., SIGGRAPH 2025): with 'bounds' each particle of a position-based
	// method moves at most its own bound in a substep (self_bound.frag: gamma times
	// its distance to the nearest primitive it is not part of, within the
	// query radius), and no more than max_speed h still; found at the end of
	// each substep for the next (and at the frame's start)
	bool bounds = true;
	// each particle's query radius its own (#91, after OGC's small r_q;
	// self_bound.frag): the thickness + max(its move, bound_floor_speed x the
	// time) / gamma, at most r_q; its move the substep before, twice (the
	// position-based methods) or its path ahead (the force-based ones). Off:
	// every particle r_q
	bool adaptive_bounds = true;
	float bound_floor_speed = 2.0f;		// m/s: a particle at rest may still start this fast (the sphere's surface moves at about 1)
	float gamma = 0.45f;			// OGC's gamma_p (below 1/2)
	Target bound;					// r: each particle's bound
	GLuint bound_program[2] = {};	// self_bound.frag, for the hash and the BVH
	// the force-based methods' bounds: found at each gathering, where the
	// particles were (hash_x), through a BVH of their own (the broad phase's
	// boxes follow the paths ahead, which the sweeps' searches again need),
	// built at the frame's first gathering and refitted at the others
	gpu_blocks::BoxBvh bound_bvh;
	bool bound_bvh_built = false;
	// each particle's contacts: their number, then up to 31 codes, in the
	// first 8 layers of a texture array (the search draws them at once:
	// 'lists_fb'); the next 32 in the 8 after, for a particle with more (#91:
	// SearchMore, through 'more', copied in), so that it does not search
	// again in each pass after
	static const int kListLayers = 8;
	static const int kListCodes = 4 * kListLayers - 1, kAllCodes = kListCodes + 4 * kListLayers;
	GLuint lists = 0, lists_fb = 0, more = 0, more_fb = 0, copy_fb = 0;
	GLuint search_more = 0;			// self_gather.frag with SECOND_LIST, of the variant chosen
	// --gpu-bench: after each search the most contacts a particle had and how
	// many particles had more than the lists hold (searching again), the most
	// of each over the run
	bool stats = false;
	int most_contacts = 0, most_over = 0;
	bool stats_in_solver = false;	// the counts are EnergyBegin's: a particle over the lists keeps its first pairs (the solver cannot search)
	GLuint search = 0, push = 0, rub = 0, copy = 0, limit = 0;
	GLuint limit_velocity = 0;		// self_limit.frag with VELOCITY (ImplicitEnd), made when first used
	// the force-based methods' (velocity mode, below): the substep's start
	// positions, two velocities for Verlet's sweeps; the passes
	Target from, verlet_v[2];
	GLuint ahead = 0, sweep = 0;
	int regather = 8;				// gathered again every this many substeps (ClothMethod::collision.regather)
	int sweeps = 4;					// CollisionPass::velocity_sweeps
	float separation_time = 0.02f;	// CollisionPass::separation_time
	float max_speed = 10.0f;		// the displacement limit (m/s; self_limit.frag, the last sweep of self_velocity.frag)
	int substep_count = 0;
	float cell = 1, margin = 0;
	// continuous collision detection (#92; ClothMethod::collision.ccd): with
	// the displacement bounds off, 'ccd_passes' passes of self_ccd.frag after
	// each substep's self-collision (the CPU's Resolve: the broad phase of the
	// paths from the substep's start again, each pair tested along its path,
	// pushed apart), each particle moved at most half the spacing a pass
	// (CollisionPass's max_correction); programs for the position-based and
	// force-based (VELOCITY) methods, each broad phase, made when first used
	bool ccd = false;
	int ccd_passes = 2;
	GLuint ccd_program[2][2] = {};
	// the rigid impact zones and the last fail-safe after the CCD passes (#93;
	// ClothMethod::collision.impact_zones), as SelfCollision::Resolve's steps 2
	// and 3: 'zone_rounds' rounds of the search for the pairs still passing
	// through each other (self_gather.frag with CCD, ccd_proximity 0), the
	// zones' labels ('label_passes' of zone_label.frag), their sums (points
	// drawn into their roots' texels with blending: zone_sum.vert) and the
	// rigid motion (zone_move.frag); then 'failsafe_rounds' searches, each
	// putting back to its start every free particle still crossing
	// (zone_failsafe.frag). Fixed numbers of rounds (the CPU's go on until
	// nothing crosses: a read back would stall the GPU). Made when first used.
	// untangling (#94; ClothMethod::collision.untangle): every 'untangle_every'
	// frames (every frame while tangled) Tangled() counts the edge-triangle
	// crossings where the particles are (untangle.frag with COUNT, read
	// back); while any, each substep's self-collision is replaced by
	// 'untangle_rounds' passes of intersection contour minimization
	// (Untangle(): the broad phase where the particles are, untangle.frag),
	// each crossing moving its edge and triangle apart by 'untangle_step'
	// times the spacing a pass, as the CPU's collision pass untangles a
	// tangled step instead of colliding it. untangle_checked: Tangled()
	// already ran this frame (the callers clear it when done with it).
	bool untangle = true, tangled = false, untangle_checked = false;
	int untangle_rounds = 4, untangle_every = 10, untangle_frames = 0, last_crossings = 0;
	float untangle_step = 0.1f;
	GLuint untangle_program[2][2][2] = {};		// [count][velocity][broad phase]
	bool impact_zones = true;
	int zone_rounds = 2, label_passes = 8, failsafe_rounds = 2;		// (each round a broad phase, a search and its passes: every substep, so kept few)
	Target labels[2], sums[5];
	GLuint zone_fb = 0, zone_sum = 0;
	GLuint zone_gather[2][2] = {}, zone_label[2] = {}, zone_move[2] = {}, zone_failsafe[2][2] = {};
	int passes = 0;					// the last frame's: the copies, the hash, the pushes and the friction

	// for 'gpu' (created), its grids 'columns' x 'rows', particles 'spacing' apart
	void Create(const GpuCloth& gpu, int columns_, int rows_, float spacing_) {
		columns = columns_;
		rows = rows_;
		spacing = spacing_;
		blocks.Create();
		hash.Create(gpu.width * gpu.height);
		hash_x.Create(gpu.width, gpu.height, nullptr);
		gather.Create(gpu.width, gpu.height, nullptr);
		bound.Create(gpu.width, gpu.height, nullptr);
		lists = ListArray(gpu, 2 * kListLayers, lists_fb);
		more = ListArray(gpu, kListLayers, more_fb);
		glGenFramebuffers(1, &copy_fb);
		for (Target* t : { &from, &verlet_v[0], &verlet_v[1] }) t->Create(gpu.width, gpu.height, nullptr);
		ahead = Program(kPassVertex, gpu_shaders::kCollisionSelfAhead);
		Variant(0);		// the hash and the proximity tests to start with (SelectBroadPhase picks at each frame), so that push and sweep say it was made
		search = variant[0][0]; push = variant[0][1]; rub = variant[0][2]; sweep = variant[0][3]; search_more = variant[0][4];
		copy = Program(kPassVertex, gpu_shaders::kCommonCopy);
		limit = Program(kPassVertex, gpu_shaders::kCollisionSelfLimit);
		bound_program[0] = Program(kPassVertex, gpu_shaders::kCollisionSelfBound);
	}
	void Release() {
		if (!push) return;
		blocks.Release();
		hash.Release();
		glDeleteTextures(1, &lists);
		glDeleteTextures(1, &more);
		for (GLuint f : { lists_fb, more_fb, copy_fb }) glDeleteFramebuffers(1, &f);
		glDeleteBuffers(1, &stats_pbo);
		stats_pbo = 0;
		stats_pending = false;
		for (Target* t : { &hash_x, &gather, &bound, &from, &verlet_v[0], &verlet_v[1] }) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
		}
		for (GLuint p : { copy, ahead, limit, limit_velocity, bound_program[0] }) glDeleteProgram(p);
		for (auto& c : ccd_program)
			for (GLuint p : c)
				if (p) glDeleteProgram(p);
		for (auto& a : untangle_program)
			for (auto& b : a)
				for (GLuint p : b)
					if (p) glDeleteProgram(p);
		for (GLuint p : { zone_sum, zone_label[0], zone_label[1], zone_move[0], zone_move[1], zone_gather[0][0], zone_gather[0][1], zone_gather[1][0],
		                  zone_gather[1][1], zone_failsafe[0][0], zone_failsafe[0][1], zone_failsafe[1][0], zone_failsafe[1][1] })
			if (p) glDeleteProgram(p);
		if (zone_fb) {
			glDeleteFramebuffers(1, &zone_fb);
			for (Target* t : { &labels[0], &labels[1], &sums[0], &sums[1], &sums[2], &sums[3], &sums[4] }) {
				glDeleteTextures(1, &t->texture);
				glDeleteFramebuffers(1, &t->framebuffer);
			}
		}
		for (auto& v : variant)
			for (GLuint p : v)
				if (p) glDeleteProgram(p);
		if (bound_program[1]) {
			glDeleteProgram(bound_program[1]);
			bvh.Release();
			if (bound_bvh.leaves) bound_bvh.Release();
		}
		*this = GpuSelfCollision();
	}
	// the thickness used: at most 0.2 of the spacing (CollisionPass::Thickness)
	float Thickness() const { return std::fmin(thickness, 0.2f * spacing); }

	// at the frame's start (substeps of h): the passes counted from here, the
	// bounds for the first substep
	// VBD and AVBD with OGC's contact model (#96): the self-contacts as OGC's
	// energy in their solve (gpu_cloth.h's SelfInSolver; vbd/solve.frag with
	// SELF_CONTACTS, collision/ogc_energy.glsl). EnergyBegin, after y: the
	// pairs within twice the thickness on the paths from the substep's start
	// (gpu.prev) to where the particles would go (y, kept within the bounds or
	// max_speed h: gather), by OGC's sets with two edges also kept when their
	// lines' closest points are within opencloth::kOgcEdgeSlack of the
	// thickness of both (#91: the pairs that may become OGC's contacts within
	// the substep; the proximity tests' pairs overflowed the lists) into the
	// lists; the solve takes OGC's exact contacts among them where the
	// particles are. EnergyBind: the lists on 'unit' and the energy's uniforms for
	// a solve pass (its program in use). EnergyEnd: the positions kept within
	// the bounds and the next substep's found; no pushes, no friction pass
	// (the energy has its friction).
	float energy_k = 1e4f;			// the energy's stiffness (N/m)
	int searches = 0;		// since Create: the searches run (--gpu-bench tells a self-collision that never ran)
	void EnergyBegin(GpuCloth& gpu, GLuint y, float h) {
		auto loc = [&gpu](GLuint q, const char* name) { return gpu.Uniform(q, name); };
		{
			const gpu_stages::Scope stage(gpu_stages::kLimit);
			gpu.Use(limit);
			glUniform1f(loc(limit, "max_move"), max_speed * h);
			glUniform1i(loc(limit, "bounded"), bounds ? 1 : 0);
			gpu.Pass(limit, gather, { { "x_tex", y }, { "prev_tex", gpu.prev.texture }, { "pin_tex", gpu.pins.texture }, { "bound_tex", bound.texture } });
		}
		passes++;
		InSolverSearch(gpu, gpu.prev.texture, h);
	}
	// the in-solver contacts' search (#91, #96): the pairs within twice the
	// thickness on the paths from 'start' to 'gather', into the lists
	void InSolverSearch(GpuCloth& gpu, GLuint start, float h) {
		auto loc = [&gpu](GLuint q, const char* name) { return gpu.Uniform(q, name); };
		gpu_stages::Get().Enter(gpu_stages::kBroadPhase);
		margin = 2 * Thickness();
		cell = float(1.5 * std::sqrt(2.0)) * spacing + 2 * (margin + max_speed * h);
		gpu.Forget();
		passes += 1 + BuildBroadPhase(start, gather.texture);
		gpu.Forget();
		// OGC's sets, two edges kept within opencloth::kOgcEdgeSlack of the
		// thickness (#91): the pairs that may become OGC's within the substep
		const int b = (broad_phase != 0 ? 1 : 0) | 2;
		Variant(b);
		const GLuint p = variant[b][0], more_p = variant[b][4];
		for (GLuint q : { p, more_p }) {
			gpu.Use(q);
			UseBroadPhase(q, 4, 1, 0);
			glUniform2i(loc(q, "grid"), columns, rows);
			glUniform1f(loc(q, "thickness"), Thickness());
			glUniform1f(loc(q, "reach"), 2 * Thickness());
			glUniform1i(loc(q, "evaluate_now"), 0);
			glUniform1f(loc(q, "ogc_edge_slack"), float(opencloth::kOgcEdgeSlack) * Thickness());
		}
		gpu.Forget();
		gpu_stages::Get().Enter(gpu_stages::kSearch);
		gpu.PassTo(lists_fb, kListLayers, p, { { "gather_tex", gather.texture }, { "start_tex", start } });
		SearchMore(gpu, gather.texture, start, 2 * Thickness(), more_p);
		for (GLuint q : { p, more_p }) {		// the same programs search for the pushes with the exact sets
			gpu.Use(q);
			glUniform1f(loc(q, "ogc_edge_slack"), 0.0f);
		}
		stats_in_solver = true;
		Stats(gpu);
		gpu_stages::Get().Enter(gpu_stages::kSolver);
	}
	void EnergyBind(GpuCloth& gpu, GLuint program, int unit, float h) {
		auto loc = [&gpu](GLuint q, const char* name) { return gpu.Uniform(q, name); };
		glActiveTexture(GLenum(GL_TEXTURE0 + unit));
		glBindTexture(GL_TEXTURE_2D_ARRAY, lists);
		glActiveTexture(GL_TEXTURE0);
		glUniform1i(loc(program, "lists"), unit);
		glUniform1f(loc(program, "thickness"), Thickness());
		glUniform1f(loc(program, "reach"), Thickness());		// a contact: within the thickness, where the particles are
		glUniform1i(loc(program, "evaluate_now"), 0);
		glUniform1f(loc(program, "ogc_k"), energy_k);
		glUniform1f(loc(program, "ogc_friction"), friction);
		glUniform1f(loc(program, "ogc_eps"), 0.01f * h);		// VBD's eps_v, 0.01 m/s
		glUniform1f(loc(program, "ogc_cap"), float(opencloth::kOgcExplicitCap));		// the explicit methods' (OGC_FORCE)
		glUniform1f(loc(program, "ogc_damping"), float(opencloth::kOgcExplicitDamping));
	}
	// XPBD and PD with OGC's contact model (#96): the self-contacts as hard
	// constraints in XPBD's iterations (gpu_xpbd.h; xpbd/spring.glsl with
	// SELF_CONTACTS, collision/ogc_constraint.glsl) or as projective terms in
	// PD's (gpu_pd.h; pd/iterate.frag with SELF_CONTACTS, collision/
	// ogc_projection.glsl), the lists from EnergyBegin. ConstraintBind: the
	// lists on 'unit', the bounds on the next and the uniforms for an
	// iteration's pass (its program in use); EnergyEnd after the iterations.
	void ConstraintBind(GpuCloth& gpu, GLuint program, int unit, float h) {
		auto loc = [&gpu](GLuint q, const char* name) { return gpu.Uniform(q, name); };
		glActiveTexture(GLenum(GL_TEXTURE0 + unit));
		glBindTexture(GL_TEXTURE_2D_ARRAY, lists);
		glActiveTexture(GLenum(GL_TEXTURE0 + unit + 1));
		glBindTexture(GL_TEXTURE_2D, bound.texture);
		glActiveTexture(GL_TEXTURE0);
		glUniform1i(loc(program, "lists"), unit);
		glUniform1i(loc(program, "bound_tex"), unit + 1);
		glUniform1f(loc(program, "thickness"), Thickness());
		glUniform1f(loc(program, "reach"), Thickness());		// a contact: within the thickness, where the particles are
		glUniform1i(loc(program, "evaluate_now"), 0);
		glUniform1f(loc(program, "ogc_friction"), friction);
		glUniform1f(loc(program, "ogc_k"), energy_k);			// PD's
		glUniform1f(loc(program, "ogc_eps"), 0.01f * h);
		glUniform1f(loc(program, "max_move"), max_speed * h);
		glUniform1i(loc(program, "bounded"), bounds ? 1 : 0);
	}
	// GPU Implicit Euler, Corotated FEM, Meshless Cloth and IMEX with OGC's
	// contact model (#96), and the explicit methods (forces, OGC_FORCE;
	// GPU Mass Spring Verlet with ImplicitBegin's verlet and VerletEnd):
	// the self-contacts as OGC's energy in their implicit step
	// (gpu_implicit.h; implicit_euler/b.frag and multiply.frag with
	// SELF_CONTACTS, collision/ogc_implicit.glsl). ImplicitBegin, at a
	// substep's start (velocities v): where the velocities and gravity take
	// the particles in h (self_ahead.frag: the start in hash_x, the end in
	// gather), then the search; EnergyBind for the passes; ImplicitEnd after
	// the substep: the positions kept within the bounds from its start and a
	// particle cut back moving at the velocity of the move it is left
	// (self_limit.frag with VELOCITY, into the spare targets), then the next
	// substep's bounds. With BeginFrame at the frame's start.
	void ImplicitBegin(GpuCloth& gpu, GLuint v, float h, bool verlet = false) {
		auto loc = [&gpu](GLuint q, const char* name) { return gpu.Uniform(q, name); };
		{
			const gpu_stages::Scope stage(gpu_stages::kLimit);
			gpu.Use(ahead);
			glUniform1f(loc(ahead, "span"), h);
			glUniform1f(loc(ahead, "h"), h);
			glUniform1i(loc(ahead, "verlet"), verlet ? 1 : 0);		// Verlet's velocity: (x - prev) / h
			glUniform1f(loc(ahead, "max_speed"), max_speed);
			gpu.PassN(ahead, { &hash_x, &gather }, { { "x_tex", gpu.cur.texture }, { "v_tex", v }, { "prev_tex", gpu.prev.texture } });
		}
		passes++;
		InSolverSearch(gpu, hash_x.texture, h);
	}
	void ImplicitEnd(GpuCloth& gpu, Target& vel, Target& vel_spare, float h) {
		const bool debug = GpuCloth::DebugNow();		// #98: the bounds and the limit's numbers (in a substep that prints)
		if (debug) {
			gpu.DebugLine("the bounds used (r)", bound, 0);
			gpu.DebugLine("the substep's start (hash_x)", hash_x);
			// the particles whose bound is 0: where they are on the grid, and
			// what each of the bound's three searches found nearest (d_v: to a
			// triangle, d_T: its triangles to a particle, d_E: its edges to an edge)
			const std::vector<float> b = gpu.ReadTarget(bound), x = gpu.ReadTarget(gpu.cur);
			const std::size_t n = std::size_t(gpu.width) * std::size_t(gpu.height);
			int shown = 0, zero = 0;
			for (std::size_t i = 0; i < n; i++) {
				if (b[4 * i] > 0) continue;
				zero++;
				if (shown++ >= 12) continue;
				std::printf("    bound 0 at particle %zu (column %zu, row %zu) at (%.4f, %.4f, %.4f): d_v %.3g, d_T %.3g, d_E %.3g\n", i, i % std::size_t(gpu.width),
				            i / std::size_t(gpu.width), double(x[4 * i]), double(x[4 * i + 1]), double(x[4 * i + 2]), double(b[4 * i + 1]), double(b[4 * i + 2]),
				            double(b[4 * i + 3]));
			}
			if (zero > 12) std::printf("    ... %d particles with bound 0 in all\n", zero);
		}
		{
			const gpu_stages::Scope stage(gpu_stages::kLimit);
			LimitVelocityProgram(gpu, h, false);
			gpu.PassN(limit_velocity, { &gpu.spare, &vel_spare }, { { "x_tex", gpu.cur.texture }, { "prev_tex", hash_x.texture }, { "pin_tex", gpu.pins.texture },
			                                                       { "bound_tex", bound.texture }, { "v_tex", vel.texture } });
			std::swap(gpu.cur, gpu.spare);
			std::swap(vel, vel_spare);
		}
		if (debug) {
			gpu.DebugLine("positions after the limit", gpu.cur);
			gpu.DebugLine("velocities after the limit", vel);
			// how many particles the limit held within their bound (moved back from where they went)
			const std::vector<float> before = gpu.ReadTarget(gpu.spare), after = gpu.ReadTarget(gpu.cur);
			std::size_t cut = 0, n = std::size_t(gpu.width) * std::size_t(gpu.height);
			for (std::size_t i = 0; i < n; i++)
				cut += std::fabs(before[4 * i] - after[4 * i]) + std::fabs(before[4 * i + 1] - after[4 * i + 1]) + std::fabs(before[4 * i + 2] - after[4 * i + 2]) > 1e-7f ? 1 : 0;
			std::printf("  %-28s %zu of %zu particles\n", "cut back by the limit", cut, n);
		}
		passes++;
		if (bounds) Bounds(gpu, h, hash_x.texture);		// each particle's radius from its move in this substep
	}
	// GPU Mass Spring Verlet's (its velocity in x - prev; ImplicitBegin with
	// verlet): the positions kept within the bounds from where the substep
	// started (hash_x), a particle cut back with its previous position there,
	// so that it moves at the velocity of the move it is left (self_limit.frag
	// with VELOCITY and verlet); then the next substep's bounds
	void VerletEnd(GpuCloth& gpu, float h) {
		{
			const gpu_stages::Scope stage(gpu_stages::kLimit);
			LimitVelocityProgram(gpu, h, true);
			gpu.PassN(limit_velocity, { &gpu.spare, &gpu.spare2 }, { { "x_tex", gpu.cur.texture }, { "prev_tex", hash_x.texture }, { "pin_tex", gpu.pins.texture },
			                                                       { "bound_tex", bound.texture }, { "v_tex", gpu.prev.texture } });
			std::swap(gpu.cur, gpu.spare);
			std::swap(gpu.prev, gpu.spare2);
		}
		passes++;
		if (bounds) Bounds(gpu, h, hash_x.texture);
	}
	// self_limit.frag with VELOCITY in use, its uniforms set (verlet: output 1
	// the previous positions)
	void LimitVelocityProgram(GpuCloth& gpu, float h, bool verlet) {
		auto loc = [&gpu](GLuint q, const char* name) { return gpu.Uniform(q, name); };
		if (!limit_velocity) limit_velocity = Program(kPassVertex, WithDefine(gpu_shaders::kCollisionSelfLimit, "VELOCITY").c_str());
		gpu.Use(limit_velocity);
		glUniform1f(loc(limit_velocity, "max_move"), max_speed * h);
		glUniform1i(loc(limit_velocity, "bounded"), bounds ? 1 : 0);
		glUniform1f(loc(limit_velocity, "h"), h);
		glUniform1i(loc(limit_velocity, "verlet"), verlet ? 1 : 0);
	}
	void EnergyEnd(GpuCloth& gpu, float h) {
		Limit(gpu, h);
		if (bounds) Bounds(gpu, h);
		passes += 2;
	}
	// (motion: the positions the substep before started from, for each
	// particle's query radius; 0: gpu.prev)
	void BeginFrame(GpuCloth& gpu, float h, GLuint motion = 0) {
		passes = 0;
		bvh_built = false;
		SelectBroadPhase(gpu);
		if (bounds) Bounds(gpu, h, motion);
	}
	// each particle's bound for the next substep (of h), where it is now: the
	// broad phase of the boxes there, then self_bound.frag, with each
	// particle's query radius (adaptive_bounds) at most r_q = the thickness +
	// max_speed h / gamma: a particle with nothing within r_q may move
	// max_speed h, as without bounds (OGC: r_q the contact radius and the
	// motion expected)
	void Bounds(GpuCloth& gpu, float h, GLuint motion = 0) {
		const gpu_stages::Scope stage(gpu_stages::kBounds);
		const float query = Thickness() + max_speed * h / gamma;
		// the others' boxes grown by half the thickness, the particle's own by
		// the rest of its radius (self_bound.frag): two within it overlap
		margin = 0.5f * Thickness();
		cell = float(1.5 * std::sqrt(2.0)) * spacing + 2 * query;		// a box grown by the whole radius at most
		gpu.Forget();
		passes += 1 + BuildBroadPhase(gpu.cur.texture, gpu.cur.texture);
		gpu.Forget();
		const GLuint p = bound_program[broad_phase != 0 ? 1 : 0];
		auto loc = [&gpu](GLuint q, const char* name) { return gpu.Uniform(q, name); };
		gpu.Use(p);
		UseBroadPhase(p, 4, 1, 0);		// gather_tex on 0, start_tex on 1
		glUniform2i(loc(p, "grid"), columns, rows);
		glUniform1f(loc(p, "thickness"), Thickness());
		glUniform1f(loc(p, "reach"), query);
		glUniform1i(loc(p, "evaluate_now"), 0);
		glUniform1f(loc(p, "gamma"), gamma);
		glUniform1f(loc(p, "standoff"), float(opencloth::kOgcStandoff) * Thickness());		// pieces never nearer (#96)
		BoundRadius(gpu, p, 2.0f, bound_floor_speed * h);		// the substep's move twice
		gpu.Forget();
		gpu.Pass(p, bound, { { "gather_tex", gpu.cur.texture }, { "start_tex", gpu.cur.texture }, { "motion_tex", motion ? motion : gpu.prev.texture } });
	}
	// self_bound.frag's radii in 'program' (in use): its move times 'scale',
	// at least 'floor_move'
	void BoundRadius(GpuCloth& gpu, GLuint program, float scale, float floor_move) {
		glUniform1i(gpu.Uniform(program, "adaptive"), adaptive_bounds ? 1 : 0);
		glUniform1f(gpu.Uniform(program, "motion_scale"), scale);
		glUniform1f(gpu.Uniform(program, "floor_move"), floor_move);
	}
	// the displacement limit (self_limit.frag): gpu.cur within max_speed h,
	// and with bounds within each particle's bound, of gpu.prev
	void Limit(GpuCloth& gpu, float h) {
		const gpu_stages::Scope stage(gpu_stages::kLimit);
		auto loc = [&gpu](GLuint q, const char* name) { return gpu.Uniform(q, name); };
		gpu.Use(limit);
		glUniform1f(loc(limit, "max_move"), max_speed * h);
		glUniform1i(loc(limit, "bounded"), bounds ? 1 : 0);
		gpu.Pass(limit, gpu.spare, { { "x_tex", gpu.cur.texture }, { "prev_tex", gpu.prev.texture }, { "pin_tex", gpu.pins.texture },
		                             { "bound_tex", bound.texture } });
		std::swap(gpu.cur, gpu.spare);
	}
	// the programs of the broad phase and contact model chosen (made the
	// first time; the BVH too)
	void SelectBroadPhase(GpuCloth& gpu) {
		const int b = broad_phase != 0 ? 1 : 0, v = b + (ogc ? 2 : 0);
		if (b == 1) BvhPrograms(gpu);
		Variant(v);
		search = variant[v][0]; push = variant[v][1]; rub = variant[v][2]; sweep = variant[v][3]; search_more = variant[v][4];
	}
	// variant v's programs (v & 1: BVH, v & 2: OGC), compiled the first time
	void Variant(int v) {
		if (variant[v][0]) return;
		const char* const sources[5] = { gpu_shaders::kCollisionSelfGather, gpu_shaders::kCollisionSelfPush, gpu_shaders::kCollisionSelfFriction,
		                                 gpu_shaders::kCollisionSelfVelocity, gpu_shaders::kCollisionSelfGather };
		for (int k = 0; k < 5; k++) {
			std::string source = sources[k];
			if (k == 4) source = gpu_cloth::WithDefine(source.c_str(), "SECOND_LIST");
			if (v & 1) source = gpu_cloth::WithDefine(source.c_str(), "BVH");
			if (v & 2) source = gpu_cloth::WithDefine(source.c_str(), "OGC");
			variant[v][k] = Program(kPassVertex, source.c_str());
		}
	}
	// the BVH's bounds program and the BVH, made the first time they are needed
	void BvhPrograms(GpuCloth& gpu) {
		if (!bound_program[1]) {
			bound_program[1] = Program(kPassVertex, gpu_cloth::WithDefine(gpu_shaders::kCollisionSelfBound, "BVH").c_str());
			bvh.Create(gpu.width * gpu.height);
		}
	}
	// the broad phase of the boxes from the positions in a to those in b,
	// grown by 'margin', the hash's cells 'cell' wide; the BVH built once a
	// frame and refitted after; returns its passes
	int BuildBroadPhase(GLuint a, GLuint b) {
		if (!broad_phase) return hash.Build(blocks, a, b, columns, rows, margin, cell);
		if (bvh_built) return bvh.Refit(blocks, a, b, columns, rows, margin);
		bvh_built = true;
		return bvh.Build(blocks, a, b, columns, rows, margin, 0.5f * spacing);
	}
	// its uniforms in 'program' (in use): the hash's textures on units
	// 'hash_unit' and the next, the BVH's on 7 to 10; the boxes' textures on
	// 'unit_a' and 'unit_b' (bound by the caller)
	void UseBroadPhase(GLuint program, int hash_unit, int unit_a, int unit_b) {
		if (broad_phase) bvh.Use(program, 7, unit_a, unit_b, margin);
		else hash.Use(program, hash_unit, unit_a, unit_b, margin);
	}

	// after a substep's solver, on gpu.cur (gpu.prev: the substep's start, h
	// long): the displacement limit, the hash of the paths, the search, the
	// pushes apart, the obstacles 'o' kept after each, then the friction
	void Substep(GpuCloth& gpu, const gpu_obstacles::Obstacles& o, float h) {
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		Limit(gpu, h);
		gpu_stages::Get().Enter(gpu_stages::kBroadPhase);
		gpu.Pass(copy, gather, { { "src", gpu.cur.texture } });
		// boxes from the substep's start to here, grown by the thickness
		margin = Thickness();
		cell = float(1.5 * std::sqrt(2.0)) * spacing + 2 * (margin + max_speed * h);
		gpu.Forget();
		passes += 2 + BuildBroadPhase(gpu.prev.texture, gather.texture);
		gpu.Forget();		// the hash used OpenGL outside the GpuCloth's passes
		for (GLuint p : { search, push, rub }) {
			gpu.Use(p);
			// units 4, 5; the boxes from start_tex to gather_tex: the search
			// binds gather_tex on 0 and start_tex on 1, the pushes and the
			// friction on 2 and 3; the field 15
			if (p == search) UseBroadPhase(p, 4, 1, 0);
			else UseBroadPhase(p, 4, 3, 2);
			glUniform2i(loc(p, "grid"), columns, rows);
			glUniform1f(loc(p, "thickness"), Thickness());
			glUniform1f(loc(p, "reach"), Thickness());		// a contact: within the thickness
			glUniform1i(loc(p, "evaluate_now"), 0);
		}
		gpu.Forget();		// the hash's textures were bound outside the GpuCloth's passes
		gpu_stages::Get().Enter(gpu_stages::kSearch);
		gpu.PassTo(lists_fb, kListLayers, search, { { "gather_tex", gather.texture }, { "start_tex", gpu.prev.texture } });
		SearchMore(gpu, gather.texture, gpu.prev.texture, Thickness());
		Stats(gpu);
		// the codes on unit 11 for the pushes and the friction
		for (GLuint p : { push, rub }) {
			gpu.Use(p);
			BindLists(gpu, p);
		}
		glUniform1f(loc(rub, "friction"), friction);
		gpu.Use(push);
		glUniform1f(loc(push, "max_correction"), max_correction);
		o.Set(push, loc);
		gpu.Forget();		// the hash's textures were bound outside the GpuCloth's passes
		gpu_stages::Get().Enter(gpu_stages::kPushes);
		for (int k = 0; k < iterations; k++) {
			gpu.Pass(push, gpu.spare, { { "x_tex", gpu.cur.texture }, { "pin_tex", gpu.pins.texture },
			                            { "gather_tex", gather.texture }, { "start_tex", gpu.prev.texture } });
			std::swap(gpu.cur, gpu.spare);
		}
		gpu_stages::Get().Enter(gpu_stages::kFriction);
		if (friction > 0) {
			gpu.Pass(rub, gpu.spare, { { "x_tex", gpu.cur.texture }, { "pin_tex", gpu.pins.texture },
			                           { "gather_tex", gather.texture }, { "start_tex", gpu.prev.texture } });
			std::swap(gpu.cur, gpu.spare);
		}
		passes += 3 + iterations + (friction > 0 ? 1 : 0);
		Ccd(gpu, gpu.prev.texture, h, &o, nullptr, nullptr);		// with the bounds off
		gpu_stages::Get().Enter(gpu_stages::kSolver);
		if (bounds) {		// the pushes kept within the bounds too, then the next substep's
			Limit(gpu, h);
			Bounds(gpu, h);
			passes++;
		}
	}

	// ------------------------------------------------------------ velocity mode
	// The force-based methods' self-collision (GPU Mass Spring Verlet,
	// Explicit and Semi-implicit Euler, Midpoint, RK4, Implicit Euler, IMEX),
	// as the apps' ClothMethod runs opencloth::CollisionPass for the CPU's
	// (Bridson, Fedkiw and Anderson 2002):
	//   - GatherAhead at the frame's start (BeginVelocityFrame, over the
	//     frame) and again every 'regather' substeps (SubstepBegin, over twice
	//     that; at least eight times a frame): where the velocities and
	//     gravity take the particles (self_ahead.frag), the box hash of those
	//     paths, the search for the pairs within twice the thickness there
	//     (self_gather.frag), their codes kept
	//   - ApplyVelocities after each substep (SubstepEnd): 'sweeps' sweeps of
	//     self_velocity.frag over the kept pairs where they are now
	// v: the method's velocities, or 0 for Verlet (v = (x - prev) / h). The
	// boxes are as wide as the paths, so the cell is too (the hash enters a
	// box in at most 2 x 2 x 2 cells): it allows paths max_speed x span long,
	// and the last sweep keeps the particles to that (the displacement limit).
	// The frame's first gather looks as far ahead as the others (twice the
	// substeps to the next), not the whole frame, so the cells stay small.
	void BeginVelocityFrame(GpuCloth& gpu, GLuint v, float dt, float h) {
		substep_count = 0;
		bvh_built = bound_bvh_built = false;
		SelectBroadPhase(gpu);
		GatherAhead(gpu, v, regather > 0 ? 2.0f * float(Every(dt, h)) * h : dt, h);
	}
	// the substeps between gathers: 'regather', at least eight times a frame
	int Every(float dt, float h) const {
		const int per_frame = int(std::lround(dt / h));		// substeps a frame (ClothMethod::SubstepStart: 1/60 s / h)
		return std::min(regather, std::max(1, per_frame / 8));
	}
	// at a substep's start (before the solver): its positions, and the pairs
	// gathered again when it is time
	void SubstepBegin(GpuCloth& gpu, GLuint v, float h, float dt) {
		gpu.Pass(copy, from, { { "src", gpu.cur.texture } });
		const int every = Every(dt, h);
		if (regather > 0 && ++substep_count % every == 0)
			GatherAhead(gpu, v, 2.0f * float(every) * h, h);
		passes++;
	}
	// after a substep (its solver, its strain limiting): the sweeps, on
	// gpu.cur and the velocities 'vel' (vel_spare: their spare), or with
	// verlet on gpu.cur only (the velocities from gpu.prev, kept apart for
	// the sweeps and dropped after, as the CPU's CollideSelf with x_last)
	void SubstepEnd(GpuCloth& gpu, Target* vel, Target* vel_spare, float h, bool verlet) {
		const gpu_stages::Scope stage(gpu_stages::kSweeps);
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		gpu.Use(sweep);
		SweepUniforms(gpu, h);
		gpu.Forget();
		Target* v = verlet ? &verlet_v[0] : vel;
		Target* v_spare = verlet ? &verlet_v[1] : vel_spare;
		for (int k = 0; k < sweeps; k++) {
			gpu.Use(sweep);
			glUniform1i(loc(sweep, "verlet_first"), verlet && k == 0 ? 1 : 0);
			glUniform1i(loc(sweep, "limit"), k == sweeps - 1 ? 1 : 0);
			gpu.PassN(sweep, { &gpu.spare, v_spare },
			          { { "now_tex", gpu.cur.texture }, { "v_tex", v->texture }, { "from_tex", from.texture }, { "pin_tex", gpu.pins.texture },
			            { "prev_tex", gpu.prev.texture }, { "start_tex", hash_x.texture }, { "gather_tex", gather.texture } });
			std::swap(gpu.cur, gpu.spare);
			std::swap(*v, *v_spare);
		}
		passes += sweeps;
		// with the bounds off, CCD on the paths from the substep's start (Verlet:
		// the positions alone, its velocities are x - prev)
		Ccd(gpu, from.texture, h, nullptr, verlet ? nullptr : vel, verlet ? nullptr : vel_spare);
	}

	// CCD (#92) on gpu.cur, the paths from 'start' (the substep's start, h
	// before): 'ccd_passes' times the broad phase of the paths built again and
	// self_ccd.frag, the obstacles 'o' kept (the position-based methods; none
	// for the force-based, whose integration keeps them), the velocities 'vel'
	// given the moves (vel_spare their spare; null: positions alone). Only
	// with the displacement bounds off, and the proximity tests' contact model:
	// the bounds keep the cloth from passing through itself already.
	void Ccd(GpuCloth& gpu, GLuint start, float h, const gpu_obstacles::Obstacles* o, Target* vel, Target* vel_spare) {
		if (!ccd || bounds || ogc) return;
		const gpu_stages::Scope stage(gpu_stages::kCcd);
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		const int velocity = vel ? 1 : 0, b = broad_phase != 0 ? 1 : 0;
		GLuint& program = ccd_program[velocity][b];
		if (!program) {
			std::string source = gpu_cloth::WithDefine(gpu_shaders::kCollisionSelfCcd, "CCD");
			if (velocity) source = gpu_cloth::WithDefine(source.c_str(), "VELOCITY");
			if (b) { BvhPrograms(gpu); source = gpu_cloth::WithDefine(source.c_str(), "BVH"); }
			program = Program(kPassVertex, source.c_str());
		}
		const float most = 0.5f * spacing;
		for (int pass = 0; pass < ccd_passes; pass++) {
			// boxes from the start to here, grown by the thickness; the cells as
			// wide as the widest: the path at most max_speed h, and what the
			// pushes and the passes before moved (at most 'most' each)
			margin = Thickness();
			cell = float(1.5 * std::sqrt(2.0)) * spacing + 2 * (margin + max_speed * h + float(1 + pass) * most);
			gpu.Forget();
			passes += BuildBroadPhase(start, gpu.cur.texture);
			gpu.Forget();		// the broad phase used OpenGL outside the GpuCloth's passes
			gpu.Use(program);
			UseBroadPhase(program, 4, 1, 0);		// gather_tex on unit 0, start_tex on 1
			BindLists(gpu, program);				// (unused: a sampler array on no unit of its own)
			glUniform2i(loc(program, "grid"), columns, rows);
			glUniform1f(loc(program, "thickness"), Thickness());
			glUniform1f(loc(program, "reach"), Thickness());
			glUniform1i(loc(program, "evaluate_now"), 0);
			glUniform1f(loc(program, "max_correction"), most);
			glUniform1i(loc(program, "ccd_proximity"), 1);
			if (velocity) { glUniform1f(loc(program, "h"), h); glUniform1i(loc(program, "verlet"), 0); }
			glUniform1i(loc(program, "field_tex"), gpu_obstacles::kFieldUnit);		// a 3D sampler on a unit of its own, though unused without obstacles
			if (o) o->Set(program, loc);
			gpu.Forget();		// the broad phase's textures were bound outside the GpuCloth's passes
			if (velocity) {
				gpu.PassN(program, { &gpu.spare, vel_spare },
				          { { "gather_tex", gpu.cur.texture }, { "start_tex", start }, { "pin_tex", gpu.pins.texture }, { "v_tex", vel->texture } });
				std::swap(*vel, *vel_spare);
			} else {
				gpu.Pass(program, gpu.spare, { { "gather_tex", gpu.cur.texture }, { "start_tex", start }, { "pin_tex", gpu.pins.texture } });
			}
			std::swap(gpu.cur, gpu.spare);
			passes++;
		}
		Zones(gpu, start, h, vel, vel_spare);
	}

	// untangle.frag's program: 'count' (COUNT: the crossings alone), velocity
	// (VELOCITY), for the broad phase in use, made when first used
	GLuint UntangleProgram(GpuCloth& gpu, int count, int velocity) {
		const int b = broad_phase != 0 ? 1 : 0;
		GLuint& program = untangle_program[count][velocity][b];
		if (!program) {
			std::string text = gpu_cloth::WithDefine(gpu_shaders::kCollisionUntangle, "UNTANGLE");
			if (count) text = gpu_cloth::WithDefine(text.c_str(), "COUNT");
			if (velocity) text = gpu_cloth::WithDefine(text.c_str(), "VELOCITY");
			if (b) { BvhPrograms(gpu); text = gpu_cloth::WithDefine(text.c_str(), "BVH"); }
			program = Program(kPassVertex, text.c_str());
		}
		return program;
	}
	// the broad phase of the boxes where the particles are (gpu.cur), grown by
	// the thickness, and 'program' ready for a pass of untangle.frag
	void UntangleSearch(GpuCloth& gpu, GLuint program, float h) {
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		margin = Thickness();
		cell = float(1.5 * std::sqrt(2.0)) * spacing + 2 * margin;
		gpu.Forget();
		passes += BuildBroadPhase(gpu.cur.texture, gpu.cur.texture);
		gpu.Forget();
		gpu.Use(program);
		UseBroadPhase(program, 4, 1, 0);		// gather_tex on unit 0, start_tex on 1
		BindLists(gpu, program);				// (unused: a sampler array on no unit of its own)
		glUniform2i(loc(program, "grid"), columns, rows);
		glUniform1f(loc(program, "thickness"), Thickness());
		glUniform1f(loc(program, "reach"), Thickness());
		glUniform1f(loc(program, "step"), untangle_step * spacing);
		glUniform1i(loc(program, "evaluate_now"), 0);
		glUniform1f(loc(program, "h"), h);
		glUniform1i(loc(program, "verlet"), 0);
		gpu.Forget();
	}
	// whether the cloth is through itself where it is now (see 'untangle'):
	// counted every untangle_every frames, every frame while it is; once a
	// frame (untangle_checked)
	bool Tangled(GpuCloth& gpu, float h) {
		if (!untangle) return tangled = false;
		if (untangle_checked) return tangled;
		untangle_checked = true;
		if (!tangled && untangle_frames++ % std::max(1, untangle_every) != 0) return false;
		SelectBroadPhase(gpu);
		bvh_built = false;
		const GLuint program = UntangleProgram(gpu, 1, 0);
		UntangleSearch(gpu, program, h);
		gpu.Pass(program, gpu.spare, { { "gather_tex", gpu.cur.texture }, { "start_tex", gpu.cur.texture }, { "pin_tex", gpu.pins.texture } });
		std::vector<float> out(4 * std::size_t(gpu.width) * std::size_t(gpu.height));
		glBindFramebuffer(GL_FRAMEBUFFER, gpu.spare.framebuffer);
		glReadBuffer(GL_COLOR_ATTACHMENT0);
		glReadPixels(0, 0, gpu.width, gpu.height, GL_RGBA, GL_FLOAT, out.data());
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		gpu.Forget();
		double sum = 0;
		for (std::size_t k = 3; k < out.size(); k += 4) sum += out[k];
		last_crossings = int(sum / 5 + 0.5);		// each crossing counted by its edge's 2 particles and its triangle's 3
		passes += 2;
		return tangled = last_crossings > 0;
	}
	// a substep of untangling on gpu.cur (vel, vel_spare: the velocities, the
	// force-based methods'; null: positions alone)
	void Untangle(GpuCloth& gpu, float h, Target* vel, Target* vel_spare) {
		const gpu_stages::Scope stage(gpu_stages::kPushes);
		SelectBroadPhase(gpu);
		bvh_built = false;
		const GLuint program = UntangleProgram(gpu, 0, vel ? 1 : 0);
		for (int round = 0; round < untangle_rounds; round++) {
			UntangleSearch(gpu, program, h);
			if (vel) {
				gpu.PassN(program, { &gpu.spare, vel_spare }, { { "gather_tex", gpu.cur.texture }, { "start_tex", gpu.cur.texture },
				                                              { "pin_tex", gpu.pins.texture }, { "v_tex", vel->texture } });
				std::swap(*vel, *vel_spare);
			} else {
				gpu.Pass(program, gpu.spare, { { "gather_tex", gpu.cur.texture }, { "start_tex", gpu.cur.texture }, { "pin_tex", gpu.pins.texture } });
			}
			std::swap(gpu.cur, gpu.spare);
			passes++;
		}
	}

	// the rigid impact zones and the fail-safe (#93) after the CCD passes, on
	// gpu.cur from 'start' (as Ccd's arguments; the obstacles are not kept:
	// a zone's motion is its members', which were outside them)
	void Zones(GpuCloth& gpu, GLuint start, float h, Target* vel, Target* vel_spare) {
		const int velocity = vel ? 1 : 0, b = broad_phase != 0 ? 1 : 0;
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		auto made = [&](GLuint& program, const char* source, std::initializer_list<const char*> defines) {
			if (program) return program;
			std::string text = source;
			for (const char* d : defines) text = gpu_cloth::WithDefine(text.c_str(), d);
			if (b) text = gpu_cloth::WithDefine(text.c_str(), "BVH");
			return program = Program(kPassVertex, text.c_str());
		};
		const GLuint search_c = made(zone_gather[b][0], gpu_shaders::kCollisionSelfGather, { "CCD" });
		const GLuint more_c = made(zone_gather[b][1], gpu_shaders::kCollisionSelfGather, { "CCD", "SECOND_LIST" });
		const GLuint label = made(zone_label[b], gpu_shaders::kCollisionZoneLabel, { "CCD" });
		const GLuint fail = velocity ? made(zone_failsafe[b][1], gpu_shaders::kCollisionZoneFailsafe, { "CCD", "VELOCITY" })
		                             : made(zone_failsafe[b][0], gpu_shaders::kCollisionZoneFailsafe, { "CCD" });
		if (!zone_move[velocity]) {
			zone_move[velocity] = Program(kPassVertex, velocity ? gpu_cloth::WithDefine(gpu_shaders::kCollisionZoneMove, "VELOCITY").c_str()
			                                                    : gpu_shaders::kCollisionZoneMove);
		}
		if (!zone_sum) zone_sum = Program(gpu_shaders::kCollisionZoneSumVertex, gpu_shaders::kCollisionZoneSumFragment);
		if (!zone_fb) {
			glGenFramebuffers(1, &zone_fb);
			for (Target* t : { &labels[0], &labels[1], &sums[0], &sums[1], &sums[2], &sums[3], &sums[4] }) t->Create(gpu.width, gpu.height, nullptr);
		}
		// the search for the pairs passing through each other on their paths
		// from 'start' to gpu.cur: into the lists, the later passes' (the
		// cells as Ccd's last pass's, the zones' motion within the paths)
		const float most = 0.5f * spacing;
		auto search_crossings = [&]() {
			margin = Thickness();
			cell = float(1.5 * std::sqrt(2.0)) * spacing + 2 * (margin + max_speed * h + float(1 + ccd_passes) * most);
			gpu.Forget();
			passes += BuildBroadPhase(start, gpu.cur.texture);
			gpu.Forget();
			for (GLuint p : { search_c, more_c, label, fail }) {
				gpu.Use(p);
				UseBroadPhase(p, 4, 1, 0);		// gather_tex on unit 0, start_tex on 1
				glUniform2i(loc(p, "grid"), columns, rows);
				glUniform1f(loc(p, "thickness"), Thickness());
				glUniform1f(loc(p, "reach"), Thickness());
				glUniform1i(loc(p, "evaluate_now"), 0);
				glUniform1i(loc(p, "ccd_proximity"), 0);
			}
			gpu.Forget();
			gpu.PassTo(lists_fb, kListLayers, search_c, { { "gather_tex", gpu.cur.texture }, { "start_tex", start } });
			SearchMore(gpu, gpu.cur.texture, start, Thickness(), more_c);
			for (GLuint p : { label, fail }) {
				gpu.Use(p);
				BindLists(gpu, p);
			}
			gpu.Forget();
			passes += 2;
		};
		int l = 0;
		if (impact_zones && zone_rounds > 0) {
			gpu.Use(label);
			glUniform1i(loc(label, "init"), 1);
			BindLists(gpu, label);		// (the lists' sampler array on its own unit before the first draw, though unused here)
			gpu.Pass(label, labels[0], { { "gather_tex", gpu.cur.texture }, { "start_tex", start }, { "label_tex", labels[1].texture } });
			passes++;
			for (int round = 0; round < zone_rounds; round++) {
				search_crossings();
				gpu.Use(label);
				glUniform1i(loc(label, "init"), 0);
				for (int k = 0; k < label_passes; k++) {
					gpu.Pass(label, labels[1 - l], { { "gather_tex", gpu.cur.texture }, { "start_tex", start }, { "label_tex", labels[l].texture } });
					l = 1 - l;
				}
				// the sums: each particle a point into its zone's texel, added
				glBindFramebuffer(GL_FRAMEBUFFER, zone_fb);
				glViewport(0, 0, gpu.width, gpu.height);
				glUseProgram(zone_sum);
				gpu_blocks::Bind(zone_sum, "label_tex", 0, labels[l].texture);
				gpu_blocks::Bind(zone_sum, "x_tex", 1, gpu.cur.texture);
				gpu_blocks::Bind(zone_sum, "start_tex", 2, start);
				gpu_blocks::Bind(zone_sum, "pin_tex", 3, gpu.pins.texture);
				glEnable(GL_BLEND);
				glBlendFunc(GL_ONE, GL_ONE);
				glBlendEquation(GL_FUNC_ADD);
				glBindVertexArray(blocks.vao);
				static const GLenum three[3] = { GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1, GL_COLOR_ATTACHMENT2 };
				for (int part = 0; part < 2; part++) {
					const int count = part == 0 ? 3 : 2;
					for (int k = 0; k < 3; k++)
						glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + k), GL_TEXTURE_2D,
						                       k < count ? sums[part * 3 + k].texture : 0, 0);
					glDrawBuffers(count, three);
					glClearColor(0, 0, 0, 0);
					glClear(GL_COLOR_BUFFER_BIT);
					glUniform1i(glGetUniformLocation(zone_sum, "part"), part);
					glDrawArrays(GL_POINTS, 0, gpu.width * gpu.height);
				}
				glDisable(GL_BLEND);
				glDrawBuffers(1, three);
				glBindFramebuffer(GL_FRAMEBUFFER, 0);
				gpu.Forget();		// drawn outside the GpuCloth's passes
				// each zone moved rigidly
				const GLuint move = zone_move[velocity];
				gpu.Use(move);
				if (velocity) { glUniform1f(loc(move, "h"), h); glUniform1i(loc(move, "verlet"), 0); }
				if (velocity) {
					gpu.PassN(move, { &gpu.spare, vel_spare },
					          { { "x_tex", gpu.cur.texture }, { "start_tex", start }, { "pin_tex", gpu.pins.texture }, { "label_tex", labels[l].texture },
					            { "sum0_tex", sums[0].texture }, { "sum1_tex", sums[1].texture }, { "sum2_tex", sums[2].texture },
					            { "sum3_tex", sums[3].texture }, { "sum4_tex", sums[4].texture }, { "v_tex", vel->texture } });
					std::swap(*vel, *vel_spare);
				} else {
					gpu.Pass(move, gpu.spare,
					         { { "x_tex", gpu.cur.texture }, { "start_tex", start }, { "pin_tex", gpu.pins.texture }, { "label_tex", labels[l].texture },
					           { "sum0_tex", sums[0].texture }, { "sum1_tex", sums[1].texture }, { "sum2_tex", sums[2].texture },
					           { "sum3_tex", sums[3].texture }, { "sum4_tex", sums[4].texture } });
				}
				std::swap(gpu.cur, gpu.spare);
				passes += label_passes + 3;
			}
		}
		// the fail-safe: a free particle still crossing back to its start
		for (int round = 0; round < failsafe_rounds; round++) {
			search_crossings();
			gpu.Use(fail);
			if (velocity) { glUniform1f(loc(fail, "h"), h); glUniform1i(loc(fail, "verlet"), 0); }
			gpu.Forget();
			if (velocity) {
				gpu.PassN(fail, { &gpu.spare, vel_spare }, { { "gather_tex", gpu.cur.texture }, { "start_tex", start }, { "pin_tex", gpu.pins.texture },
				                                           { "v_tex", vel->texture } });
				std::swap(*vel, *vel_spare);
			} else {
				gpu.Pass(fail, gpu.spare, { { "gather_tex", gpu.cur.texture }, { "start_tex", start }, { "pin_tex", gpu.pins.texture } });
			}
			std::swap(gpu.cur, gpu.spare);
			passes++;
		}
	}

private:
	// where the pairs start (hash_x) and where they are gathered (gather):
	// the positions now and 'span' seconds ahead; their box hash; the search
	void GatherAhead(GpuCloth& gpu, GLuint v, float span, float h) {
		const gpu_stages::Scope stage(gpu_stages::kBroadPhase);		// the paths ahead and their broad phase, then the search
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		gpu.Forget();
		gpu.Use(ahead);
		glUniform1f(loc(ahead, "span"), span);
		glUniform1f(loc(ahead, "h"), h);
		glUniform1i(loc(ahead, "verlet"), v ? 0 : 1);
		glUniform1f(loc(ahead, "max_speed"), max_speed);
		gpu.PassN(ahead, { &hash_x, &gather }, { { "x_tex", gpu.cur.texture }, { "v_tex", v ? v : gpu.cur.texture }, { "prev_tex", gpu.prev.texture } });
		// CollisionPass::GatherAhead: boxes over the paths grown by twice the
		// thickness, the pairs within twice it (Gather's reach: the thickness and
		// a margin of a thickness)
		const float reach = 2 * Thickness();
		margin = reach;
		cell = float(1.5 * std::sqrt(2.0)) * spacing + 2 * (margin + max_speed * span);
		passes += 1 + BuildBroadPhase(hash_x.texture, gather.texture);
		gpu.Forget();		// the hash used OpenGL outside the GpuCloth's passes
		gpu.Use(search);
		UseBroadPhase(search, 4, 1, 0);		// the boxes from start_tex (1) to gather_tex (0)
		glUniform2i(loc(search, "grid"), columns, rows);
		glUniform1f(loc(search, "thickness"), Thickness());
		glUniform1f(loc(search, "reach"), reach);
		glUniform1i(loc(search, "evaluate_now"), 0);
		gpu.Forget();
		gpu_stages::Get().Enter(gpu_stages::kSearch);
		gpu.PassTo(lists_fb, kListLayers, search, { { "gather_tex", gather.texture }, { "start_tex", hash_x.texture } });
		SearchMore(gpu, gather.texture, hash_x.texture, reach);
		Stats(gpu);
		passes += 2;
		if (bounds) GatherBounds(gpu, span);
	}
	// the force-based methods' bounds where the particles are at a gathering
	// (hash_x), for what they move until the next ('span' covers it): the
	// query radius the thickness + max_speed span / gamma; through bound_bvh
	void GatherBounds(GpuCloth& gpu, float span) {
		const gpu_stages::Scope stage(gpu_stages::kBounds);
		BvhPrograms(gpu);
		if (!bound_bvh.leaves) bound_bvh.Create(gpu.width * gpu.height);
		const float query = Thickness() + max_speed * span / gamma, leaf_margin = 0.5f * Thickness();		// as Bounds
		gpu.Forget();
		passes += 1 + (bound_bvh_built ? bound_bvh.Refit(blocks, hash_x.texture, hash_x.texture, columns, rows, leaf_margin)
		                               : bound_bvh.Build(blocks, hash_x.texture, hash_x.texture, columns, rows, leaf_margin, 0.5f * spacing));
		bound_bvh_built = true;
		gpu.Forget();
		const GLuint p = bound_program[1];
		auto loc = [&gpu](GLuint q, const char* name) { return gpu.Uniform(q, name); };
		gpu.Use(p);
		bound_bvh.Use(p, 7, 1, 0, leaf_margin);		// gather_tex on 0, start_tex on 1
		glUniform2i(loc(p, "grid"), columns, rows);
		glUniform1f(loc(p, "thickness"), Thickness());
		glUniform1f(loc(p, "reach"), query);
		glUniform1i(loc(p, "evaluate_now"), 0);
		glUniform1f(loc(p, "gamma"), gamma);
		glUniform1f(loc(p, "standoff"), float(opencloth::kOgcStandoff) * Thickness());		// pieces never nearer (#96)
		BoundRadius(gpu, p, 1.0f, bound_floor_speed * 0.5f * span);		// the path ahead: twice the interval to the next gather
		gpu.Forget();
		gpu.Pass(p, bound, { { "gather_tex", hash_x.texture }, { "start_tex", hash_x.texture }, { "motion_tex", gather.texture } });
	}
	// a texture array of 'layers' layers of the cloth's size for the codes,
	// and a framebuffer with its first kListLayers as the outputs
	static GLuint ListArray(const GpuCloth& gpu, int layers, GLuint& framebuffer) {
		GLuint t = 0;
		glGenTextures(1, &t);
		glBindTexture(GL_TEXTURE_2D_ARRAY, t);
		glTexImage3D(GL_TEXTURE_2D_ARRAY, 0, GL_RGBA32F, gpu.width, gpu.height, layers, 0, GL_RGBA, GL_FLOAT, nullptr);
		glTexParameteri(GL_TEXTURE_2D_ARRAY, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
		glTexParameteri(GL_TEXTURE_2D_ARRAY, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
		glBindTexture(GL_TEXTURE_2D_ARRAY, 0);
		glGenFramebuffers(1, &framebuffer);
		glBindFramebuffer(GL_FRAMEBUFFER, framebuffer);
		for (int k = 0; k < kListLayers; k++)
			glFramebufferTextureLayer(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + k), t, 0, k);
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		return t;
	}
	// after a search (between g and s, its reach and broad phase): the second
	// search (#91), into 'more' (it reads the numbers from 'lists', so it
	// cannot draw into it), then its layers copied into the lists' last 8;
	// a particle the first list holds writes zeros at once
	void SearchMore(GpuCloth& gpu, GLuint g, GLuint s, float reach, GLuint program = 0) {
		const GLuint p = program ? program : search_more;
		auto loc = [&gpu](GLuint q, const char* name) { return gpu.Uniform(q, name); };
		gpu.Use(p);
		UseBroadPhase(p, 4, 1, 0);		// gather_tex on 0, start_tex on 1
		BindLists(gpu, p);
		glUniform2i(loc(p, "grid"), columns, rows);
		glUniform1f(loc(p, "thickness"), Thickness());
		glUniform1f(loc(p, "reach"), reach);
		glUniform1i(loc(p, "evaluate_now"), 0);
		gpu.Forget();
		gpu.PassTo(more_fb, kListLayers, p, { { "gather_tex", g }, { "start_tex", s } });
		glBindFramebuffer(GL_READ_FRAMEBUFFER, more_fb);
		glBindFramebuffer(GL_DRAW_FRAMEBUFFER, copy_fb);
		for (int k = 0; k < kListLayers; k++) {
			glReadBuffer(GLenum(GL_COLOR_ATTACHMENT0 + k));
			glFramebufferTextureLayer(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, lists, 0, kListLayers + k);
			glDrawBuffer(GL_COLOR_ATTACHMENT0);
			glBlitFramebuffer(0, 0, gpu.width, gpu.height, 0, 0, gpu.width, gpu.height, GL_COLOR_BUFFER_BIT, GL_NEAREST);
		}
		glReadBuffer(GL_COLOR_ATTACHMENT0);
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		gpu.Forget();
	}
	// the codes' texture array on unit 11 for 'program' (in use)
	void BindLists(GpuCloth& gpu, GLuint program) {
		glActiveTexture(GL_TEXTURE11);
		glBindTexture(GL_TEXTURE_2D_ARRAY, lists);
		glActiveTexture(GL_TEXTURE0);
		glUniform1i(gpu.Uniform(program, "lists"), 11);
	}
	// --gpu-bench: the search's numbers of contacts (layer 0's x), copied into
	// a pixel buffer and read at the next search, so the GPU never waits on it
	GLuint stats_pbo = 0;
	bool stats_pending = false;
	void Stats(GpuCloth& gpu) {
		searches++;
		if (!stats) return;
		const std::size_t n = std::size_t(gpu.width) * std::size_t(gpu.height);
		if (!stats_pbo) {
			glGenBuffers(1, &stats_pbo);
			glBindBuffer(GL_PIXEL_PACK_BUFFER, stats_pbo);
			glBufferData(GL_PIXEL_PACK_BUFFER, GLsizeiptr(4 * sizeof(float) * n), nullptr, GL_STREAM_READ);
		}
		glBindBuffer(GL_PIXEL_PACK_BUFFER, stats_pbo);
		if (stats_pending) {
			if (const float* first = static_cast<const float*>(glMapBufferRange(GL_PIXEL_PACK_BUFFER, 0, GLsizeiptr(4 * sizeof(float) * n), GL_MAP_READ_BIT))) {
				int over = 0;
				for (std::size_t i = 0; i < 4 * n; i += 4) {
					most_contacts = std::max(most_contacts, int(first[i]));
					over += int(first[i]) > kAllCodes ? 1 : 0;
				}
				most_over = std::max(most_over, over);
			}
			glUnmapBuffer(GL_PIXEL_PACK_BUFFER);
		}
		glBindFramebuffer(GL_FRAMEBUFFER, lists_fb);
		glReadBuffer(GL_COLOR_ATTACHMENT0);
		glReadPixels(0, 0, gpu.width, gpu.height, GL_RGBA, GL_FLOAT, nullptr);
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		glBindBuffer(GL_PIXEL_PACK_BUFFER, 0);
		gpu.Forget();
		stats_pending = true;
	}
	// the sweeps' uniforms: the hash (units 12, 13; the passes bind 0 to 6,
	// the boxes from start_tex (5) to gather_tex (6); the codes 11; the field
	// 15), the settings
	void SweepUniforms(GpuCloth& gpu, float h) {
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		UseBroadPhase(sweep, 12, 5, 6);
		BindLists(gpu, sweep);
		glUniform2i(loc(sweep, "grid"), columns, rows);
		glUniform1f(loc(sweep, "thickness"), Thickness());
		glUniform1f(loc(sweep, "reach"), 2 * Thickness());
		glUniform1i(loc(sweep, "evaluate_now"), 1);
		glUniform1f(loc(sweep, "h"), h);
		glUniform1f(loc(sweep, "friction"), friction);
		glUniform1f(loc(sweep, "separation_time"), separation_time);
		glUniform1f(loc(sweep, "max_speed"), max_speed);
		glUniform1i(loc(sweep, "bounded"), bounds ? 1 : 0);
		glActiveTexture(GL_TEXTURE14);		// the bounds on unit 14 (the sweeps bind 0 to 6, the BVH 7 to 10, the codes 11, the hash 12 and 13, the field 15)
		glBindTexture(GL_TEXTURE_2D, bound.texture);
		glActiveTexture(GL_TEXTURE0);
		glUniform1i(loc(sweep, "bound_tex"), 14);
	}
};

}	// namespace gpu_cloth
