// Last modified: 2 January 2027
// demos/gpu_checks/main.cpp: checks the GLSL building blocks of 0.6 (#74,
// demos/common/gpu_blocks.h) against the CPU, in a hidden window:
//   1. scatter-add: random contributions added into random texels, by
//      blending, and by the gather fallback (sort and sum each run)
//   2. the bitonic sort of random (key, value) pairs, against std::sort, and
//      LowerBound against std::lower_bound
//   3. the spatial hash (#76): random particles in a box about the origin
//      (negative cells too), in a 21 x 63 texture as contact scene 5's; each
//      particle's neighbours closer than a radius found through the hash,
//      against all pairs on the CPU
//   4. the self-collision (#76, shaders/collision/self_push.frag and
//      self_friction.frag): contact scene 5's three layers shaken so that
//      they come close, one push apart and the friction through the box
//      hash (BoxHash, the broad phase),
//      against opencloth::SelfCollision in Jacobi form on the CPU
//   4c. continuous collision detection in float (#92, collision/ccd.glsl):
//      random and set-up vertex-triangle and edge-edge motions against
//      VertexTriangleCcd and EdgeEdgeCcd on the CPU; 4d. its passes
//      (self_ccd.frag) in scene 5's layers, the crossings before and after;
//      4e. the rigid impact zones and the fail-safe (#93) after them, on a
//      motion through a layer that CCD alone cannot undo, against the CPU;
//      4f. untangling (#94): a cloth started through itself, the crossings
//      counted on the CPU after each pass of contour minimization
//   4b. the force-based methods' self-collision on the velocities (#76,
//      self_ahead.frag, self_gather.frag, self_velocity.frag): the layers
//      moving towards each other, the pairs gathered ahead and 4 sweeps,
//      against opencloth::CollisionPass::ApplyVelocities on the CPU
//   5. the funnel of contact scene 4 as a distance field (the unsigned distance
//      to its open surface) in a 3D texture, against SdfCollider on the CPU
//      and against the exact distance to the mesh
// Prints each check and the passes it took, and exits with 1 if any fails.
// Command line: --size N particles for 1 and 2 (default 1323, the layers
// scene's), --cell C metres for 5 (default 0.02).
#include <GL/glew.h>
#include <GLFW/glfw3.h>

#include "../common/gpu_blocks.h"
#include "../common/gpu_self_collision.h"
#include "opencloth/contact_scenes.h"
#include "opencloth/ccd.h"
#include "opencloth/collision_pass.h"
#include "opencloth/mesh_collider.h"
#include "opencloth/proximity.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

using namespace opencloth;
using gpu_blocks::Texture;

namespace {

int failures = 0;
void Check(bool ok, const char* what) {
	std::printf("%s %s\n", ok ? "  ok  " : "FAILED", what);
	if (!ok) failures++;
}

using gpu_blocks::SideFor;

double Ms(std::chrono::steady_clock::time_point since) {
	glFinish();
	return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - since).count();
}

// 1. scatter-add: 'count' contributions into 'targets' texels
void CheckScatter(gpu_blocks::Blocks& b, int count, int targets) {
	std::mt19937 rng(7);
	std::uniform_int_distribution<int> pick(-1, targets - 1);		// -1: none
	std::uniform_real_distribution<float> value(-1, 1);
	const int sw = SideFor(count), tw = SideFor(targets);
	std::vector<float> values(4 * std::size_t(sw * sw), 0.0f), index(std::size_t(sw * sw), -1.0f);
	std::vector<double> expect(4 * std::size_t(tw * tw), 0.0);
	for (int k = 0; k < count; k++) {
		const int t = pick(rng);
		index[std::size_t(k)] = float(t);
		for (int c = 0; c < 4; c++) {
			values[4 * std::size_t(k) + std::size_t(c)] = value(rng);
			if (t >= 0) expect[4 * std::size_t(t) + std::size_t(c)] += values[4 * std::size_t(k) + std::size_t(c)];
		}
	}
	Texture v, ix, out;
	v.Create(sw, sw, 4, values.data());
	ix.Create(sw, sw, 1, index.data());
	out.Create(tw, tw, 4, nullptr);
	auto worst = [&](const std::vector<float>& got) {
		double e = 0;
		for (int t = 0; t < targets; t++)
			for (int c = 0; c < 4; c++)
				e = std::max(e, std::fabs(double(got[4 * std::size_t(t) + std::size_t(c)]) - expect[4 * std::size_t(t) + std::size_t(c)]));
		return e;
	};
	auto t0 = std::chrono::steady_clock::now();
	b.ScatterAdd(out, v, ix, count, true);
	const double blend_ms = Ms(t0);
	const double e_blend = worst(out.Read(4));
	char line[200];
	std::snprintf(line, sizeof(line), "scatter-add by blending: %d contributions into %d texels, largest error %.2g (%.2f ms)",
	              count, targets, e_blend, blend_ms);
	Check(e_blend < 1e-4, line);

	// the fallback: (target, contribution) pairs sorted by target, each
	// target's run summed; contributions without a target sort after all
	std::vector<float> pairs(2 * std::size_t(sw * sw));
	for (int k = 0; k < sw * sw; k++) {
		const float t = k < count ? index[std::size_t(k)] : -1.0f;
		pairs[2 * std::size_t(k)] = t < 0 ? 1e30f : t;
		pairs[2 * std::size_t(k) + 1] = float(k);
	}
	Texture sorted, starts, gathered;
	sorted.Create(sw, sw, 2, pairs.data());
	starts.Create(tw, tw, 1, nullptr);
	gathered.Create(tw, tw, 4, nullptr);
	t0 = std::chrono::steady_clock::now();
	const int passes = b.Sort(sorted);
	b.LowerBound(starts, sorted, sw * sw);
	b.Gather(gathered, v, sorted, starts, sw * sw, 64);
	const double gather_ms = Ms(t0);
	const double e_gather = worst(gathered.Read(4));
	std::snprintf(line, sizeof(line), "scatter-add by sorting and gathering: largest error %.2g (%d sort passes, %.2f ms)",
	              e_gather, passes, gather_ms);
	Check(e_gather < 1e-4, line);
	for (Texture* t : { &v, &ix, &out, &sorted, &starts, &gathered }) t->Release();
}

// 2. the bitonic sort and the lower bounds
void CheckSort(gpu_blocks::Blocks& b, int count, int keys) {
	std::mt19937 rng(11);
	std::uniform_int_distribution<int> key(0, keys - 1);
	const int side = SideFor(count), n = side * side;
	std::vector<float> pairs(2 * std::size_t(n));
	std::vector<std::pair<float, float>> expect;
	for (int k = 0; k < n; k++) {
		const float kk = k < count ? float(key(rng)) : 1e30f;		// padding after every key
		pairs[2 * std::size_t(k)] = kk;
		pairs[2 * std::size_t(k) + 1] = float(k);
		expect.emplace_back(kk, float(k));
	}
	std::sort(expect.begin(), expect.end());
	Texture t;
	t.Create(side, side, 2, pairs.data());
	const auto t0 = std::chrono::steady_clock::now();
	const int passes = b.Sort(t);
	const double ms = Ms(t0);
	const std::vector<float> got = t.Read(2);
	bool same = true;
	for (int k = 0; k < n && same; k++)
		same = got[2 * std::size_t(k)] == expect[std::size_t(k)].first && got[2 * std::size_t(k) + 1] == expect[std::size_t(k)].second;
	char line[200];
	std::snprintf(line, sizeof(line), "bitonic sort of %d pairs (%d texels): as std::sort, %d passes (%.2f ms)", count, n, passes, ms);
	Check(same, line);

	const int tw = SideFor(keys);
	Texture table;
	table.Create(tw, tw, 1, nullptr);
	b.LowerBound(table, t, n);
	const std::vector<float> starts = table.Read(1);
	bool bounds = true;
	for (int k = 0; k < keys && bounds; k++) {
		const auto it = std::lower_bound(expect.begin(), expect.end(), std::make_pair(float(k), -1.0f));
		bounds = int(starts[std::size_t(k)]) == int(it - expect.begin());
	}
	std::snprintf(line, sizeof(line), "lower bounds of %d keys: as std::lower_bound", keys);
	Check(bounds, line);
	t.Release();
	table.Release();
}

// 3. the spatial hash: w x h particles in a box about the origin, about four
// neighbours each closer than 'radius', the cells as wide as the radius
void CheckHash(gpu_blocks::Blocks& b, int w, int h, float radius) {
	const int n = w * h;
	std::mt19937 rng(5);
	const float side = std::cbrt(float(n) * 4.18879f * radius * radius * radius / 4.0f);	// 4 neighbours on average
	std::uniform_real_distribution<float> u(-side / 2, side / 2);
	std::vector<float> x(4 * std::size_t(n), 0.0f);
	for (int k = 0; k < n; k++)
		for (int c = 0; c < 3; c++) x[4 * std::size_t(k) + std::size_t(c)] = u(rng);
	Texture positions, out;
	positions.Create(w, h, 4, x.data());
	out.Create(w, h, 4, nullptr);
	gpu_blocks::SpatialHash hash;
	hash.Create(n);
	hash.Build(b, positions.texture, radius);		// once unmeasured: a shader's first use costs more
	auto t0 = std::chrono::steady_clock::now();
	const int builds = 10;
	int passes = 0;
	for (int r = 0; r < builds; r++) passes = hash.Build(b, positions.texture, radius);
	const double build_ms = Ms(t0) / builds;
	const GLuint program = gpu_cloth::Program(gpu_cloth::kPassVertex, gpu_shaders::kDebugCheckHash);
	glUseProgram(program);
	gpu_blocks::Bind(program, "x_tex", 0, positions.texture);
	hash.Use(program, 1);
	glUniform1f(glGetUniformLocation(program, "radius"), radius);
	gpu_blocks::Pass(program, b.vao, out);		// once unmeasured
	t0 = std::chrono::steady_clock::now();
	gpu_blocks::Pass(program, b.vao, out);
	const double query_ms = Ms(t0);
	const std::vector<float> got = out.Read(4);

	// all pairs on the CPU, in float as the shader; a pair within 1e-6 m of
	// the radius may fall either side of it
	int wrong = 0, nearest_wrong = 0, run = 0;
	long total = 0;
	for (int i = 0; i < n; i++) {
		int found = 0, borderline = 0;
		float best = 1e30f;
		for (int j = 0; j < n; j++) {
			if (j == i) continue;
			const float dx = x[4 * std::size_t(i)] - x[4 * std::size_t(j)], dy = x[4 * std::size_t(i) + 1] - x[4 * std::size_t(j) + 1],
			            dz = x[4 * std::size_t(i) + 2] - x[4 * std::size_t(j) + 2];
			const float d = std::sqrt(dx * dx + dy * dy + dz * dz);
			if (std::fabs(d - radius) < 1e-6f) borderline++;
			else if (d < radius) { found++; best = std::min(best, d); }
		}
		const int g = int(got[4 * std::size_t(i)]);
		if (g < found || g > found + borderline) wrong++;
		if (found && std::fabs(got[4 * std::size_t(i) + 2] - best) > 1e-6f) nearest_wrong++;
		total += found;
		run = std::max(run, int(got[4 * std::size_t(i) + 3]));
	}
	char line[240];
	std::snprintf(line, sizeof(line), "spatial hash of %d particles (%dx%d, %d slots): built in %d passes (%.2f ms), %.1f neighbours each as all pairs (%.2f ms)",
	              n, w, h, hash.slots, passes, build_ms, double(total) / n, query_ms);
	Check(wrong == 0, line);
	std::snprintf(line, sizeof(line), "spatial hash: each particle's nearest as all pairs (%d differ); longest slot %d", nearest_wrong, run);
	Check(nearest_wrong == 0, line);
	glDeleteProgram(program);
	hash.Release();
	positions.Release();
	out.Release();
}

// the self-collision search's codes (#76): the 8 layers of a texture array,
// drawn at once, as gpu_self_collision.h has them
struct CodeLists {
	// the 16 layers gpu_self_collision.h's lists have: the search's 8, then
	// the second search's (#91), drawn into 'more' and copied in
	GLuint texture = 0, framebuffer = 0, more = 0, more_fb = 0, copy_fb = 0;
	int w = 0, h = 0;
	static GLuint Array(int w, int h, int layers, GLuint& fb) {
		GLuint t = 0;
		glGenTextures(1, &t);
		glBindTexture(GL_TEXTURE_2D_ARRAY, t);
		glTexImage3D(GL_TEXTURE_2D_ARRAY, 0, GL_RGBA32F, w, h, layers, 0, GL_RGBA, GL_FLOAT, nullptr);
		glTexParameteri(GL_TEXTURE_2D_ARRAY, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
		glTexParameteri(GL_TEXTURE_2D_ARRAY, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
		glGenFramebuffers(1, &fb);
		glBindFramebuffer(GL_FRAMEBUFFER, fb);
		for (int k = 0; k < 8; k++) glFramebufferTextureLayer(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + k), t, 0, k);
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		return t;
	}
	void Create(int w_, int h_) {
		w = w_; h = h_;
		texture = Array(w, h, 16, framebuffer);
		more = Array(w, h, 8, more_fb);
		glGenFramebuffers(1, &copy_fb);
	}
	void Release() {
		glDeleteTextures(1, &texture);
		glDeleteTextures(1, &more);
		for (GLuint f : { framebuffer, more_fb, copy_fb }) glDeleteFramebuffers(1, &f);
	}
	// draws 'program' (its uniforms set) into the first 8 layers, or with
	// 'second' (self_gather.frag with SECOND_LIST, its uniforms set but the
	// lists') into 'more', then copied into the last 8
	void Draw(GLuint program, GLuint vao, bool second = false) const {
		static const GLenum buffers[8] = { GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1, GL_COLOR_ATTACHMENT2, GL_COLOR_ATTACHMENT3,
		                                   GL_COLOR_ATTACHMENT4, GL_COLOR_ATTACHMENT5, GL_COLOR_ATTACHMENT6, GL_COLOR_ATTACHMENT7 };
		glUseProgram(program);
		if (second) Bind(program);
		glBindFramebuffer(GL_FRAMEBUFFER, second ? more_fb : framebuffer);
		glDrawBuffers(8, buffers);
		glViewport(0, 0, w, h);
		glBindVertexArray(vao);
		glDrawArrays(GL_TRIANGLES, 0, 3);
		if (second) {
			glBindFramebuffer(GL_READ_FRAMEBUFFER, more_fb);
			glBindFramebuffer(GL_DRAW_FRAMEBUFFER, copy_fb);
			for (int k = 0; k < 8; k++) {
				glReadBuffer(GLenum(GL_COLOR_ATTACHMENT0 + k));
				glFramebufferTextureLayer(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, texture, 0, 8 + k);
				glDrawBuffer(GL_COLOR_ATTACHMENT0);
				glBlitFramebuffer(0, 0, w, h, 0, 0, w, h, GL_COLOR_BUFFER_BIT, GL_NEAREST);
			}
			glReadBuffer(GL_COLOR_ATTACHMENT0);
		}
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
	}
	// on texture unit 11 as 'lists' of 'program' (in use)
	void Bind(GLuint program) const {
		glActiveTexture(GL_TEXTURE11);
		glBindTexture(GL_TEXTURE_2D_ARRAY, texture);
		glActiveTexture(GL_TEXTURE0);
		glUniform1i(glGetUniformLocation(program, "lists"), 11);
	}
	// each particle's contacts: their number, then their codes sorted (only
	// the number when the lists cannot hold them all: the codes kept then
	// depend on the order the search found them in)
	std::vector<std::vector<int>> Codes() const {
		const std::size_t texels = std::size_t(w) * std::size_t(h);
		std::vector<std::vector<float>> layer(16, std::vector<float>(4 * texels));
		glBindFramebuffer(GL_READ_FRAMEBUFFER, copy_fb);
		for (int k = 0; k < 16; k++) {
			glFramebufferTextureLayer(GL_READ_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, texture, 0, k);
			glReadBuffer(GL_COLOR_ATTACHMENT0);
			glReadPixels(0, 0, w, h, GL_RGBA, GL_FLOAT, layer[std::size_t(k)].data());
		}
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		std::vector<std::vector<int>> out(texels);
		for (std::size_t i = 0; i < texels; i++) {
			const int count = int(layer[0][4 * i]);
			out[i].push_back(count);
			if (count > 63) continue;
			std::vector<int> codes;
			for (int k = 1; k <= count; k++) codes.push_back(int(layer[std::size_t(k / 4)][4 * i + std::size_t(k % 4)]));		// the second list's go on from layer 8
			std::sort(codes.begin(), codes.end());
			out[i].insert(out[i].end(), codes.begin(), codes.end());
		}
		return out;
	}
	// the most contacts a particle has (layer 0's x)
	int Most() const {
		std::vector<float> first(4 * std::size_t(w) * std::size_t(h));
		glBindFramebuffer(GL_FRAMEBUFFER, framebuffer);
		glReadBuffer(GL_COLOR_ATTACHMENT0);
		glReadPixels(0, 0, w, h, GL_RGBA, GL_FLOAT, first.data());
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		int most = 0;
		for (std::size_t i = 0; i < first.size(); i += 4) most = std::max(most, int(first[i]));
		return most;
	}
};

// 4. the self-collision (#76): scene 5's layers (6 cm apart) shaken up and
// down by up to 4 cm at the step's start (x0), then each particle moved by
// up to 'motion' (x1); one push apart (shaders/collision/self_push.frag)
// and the friction (self_friction.frag) on the GPU, against
// opencloth::SelfCollision in Jacobi form on the CPU (Gather, ApplyGathered,
// ApplyGatheredFriction), every pair found by its broad phase; through the
// box hash, or with 'bvh' the linear BVH (#40). Returns the search's lists.
std::vector<std::vector<int>> CheckSelfCollision(gpu_blocks::Blocks& b, bool bvh, bool ogc = false) {
	const ContactScene scene = MakeContactScene(int(ContactSceneKind::Layers));
	const ParticleData& p = scene.cloth.particles;
	const int n = int(p.size()), w = scene.columns, h = n / w;
	const float thickness = 0.01f, spacing = 0.1f, motion = 0.03f, friction = 0.3f, max_correction = 0.1f;
	std::mt19937 rng(9);
	std::uniform_real_distribution<float> u(-1, 1);
	std::vector<float> x0(4 * std::size_t(n), 0.0f), x1(4 * std::size_t(n), 0.0f), pins(4 * std::size_t(n), 0.0f);
	std::vector<Real> inv_mass(static_cast<std::size_t>(n));
	for (int k = 0; k < n; k++) {
		const std::size_t q = 4 * std::size_t(k);
		x0[q] = float(p.x[std::size_t(k)]);
		x0[q + 1] = float(p.y[std::size_t(k)]) + 0.04f * u(rng);
		x0[q + 2] = float(p.z[std::size_t(k)]);
		for (int c = 0; c < 3; c++) x1[q + std::size_t(c)] = x0[q + std::size_t(c)] + (c == 1 ? motion : 0.3f * motion) * u(rng);
		x1[q + 3] = float(k % 7);		// the pushes out of the obstacles: kept (none here)
		const bool pinned = k % 97 == 0;	// a few pinned
		pins[q] = pinned ? 1.0f : 0.0f;
		pins[q + 1] = float(p.mass[std::size_t(k)]);
		inv_mass[std::size_t(k)] = pinned ? Real(0) : Real(1) / Real(pins[q + 1]);
	}
	Texture start, now, pt, pushed, rubbed;
	start.Create(w, h, 4, x0.data());
	now.Create(w, h, 4, x1.data());
	pt.Create(w, h, 4, pins.data());
	pushed.Create(w, h, 4, nullptr);
	rubbed.Create(w, h, 4, nullptr);
	// the box hash of the boxes from x0 to x1 grown by the thickness, as the
	// CPU's Gather makes them (its cells as wide as a triangle's box)
	gpu_blocks::BoxHash hash;
	gpu_blocks::BoxBvh tree;
	const float cell = float(1.5 * std::sqrt(2.0)) * spacing + 2 * thickness + 2 * motion;
	double build_ms = 0;
	int build_passes = 0;
	auto build = [&]() {
		const auto t = std::chrono::steady_clock::now();
		// the BVH built about the start, then refitted to the boxes from the
		// start to the end, as a substep after the frame's first refits it
		build_passes = bvh ? tree.Build(b, start.texture, start.texture, scene.columns, scene.rows, thickness, 0.5f * spacing) +
		                         tree.Refit(b, start.texture, now.texture, scene.columns, scene.rows, thickness)
		                   : hash.Build(b, start.texture, now.texture, scene.columns, scene.rows, thickness, cell);
		glFinish();
		build_ms = Ms(t);
	};
	if (bvh) tree.Create(n); else hash.Create(n);
	build();
	build();		// timed again, its programs warm
	// the units the broad phase's textures go on (the hash's 2, the BVH's 4), the boxes' on unit_a and unit_b
	auto use = [&](GLuint program, int unit_a, int unit_b) {
		if (bvh) tree.Use(program, 7, unit_a, unit_b, thickness);
		else hash.Use(program, 4, unit_a, unit_b, thickness);
	};
	auto make = [bvh, ogc](const char* source) {		// with OGC: Offset Geometric Contact's sets (#96)
		std::string s = source;
		if (bvh) s = gpu_cloth::WithDefine(s.c_str(), "BVH");
		if (ogc) s = gpu_cloth::WithDefine(s.c_str(), "OGC");
		return gpu_cloth::Program(gpu_cloth::kPassVertex, s.c_str());
	};
	const GLuint search = make(gpu_shaders::kCollisionSelfGather);
	const GLuint search_more = make(gpu_cloth::WithDefine(gpu_shaders::kCollisionSelfGather, "SECOND_LIST").c_str());
	const GLuint push = make(gpu_shaders::kCollisionSelfPush);
	CodeLists lists;		// the search's: each particle's number of contacts, then their codes
	lists.Create(w, h);
	const GLuint rub = make(gpu_shaders::kCollisionSelfFriction);
	auto run = [&](GLuint program, const Texture& x, Texture& out) {
		glUseProgram(program);
		gpu_blocks::Bind(program, "x_tex", 0, x.texture);
		gpu_blocks::Bind(program, "pin_tex", 1, pt.texture);
		gpu_blocks::Bind(program, "gather_tex", 2, now.texture);
		gpu_blocks::Bind(program, "start_tex", 3, start.texture);
		use(program, 3, 2);		// the boxes from start_tex (3) to gather_tex (2)
		glUniform2i(glGetUniformLocation(program, "grid"), scene.columns, scene.rows);
		glUniform1f(glGetUniformLocation(program, "thickness"), thickness);
		glUniform1f(glGetUniformLocation(program, "reach"), thickness);		// a contact: within the thickness
		glUniform1f(glGetUniformLocation(program, "max_correction"), max_correction);
		glUniform1f(glGetUniformLocation(program, "friction"), friction);
		glUniform1i(glGetUniformLocation(program, "field_tex"), gpu_obstacles::kFieldUnit);	// a 3D sampler on a unit of its own, though unused
		lists.Bind(program);
		gpu_blocks::Pass(program, b.vao, out);		// (no obstacles: their uniforms 0)
	};
	// the search, into the lists' first 8 layers at once, then the second
	// search into the last 8 (#91)
	auto gather = [&]() {
		// its positions on units 0 and 1: the samplers it does not use read unit
		// 0, which must not hold a texture it writes
		for (GLuint q : { search, search_more }) {
			glUseProgram(q);
			gpu_blocks::Bind(q, "gather_tex", 0, now.texture);
			gpu_blocks::Bind(q, "start_tex", 1, start.texture);
			use(q, 1, 0);
			glUniform2i(glGetUniformLocation(q, "grid"), scene.columns, scene.rows);
			glUniform1f(glGetUniformLocation(q, "thickness"), thickness);
			glUniform1f(glGetUniformLocation(q, "reach"), thickness);
		}
		lists.Draw(search, b.vao);
		lists.Draw(search_more, b.vao, true);
	};
	gather();
	run(push, now, pushed);
	auto t0 = std::chrono::steady_clock::now();
	gather();
	glFinish();
	const double search_ms = Ms(t0);
	t0 = std::chrono::steady_clock::now();
	run(push, now, pushed);
	glFinish();
	const double push_ms = Ms(t0);
	const int most = lists.Most();
	run(rub, pushed, rubbed);
	const std::vector<float> got_push = pushed.Read(4), got_rub = rubbed.Read(4);

	// the CPU: the same pairs, the same push and friction
	SelfCollision cpu;
	cpu.Init(scene.cloth);
	cpu.thickness = Real(thickness);
	cpu.max_correction = Real(max_correction);
	cpu.jacobi = true;
	cpu.ogc = ogc;
	const std::size_t count = static_cast<std::size_t>(n);
	std::vector<Real> sx(count), sy(count), sz(count), x(count), y(count), z(count);
	for (int k = 0; k < n; k++) {
		const std::size_t q = 4 * std::size_t(k), i = std::size_t(k);
		sx[i] = x0[q]; sy[i] = x0[q + 1]; sz[i] = x0[q + 2];
		x[i] = x1[q]; y[i] = x1[q + 1]; z[i] = x1[q + 2];
	}
	const Points s0{ sx.data(), sy.data(), sz.data() }, end{ x.data(), y.data(), z.data() };
	const std::size_t pairs = cpu.Gather(s0, end, 0);
	std::size_t vt = 0;
	for (const Contact& c : cpu.gathered()) vt += c.w[0] == 1 ? 1 : 0;
	cpu.ApplyGathered(x.data(), y.data(), z.data(), inv_mass.data());
	auto worst = [&](const std::vector<float>& got, int& moved) {
		double e = 0;
		moved = 0;
		for (int k = 0; k < n; k++) {
			const std::size_t q = 4 * std::size_t(k), i = std::size_t(k);
			e = std::max(e, double(Length(Vec3(got[q] - x[i], got[q + 1] - y[i], got[q + 2] - z[i]))));
			if (Length(Vec3(Real(got[q]) - x1[q], Real(got[q + 1]) - x1[q + 1], Real(got[q + 2]) - x1[q + 2])) > Real(1e-7)) moved++;
		}
		return e;
	};
	int moved = 0;
	const double e_push = worst(got_push, moved);
	char line[400];
	std::snprintf(line, sizeof(line), "self-collision of scene 5's layers (%s%s, built in %d passes, %.2f ms): %zu pairs (%zu vertex-triangle, %zu edge-edge), "
	              "one push apart moves %d particles, GPU as SelfCollision (Jacobi) to %.2g m (the search %.2f ms, at most %d contacts a particle; a push %.2f ms)",
	              bvh ? "the linear BVH, built and refitted" : "the box hash", ogc ? ", Offset Geometric Contact's sets" : "", build_passes, build_ms, pairs, vt,
	              pairs - vt, moved, e_push, search_ms, most, push_ms);
	Check(e_push < 1e-5 && pairs > std::size_t(n / 20) && vt > 0 && pairs > vt, line);
	cpu.ApplyGatheredFriction(s0, Real(friction), x.data(), y.data(), z.data(), inv_mass.data());
	const double e_rub = worst(got_rub, moved);
	std::snprintf(line, sizeof(line), "self-collision: the friction between the layers as SelfCollision (Jacobi) to %.2g m", e_rub);
	Check(e_rub < 1e-5, line);
	int kept_w = 0;
	for (int k = 0; k < n; k++) kept_w += got_rub[4 * std::size_t(k) + 3] == x1[4 * std::size_t(k) + 3] ? 1 : 0;
	Check(kept_w == n, "self-collision: the pushes out of the obstacles (w) kept");
	std::vector<std::vector<int>> codes = lists.Codes();
	glDeleteProgram(search);
	glDeleteProgram(search_more);
	glDeleteProgram(push);
	glDeleteProgram(rub);
	lists.Release();
	if (bvh) tree.Release(); else hash.Release();
	for (Texture* t : { &start, &now, &pt, &pushed, &rubbed }) t->Release();
	return codes;
}

// 4c. continuous collision detection (#92, collision/ccd.glsl in float):
// random vertex-triangle and edge-edge motions, a quarter of them set up to
// pass through each other and a quarter nearly coplanar, against
// opencloth::VertexTriangleCcd and EdgeEdgeCcd (double) on the CPU: the GPU
// must find every pair the CPU finds (it may find a few more, near grazing:
// a hit pushes only a pair that ends closer than the thickness), with the
// same side (the normal) where both find one
void CheckCcd(gpu_blocks::Blocks& b) {
	const int cols = 64, rows = 64, n = cols * rows, edge_rows = rows / 2;
	const float thickness = 0.005f;
	std::mt19937 rng(92);
	std::uniform_real_distribution<double> u(-1.0, 1.0);
	std::vector<float> pts(4 * 8 * std::size_t(n), 0.0f);
	std::vector<std::array<double, 24>> cases(static_cast<std::size_t>(n));
	for (int k = 0; k < n; k++) {
		const int kind = k % 4;		// 0, 1 random; 2 through each other; 3 nearly coplanar
		std::array<double, 24>& c = cases[std::size_t(k)];
		for (int j = 0; j < 4; j++)		// the starts: about 5 cm across, 1 m from the origin (float's rounding as in a scene)
			for (int a = 0; a < 3; a++) c[std::size_t(3 * j + a)] = 0.05 * u(rng) + (a == 1 ? 1.0 : 0.3);
		if (kind == 2) {				// the first point (or edge) from one side of the others' plane to the other
			const double lift = 0.02 + 0.01 * u(rng);
			for (int j = 0; j < 4; j++) c[std::size_t(3 * j + 1)] = 1.0 + 0.002 * u(rng) + (j == 0 || (k / cols >= edge_rows && j == 1) ? lift : 0.0);
		}
		if (kind == 3)
			for (int j = 0; j < 4; j++) c[std::size_t(3 * j + 1)] = 1.0 + 0.5 * thickness * u(rng);
		for (int j = 0; j < 4; j++)		// the ends: moved up to 3 cm, the set-up ones down through the plane
			for (int a = 0; a < 3; a++) {
				double d = 0.03 * u(rng);
				if (kind == 2 && a == 1) d = (j == 0 || (k / cols >= edge_rows && j == 1)) ? -0.045 + 0.005 * u(rng) : 0.002 * u(rng);
				if (kind == 3 && a == 1) d = 0.5 * thickness * u(rng);
				c[std::size_t(12 + 3 * j + a)] = c[std::size_t(3 * j + a)] + d;
			}
		const int col = k % cols, row = k / cols;
		for (int j = 0; j < 8; j++)
			for (int a = 0; a < 3; a++) pts[4 * (std::size_t(row) * 8 * cols + 8 * std::size_t(col) + std::size_t(j)) + std::size_t(a)] = float(c[std::size_t(3 * j + a)]);
	}
	Texture points, result, normal;
	points.Create(8 * cols, rows, 4, pts.data());
	result.Create(cols, rows, 4, nullptr);
	normal.Create(cols, rows, 4, nullptr);
	const GLuint q = gpu_cloth::Program(gpu_cloth::kPassVertex, gpu_shaders::kDebugCheckCcd);
	glUseProgram(q);
	gpu_blocks::Bind(q, "points", 0, points.texture);
	glUniform1f(glGetUniformLocation(q, "thickness"), thickness);
	glUniform1i(glGetUniformLocation(q, "edge_rows"), edge_rows);
	glUniform1i(glGetUniformLocation(q, "ccd_proximity"), 1);
	static const GLenum two[2] = { GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1 };
	glBindFramebuffer(GL_FRAMEBUFFER, result.framebuffer);
	glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, GL_TEXTURE_2D, normal.texture, 0);
	glDrawBuffers(2, two);
	glViewport(0, 0, cols, rows);
	glBindVertexArray(b.vao);
	glDrawArrays(GL_TRIANGLES, 0, 3);
	glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, GL_TEXTURE_2D, 0, 0);
	glDrawBuffers(1, two);
	glBindFramebuffer(GL_FRAMEBUFFER, 0);
	const std::vector<float> got = result.Read(4), gn = normal.Read(4);
	int cpu_hits[2] = { 0, 0 }, missed[2] = { 0, 0 }, extra[2] = { 0, 0 }, flipped = 0;
	for (int k = 0; k < n; k++) {
		const std::array<double, 24>& c = cases[std::size_t(k)];
		Real x[8], y[8], z[8];
		for (int j = 0; j < 8; j++) { x[j] = Real(c[std::size_t(3 * j)]); y[j] = Real(c[std::size_t(3 * j + 1)]); z[j] = Real(c[std::size_t(3 * j + 2)]); }
		const Points x0{ x, y, z }, x1{ x + 4, y + 4, z + 4 };
		const bool edges = k / cols >= edge_rows;
		Contact contact;
		const bool hit = edges ? EdgeEdgeCcd(0, 1, 2, 3, x0, x1, Real(thickness), true, contact)
		                       : VertexTriangleCcd(0, 1, 2, 3, x0, x1, Real(thickness), true, contact);
		const bool gpu = got[4 * std::size_t(k)] > 0.5f;
		cpu_hits[edges] += hit ? 1 : 0;
		if (hit && !gpu) missed[edges]++;
		if (gpu && !hit) extra[edges]++;
		if (hit && gpu) {
			const std::size_t t = 4 * std::size_t(k);
			if (Dot(contact.n, Vec3(Real(gn[t]), Real(gn[t + 1]), Real(gn[t + 2]))) < Real(0)) flipped++;
		}
	}
	char line[320];
	std::snprintf(line, sizeof(line), "CCD in float (#92): %d vertex-triangle and %d edge-edge cases, the CPU finds %d and %d; the GPU misses %d and %d, "
	              "finds %d and %d more (near grazing), %d on the other side",
	              n - edge_rows * cols, edge_rows * cols, cpu_hits[0], cpu_hits[1], missed[0], missed[1], extra[0], extra[1], flipped);
	Check(missed[0] == 0 && missed[1] == 0 && flipped == 0 && cpu_hits[0] > n / 32 && cpu_hits[1] > n / 32 && extra[0] + extra[1] < n / 50, line);
	glDeleteProgram(q);
	for (Texture* t : { &points, &result, &normal }) t->Release();
}

// 4d. CCD in a scene (#92, collision/self_ccd.frag): scene 5's layers shaken
// and moving towards each other by up to 2 cm in a substep, so that some pass
// through; the crossings at the end (opencloth::CountIntersections) before
// and after self_ccd.frag's passes, the broad phase of the paths built again
// before each, through the box hash or the linear BVH
void CheckCcdScene(gpu_blocks::Blocks& b, bool bvh) {
	const ContactScene scene = MakeContactScene(int(ContactSceneKind::Layers));
	const ParticleData& p = scene.cloth.particles;
	const int n = int(p.size()), w = scene.columns, h = n / w;
	const float thickness = 0.01f, spacing = 0.1f, motion = 0.02f, max_correction = 0.5f * spacing;
	std::mt19937 rng(93);
	std::uniform_real_distribution<float> u(-1, 1);
	std::vector<float> x0(4 * std::size_t(n), 0.0f), x1(4 * std::size_t(n), 0.0f), pins(4 * std::size_t(n), 0.0f);
	for (int k = 0; k < n; k++) {
		const std::size_t q = 4 * std::size_t(k);
		const int layer = k / (w * scene.rows);
		x0[q] = float(p.x[std::size_t(k)]);
		x0[q + 1] = float(p.y[std::size_t(k)]) + 0.02f * u(rng);
		x0[q + 2] = float(p.z[std::size_t(k)]);
		for (int c = 0; c < 3; c++)
			x1[q + std::size_t(c)] = x0[q + std::size_t(c)] + (c == 1 ? (layer == 1 ? -motion : motion) * (0.5f + 0.5f * u(rng)) : 0.3f * motion * u(rng));
		const bool pinned = k % 97 == 0;
		pins[q] = pinned ? 1.0f : 0.0f;
		pins[q + 1] = float(p.mass[std::size_t(k)]);
	}
	const CollisionMesh mesh = MakeCollisionMesh(scene.cloth);
	auto crossings = [&](const std::vector<float>& x) {
		std::vector<Real> cx(static_cast<std::size_t>(n)), cy(static_cast<std::size_t>(n)), cz(static_cast<std::size_t>(n));
		for (int k = 0; k < n; k++) { cx[std::size_t(k)] = x[4 * std::size_t(k)]; cy[std::size_t(k)] = x[4 * std::size_t(k) + 1]; cz[std::size_t(k)] = x[4 * std::size_t(k) + 2]; }
		return CountIntersections(mesh, Points{ cx.data(), cy.data(), cz.data() });
	};
	const std::size_t before = crossings(x1);
	Texture start, now[2], pt;
	start.Create(w, h, 4, x0.data());
	now[0].Create(w, h, 4, x1.data());
	now[1].Create(w, h, 4, nullptr);
	pt.Create(w, h, 4, pins.data());
	gpu_blocks::BoxHash hash;
	gpu_blocks::BoxBvh tree;
	if (bvh) tree.Create(n); else hash.Create(n);
	std::string source = gpu_cloth::WithDefine(gpu_shaders::kCollisionSelfCcd, "CCD");
	if (bvh) source = gpu_cloth::WithDefine(source.c_str(), "BVH");
	const GLuint program = gpu_cloth::Program(gpu_cloth::kPassVertex, source.c_str());
	CodeLists lists;		// unused by the pass: its sampler array on a unit of its own
	lists.Create(w, h);
	const int passes = 2;
	int cur = 0, build_passes = 0;
	std::vector<std::size_t> after;
	const auto t0 = std::chrono::steady_clock::now();
	for (int pass = 0; pass < 4; pass++) {
		const float cell = float(1.5 * std::sqrt(2.0)) * spacing + 2 * (thickness + 1.5f * motion + float(1 + pass) * max_correction);
		build_passes += bvh ? (pass == 0 ? tree.Build(b, start.texture, now[cur].texture, scene.columns, scene.rows, thickness, 0.5f * spacing)
		                                 : tree.Refit(b, start.texture, now[cur].texture, scene.columns, scene.rows, thickness))
		                    : hash.Build(b, start.texture, now[cur].texture, scene.columns, scene.rows, thickness, cell);
		glUseProgram(program);
		gpu_blocks::Bind(program, "gather_tex", 0, now[cur].texture);
		gpu_blocks::Bind(program, "start_tex", 1, start.texture);
		gpu_blocks::Bind(program, "pin_tex", 2, pt.texture);
		if (bvh) tree.Use(program, 7, 1, 0, thickness); else hash.Use(program, 4, 1, 0, thickness);
		glUniform2i(glGetUniformLocation(program, "grid"), scene.columns, scene.rows);
		glUniform1f(glGetUniformLocation(program, "thickness"), thickness);
		glUniform1f(glGetUniformLocation(program, "reach"), thickness);
		glUniform1f(glGetUniformLocation(program, "max_correction"), max_correction);
		glUniform1i(glGetUniformLocation(program, "ccd_proximity"), 1);
		glUniform1i(glGetUniformLocation(program, "field_tex"), gpu_obstacles::kFieldUnit);
		lists.Bind(program);
		gpu_blocks::Pass(program, b.vao, now[1 - cur]);
		cur = 1 - cur;
		after.push_back(crossings(now[cur].Read(4)));
	}
	const double ms = Ms(t0);
	char line[320];
	std::snprintf(line, sizeof(line), "CCD in scene 5's layers (#92, %s): %zu crossings at the end of the substep, after 1, 2, 3, 4 passes %zu, %zu, %zu, %zu (%.1f ms, the builds' %d passes)",
	              bvh ? "the linear BVH" : "the box hash", before, after[0], after[1], after[2], after[3], ms, build_passes);
	Check(before > 20 && after[std::size_t(passes - 1)] * 10 <= before && after[3] <= after[1], line);
	glDeleteProgram(program);
	lists.Release();
	if (bvh) tree.Release(); else hash.Release();
	for (Texture* t : { &start, &now[0], &now[1], &pt }) t->Release();
}

// 4e. the rigid impact zones and the fail-safe (#93, gpu_self_collision.h
// Ccd and Zones): scene 5's middle layer's far half moved 8 cm down in one
// substep, through the bottom layer 6 cm below, so that it ends through it,
// the others a little; the CCD passes,
// the zones and the fail-safe of GpuSelfCollision on a GpuCloth, against the
// crossings at the end before, and against the CPU's SelfCollision::Resolve
// on the same motion; every zone of the GPU's (its labels read back) moved
// rigidly (the distances between its members as at the start)
void CheckZones(bool bvh) {
	const ContactScene scene = MakeContactScene(int(ContactSceneKind::Layers));
	const ParticleData& p = scene.cloth.particles;
	const int n = int(p.size());
	const float thickness = 0.01f, spacing = 0.1f, h = 0.01f;		// max_speed h = 10 cm: the paths within the cells
	gpu_cloth::GpuCloth gpu;
	gpu.Create(scene.cloth, scene.columns, scene.rows);
	const std::size_t texels = std::size_t(gpu.width) * std::size_t(gpu.height);
	std::mt19937 rng(94);
	std::uniform_real_distribution<float> u(-1, 1);
	std::vector<float> x0(4 * texels, 0.0f), x1(4 * texels, 0.0f);
	for (int k = 0; k < n; k++) {
		const std::size_t q = 4 * std::size_t(k);
		const int layer = k / (scene.columns * scene.rows);
		x0[q] = float(p.x[std::size_t(k)]); x0[q + 1] = float(p.y[std::size_t(k)]); x0[q + 2] = float(p.z[std::size_t(k)]);
		x1[q] = x0[q] + 0.003f * u(rng);
		// the middle layer's far half 8 cm down, its near half staying: it ends
		// through the bottom layer along a line across it
		const int column = k % scene.columns;
		const float ramp = std::min(std::max(float(column - scene.columns / 2) / 3.0f, 0.0f), 1.0f);
		x1[q + 1] = x0[q + 1] + (layer == 1 ? -0.08f * ramp + 0.003f * u(rng) : 0.003f * u(rng));
		x1[q + 2] = x0[q + 2] + 0.003f * u(rng);
	}
	for (gpu_cloth::Target* t : { &gpu.prev, &gpu.cur }) {
		glBindTexture(GL_TEXTURE_2D, t->texture);
		glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, gpu.width, gpu.height, GL_RGBA, GL_FLOAT, t == &gpu.prev ? x0.data() : x1.data());
	}
	gpu.Forget();
	const CollisionMesh mesh = MakeCollisionMesh(scene.cloth);
	auto crossings = [&](const float* x) {
		std::vector<Real> cx(static_cast<std::size_t>(n)), cy(static_cast<std::size_t>(n)), cz(static_cast<std::size_t>(n));
		for (int k = 0; k < n; k++) { cx[std::size_t(k)] = x[4 * k]; cy[std::size_t(k)] = x[4 * k + 1]; cz[std::size_t(k)] = x[4 * k + 2]; }
		return CountIntersections(mesh, Points{ cx.data(), cy.data(), cz.data() });
	};
	auto read = [&](const gpu_cloth::Target& t) {
		std::vector<float> out(4 * texels);
		glBindFramebuffer(GL_FRAMEBUFFER, t.framebuffer);
		glReadBuffer(GL_COLOR_ATTACHMENT0);
		glReadPixels(0, 0, gpu.width, gpu.height, GL_RGBA, GL_FLOAT, out.data());
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		gpu.Forget();
		return out;
	};
	const std::size_t before = crossings(x1.data());
	// the GPU: CCD only, then with the zones and the fail-safe (one
	// GpuSelfCollision: the GpuCloth keeps its programs' uniforms, which a
	// program made again under the same number would not have)
	gpu_cloth::GpuSelfCollision self;
	self.Create(gpu, scene.columns, scene.rows, spacing);
	self.thickness = thickness;
	self.broad_phase = bvh ? 1 : 0;
	self.bounds = self.ogc = false;
	self.ccd = true;
	self.SelectBroadPhase(gpu);
	auto run = [&](bool zones, std::vector<float>& labels) {
		glBindTexture(GL_TEXTURE_2D, gpu.cur.texture);
		glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, gpu.width, gpu.height, GL_RGBA, GL_FLOAT, x1.data());
		gpu.Forget();
		self.impact_zones = zones;
		self.failsafe_rounds = zones ? 2 : 0;
		self.bvh_built = false;
		const auto t0 = std::chrono::steady_clock::now();
		self.Ccd(gpu, gpu.prev.texture, h, nullptr, nullptr, nullptr);
		glFinish();
		const double ms = Ms(t0);
		if (zones) labels = read(self.labels[self.label_passes * self.zone_rounds % 2]);
		return ms;
	};
	std::vector<float> labels;
	self.ccd_passes = 2;
	run(false, labels);
	const std::vector<float> ccd_x = read(gpu.cur);
	const std::size_t after_ccd = crossings(ccd_x.data());
	self.ccd_passes = 0;		// the zones and the fail-safe alone, as the CPU's with no resolve passes
	const double ms = run(true, labels);
	const std::vector<float> got = read(gpu.cur);
	const std::size_t after = crossings(got.data());
	// the zones: rigid (each member's distance to its root as at the start)
	std::size_t zone_particles = 0, moved = 0;
	double worst = 0;
	for (int k = 0; k < n; k++) {
		const int root = int(labels[4 * std::size_t(k)]);
		if (root == k || root < 0 || root >= n) continue;
		zone_particles++;
		const Vec3 a0(x0[4 * k], x0[4 * k + 1], x0[4 * k + 2]), b0(x0[4 * root], x0[4 * root + 1], x0[4 * root + 2]);
		const Vec3 a(got[4 * k], got[4 * k + 1], got[4 * k + 2]), b(got[4 * root], got[4 * root + 1], got[4 * root + 2]);
		worst = std::max(worst, double(std::fabs(Length(a - b) - Length(a0 - b0))));
		if (Length(a - a0) > Real(1e-6)) moved++;
	}
	// the CPU on the same motion
	SelfCollision cpu;
	cpu.Init(scene.cloth);
	cpu.thickness = Real(thickness);
	cpu.max_correction = Real(0.5) * Real(spacing);
	cpu.passes = 0;
	std::vector<Real> sx(static_cast<std::size_t>(n)), sy(static_cast<std::size_t>(n)), sz(static_cast<std::size_t>(n)), x(static_cast<std::size_t>(n)),
		y(static_cast<std::size_t>(n)), z(static_cast<std::size_t>(n)), inv_mass(static_cast<std::size_t>(n));
	for (int k = 0; k < n; k++) {
		const std::size_t q = 4 * std::size_t(k), i = std::size_t(k);
		sx[i] = x0[q]; sy[i] = x0[q + 1]; sz[i] = x0[q + 2];
		x[i] = x1[q]; y[i] = x1[q + 1]; z[i] = x1[q + 2];
		inv_mass[i] = p.inv_mass[i];
	}
	const SelfCollisionStats stats = cpu.Resolve(Points{ sx.data(), sy.data(), sz.data() }, x.data(), y.data(), z.data(), inv_mass.data());
	const std::size_t cpu_after = CountIntersections(mesh, Points{ x.data(), y.data(), z.data() });
	char line[400];
	std::snprintf(line, sizeof(line), "impact zones and fail-safe (#93, %s): %zu crossings at the end of the substep, %zu after 2 CCD passes; with none, %zu after the zones "
	              "and the fail-safe (%.1f ms); %zu particles in zones, rigid to %.2g m; the CPU's Resolve: %zu zones of %zu particles, %zu put back, %zu crossings",
	              bvh ? "the linear BVH" : "the box hash", before, after_ccd, after, ms, zone_particles, worst, stats.zones, stats.zone_particles, stats.frozen, cpu_after);
	Check(before > 50 && after_ccd == 0 && after == 0 && zone_particles > 0 && worst < 1e-4 && glGetError() == GL_NO_ERROR, line);
	self.Release();
	gpu.Release();
}

// 4f. untangling (#94, gpu_self_collision.h Tangled and Untangle): a bump
// of scene 5's middle layer 8 cm down, through the bottom layer 6 cm below
// (a cloth started through itself); GpuSelfCollision's count against
// opencloth::CountIntersections, then passes of intersection contour
// minimization, the crossings counted on the CPU after each, until none
void CheckUntangle(bool bvh) {
	const ContactScene scene = MakeContactScene(int(ContactSceneKind::Layers));
	const ParticleData& p = scene.cloth.particles;
	const int n = int(p.size());
	const float thickness = 0.01f, spacing = 0.1f, h = 1.0f / 600;
	gpu_cloth::GpuCloth gpu;
	gpu.Create(scene.cloth, scene.columns, scene.rows);
	const std::size_t texels = std::size_t(gpu.width) * std::size_t(gpu.height);
	std::vector<float> x(4 * texels, 0.0f);
	for (int k = 0; k < n; k++) {
		const std::size_t q = 4 * std::size_t(k);
		// a bump of the middle layer pushed 8 cm down through the bottom layer
		// (a closed intersection contour round it)
		const int layer = k / (scene.columns * scene.rows), column = k % scene.columns, row = (k / scene.columns) % scene.rows;
		const float dc = float(column - scene.columns / 2), dr = float(row - scene.rows / 2), r2 = (dc * dc + dr * dr) / 9.0f;
		x[q] = float(p.x[std::size_t(k)]);
		x[q + 1] = float(p.y[std::size_t(k)]) - (layer == 1 ? 0.08f * std::exp(-r2) : 0.0f);
		x[q + 2] = float(p.z[std::size_t(k)]);
	}
	for (gpu_cloth::Target* t : { &gpu.prev, &gpu.cur }) {
		glBindTexture(GL_TEXTURE_2D, t->texture);
		glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, gpu.width, gpu.height, GL_RGBA, GL_FLOAT, x.data());
	}
	gpu.Forget();
	const CollisionMesh mesh = MakeCollisionMesh(scene.cloth);
	auto crossings = [&]() {
		std::vector<float> out(4 * texels);
		glBindFramebuffer(GL_FRAMEBUFFER, gpu.cur.framebuffer);
		glReadBuffer(GL_COLOR_ATTACHMENT0);
		glReadPixels(0, 0, gpu.width, gpu.height, GL_RGBA, GL_FLOAT, out.data());
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		gpu.Forget();
		std::vector<Real> cx(static_cast<std::size_t>(n)), cy(static_cast<std::size_t>(n)), cz(static_cast<std::size_t>(n));
		for (int k = 0; k < n; k++) { cx[std::size_t(k)] = out[4 * std::size_t(k)]; cy[std::size_t(k)] = out[4 * std::size_t(k) + 1]; cz[std::size_t(k)] = out[4 * std::size_t(k) + 2]; }
		return CountIntersections(mesh, Points{ cx.data(), cy.data(), cz.data() });
	};
	gpu_cloth::GpuSelfCollision self;
	self.Create(gpu, scene.columns, scene.rows, spacing);
	self.thickness = thickness;
	self.broad_phase = bvh ? 1 : 0;
	self.untangle_rounds = 1;
	const std::size_t before = crossings();
	const bool tangled = self.Tangled(gpu, h);
	const int counted = self.last_crossings;
	std::vector<std::size_t> left;
	const auto t0 = std::chrono::steady_clock::now();
	int rounds = 0;
	for (; rounds < 200; rounds++) {
		self.Untangle(gpu, h, nullptr, nullptr);
		left.push_back(crossings());
		if (left.back() == 0) break;
	}
	const double ms = Ms(t0);
	self.untangle_checked = false;
	self.Tangled(gpu, h);
	char line[400];
	std::snprintf(line, sizeof(line), "untangling (#94, %s): %zu crossings (the GPU counts %d); after 1, 5, 20 passes %zu, %zu, %zu; none after %d passes "
	              "(%.0f ms), the GPU counting %d",
	              bvh ? "the linear BVH" : "the box hash", before, counted, left[0], left[std::min<std::size_t>(4, left.size() - 1)],
	              left[std::min<std::size_t>(19, left.size() - 1)], rounds + 1, ms, self.last_crossings);
	Check(tangled && before > 0 && std::size_t(counted) == before && left.back() == 0 && self.last_crossings == 0 && glGetError() == GL_NO_ERROR, line);
	self.Release();
	gpu.Release();
}

// 4b. the force-based methods' self-collision (#76, velocity mode):
// scene 5's layers shaken at the substep's start (x0) and moving towards
// each other (v), the substep's end x = x0 + h v and its pairs gathered
// ahead over a frame (shaders/collision/self_ahead.frag's positions, the
// box hash of the paths, self_gather.frag within twice the thickness),
// then 4 sweeps of self_velocity.frag, against
// opencloth::CollisionPass::GatherAhead and ApplyVelocities on the CPU
// The position-based methods' displacement bounds (#95; self_bound.frag,
// after Offset Geometric Contact, Eq. 21): scene 5's layers, jittered, each
// particle's 0.45 min(d_v, d_E, d_T) within a query radius on the GPU,
// through the box hash or the linear BVH, against every primitive on the CPU
void CheckBounds(gpu_blocks::Blocks& b, bool bvh) {
	const ContactScene scene = MakeContactScene(int(ContactSceneKind::Layers));
	const Cloth& cloth = scene.cloth;
	const ParticleData& p = cloth.particles;
	const int n = int(p.size()), w = scene.columns, h = n / w;
	const float thickness = 0.01f, spacing = 0.1f, query = 0.08f, gamma = 0.45f;
	const float standoff = float(kOgcStandoff) * thickness;		// the bounds less it (#96)
	std::mt19937 rng(11);
	std::uniform_real_distribution<float> u(-1, 1);
	std::vector<float> x(4 * std::size_t(n), 0.0f);
	std::vector<Vec3> at(static_cast<std::size_t>(n));
	for (int k = 0; k < n; k++) {
		const std::size_t q = 4 * std::size_t(k);
		x[q] = float(p.x[std::size_t(k)]) + 0.01f * u(rng);
		x[q + 1] = float(p.y[std::size_t(k)]) + 0.04f * u(rng);
		x[q + 2] = float(p.z[std::size_t(k)]) + 0.01f * u(rng);
		at[std::size_t(k)] = Vec3(Real(x[q]), Real(x[q + 1]), Real(x[q + 2]));
	}
	// on the CPU: every triangle and edge against every particle and edge
	std::vector<std::array<int, 3>> tris;
	std::vector<std::pair<int, int>> edges;
	for (std::size_t t = 0; t + 2 < cloth.triangles.size(); t += 3) {
		const int a = int(cloth.triangles[t]), c = int(cloth.triangles[t + 1]), d = int(cloth.triangles[t + 2]);
		tris.push_back({ a, c, d });
		for (auto e : { std::make_pair(a, c), std::make_pair(c, d), std::make_pair(d, a) })
			edges.push_back(std::make_pair(std::min(e.first, e.second), std::max(e.first, e.second)));
	}
	std::sort(edges.begin(), edges.end());
	edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
	std::vector<double> dv(std::size_t(n), query), de(std::size_t(n), query), dt(std::size_t(n), query);
	for (const auto& t : tris) {
		const Vec3 &a = at[std::size_t(t[0])], &c = at[std::size_t(t[1])], &d = at[std::size_t(t[2])];
		for (int v = 0; v < n; v++) {
			if (v == t[0] || v == t[1] || v == t[2]) continue;
			const Vec3 w3 = ClosestOnTriangle(at[std::size_t(v)], a, c, d);
			const double dist = double(Length(at[std::size_t(v)] - (w3.x * a + w3.y * c + w3.z * d)));
			dv[std::size_t(v)] = std::min(dv[std::size_t(v)], dist);
			for (int m : t) dt[std::size_t(m)] = std::min(dt[std::size_t(m)], dist);
		}
	}
	for (std::size_t i = 0; i < edges.size(); i++)
		for (std::size_t j = i + 1; j < edges.size(); j++) {
			const auto &e = edges[i], &f = edges[j];
			if (e.first == f.first || e.first == f.second || e.second == f.first || e.second == f.second) continue;
			const Vec3 &p1 = at[std::size_t(e.first)], &p2 = at[std::size_t(e.second)], &q1 = at[std::size_t(f.first)], &q2 = at[std::size_t(f.second)];
			if (std::fabs(double(p1.y - q1.y)) > 0.5) continue;		// farther than the query radius: two edges are 0.15 m long at most
			Real si, ti;
			ClosestOnSegments(p1, p2, q1, q2, si, ti);
			const double dist = double(Length((q1 + ti * (q2 - q1)) - (p1 + si * (p2 - p1))));
			for (int m : { e.first, e.second, f.first, f.second }) de[std::size_t(m)] = std::min(de[std::size_t(m)], dist);
		}
	// on the GPU: the broad phase of the boxes there grown by half the
	// thickness (the particle's own by the rest of its query radius in
	// self_bound.frag), then self_bound.frag: every particle with radius
	// 'query', then (adaptive) each its own from a move to 'before' (2 cm at
	// most), thickness + max(2 |move|, floor_move) / gamma, at most 'query'
	const float leaf_margin = 0.5f * thickness, floor_move = 0.004f;
	std::vector<float> before(x);
	std::vector<double> radius(static_cast<std::size_t>(n));
	for (int k = 0; k < n; k++) {
		const std::size_t q = 4 * std::size_t(k);
		for (int c = 0; c < 3; c++) before[q + std::size_t(c)] += 0.02f * u(rng) / std::sqrt(3.0f);
		const double dx = double(x[q] - before[q]), dy = double(x[q + 1] - before[q + 1]), dz = double(x[q + 2] - before[q + 2]);
		const double moved = 2.0 * std::sqrt(dx * dx + dy * dy + dz * dz);
		radius[std::size_t(k)] = std::min(double(query), double(thickness) + std::max(moved, double(floor_move)) / gamma);
	}
	Texture at_tex, before_tex, out;
	at_tex.Create(w, h, 4, x.data());
	before_tex.Create(w, h, 4, before.data());
	out.Create(w, h, 4, nullptr);
	gpu_blocks::BoxHash hash;
	gpu_blocks::BoxBvh tree;
	if (bvh) {
		tree.Create(n);
		tree.Build(b, at_tex.texture, at_tex.texture, scene.columns, scene.rows, leaf_margin, 0.5f * spacing);
	} else {
		hash.Create(n);
		hash.Build(b, at_tex.texture, at_tex.texture, scene.columns, scene.rows, leaf_margin, float(1.5 * std::sqrt(2.0)) * spacing + 2 * query);
	}
	const GLuint prog = bvh ? gpu_cloth::Program(gpu_cloth::kPassVertex, gpu_cloth::WithDefine(gpu_shaders::kCollisionSelfBound, "BVH").c_str())
	                        : gpu_cloth::Program(gpu_cloth::kPassVertex, gpu_shaders::kCollisionSelfBound);
	for (int adaptive = 0; adaptive < 2; adaptive++) {
		glUseProgram(prog);
		gpu_blocks::Bind(prog, "gather_tex", 0, at_tex.texture);
		gpu_blocks::Bind(prog, "start_tex", 1, at_tex.texture);
		gpu_blocks::Bind(prog, "motion_tex", 2, before_tex.texture);
		if (bvh) tree.Use(prog, 7, 1, 0, leaf_margin); else hash.Use(prog, 4, 1, 0, leaf_margin);
		glUniform2i(glGetUniformLocation(prog, "grid"), scene.columns, scene.rows);
		glUniform1f(glGetUniformLocation(prog, "thickness"), thickness);
		glUniform1f(glGetUniformLocation(prog, "reach"), query);
		glUniform1i(glGetUniformLocation(prog, "evaluate_now"), 0);
		glUniform1f(glGetUniformLocation(prog, "gamma"), gamma);
		glUniform1f(glGetUniformLocation(prog, "standoff"), standoff);
		glUniform1i(glGetUniformLocation(prog, "adaptive"), adaptive);
		glUniform1f(glGetUniformLocation(prog, "motion_scale"), 2.0f);
		glUniform1f(glGetUniformLocation(prog, "floor_move"), floor_move);
		gpu_blocks::Pass(prog, b.vao, out);
		const std::vector<float> got = out.Read(4);
		double worst = 0, least = 1e30, most = 0, fixed_sum = 0, own_sum = 0;
		for (int k = 0; k < n; k++) {
			const double nearest = std::min(dv[std::size_t(k)], std::min(de[std::size_t(k)], dt[std::size_t(k)]));		// at most 'query'
			const double want = gamma * std::max((adaptive ? std::min(nearest, radius[std::size_t(k)]) : nearest) - standoff, 0.0);
			worst = std::max(worst, std::fabs(double(got[4 * std::size_t(k)]) - want));
			least = std::min(least, want);
			most = std::max(most, want);
			own_sum += radius[std::size_t(k)];
			fixed_sum += query;
		}
		char line[300];
		if (!adaptive)
			std::snprintf(line, sizeof(line), "displacement bounds (OGC) on scene 5's layers through %s: GPU as the CPU's brute force to %.2g m (bounds %.2g to %.2g m)",
			              bvh ? "the linear BVH" : "the box hash", worst, least, most);
		else
			std::snprintf(line, sizeof(line), "displacement bounds, each particle's query radius its own (mean %.3g m, of %.3g m): GPU as the CPU's brute force to %.2g m (bounds %.2g to %.2g m)",
			              own_sum / n, fixed_sum / n, worst, least, most);
		Check(worst < 1e-5, line);
	}
	glDeleteProgram(prog);
	if (bvh) tree.Release(); else hash.Release();
	at_tex.Release();
	before_tex.Release();
	out.Release();
}

// collision/ogc.glsl's grid topology by arithmetic (#91) through
// shaders/debug/ogc_topology.frag, at every particle and edge of scene 5's
// layers, against opencloth::OgcTopology from the CPU's mesh: the owner
// triangles (by their corners), the neighbours, the edges' far corners
void CheckOgcTopology(gpu_blocks::Blocks& b) {
	const ContactScene scene = MakeContactScene(int(ContactSceneKind::Layers));
	const ParticleData& p = scene.cloth.particles;
	const int n = int(p.size()), w = scene.columns, h = n / w, cols = scene.columns, rows = scene.rows;
	SelfCollision cpu;
	cpu.Init(scene.cloth);
	const OgcTopology& topo = cpu.ogc_topology();
	const CollisionMesh& mesh = cpu.mesh();
	Texture x, out[5];
	std::vector<float> zero(4 * std::size_t(n), 0.0f);
	x.Create(w, h, 4, zero.data());
	for (Texture& t : out) t.Create(w, h, 4, nullptr);
	const GLuint prog = gpu_cloth::Program(gpu_cloth::kPassVertex, gpu_shaders::kDebugOgcTopology);
	glUseProgram(prog);
	gpu_blocks::Bind(prog, "gather_tex", 0, x.texture);
	glUniform2i(glGetUniformLocation(prog, "grid"), cols, rows);
	static const GLenum buffers[5] = { GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1, GL_COLOR_ATTACHMENT2, GL_COLOR_ATTACHMENT3, GL_COLOR_ATTACHMENT4 };
	glBindFramebuffer(GL_FRAMEBUFFER, out[0].framebuffer);
	for (int k = 0; k < 5; k++) glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + k), GL_TEXTURE_2D, out[k].texture, 0);
	glDrawBuffers(5, buffers);
	glViewport(0, 0, w, h);
	glBindVertexArray(b.vao);
	glDrawArrays(GL_TRIANGLES, 0, 3);
	for (int k = 1; k < 5; k++) glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + k), GL_TEXTURE_2D, 0, 0);
	glDrawBuffers(1, buffers);
	glBindFramebuffer(GL_FRAMEBUFFER, 0);
	std::vector<float> got[5];
	for (int k = 0; k < 5; k++) got[k] = out[k].Read(4);
	auto corners = [&](int t, double& sum, double& squares) {
		sum = squares = 0;
		for (int c = 0; c < 3; c++) { const double v = double(mesh.triangles[3 * std::size_t(t) + std::size_t(c)]); sum += v; squares += v * v; }
	};
	int vertices_differ = 0, edges_differ = 0, edges = 0;
	for (int u = 0; u < n; u++) {
		const std::size_t q = 4 * std::size_t(u);
		double os, oq, count = 0, sum = 0, squares = 0;
		corners(topo.vertex_owner[std::size_t(u)], os, oq);
		for (int k = topo.first[std::size_t(u)]; k < topo.first[std::size_t(u) + 1]; k++) {
			const double v = double(topo.neighbours[std::size_t(k)]);
			count++; sum += v; squares += v * v;
		}
		if (got[0][q] != float(os) || got[0][q + 1] != float(oq) || got[0][q + 2] != float(count) || got[0][q + 3] != float(sum) || got[1][q] != float(squares))
			vertices_differ++;
		// the edges u owns, as cloth_mesh.glsl's owned_edges
		const int i = u % cols, local = (u / cols) % rows;
		const bool right = i + 1 < cols, up = local + 1 < rows;
		const int owned[3][2] = { { right ? u : -1, u + 1 }, { up ? u : -1, u + cols },
		                          { right && up ? ((i + local) % 2 != 0 ? u + 1 : u) : -1, (i + local) % 2 != 0 ? u + cols : u + cols + 1 } };
		for (int m = 0; m < 3; m++) {
			const std::vector<float>& g = got[2 + m];
			if (owned[m][0] < 0) { if (g[q] != -1.0f) edges_differ++; continue; }
			edges++;
			const int e = topo.Edge(owned[m][0], owned[m][1]);
			if (e < 0) { edges_differ++; continue; }
			double es, eq;
			corners(topo.edge_owner[std::size_t(e)], es, eq);
			const int f0 = topo.far0[std::size_t(e)], f1 = topo.far1[std::size_t(e)];
			const int least = f0 < 0 ? f1 : f1 < 0 ? f0 : std::min(f0, f1);
			if (g[q] != float(es) || g[q + 1] != float(eq) || g[q + 2] != float(f0 + f1) || g[q + 3] != float(least)) edges_differ++;
		}
	}
	char line[200];
	std::snprintf(line, sizeof(line), "OGC's grid topology by arithmetic: %d particles' owners and neighbours, %d edges' owners and far corners as OgcTopology's (%d, %d differ)",
	              n, edges, vertices_differ, edges_differ);
	Check(vertices_differ == 0 && edges_differ == 0, line);
	glDeleteProgram(prog);
	x.Release();
	for (Texture& t : out) t.Release();
}

// OGC's contact energy (#96; collision/ogc_energy.glsl, the solve's with
// SELF_CONTACTS) through shaders/debug/ogc_energy.frag: scene 5's layers
// jittered, the pairs within twice the thickness from x0 to the positions
// gathered, then each particle's forces and Hessian blocks where the
// particles are now (between), against opencloth::OgcContactEnergy. With
// 'constraints' instead each particle's correction by OGC's contacts as
// constraints (collision/ogc_constraint.glsl, GPU XPBD's; shaders/debug/
// ogc_constraint.frag) against OgcContactEnergy::Correct; with 'projections'
// each particle's row of them as projective terms (collision/
// ogc_projection.glsl, GPU PD's; shaders/debug/ogc_projection.frag; y the
// positions gathered) against OgcContactEnergy::AddProjection; with
// 'implicit' each particle's part of them in an implicit step (collision/
// ogc_implicit.glsl, GPU Implicit Euler's; shaders/debug/ogc_implicit.frag:
// the push, and with PRODUCT A's contact part times a vector) against
// OgcContactEnergy::AddImplicit
void CheckOgcEnergy(gpu_blocks::Blocks& b, bool constraints = false, bool projections = false, bool implicit = false) {
	const ContactScene scene = MakeContactScene(int(ContactSceneKind::Layers));
	const ParticleData& p = scene.cloth.particles;
	const int n = int(p.size()), w = scene.columns, h = n / w;
	const float thickness = 0.01f, spacing = 0.1f, friction = 0.3f, k_c = 1e4f, eps = 1e-4f;
	std::mt19937 rng(13);
	std::uniform_real_distribution<float> u(-1, 1);
	const std::size_t count = static_cast<std::size_t>(n);
	std::vector<float> x0(4 * count, 1.0f), xg(4 * count, 1.0f), xn(4 * count, 1.0f), pins(4 * count, 0.0f);
	std::vector<Real> cx[3], gx[3], nx[3], inv_mass(count);
	for (int c = 0; c < 3; c++) { cx[c].resize(count); gx[c].resize(count); nx[c].resize(count); }
	for (int k = 0; k < n; k++) {
		const std::size_t q = 4 * std::size_t(k);
		const float base[3] = { float(p.x[std::size_t(k)]), float(p.y[std::size_t(k)]), float(p.z[std::size_t(k)]) };
		inv_mass[std::size_t(k)] = p.inv_mass[std::size_t(k)];
		pins[q] = p.inv_mass[std::size_t(k)] > 0 ? 0.0f : 1.0f;
		pins[q + 1] = p.inv_mass[std::size_t(k)] > 0 ? float(1 / p.inv_mass[std::size_t(k)]) : 1.0f;
		for (int c = 0; c < 3; c++) {
			x0[q + std::size_t(c)] = base[c] + (c == 1 ? 0.04f : 0.01f) * u(rng);
			const float move = (c == 1 ? 0.01f : 0.003f) * u(rng);
			xg[q + std::size_t(c)] = x0[q + std::size_t(c)] + move;
			xn[q + std::size_t(c)] = x0[q + std::size_t(c)] + 0.6f * move;
			cx[c][std::size_t(k)] = x0[q + std::size_t(c)];
			gx[c][std::size_t(k)] = xg[q + std::size_t(c)];
			nx[c][std::size_t(k)] = xn[q + std::size_t(c)];
		}
	}
	const Points P0{ cx[0].data(), cx[1].data(), cx[2].data() }, PG{ gx[0].data(), gx[1].data(), gx[2].data() },
	             PN{ nx[0].data(), nx[1].data(), nx[2].data() };
	// the CPU: the pairs (the proximity tests within 2r), the energy at PN
	SelfCollision cpu;
	cpu.Init(scene.cloth);
	cpu.thickness = thickness;
	cpu.Gather(P0, PG, thickness);
	OgcContactEnergy energy;
	energy.stiffness = k_c;
	energy.radius = thickness;
	energy.friction = friction;
	energy.friction_epsilon = eps;
	energy.Build(cpu.mesh(), cpu.ogc_topology(), cpu.gathered());
	// the GPU: the search (hash, without OGC) into the lists, then the energy
	Texture start, gather, now, out[3], pin;
	CodeLists lists;
	pin.Create(w, h, 4, pins.data());
	start.Create(w, h, 4, x0.data());
	gather.Create(w, h, 4, xg.data());
	now.Create(w, h, 4, xn.data());
	for (Texture& t : out) t.Create(w, h, 4, nullptr);
	lists.Create(w, h);
	const float reach = 2 * thickness;
	gpu_blocks::BoxHash hash;
	hash.Create(n);
	hash.Build(b, start.texture, gather.texture, scene.columns, scene.rows, reach, float(1.5 * std::sqrt(2.0)) * spacing + 2 * reach + 0.05f);
	const GLuint search = gpu_cloth::Program(gpu_cloth::kPassVertex, gpu_shaders::kCollisionSelfGather);
	const GLuint search_more = gpu_cloth::Program(gpu_cloth::kPassVertex, gpu_cloth::WithDefine(gpu_shaders::kCollisionSelfGather, "SECOND_LIST").c_str());
	const GLuint prog = gpu_cloth::Program(gpu_cloth::kPassVertex, projections ? gpu_shaders::kDebugOgcProjection
	                                       : constraints ? gpu_shaders::kDebugOgcConstraint : gpu_shaders::kDebugOgcEnergy);
	Texture extra;
	extra.Create(w, h, 4, nullptr);
	for (GLuint q : { search, search_more }) {
		glUseProgram(q);
		gpu_blocks::Bind(q, "gather_tex", 0, gather.texture);
		gpu_blocks::Bind(q, "start_tex", 1, start.texture);
		hash.Use(q, 4, 1, 0, reach);
		glUniform2i(glGetUniformLocation(q, "grid"), scene.columns, scene.rows);
		glUniform1f(glGetUniformLocation(q, "thickness"), thickness);
		glUniform1f(glGetUniformLocation(q, "reach"), reach);
		glUniform1i(glGetUniformLocation(q, "evaluate_now"), 0);
	}
	lists.Draw(search, b.vao);
	lists.Draw(search_more, b.vao, true);
	if (implicit) {
		const int h_rows = h;
		const float h = 1.0f / 600;
		// the velocities (x_g - x_0) / h; the vector, random (no rounding from near cancelling terms)
		std::vector<float> vel(4 * count, 0.0f), vec(4 * count, 0.0f);
		std::vector<Real> vx[3], wx[3];
		for (int c = 0; c < 3; c++) { vx[c].resize(count); wx[c].resize(count); }
		for (std::size_t k = 0; k < count; k++)
			for (int c = 0; c < 3; c++) {
				vel[4 * k + std::size_t(c)] = (xg[4 * k + std::size_t(c)] - x0[4 * k + std::size_t(c)]) / h;
				vx[c][k] = vel[4 * k + std::size_t(c)];
				vec[4 * k + std::size_t(c)] = u(rng);
				wx[c][k] = vec[4 * k + std::size_t(c)];
			}
		const Points PV{ vx[0].data(), vx[1].data(), vx[2].data() }, PW{ wx[0].data(), wx[1].data(), wx[2].data() };
		Texture vt, wt;
		vt.Create(w, h_rows, 4, vel.data());
		wt.Create(w, h_rows, 4, vec.data());
		double ef = 0, fmax = 0, ep = 0, pmax = 0;
		int in_contact = 0, counts_differ = 0;
		for (int product = 0; product < 2; product++) {
			const GLuint q = gpu_cloth::Program(gpu_cloth::kPassVertex, product ? gpu_cloth::WithDefine(gpu_shaders::kDebugOgcImplicit, "PRODUCT").c_str()
			                                                                   : gpu_shaders::kDebugOgcImplicit);
			glUseProgram(q);
			gpu_blocks::Bind(q, "x_tex", 0, now.texture);
			gpu_blocks::Bind(q, "v_tex", 1, vt.texture);
			gpu_blocks::Bind(q, "w_tex", 2, wt.texture);
			lists.Bind(q);
			glUniform2i(glGetUniformLocation(q, "grid"), scene.columns, scene.rows);
			glUniform1f(glGetUniformLocation(q, "thickness"), thickness);
			glUniform1f(glGetUniformLocation(q, "reach"), thickness);
			glUniform1i(glGetUniformLocation(q, "evaluate_now"), 0);
			glUniform1f(glGetUniformLocation(q, "ogc_friction"), friction);
			glUniform1f(glGetUniformLocation(q, "ogc_k"), k_c);
			glUniform1f(glGetUniformLocation(q, "ogc_eps"), eps);
			glUniform1f(glGetUniformLocation(q, "h"), h);
			glBindFramebuffer(GL_FRAMEBUFFER, out[0].framebuffer);
			glViewport(0, 0, w, h_rows);
			glBindVertexArray(b.vao);
			glDrawArrays(GL_TRIANGLES, 0, 3);
			glBindFramebuffer(GL_FRAMEBUFFER, 0);
			const std::vector<float> g = out[0].Read(4);
			for (int k = 0; k < n; k++) {
				const std::size_t i = 4 * std::size_t(k);
				Vec3 sum(0, 0, 0);
				const int c = energy.AddImplicit(k, PN, PV, Real(h), product ? &PW : nullptr, sum);
				if (!product) in_contact += c > 0 ? 1 : 0;
				counts_differ += c != int(g[i + 3]) ? 1 : 0;
				(product ? ep : ef) = std::max(product ? ep : ef, double(Length(sum - Vec3(g[i], g[i + 1], g[i + 2]))));
				(product ? pmax : fmax) = std::max(product ? pmax : fmax, double(Length(sum)));
			}
			glDeleteProgram(q);
		}
		// IMEX's own blocks (LOCAL): the push, the others' part, D
		{
			const GLuint q = gpu_cloth::Program(gpu_cloth::kPassVertex, gpu_cloth::WithDefine(gpu_shaders::kDebugOgcImplicit, "LOCAL").c_str());
			Texture extra4;		// made before the binds: making it binds it
			extra4.Create(w, h_rows, 4, nullptr);
			glUseProgram(q);
			gpu_blocks::Bind(q, "x_tex", 0, now.texture);
			gpu_blocks::Bind(q, "v_tex", 1, vt.texture);
			lists.Bind(q);
			glUniform2i(glGetUniformLocation(q, "grid"), scene.columns, scene.rows);
			glUniform1f(glGetUniformLocation(q, "thickness"), thickness);
			glUniform1f(glGetUniformLocation(q, "reach"), thickness);
			glUniform1i(glGetUniformLocation(q, "evaluate_now"), 0);
			glUniform1f(glGetUniformLocation(q, "ogc_friction"), friction);
			glUniform1f(glGetUniformLocation(q, "ogc_k"), k_c);
			glUniform1f(glGetUniformLocation(q, "ogc_eps"), eps);
			glUniform1f(glGetUniformLocation(q, "h"), h);
			static const GLenum four[4] = { GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1, GL_COLOR_ATTACHMENT2, GL_COLOR_ATTACHMENT3 };
			Texture* targets[4] = { &out[0], &out[1], &out[2], &extra4 };
			glBindFramebuffer(GL_FRAMEBUFFER, out[0].framebuffer);
			for (int k = 0; k < 4; k++) glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + k), GL_TEXTURE_2D, targets[k]->texture, 0);
			glDrawBuffers(4, four);
			glViewport(0, 0, w, h_rows);
			glBindVertexArray(b.vao);
			glDrawArrays(GL_TRIANGLES, 0, 3);
			for (int k = 1; k < 4; k++) glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + k), GL_TEXTURE_2D, 0, 0);
			glDrawBuffers(1, four);
			glBindFramebuffer(GL_FRAMEBUFFER, 0);
			const std::vector<float> gf = out[0].Read(4), go = out[1].Read(4), gd = out[2].Read(4), gx = extra4.Read(4);
			double eo = 0, omax = 0, ed = 0, dmax = 0;
			for (int k = 0; k < n; k++) {
				const std::size_t i = 4 * std::size_t(k);
				Vec3 f(0, 0, 0), off(0, 0, 0);
				Mat3 d;
				const int c = energy.AddLocalImplicit(k, PN, PV, Real(h), f, d, off);
				counts_differ += c != int(gf[i + 3]) ? 1 : 0;
				ef = std::max(ef, double(Length(f - Vec3(gf[i], gf[i + 1], gf[i + 2]))));
				eo = std::max(eo, double(Length(off - Vec3(go[i], go[i + 1], go[i + 2]))));
				omax = std::max(omax, double(Length(off)));
				const double dd[6] = { d.c[0].x - gd[i], d.c[1].y - gd[i + 1], d.c[2].z - gd[i + 2], d.c[0].y - gx[i], d.c[0].z - gx[i + 1], d.c[1].z - gx[i + 2] };
				for (double v : dd) ed = std::max(ed, std::fabs(v));
				dmax = std::max({ dmax, std::fabs(double(d.c[0].x)), std::fabs(double(d.c[1].y)), std::fabs(double(d.c[2].z)) });
			}
			ep = std::max(ep, eo / std::max(omax, 1e-30) * pmax);		// the others' part, as a fraction, with the products'
			ep = std::max(ep, ed / std::max(dmax, 1e-30) * pmax);
			extra4.Release();
			glDeleteProgram(q);
		}
		// the explicit methods' forces (FORCE), capped for a particle of mass 'mass': 0.05 kg puts the cap
		// (kappa m / (h^2 w^2)) near k, so some contacts are capped and some not
		double ex = 0, xmax = 0;
		{
			const float mass = 0.05f;
			const GLuint q = gpu_cloth::Program(gpu_cloth::kPassVertex, gpu_cloth::WithDefine(gpu_shaders::kDebugOgcImplicit, "FORCE").c_str());
			glUseProgram(q);
			gpu_blocks::Bind(q, "x_tex", 0, now.texture);
			gpu_blocks::Bind(q, "v_tex", 1, vt.texture);
			lists.Bind(q);
			glUniform2i(glGetUniformLocation(q, "grid"), scene.columns, scene.rows);
			glUniform1f(glGetUniformLocation(q, "thickness"), thickness);
			glUniform1f(glGetUniformLocation(q, "reach"), thickness);
			glUniform1i(glGetUniformLocation(q, "evaluate_now"), 0);
			glUniform1f(glGetUniformLocation(q, "ogc_friction"), friction);
			glUniform1f(glGetUniformLocation(q, "ogc_k"), k_c);
			glUniform1f(glGetUniformLocation(q, "ogc_eps"), eps);
			glUniform1f(glGetUniformLocation(q, "ogc_cap"), float(kOgcExplicitCap));
			glUniform1f(glGetUniformLocation(q, "ogc_damping"), float(kOgcExplicitDamping));
			glUniform1f(glGetUniformLocation(q, "h"), h);
			glUniform1f(glGetUniformLocation(q, "mass"), mass);
			glBindFramebuffer(GL_FRAMEBUFFER, out[0].framebuffer);
			glViewport(0, 0, w, h_rows);
			glBindVertexArray(b.vao);
			glDrawArrays(GL_TRIANGLES, 0, 3);
			glBindFramebuffer(GL_FRAMEBUFFER, 0);
			const std::vector<float> g = out[0].Read(4);
			for (int k = 0; k < n; k++) {
				const std::size_t i = 4 * std::size_t(k);
				Vec3 f(0, 0, 0);
				const int c = energy.AddExplicit(k, PN, PV, Real(h), Real(mass), f);
				counts_differ += c != int(g[i + 3]) ? 1 : 0;
				ex = std::max(ex, double(Length(f - Vec3(g[i], g[i + 1], g[i + 2]))));
				xmax = std::max(xmax, double(Length(f)));
			}
			glDeleteProgram(q);
		}
		char line[320];
		std::snprintf(line, sizeof(line), "OGC's contacts in an implicit step and IMEX's own blocks (%zu pairs within 2r): %d particles in contact, the pushes as "
		              "OgcContactEnergy::AddImplicit's to %.2g N (of %.2g), the blocks times a vector to %.2g (of %.2g), %d counts differ",
		              energy.size(), in_contact, ef, fmax, ep, pmax, counts_differ);
		Check(in_contact > 10 && counts_differ == 0 && ef < 1e-3 * fmax + 1e-3 && ep < 1e-3 * pmax + 1e-3, line);
		std::snprintf(line, sizeof(line), "OGC's contacts as the explicit methods' capped forces: as OgcContactEnergy::AddExplicit's to %.2g N (of %.2g)", ex, xmax);
		Check(counts_differ == 0 && xmax > 0 && ex < 1e-3 * xmax + 1e-4, line);
		vt.Release();
		wt.Release();
		for (GLuint q : { search, search_more, prog }) glDeleteProgram(q);
		hash.Release();
		lists.Release();
		for (Texture* t : { &start, &gather, &now, &out[0], &out[1], &out[2], &pin, &extra }) t->Release();
		return;
	}
	glUseProgram(prog);
	gpu_blocks::Bind(prog, "x_tex", 0, now.texture);
	gpu_blocks::Bind(prog, "start_tex", 1, start.texture);
	lists.Bind(prog);
	glUniform2i(glGetUniformLocation(prog, "grid"), scene.columns, scene.rows);
	glUniform1f(glGetUniformLocation(prog, "thickness"), thickness);
	glUniform1f(glGetUniformLocation(prog, "reach"), thickness);
	glUniform1i(glGetUniformLocation(prog, "evaluate_now"), 0);
	glUniform1f(glGetUniformLocation(prog, "ogc_friction"), friction);
	if (projections) {
		gpu_blocks::Bind(prog, "pin_tex", 2, pin.texture);
		gpu_blocks::Bind(prog, "y_tex", 3, gather.texture);
		glUniform1f(glGetUniformLocation(prog, "ogc_k"), k_c);
		glUniform1f(glGetUniformLocation(prog, "ogc_eps"), eps);
		static const GLenum four[4] = { GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1, GL_COLOR_ATTACHMENT2, GL_COLOR_ATTACHMENT3 };
		Texture* targets[4] = { &out[0], &out[1], &out[2], &extra };
		glBindFramebuffer(GL_FRAMEBUFFER, out[0].framebuffer);
		for (int k = 0; k < 4; k++) glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + k), GL_TEXTURE_2D, targets[k]->texture, 0);
		glDrawBuffers(4, four);
		glViewport(0, 0, w, h);
		glBindVertexArray(b.vao);
		glDrawArrays(GL_TRIANGLES, 0, 3);
		for (int k = 1; k < 4; k++) glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + k), GL_TEXTURE_2D, 0, 0);
		glDrawBuffers(1, four);
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		const std::vector<float> gb = out[0].Read(4), go = out[1].Read(4), gd = out[2].Read(4), gx = extra.Read(4);
		double eb = 0, eo = 0, ea = 0, bmax = 0, omax = 0, amax = 0;
		int in_contact = 0, counts_differ = 0;
		for (int k = 0; k < n; k++) {
			const std::size_t q = 4 * std::size_t(k);
			Mat3 A;
			Vec3 bb(0, 0, 0), off(0, 0, 0);
			const int c = energy.AddProjection(k, PN, P0, PG, inv_mass.data(), A, bb, off);
			in_contact += c > 0 ? 1 : 0;
			counts_differ += c != int(gb[q + 3]) ? 1 : 0;
			eb = std::max(eb, double(Length(bb - Vec3(gb[q], gb[q + 1], gb[q + 2]))));
			eo = std::max(eo, double(Length(off - Vec3(go[q], go[q + 1], go[q + 2]))));
			bmax = std::max(bmax, double(Length(bb)));
			omax = std::max(omax, double(Length(off)));
			const double ad[6] = { A.c[0].x - gd[q], A.c[1].y - gd[q + 1], A.c[2].z - gd[q + 2], A.c[0].y - gx[q], A.c[0].z - gx[q + 1], A.c[1].z - gx[q + 2] };
			for (double d : ad) ea = std::max(ea, std::fabs(d));
			amax = std::max({ amax, std::fabs(double(A.c[0].x)), std::fabs(double(A.c[1].y)), std::fabs(double(A.c[2].z)) });
		}
		char line[360];
		std::snprintf(line, sizeof(line), "OGC's contacts as projective terms (%zu pairs within 2r): %d particles in contact, b, the neighbours' sum and A's "
		              "blocks as OgcContactEnergy::AddProjection's to %.2g N (of %.2g), %.2g N (of %.2g), %.2g N/m (of %.2g), %d counts differ",
		              energy.size(), in_contact, eb, bmax, eo, omax, ea, amax, counts_differ);
		Check(in_contact > 10 && counts_differ == 0 && eb < 1e-3 * bmax + 1e-3 && eo < 1e-3 * omax + 1e-3 && ea < 1e-3 * amax + 1e-2, line);
	} else if (constraints) {
		gpu_blocks::Bind(prog, "pin_tex", 2, pin.texture);
		glBindFramebuffer(GL_FRAMEBUFFER, out[0].framebuffer);
		glViewport(0, 0, w, h);
		glBindVertexArray(b.vao);
		glDrawArrays(GL_TRIANGLES, 0, 3);
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		const std::vector<float> g = out[0].Read(4);
		double e = 0, largest = 0;
		int in_contact = 0, counts_differ = 0;
		for (int k = 0; k < n; k++) {
			const std::size_t q = 4 * std::size_t(k);
			Vec3 dx;
			const int c = energy.Correct(k, PN, P0, inv_mass.data(), dx);
			in_contact += c > 0 ? 1 : 0;
			counts_differ += c != int(g[q + 3]) ? 1 : 0;
			e = std::max(e, double(Length(dx - Vec3(g[q], g[q + 1], g[q + 2]))));
			largest = std::max(largest, double(Length(dx)));
		}
		char line[300];
		std::snprintf(line, sizeof(line), "OGC's contacts as constraints (%zu pairs within 2r): %d particles in contact, the corrections as "
		              "OgcContactEnergy::Correct's to %.2g m (of %.2g), %d counts differ", energy.size(), in_contact, e, largest, counts_differ);
		Check(in_contact > 10 && counts_differ == 0 && e < 1e-3 * largest + 1e-7, line);
	} else {
		glUniform1f(glGetUniformLocation(prog, "ogc_k"), k_c);
		glUniform1f(glGetUniformLocation(prog, "ogc_eps"), eps);
		static const GLenum buffers[3] = { GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1, GL_COLOR_ATTACHMENT2 };
		glBindFramebuffer(GL_FRAMEBUFFER, out[0].framebuffer);
		for (int k = 0; k < 3; k++) glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + k), GL_TEXTURE_2D, out[k].texture, 0);
		glDrawBuffers(3, buffers);
		glViewport(0, 0, w, h);
		glBindVertexArray(b.vao);
		glDrawArrays(GL_TRIANGLES, 0, 3);
		for (int k = 1; k < 3; k++) glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + k), GL_TEXTURE_2D, 0, 0);
		glDrawBuffers(1, buffers);
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		const std::vector<float> gf = out[0].Read(4), gd = out[1].Read(4), go = out[2].Read(4);
		double ef = 0, eh = 0, fmax = 0, hmax = 0;
		int in_contact = 0, counts_differ = 0;
		for (int k = 0; k < n; k++) {
			const std::size_t q = 4 * std::size_t(k);
			Vec3 f(0, 0, 0);
			Mat3 H;
			const int c = energy.Add(k, PN, P0, f, H);
			in_contact += c > 0 ? 1 : 0;
			counts_differ += c != int(gf[q + 3]) ? 1 : 0;
			ef = std::max(ef, double(Length(f - Vec3(gf[q], gf[q + 1], gf[q + 2]))));
			fmax = std::max(fmax, double(Length(f)));
			const double hd[6] = { H.c[0].x - gd[q], H.c[1].y - gd[q + 1], H.c[2].z - gd[q + 2], H.c[0].y - go[q], H.c[0].z - go[q + 1], H.c[1].z - go[q + 2] };
			for (double d : hd) eh = std::max(eh, std::fabs(d));
			hmax = std::max({ hmax, std::fabs(double(H.c[0].x)), std::fabs(double(H.c[1].y)), std::fabs(double(H.c[2].z)) });
		}
		char line[300];
		std::snprintf(line, sizeof(line), "OGC's contact energy (%zu pairs within 2r): %d particles in contact, the forces as OgcContactEnergy's to %.2g N (of %.2g), "
		              "the Hessian blocks to %.2g N/m (of %.2g), %d counts differ", energy.size(), in_contact, ef, fmax, eh, hmax, counts_differ);
		Check(in_contact > 10 && counts_differ == 0 && ef < 1e-3 * fmax + 1e-3 && eh < 1e-3 * hmax + 1e-2, line);
	}
	for (GLuint q : { search, search_more, prog }) glDeleteProgram(q);
	hash.Release();
	lists.Release();
	for (Texture* t : { &start, &gather, &now, &out[0], &out[1], &out[2], &pin, &extra }) t->Release();
}

void CheckVelocitySelfCollision(gpu_blocks::Blocks& b, bool ogc = false) {
	const ContactScene scene = MakeContactScene(int(ContactSceneKind::Layers));
	const ParticleData& p = scene.cloth.particles;
	const int n = int(p.size()), w = scene.columns, h = n / w;
	const float thickness = 0.01f, spacing = 0.1f, friction = 0.3f, step = 1.0f / 600, frame = 1.0f / 60, separation_time = 0.02f;
	const int sweeps = 4;
	std::mt19937 rng(11);
	std::uniform_real_distribution<float> u(-1, 1);
	const std::size_t count = static_cast<std::size_t>(n);
	std::vector<float> x0(4 * count, 0.0f), x1(4 * count, 0.0f), ahead(4 * count, 0.0f), v(4 * count, 0.0f), pins(4 * count, 0.0f);
	std::vector<Real> inv_mass(count);
	const float fall = 0.5f * 9.81f * frame * frame;
	for (int k = 0; k < n; k++) {
		const std::size_t q = 4 * std::size_t(k);
		const int layer = k / (w * scene.rows);
		x0[q] = float(p.x[std::size_t(k)]);
		x0[q + 1] = float(p.y[std::size_t(k)]) + 0.02f * u(rng);
		x0[q + 2] = float(p.z[std::size_t(k)]);
		v[q] = 0.3f * u(rng);
		v[q + 1] = (layer == 1 ? -2.0f : 2.0f) * (0.5f + 0.5f * u(rng));		// the middle layer down, the others up
		v[q + 2] = 0.3f * u(rng);
		for (int c = 0; c < 3; c++) {
			x1[q + std::size_t(c)] = x0[q + std::size_t(c)] + step * v[q + std::size_t(c)];
			ahead[q + std::size_t(c)] = x0[q + std::size_t(c)] + frame * v[q + std::size_t(c)] - (c == 1 ? fall : 0.0f);
		}
		x0[q + 3] = x1[q + 3] = ahead[q + 3] = 1;
		const bool pinned = k % 97 == 0;
		pins[q] = pinned ? 1.0f : 0.0f;
		pins[q + 1] = float(p.mass[std::size_t(k)]);
		inv_mass[std::size_t(k)] = pinned ? Real(0) : Real(1) / Real(pins[q + 1]);
	}
	Texture start, gather, now[2], vel[2], pt;
	CodeLists lists;
	start.Create(w, h, 4, x0.data());
	gather.Create(w, h, 4, ahead.data());
	now[0].Create(w, h, 4, x1.data());
	now[1].Create(w, h, 4, nullptr);
	vel[0].Create(w, h, 4, v.data());
	vel[1].Create(w, h, 4, nullptr);
	pt.Create(w, h, 4, pins.data());
	lists.Create(w, h);
	const float reach = 2 * thickness;
	gpu_blocks::BoxHash hash;
	hash.Create(n);
	const float cell = float(1.5 * std::sqrt(2.0)) * spacing + 2 * reach + 2 * 0.05f;		// the paths' boxes (up to about 4 cm)
	hash.Build(b, start.texture, gather.texture, scene.columns, scene.rows, reach, cell);
	auto make = [ogc](const char* source, const char* define) {		// with OGC: Offset Geometric Contact's sets (#96)
		std::string s = define ? gpu_cloth::WithDefine(source, define) : std::string(source);
		if (ogc) s = gpu_cloth::WithDefine(s.c_str(), "OGC");
		return gpu_cloth::Program(gpu_cloth::kPassVertex, s.c_str());
	};
	const GLuint search = make(gpu_shaders::kCollisionSelfGather, nullptr);
	const GLuint search_more = make(gpu_shaders::kCollisionSelfGather, "SECOND_LIST");
	const GLuint sweep = make(gpu_shaders::kCollisionSelfVelocity, nullptr);
	static const GLenum buffers[4] = { GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1, GL_COLOR_ATTACHMENT2, GL_COLOR_ATTACHMENT3 };
	// draws 'program' into the textures 'out' at once
	auto mrt = [&](GLuint program, std::initializer_list<Texture*> out) {
		glBindFramebuffer(GL_FRAMEBUFFER, (*out.begin())->framebuffer);
		int k = 0;
		for (Texture* t : out) glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + k++), GL_TEXTURE_2D, t->texture, 0);
		glDrawBuffers(k, buffers);
		glViewport(0, 0, w, h);
		glUseProgram(program);
		glBindVertexArray(b.vao);
		glDrawArrays(GL_TRIANGLES, 0, 3);
		for (int m = 1; m < k; m++) glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + m), GL_TEXTURE_2D, 0, 0);
		glDrawBuffers(1, buffers);
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
	};
	for (GLuint q : { search, search_more }) {
		glUseProgram(q);
		gpu_blocks::Bind(q, "gather_tex", 0, gather.texture);
		gpu_blocks::Bind(q, "start_tex", 1, start.texture);
		hash.Use(q, 4, 1, 0, reach);
		glUniform2i(glGetUniformLocation(q, "grid"), scene.columns, scene.rows);
		glUniform1f(glGetUniformLocation(q, "thickness"), thickness);
		glUniform1f(glGetUniformLocation(q, "reach"), reach);
		glUniform1i(glGetUniformLocation(q, "evaluate_now"), 0);
	}
	auto t0 = std::chrono::steady_clock::now();
	lists.Draw(search, b.vao);
	lists.Draw(search_more, b.vao, true);
	const double search_ms = Ms(t0);
	glUseProgram(sweep);
	gpu_blocks::Bind(sweep, "from_tex", 2, start.texture);
	gpu_blocks::Bind(sweep, "pin_tex", 3, pt.texture);
	lists.Bind(sweep);		// units as gpu_self_collision.h's
	gpu_blocks::Bind(sweep, "prev_tex", 4, start.texture);
	gpu_blocks::Bind(sweep, "start_tex", 5, start.texture);
	gpu_blocks::Bind(sweep, "gather_tex", 6, gather.texture);
	hash.Use(sweep, 12, 5, 6, reach);
	glUniform2i(glGetUniformLocation(sweep, "grid"), scene.columns, scene.rows);
	glUniform1f(glGetUniformLocation(sweep, "thickness"), thickness);
	glUniform1f(glGetUniformLocation(sweep, "reach"), reach);
	glUniform1i(glGetUniformLocation(sweep, "evaluate_now"), 1);
	glUniform1f(glGetUniformLocation(sweep, "h"), step);
	glUniform1f(glGetUniformLocation(sweep, "friction"), friction);
	glUniform1f(glGetUniformLocation(sweep, "separation_time"), separation_time);
	glUniform1i(glGetUniformLocation(sweep, "verlet_first"), 0);
	glUniform1i(glGetUniformLocation(sweep, "field_tex"), gpu_obstacles::kFieldUnit);
	int cur = 0;
	t0 = std::chrono::steady_clock::now();
	for (int k = 0; k < sweeps; k++) {
		glUseProgram(sweep);
		gpu_blocks::Bind(sweep, "now_tex", 0, now[cur].texture);
		gpu_blocks::Bind(sweep, "v_tex", 1, vel[cur].texture);
		mrt(sweep, { &now[1 - cur], &vel[1 - cur] });
		cur = 1 - cur;
	}
	const double sweeps_ms = Ms(t0);
	const std::vector<float> got_x = now[cur].Read(4), got_v = vel[cur].Read(4);
	const int most = lists.Most();

	// the CPU: CollisionPass's GatherAhead and ApplyVelocities, the same data
	CollisionPass pass;
	pass.Init(scene.cloth, Real(spacing));
	pass.thickness = Real(thickness);
	pass.self_friction = Real(friction);
	pass.separation_time = Real(separation_time);
	pass.velocity_sweeps = sweeps;
	pass.self().jacobi = true;
	pass.self().ogc = ogc;
	std::vector<Real> sx(count), sy(count), sz(count), ax(count), ay(count), az(count), x(count), y(count), z(count), vx(count), vy(count), vz(count);
	for (std::size_t i = 0; i < count; i++) {
		const std::size_t q = 4 * i;
		sx[i] = x0[q]; sy[i] = x0[q + 1]; sz[i] = x0[q + 2];
		ax[i] = ahead[q]; ay[i] = ahead[q + 1]; az[i] = ahead[q + 2];
		x[i] = x1[q]; y[i] = x1[q + 1]; z[i] = x1[q + 2];
		vx[i] = v[q]; vy[i] = v[q + 1]; vz[i] = v[q + 2];
	}
	const Points s0{ sx.data(), sy.data(), sz.data() }, a1{ ax.data(), ay.data(), az.data() };
	const std::size_t pairs = pass.GatherAhead(s0, a1);
	pass.ApplyVelocities(x.data(), y.data(), z.data(), vx.data(), vy.data(), vz.data(), inv_mass.data(), Real(step), &s0);
	double ex = 0, ev = 0;
	int changed = 0;
	for (std::size_t i = 0; i < count; i++) {
		const std::size_t q = 4 * i;
		ex = std::max(ex, double(Length(Vec3(got_x[q] - x[i], got_x[q + 1] - y[i], got_x[q + 2] - z[i]))));
		ev = std::max(ev, double(Length(Vec3(got_v[q] - vx[i], got_v[q + 1] - vy[i], got_v[q + 2] - vz[i]))));
		if (Length(Vec3(vx[i] - v[q], vy[i] - v[q + 1], vz[i] - v[q + 2])) > Real(1e-6)) changed++;
	}
	char line[400];
	std::snprintf(line, sizeof(line), "self-collision on the velocities (scene 5's layers%s): %zu pairs gathered ahead, %d sweeps change %d velocities, "
	              "GPU as CollisionPass::ApplyVelocities to %.2g m and %.2g m/s (the search %.2f ms, at most %d contacts a particle; the sweeps %.2f ms)",
	              ogc ? ", Offset Geometric Contact's sets" : "", pairs, sweeps, changed, ex, ev, search_ms, most, sweeps_ms);
	Check(ex < 1e-5 && ev < 1e-3 && pairs > std::size_t(n / 20) && changed > 0, line);

	// the displacement bounds in the last sweep (#95): one more sweep with
	// each particle's bound 0 to 8 mm, the speed limit out of the way: every
	// particle that can move ends within its bound of where the pairs were
	// gathered (start_tex), and one cut back moves at (x - from) / h
	if (!ogc) {		// once, with the proximity tests
		std::vector<float> bounds(4 * count, 0.0f);
		for (std::size_t i = 0; i < count; i++) bounds[4 * i] = 0.002f * float(i % 5);
		Texture bound_tex;
		bound_tex.Create(w, h, 4, bounds.data());
		glUseProgram(sweep);
		gpu_blocks::Bind(sweep, "bound_tex", 14, bound_tex.texture);
		glUniform1i(glGetUniformLocation(sweep, "bounded"), 1);
		glUniform1i(glGetUniformLocation(sweep, "limit"), 1);
		glUniform1f(glGetUniformLocation(sweep, "max_speed"), 1e6f);
		gpu_blocks::Bind(sweep, "now_tex", 0, now[cur].texture);
		gpu_blocks::Bind(sweep, "v_tex", 1, vel[cur].texture);
		mrt(sweep, { &now[1 - cur], &vel[1 - cur] });
		const std::vector<float> cut_x = now[1 - cur].Read(4), cut_v = vel[1 - cur].Read(4);
		double over = 0, ev_cut = 0;
		int cut = 0;
		for (std::size_t i = 0; i < count; i++) {
			const std::size_t q = 4 * i;
			if (pins[q] > 0.5f) continue;
			const Vec3 at(x0[q], x0[q + 1], x0[q + 2]), end(cut_x[q], cut_x[q + 1], cut_x[q + 2]);
			over = std::max(over, double(Length(end - at)) - double(bounds[q]));
			if (Length(end - at) < Real(bounds[q]) * Real(0.999)) continue;
			cut++;
			ev_cut = std::max(ev_cut, double(Length(Vec3(cut_v[q], cut_v[q + 1], cut_v[q + 2]) - (end - at) / Real(step))));
		}
		std::snprintf(line, sizeof(line), "displacement bounds in the last sweep: %d particles cut back, each within its bound to %.2g m, at its move's velocity to %.2g m/s",
		              cut, over, ev_cut);
		Check(over < 1e-6 && cut > 0 && ev_cut < 1e-2, line);
		bound_tex.Release();
	}
	glDeleteProgram(search);
	glDeleteProgram(search_more);
	glDeleteProgram(sweep);
	hash.Release();
	for (Texture* t : { &start, &gather, &now[0], &now[1], &vel[0], &vel[1], &pt }) t->Release();
	lists.Release();
}

// 5. the funnel as a distance field in a 3D texture
void CheckField(gpu_blocks::Blocks& b, Real cell) {
	const ContactScene scene = MakeContactScene(int(ContactSceneKind::Funnel));
	const TriangleMesh& mesh = scene.funnel;
	// the unsigned distance to the open surface, by brute force
	auto distance = [&](const Vec3& p) {
		Real best = Real(1e30);
		for (std::size_t t = 0; t < mesh.num_triangles(); t++) {
			const Vec3 q = ClosestPointOnTriangle(p, mesh.vertices[mesh.triangles[3 * t]], mesh.vertices[mesh.triangles[3 * t + 1]],
			                                      mesh.vertices[mesh.triangles[3 * t + 2]]);
			best = std::min(best, Length(p - q));
		}
		return best;
	};
	Box bounds;
	for (const Vec3& v : mesh.vertices) bounds.Add(v);
	bounds.Grow(Real(0.1));
	SdfCollider sdf;
	auto t0 = std::chrono::steady_clock::now();
	sdf.Build(distance, bounds, cell);
	const double build_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
	gpu_blocks::Field3D field;
	field.Create(sdf);

	// points near the wall (where it matters) and anywhere in the box
	std::mt19937 rng(3);
	std::uniform_real_distribution<float> u(0, 1);
	const int side = 64, n = side * side;
	std::vector<float> points(4 * std::size_t(n), 0.0f);
	for (int k = 0; k < n; k++) {
		Vec3 p;
		if (k % 2) {
			p = bounds.lo + Vec3(u(rng) * (bounds.hi.x - bounds.lo.x), u(rng) * (bounds.hi.y - bounds.lo.y), u(rng) * (bounds.hi.z - bounds.lo.z));
		} else {	// within 3 cm of a random point of the surface
			const std::size_t t = std::size_t(u(rng) * float(mesh.num_triangles() - 1));
			float a = u(rng), c = u(rng);
			if (a + c > 1) { a = 1 - a; c = 1 - c; }
			const Vec3& v0 = mesh.vertices[mesh.triangles[3 * t]];
			p = v0 + Real(a) * (mesh.vertices[mesh.triangles[3 * t + 1]] - v0) + Real(c) * (mesh.vertices[mesh.triangles[3 * t + 2]] - v0)
			    + Real(0.03) * Vec3(2 * u(rng) - 1, 2 * u(rng) - 1, 2 * u(rng) - 1);
		}
		points[4 * std::size_t(k)] = float(p.x); points[4 * std::size_t(k) + 1] = float(p.y); points[4 * std::size_t(k) + 2] = float(p.z);
	}
	Texture in, out;
	in.Create(side, side, 4, points.data());
	out.Create(side, side, 4, nullptr);
	const GLuint program = gpu_cloth::Program(gpu_cloth::kPassVertex, gpu_shaders::kDebugCheckField);
	glUseProgram(program);
	gpu_blocks::Bind(program, "points", 0, in.texture);
	field.Use(program, 1);
	gpu_blocks::Pass(program, b.vao, out);
	const std::vector<float> got = out.Read(4);

	double cpu_err = 0, exact_err_near = 0, normal_err = 0;
	for (int k = 0; k < n; k++) {
		const Vec3 p(points[4 * std::size_t(k)], points[4 * std::size_t(k) + 1], points[4 * std::size_t(k) + 2]);
		const Real d = sdf.Distance(p);
		cpu_err = std::max(cpu_err, std::fabs(double(got[4 * std::size_t(k) + 3]) - double(d)));
		const Vec3 g = sdf.Normal(p), gg(got[4 * std::size_t(k)], got[4 * std::size_t(k) + 1], got[4 * std::size_t(k) + 2]);
		if (d > cell) normal_err = std::max(normal_err, double(Length(g - gg)));		// off the wall's kink
		const Real exact = distance(p);
		if (exact < Real(0.03)) exact_err_near = std::max(exact_err_near, std::fabs(double(got[4 * std::size_t(k) + 3]) - double(exact)));
	}
	char line[240];
	std::snprintf(line, sizeof(line), "funnel field %dx%dx%d (%.0f mm cells, built in %.0f ms): GPU as SdfCollider to %.2g m",
	              sdf.nx(), sdf.ny(), sdf.nz(), double(cell) * 1000, build_ms, cpu_err);
	Check(cpu_err < 1e-5, line);
	std::snprintf(line, sizeof(line), "funnel field: gradient as SdfCollider::Normal to %.2g", normal_err);
	Check(normal_err < 1e-3, line);
	std::snprintf(line, sizeof(line), "funnel field within 3 cm of the wall: %.1f mm from the exact distance (the interpolation, under half a cell)",
	              exact_err_near * 1000);
	Check(exact_err_near < 0.5 * double(cell), line);
	glDeleteProgram(program);
	in.Release();
	out.Release();
	field.Release();
}

}	// namespace

// #98: GPU IMEX's self-contact blocks, m I + h^2 sum share^2 (g2 n n^T +
// mu (-g1) f1/|u| (I - n n^T)), from gentle to the extremes of the scenes
// (the barrier's curvature near 0.001 r, the friction near no sliding),
// solved by common/solve3.glsl and by GLSL's inverse() against a double
// solve; the solve's residual |A x - b| / (|A| |x| + |b|), its fallbacks and
// non-finite values; inverse()'s worst error is printed, not checked (on an
// RTX 5090 both solve these blocks well: #98 lies elsewhere)
void CheckSolve3(gpu_blocks::Blocks& b) {
	const int w = 64, h_rows = 64, n = w * h_rows;
	std::mt19937 rng(98);
	std::uniform_real_distribution<double> u01(0.0, 1.0);
	auto log_uniform = [&](double lo, double hi) { return lo * std::pow(hi / lo, u01(rng)); };
	std::vector<float> diag(4 * std::size_t(n)), off(4 * std::size_t(n)), rhs(4 * std::size_t(n));
	std::vector<std::array<double, 9>> mats(static_cast<std::size_t>(n));
	std::vector<std::array<double, 3>> rhs_d(static_cast<std::size_t>(n));
	for (int k = 0; k < n; k++) {
		const double m = log_uniform(1e-4, 1e-2), h = 1.0 / (60.0 * double(1 + int(u01(rng) * 16)));
		const double r = 0.01, k_c = log_uniform(1e3, 1e5), tau = 0.5 * r, kp = tau * k_c * (r - tau), eps = 0.01 * h;
		std::array<double, 9> a{};
		for (int i = 0; i < 3; i++) a[std::size_t(4 * i)] = m;
		const int contacts = 1 + int(u01(rng) * 6);
		for (int c = 0; c < contacts; c++) {
			const double z = 2 * u01(rng) - 1, phi = 6.283185307179586 * u01(rng), q = std::sqrt(1 - z * z);
			const double nv[3] = { q * std::cos(phi), q * std::sin(phi), z };
			const double d = k % 2 ? log_uniform(0.001 * r, r) : log_uniform(tau, r);		// half near the barrier
			const double g1 = d >= tau ? -k_c * (r - d) : -kp / d, g2 = d >= tau ? k_c : kp / (d * d);
			const double ul = k % 3 == 0 ? 0.0 : log_uniform(1e-3 * eps, 10 * eps);		// a third with no sliding
			const double f1_over = ul >= eps ? 1 / ul : 2 / eps - ul / (eps * eps);
			const double fr = 0.5 * (-g1) * f1_over, share = 0.2 + 0.8 * u01(rng), s2 = share * share * h * h;
			for (int i = 0; i < 3; i++)
				for (int j = 0; j < 3; j++) a[std::size_t(3 * i + j)] += s2 * (g2 * nv[i] * nv[j] + fr * ((i == j ? 1.0 : 0.0) - nv[i] * nv[j]));
		}
		const std::array<double, 3> bb = { m * (2 * u01(rng) - 1) * 3, m * (2 * u01(rng) - 1) * 3, m * (2 * u01(rng) - 1) * 3 };
		mats[std::size_t(k)] = a;
		rhs_d[std::size_t(k)] = bb;
		const std::size_t t = 4 * std::size_t(k);
		diag[t] = float(a[0]); diag[t + 1] = float(a[4]); diag[t + 2] = float(a[8]);
		off[t] = float(a[1]); off[t + 1] = float(a[2]); off[t + 2] = float(a[5]);
		rhs[t] = float(bb[0]); rhs[t + 1] = float(bb[1]); rhs[t + 2] = float(bb[2]);
	}
	Texture ad, ao, bt, solved, inverted;
	ad.Create(w, h_rows, 4, diag.data());
	ao.Create(w, h_rows, 4, off.data());
	bt.Create(w, h_rows, 4, rhs.data());
	solved.Create(w, h_rows, 4, nullptr);
	inverted.Create(w, h_rows, 4, nullptr);
	const GLuint q = gpu_cloth::Program(gpu_cloth::kPassVertex, gpu_shaders::kDebugSolve3);
	glUseProgram(q);
	gpu_blocks::Bind(q, "a_diag", 0, ad.texture);
	gpu_blocks::Bind(q, "a_off", 1, ao.texture);
	gpu_blocks::Bind(q, "b_tex", 2, bt.texture);
	static const GLenum two[2] = { GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1 };
	glBindFramebuffer(GL_FRAMEBUFFER, solved.framebuffer);
	glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, GL_TEXTURE_2D, inverted.texture, 0);
	glDrawBuffers(2, two);
	glViewport(0, 0, w, h_rows);
	glBindVertexArray(b.vao);
	glDrawArrays(GL_TRIANGLES, 0, 3);
	glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, GL_TEXTURE_2D, 0, 0);
	glDrawBuffers(1, two);
	glBindFramebuffer(GL_FRAMEBUFFER, 0);
	const std::vector<float> gs = solved.Read(4), gi = inverted.Read(4);
	// the residual of x against block k, in double, relative to |A| |x| + |b|
	auto residual = [&](int k, const float* x) {
		const std::array<double, 9>& a = mats[std::size_t(k)];
		const std::array<double, 3>& bb = rhs_d[std::size_t(k)];
		double r2 = 0, amax = 0, x2 = 0, b2 = 0;
		for (int i = 0; i < 3; i++) {
			double ri = -bb[std::size_t(i)];
			for (int j = 0; j < 3; j++) { ri += a[std::size_t(3 * i + j)] * double(x[j]); amax = std::max(amax, std::fabs(a[std::size_t(3 * i + j)])); }
			r2 += ri * ri; x2 += double(x[i]) * double(x[i]); b2 += bb[std::size_t(i)] * bb[std::size_t(i)];
		}
		return std::sqrt(r2) / (3 * amax * std::sqrt(x2) + std::sqrt(b2) + 1e-300);
	};
	double worst = 0, worst_inverse = 0, cond_max = 0;
	int fell_back = 0, not_finite = 0, inverse_not_finite = 0;
	for (int k = 0; k < n; k++) {
		const std::size_t t = 4 * std::size_t(k);
		const std::array<double, 9>& a = mats[std::size_t(k)];
		cond_max = std::max(cond_max, std::max({ a[0], a[4], a[8] }) / std::min({ a[0], a[4], a[8] }));
		if (gs[t + 3] > 0.5f) { fell_back++; continue; }
		if (!std::isfinite(gs[t]) || !std::isfinite(gs[t + 1]) || !std::isfinite(gs[t + 2])) { not_finite++; continue; }
		worst = std::max(worst, residual(k, &gs[t]));
		if (!std::isfinite(gi[t]) || !std::isfinite(gi[t + 1]) || !std::isfinite(gi[t + 2])) inverse_not_finite++;
		else worst_inverse = std::max(worst_inverse, residual(k, &gi[t]));
	}
	char line[400];
	std::snprintf(line, sizeof(line), "IMEX's self-contact blocks (#98; %d, diagonals up to %.1g apart): solve_spd3's residual %.2g, %d fallbacks, %d not finite "
	              "(inverse(): residual %.2g, %d not finite)", n, cond_max, worst, fell_back, not_finite, worst_inverse, inverse_not_finite);
	Check(fell_back == 0 && not_finite == 0 && worst < 1e-5, line);
	glDeleteProgram(q);
	for (Texture* t : { &ad, &ao, &bt, &solved, &inverted }) t->Release();
}

int main(int argc, char** argv) {
	int size = 1323;
	Real cell = Real(0.02);
	for (int i = 1; i + 1 < argc; i++) {
		if (!std::strcmp(argv[i], "--size")) size = std::atoi(argv[i + 1]);
		if (!std::strcmp(argv[i], "--cell")) cell = Real(std::atof(argv[i + 1]));
	}
	if (!glfwInit()) return 1;
	glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
	glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
	glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
	glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_TRUE);
	glfwWindowHint(GLFW_VISIBLE, GLFW_FALSE);
	GLFWwindow* window = glfwCreateWindow(64, 64, "OpenCloth GPU checks", nullptr, nullptr);
	if (!window) { std::fprintf(stderr, "no OpenGL 3.3 context\n"); return 1; }
	glfwMakeContextCurrent(window);
	glewExperimental = GL_TRUE;
	if (glewInit() != GLEW_OK) return 1;
	std::printf("OpenGL %s, %s\n", reinterpret_cast<const char*>(glGetString(GL_VERSION)), reinterpret_cast<const char*>(glGetString(GL_RENDERER)));

	gpu_blocks::Blocks b;
	b.Create();
	CheckScatter(b, 4 * size, size);		// four contributions a particle
	CheckSort(b, size, 4 * size);
	CheckHash(b, 21, 3 * 21, 0.05f);
	const std::vector<std::vector<int>> by_hash = CheckSelfCollision(b, false), by_bvh = CheckSelfCollision(b, true);
	std::size_t differ = 0;
	for (std::size_t i = 0; i < by_hash.size(); i++) differ += by_hash[i] != by_bvh[i] ? 1 : 0;
	char line[160];
	std::snprintf(line, sizeof(line), "self-collision: the linear BVH finds the box hash's contacts for every particle (%zu differ)", differ);
	Check(differ == 0, line);
	CheckBounds(b, false);
	CheckBounds(b, true);
	CheckVelocitySelfCollision(b);
	CheckCcd(b);
	CheckCcdScene(b, false);
	CheckCcdScene(b, true);
	CheckZones(false);
	CheckZones(true);
	CheckUntangle(false);
	CheckUntangle(true);
	// Offset Geometric Contact's sets (#96): the same against the CPU's SelfCollision with 'ogc'
	const std::vector<std::vector<int>> ogc_hash = CheckSelfCollision(b, false, true), ogc_bvh = CheckSelfCollision(b, true, true);
	differ = 0;
	for (std::size_t i = 0; i < ogc_hash.size(); i++) differ += ogc_hash[i] != ogc_bvh[i] ? 1 : 0;
	std::snprintf(line, sizeof(line), "Offset Geometric Contact's sets: the linear BVH finds the box hash's for every particle (%zu differ)", differ);
	Check(differ == 0, line);
	CheckVelocitySelfCollision(b, true);
	CheckOgcEnergy(b);
	CheckOgcEnergy(b, true);
	CheckOgcEnergy(b, false, true);
	CheckOgcEnergy(b, false, false, true);
	CheckSolve3(b);
	CheckOgcTopology(b);
	CheckField(b, cell);
	b.Release();
	glfwDestroyWindow(window);
	glfwTerminate();
	std::printf(failures ? "%d checks failed\n" : "all checks passed\n", failures);
	return failures ? 1 : 0;
}
