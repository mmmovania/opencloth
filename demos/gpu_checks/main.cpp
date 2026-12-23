// Last modified: 23 December 2026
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
//   4. the self-collision pass of GPU PBD (#76, shaders/pbd/self_collision.frag):
//      contact scene 5's three layers shaken so that they come close and pass
//      through each other, one pass through the hash against
//      opencloth::GridSelfCollision (every triangle) on the CPU
//   5. the funnel of contact scene 4 as a distance field (the unsigned distance
//      to its open surface) in a 3D texture, against SdfCollider on the CPU
//      and against the exact distance to the mesh
// Prints each check and the passes it took, and exits with 1 if any fails.
// Command line: --size N particles for 1 and 2 (default 1323, the layers
// scene's), --cell C metres for 5 (default 0.02).
#include <GL/glew.h>
#include <GLFW/glfw3.h>

#include "../common/gpu_blocks.h"
#include "opencloth/contact_scenes.h"
#include "opencloth/grid_self_collision.h"
#include "opencloth/mesh_collider.h"

#include <algorithm>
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

// 4. the self-collision pass: scene 5's layers (6 cm apart) shaken up and down
// by up to 4 cm at the start, then each particle moved by up to 'motion'
void CheckSelfCollision(gpu_blocks::Blocks& b) {
	const ContactScene scene = MakeContactScene(int(ContactSceneKind::Layers));
	const ParticleData& p = scene.cloth.particles;
	const int n = int(p.size()), w = scene.columns, h = n / w;
	GridSelfCollision self;
	self.columns = scene.columns;
	self.rows = scene.rows;
	self.thickness = Real(0.01);
	self.max_depth = Real(0.03);
	const Real spacing = Real(2.0) / Real(scene.columns - 1), motion = Real(0.03);
	std::mt19937 rng(9);
	std::uniform_real_distribution<float> u(-1, 1);
	std::vector<float> start(4 * std::size_t(n), 0.0f), x(4 * std::size_t(n), 0.0f), prev(4 * std::size_t(n), 0.0f),
	                   pins(4 * std::size_t(n), 0.0f);
	for (int k = 0; k < n; k++) {
		start[4 * std::size_t(k)] = float(p.x[std::size_t(k)]);
		start[4 * std::size_t(k) + 1] = float(p.y[std::size_t(k)]) + 0.04f * u(rng);
		start[4 * std::size_t(k) + 2] = float(p.z[std::size_t(k)]);
		for (int c = 0; c < 3; c++) {
			const float m = c == 1 ? float(motion) : 0.3f * float(motion);
			x[4 * std::size_t(k) + std::size_t(c)] = start[4 * std::size_t(k) + std::size_t(c)] + m * u(rng);
		}
		for (int c = 0; c < 3; c++)		// a substep ago: up to 5 mm off (velocities to 3 m/s)
			prev[4 * std::size_t(k) + std::size_t(c)] = x[4 * std::size_t(k) + std::size_t(c)] + 0.005f * u(rng);
		x[4 * std::size_t(k) + 3] = float(k % 7);		// the pushes out of the obstacles: kept
		prev[4 * std::size_t(k) + 3] = float(k % 5);
		if (k % 97 == 0) pins[4 * std::size_t(k)] = 1;	// a few pinned
	}
	Texture xt, vt, st, pt, out, out_prev;
	xt.Create(w, h, 4, x.data());
	vt.Create(w, h, 4, prev.data());
	out_prev.Create(w, h, 4, nullptr);
	st.Create(w, h, 4, start.data());
	pt.Create(w, h, 4, pins.data());
	out.Create(w, h, 4, nullptr);
	gpu_blocks::SpatialHash hash;
	hash.Create(n);
	const GLuint program = gpu_cloth::Program(gpu_cloth::kPassVertex, gpu_shaders::kPbdSelfCollision);
	const float cell = float(self.Reach(spacing, motion));
	hash.Build(b, st.texture, cell);		// once unmeasured: a shader's first use costs more
	auto t0 = std::chrono::steady_clock::now();
	const int builds = 10;
	int passes = 0;
	for (int r = 0; r < builds; r++) passes = hash.Build(b, st.texture, cell);
	const double build_ms = Ms(t0) / builds;
	glUseProgram(program);
	gpu_blocks::Bind(program, "x_tex", 0, xt.texture);
	gpu_blocks::Bind(program, "prev_tex", 1, vt.texture);
	gpu_blocks::Bind(program, "start_tex", 2, st.texture);
	gpu_blocks::Bind(program, "pin_tex", 3, pt.texture);
	hash.Use(program, 4);
	// two outputs: the positions and the previous positions
	GLuint fb = 0;
	glGenFramebuffers(1, &fb);
	glBindFramebuffer(GL_FRAMEBUFFER, fb);
	glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, out.texture, 0);
	glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, GL_TEXTURE_2D, out_prev.texture, 0);
	const GLenum buffers[2] = { GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1 };
	glDrawBuffers(2, buffers);
	Texture both = out;
	both.framebuffer = fb;
	glUniform1f(glGetUniformLocation(program, "thickness"), float(self.thickness));
	glUniform1f(glGetUniformLocation(program, "max_depth"), float(self.max_depth));
	glUniform1f(glGetUniformLocation(program, "friction"), float(self.friction));
	glUniform2i(glGetUniformLocation(program, "grid"), self.columns, self.rows);
	gpu_blocks::Pass(program, b.vao, both);		// once unmeasured
	t0 = std::chrono::steady_clock::now();
	gpu_blocks::Pass(program, b.vao, both);
	const double pass_ms = Ms(t0);
	glDeleteFramebuffers(1, &fb);
	const std::vector<float> got = out.Read(4), got_prev = out_prev.Read(4);

	std::vector<Vec3> xv(static_cast<std::size_t>(n)), vv(static_cast<std::size_t>(n)), cpu, cpu_prev;
	std::vector<unsigned char> pinned(static_cast<std::size_t>(n));
	for (int k = 0; k < n; k++) {
		xv[std::size_t(k)] = Vec3(x[4 * std::size_t(k)], x[4 * std::size_t(k) + 1], x[4 * std::size_t(k) + 2]);
		vv[std::size_t(k)] = Vec3(prev[4 * std::size_t(k)], prev[4 * std::size_t(k) + 1], prev[4 * std::size_t(k) + 2]);
		pinned[std::size_t(k)] = pins[4 * std::size_t(k)] > 0.5f;
	}
	self.Pass(vv, xv, pinned, cpu, cpu_prev);
	double worst = 0, worst_prev = 0;
	int moved = 0, kept_w = 0, stopped = 0;
	for (int k = 0; k < n; k++) {
		const Vec3 g(got[4 * std::size_t(k)], got[4 * std::size_t(k) + 1], got[4 * std::size_t(k) + 2]);
		worst = std::max(worst, double(Length(g - cpu[std::size_t(k)])));
		if (Length(cpu[std::size_t(k)] - xv[std::size_t(k)]) > 0) moved++;
		const Vec3 gp(got_prev[4 * std::size_t(k)], got_prev[4 * std::size_t(k) + 1], got_prev[4 * std::size_t(k) + 2]);
		worst_prev = std::max(worst_prev, double(Length(gp - cpu_prev[std::size_t(k)])));
		if (Length((cpu[std::size_t(k)] - cpu_prev[std::size_t(k)]) - (xv[std::size_t(k)] - vv[std::size_t(k)])) > 0) stopped++;
		if (got[4 * std::size_t(k) + 3] == x[4 * std::size_t(k) + 3] && got_prev[4 * std::size_t(k) + 3] == prev[4 * std::size_t(k) + 3]) kept_w++;
	}
	char line[240];
	std::snprintf(line, sizeof(line), "self-collision of scene 5's layers (%d particles, %d pushed): GPU as GridSelfCollision to %.2g m (pass %.2f ms; hash %.2f ms, %d passes, %.0f cm cells)",
	              n, moved, worst, pass_ms, build_ms, passes, double(cell) * 100);
	Check(worst < 1e-5 && moved > n / 20, line);
	std::snprintf(line, sizeof(line), "self-collision: the previous positions (%d velocities towards a triangle taken out) as GridSelfCollision to %.2g m",
	              stopped, worst_prev);
	Check(worst_prev < 1e-5 && stopped > 0, line);
	Check(kept_w == n, "self-collision: the pushes out of the obstacles (w) kept");
	glDeleteProgram(program);
	hash.Release();
	for (Texture* t : { &xt, &vt, &st, &pt, &out, &out_prev }) t->Release();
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
	CheckSelfCollision(b);
	CheckField(b, cell);
	b.Release();
	glfwDestroyWindow(window);
	glfwTerminate();
	std::printf(failures ? "%d checks failed\n" : "all checks passed\n", failures);
	return failures ? 1 : 0;
}
