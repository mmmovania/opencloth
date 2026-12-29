// Last modified: 29 December 2026
// demos/bvh_glsl: the GPU self-collision's linear BVH (#40) at work, built in
// GLSL fragment shaders after Karras ("Maximizing parallelism in the
// construction of BVHs, octrees, and k-d trees", HPG 2012). Contact scene 5:
// three cloths, each turned 15 degrees from the one below, fall onto a sphere
// that then spins; GPU XPBD (../common/gpu_xpbd.h) keeps each cloth in
// shape, and the self-collision on the positions
// (../common/gpu_self_collision.h) keeps the layers apart.
//
// The broad phase, which pairs of the cloths' vertices, triangles and edges
// may touch, is the box hash or the linear BVH (H switches):
//   - the BVH's leaves are the primitives' boxes in the order of the Morton
//     codes of their centres (shaders/collision/bvh_keys.frag, the bitonic
//     sort); each internal node finds its span and its split on its own, from
//     the longest common prefixes of the codes (bvh_nodes.frag); the nodes'
//     boxes come from a sparse table of the sorted leaves' boxes
//     (bvh_table.frag, bvh_boxes.frag);
//   - built at each frame's first substep, refitted after (the same tree,
//     new boxes: 15 passes instead of about 120);
//   - each particle walks the tree with the box round its own triangles
//     (collision/self_contacts.glsl with BVH defined).
// B draws one level of the tree (the nodes' boxes, read back), V and Shift+V
// go down and up; the title shows the broad phase, the passes a step and the
// GPU's time for it. The OpenCloth app has the same choice for every GPU
// method ("broad phase" under self-collision, the BVH by default; --gpu-broad-phase hash).
//
// Command line: --hash starts with the box hash; --frames N runs N frames,
// prints the time a step took (the GPU's) and quits.
#include "../common/viewer.h"
#include "../common/gpu_xpbd.h"
#include "../common/gpu_self_collision.h"
#include "../common/gpu_precompile.h"

#include "opencloth/contact_scenes.h"
#include "opencloth/grid_xpbd.h"
#include "opencloth/stepping.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

using namespace opencloth;

namespace {

// the internal nodes 'level' steps below the root, from the BVH's textures
// read back: (left, right, first, last) a node, a child -1 - s for leaf s;
// each node's box two texels (lo, hi)
void LevelBoxes(const gpu_blocks::BoxBvh& bvh, int level, std::vector<Box>& out) {
	out.clear();
	const std::vector<float> nodes = bvh.nodes.Read(4), boxes = bvh.boxes.Read(4);
	std::vector<int> now(1, 0), next;
	for (int depth = 0; depth < level && !now.empty(); depth++) {
		next.clear();
		for (int i : now)
			for (int c = 0; c < 2; c++) {
				const int child = int(nodes[4 * std::size_t(i) + std::size_t(c)]);
				if (child >= 0) next.push_back(child);
			}
		now.swap(next);
	}
	for (int i : now) {
		const std::size_t t = 8 * std::size_t(i);
		Box b;
		b.lo = Vec3(boxes[t], boxes[t + 1], boxes[t + 2]);
		b.hi = Vec3(boxes[t + 4], boxes[t + 5], boxes[t + 6]);
		out.push_back(b);
	}
}

}	// namespace

int main(int argc, char** argv) {
	bool bvh = true;
	int frames = 0;
	for (int i = 1; i < argc; i++) {
		if (!std::strcmp(argv[i], "--hash")) bvh = false;
		if (!std::strcmp(argv[i], "--frames") && i + 1 < argc) frames = std::atoi(argv[i + 1]);
	}

	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: the GPU self-collision's linear BVH (Karras 2012)", argc, argv))
		return 1;
	viewer.ShowNotice();		// compiling shaders, until WarmUpNewPrograms() below

	// contact scene 5 as the OpenCloth app runs it with GPU XPBD: 10 substeps
	// of 2 iterations, the springs softer as in every contact scene
	const ContactScene scene = MakeContactScene(int(ContactSceneKind::Layers));
	Cloth cloth = scene.cloth;
	ParticleData& p = cloth.particles;
	const Real spacing = p.distance(0, 1);
	GridXpbd params;
	params.Init(p, scene.columns - 1, spacing);
	scene.Soften(params.stiffness);
	const int substeps = 10;
	gpu_cloth::GpuCloth gpu;
	gpu.Create(cloth, scene.columns, scene.rows, scene.held, scene.held_start);
	gpu_cloth::GpuSelfCollision self;
	self.Create(gpu, gpu.width, gpu.rows, float(spacing));
	gpu_cloth::GpuXpbd xpbd;
	xpbd.Create(gpu);
	self.broad_phase = 1;
	self.SelectBroadPhase(gpu);		// the BVH's programs too, before the warm-up
	self.broad_phase = bvh ? 1 : 0;

	viewer.SetView(scene.look_at, float(scene.view_distance), float(scene.view_yaw), float(scene.view_pitch));
	gpu_cloth::WarmUpNewPrograms();		// the shaders compiled now, not in the first steps
	viewer.EndNotice();

	GLuint query = 0;
	glGenQueries(1, &query);
	bool query_pending = false, show = true;
	double gpu_ms = 0, total_ms = 0;
	int level = 4, steps = 0;
	std::vector<Box> boxes;
	FixedTimeStep stepper(Real(1) / 60, 5);
	Real time = 0;
	char title[256];
	for (int frame = 0; viewer.NextFrame(); frame++) {
		if (viewer.KeyPressed(GLFW_KEY_H)) self.broad_phase = 1 - self.broad_phase;
		if (viewer.KeyPressed(GLFW_KEY_B)) show = !show;
		if (viewer.KeyPressed(GLFW_KEY_V)) {
			const bool up = glfwGetKey(glfwGetCurrentContext(), GLFW_KEY_LEFT_SHIFT) == GLFW_PRESS;
			level = std::max(0, std::min(20, level + (up ? -1 : 1)));
		}

		// the GPU's time for the last step, read when it is ready
		if (query_pending) {
			GLint ready = 0;
			glGetQueryObjectiv(query, GL_QUERY_RESULT_AVAILABLE, &ready);
			if (ready) {
				GLuint64 ns = 0;
				glGetQueryObjectui64v(query, GL_QUERY_RESULT, &ns);
				gpu_ms = double(ns) * 1e-6;
				total_ms += gpu_ms;
				query_pending = false;
			}
		}
		stepper.AddTime(frames ? 1.0 / 60 : viewer.FrameSeconds());
		while (stepper.TakeStep()) {
			gpu_obstacles::Obstacles o;
			o.ground = true;
			o.ground_y = float(scene.ground.height);
			o.offset = float(scene.offset);
			o.coulomb = true;
			o.friction = float(scene.friction);
			o.ground_friction = float(scene.ground.friction);
			o.sphere = scene.sphere;
			o.sphere_centre = scene.centre;
			o.sphere_radius = float(scene.radius);
			o.sphere_spin = float(scene.SphereSpin(time + stepper.step / 2));
			o.time = float(time);
			const bool timed = !query_pending;
			if (timed) glBeginQuery(GL_TIME_ELAPSED, query);
			const float h = float(stepper.step / substeps);
			self.BeginFrame(gpu, h);
			xpbd.Step(gpu, params, substeps, stepper.step, -1, Vec3(), o, [&self, &gpu, o, h] { self.Substep(gpu, o, h); });
			if (timed) {
				glEndQuery(GL_TIME_ELAPSED);
				query_pending = true;
			}
			time += stepper.step;
			steps++;
		}

		viewer.DrawScene(Ellipsoid(), false);
		// the sphere: three rings
		std::vector<float> lines;
		auto line = [&lines](const Vec3& a, const Vec3& b) {
			lines.insert(lines.end(), { float(a.x), float(a.y), float(a.z), float(b.x), float(b.y), float(b.z) });
		};
		for (int axis = 0; axis < 3; axis++)
			for (int k = 0; k < 48; k++) {
				const Real a0 = Real(2 * 3.14159265358979) * Real(k) / 48, a1 = Real(2 * 3.14159265358979) * Real(k + 1) / 48;
				auto ring = [&](Real a) {
					const Real c = scene.radius * std::cos(a), s = scene.radius * std::sin(a);
					return scene.centre + (axis == 0 ? Vec3(c, s, 0) : axis == 1 ? Vec3(c, 0, s) : Vec3(0, c, s));
				};
				line(ring(a0), ring(a1));
			}
		viewer.DrawLineList(lines, 0.55f, 0.55f, 0.62f);
		gpu.Draw(viewer.ViewProjection(), true, false, false);
		if (show && self.broad_phase == 1 && self.bvh.leaves) {
			LevelBoxes(self.bvh, level, boxes);
			lines.clear();
			for (const Box& b : boxes) {
				const Vec3 c[8] = { Vec3(b.lo.x, b.lo.y, b.lo.z), Vec3(b.hi.x, b.lo.y, b.lo.z), Vec3(b.lo.x, b.hi.y, b.lo.z), Vec3(b.hi.x, b.hi.y, b.lo.z),
				                    Vec3(b.lo.x, b.lo.y, b.hi.z), Vec3(b.hi.x, b.lo.y, b.hi.z), Vec3(b.lo.x, b.hi.y, b.hi.z), Vec3(b.hi.x, b.hi.y, b.hi.z) };
				static const int edges[12][2] = { { 0, 1 }, { 2, 3 }, { 4, 5 }, { 6, 7 }, { 0, 2 }, { 1, 3 }, { 4, 6 }, { 5, 7 }, { 0, 4 }, { 1, 5 }, { 2, 6 }, { 3, 7 } };
				for (const auto& e : edges) line(c[e[0]], c[e[1]]);
			}
			viewer.DrawLineList(lines, 0.3f, 0.9f, 0.5f);
		}
		std::snprintf(title, sizeof(title),
		              "OpenCloth demo: GPU self-collision, %s, %d passes a step, %.2f ms on the GPU (H: hash or BVH; B: its boxes; V, Shift+V: level %d, %zu nodes)",
		              self.broad_phase ? "the linear BVH (Karras 2012)" : "the box hash", self.passes, gpu_ms, level, boxes.size());
		viewer.SetTitle(title);
		if (frames && frame + 1 >= frames) {
			glFinish();
			std::printf("%d frames, %s: %.2f ms a step on the GPU (mean), %d passes a step\n", frames, self.broad_phase ? "linear BVH" : "box hash",
			            total_ms / std::max(1, steps - 1), self.passes);
			break;
		}
	}
	glDeleteQueries(1, &query);
	return 0;
}
