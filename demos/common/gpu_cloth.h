// Last modified: 2 January 2027
// demos/common/gpu_cloth.h: cloth in GLSL fragment shaders, two solvers on the
// same textures. OpenGL 3.3 core, GLEW.
//  - GPU PBD: position-based cloth after Simon Green, "Stupid OpenGL Shader
//    Tricks", NVIDIA, Game Developers Conference 2003, which runs Thomas
//    Jakobsen's Verlet with constraints ("Advanced Character Physics", GDC
//    2001) on the GPU (Step). Demo demos/pbd_glsl (glsl_pbd);
//    CPU version opencloth::JacobiVerlet.
//  - GPU Mass Spring Verlet: mass-spring forces and position Verlet, after the
//    0.1 demo OpenCloth_Verlet_GLSL(GPGPU) (StepSprings). Demo
//    demos/spring_verlet_glsl (glsl_mass_spring_verlet); CPU version
//    opencloth::GridSpringVerlet.
// Both are methods of the OpenCloth app (app/methods/gpu_verlet_method.cpp);
// the web app has the same in web/app/gpu_method.js.
//
// The particles live in float textures, one texel per particle (particle
// j * side + i at texel (i, j)). Every pass draws one full-screen triangle into
// a framebuffer whose fragment shader computes one texel of the result
// (ping-pong between textures):
//   1. integrate: Verlet, x' = x + damping (x - x_prev) + g h^2
//   2. constraints, 'iterations' passes: each particle moves towards the rest
//      lengths of its structural, shear and bending neighbours, from the
//      positions of the last pass (Jacobi), and towards the mouse; then the
//      obstacles push it out (collision/obstacles.glsl: the ground, the
//      ellipsoid; in a contact scene the spinning sphere or the funnel),
//      w adding up the pushes; in a contact scene a friction pass after them
//   3. normals from the neighbours' positions
//   4. Draw(): the vertex shader reads each vertex from the textures
// The parameters are opencloth::JacobiVerlet's, which computes the same on
// the CPU. The mass-spring solver replaces passes 1 and 2 with
//   1. forces and Verlet (mass_spring/verlet.frag): each particle sums the forces
//      of its 12 springs from the positions and velocities (x - x_prev) / h of
//      the last step and moves to 2 x - x_prev + f / m h^2, writing the new
//      positions and the old ones (two render targets)
//   2. strain limiting and contact (mass_spring/strain_limit.frag), one pass
//      writing both the positions and the previous positions
// The passes' fragment shaders are in shaders/ (pbd/, mass_spring/,
// common/normals.frag), the same files as the web app's, through gpu_shaders.h
// (tools/embed_shaders.py); here are only the full-screen triangle and the
// cloth's drawing, which the web app does with three.js.
#pragma once

#include <GL/glew.h>

#include "opencloth/cloth.h"
#include "opencloth/colliders.h"
#include "opencloth/grid_spring_verlet.h"
#include "opencloth/jacobi_verlet.h"
#include "opencloth/profile.h"

#include "gpu_obstacles.h"
#include "gpu_shaders.h"

#include <algorithm>
#include <array>
#include <cstdio>
#include <functional>
#include <initializer_list>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace gpu_cloth {

using namespace opencloth;

// ---------------------------------------------------------------- the shaders (drawing)
// a triangle that covers the framebuffer, from gl_VertexID alone
const char* kPassVertex = R"(#version 330 core
void main() { gl_Position = vec4(vec2((gl_VertexID << 1) & 2, gl_VertexID & 2) * 2.0 - 1.0, 0.0, 1.0); })";






// 4. drawing: vertex gl_VertexID is particle j * columns + i, at texel (i, j)
const char* kClothVertex = R"(#version 330 core
uniform sampler2D x_tex, normal_tex;
uniform int columns, rows;		// rows: a layer's (contact scene 5's three layers one above the other)
uniform mat4 mvp;
out vec3 normal;
flat out int layer;
void main() {
	ivec2 c = ivec2(gl_VertexID % columns, gl_VertexID / columns);
	normal = texelFetch(normal_tex, c, 0).xyz;
	layer = c.y / rows;
	gl_Position = mvp * vec4(texelFetch(x_tex, c, 0).xyz, 1.0);
})";
// lit from above and in front, both sides (a cloth has no inside)
const char* kClothFragment = R"(#version 330 core
uniform vec3 color;
uniform bool lit;
uniform int layers;
in vec3 normal;
flat in int layer;
out vec4 frag;
// several layers each their own colour, as the CPU methods' (ClothMethod::Render), so that one through another shows
const vec3 kShades[3] = vec3[3](vec3(0.86, 0.32, 0.3), vec3(0.3, 0.55, 0.86), vec3(0.93, 0.72, 0.25));
void main() {
	float diffuse = lit ? abs(dot(normalize(normal), normalize(vec3(0.3, 1.0, 0.6)))) : 1.0;
	vec3 base = lit && layers > 1 ? kShades[layer % 3] : color;
	frag = vec4(base * (lit ? 0.35 + 0.65 * diffuse : 1.0), 1.0);
})";

// compiled programs kept in memory, by their source (gpu_precompile.h fills
// it ahead of time): Program() then loads a program's binary rather than
// compiling it, when the driver can (ARB_get_program_binary)
struct ProgramBinary { GLenum format = 0; std::vector<char> bytes; };
inline std::map<std::string, ProgramBinary>& ProgramBinaries() {
	static std::map<std::string, ProgramBinary> binaries;
	return binaries;
}
inline std::string ProgramKey(const char* vertex, const char* fragment) { return std::string(vertex) + '\0' + fragment; }
inline bool CanKeepBinaries() { return GLEW_ARB_get_program_binary || GLEW_VERSION_4_1; }
// each program's name for the Statistics panel: its fragment shader's file
// under shaders/ ("imex/forces"), from the first comment of its source
inline std::map<GLuint, std::string>& ProgramNames() {
	static std::map<GLuint, std::string> names;
	return names;
}
inline std::string ShaderName(const char* fragment) {
	const std::string s = fragment;
	const std::size_t a = s.find("shaders/"), b = a == std::string::npos ? a : s.find(".frag", a);
	return b == std::string::npos ? std::string("pass") : s.substr(a + 8, b - a - 8);
}

// The GPU passes' times for the Statistics panel (opencloth/profile.h's
// rows): while on, a timestamp query before a frame's first pass and after
// each pass (glQueryCounter, so the GPU methods' own GL_TIME_ELAPSED query
// round a step still works), each pass's time the difference from the one
// before, summed under its program's name; FrameEnd() reads them (waiting for
// the GPU: only while the panel shows them) into opencloth::profile
struct GpuProfiler {
	bool enabled = false;
	std::vector<GLuint> pool;					// the queries, reused
	std::vector<std::pair<GLuint, GLuint>> marks;	// (program, query) this frame; the first a start mark
	static GpuProfiler& Get() { static GpuProfiler p; return p; }
	GLuint Query(std::size_t k) {
		while (pool.size() <= k) {
			GLuint q = 0;
			glGenQueries(1, &q);
			pool.push_back(q);
		}
		return pool[k];
	}
	void Mark(GLuint program) {
		if (!enabled) return;
		if (marks.empty()) {		// the frame's start
			const GLuint q = Query(0);
			glQueryCounter(q, GL_TIMESTAMP);
			marks.push_back({ 0, q });
		}
		const GLuint q = Query(marks.size());
		glQueryCounter(q, GL_TIMESTAMP);
		marks.push_back({ program, q });
	}
	void FrameEnd() {
		if (marks.size() > 1) {
			GLuint64 last = 0;
			glGetQueryObjectui64v(marks[0].second, GL_QUERY_RESULT, &last);
			for (std::size_t k = 1; k < marks.size(); k++) {
				GLuint64 t = 0;
				glGetQueryObjectui64v(marks[k].second, GL_QUERY_RESULT, &t);
				const auto found = ProgramNames().find(marks[k].first);
				opencloth::profile::Add(found == ProgramNames().end() ? "pass" : found->second.c_str(), double(t - last) * 1e-6);
				last = t;
			}
		}
		marks.clear();
	}
};

// the programs made since gpu_precompile.h's WarmUpNewPrograms() last drew them
inline std::vector<GLuint>& NewPrograms() {
	static std::vector<GLuint> programs;
	return programs;
}

// a shader's source with '#define <name>' after its "#version" line
inline std::string WithDefine(const char* source, const char* name) {
	std::string s = source;
	s.insert(s.find('\n') + 1, std::string("#define ") + name + "\n");
	return s;
}

// a program from its vertex and fragment shaders; 'retrievable' asks the
// driver to keep its binary (gpu_precompile.h); the link is not waited for
// with 'wait' false
inline GLuint Program(const char* vertex, const char* fragment, bool retrievable = false, bool wait = true) {
	if (!retrievable && CanKeepBinaries()) {
		const auto found = ProgramBinaries().find(ProgramKey(vertex, fragment));
		if (found != ProgramBinaries().end()) {
			GLuint p = glCreateProgram();
			glProgramBinary(p, found->second.format, found->second.bytes.data(), GLsizei(found->second.bytes.size()));
			GLint ok = 0;
			glGetProgramiv(p, GL_LINK_STATUS, &ok);
			if (ok) { NewPrograms().push_back(p); ProgramNames()[p] = ShaderName(fragment); return p; }
			glDeleteProgram(p);		// the driver changed: compiled as usual
			ProgramBinaries().erase(found);
		}
	}
	auto compile = [wait](GLenum type, const char* source) {
		GLuint s = glCreateShader(type);
		glShaderSource(s, 1, &source, nullptr);
		glCompileShader(s);
		if (!wait) return s;
		GLint ok = 0;
		glGetShaderiv(s, GL_COMPILE_STATUS, &ok);
		if (!ok) {
			char log[2048];
			glGetShaderInfoLog(s, sizeof(log), nullptr, log);
			std::fprintf(stderr, "shader error:\n%s\n", log);
		}
		return s;
	};
	GLuint p = glCreateProgram();
	const GLuint vs = compile(GL_VERTEX_SHADER, vertex), fs = compile(GL_FRAGMENT_SHADER, fragment);
	glAttachShader(p, vs);
	glAttachShader(p, fs);
	if (retrievable && CanKeepBinaries()) glProgramParameteri(p, GL_PROGRAM_BINARY_RETRIEVABLE_HINT, GL_TRUE);
	glLinkProgram(p);
	if (wait) {		// (a link error, such as a function declared and never defined, said nothing before)
		GLint linked = 0;
		glGetProgramiv(p, GL_LINK_STATUS, &linked);
		if (!linked) {
			char log[2048];
			glGetProgramInfoLog(p, sizeof(log), nullptr, log);
			std::fprintf(stderr, "link error (%s):\n%s\n", ShaderName(fragment).c_str(), log);
		}
	}
	glDetachShader(p, vs);
	glDetachShader(p, fs);
	glDeleteShader(vs);		// deleted once the program no longer needs them
	glDeleteShader(fs);
	if (!retrievable) NewPrograms().push_back(p);
	ProgramNames()[p] = ShaderName(fragment);
	return p;
}

// the self-contacts inside a solver (#96, OGC's contact model; gpu_self_collision.h's
// EnergyBegin, EnergyBind or ConstraintBind, EnergyEnd): VBD and AVBD take them
// as an energy (gpu_vbd.h), XPBD as constraints (gpu_xpbd.h). 'begin' fills the
// lists from where the particles would go (y), 'bind' gives a pass's program
// (in use) the lists on texture unit 'unit' (and XPBD's bounds on the next) and
// the uniforms, 'end' keeps the positions within the bounds and finds the next
struct SelfInSolver {
	std::function<void(GLuint y)> begin;
	std::function<void(GLuint program, int unit)> bind;
	std::function<void()> end;
};

// a w x h texture of float RGBA texels, with a framebuffer to draw into it
struct Target {
	GLuint texture = 0, framebuffer = 0;
	void Create(int w, int h, const float* data) {
		glGenTextures(1, &texture);
		glBindTexture(GL_TEXTURE_2D, texture);
		glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA32F, w, h, 0, GL_RGBA, GL_FLOAT, data);
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
		glGenFramebuffers(1, &framebuffer);
		glBindFramebuffer(GL_FRAMEBUFFER, framebuffer);
		glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, texture, 0);
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
	}
};

// what a solver's Step calls at the start and the end of each substep s
// (after its strain limiting), if given: the force-based methods'
// self-collision (gpu_self_collision.h, velocity mode)
struct SubstepHooks {
	std::function<void(int s)> begin, end;
};

// ---------------------------------------------------------------- the GPU solver
// the parameters are JacobiVerlet's, so the CPU and the GPU run the same
// Index lists (#81, shaders/common/lists.glsl), for the GPU methods beyond
// the grid: one list per particle, of vec4 items (an index, three numbers);
// 'heads' at each particle's texel (first item, item count), 'items' every
// list one after another, item k at (k % kItemsWidth, k / kItemsWidth).
static const int kItemsWidth = 256;
struct IndexLists {
	Target heads, items;
	int count = 0;		// all the items
	void Create(int width, int height, const std::vector<std::vector<std::array<float, 4>>>& lists) {
		std::vector<float> h(4 * std::size_t(width) * std::size_t(height), 0.0f), it;
		for (std::size_t i = 0; i < lists.size() && i < std::size_t(width) * std::size_t(height); i++) {
			h[4 * i] = float(it.size() / 4);
			h[4 * i + 1] = float(lists[i].size());
			for (const std::array<float, 4>& v : lists[i]) it.insert(it.end(), v.begin(), v.end());
		}
		count = int(it.size() / 4);
		const int rows = std::max(1, (count + kItemsWidth - 1) / kItemsWidth);
		it.resize(4 * std::size_t(kItemsWidth) * std::size_t(rows), 0.0f);
		heads.Create(width, height, h.data());
		items.Create(kItemsWidth, rows, it.data());
	}
	void Release() {
		for (Target* t : { &heads, &items }) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
			*t = Target();
		}
		count = 0;
	}
};

struct GpuCloth {
	// the textures: 'width' particles a row (the grid's columns), 'height'
	// rows; each layer of the cloth 'rows' of them (contact scene 5's three
	// cloths one above the other; one layer otherwise, height = rows). A body
	// that is not a grid (#81: CreateBody()) fills its texels row by row, the
	// last row padded with pinned texels of mass 0.
	int width = 0, height = 0, rows = 0;
	Target prev, cur, spare, spare2, normals, pins, held;
	GLuint integrate = 0, constraints = 0, friction = 0, normal = 0, vao = 0;
	GLuint spring_verlet = 0, strain_limit = 0, two_targets = 0;	// the mass-spring solver
	GLuint draw = 0, elements[2] = { 0, 0 };	// drawing: the program, the triangles and the edges
	IndexLists surface;			// a body's (CreateBody()): each particle's surface triangles, for its normals
	GLuint mesh_normal = 0;
	GLsizei num_triangle_indices = 0, num_edge_indices = 0;

	// ---- the OpenGL state the passes set, so that a pass sets only what
	// changed (as three.js does for the web app): a uniform's location looked
	// up once per program and name (the name a string literal: its address
	// is the key), a sampler's texture unit set once, and the program, the
	// framebuffer, the viewport and each unit's texture remembered. Forget()
	// whenever other code may have used OpenGL: each step starts with it.
	struct UniformEntry { GLint location = -1; GLint unit = -1; };
	struct UniformKey {
		bool operator()(const std::pair<GLuint, const void*>& a, const std::pair<GLuint, const void*>& b) const {
			return a.first != b.first ? a.first < b.first : std::less<const void*>()(a.second, b.second);
		}
	};
	std::map<std::pair<GLuint, const void*>, UniformEntry, UniformKey> uniforms_;
	static const GLuint kUnknown = ~GLuint(0);
	GLuint bound_program_ = kUnknown, bound_framebuffer_ = kUnknown, bound_vao_ = kUnknown, bound_textures_[16] = {};
	int viewport_[2] = { -1, -1 };

	// the cloth's grids of 'columns' x 'rows_per_layer' particles (one after
	// another); 'held' (a contact scene's held particles) start at 'held_start'
	// and move as collision/held.glsl says
	void Create(const Cloth& cloth, int columns, int rows_per_layer, const std::vector<std::uint32_t>& held_ids = {},
	            const std::vector<Vec3>& held_start = {}) {
		const ParticleData& p = cloth.particles;
		width = columns;
		height = (int(p.size()) + columns - 1) / columns;
		rows = rows_per_layer > 0 ? rows_per_layer : height;
		const std::size_t texels = std::size_t(width) * std::size_t(height);
		std::vector<float> x(4 * texels, 0.0f), pinned(4 * texels, 0.0f), starts(4 * texels, 0.0f);
		for (std::size_t i = p.size(); i < texels; i++) pinned[4 * i] = 1.0f;		// the padding: pinned, mass 0
		for (std::size_t i = 0; i < p.size(); i++) {
			x[4 * i] = float(p.x[i]); x[4 * i + 1] = float(p.y[i]); x[4 * i + 2] = float(p.z[i]);
			pinned[4 * i] = p.inv_mass[i] == 0 ? 1.0f : 0.0f;
			pinned[4 * i + 1] = float(p.mass[i]);
		}
		for (std::size_t k = 0; k < held_ids.size(); k++) {
			float* t = &starts[4 * std::size_t(held_ids[k])];
			t[0] = float(held_start[k].x); t[1] = float(held_start[k].y); t[2] = float(held_start[k].z); t[3] = 1;
		}
		prev.Create(width, height, x.data());
		cur.Create(width, height, x.data());
		spare.Create(width, height, x.data());
		spare2.Create(width, height, x.data());
		normals.Create(width, height, nullptr);
		pins.Create(width, height, pinned.data());
		held.Create(width, height, starts.data());
		integrate = Program(kPassVertex, gpu_shaders::kPbdIntegrate);
		constraints = Program(kPassVertex, gpu_shaders::kPbdConstraints);
		friction = Program(kPassVertex, gpu_shaders::kPbdFriction);
		normal = Program(kPassVertex, gpu_shaders::kCommonNormals);
		spring_verlet = Program(kPassVertex, gpu_shaders::kMassSpringVerlet);
		strain_limit = Program(kPassVertex, gpu_shaders::kMassSpringStrainLimit);
		glGenFramebuffers(1, &two_targets);
		glGenVertexArrays(1, &vao);
		// drawing: the vertex shader reads vertex i from texel (i % width, i / width)
		draw = Program(kClothVertex, kClothFragment);
		glGenBuffers(2, elements);
		glBindVertexArray(vao);
		glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, elements[0]);
		glBufferData(GL_ELEMENT_ARRAY_BUFFER, GLsizeiptr(cloth.triangles.size() * 4), cloth.triangles.data(), GL_STATIC_DRAW);
		glBindVertexArray(0);
		glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, elements[1]);
		glBufferData(GL_ELEMENT_ARRAY_BUFFER, GLsizeiptr(cloth.edges.size() * 4), cloth.edges.data(), GL_STATIC_DRAW);
		num_triangle_indices = GLsizei(cloth.triangles.size());
		num_edge_indices = GLsizei(cloth.edges.size());
	}

	// a body that is not a grid (#81: the soft body), 'columns' particles a
	// texel row; its normals from its surface triangles (common/mesh_normals.frag)
	void CreateBody(const Cloth& cloth, int columns) {
		Create(cloth, columns, 0);
		std::vector<std::vector<std::array<float, 4>>> lists(cloth.particles.size());
		for (std::size_t t = 0; t + 2 < cloth.triangles.size(); t += 3)
			for (int k = 0; k < 3; k++)
				lists[cloth.triangles[t + std::size_t(k)]].push_back(
				    { float(cloth.triangles[t + std::size_t((k + 1) % 3)]), float(cloth.triangles[t + std::size_t((k + 2) % 3)]), 0.0f, 0.0f });
		surface.Create(width, height, lists);
		mesh_normal = Program(kPassVertex, gpu_shaders::kCommonMeshNormals);
	}

	// deletes the textures, framebuffers, programs and buffers
	void Release() {
		if (mesh_normal) {
			surface.Release();
			glDeleteProgram(mesh_normal);
		}
		for (Target* t : { &prev, &cur, &spare, &spare2, &normals, &pins, &held }) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
			*t = Target();
		}
		for (GLuint p : { integrate, constraints, constraints_self, friction, normal, draw, spring_verlet, spring_verlet_self, strain_limit })
			glDeleteProgram(p);
		glDeleteFramebuffers(1, &two_targets);
		glDeleteBuffers(2, elements);
		glDeleteVertexArrays(1, &vao);
		*this = GpuCloth();
	}

	// what the passes remember of the OpenGL state, forgotten (other code used OpenGL)
	void Forget() {
		bound_program_ = bound_framebuffer_ = bound_vao_ = kUnknown;
		for (GLuint& t : bound_textures_) t = kUnknown;
		viewport_[0] = viewport_[1] = -1;
	}
	void Use(GLuint program) {
		if (bound_program_ != program) { glUseProgram(program); bound_program_ = program; }
	}
	void BindFramebuffer(GLuint framebuffer) {
		if (bound_framebuffer_ != framebuffer) { glBindFramebuffer(GL_FRAMEBUFFER, framebuffer); bound_framebuffer_ = framebuffer; }
	}

	// draws the cloth from the textures: the lit surface, the edges over it and
	// the particles, with mvp = projection * view (column major)
	void Draw(const float* mvp, bool surface, bool edges, bool points) const {
		glUseProgram(draw);
		glUniformMatrix4fv(glGetUniformLocation(draw, "mvp"), 1, GL_FALSE, mvp);
		glUniform1i(glGetUniformLocation(draw, "columns"), width);
		glUniform1i(glGetUniformLocation(draw, "rows"), rows);
		glUniform1i(glGetUniformLocation(draw, "layers"), rows > 0 ? height / rows : 1);
		glActiveTexture(GL_TEXTURE0);
		glBindTexture(GL_TEXTURE_2D, cur.texture);
		glUniform1i(glGetUniformLocation(draw, "x_tex"), 0);
		glActiveTexture(GL_TEXTURE1);
		glBindTexture(GL_TEXTURE_2D, normals.texture);
		glUniform1i(glGetUniformLocation(draw, "normal_tex"), 1);
		glBindVertexArray(vao);
		const GLint lit = glGetUniformLocation(draw, "lit"), color = glGetUniformLocation(draw, "color");
		if (surface) {
			glEnable(GL_POLYGON_OFFSET_FILL);		// the edges are drawn over the surface
			glPolygonOffset(1, 1);
			glUniform1i(lit, 1);
			glUniform3f(color, 0.85f, 0.45f, 0.25f);
			glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, elements[0]);
			glDrawElements(GL_TRIANGLES, num_triangle_indices, GL_UNSIGNED_INT, nullptr);
			glDisable(GL_POLYGON_OFFSET_FILL);
		}
		glUniform1i(lit, 0);
		if (edges) {
			glUniform3f(color, 0.15f, 0.15f, 0.2f);
			glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, elements[1]);
			glDrawElements(GL_LINES, num_edge_indices, GL_UNSIGNED_INT, nullptr);
		}
		if (points) {
			glPointSize(4.0f);
			glUniform3f(color, 1, 1, 1);
			glDrawArrays(GL_POINTS, 0, width * height);
		}
		glBindVertexArray(0);
		glActiveTexture(GL_TEXTURE0);
	}

	// one particle's position, read back from the current texture
	Vec3 Position(int i) const {
		float x[4];
		glBindFramebuffer(GL_FRAMEBUFFER, cur.framebuffer);
		glReadPixels(i % width, i / width, 1, 1, GL_RGBA, GL_FLOAT, x);
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		return Vec3(x[0], x[1], x[2]);
	}

	// draws the full-screen triangle with 'program' into 'target', reading the textures given
	void Pass(GLuint program, const Target& target, std::initializer_list<std::pair<const char*, GLuint>> textures) {
		BindFramebuffer(target.framebuffer);
		FullScreen(program, textures);
	}
	// the same into two textures at once (outputs 0 and 1)
	void Pass2(GLuint program, const Target& a, const Target& b, std::initializer_list<std::pair<const char*, GLuint>> textures) {
		PassN(program, { &a, &b }, textures);
	}
	// into up to four textures at once (outputs 0, 1, ...), of tw x th texels (0: the cloth's width x height)
	void PassN(GLuint program, std::initializer_list<const Target*> targets,
	           std::initializer_list<std::pair<const char*, GLuint>> textures, int tw = 0, int th = 0) {
		BindFramebuffer(two_targets);
		GLenum buffers[4];
		int k = 0;
		for (const Target* t : targets) {
			glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + k), GL_TEXTURE_2D, t->texture, 0);
			buffers[k] = GLenum(GL_COLOR_ATTACHMENT0 + k);
			k++;
		}
		for (int unused = k; unused < 4; unused++)		// what an earlier pass attached
			glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + unused), GL_TEXTURE_2D, 0, 0);
		glDrawBuffers(k, buffers);
		FullScreen(program, textures, tw, th);
	}
	// into a framebuffer of its own with 'outputs' (up to 8) textures attached
	// (set up once: no attaching every pass), tw x th texels
	void PassTo(GLuint framebuffer, int outputs, GLuint program, std::initializer_list<std::pair<const char*, GLuint>> textures,
	            int tw = 0, int th = 0) {
		static const GLenum buffers[8] = { GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1, GL_COLOR_ATTACHMENT2, GL_COLOR_ATTACHMENT3,
		                                   GL_COLOR_ATTACHMENT4, GL_COLOR_ATTACHMENT5, GL_COLOR_ATTACHMENT6, GL_COLOR_ATTACHMENT7 };
		BindFramebuffer(framebuffer);
		glDrawBuffers(outputs, buffers);
		FullScreen(program, textures, tw, th);
	}
	// a uniform's location, looked up once per program and name ('name' a
	// string literal)
	GLint Uniform(GLuint program, const char* name) { return Entry(program, name).location; }
	UniformEntry& Entry(GLuint program, const char* name) {
		UniformEntry& e = uniforms_[std::make_pair(program, static_cast<const void*>(name))];
		if (e.location == -1 && e.unit == -1) {
			e.location = glGetUniformLocation(program, name);
			e.unit = -2;		// looked up; no unit set yet
		}
		return e;
	}
	// the full-screen triangle with 'program', texture k of 'textures' on unit
	// k; only what changed since the last pass is set
	void FullScreen(GLuint program, std::initializer_list<std::pair<const char*, GLuint>> textures, int tw = 0, int th = 0) {
		const int w = tw ? tw : width, h = th ? th : height;
		if (viewport_[0] != w || viewport_[1] != h) { glViewport(0, 0, w, h); viewport_[0] = w; viewport_[1] = h; }
		Use(program);
		int unit = 0;
		for (const auto& t : textures) {
			if (bound_textures_[unit] != t.second) {
				glActiveTexture(GLenum(GL_TEXTURE0 + unit));
				glBindTexture(GL_TEXTURE_2D, t.second);
				bound_textures_[unit] = t.second;
			}
			UniformEntry& e = Entry(program, t.first);
			if (e.unit != unit) { glUniform1i(e.location, unit); e.unit = unit; }
			unit++;
		}
		if (bound_vao_ != vao) { glBindVertexArray(vao); bound_vao_ = vao; }
		glDrawArrays(GL_TRIANGLES, 0, 3);
		GpuProfiler::Get().Mark(program);		// (the Statistics panel's, while it shows the passes)
	}

	// one step with the obstacles 'o' (gpu_obstacles.h; the 0.1 demos':
	// Obstacles::Ellipsoid(e)); in a contact scene (o.coulomb) a friction pass
	// (pbd/friction.frag) after the constraint passes of each substep; before
	// it 'self' if given (the self-collision, gpu_self_collision.h), as the
	// CPU's position-based methods run their collision pass after the solver
	// With 'in_solver' (#96, OGC's contact model) the constraint passes are
	// compiled with SELF_CONTACTS: OGC's contacts as hard constraints in each,
	// as GPU XPBD's (begin after the prediction, bind before the passes, the
	// lists and bounds on unit 13, end after them: the bounds), instead of 'self'
	GLuint constraints_self = 0;
	void Step(const JacobiVerlet& j, int substeps, Real dt, int drag, const Vec3& target, const gpu_obstacles::Obstacles& o,
	          const std::function<void()>& self = nullptr, const SelfInSolver* in_solver = nullptr) {
		glDisable(GL_DEPTH_TEST);
		if (in_solver && !constraints_self)
			constraints_self = Program(kPassVertex, WithDefine(gpu_shaders::kPbdConstraints, "SELF_CONTACTS").c_str());
		const GLuint constraints = in_solver ? constraints_self : this->constraints;		// this step's
		Forget();		// the drawing and the panel used OpenGL since the last step (and making a program)
		const float h = float(dt / substeps);
		const int ti = drag < 0 ? -1 : drag % width, tj = drag < 0 ? -1 : drag / width;
		auto loc = [this](GLuint p, const char* name) { return Uniform(p, name); };
		Use(integrate);
		glUniform3f(loc(integrate, "gravity"), float(j.gravity.x), float(j.gravity.y), float(j.gravity.z));
		glUniform1f(loc(integrate, "damping"), float(j.damping));
		glUniform1f(loc(integrate, "h"), h);
		glUniform2i(loc(integrate, "drag_texel"), ti, tj);
		glUniform3f(loc(integrate, "drag_target"), float(target.x), float(target.y), float(target.z));
		o.Set(integrate, loc);
		const GLint held_time = loc(integrate, "held_time");
		Use(constraints);
		glUniform2i(loc(constraints, "grid"), width, rows);
		glUniform3f(loc(constraints, "rest"), float(j.rest()[0]), float(j.rest()[1]), float(j.rest()[2]));
		glUniform3f(loc(constraints, "stiffness"), float(j.stiffness[0]), float(j.stiffness[1]), float(j.stiffness[2]));
		glUniform3f(loc(constraints, "enabled"), j.enabled[0] ? 1.0f : 0.0f, j.enabled[1] ? 1.0f : 0.0f, j.enabled[2] ? 1.0f : 0.0f);
		glUniform1f(loc(constraints, "relaxation"), float(j.relaxation));
		glUniform1f(loc(constraints, "mouse_stiffness"), float(j.mouse_stiffness));
		glUniform2i(loc(constraints, "drag_texel"), ti, tj);
		glUniform3f(loc(constraints, "drag_target"), float(target.x), float(target.y), float(target.z));
		o.Set(constraints, loc);
		const bool rub = o.coulomb && o.friction > 0;
		if (rub) {
			Use(friction);
			o.Set(friction, loc);
			glUniform1f(loc(friction, "h"), h);
			glUniform1f(loc(friction, "slack"), 1e-4f + 0.05f * o.offset);
		}

		for (int s = 0; s < substeps; s++) {
			// 1. integrate into the spare texture; the current one becomes the
			// previous; the held particles where they are at the substep's end
			Use(integrate);
			glUniform1f(held_time, o.time + float(s + 1) * h);
			Pass(integrate, spare, { { "x_tex", cur.texture }, { "prev_tex", prev.texture }, { "pin_tex", pins.texture }, { "held_tex", held.texture } });
			std::swap(prev, cur);		// prev = the positions before this substep
			std::swap(cur, spare);		// cur = the integrated ones
			if (in_solver) {		// the self-contacts' pairs, within reach of the prediction
				in_solver->begin(cur.texture);
				Use(constraints);
				in_solver->bind(constraints, 13);		// the lists and bounds on units the pass leaves
			}
			// 2. the constraint passes, ping-pong between the current and the spare texture
			for (int k = 0; k < j.iterations; k++) {
				Pass(constraints, spare, { { "x_tex", cur.texture }, { "pin_tex", pins.texture }, { "start_tex", prev.texture } });
				std::swap(cur, spare);
			}
			if (in_solver)
				in_solver->end();		// the bounds
			else if (self)
				self();
			if (rub) {
				Pass(friction, spare, { { "x_tex", cur.texture }, { "prev_tex", prev.texture }, { "pin_tex", pins.texture } });
				std::swap(cur, spare);
			}
		}
		Normals();
	}

	// one step of the mass-spring solver (opencloth::GridSpringVerlet's
	// parameters), with the obstacles 'o' and their friction; with
	// 'in_solver' (#96, OGC's contact model) verlet.frag compiled with
	// SELF_CONTACTS: the forces with the self-contacts, capped for the
	// explicit step (begin at each substep's start, bind before the pass,
	// the lists on unit 14, end after the strain limit: the bounds)
	GLuint spring_verlet_self = 0;
	void StepSprings(const GridSpringVerlet& g, int substeps, Real dt, int drag, const Vec3& target, const gpu_obstacles::Obstacles& o,
	                 const SubstepHooks* hooks = nullptr, const SelfInSolver* in_solver = nullptr) {
		glDisable(GL_DEPTH_TEST);
		if (in_solver && !spring_verlet_self)
			spring_verlet_self = Program(kPassVertex, WithDefine(gpu_shaders::kMassSpringVerlet, "SELF_CONTACTS").c_str());
		Forget();		// the drawing and the panel used OpenGL since the last step (and making a program)
		const float h = float(dt / substeps);
		const int ti = drag < 0 ? -1 : drag % width, tj = drag < 0 ? -1 : drag / width;
		auto loc = [this](GLuint p, const char* name) { return Uniform(p, name); };
		const GLuint v = in_solver ? spring_verlet_self : spring_verlet, l = strain_limit;
		Use(v);
		glUniform2i(loc(v, "grid"), width, rows);
		glUniform3f(loc(v, "rest"), float(g.rest()[0]), float(g.rest()[1]), float(g.rest()[2]));
		glUniform3f(loc(v, "ks"), float(g.ks(0)), float(g.ks(1)), float(g.ks(2)));
		glUniform3f(loc(v, "kd"), float(g.kd(0)), float(g.kd(1)), float(g.kd(2)));
		glUniform3f(loc(v, "gravity"), float(g.forces.gravity.x), float(g.forces.gravity.y), float(g.forces.gravity.z));
		glUniform1f(loc(v, "damping"), float(g.forces.damping));
		glUniform1f(loc(v, "h"), h);
		glUniform3f(loc(v, "mouse"), float(g.mouse.ks), float(g.mouse.kd), float(g.mouse.max_force));
		glUniform2i(loc(v, "drag_texel"), ti, tj);
		glUniform3f(loc(v, "drag_target"), float(target.x), float(target.y), float(target.z));
		o.Set(v, loc);
		const GLint held_time = loc(v, "held_time");
		Use(l);
		glUniform2i(loc(l, "grid"), width, rows);
		glUniform3f(loc(l, "rest"), float(g.rest()[0]), float(g.rest()[1]), float(g.rest()[2]));
		glUniform1f(loc(l, "max_stretch"), g.strain_limit ? float(g.max_stretch) : 0.0f);
		glUniform1f(loc(l, "h"), h);
		o.Set(l, loc);

		for (int s = 0; s < substeps; s++) {
			if (hooks && hooks->begin) hooks->begin(s);
			if (in_solver) in_solver->begin(cur.texture);		// the self-contacts' pairs ahead (the velocity from prev)
			// 1. forces and Verlet into the spare textures: the new positions, and
			// the current ones as the previous; the held particles where they are
			// at the substep's end
			Use(v);
			glUniform1f(held_time, o.time + float(s + 1) * h);
			if (in_solver) in_solver->bind(v, 14);		// the lists, past the pass's textures
			Pass2(v, spare, spare2, { { "x_tex", cur.texture }, { "prev_tex", prev.texture }, { "pin_tex", pins.texture }, { "held_tex", held.texture } });
			std::swap(cur, spare);
			std::swap(prev, spare2);
			// 2. strain limiting and contact: both the positions and the previous ones
			Pass2(l, spare, spare2, { { "x_tex", cur.texture }, { "prev_tex", prev.texture }, { "pin_tex", pins.texture } });
			std::swap(cur, spare);
			std::swap(prev, spare2);
			if (hooks && hooks->end) hooks->end(s);
			if (in_solver) in_solver->end();		// the bounds
		}
		Normals();
	}

	// 3. the normals for drawing
	void Normals() {
		auto loc = [this](GLuint p, const char* name) { return Uniform(p, name); };
		if (mesh_normal) {		// a body: from its surface triangles
			Use(mesh_normal);
			glUniform2i(loc(mesh_normal, "grid"), width, height);
			Pass(mesh_normal, normals, { { "x_tex", cur.texture }, { "heads_tex", surface.heads.texture }, { "items_tex", surface.items.texture } });
			BindFramebuffer(0);
			return;
		}
		Use(normal);
		glUniform2i(loc(normal, "grid"), width, rows);
		Pass(normal, normals, { { "x_tex", cur.texture } });
		BindFramebuffer(0);
	}

	// ---- #98's --debug-steps: for the first DebugSteps() substeps, the
	// methods that call DebugLine print each stage's numbers (GPU IMEX with
	// OGC's contacts: the solve, the integration, the bounds, the limit), to
	// compare a GPU that misbehaves with one that does not
	static int& DebugSteps() { static int n = 0; return n; }
	static float& DebugAt() { static float t = 0; return t; }		// from this scene time on (s; --debug-at)
	// true during a substep that prints (the method sets it; shared stages such
	// as the self-contacts' ImplicitEnd print their part only then)
	static bool& DebugNow() { static bool now = false; return now; }
	// a target's texels back on the CPU (RGBA floats), the passes' state forgotten
	std::vector<float> ReadTarget(const Target& t) {
		std::vector<float> out(4 * std::size_t(width) * std::size_t(height));
		glBindFramebuffer(GL_FRAMEBUFFER, t.framebuffer);
		glReadPixels(0, 0, width, height, GL_RGBA, GL_FLOAT, out.data());
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		Forget();
		return out;
	}
	// one line of a target's numbers over the particles' texels: of xyz the
	// largest length, how many lengths are under 1e-7 and how many texels
	// are not finite; of channel 'w' (0..3, or -1 none) the least, mean and largest
	void DebugLine(const char* what, const Target& t, int w = -1) {
		const std::vector<float> v = ReadTarget(t);
		const std::size_t n = std::size_t(width) * std::size_t(height);
		double most = 0, low = 1e300, high = -1e300, sum = 0;
		std::size_t tiny = 0, bad = 0;
		for (std::size_t i = 0; i < n; i++) {
			const float* q = &v[4 * i];
			if (!std::isfinite(q[0]) || !std::isfinite(q[1]) || !std::isfinite(q[2]) || !std::isfinite(q[3])) { bad++; continue; }
			const double l = std::sqrt(double(q[0]) * q[0] + double(q[1]) * q[1] + double(q[2]) * q[2]);
			most = std::max(most, l);
			tiny += l < 1e-7 ? 1 : 0;
			if (w >= 0) { low = std::min(low, double(q[w])); high = std::max(high, double(q[w])); sum += q[w]; }
		}
		if (w >= 0) std::printf("  %-28s |xyz| at most %.4g, %zu under 1e-7, %zu not finite; channel %d from %.4g to %.4g, mean %.4g\n", what, most, tiny, bad, w, low, high, sum / double(n ? n : 1));
		else std::printf("  %-28s |xyz| at most %.4g, %zu under 1e-7, %zu not finite (of %zu texels)\n", what, most, tiny, bad, n);
	}

	// the positions, back on the CPU (to pick a particle, and for --check)
	void Read(ParticleData& p) const {
		std::vector<float> x(4 * std::size_t(width) * std::size_t(height));
		glBindFramebuffer(GL_FRAMEBUFFER, cur.framebuffer);
		glReadPixels(0, 0, width, height, GL_RGBA, GL_FLOAT, x.data());
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		for (std::size_t i = 0; i < p.size(); i++) { p.x[i] = x[4 * i]; p.y[i] = x[4 * i + 1]; p.z[i] = x[4 * i + 2]; }
	}
};


}	// namespace gpu_cloth
