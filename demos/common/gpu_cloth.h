// Last modified: 16 December 2026
// demos/common/gpu_cloth.h: cloth in GLSL fragment shaders, two solvers on the
// same textures. OpenGL 3.3 core, GLEW.
//  - GPU PBD: position-based cloth after Simon Green, "Stupid OpenGL Shader
//    Tricks", NVIDIA, Game Developers Conference 2003, which runs Thomas
//    Jakobsen's Verlet with constraints ("Advanced Character Physics", GDC
//    2001) on the GPU (Step). Demo demos/pbd_glsl (OpenCloth_PBD_GLSL(GPGPU));
//    CPU version opencloth::JacobiVerlet.
//  - GPU Mass Spring Verlet: mass-spring forces and position Verlet, after the
//    0.1 demo OpenCloth_Verlet_GLSL(GPGPU) (StepSprings). Demo
//    demos/spring_verlet_glsl (OpenCloth_MassSpring_Verlet_GLSL(GPGPU)); CPU version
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
//      ground and the ellipsoid push it out
//   3. normals from the neighbours' positions
//   4. Draw(): the vertex shader reads each vertex from the textures
// The parameters are opencloth::JacobiVerlet's, which computes the same on
// the CPU. The mass-spring solver replaces passes 1 and 2 with
//   1. forces and Verlet (kSpringVerlet): each particle sums the forces of its
//      12 springs from the positions and velocities (x - x_prev) / h of the
//      last step and moves to 2 x - x_prev + f / m h^2
//   2. strain limiting and contact (kStrainLimit), one pass writing both the
//      positions and the previous positions (two render targets)
#pragma once

#include <GL/glew.h>

#include "opencloth/cloth.h"
#include "opencloth/colliders.h"
#include "opencloth/grid_spring_verlet.h"
#include "opencloth/jacobi_verlet.h"

#include <cstdio>
#include <initializer_list>
#include <utility>
#include <vector>

namespace gpu_cloth {

using namespace opencloth;

// ---------------------------------------------------------------- the shaders
// a triangle that covers the framebuffer, from gl_VertexID alone
const char* kPassVertex = R"(#version 330 core
void main() { gl_Position = vec4(vec2((gl_VertexID << 1) & 2, gl_VertexID & 2) * 2.0 - 1.0, 0.0, 1.0); })";

// 1. integrate
const char* kIntegrate = R"(#version 330 core
uniform sampler2D x_tex, prev_tex, pin_tex;
uniform vec3 gravity;
uniform float damping, h;
uniform ivec2 drag_texel;		// the dragged particle, or (-1, -1)
uniform vec3 drag_target;
out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	vec3 x_prev = texelFetch(prev_tex, c, 0).xyz;
	if (texelFetch(pin_tex, c, 0).r < 0.5)
		x += damping * (x - x_prev) + gravity * (h * h);
	else if (c == drag_texel)
		x = drag_target;		// a pinned particle follows the mouse
	frag = vec4(x, 1.0);
})";

// 2. one constraint pass (Jacobi), then the colliders
const char* kConstraints = R"(#version 330 core
uniform sampler2D x_tex, pin_tex;
uniform int side;				// particles per side
uniform vec3 rest;				// rest lengths: structural, shear, bending
uniform vec3 stiffness;
uniform vec3 enabled;			// 1: on
uniform float relaxation, mouse_stiffness;
uniform ivec2 drag_texel;
uniform vec3 drag_target;
uniform mat4 ellipsoid, ellipsoid_inverse;
uniform float radius;			// of the ellipsoid in its sphere space
out vec4 frag;
// neighbours on the grid: (di, dj, kind); kind 0 structural, 1 shear, 2 bending
const ivec3 kNeighbours[12] = ivec3[12](
	ivec3(1, 0, 0), ivec3(0, -1, 0), ivec3(-1, 0, 0), ivec3(0, 1, 0),
	ivec3(1, -1, 1), ivec3(-1, -1, 1), ivec3(-1, 1, 1), ivec3(1, 1, 1),
	ivec3(2, 0, 2), ivec3(0, -2, 2), ivec3(-2, 0, 2), ivec3(0, 2, 2));
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	if (texelFetch(pin_tex, c, 0).r < 0.5) {
		vec3 sum = vec3(0.0);
		float count = 0.0;
		for (int k = 0; k < 12; k++) {
			ivec2 n = c + kNeighbours[k].xy;
			int kind = kNeighbours[k].z;
			if (enabled[kind] < 0.5 || any(lessThan(n, ivec2(0))) || any(greaterThanEqual(n, ivec2(side))))
				continue;
			// the distance constraint: half the error each, all of it if the
			// neighbour is pinned
			vec3 d = texelFetch(x_tex, n, 0).xyz - x;
			float l = length(d);
			count += 1.0;
			if (l == 0.0)
				continue;
			float share = texelFetch(pin_tex, n, 0).r > 0.5 ? 1.0 : 0.5;
			sum += (stiffness[kind] * (l - rest[kind]) / l * share) * d;
		}
		if (c == drag_texel) {
			sum += mouse_stiffness * (drag_target - x);
			count += 1.0;
		}
		if (count > 0.0)
			x += (relaxation / count) * sum;
	}
	// the ground, then the ellipsoid: pushed out in its sphere space
	x.y = max(x.y, 0.0);
	vec3 local = (ellipsoid_inverse * vec4(x, 1.0)).xyz;
	float dist = length(local);
	if (dist < radius && dist > 0.0)
		x += (ellipsoid * vec4(local * ((radius - dist) / dist), 0.0)).xyz;
	frag = vec4(x, 1.0);
})";

// mass-spring 1. forces and Verlet (pin_tex: r pinned, g mass)
const char* kSpringVerlet = R"(#version 330 core
uniform sampler2D x_tex, prev_tex, pin_tex;
uniform int side;
uniform vec3 rest, ks, kd;		// structural, shear, bending; kd negative = damping
uniform vec3 gravity;
uniform float damping, h;		// air drag per kg (1/s, negative = drag), the step
uniform vec3 mouse;				// the mouse spring: ks, kd, max force
uniform ivec2 drag_texel;
uniform vec3 drag_target;
out vec4 frag;
const ivec3 kNeighbours[12] = ivec3[12](
	ivec3(1, 0, 0), ivec3(0, -1, 0), ivec3(-1, 0, 0), ivec3(0, 1, 0),
	ivec3(1, -1, 1), ivec3(-1, -1, 1), ivec3(-1, 1, 1), ivec3(1, 1, 1),
	ivec3(2, 0, 2), ivec3(0, -2, 2), ivec3(-2, 0, 2), ivec3(0, 2, 2));
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	vec3 x_prev = texelFetch(prev_tex, c, 0).xyz;
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	if (pin.r < 0.5) {
		float m = pin.g;
		vec3 v = (x - x_prev) / h;
		vec3 f = m * (gravity + damping * v);
		for (int k = 0; k < 12; k++) {
			ivec2 n = c + kNeighbours[k].xy;
			int kind = kNeighbours[k].z;
			if (any(lessThan(n, ivec2(0))) || any(greaterThanEqual(n, ivec2(side))))
				continue;
			vec3 xj = texelFetch(x_tex, n, 0).xyz;
			vec3 vj = (xj - texelFetch(prev_tex, n, 0).xyz) / h;
			vec3 d = x - xj;
			float l = length(d);
			if (l == 0.0)
				continue;
			float s = -ks[kind] * (l - rest[kind]) + kd[kind] * (dot(v - vj, d) / l);
			f += (s / l) * d;
		}
		if (c == drag_texel) {		// the mouse spring, its force limited
			vec3 d = x - drag_target;
			float l = length(d);
			if (l > 1e-6) {
				vec3 dir = d / l;
				f += (-mouse.x * min(l, mouse.z / mouse.x) + mouse.y * dot(v, dir)) * dir;
			}
		}
		x += (x - x_prev) + f * (h * h / m);
	} else if (c == drag_texel) {
		x = drag_target;		// a pinned particle follows the mouse
	}
	frag = vec4(x, 1.0);
})";

// mass-spring 2. strain limiting (x_prev moves with x), then the colliders:
// pushed out, the velocity loses its part into the surface and 'friction' of
// the rest. Writes the positions and the previous positions.
const char* kStrainLimit = R"(#version 330 core
uniform sampler2D x_tex, prev_tex, pin_tex;
uniform int side;
uniform vec3 rest;
uniform float max_stretch;		// 0: no strain limiting
uniform float friction;
uniform mat4 ellipsoid, ellipsoid_inverse;
uniform float radius;
layout(location = 0) out vec4 frag;
layout(location = 1) out vec4 frag_prev;
const ivec3 kNeighbours[8] = ivec3[8](
	ivec3(1, 0, 0), ivec3(0, -1, 0), ivec3(-1, 0, 0), ivec3(0, 1, 0),
	ivec3(1, -1, 1), ivec3(-1, -1, 1), ivec3(-1, 1, 1), ivec3(1, 1, 1));
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	vec3 x_prev = texelFetch(prev_tex, c, 0).xyz;
	if (max_stretch > 0.0 && texelFetch(pin_tex, c, 0).r < 0.5) {
		vec3 correction = vec3(0.0);
		float stretched = 0.0;
		for (int k = 0; k < 8; k++) {
			ivec2 n = c + kNeighbours[k].xy;
			if (any(lessThan(n, ivec2(0))) || any(greaterThanEqual(n, ivec2(side))))
				continue;
			vec3 d = texelFetch(x_tex, n, 0).xyz - x;
			float l = length(d), limit = max_stretch * rest[kNeighbours[k].z];
			if (l > limit) {
				float share = texelFetch(pin_tex, n, 0).r > 0.5 ? 1.0 : 0.5;
				correction += (share * (l - limit) / l) * d;
				stretched += 1.0;
			}
		}
		if (stretched > 0.0) {
			x += correction / stretched;
			x_prev += correction / stretched;
		}
	}
	// the ground, then the ellipsoid
	vec3 pushed = x;
	pushed.y = max(pushed.y, 0.0);
	vec3 local = (ellipsoid_inverse * vec4(pushed, 1.0)).xyz;
	float dist = length(local);
	if (dist < radius && dist > 0.0)
		pushed += (ellipsoid * vec4(local * ((radius - dist) / dist), 0.0)).xyz;
	vec3 push = pushed - x;
	if (dot(push, push) > 0.0) {
		vec3 n = normalize(push), v = x - x_prev;
		float vn = dot(v, n);
		vec3 kept = (1.0 - friction) * (v - vn * n) + max(vn, 0.0) * n;
		x_prev = pushed - kept;
	}
	frag = vec4(pushed, 1.0);
	frag_prev = vec4(x_prev, 1.0);
})";

// 3. normals from the neighbours (one-sided at the border)
const char* kNormals = R"(#version 330 core
uniform sampler2D x_tex;
uniform int side;
out vec4 frag;
vec3 X(ivec2 c) { return texelFetch(x_tex, clamp(c, ivec2(0), ivec2(side - 1)), 0).xyz; }
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 du = X(c + ivec2(1, 0)) - X(c - ivec2(1, 0));
	vec3 dv = X(c + ivec2(0, 1)) - X(c - ivec2(0, 1));
	frag = vec4(normalize(cross(dv, du)), 0.0);
})";

// 4. drawing: vertex gl_VertexID is particle j * side + i, at texel (i, j)
const char* kClothVertex = R"(#version 330 core
uniform sampler2D x_tex, normal_tex;
uniform int side;
uniform mat4 mvp;
out vec3 normal;
void main() {
	ivec2 c = ivec2(gl_VertexID % side, gl_VertexID / side);
	normal = texelFetch(normal_tex, c, 0).xyz;
	gl_Position = mvp * vec4(texelFetch(x_tex, c, 0).xyz, 1.0);
})";
// lit from above and in front, both sides (a cloth has no inside)
const char* kClothFragment = R"(#version 330 core
uniform vec3 color;
uniform bool lit;
in vec3 normal;
out vec4 frag;
void main() {
	float diffuse = lit ? abs(dot(normalize(normal), normalize(vec3(0.3, 1.0, 0.6)))) : 1.0;
	frag = vec4(color * (lit ? 0.35 + 0.65 * diffuse : 1.0), 1.0);
})";

GLuint Program(const char* vertex, const char* fragment) {
	auto compile = [](GLenum type, const char* source) {
		GLuint s = glCreateShader(type);
		glShaderSource(s, 1, &source, nullptr);
		glCompileShader(s);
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
	glAttachShader(p, compile(GL_VERTEX_SHADER, vertex));
	glAttachShader(p, compile(GL_FRAGMENT_SHADER, fragment));
	glLinkProgram(p);
	return p;
}

// a side x side texture of float RGBA texels, with a framebuffer to draw into it
struct Target {
	GLuint texture = 0, framebuffer = 0;
	void Create(int side, const float* data) {
		glGenTextures(1, &texture);
		glBindTexture(GL_TEXTURE_2D, texture);
		glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA32F, side, side, 0, GL_RGBA, GL_FLOAT, data);	// side x side
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
		glGenFramebuffers(1, &framebuffer);
		glBindFramebuffer(GL_FRAMEBUFFER, framebuffer);
		glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, texture, 0);
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
	}
};

// ---------------------------------------------------------------- the GPU solver
// the parameters are JacobiVerlet's, so the CPU and the GPU run the same
struct GpuCloth {
	int side = 0;
	Target prev, cur, spare, spare2, normals, pins;
	GLuint integrate = 0, constraints = 0, normal = 0, vao = 0;
	GLuint spring_verlet = 0, strain_limit = 0, two_targets = 0;	// the mass-spring solver
	GLuint draw = 0, elements[2] = { 0, 0 };	// drawing: the program, the triangles and the edges
	GLsizei num_triangle_indices = 0, num_edge_indices = 0;

	void Create(const Cloth& cloth, int side_) {
		side = side_;
		const ParticleData& p = cloth.particles;
		std::vector<float> x(4 * p.size(), 0.0f), pinned(4 * p.size(), 0.0f);
		for (std::size_t i = 0; i < p.size(); i++) {
			x[4 * i] = float(p.x[i]); x[4 * i + 1] = float(p.y[i]); x[4 * i + 2] = float(p.z[i]);
			pinned[4 * i] = p.inv_mass[i] == 0 ? 1.0f : 0.0f;
			pinned[4 * i + 1] = float(p.mass[i]);
		}
		prev.Create(side, x.data());
		cur.Create(side, x.data());
		spare.Create(side, x.data());
		spare2.Create(side, x.data());
		normals.Create(side, nullptr);
		pins.Create(side, pinned.data());
		integrate = Program(kPassVertex, kIntegrate);
		constraints = Program(kPassVertex, kConstraints);
		normal = Program(kPassVertex, kNormals);
		spring_verlet = Program(kPassVertex, kSpringVerlet);
		strain_limit = Program(kPassVertex, kStrainLimit);
		glGenFramebuffers(1, &two_targets);
		glGenVertexArrays(1, &vao);
		// drawing: the vertex shader reads vertex i from texel (i % side, i / side)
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

	// deletes the textures, framebuffers, programs and buffers
	void Release() {
		for (Target* t : { &prev, &cur, &spare, &spare2, &normals, &pins }) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
			*t = Target();
		}
		for (GLuint p : { integrate, constraints, normal, draw, spring_verlet, strain_limit })
			glDeleteProgram(p);
		glDeleteFramebuffers(1, &two_targets);
		glDeleteBuffers(2, elements);
		glDeleteVertexArrays(1, &vao);
		*this = GpuCloth();
	}

	// draws the cloth from the textures: the lit surface, the edges over it and
	// the particles, with mvp = projection * view (column major)
	void Draw(const float* mvp, bool surface, bool edges, bool points) const {
		glUseProgram(draw);
		glUniformMatrix4fv(glGetUniformLocation(draw, "mvp"), 1, GL_FALSE, mvp);
		glUniform1i(glGetUniformLocation(draw, "side"), side);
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
			glDrawArrays(GL_POINTS, 0, side * side);
		}
		glBindVertexArray(0);
		glActiveTexture(GL_TEXTURE0);
	}

	// one particle's position, read back from the current texture
	Vec3 Position(int i) const {
		float x[4];
		glBindFramebuffer(GL_FRAMEBUFFER, cur.framebuffer);
		glReadPixels(i % side, i / side, 1, 1, GL_RGBA, GL_FLOAT, x);
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		return Vec3(x[0], x[1], x[2]);
	}

	// draws the full-screen triangle with 'program' into 'target', reading the textures given
	void Pass(GLuint program, const Target& target, std::initializer_list<std::pair<const char*, GLuint>> textures) {
		glBindFramebuffer(GL_FRAMEBUFFER, target.framebuffer);
		FullScreen(program, textures);
	}
	// the same into two textures at once (outputs 0 and 1)
	void Pass2(GLuint program, const Target& a, const Target& b, std::initializer_list<std::pair<const char*, GLuint>> textures) {
		PassN(program, { &a, &b }, textures);
	}
	// into up to four textures at once (outputs 0, 1, ...), of w x h texels (0: side x side)
	void PassN(GLuint program, std::initializer_list<const Target*> targets,
	           std::initializer_list<std::pair<const char*, GLuint>> textures, int w = 0, int h = 0) {
		glBindFramebuffer(GL_FRAMEBUFFER, two_targets);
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
		FullScreen(program, textures, w, h);
	}
	void FullScreen(GLuint program, std::initializer_list<std::pair<const char*, GLuint>> textures, int w = 0, int h = 0) {
		glViewport(0, 0, w ? w : side, h ? h : side);
		glUseProgram(program);
		int unit = 0;
		for (const auto& t : textures) {
			glActiveTexture(GL_TEXTURE0 + unit);
			glBindTexture(GL_TEXTURE_2D, t.second);
			glUniform1i(glGetUniformLocation(program, t.first), unit++);
		}
		glBindVertexArray(vao);
		glDrawArrays(GL_TRIANGLES, 0, 3);
	}

	void Step(const JacobiVerlet& j, int substeps, Real dt, int drag, const Vec3& target, const Ellipsoid& e) {
		glDisable(GL_DEPTH_TEST);
		const float h = float(dt / substeps);
		const int ti = drag < 0 ? -1 : drag % side, tj = drag < 0 ? -1 : drag / side;
		float m[16], inv[16];
		for (int k = 0; k < 16; k++) { m[k] = float(e.transform.m[k]); inv[k] = float(e.inverse.m[k]); }
		auto loc = [](GLuint p, const char* name) { return glGetUniformLocation(p, name); };
		glUseProgram(integrate);
		glUniform3f(loc(integrate, "gravity"), float(j.gravity.x), float(j.gravity.y), float(j.gravity.z));
		glUniform1f(loc(integrate, "damping"), float(j.damping));
		glUniform1f(loc(integrate, "h"), h);
		glUniform2i(loc(integrate, "drag_texel"), ti, tj);
		glUniform3f(loc(integrate, "drag_target"), float(target.x), float(target.y), float(target.z));
		glUseProgram(constraints);
		glUniform1i(loc(constraints, "side"), side);
		glUniform3f(loc(constraints, "rest"), float(j.rest()[0]), float(j.rest()[1]), float(j.rest()[2]));
		glUniform3f(loc(constraints, "stiffness"), float(j.stiffness[0]), float(j.stiffness[1]), float(j.stiffness[2]));
		glUniform3f(loc(constraints, "enabled"), j.enabled[0] ? 1.0f : 0.0f, j.enabled[1] ? 1.0f : 0.0f, j.enabled[2] ? 1.0f : 0.0f);
		glUniform1f(loc(constraints, "relaxation"), float(j.relaxation));
		glUniform1f(loc(constraints, "mouse_stiffness"), float(j.mouse_stiffness));
		glUniform2i(loc(constraints, "drag_texel"), ti, tj);
		glUniform3f(loc(constraints, "drag_target"), float(target.x), float(target.y), float(target.z));
		glUniformMatrix4fv(loc(constraints, "ellipsoid"), 1, GL_FALSE, m);
		glUniformMatrix4fv(loc(constraints, "ellipsoid_inverse"), 1, GL_FALSE, inv);
		glUniform1f(loc(constraints, "radius"), float(e.radius));

		for (int s = 0; s < substeps; s++) {
			// 1. integrate into the spare texture; the current one becomes the previous
			Pass(integrate, spare, { { "x_tex", cur.texture }, { "prev_tex", prev.texture }, { "pin_tex", pins.texture } });
			std::swap(prev, cur);		// prev = the positions before this substep
			std::swap(cur, spare);		// cur = the integrated ones
			// 2. the constraint passes, ping-pong between the current and the spare texture
			for (int k = 0; k < j.iterations; k++) {
				Pass(constraints, spare, { { "x_tex", cur.texture }, { "pin_tex", pins.texture } });
				std::swap(cur, spare);
			}
		}
		Normals();
	}

	// one step of the mass-spring solver (opencloth::GridSpringVerlet's
	// parameters); 'friction' at the contacts
	void StepSprings(const GridSpringVerlet& g, int substeps, Real dt, int drag, const Vec3& target, const Ellipsoid& e) {
		glDisable(GL_DEPTH_TEST);
		const float h = float(dt / substeps);
		const int ti = drag < 0 ? -1 : drag % side, tj = drag < 0 ? -1 : drag / side;
		float m[16], inv[16];
		for (int k = 0; k < 16; k++) { m[k] = float(e.transform.m[k]); inv[k] = float(e.inverse.m[k]); }
		auto loc = [](GLuint p, const char* name) { return glGetUniformLocation(p, name); };
		const GLuint v = spring_verlet, l = strain_limit;
		glUseProgram(v);
		glUniform1i(loc(v, "side"), side);
		glUniform3f(loc(v, "rest"), float(g.rest()[0]), float(g.rest()[1]), float(g.rest()[2]));
		glUniform3f(loc(v, "ks"), float(g.ks(0)), float(g.ks(1)), float(g.ks(2)));
		glUniform3f(loc(v, "kd"), float(g.kd(0)), float(g.kd(1)), float(g.kd(2)));
		glUniform3f(loc(v, "gravity"), float(g.forces.gravity.x), float(g.forces.gravity.y), float(g.forces.gravity.z));
		glUniform1f(loc(v, "damping"), float(g.forces.damping));
		glUniform1f(loc(v, "h"), h);
		glUniform3f(loc(v, "mouse"), float(g.mouse.ks), float(g.mouse.kd), float(g.mouse.max_force));
		glUniform2i(loc(v, "drag_texel"), ti, tj);
		glUniform3f(loc(v, "drag_target"), float(target.x), float(target.y), float(target.z));
		glUseProgram(l);
		glUniform1i(loc(l, "side"), side);
		glUniform3f(loc(l, "rest"), float(g.rest()[0]), float(g.rest()[1]), float(g.rest()[2]));
		glUniform1f(loc(l, "max_stretch"), g.strain_limit ? float(g.max_stretch) : 0.0f);
		glUniform1f(loc(l, "friction"), float(g.friction));
		glUniformMatrix4fv(loc(l, "ellipsoid"), 1, GL_FALSE, m);
		glUniformMatrix4fv(loc(l, "ellipsoid_inverse"), 1, GL_FALSE, inv);
		glUniform1f(loc(l, "radius"), float(e.radius));

		for (int s = 0; s < substeps; s++) {
			// 1. forces and Verlet into the spare texture; the current one becomes the previous
			Pass(v, spare, { { "x_tex", cur.texture }, { "prev_tex", prev.texture }, { "pin_tex", pins.texture } });
			std::swap(prev, cur);
			std::swap(cur, spare);
			// 2. strain limiting and contact: both the positions and the previous ones
			Pass2(l, spare, spare2, { { "x_tex", cur.texture }, { "prev_tex", prev.texture }, { "pin_tex", pins.texture } });
			std::swap(cur, spare);
			std::swap(prev, spare2);
		}
		Normals();
	}

	// 3. the normals for drawing
	void Normals() {
		auto loc = [](GLuint p, const char* name) { return glGetUniformLocation(p, name); };
		glUseProgram(normal);
		glUniform1i(loc(normal, "side"), side);
		Pass(normal, normals, { { "x_tex", cur.texture } });
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
	}

	// the positions, back on the CPU (to pick a particle, and for --check)
	void Read(ParticleData& p) const {
		std::vector<float> x(4 * p.size());
		glBindFramebuffer(GL_FRAMEBUFFER, cur.framebuffer);
		glReadPixels(0, 0, side, side, GL_RGBA, GL_FLOAT, x.data());
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		for (std::size_t i = 0; i < p.size(); i++) { p.x[i] = x[4 * i]; p.y[i] = x[4 * i + 1]; p.z[i] = x[4 * i + 2]; }
	}
};


}	// namespace gpu_cloth
