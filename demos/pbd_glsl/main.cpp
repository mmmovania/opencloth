// Last modified: 16 December 2026
// demos/pbd_glsl (OpenCloth_PBD_GLSL(GPGPU)): position-based cloth simulated
// in GLSL fragment shaders, after Simon Green, "Stupid OpenGL Shader Tricks",
// NVIDIA, Game Developers Conference 2003, which runs Thomas Jakobsen's
// Verlet with constraints ("Advanced Character Physics", GDC 2001) on the GPU.
// The cloth hangs from two corners and falls onto an ellipsoid; drag it with
// the left mouse button.
//
// The particles live in float textures, one texel per particle. Every pass
// draws one full-screen triangle into a framebuffer whose fragment shader
// computes one texel of the result (ping-pong between textures):
//   1. integrate: Verlet, x' = x + damping (x - x_prev) + g h^2
//   2. constraints, 'iterations' passes: each particle moves towards the rest
//      lengths of its structural, shear and bending neighbours, from the
//      positions of the last pass (Jacobi), and towards the mouse; then the
//      ground and the ellipsoid push it out
//   3. normals from the neighbours' positions
//   4. drawing: the vertex shader reads each vertex from the textures
// opencloth::JacobiVerlet (core) is the same on the CPU; the web app has this
// method too (web/app/gpu_method.js).
//
// Command line: --check N runs N steps on the GPU and on the CPU and prints
// the largest distance between them (exit code 1 above 5 cm). The GPU computes
// in float, the CPU in double: about 1 mm apart before and after contact, up
// to a few cm while the cloth slides over the ellipsoid, which amplifies the
// rounding.
#include "../common/viewer.h"

#include "opencloth/jacobi_verlet.h"
#include "opencloth/stepping.h"

#include <cstdlib>
#include <cstring>
#include <utility>

using namespace opencloth;

namespace {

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
		glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA32F, side, side, 0, GL_RGBA, GL_FLOAT, data);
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
	Target prev, cur, spare, normals, pins;
	GLuint integrate = 0, constraints = 0, normal = 0, vao = 0;

	void Create(const Cloth& cloth, int side_) {
		side = side_;
		const ParticleData& p = cloth.particles;
		std::vector<float> x(4 * p.size(), 0.0f), pinned(4 * p.size(), 0.0f);
		for (std::size_t i = 0; i < p.size(); i++) {
			x[4 * i] = float(p.x[i]); x[4 * i + 1] = float(p.y[i]); x[4 * i + 2] = float(p.z[i]);
			pinned[4 * i] = p.inv_mass[i] == 0 ? 1.0f : 0.0f;
		}
		prev.Create(side, x.data());
		cur.Create(side, x.data());
		spare.Create(side, x.data());
		normals.Create(side, nullptr);
		pins.Create(side, pinned.data());
		integrate = Program(kPassVertex, kIntegrate);
		constraints = Program(kPassVertex, kConstraints);
		normal = Program(kPassVertex, kNormals);
		glGenVertexArrays(1, &vao);
	}

	// draws the full-screen triangle with 'program' into 'target', reading the textures given
	void Pass(GLuint program, const Target& target, std::initializer_list<std::pair<const char*, GLuint>> textures) {
		glBindFramebuffer(GL_FRAMEBUFFER, target.framebuffer);
		glViewport(0, 0, side, side);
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
		// 3. the normals for drawing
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

}	// namespace

int main(int argc, char** argv) {
	int check = 0;
	for (int i = 1; i + 1 < argc; i++)
		if (!std::strcmp(argv[i], "--check")) check = std::atoi(argv[i + 1]);

	Viewer viewer;
	if (!viewer.Open("OpenCloth demo: PBD in GLSL fragment shaders (GDC 2003)", argc, argv))
		return 1;

	Cloth cloth = DemoCloth();
	const Ellipsoid ellipsoid = DemoEllipsoid();
	const Ground ground;
	ParticleData& p = cloth.particles;

	// the paper's model with our neighbours: no masses, 4 substeps of 20 passes
	JacobiVerlet params;
	params.Init(p, 20, Real(4.0) / 20);
	const int substeps = 4;
	GpuCloth gpu;
	gpu.Create(cloth, params.side());

	if (check > 0) {
		// the same steps on the CPU (opencloth::JacobiVerlet), then compared
		Cloth ref = DemoCloth();
		JacobiVerlet cpu = params;
		auto collide = [&](Real* x, Real* y, Real* z, std::size_t n) {
			CollideGround(ground, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {});
			CollideEllipsoid(ellipsoid, x, y, z, n, [](std::size_t) {});
		};
		for (int k = 0; k < check; k++) {
			gpu.Step(params, substeps, Real(1) / 60, -1, Vec3(), ellipsoid);
			for (int s = 0; s < substeps; s++)
				cpu.Step(ref.particles, Real(1) / 60 / substeps, -1, Vec3(), collide);
		}
		gpu.Read(p);
		Real worst = 0;
		const ParticleData& q = ref.particles;
		for (std::size_t i = 0; i < p.size(); i++)
			worst = std::max(worst, Length(Vec3(p.x[i] - q.x[i], p.y[i] - q.y[i], p.z[i] - q.z[i])));
		std::printf("%d steps: GPU and CPU at most %.6f m apart\n", check, double(worst));
		return worst < Real(0.05) ? 0 : 1;
	}

	// drawing the cloth from the textures: its triangles and edges as indices
	GLuint draw = Program(kClothVertex, kClothFragment), buffers[2], vao;
	glGenVertexArrays(1, &vao);
	glBindVertexArray(vao);
	glGenBuffers(2, buffers);
	glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, buffers[0]);
	glBufferData(GL_ELEMENT_ARRAY_BUFFER, cloth.triangles.size() * 4, cloth.triangles.data(), GL_STATIC_DRAW);
	glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, buffers[1]);
	glBufferData(GL_ELEMENT_ARRAY_BUFFER, cloth.edges.size() * 4, cloth.edges.data(), GL_STATIC_DRAW);

	FixedTimeStep stepper(Real(1) / 60, 5);
	while (viewer.NextFrame()) {
		// the positions come back to the CPU only for picking: 21 x 21 texels
		gpu.Read(p);
		const Drag& drag = viewer.UpdateDrag(p, 0.1f);

		stepper.AddTime(viewer.FrameSeconds());
		while (stepper.TakeStep())
			gpu.Step(params, substeps, stepper.step, drag.index, drag.target, ellipsoid);

		viewer.DrawScene(ellipsoid);
		glUseProgram(draw);
		glUniformMatrix4fv(glGetUniformLocation(draw, "mvp"), 1, GL_FALSE, viewer.ViewProjection());
		glUniform1i(glGetUniformLocation(draw, "side"), gpu.side);
		glActiveTexture(GL_TEXTURE0);
		glBindTexture(GL_TEXTURE_2D, gpu.cur.texture);
		glUniform1i(glGetUniformLocation(draw, "x_tex"), 0);
		glActiveTexture(GL_TEXTURE1);
		glBindTexture(GL_TEXTURE_2D, gpu.normals.texture);
		glUniform1i(glGetUniformLocation(draw, "normal_tex"), 1);
		glBindVertexArray(vao);
		glEnable(GL_POLYGON_OFFSET_FILL);		// the edges are drawn over the surface
		glPolygonOffset(1, 1);
		glUniform1i(glGetUniformLocation(draw, "lit"), 1);
		glUniform3f(glGetUniformLocation(draw, "color"), 0.85f, 0.45f, 0.25f);
		glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, buffers[0]);
		glDrawElements(GL_TRIANGLES, GLsizei(cloth.triangles.size()), GL_UNSIGNED_INT, nullptr);
		glDisable(GL_POLYGON_OFFSET_FILL);
		glUniform1i(glGetUniformLocation(draw, "lit"), 0);
		glUniform3f(glGetUniformLocation(draw, "color"), 0.15f, 0.15f, 0.2f);
		glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, buffers[1]);
		glDrawElements(GL_LINES, GLsizei(cloth.edges.size()), GL_UNSIGNED_INT, nullptr);
		glActiveTexture(GL_TEXTURE0);
		if (drag.index != -1)
			viewer.DrawMouseSpring(Vec3(p.x[drag.index], p.y[drag.index], p.z[drag.index]));
	}
	return 0;
}
