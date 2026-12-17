// Last modified: 17 December 2026
// app/renderer.cpp: see renderer.h
#include "renderer.h"

#include <glm/gtc/type_ptr.hpp>
#include <cmath>
#include <cstdio>

namespace {

const char* kFlatVS =
	"#version 330 core\n"
	"layout(location = 0) in vec3 position;\n"
	"uniform mat4 mvp;\n"
	"void main() { gl_Position = mvp * vec4(position, 1.0); }\n";
const char* kFlatFS =
	"#version 330 core\n"
	"uniform vec4 color;\n"
	"out vec4 frag_color;\n"
	"void main() { frag_color = color; }\n";

// a colour per vertex (attribute 1)
const char* kColoredVS =
	"#version 330 core\n"
	"layout(location = 0) in vec3 position;\n"
	"layout(location = 1) in vec3 color;\n"
	"uniform mat4 mvp;\n"
	"out vec3 vertex_color;\n"
	"void main() {\n"
	"	vertex_color = color;\n"
	"	gl_Position = mvp * vec4(position, 1.0);\n"
	"}\n";
const char* kColoredFS =
	"#version 330 core\n"
	"in vec3 vertex_color;\n"
	"out vec4 frag_color;\n"
	"void main() { frag_color = vec4(vertex_color, 1.0); }\n";

// Lambert lighting from a light above and in front of the camera, on both
// sides of a surface (a cloth has no inside), plus some ambient light
const char* kLitVS =
	"#version 330 core\n"
	"layout(location = 0) in vec3 position;\n"
	"layout(location = 1) in vec3 normal;\n"
	"uniform mat4 mvp;\n"
	"uniform mat3 normal_matrix;\n"
	"out vec3 world_normal;\n"
	"void main() {\n"
	"	world_normal = normal_matrix * normal;\n"
	"	gl_Position = mvp * vec4(position, 1.0);\n"
	"}\n";
const char* kLitFS =
	"#version 330 core\n"
	"in vec3 world_normal;\n"
	"uniform vec4 color;\n"
	"uniform vec3 light_direction;\n"
	"out vec4 frag_color;\n"
	"void main() {\n"
	"	float len = length(world_normal);\n"
	"	float diffuse = len > 0.0 ? abs(dot(world_normal / len, light_direction)) : 1.0;\n"
	"	frag_color = vec4(color.rgb * (0.3 + 0.7 * diffuse), color.a);\n"
	"}\n";

// the same with a colour per vertex (attribute 2)
const char* kLitColoredVS =
	"#version 330 core\n"
	"layout(location = 0) in vec3 position;\n"
	"layout(location = 1) in vec3 normal;\n"
	"layout(location = 2) in vec3 color;\n"
	"uniform mat4 mvp;\n"
	"out vec3 world_normal;\n"
	"out vec3 vertex_color;\n"
	"void main() {\n"
	"	world_normal = normal;\n"
	"	vertex_color = color;\n"
	"	gl_Position = mvp * vec4(position, 1.0);\n"
	"}\n";
const char* kLitColoredFS =
	"#version 330 core\n"
	"in vec3 world_normal;\n"
	"in vec3 vertex_color;\n"
	"uniform vec3 light_direction;\n"
	"out vec4 frag_color;\n"
	"void main() {\n"
	"	float len = length(world_normal);\n"
	"	float diffuse = len > 0.0 ? abs(dot(world_normal / len, light_direction)) : 1.0;\n"
	"	frag_color = vec4(vertex_color * (0.35 + 0.65 * diffuse), 1.0);\n"
	"}\n";

GLuint Compile(GLenum type, const char* source) {
	GLuint s = glCreateShader(type);
	glShaderSource(s, 1, &source, nullptr);
	glCompileShader(s);
	GLint ok = 0;
	glGetShaderiv(s, GL_COMPILE_STATUS, &ok);
	if (!ok) {
		char log[2048];
		glGetShaderInfoLog(s, sizeof(log), nullptr, log);
		std::fprintf(stderr, "shader compile error:\n%s\n", log);
		glDeleteShader(s);
		return 0;
	}
	return s;
}

GLuint Link(const char* vs, const char* fs) {
	GLuint v = Compile(GL_VERTEX_SHADER, vs), f = Compile(GL_FRAGMENT_SHADER, fs);
	if (!v || !f)
		return 0;
	GLuint p = glCreateProgram();
	glAttachShader(p, v);
	glAttachShader(p, f);
	glLinkProgram(p);
	glDeleteShader(v);
	glDeleteShader(f);
	GLint ok = 0;
	glGetProgramiv(p, GL_LINK_STATUS, &ok);
	if (!ok) {
		char log[2048];
		glGetProgramInfoLog(p, sizeof(log), nullptr, log);
		std::fprintf(stderr, "shader link error:\n%s\n", log);
		glDeleteProgram(p);
		return 0;
	}
	return p;
}

}	// namespace

bool Renderer::Init() {
	flat_ = Link(kFlatVS, kFlatFS);
	lit_ = Link(kLitVS, kLitFS);
	colored_ = Link(kColoredVS, kColoredFS);
	lit_colored_ = Link(kLitColoredVS, kLitColoredFS);
	if (!flat_ || !lit_ || !colored_ || !lit_colored_)
		return false;
	glGenVertexArrays(1, &vao_);
	glGenBuffers(1, &vbo_pos_);
	glGenBuffers(1, &vbo_nrm_);
	glGenBuffers(1, &vbo_col_);
	glGenBuffers(1, &ebo_);
	glBindVertexArray(vao_);
	glBindBuffer(GL_ARRAY_BUFFER, vbo_pos_);
	glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 0, nullptr);
	glBindBuffer(GL_ARRAY_BUFFER, vbo_nrm_);
	glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 0, nullptr);
	glBindBuffer(GL_ARRAY_BUFFER, vbo_col_);
	glVertexAttribPointer(2, 3, GL_FLOAT, GL_FALSE, 0, nullptr);
	glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, ebo_);
	glBindVertexArray(0);
	return true;
}

void Renderer::Shutdown() {
	glDeleteBuffers(1, &vbo_pos_);
	glDeleteBuffers(1, &vbo_nrm_);
	glDeleteBuffers(1, &vbo_col_);
	glDeleteBuffers(1, &ebo_);
	glDeleteVertexArrays(1, &vao_);
	glDeleteProgram(flat_);
	glDeleteProgram(lit_);
	glDeleteProgram(colored_);
	glDeleteProgram(lit_colored_);
}

void Renderer::SetCamera(const glm::mat4& view_projection) { view_projection_ = view_projection; }

void Renderer::Upload(GLuint buffer, const float* data, std::size_t floats) {
	glBindBuffer(GL_ARRAY_BUFFER, buffer);
	glBufferData(GL_ARRAY_BUFFER, (GLsizeiptr)(floats * sizeof(float)), data, GL_STREAM_DRAW);
}

void Renderer::DrawFlat(GLenum mode, const float* xyz, std::size_t n, const glm::vec4& color) {
	if (n == 0)
		return;
	glUseProgram(flat_);
	glUniformMatrix4fv(glGetUniformLocation(flat_, "mvp"), 1, GL_FALSE, glm::value_ptr(view_projection_));
	glUniform4fv(glGetUniformLocation(flat_, "color"), 1, glm::value_ptr(color));
	glBindVertexArray(vao_);
	Upload(vbo_pos_, xyz, 3 * n);
	glEnableVertexAttribArray(0);
	glDisableVertexAttribArray(1);
	glDrawArrays(mode, 0, (GLsizei)n);
	glBindVertexArray(0);
}

void Renderer::Lines(const float* xyz, std::size_t n, const glm::vec4& color) { DrawFlat(GL_LINES, xyz, n, color); }

void Renderer::ColoredLines(const float* xyz, const float* rgb, std::size_t n) {
	if (n == 0)
		return;
	glUseProgram(colored_);
	glUniformMatrix4fv(glGetUniformLocation(colored_, "mvp"), 1, GL_FALSE, glm::value_ptr(view_projection_));
	glBindVertexArray(vao_);
	Upload(vbo_pos_, xyz, 3 * n);
	Upload(vbo_nrm_, rgb, 3 * n);		// the normals' buffer carries the colours
	glEnableVertexAttribArray(0);
	glEnableVertexAttribArray(1);
	glDrawArrays(GL_LINES, 0, (GLsizei)n);
	glBindVertexArray(0);
}
void Renderer::LineStrip(const float* xyz, std::size_t n, const glm::vec4& color) { DrawFlat(GL_LINE_STRIP, xyz, n, color); }
void Renderer::Points(const float* xyz, std::size_t n, float size, const glm::vec4& color) {
	glPointSize(size);
	DrawFlat(GL_POINTS, xyz, n, color);
}

void Renderer::Mesh(const float* xyz, const float* normals, std::size_t n,
                    const std::uint32_t* indices, std::size_t num_indices,
                    const glm::vec4& color, const glm::mat4& model) {
	if (n == 0 || num_indices == 0)
		return;
	const glm::mat4 mvp = view_projection_ * model;
	// normals go through the inverse transpose of the model's 3x3 part, which
	// keeps them perpendicular to a surface under a non-uniform scale
	const glm::mat3 m3 = glm::mat3(glm::vec3(model[0]), glm::vec3(model[1]), glm::vec3(model[2]));
	const glm::mat3 normal_matrix = glm::transpose(glm::inverse(m3));
	const glm::vec3 light = glm::normalize(glm::vec3(0.3f, 1.0f, 0.6f));
	glUseProgram(lit_);
	glUniformMatrix4fv(glGetUniformLocation(lit_, "mvp"), 1, GL_FALSE, glm::value_ptr(mvp));
	glUniformMatrix3fv(glGetUniformLocation(lit_, "normal_matrix"), 1, GL_FALSE, glm::value_ptr(normal_matrix));
	glUniform4fv(glGetUniformLocation(lit_, "color"), 1, glm::value_ptr(color));
	glUniform3fv(glGetUniformLocation(lit_, "light_direction"), 1, glm::value_ptr(light));
	glBindVertexArray(vao_);
	Upload(vbo_pos_, xyz, 3 * n);
	Upload(vbo_nrm_, normals, 3 * n);
	glEnableVertexAttribArray(0);
	glEnableVertexAttribArray(1);
	glBufferData(GL_ELEMENT_ARRAY_BUFFER, (GLsizeiptr)(num_indices * sizeof(std::uint32_t)), indices, GL_STREAM_DRAW);
	glDrawElements(GL_TRIANGLES, (GLsizei)num_indices, GL_UNSIGNED_INT, nullptr);
	glBindVertexArray(0);
}

void Renderer::ColoredTriangles(const float* xyz, const float* normals, const float* rgb, std::size_t n) {
	if (n == 0)
		return;
	const glm::vec3 light = glm::normalize(glm::vec3(0.3f, 1.0f, 0.6f));
	glUseProgram(lit_colored_);
	glUniformMatrix4fv(glGetUniformLocation(lit_colored_, "mvp"), 1, GL_FALSE, glm::value_ptr(view_projection_));
	glUniform3fv(glGetUniformLocation(lit_colored_, "light_direction"), 1, glm::value_ptr(light));
	glBindVertexArray(vao_);
	Upload(vbo_pos_, xyz, 3 * n);
	Upload(vbo_nrm_, normals, 3 * n);
	Upload(vbo_col_, rgb, 3 * n);
	glEnableVertexAttribArray(0);
	glEnableVertexAttribArray(1);
	glEnableVertexAttribArray(2);
	glDrawArrays(GL_TRIANGLES, 0, (GLsizei)n);
	glDisableVertexAttribArray(2);
	glBindVertexArray(0);
}

SphereMesh::SphereMesh(int stacks, int slices) {
	const float pi = 3.14159265f;
	for (int i = 0; i <= stacks; i++) {
		const float phi = pi * float(i) / float(stacks);		// from the top
		for (int j = 0; j <= slices; j++) {
			const float theta = 2.0f * pi * float(j) / float(slices);
			xyz.push_back(std::sin(phi) * std::cos(theta));
			xyz.push_back(std::cos(phi));
			xyz.push_back(std::sin(phi) * std::sin(theta));
		}
	}
	for (int i = 0; i < stacks; i++)
		for (int j = 0; j < slices; j++) {
			const std::uint32_t a = std::uint32_t(i * (slices + 1) + j), b = a + std::uint32_t(slices + 1);
			indices.insert(indices.end(), { a, b, a + 1, a + 1, b, b + 1 });
		}
}
