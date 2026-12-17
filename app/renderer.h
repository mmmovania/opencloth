// Last modified: 17 December 2026
// app/renderer.h: a small OpenGL 3.3 core renderer for the app: lines and
// points in one colour, lines with a colour per vertex, and lit triangle meshes
// (in one colour, or a colour per vertex). Vertex data is streamed from
// the CPU every frame, which is plenty for cloths of a few thousand particles.
#pragma once

#include <GL/glew.h>
#include <glm/glm.hpp>
#include <cstddef>
#include <cstdint>
#include <vector>

class Renderer {
public:
	// compiles the shaders; false (with a message on stderr) if that fails
	bool Init();
	void Shutdown();

	// the camera for the following draws
	void SetCamera(const glm::mat4& view_projection);

	// n vertices (x, y, z each), drawn as GL_LINES pairs, a line strip or points
	void Lines(const float* xyz, std::size_t n, const glm::vec4& color);
	void LineStrip(const float* xyz, std::size_t n, const glm::vec4& color);
	void Points(const float* xyz, std::size_t n, float size, const glm::vec4& color);
	// n vertices drawn as GL_LINES pairs, each vertex with its colour (r, g, b)
	void ColoredLines(const float* xyz, const float* rgb, std::size_t n);

	// a lit triangle mesh: positions and normals (x, y, z each) for n vertices,
	// three indices per triangle, under a model transform. Both sides are lit.
	void Mesh(const float* xyz, const float* normals, std::size_t n,
	          const std::uint32_t* indices, std::size_t num_indices,
	          const glm::vec4& color, const glm::mat4& model = glm::mat4(1.0f));
	// lit triangles, three vertices each (not indexed), with a normal and a
	// colour (r, g, b) per vertex: the finite elements' debug view
	void ColoredTriangles(const float* xyz, const float* normals, const float* rgb, std::size_t n);

private:
	GLuint flat_ = 0, lit_ = 0, colored_ = 0, lit_colored_ = 0;	// shader programs
	GLuint vao_ = 0, vbo_pos_ = 0, vbo_nrm_ = 0, vbo_col_ = 0, ebo_ = 0;
	glm::mat4 view_projection_ = glm::mat4(1.0f);

	void Upload(GLuint buffer, const float* data, std::size_t floats);
	void DrawFlat(GLenum mode, const float* xyz, std::size_t n, const glm::vec4& color);
};

// a unit sphere (positions double as normals), for the ellipsoid
struct SphereMesh {
	std::vector<float> xyz;
	std::vector<std::uint32_t> indices;
	explicit SphereMesh(int stacks = 30, int slices = 30);
};
