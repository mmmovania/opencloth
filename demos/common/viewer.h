// Last modified: 31 December 2026
// demos/common/viewer.h: the little that every program in demos/ needs to
// show a cloth, so that each main.cpp is only about its method: a GLFW
// window with OpenGL 3.3, an orbit camera, line drawing, the demos' scene
// (the ground and the ellipsoid) and dragging a particle with the mouse.
//
//   Viewer viewer;
//   if (!viewer.Open("OpenCloth: my method")) return 1;
//   while (viewer.NextFrame()) {          // false when the window closes
//       ... step the simulation by viewer.FrameSeconds() ...
//       viewer.Draw(cloth, ellipsoid);
//   }
//
// Mouse: left drag on the cloth pulls a particle (Drag()), left drag
// elsewhere turns the camera, right drag moves it, the wheel zooms. Esc quits.
// Command line: --frames N quits after N frames of exactly 1/60 s, and
// --screenshot file.ppm saves the last one (for running without a person).
#pragma once

#include <GL/glew.h>
#include <GLFW/glfw3.h>

#include "opencloth/cloth.h"
#include "opencloth/colliders.h"
#include "opencloth/interaction.h"
#include "opencloth/vec3.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <vector>

// The scene of the 0.1 demos: a 4 m cloth of 20 x 20 quads at y = 5, held at
// its two corners on the z = 0 side, above the ellipsoid
inline opencloth::Cloth DemoCloth() {
	opencloth::Cloth cloth = opencloth::MakeGrid(opencloth::GridDesc());
	cloth.Pin(0);
	cloth.Pin(20);
	return cloth;
}

// the demos' ellipsoid: a unit sphere moved to (0, 2, 0), turned 45 degrees
// about x and flattened to half its depth. radius a little over 1 keeps the
// cloth off it, so that its triangles do not cut into it between the particles.
inline opencloth::Ellipsoid DemoEllipsoid(float radius = 1.05f) {
	const float c = std::cos(3.14159265f / 4), s = std::sin(3.14159265f / 4);
	const float t[16] = { 1, 0, 0, 0, 0, c, s, 0, 0, -s * 0.5f, c * 0.5f, 0, 0, 2, 0, 1 };
	const float i[16] = { 1, 0, 0, 0, 0, c, -2 * s, 0, 0, s, 2 * c, 0, 0, -2 * c, 4 * s, 1 };
	opencloth::Ellipsoid e;
	for (int k = 0; k < 16; k++) { e.transform.m[k] = t[k]; e.inverse.m[k] = i[k]; }
	e.radius = radius;
	return e;
}

// the particle the mouse drags (index -1: none), and where the mouse is
struct Drag {
	int index = -1;
	int piece = -1;		// which of several pieces (UpdateDrag with a list), else 0
	opencloth::Vec3 target;
};

class Viewer {
public:
	bool Open(const char* title, int argc = 0, char** argv = nullptr) {
		for (int i = 1; i + 1 < argc; i++) {
			if (!std::strcmp(argv[i], "--frames")) max_frames_ = std::atoi(argv[++i]);
			else if (!std::strcmp(argv[i], "--screenshot")) screenshot_ = argv[++i];
		}
		if (!glfwInit())
			return false;
		glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
		glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
		glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
		glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_TRUE);	// macOS
		glfwWindowHint(GLFW_SAMPLES, 4);
		title_ = title;
		window_ = glfwCreateWindow(1024, 768, title, nullptr, nullptr);
		if (!window_) {
			std::fprintf(stderr, "Could not open an OpenGL 3.3 window.\n");
			return false;
		}
		glfwMakeContextCurrent(window_);
		glfwSwapInterval(1);
		glfwSetWindowUserPointer(window_, this);
		glfwSetScrollCallback(window_, [](GLFWwindow* w, double, double dy) {
			static_cast<Viewer*>(glfwGetWindowUserPointer(w))->distance_ *= std::pow(0.9f, float(dy));
		});
		glewExperimental = GL_TRUE;
		if (glewInit() != GLEW_OK)
			return false;
		glGetError();
		return CreateShader();
	}

	~Viewer() {
		if (window_) {
			glDeleteProgram(program_);
			glDeleteProgram(surface_program_);
			glDeleteBuffers(1, &surface_vbo_);
			glDeleteBuffers(1, &surface_ebo_);
			glDeleteVertexArrays(1, &surface_vao_);
			glDeleteBuffers(1, &vbo_);
			glDeleteVertexArrays(1, &vao_);
			glfwDestroyWindow(window_);
		}
		glfwTerminate();
	}

	// shows the last frame, reads the mouse; false when it is time to quit
	bool NextFrame() {
		if (frame_ > 0) {
			if (max_frames_ && frame_ >= max_frames_) {
				if (!screenshot_.empty()) SaveScreenshot();
				return false;
			}
			glfwSwapBuffers(window_);
		}
		frame_++;
		glfwPollEvents();
		if (glfwWindowShouldClose(window_) || glfwGetKey(window_, GLFW_KEY_ESCAPE) == GLFW_PRESS)
			return false;
		const double now = glfwGetTime();
		frame_seconds_ = max_frames_ ? 1.0 / 60.0 : now - last_time_;
		last_time_ = now;
		double x, y;
		glfwGetCursorPos(window_, &x, &y);
		mouse_dx_ = float(x - mouse_x_); mouse_dy_ = float(y - mouse_y_);
		mouse_x_ = x; mouse_y_ = y;
		if (!dragging_ && glfwGetMouseButton(window_, GLFW_MOUSE_BUTTON_LEFT) == GLFW_PRESS && turning_) {
			yaw_ -= 0.3f * mouse_dx_;
			pitch_ = std::fmax(-89.0f, std::fmin(89.0f, pitch_ + 0.3f * mouse_dy_));
		}
		if (glfwGetMouseButton(window_, GLFW_MOUSE_BUTTON_RIGHT) == GLFW_PRESS) {
			const float k = distance_ * 0.0015f;
			target_ = target_ - (k * mouse_dx_) * right_ + (k * mouse_dy_) * up_;
		}
		return true;
	}

	// the time the last frame took (s)
	double FrameSeconds() const { return frame_seconds_; }

	// Dragging a particle: on a left press over the cloth the particle under
	// the mouse is picked; while the button is held, its target follows the
	// mouse at the same distance from the camera. A press elsewhere turns the
	// camera instead.
	const Drag& UpdateDrag(const opencloth::ParticleData& p, float pick_radius) {
		const opencloth::ParticleData* one[1] = { &p };
		return UpdateDrag(one, 1, pick_radius);
	}
	// the same over several pieces of cloth: the nearest particle under the
	// mouse of any of them, and in Drag::piece which piece it is in
	const Drag& UpdateDrag(const opencloth::ParticleData* const* pieces, std::size_t count, float pick_radius) {
		const bool down = glfwGetMouseButton(window_, GLFW_MOUSE_BUTTON_LEFT) == GLFW_PRESS;
		opencloth::Vec3 origin, dir;
		Ray(origin, dir);
		if (down && !was_down_) {
			opencloth::Real depth = 0;
			drag_.index = drag_.piece = -1;
			for (std::size_t k = 0; k < count; k++) {
				opencloth::Real d = 0;
				const int i = opencloth::PickParticleOnRay(*pieces[k], origin, dir, pick_radius, &d);
				if (i != -1 && (drag_.index == -1 || d < depth)) {
					drag_.index = i;
					drag_.piece = int(k);
					depth = d;
				}
			}
			dragging_ = drag_.index != -1;
			turning_ = !dragging_;
			drag_depth_ = depth;
		}
		if (!down) {
			drag_.index = drag_.piece = -1;
			dragging_ = turning_ = false;
		}
		if (dragging_)
			drag_.target = origin + drag_depth_ * dir;
		was_down_ = down;
		return drag_;
	}

	// the ground, the ellipsoid (as a wire frame) and the cloth's edges
	void Draw(const opencloth::Cloth& cloth, const opencloth::Ellipsoid& ellipsoid, bool show_ellipsoid = true) {
		DrawScene(ellipsoid, show_ellipsoid);
		const opencloth::ParticleData& p = cloth.particles;
		for (std::size_t e = 0; e < cloth.num_edges(); e++) {
			const std::uint32_t a = cloth.edges[2 * e], b = cloth.edges[2 * e + 1];
			Line(opencloth::Vec3(p.x[a], p.y[a], p.z[a]), opencloth::Vec3(p.x[b], p.y[b], p.z[b]));
		}
		DrawLines(0.9f, 0.5f, 0.3f);
		if (drag_.index != -1) {
			const int i = drag_.index;
			DrawMouseSpring(opencloth::Vec3(p.x[i], p.y[i], p.z[i]));
		}
	}

	// the ground and the ellipsoid only, for a demo that draws its cloth itself
	// (with ViewProjection())
	void DrawScene(const opencloth::Ellipsoid& ellipsoid, bool show_ellipsoid = true) {
		last_panels_.clear();
		int w, h;
		glfwGetFramebufferSize(window_, &w, &h);
		glViewport(0, 0, w, h);
		glClearColor(0.18f, 0.2f, 0.24f, 1);
		glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
		glEnable(GL_DEPTH_TEST);
		SetCamera(float(w) / float(h > 0 ? h : 1));

		lines_.clear();
		for (int i = -10; i <= 10; i++) {		// 1 m squares
			Line(opencloth::Vec3(float(i), 0, -10), opencloth::Vec3(float(i), 0, 10));
			Line(opencloth::Vec3(-10, 0, float(i)), opencloth::Vec3(10, 0, float(i)));
		}
		DrawLines(0.45f, 0.45f, 0.45f);
		if (!show_ellipsoid)
			return;

		// the ellipsoid itself (radius 1), as rings of latitude and longitude
		const float pi = 3.14159265f;
		for (int a = 0; a < 12; a++)
			for (int b = 0; b < 24; b++) {
				const float t0 = pi * a / 12, t1 = pi * (a + 1) / 12, p0 = 2 * pi * b / 24, p1 = 2 * pi * (b + 1) / 24;
				const opencloth::Vec3 q(std::sin(t0) * std::cos(p0), std::cos(t0), std::sin(t0) * std::sin(p0));
				Line(ellipsoid.transform.Transform(q, 1), ellipsoid.transform.Transform(
					opencloth::Vec3(std::sin(t1) * std::cos(p0), std::cos(t1), std::sin(t1) * std::sin(p0)), 1));
				Line(ellipsoid.transform.Transform(q, 1), ellipsoid.transform.Transform(
					opencloth::Vec3(std::sin(t0) * std::cos(p1), std::cos(t0), std::sin(t0) * std::sin(p1)), 1));
			}
		DrawLines(0.55f, 0.55f, 0.62f);
	}

	// Panels (a figure's grid of pictures, PaperSceneView): ClearWindow, then
	// for each panel Panel(), which draws into its own part of the window,
	// cleared to (r, g, b), with a camera of the view's distance, yaw and
	// pitch looking at 'target'; EndPanels after the last. The panels are
	// 'aspect' wide to 1 high, 'columns' to a row, the grid centred in the
	// window with a margin of a few pixels; the mouse's ray (picking) comes
	// from the panel it is over.
	// the window's width over its height
	float WindowAspect() const {
		int w, h;
		glfwGetFramebufferSize(window_, &w, &h);
		return float(w) / float(h > 0 ? h : 1);
	}
	void ClearWindow(float r, float g, float b) {
		int w, h;
		glfwGetFramebufferSize(window_, &w, &h);
		glDisable(GL_SCISSOR_TEST);
		glViewport(0, 0, w, h);
		glClearColor(r, g, b, 1);
		glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
		panels_.clear();
	}
	void Panel(int index, int columns, int rows, float aspect, const opencloth::Vec3& target, float r, float g, float b) {
		int w, h, ww, wh;
		glfwGetFramebufferSize(window_, &w, &h);
		glfwGetWindowSize(window_, &ww, &wh);
		const float gap = 6.0f * float(w) / float(ww > 0 ? ww : 1);		// between the panels, in pixels
		const float cell_w = std::min((float(w) - gap) / float(columns), ((float(h) - gap) / float(rows)) * aspect);
		const float cell_h = cell_w / aspect;
		const float x0 = (float(w) - cell_w * float(columns)) / 2, y0 = (float(h) - cell_h * float(rows)) / 2;		// the grid's corner, bottom left
		const int c = index % columns, row = index / columns;
		const int x = int(x0 + float(c) * cell_w + gap / 2), y = int(y0 + float(rows - 1 - row) * cell_h + gap / 2);
		const int pw = int(cell_w - gap), ph = int(cell_h - gap);
		glEnable(GL_SCISSOR_TEST);
		glViewport(x, y, pw, ph);
		glScissor(x, y, pw, ph);
		glClearColor(r, g, b, 1);
		glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
		glEnable(GL_DEPTH_TEST);
		const opencloth::Vec3 saved = target_;
		target_ = target;
		SetCamera(float(pw) / float(ph > 0 ? ph : 1));
		target_ = saved;
		// for the mouse: the panel in the window's coordinates (from the top left)
		PanelCamera cam;
		cam.x0 = float(x) / float(w); cam.x1 = float(x + pw) / float(w);
		cam.y0 = 1 - float(y + ph) / float(h); cam.y1 = 1 - float(y) / float(h);
		cam.eye = eye_; cam.forward = forward_; cam.right = right_; cam.up = up_; cam.aspect = aspect_;
		panels_.push_back(cam);
	}
	void EndPanels() {
		int w, h;
		glfwGetFramebufferSize(window_, &w, &h);
		glDisable(GL_SCISSOR_TEST);
		glViewport(0, 0, w, h);
		last_panels_ = panels_;
	}

	// the mouse spring, from the dragged particle at 'from' to the mouse
	void DrawMouseSpring(const opencloth::Vec3& from) {
		Line(from, drag_.target);
		DrawLines(0, 1, 1);
	}

	// the cloth's triangles, lit from above and in front, both sides: one
	// colour (r, g, b) per particle; the back faces darker, or in 'back' if
	// given (three floats). With a texture (CreateTexture()) and uv (u, v per
	// particle), the colours multiply the texture's.
	void DrawSurface(const opencloth::Cloth& cloth, const std::vector<float>& colors, const float* back = nullptr,
	                 GLuint texture = 0, const float* uv = nullptr) {
		const opencloth::ParticleData& p = cloth.particles;
		const std::size_t n = p.size();
		std::vector<opencloth::Vec3> normals(n, opencloth::Vec3(0, 0, 0));
		for (std::size_t t = 0; t < cloth.num_triangles(); t++) {
			const std::uint32_t a = cloth.triangles[3 * t], b = cloth.triangles[3 * t + 1], c = cloth.triangles[3 * t + 2];
			const opencloth::Vec3 pa(p.x[a], p.y[a], p.z[a]), pb(p.x[b], p.y[b], p.z[b]), pc(p.x[c], p.y[c], p.z[c]);
			const opencloth::Vec3 nrm = opencloth::Cross(pb - pa, pc - pa);
			normals[a] += nrm; normals[b] += nrm; normals[c] += nrm;
		}
		surface_.clear();
		for (std::size_t i = 0; i < n; i++) {
			const opencloth::Real len = opencloth::Length(normals[i]);
			const opencloth::Vec3 nrm = len > 0 ? normals[i] / len : opencloth::Vec3(0, 1, 0);
			surface_.insert(surface_.end(), { float(p.x[i]), float(p.y[i]), float(p.z[i]), float(nrm.x), float(nrm.y), float(nrm.z),
			                                  colors[3 * i], colors[3 * i + 1], colors[3 * i + 2], uv ? uv[2 * i] : 0.0f, uv ? uv[2 * i + 1] : 0.0f });
		}
		glUseProgram(surface_program_);
		glUniformMatrix4fv(surface_mvp_, 1, GL_FALSE, view_projection_);
		glUniform3f(surface_back_, back ? back[0] : -1.0f, back ? back[1] : 0.0f, back ? back[2] : 0.0f);
		const bool textured = texture != 0 && uv != nullptr;
		glUniform1i(surface_textured_, textured ? 1 : 0);
		glActiveTexture(GL_TEXTURE0);
		glBindTexture(GL_TEXTURE_2D, textured ? texture : 0);
		glBindVertexArray(surface_vao_);
		glBindBuffer(GL_ARRAY_BUFFER, surface_vbo_);
		glBufferData(GL_ARRAY_BUFFER, GLsizeiptr(surface_.size() * sizeof(float)), surface_.data(), GL_STREAM_DRAW);
		glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, surface_ebo_);
		glBufferData(GL_ELEMENT_ARRAY_BUFFER, GLsizeiptr(cloth.triangles.size() * sizeof(std::uint32_t)), cloth.triangles.data(),
		             GL_STREAM_DRAW);
		glDrawElements(GL_TRIANGLES, GLsizei(cloth.triangles.size()), GL_UNSIGNED_INT, nullptr);
		glBindVertexArray(vao_);
	}

	// the camera: it looks at 'target' from 'distance' metres, turned by yaw
	// and pitch (degrees)
	void SetTitle(const char* title) { glfwSetWindowTitle(window_, title); }
	// "Compiling shaders..." in the middle of the window (and in its title),
	// shown before the GPU demos create their passes and compile them
	// (gpu_precompile.h's WarmUpNewPrograms()); EndNotice() puts the title back
	void ShowNotice() {
		glfwSetWindowTitle(window_, (title_ + " - compiling shaders...").c_str());
		int w, h;
		glfwGetFramebufferSize(window_, &w, &h);
		glViewport(0, 0, w, h);
		glClearColor(0.18f, 0.2f, 0.24f, 1.0f);
		glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
		DrawText("Compiling shaders...", w, h);
		glfwSwapBuffers(window_);
		glfwPollEvents();
	}
	void EndNotice() { glfwSetWindowTitle(window_, title_.c_str()); }

	void GetView(opencloth::Vec3& target, float& distance, float& yaw, float& pitch) const {
		target = target_;
		distance = distance_;
		yaw = yaw_;
		pitch = pitch_;
	}
	void SetView(const opencloth::Vec3& target, float distance, float yaw, float pitch) {
		target_ = target;
		distance_ = distance;
		yaw_ = yaw;
		pitch_ = pitch;
	}

	// an RGB texture of w x h texels (rgb: 3 bytes a texel, the top row first,
	// so that v = 0 is the image's top), mipmapped, repeating; the caller
	// deletes it with glDeleteTextures
	GLuint CreateTexture(const std::vector<unsigned char>& rgb, int w, int h) {
		GLuint t = 0;
		glGenTextures(1, &t);
		glBindTexture(GL_TEXTURE_2D, t);
		glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
		glTexImage2D(GL_TEXTURE_2D, 0, GL_RGB8, w, h, 0, GL_RGB, GL_UNSIGNED_BYTE, rgb.data());
		glGenerateMipmap(GL_TEXTURE_2D);
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR_MIPMAP_LINEAR);
		glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
		glBindTexture(GL_TEXTURE_2D, 0);
		return t;
	}

	// lines: pairs of points (x, y, z each), in one colour
	void DrawLineList(const std::vector<float>& xyz, float r, float g, float b) {
		lines_ = xyz;
		DrawLines(r, g, b);
	}

	// true once when a key (GLFW_KEY_...) goes down
	bool KeyPressed(int key) {
		const bool down = glfwGetKey(window_, key) == GLFW_PRESS;
		bool& was = keys_[key];
		const bool pressed = down && !was;
		was = down;
		return pressed;
	}

	// projection * view of the last DrawScene(), column major
	const float* ViewProjection() const { return view_projection_; }

private:
	GLFWwindow* window_ = nullptr;
	GLuint program_ = 0, vao_ = 0, vbo_ = 0;
	GLint mvp_ = -1, color_ = -1;
	float view_projection_[16] = { 0 };
	std::vector<float> lines_;
	int frame_ = 0, max_frames_ = 0;
	std::string screenshot_;
	std::string title_;
	double last_time_ = 0, frame_seconds_ = 1.0 / 60.0, mouse_x_ = 0, mouse_y_ = 0;
	float mouse_dx_ = 0, mouse_dy_ = 0;
	bool was_down_ = false, dragging_ = false, turning_ = false;
	std::map<int, bool> keys_;		// KeyPressed(): which keys were down
	GLuint surface_program_ = 0, surface_vao_ = 0, surface_vbo_ = 0, surface_ebo_ = 0;	// DrawSurface()
	GLint surface_mvp_ = -1, surface_back_ = -1, surface_textured_ = -1;
	std::vector<float> surface_;
	Drag drag_;
	opencloth::Real drag_depth_ = 0;

	// the camera orbits target_ at distance_
	opencloth::Vec3 target_ = opencloth::Vec3(0, 2.2f, 0.8f);
	float yaw_ = 55, pitch_ = 18, distance_ = 10, fov_ = 45;
	opencloth::Vec3 eye_, forward_, right_, up_;
	float aspect_ = 1;
	struct PanelCamera {
		float x0 = 0, y0 = 0, x1 = 0, y1 = 0;		// in the window, 0..1 from the top left
		opencloth::Vec3 eye, forward, right, up;
		float aspect = 1;
	};
	std::vector<PanelCamera> panels_, last_panels_;		// this frame's, the last drawn


	void Line(const opencloth::Vec3& a, const opencloth::Vec3& b) {
		// the core computes in double; OpenGL draws floats
		lines_.insert(lines_.end(), { float(a.x), float(a.y), float(a.z), float(b.x), float(b.y), float(b.z) });
	}

	// 'text' in a 5 x 8 pixel font, 3 screen pixels a font pixel, centred in a
	// w x h window (the font 5 x 8 with a descender): the letters of "Compiling shaders..." only (others are
	// left blank)
	void DrawText(const char* text, int w, int h) { DrawTextAt(text, w, h, 0.0f, 4.0f * 2.0f * 3.0f / float(h > 0 ? h : 1), 3, 0.85f, 0.85f, 0.85f); }
	// a line of text in the viewport (w x h pixels), centred on x (-1..1)
	// with its top at y (-1..1), 'scale' pixels a font pixel; the letters
	// the notices and the panels' labels use (PaperSceneView). Leaves the
	// depth test off and the line shader's matrix the identity.
	void DrawTextAt(const char* text, int w, int h, float x_centre, float y_top, int scale, float r, float g, float b) {
		struct Glyph { char c; const char* rows[8]; };		// 7 rows above the baseline, 1 below
		static const Glyph kGlyphs[] = {
			{ 'C', { "01110", "10001", "10000", "10000", "10000", "10001", "01110", "00000" } },
			{ 'A', { "01110", "10001", "10001", "11111", "10001", "10001", "10001", "00000" } },		// AVBD's figure's labels
			{ 'V', { "10001", "10001", "10001", "10001", "10001", "01010", "00100", "00000" } },
			{ ',', { "00000", "00000", "00000", "00000", "00000", "01100", "00100", "01000" } },
			{ 'o', { "00000", "00000", "01110", "10001", "10001", "10001", "01110", "00000" } },
			{ 'm', { "00000", "00000", "11010", "10101", "10101", "10101", "10101", "00000" } },
			{ 'p', { "00000", "00000", "11110", "10001", "10001", "11110", "10000", "10000" } },
			{ 'i', { "00100", "00000", "01100", "00100", "00100", "00100", "01110", "00000" } },
			{ 'l', { "01100", "00100", "00100", "00100", "00100", "00100", "01110", "00000" } },
			{ 'n', { "00000", "00000", "10110", "11001", "10001", "10001", "10001", "00000" } },
			{ 'u', { "00000", "00000", "10001", "10001", "10001", "10011", "01101", "00000" } },
			{ 'f', { "00110", "01001", "01000", "11100", "01000", "01000", "01000", "00000" } },
			{ 'v', { "00000", "00000", "10001", "10001", "10001", "01010", "00100", "00000" } },
			{ 'g', { "00000", "00000", "01111", "10001", "10001", "01111", "00001", "01110" } },
			{ 's', { "00000", "00000", "01111", "10000", "01110", "00001", "11110", "00000" } },
			{ 'h', { "10000", "10000", "10110", "11001", "10001", "10001", "10001", "00000" } },
			{ 'a', { "00000", "00000", "01110", "00001", "01111", "10001", "01111", "00000" } },
			{ 'd', { "00001", "00001", "01101", "10011", "10001", "10001", "01111", "00000" } },
			{ 'e', { "00000", "00000", "01110", "10001", "11111", "10000", "01110", "00000" } },
			{ 'r', { "00000", "00000", "10110", "11001", "10000", "10000", "10000", "00000" } },
			{ 't', { "01000", "01000", "11100", "01000", "01000", "01001", "00110", "00000" } },
			{ 'k', { "10000", "10000", "10010", "10100", "11000", "10100", "10010", "00000" } },
			{ '%', { "11000", "11001", "00010", "00100", "01000", "10011", "00011", "00000" } },
			{ '.', { "00000", "00000", "00000", "00000", "00000", "01100", "01100", "00000" } },
			{ ':', { "00000", "01100", "01100", "00000", "01100", "01100", "00000", "00000" } },
			{ 'P', { "11110", "10001", "10001", "11110", "10000", "10000", "10000", "00000" } },
			{ 'B', { "11110", "10001", "10001", "11110", "10001", "10001", "11110", "00000" } },
			{ 'D', { "11100", "10010", "10001", "10001", "10001", "10010", "11100", "00000" } },
			{ 'X', { "10001", "10001", "01010", "00100", "01010", "10001", "10001", "00000" } },
			{ '0', { "01110", "10001", "10011", "10101", "11001", "10001", "01110", "00000" } },
			{ '1', { "00100", "01100", "00100", "00100", "00100", "00100", "01110", "00000" } },
			{ '2', { "01110", "10001", "00001", "00010", "00100", "01000", "11111", "00000" } },
			{ '3', { "11111", "00010", "00100", "00010", "00001", "10001", "01110", "00000" } },
			{ '4', { "00010", "00110", "01010", "10010", "11111", "00010", "00010", "00000" } },
			{ '5', { "11111", "10000", "11110", "00001", "00001", "10001", "01110", "00000" } },
			{ '6', { "00110", "01000", "10000", "11110", "10001", "10001", "01110", "00000" } },
			{ '7', { "11111", "00001", "00010", "00100", "01000", "01000", "01000", "00000" } },
			{ '8', { "01110", "10001", "10001", "01110", "10001", "10001", "01110", "00000" } },
			{ '9', { "01110", "10001", "10001", "01111", "00001", "00010", "01100", "00000" } },
		};
		const int n = int(std::strlen(text));
		const float px = 2.0f * float(scale) / float(w > 0 ? w : 1), py = 2.0f * float(scale) / float(h > 0 ? h : 1);
		const float x0 = x_centre - 0.5f * float(6 * n - 1) * px, y0 = y_top;		// the top left corner
		std::vector<float> quads;
		for (int k = 0; k < n; k++)
			for (const Glyph& g : kGlyphs) {
				if (g.c != text[k]) continue;
				for (int row = 0; row < 8; row++)
					for (int col = 0; col < 5; col++) {
						if (g.rows[row][col] != '1') continue;
						const float x = x0 + float(6 * k + col) * px, y = y0 - float(row) * py;
						quads.insert(quads.end(), { x, y, 0, x + px, y, 0, x + px, y - py, 0, x, y, 0, x + px, y - py, 0, x, y - py, 0 });
					}
			}
		static const float kIdentity[16] = { 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1 };
		glDisable(GL_DEPTH_TEST);
		glUseProgram(program_);
		glUniformMatrix4fv(mvp_, 1, GL_FALSE, kIdentity);		// SetCamera() sets the camera's again
		glUniform3f(color_, r, g, b);
		glBindVertexArray(vao_);
		glBindBuffer(GL_ARRAY_BUFFER, vbo_);
		glBufferData(GL_ARRAY_BUFFER, GLsizeiptr(quads.size() * sizeof(float)), quads.data(), GL_STREAM_DRAW);
		glDrawArrays(GL_TRIANGLES, 0, GLsizei(quads.size() / 3));
	}
public:
	// a label at the top of the panel Panel() last set up, in the middle
	void PanelLabel(const char* text, float r = 0.92f, float g = 0.92f, float b = 0.92f) {
		GLint vp[4];
		glGetIntegerv(GL_VIEWPORT, vp);
		const int scale = vp[3] > 300 ? 2 : 1;
		DrawTextAt(text, vp[2], vp[3], 0.0f, 1.0f - 2.0f * float(6 * scale) / float(vp[3] > 0 ? vp[3] : 1), scale, r, g, b);
		glEnable(GL_DEPTH_TEST);
	}
	// a frame round the panel Panel() last set up, one pixel wide, in its
	// edge pixels; leaves the line shader's matrix the identity
	void PanelFrame(float r, float g, float b) {
		GLint vp[4];
		glGetIntegerv(GL_VIEWPORT, vp);
		const float x = 1.0f - 1.0f / float(vp[2] > 0 ? vp[2] : 1), y = 1.0f - 1.0f / float(vp[3] > 0 ? vp[3] : 1);		// the edge pixels' centres
		static const float kIdentity[16] = { 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1 };
		glDisable(GL_DEPTH_TEST);
		glUseProgram(program_);
		glUniformMatrix4fv(mvp_, 1, GL_FALSE, kIdentity);
		lines_ = { -x, -y, 0, x, -y, 0, x, -y, 0, x, y, 0, x, y, 0, -x, y, 0, -x, y, 0, -x, -y, 0 };
		DrawLines(r, g, b);
		glEnable(GL_DEPTH_TEST);
	}

private:

	void DrawLines(float r, float g, float b) {
		glUseProgram(program_);
		glUniform3f(color_, r, g, b);
		glBindVertexArray(vao_);
		glBindBuffer(GL_ARRAY_BUFFER, vbo_);
		glBufferData(GL_ARRAY_BUFFER, GLsizeiptr(lines_.size() * sizeof(float)), lines_.data(), GL_STREAM_DRAW);
		glDrawArrays(GL_LINES, 0, GLsizei(lines_.size() / 3));
		lines_.clear();
	}

	// the camera's frame, and the matrix projection * view for the shader
	void SetCamera(float aspect) {
		using opencloth::Vec3;
		aspect_ = aspect;
		const float yaw = yaw_ * 3.14159265f / 180, pitch = pitch_ * 3.14159265f / 180;
		eye_ = target_ + distance_ * Vec3(std::sin(yaw) * std::cos(pitch), std::sin(pitch), std::cos(yaw) * std::cos(pitch));
		forward_ = opencloth::Normalize(target_ - eye_);
		right_ = opencloth::Normalize(opencloth::Cross(forward_, Vec3(0, 1, 0)));
		up_ = opencloth::Cross(right_, forward_);
		// the view matrix (as gluLookAt) and the projection (as gluPerspective),
		// both column major, and their product
		const Vec3 &r = right_, &u = up_, &b = forward_;
		const opencloth::Real view[16] = { r.x, u.x, -b.x, 0, r.y, u.y, -b.y, 0, r.z, u.z, -b.z, 0,
		                         -opencloth::Dot(r, eye_), -opencloth::Dot(u, eye_), opencloth::Dot(b, eye_), 1 };
		const float f = 1.0f / std::tan(fov_ * 3.14159265f / 360), n = 0.1f, fa = 1000.0f;
		opencloth::Real proj[16] = { 0 };
		proj[0] = f / aspect; proj[5] = f;
		proj[10] = -(fa + n) / (fa - n); proj[11] = -1; proj[14] = -2 * fa * n / (fa - n);
		float m[16];
		for (int c = 0; c < 4; c++)
			for (int row = 0; row < 4; row++) {
				opencloth::Real sum = 0;
				for (int k = 0; k < 4; k++) sum += proj[4 * k + row] * view[4 * c + k];
				m[4 * c + row] = float(sum);		// OpenGL takes floats
			}
		std::copy(m, m + 16, view_projection_);
		glUseProgram(program_);
		glUniformMatrix4fv(mvp_, 1, GL_FALSE, m);
	}

	// the ray from the eye through the mouse (with panels, from the camera of
	// the panel the mouse is over, as the last frame drew them)
	void Ray(opencloth::Vec3& origin, opencloth::Vec3& dir) const {
		int w, h;
		glfwGetWindowSize(window_, &w, &h);
		const float t = std::tan(fov_ * 3.14159265f / 360);
		const float fx = float(mouse_x_ / w), fy = float(mouse_y_ / h);
		for (const PanelCamera& c : last_panels_) {
			if (fx < c.x0 || fx > c.x1 || fy < c.y0 || fy > c.y1) continue;
			const float x = 2 * (fx - c.x0) / (c.x1 - c.x0) - 1, y = 1 - 2 * (fy - c.y0) / (c.y1 - c.y0);
			origin = c.eye;
			dir = opencloth::Normalize(c.forward + (x * t * c.aspect) * c.right + (y * t) * c.up);
			return;
		}
		const float x = float(2 * mouse_x_ / w - 1), y = float(1 - 2 * mouse_y_ / h);
		origin = eye_;
		dir = opencloth::Normalize(forward_ + (x * t * aspect_) * right_ + (y * t) * up_);
	}

	bool CreateShader() {
		const char* vs = "#version 330 core\nlayout(location = 0) in vec3 p;\nuniform mat4 mvp;\n"
		                 "void main() { gl_Position = mvp * vec4(p, 1.0); }\n";
		const char* fs = "#version 330 core\nuniform vec3 color;\nout vec4 frag;\n"
		                 "void main() { frag = vec4(color, 1.0); }\n";
		GLuint v = glCreateShader(GL_VERTEX_SHADER), f = glCreateShader(GL_FRAGMENT_SHADER);
		glShaderSource(v, 1, &vs, nullptr); glCompileShader(v);
		glShaderSource(f, 1, &fs, nullptr); glCompileShader(f);
		program_ = glCreateProgram();
		glAttachShader(program_, v); glAttachShader(program_, f);
		glLinkProgram(program_);
		glDeleteShader(v); glDeleteShader(f);
		GLint ok = 0;
		glGetProgramiv(program_, GL_LINK_STATUS, &ok);
		if (!ok) { std::fprintf(stderr, "The shaders did not compile.\n"); return false; }
		mvp_ = glGetUniformLocation(program_, "mvp");
		color_ = glGetUniformLocation(program_, "color");
		glGenVertexArrays(1, &vao_);
		glGenBuffers(1, &vbo_);
		glBindVertexArray(vao_);
		glBindBuffer(GL_ARRAY_BUFFER, vbo_);
		glEnableVertexAttribArray(0);
		glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 0, nullptr);
		return CreateSurfaceShader();
	}

	// DrawSurface(): position, normal and colour per vertex; two-sided light
	bool CreateSurfaceShader() {
		const char* vs = "#version 330 core\nlayout(location = 0) in vec3 p;\nlayout(location = 1) in vec3 n;\n"
		                 "layout(location = 2) in vec3 c;\nlayout(location = 3) in vec2 t;\nuniform mat4 mvp;\nout vec3 normal, color;\nout vec2 uv;\n"
		                 "void main() { normal = n; color = c; uv = t; gl_Position = mvp * vec4(p, 1.0); }\n";
		const char* fs = "#version 330 core\nin vec3 normal, color;\nin vec2 uv;\nuniform vec3 back;\nuniform bool textured;\n"
		                 "uniform sampler2D tex;\nout vec4 frag;\n"
		                 "void main() {\n"
		                 "  vec3 n = normalize(normal);\n"
		                 "  if (!gl_FrontFacing) n = -n;\n"
		                 "  vec3 c = textured ? color * texture(tex, uv).rgb : color;\n"
		                 "  vec3 base = gl_FrontFacing ? c : (back.r >= 0.0 ? back : 0.7 * c);\n"
		                 "  float d = max(dot(n, normalize(vec3(0.3, 1.0, 0.6))), 0.0) + 0.3 * max(dot(n, normalize(vec3(-0.5, 0.2, -0.8))), 0.0);\n"
		                 "  frag = vec4(base * (0.3 + 0.7 * d), 1.0);\n}\n";
		GLuint v = glCreateShader(GL_VERTEX_SHADER), f = glCreateShader(GL_FRAGMENT_SHADER);
		glShaderSource(v, 1, &vs, nullptr); glCompileShader(v);
		glShaderSource(f, 1, &fs, nullptr); glCompileShader(f);
		surface_program_ = glCreateProgram();
		glAttachShader(surface_program_, v); glAttachShader(surface_program_, f);
		glLinkProgram(surface_program_);
		glDeleteShader(v); glDeleteShader(f);
		GLint ok = 0;
		glGetProgramiv(surface_program_, GL_LINK_STATUS, &ok);
		if (!ok) { std::fprintf(stderr, "The surface shaders did not compile.\n"); return false; }
		surface_mvp_ = glGetUniformLocation(surface_program_, "mvp");
		surface_back_ = glGetUniformLocation(surface_program_, "back");
		surface_textured_ = glGetUniformLocation(surface_program_, "textured");
		glGenVertexArrays(1, &surface_vao_);
		glGenBuffers(1, &surface_vbo_);
		glGenBuffers(1, &surface_ebo_);
		glBindVertexArray(surface_vao_);
		glBindBuffer(GL_ARRAY_BUFFER, surface_vbo_);
		for (GLuint k = 0; k < 4; k++) {		// position, normal, colour, texture coordinates
			glEnableVertexAttribArray(k);
			glVertexAttribPointer(k, k < 3 ? 3 : 2, GL_FLOAT, GL_FALSE, 11 * sizeof(float), reinterpret_cast<const void*>(std::size_t(3 * k) * sizeof(float)));
		}
		glBindVertexArray(vao_);
		return true;
	}

	void SaveScreenshot() {
		int w, h;
		glfwGetFramebufferSize(window_, &w, &h);
		std::vector<unsigned char> rgb(std::size_t(w) * std::size_t(h) * 3);
		glPixelStorei(GL_PACK_ALIGNMENT, 1);
		glReadPixels(0, 0, w, h, GL_RGB, GL_UNSIGNED_BYTE, rgb.data());
		if (FILE* f = std::fopen(screenshot_.c_str(), "wb")) {
			std::fprintf(f, "P6\n%d %d\n255\n", w, h);
			for (int y = h - 1; y >= 0; y--)
				std::fwrite(&rgb[std::size_t(y) * std::size_t(w) * 3], 1, std::size_t(w) * 3, f);
			std::fclose(f);
		}
	}
};
