// Last modified: 23 December 2026
// demos/common/gpu_debug.h: a debug view of the GPU methods' float textures
// (positions, velocities, the solvers' vectors, sort keys, distance fields):
// a texture, or a slice of a 3D one, coloured into an 8-bit texture to show
// (ImGui::Image in the app), with the float values of a texel read back for a
// tooltip. The colourings:
//   - xyz as rgb: each of the first three channels from its own range to [0, 1]
//   - length: |xyz| from [lo, hi] on a colour map (viridis)
//   - channel: one channel from [lo, hi] on the colour map
//   - signed: one channel, blue below zero and red above, white at zero, to
//     +-max(|lo|, |hi|), with the zero level drawn black (distance fields)
// 'Range' finds lo and hi from the texture itself (read back: a debug tool,
// not for every frame of a timing run). The web app has the same in
// web/app/gpu_debug.js. OpenGL 3.3 core, GLEW.
#pragma once

#include "gpu_cloth.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace gpu_debug {

enum class Colouring { XyzAsRgb = 0, Length = 1, Channel = 2, Signed = 3 };
inline const char* const* ColouringNames() {
	static const char* const names[] = { "xyz as rgb", "length of xyz", "one channel", "signed (one channel)" };
	return names;
}

// one texture a method shows: a 2D texture of w x h texels, or a 3D one of
// w x h x depth (shown a slice at a time); 'channels' that mean something
struct Shown {
	std::string name;
	GLuint texture = 0;
	int w = 0, h = 0, depth = 0;		// depth 0: a 2D texture
	int channels = 4;
	std::string note;					// what the channels hold
};

const char* kViewSource = R"(#version 330 core
uniform sampler2D tex2;
uniform sampler3D tex3;
uniform bool is3d;
uniform int axis, slice;			// 3D: the slice of 'axis' (0 x, 1 y, 2 z) shown
uniform int colouring, channel;
uniform float lo, hi;
uniform vec3 lo3, hi3;			// xyz as rgb: each channel's range
uniform ivec2 size;				// of the image
out vec4 frag;
// viridis, a few stops (perceptually uniform, readable in grey)
vec3 viridis(float t) {
	const vec3 c[5] = vec3[5](vec3(0.267, 0.005, 0.329), vec3(0.230, 0.322, 0.546), vec3(0.128, 0.567, 0.551),
	                          vec3(0.369, 0.789, 0.383), vec3(0.993, 0.906, 0.144));
	t = clamp(t, 0.0, 1.0) * 4.0;
	int i = min(int(t), 3);
	return mix(c[i], c[i + 1], t - float(i));
}
vec4 texel(ivec2 c) {
	if (!is3d) return texelFetch(tex2, c, 0);
	ivec3 p = axis == 0 ? ivec3(slice, c.x, c.y) : axis == 1 ? ivec3(c.x, slice, c.y) : ivec3(c.x, c.y, slice);
	return texelFetch(tex3, p, 0);
}
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 v = texel(c);
	float span = hi > lo ? hi - lo : 1.0;
	vec3 rgb;
	if (colouring == 0) rgb = clamp((v.xyz - lo3) / max(hi3 - lo3, vec3(1e-30)), 0.0, 1.0);
	else if (colouring == 1) rgb = viridis((length(v.xyz) - lo) / span);
	else if (colouring == 2) rgb = viridis((v[channel] - lo) / span);
	else {
		float m = max(max(abs(lo), abs(hi)), 1e-30), s = clamp(v[channel] / m, -1.0, 1.0);
		rgb = s < 0.0 ? mix(vec3(1.0), vec3(0.15, 0.35, 0.85), -s) : mix(vec3(1.0), vec3(0.85, 0.2, 0.15), s);
		// the zero level: where the sign changes towards a neighbour
		float r = texel(min(c + ivec2(1, 0), size - 1))[channel], u = texel(min(c + ivec2(0, 1), size - 1))[channel];
		if (v[channel] * r < 0.0 || v[channel] * u < 0.0 || v[channel] == 0.0) rgb = vec3(0.0);
	}
	frag = vec4(rgb, 1.0);
})";

struct View {
	GLuint program = 0, vao = 0, out = 0, framebuffer = 0, read_fb = 0;
	int out_w = 0, out_h = 0;
	int shown = 0;						// which of the method's textures
	int colouring = int(Colouring::XyzAsRgb), channel = 0, axis = 2, slice = 0;
	float lo = 0, hi = 1;
	float lo3[3] = { 0, 0, 0 }, hi3[3] = { 1, 1, 1 };	// xyz as rgb
	bool auto_range = true;
	float zoom = 6;

	void Create() {
		program = gpu_cloth::Program(gpu_cloth::kPassVertex, kViewSource);
		glGenVertexArrays(1, &vao);
		glGenFramebuffers(1, &framebuffer);
		glGenFramebuffers(1, &read_fb);
	}
	void Release() {
		if (!program) return;
		glDeleteProgram(program);
		glDeleteVertexArrays(1, &vao);
		glDeleteFramebuffers(1, &framebuffer);
		glDeleteFramebuffers(1, &read_fb);
		glDeleteTextures(1, &out);
		*this = View();
	}

	// the shown image's size in texels: a 2D texture's, or the slice's
	void ImageSize(const Shown& s, int& w, int& h) const {
		if (!s.depth) { w = s.w; h = s.h; return; }
		w = axis == 0 ? s.h : s.w;
		h = axis == 2 ? s.h : s.depth;
	}

	// the float values of the texels shown (all channels), read back
	std::vector<float> ReadAll(const Shown& s) {
		int w, h;
		ImageSize(s, w, h);
		std::vector<float> v(4 * std::size_t(w) * std::size_t(h));
		if (!s.depth) {
			glBindFramebuffer(GL_FRAMEBUFFER, read_fb);
			glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, s.texture, 0);
			glReadPixels(0, 0, w, h, GL_RGBA, GL_FLOAT, v.data());
			glBindFramebuffer(GL_FRAMEBUFFER, 0);
			return v;
		}
		// a 3D texture: the whole of it, then the slice (only a debug view)
		std::vector<float> all(4 * std::size_t(s.w) * std::size_t(s.h) * std::size_t(s.depth));
		glBindTexture(GL_TEXTURE_3D, s.texture);
		glGetTexImage(GL_TEXTURE_3D, 0, GL_RGBA, GL_FLOAT, all.data());
		glBindTexture(GL_TEXTURE_3D, 0);
		const int k = std::min(std::max(slice, 0), (axis == 0 ? s.w : axis == 1 ? s.h : s.depth) - 1);
		for (int y = 0; y < h; y++)
			for (int x = 0; x < w; x++) {
				const int i = axis == 0 ? k : x, j = axis == 0 ? x : axis == 1 ? k : y, l = axis == 2 ? k : y;
				const std::size_t from = 4 * ((std::size_t(l) * std::size_t(s.h) + std::size_t(j)) * std::size_t(s.w) + std::size_t(i));
				std::copy(all.begin() + std::ptrdiff_t(from), all.begin() + std::ptrdiff_t(from + 4), v.begin() + std::ptrdiff_t(4 * (std::size_t(y) * std::size_t(w) + std::size_t(x))));
			}
		return v;
	}

	// lo and hi of what the colouring shows, from the texture
	void Range(const Shown& s) {
		const std::vector<float> v = ReadAll(s);
		float a = 1e30f, b = -1e30f;
		for (std::size_t t = 0; t + 3 < v.size(); t += 4) {
			float x;
			if (colouring == int(Colouring::Length)) x = std::sqrt(v[t] * v[t] + v[t + 1] * v[t + 1] + v[t + 2] * v[t + 2]);
			else if (colouring == int(Colouring::XyzAsRgb)) continue;
			else x = v[t + std::size_t(channel)];
			if (std::isfinite(x)) { a = std::min(a, x); b = std::max(b, x); }
		}
		if (a <= b) { lo = a; hi = b > a ? b : a + 1; }
		for (int c = 0; c < 3; c++) {
			float l = 1e30f, u = -1e30f;
			for (std::size_t t = 0; t + 3 < v.size(); t += 4)
				if (std::isfinite(v[t + std::size_t(c)])) { l = std::min(l, v[t + std::size_t(c)]); u = std::max(u, v[t + std::size_t(c)]); }
			if (l <= u) { lo3[c] = l; hi3[c] = u > l ? u : l + 1; }
		}
	}

	// colours the texture into the 8-bit one shown (out); returns it
	GLuint Render(const Shown& s) {
		int w, h;
		ImageSize(s, w, h);
		if (w <= 0 || h <= 0) return 0;
		if (auto_range) Range(s);
		if (w != out_w || h != out_h) {
			if (out) glDeleteTextures(1, &out);
			glGenTextures(1, &out);
			glBindTexture(GL_TEXTURE_2D, out);
			glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, w, h, 0, GL_RGBA, GL_UNSIGNED_BYTE, nullptr);
			glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
			glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);	// big, sharp texels
			glBindFramebuffer(GL_FRAMEBUFFER, framebuffer);
			glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, out, 0);
			out_w = w; out_h = h;
		}
		GLint viewport[4];
		glGetIntegerv(GL_VIEWPORT, viewport);
		const GLboolean blend = glIsEnabled(GL_BLEND), depth = glIsEnabled(GL_DEPTH_TEST);
		glDisable(GL_BLEND);
		glDisable(GL_DEPTH_TEST);
		glBindFramebuffer(GL_FRAMEBUFFER, framebuffer);
		glViewport(0, 0, w, h);
		glUseProgram(program);
		auto loc = [&](const char* n) { return glGetUniformLocation(program, n); };
		glActiveTexture(GL_TEXTURE0);
		glBindTexture(GL_TEXTURE_2D, s.depth ? 0 : s.texture);
		glUniform1i(loc("tex2"), 0);
		glActiveTexture(GL_TEXTURE1);
		glBindTexture(GL_TEXTURE_3D, s.depth ? s.texture : 0);
		glUniform1i(loc("tex3"), 1);
		glUniform1i(loc("is3d"), s.depth ? 1 : 0);
		glUniform1i(loc("axis"), axis);
		glUniform1i(loc("slice"), slice);
		glUniform1i(loc("colouring"), colouring);
		glUniform1i(loc("channel"), std::min(channel, s.channels - 1));
		glUniform1f(loc("lo"), lo);
		glUniform1f(loc("hi"), hi);
		glUniform2i(loc("size"), w, h);
		glUniform3f(loc("lo3"), lo3[0], lo3[1], lo3[2]);
		glUniform3f(loc("hi3"), hi3[0], hi3[1], hi3[2]);
		glBindVertexArray(vao);
		glDrawArrays(GL_TRIANGLES, 0, 3);
		glBindVertexArray(0);
		glActiveTexture(GL_TEXTURE1);
		glBindTexture(GL_TEXTURE_3D, 0);
		glActiveTexture(GL_TEXTURE0);
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		glViewport(viewport[0], viewport[1], viewport[2], viewport[3]);
		if (blend) glEnable(GL_BLEND);
		if (depth) glEnable(GL_DEPTH_TEST);
		return out;
	}

	// the four floats of texel (x, y) of what is shown
	void Texel(const Shown& s, int x, int y, float v[4]) {
		v[0] = v[1] = v[2] = v[3] = 0;
		if (!s.depth) {
			glBindFramebuffer(GL_FRAMEBUFFER, read_fb);
			glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, s.texture, 0);
			glReadPixels(x, y, 1, 1, GL_RGBA, GL_FLOAT, v);
			glBindFramebuffer(GL_FRAMEBUFFER, 0);
			return;
		}
		int w, h;
		ImageSize(s, w, h);
		const std::vector<float> all = ReadAll(s);
		for (int c = 0; c < 4; c++) v[c] = all[4 * (std::size_t(y) * std::size_t(w) + std::size_t(x)) + std::size_t(c)];
	}
};

}	// namespace gpu_debug
