// Last modified: 26 December 2026
// demos/common/gpu_precompile.h: the GPU methods' shaders compiled before
// their first steps. A driver compiles a program when it is linked, and often
// again at its first draw, so a GPU method's first steps used to wait for all
// its passes, with nothing on the screen to say why.
//  - WarmUpNewPrograms(): draws each program made since the last call once
//    into a 1 x 1 target (the driver's compile at first use), while the
//    window says "compiling shaders" (the demos after creating their passes,
//    the app after a method's Init()).
//  - Precompiler (the app): Start() links every pass's program ahead of time
//    (gpu_shaders::kPassFragments with kPassVertex, GPU AVBD's solve and GPU
//    Corotated FEM's b and product (compiled with a define), the
//    cloth's drawing, the blocks' scatter), with the driver's own threads
//    where it has them (KHR_parallel_shader_compile; without them Step()
//    links one at a time within its budget); Step(), a few each frame,
//    draws each linked program once, keeps its binary (ARB_get_program_binary)
//    in gpu_cloth.h's ProgramBinaries() and deletes it. A method's Program()
//    calls then load those binaries rather than compile. Without program
//    binaries it does nothing (the driver's own cache, if any, is all).
#pragma once

#include "gpu_cloth.h"

#include <chrono>
#include <utility>
#include <vector>

namespace gpu_cloth {

// one draw of a program into a 1 x 1 target, every sampler on a unit with a
// texture of its kind; Begin() and End() keep the OpenGL state of the caller;
// Release() frees its textures (not a destructor: the app's Precompiler is a
// static, destroyed after the OpenGL context)
class WarmDraw {
public:
	void Begin() {
		glGetIntegerv(GL_FRAMEBUFFER_BINDING, &framebuffer_was_);
		glGetIntegerv(GL_CURRENT_PROGRAM, &program_was_);
		glGetIntegerv(GL_VERTEX_ARRAY_BINDING, &vao_was_);
		glGetIntegerv(GL_ACTIVE_TEXTURE, &active_was_);
		glGetIntegerv(GL_VIEWPORT, viewport_was_);
		for (int u = 0; u <= kUnitArray; u++) {
			glActiveTexture(GLenum(GL_TEXTURE0 + u));
			glGetIntegerv(GL_TEXTURE_BINDING_2D, &units_was_[u][0]);
			glGetIntegerv(GL_TEXTURE_BINDING_3D, &units_was_[u][1]);
			glGetIntegerv(GL_TEXTURE_BINDING_2D_ARRAY, &units_was_[u][2]);
		}
		Create();
		glBindFramebuffer(GL_FRAMEBUFFER, framebuffer_);
		glDrawBuffer(GL_COLOR_ATTACHMENT0);
		glViewport(0, 0, 1, 1);
		glBindVertexArray(vao_);
		for (int u = 0; u <= kUnitArray; u++) {
			glActiveTexture(GLenum(GL_TEXTURE0 + u));
			glBindTexture(GL_TEXTURE_2D, tex2d_);
			glBindTexture(GL_TEXTURE_3D, tex3d_);
			glBindTexture(GL_TEXTURE_2D_ARRAY, tex_array_);
		}
	}
	// program p drawn once; its samplers' units as they were after
	void Draw(GLuint p) {
		GLint linked = 0;
		glGetProgramiv(p, GL_LINK_STATUS, &linked);
		if (!linked)
			return;
		glUseProgram(p);
		GLint count = 0;
		glGetProgramiv(p, GL_ACTIVE_UNIFORMS, &count);
		std::vector<std::pair<GLint, GLint>> samplers;		// location, unit it had
		int unit = 0;
		for (GLint u = 0; u < count; u++) {
			char name[256];
			GLint size = 0;
			GLenum type = 0;
			glGetActiveUniform(p, GLuint(u), sizeof(name), nullptr, &size, &type, name);
			if (type != GL_SAMPLER_2D && type != GL_SAMPLER_3D && type != GL_SAMPLER_2D_ARRAY)
				continue;
			const GLint at = glGetUniformLocation(p, name);
			GLint had = 0;
			glGetUniformiv(p, at, &had);
			samplers.push_back(std::make_pair(at, had));
			glUniform1i(at, type == GL_SAMPLER_3D ? kUnit3D : type == GL_SAMPLER_2D_ARRAY ? kUnitArray : unit++ % kUnit3D);
		}
		glDrawArrays(GL_TRIANGLES, 0, 3);
		for (const auto& s : samplers)
			glUniform1i(s.first, s.second);
	}
	void End() {
		for (int u = 0; u <= kUnitArray; u++) {
			glActiveTexture(GLenum(GL_TEXTURE0 + u));
			glBindTexture(GL_TEXTURE_2D, GLuint(units_was_[u][0]));
			glBindTexture(GL_TEXTURE_3D, GLuint(units_was_[u][1]));
			glBindTexture(GL_TEXTURE_2D_ARRAY, GLuint(units_was_[u][2]));
		}
		glActiveTexture(GLenum(active_was_));
		glBindVertexArray(GLuint(vao_was_));
		glUseProgram(GLuint(program_was_));
		glBindFramebuffer(GL_FRAMEBUFFER, GLuint(framebuffer_was_));
		glViewport(viewport_was_[0], viewport_was_[1], viewport_was_[2], viewport_was_[3]);
	}
	void Release() {
		if (!framebuffer_)
			return;
		for (GLuint t : { target_, tex2d_, tex3d_, tex_array_ }) glDeleteTextures(1, &t);
		glDeleteFramebuffers(1, &framebuffer_);
		glDeleteVertexArrays(1, &vao_);
		framebuffer_ = target_ = tex2d_ = tex3d_ = tex_array_ = vao_ = 0;
	}

private:
	static const int kUnit3D = 13, kUnitArray = 14;
	GLuint framebuffer_ = 0, target_ = 0, tex2d_ = 0, tex3d_ = 0, tex_array_ = 0, vao_ = 0;
	GLint framebuffer_was_ = 0, program_was_ = 0, vao_was_ = 0, active_was_ = 0, viewport_was_[4] = { 0, 0, 0, 0 };
	GLint units_was_[kUnitArray + 1][3] = {};

	void Create() {
		if (framebuffer_)
			return;
		const float zero[4] = { 0, 0, 0, 0 };
		auto make = [&zero](GLenum kind, GLuint& t) {
			glGenTextures(1, &t);
			glBindTexture(kind, t);
			if (kind == GL_TEXTURE_2D) glTexImage2D(kind, 0, GL_RGBA32F, 1, 1, 0, GL_RGBA, GL_FLOAT, zero);
			else if (kind == GL_TEXTURE_3D) glTexImage3D(kind, 0, GL_R32F, 1, 1, 1, 0, GL_RED, GL_FLOAT, zero);
			else glTexImage3D(kind, 0, GL_RGBA32F, 1, 1, 1, 0, GL_RGBA, GL_FLOAT, zero);
			glTexParameteri(kind, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
			glTexParameteri(kind, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
		};
		make(GL_TEXTURE_2D, target_);
		make(GL_TEXTURE_2D, tex2d_);
		make(GL_TEXTURE_3D, tex3d_);
		make(GL_TEXTURE_2D_ARRAY, tex_array_);
		glGenFramebuffers(1, &framebuffer_);
		glBindFramebuffer(GL_FRAMEBUFFER, framebuffer_);
		glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, target_, 0);
		glGenVertexArrays(1, &vao_);
	}
};

// draws each program made since the last call once (those deleted since
// skipped), so that the driver compiles them now rather than at the first step
inline void WarmUpNewPrograms() {
	std::vector<GLuint>& programs = NewPrograms();
	if (programs.empty())
		return;
	WarmDraw w;
	w.Begin();
	for (GLuint p : programs)
		if (glIsProgram(p)) w.Draw(p);
	w.End();
	w.Release();
	programs.clear();
}

class Precompiler {
public:
	// the programs to compile; linked now where the driver has threads for it
	void Start() {
		if (!CanKeepBinaries())
			return;
		auto add = [this](const char* vertex, const std::string& fragment) {
			if (!ProgramBinaries().count(ProgramKey(vertex, fragment.c_str()))) sources_.push_back(Source{ vertex, fragment });
		};
		for (int k = 0; k < gpu_shaders::kPassFragmentCount; k++)
			add(kPassVertex, gpu_shaders::kPassFragments[k]);
		add(kPassVertex, WithDefine(gpu_shaders::kVbdSolve, "AVBD"));		// GPU AVBD's solve (gpu_vbd.h)
		add(kPassVertex, WithDefine(gpu_shaders::kImplicitEulerB, "FEM"));		// GPU Corotated FEM's (gpu_implicit.h)
		add(kPassVertex, WithDefine(gpu_shaders::kImplicitEulerMultiply, "FEM"));
		add(kPassVertex, WithDefine(gpu_shaders::kImplicitEulerB, "TETS"));		// ... on a soft body's tetrahedra
		add(kPassVertex, WithDefine(gpu_shaders::kImplicitEulerMultiply, "TETS"));
		add(kPassVertex, WithDefine(gpu_shaders::kImplicitEulerB, "CELLS"));		// GPU Meshless Cloth's
		add(kPassVertex, WithDefine(gpu_shaders::kImplicitEulerMultiply, "CELLS"));
		add(kClothVertex, kClothFragment);
		add(gpu_shaders::kBlocksScatterVertex, gpu_shaders::kBlocksScatterFragment);
		parallel_ = GLEW_KHR_parallel_shader_compile != 0;
		if (parallel_) {		// the driver's threads compile them meanwhile
			glMaxShaderCompilerThreadsKHR(0xFFFFFFFFu);		// as many as the driver likes
			for (Source& s : sources_)
				s.program = Program(s.vertex, s.fragment.c_str(), true, false);
		}
	}
	// the programs still to do
	int Left() const { return int(sources_.size()) - done_; }
	// keeps the binaries of the programs whose links are done, for about
	// budget_ms (at least one a call); keeps the OpenGL state
	void Step(double budget_ms) {
		if (Left() == 0)
			return;
		const auto start = std::chrono::steady_clock::now();
		draw_.Begin();
		for (Source& s : sources_) {
			if (s.done)
				continue;
			if (!s.program)		// no threads for it: linked now
				s.program = Program(s.vertex, s.fragment.c_str(), true, true);
			GLint ready = 1;
			if (parallel_)
				glGetProgramiv(s.program, GL_COMPLETION_STATUS_KHR, &ready);
			if (!ready)
				continue;
			Keep(s);
			if (std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count() > budget_ms)
				break;
		}
		draw_.End();
		if (Left() == 0) {		// done: nothing kept but the binaries
			draw_.Release();
			sources_.clear();
			sources_.shrink_to_fit();
			done_ = 0;
		}
	}

private:
	struct Source { const char* vertex; std::string fragment; GLuint program = 0; bool done = false; };
	std::vector<Source> sources_;
	int done_ = 0;
	bool parallel_ = false;
	WarmDraw draw_;

	// one draw (the driver's compile at first use), then the binary
	void Keep(Source& s) {
		draw_.Draw(s.program);
		GLint length = 0;
		glGetProgramiv(s.program, GL_PROGRAM_BINARY_LENGTH, &length);
		if (length > 0) {
			ProgramBinary b;
			b.bytes.resize(std::size_t(length));
			glGetProgramBinary(s.program, length, nullptr, &b.format, b.bytes.data());
			ProgramBinaries()[ProgramKey(s.vertex, s.fragment.c_str())] = b;
		}
		glDeleteProgram(s.program);
		s.program = 0;
		s.done = true;
		done_++;
	}
};

}	// namespace gpu_cloth
