// Last modified: 24 December 2026
// demos/common/gpu_obstacles.h: what the GPU methods collide with (#75), the
// C++ side of shaders/collision/obstacles.glsl (which every pass that pushes
// the cloth out includes): Obstacles, the ground, the ellipsoid of the 0.1
// scene, the spinning sphere and a distance field (Field3D: a mesh, here the
// contact scenes' funnel) with their friction, the held particles' motion
// (collision/held.glsl), and Obstacles::Set, which gives
// a pass's program their uniforms. The web app has the same in
// web/app/gpu_obstacles.js.
#pragma once

#include <GL/glew.h>

#include "opencloth/colliders.h"
#include "opencloth/mesh_collider.h"

#include <vector>

namespace gpu_obstacles {

// ---------------------------------------------------------------- 3D fields
// a grid of samples (an SdfCollider's) in a 3D texture, read by collision/field3d.glsl
struct Field3D {
	GLuint texture = 0;
	int nx = 0, ny = 0, nz = 0;
	float cell = 1, origin[3] = { 0, 0, 0 };
	void Create(const opencloth::SdfCollider& sdf) {
		nx = sdf.nx(); ny = sdf.ny(); nz = sdf.nz();
		cell = float(sdf.cell());
		origin[0] = float(sdf.origin().x); origin[1] = float(sdf.origin().y); origin[2] = float(sdf.origin().z);
		std::vector<float> v(sdf.values().begin(), sdf.values().end());
		glGenTextures(1, &texture);
		glBindTexture(GL_TEXTURE_3D, texture);
		glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
		glTexImage3D(GL_TEXTURE_3D, 0, GL_R32F, nx, ny, nz, 0, GL_RED, GL_FLOAT, v.data());
		glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
		glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
		glBindTexture(GL_TEXTURE_3D, 0);
	}
	// binds the texture to 'unit' and sets collision/field3d.glsl's uniforms of 'program'
	void Use(GLuint program, int unit) const {
		glActiveTexture(GLenum(GL_TEXTURE0 + unit));
		glBindTexture(GL_TEXTURE_3D, texture);
		glUniform1i(glGetUniformLocation(program, "field_tex"), unit);
		glActiveTexture(GL_TEXTURE0);
		glUniform3f(glGetUniformLocation(program, "field_origin"), origin[0], origin[1], origin[2]);
		glUniform1f(glGetUniformLocation(program, "field_cell"), cell);
		glUniform3i(glGetUniformLocation(program, "field_dims"), nx, ny, nz);
	}
	void Release() { glDeleteTextures(1, &texture); *this = Field3D(); }
};

// the texture unit the field's 3D texture is bound to, apart from the passes' 2D ones
const int kFieldUnit = 15;

struct Obstacles {
	bool ground = true;
	float ground_y = 0;
	float offset = 0;
	bool has_ellipsoid = false;
	opencloth::Ellipsoid ellipsoid;
	float ellipsoid_radius = 1;			// with the margin
	bool sphere = false;
	opencloth::Vec3 sphere_centre;
	float sphere_radius = 0, sphere_spin = 0;
	const Field3D* field = nullptr;
	// the friction: 'coulomb' (the contact scenes) Coulomb's law on what the
	// pushes give, 'friction' its coefficient; otherwise the 0.1 demos' model,
	// the velocity along the surface kept at (1 - friction)
	// the held particles' motion (collision/held.glsl; their start positions
	// are GpuCloth's held texture): the twisted ribbon's ends, 'time' the
	// scene's at the step's start
	opencloth::Vec3 held_axis_point, held_axis = opencloth::Vec3(1, 0, 0);
	float held_twist = 0, held_squeeze = 0, time = 0;
	bool coulomb = false;
	float friction = 0, ground_friction = -1;		// the ground's: -1, as the others'

	// the 0.1 scene's: the ground at 0 and the ellipsoid (radius 0: none)
	static Obstacles Ellipsoid(const opencloth::Ellipsoid& e, float friction = 0) {
		Obstacles o;
		o.has_ellipsoid = e.radius > 0;
		o.ellipsoid = e;
		o.ellipsoid_radius = float(e.radius);
		o.friction = friction;
		return o;
	}

	// the uniforms of 'program' (used: glUseProgram'd)
	void Set(GLuint program) const {
		Set(program, [](GLuint p, const char* n) { return glGetUniformLocation(p, n); });
	}
	// the same with the uniforms' locations from 'lookup(program, name)' (a
	// GpuCloth's cache; the names are string literals)
	template <class Lookup>
	void Set(GLuint program, Lookup lookup) const {
		auto loc = [&](const char* n) { return lookup(program, n); };
		float m[16], inv[16];
		for (int k = 0; k < 16; k++) { m[k] = float(ellipsoid.transform.m[k]); inv[k] = float(ellipsoid.inverse.m[k]); }
		glUniform1i(loc("ground_on"), ground ? 1 : 0);
		glUniform1f(loc("ground_y"), ground_y);
		glUniform1f(loc("offset"), offset);
		glUniform1i(loc("ellipsoid_on"), has_ellipsoid ? 1 : 0);
		glUniformMatrix4fv(loc("ellipsoid"), 1, GL_FALSE, m);
		glUniformMatrix4fv(loc("ellipsoid_inverse"), 1, GL_FALSE, inv);
		glUniform1f(loc("radius"), ellipsoid_radius);
		glUniform1i(loc("sphere_on"), sphere ? 1 : 0);
		glUniform3f(loc("sphere_centre"), float(sphere_centre.x), float(sphere_centre.y), float(sphere_centre.z));
		glUniform1f(loc("sphere_radius"), sphere_radius);
		glUniform1f(loc("sphere_spin"), sphere_spin);
		glUniform1i(loc("field_on"), field ? 1 : 0);
		if (field) field->Use(program, kFieldUnit);
		else glUniform1i(loc("field_tex"), kFieldUnit);		// a 3D sampler on a unit of its own, even when unused
		glUniform3f(loc("held_axis_point"), float(held_axis_point.x), float(held_axis_point.y), float(held_axis_point.z));
		glUniform3f(loc("held_axis"), float(held_axis.x), float(held_axis.y), float(held_axis.z));
		glUniform1f(loc("held_twist"), held_twist);
		glUniform1f(loc("held_squeeze"), held_squeeze);
		glUniform1f(loc("held_time"), time);
		glUniform1i(loc("coulomb"), coulomb ? 1 : 0);
		glUniform1f(loc("friction"), friction);
		glUniform1f(loc("ground_friction"), ground_friction < 0 ? friction : ground_friction);
	}
};

}	// namespace gpu_obstacles
