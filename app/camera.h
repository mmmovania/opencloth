// Last modified: 15 December 2026
// app/camera.h: an orbit camera around a target point, and the ray through
// a mouse position for picking.
#pragma once

#include <glm/glm.hpp>
#include <cmath>

struct Camera {
	glm::vec3 target = glm::vec3(0.0f, 2.2f, 0.8f);	// the point it orbits
	float yaw = 55.0f;			// degrees about the vertical axis, 0 = looking along -z
	float pitch = 18.0f;		// degrees above the horizontal
	float distance = 10.0f;		// from the target (m)
	float fov = 45.0f;			// vertical field of view (degrees)
	int width = 1, height = 1;	// framebuffer size (pixels)

	glm::vec3 Eye() const {
		const float y = glm::radians(yaw), p = glm::radians(pitch);
		return target + distance * glm::vec3(std::sin(y) * std::cos(p), std::sin(p), std::cos(y) * std::cos(p));
	}
	// the view matrix (as gluLookAt): the camera at Eye() looking at the target
	glm::mat4 View() const {
		const glm::vec3 eye = Eye();
		const glm::vec3 f = glm::normalize(target - eye);					// forward
		const glm::vec3 s = glm::normalize(glm::cross(f, glm::vec3(0, 1, 0)));	// right
		const glm::vec3 u = glm::cross(s, f);								// up
		glm::mat4 m(1.0f);
		m[0][0] = s.x; m[1][0] = s.y; m[2][0] = s.z;
		m[0][1] = u.x; m[1][1] = u.y; m[2][1] = u.z;
		m[0][2] = -f.x; m[1][2] = -f.y; m[2][2] = -f.z;
		m[3][0] = -glm::dot(s, eye); m[3][1] = -glm::dot(u, eye); m[3][2] = glm::dot(f, eye);
		return m;
	}
	// the projection matrix (as gluPerspective), near 0.1 m, far 1000 m
	glm::mat4 Projection() const {
		const float aspect = float(width) / float(height > 0 ? height : 1);
		const float n = 0.1f, f = 1000.0f;
		const float t = 1.0f / std::tan(glm::radians(fov) / 2.0f);
		glm::mat4 m(0.0f);
		m[0][0] = t / aspect;
		m[1][1] = t;
		m[2][2] = -(f + n) / (f - n);
		m[2][3] = -1.0f;
		m[3][2] = -2.0f * f * n / (f - n);
		return m;
	}

	// dragging with the mouse: dx, dy in pixels
	void Orbit(float dx, float dy) {
		yaw -= 0.3f * dx;
		pitch += 0.3f * dy;
		if (pitch > 89.0f) pitch = 89.0f;
		if (pitch < -89.0f) pitch = -89.0f;
	}
	void Zoom(float wheel) {
		distance *= std::pow(0.9f, wheel);
		if (distance < 1.0f) distance = 1.0f;
		if (distance > 200.0f) distance = 200.0f;
	}
	// moves the target in the view plane
	void Pan(float dx, float dy) {
		const glm::mat4 v = View();
		const glm::vec3 right(v[0][0], v[1][0], v[2][0]), up(v[0][1], v[1][1], v[2][1]);
		const float scale = distance * 0.0015f;
		target += (-dx * scale) * right + (dy * scale) * up;
	}

	// the ray from the eye through the pixel (x, y) (origin at the top left)
	void Ray(double x, double y, glm::vec3& origin, glm::vec3& direction) const {
		const float nx = float(2.0 * x / width - 1.0), ny = float(1.0 - 2.0 * y / height);
		const glm::mat4 inv = glm::inverse(Projection() * View());
		glm::vec4 a = inv * glm::vec4(nx, ny, -1.0f, 1.0f);
		glm::vec4 b = inv * glm::vec4(nx, ny, 1.0f, 1.0f);
		const glm::vec3 near_point = glm::vec3(a.x, a.y, a.z) / a.w;
		const glm::vec3 far_point = glm::vec3(b.x, b.y, b.z) / b.w;
		origin = Eye();
		direction = glm::normalize(far_point - near_point);
	}
};
