// Last modified: 16 December 2026
// app/cloth_method.cpp: see cloth_method.h
#include "cloth_method.h"
#include "camera.h"
#include "renderer.h"

#include "opencloth/interaction.h"

#include <GL/glew.h>
#include <glm/gtc/matrix_transform.hpp>
#include <imgui.h>

namespace {

// glm -> the core's own Vec3 and Mat4 (same layout: x, y, z and column major)
opencloth::Vec3 ToCore(const glm::vec3& v) { return opencloth::Vec3(v.x, v.y, v.z); }
opencloth::Mat4 ToCore(const glm::mat4& m) {
	opencloth::Mat4 r;
	const float* p = &m[0][0];
	for (int i = 0; i < 16; i++)
		r.m[i] = p[i];
	return r;
}

}	// namespace

ClothMethod::Scene ClothMethod::scene;
ClothMethod::Display ClothMethod::display;

void ClothMethod::Init() {
	// the cloth of the 0.1 demos: horizontal at height size + 1, from x = -size/2
	// to size/2 and z = 0 to size, held at its two corners on the z = 0 side
	opencloth::GridDesc grid;
	grid.nx = scene.quads;
	grid.ny = scene.quads;
	grid.size_u = scene.size;
	grid.size_v = scene.size;
	grid.origin[0] = -scene.size / 2;
	grid.origin[1] = scene.size + 1;
	grid.origin[2] = 0;
	grid.gsm = scene.gsm;
	cloth_ = opencloth::MakeGrid(grid);
	cloth_.Pin(0);
	cloth_.Pin(scene.quads);

	// the demos' ellipsoid: a unit sphere moved to (0, 2, 0), turned 45 degrees
	// about x and flattened to half its depth
	glm::mat4 e = glm::translate(glm::mat4(1), glm::vec3(0, 2, 0));
	e = glm::rotate(e, 45.0f, glm::vec3(1, 0, 0));
	e = glm::scale(e, glm::vec3(1, 1, 0.5f));
	ellipsoid_matrix_ = e;
	ellipsoid_.transform = ToCore(e);
	ellipsoid_.inverse = ToCore(glm::inverse(e));
	ellipsoid_.radius = 1.0f;

	drag_ = -1;
	InitSolver();
}

void ClothMethod::MovePinned(int i, const opencloth::Vec3& p) {
	opencloth::ParticleData& q = cloth_.particles;
	q.set_position(i, p.x, p.y, p.z);
	q.set_velocity(i, 0, 0, 0);
}

bool ClothMethod::OnMouse(const MouseEvent& event) {
	const opencloth::Vec3 origin = ToCore(event.origin);
	const opencloth::Vec3 dir = ToCore(event.direction);
	if (event.type == MouseEvent::Press) {
		// within half a grid spacing of the ray
		const float radius = 0.5f * scene.size / float(scene.quads);
		opencloth::Real depth = 0;
		drag_ = opencloth::PickParticleOnRay(cloth_.particles, origin, dir, radius, &depth);
		if (drag_ == -1)
			return false;
		drag_depth_ = depth;
		drag_target_ = origin + depth * dir;
		return true;
	}
	if (drag_ == -1)
		return false;
	if (event.type == MouseEvent::Move) {
		// the mouse end moves at the picked particle's distance from the camera
		drag_target_ = origin + drag_depth_ * dir;
		if (cloth_.particles.inv_mass[drag_] == 0)
			MovePinned(drag_, drag_target_);
	} else {
		drag_ = -1;
	}
	return true;
}

void ClothMethod::Render(Renderer& renderer, const Camera& camera) {
	const opencloth::ParticleData& p = cloth_.particles;
	const std::size_t n = p.size();

	// the ground: a grid of 1 m squares
	lines_.clear();
	for (int i = -10; i <= 10; i++) {
		const float f = float(i);
		lines_.insert(lines_.end(), { f, 0, -10, f, 0, 10, -10, 0, f, 10, 0, f });
	}
	renderer.Lines(lines_.data(), lines_.size() / 3, glm::vec4(0.45f, 0.45f, 0.45f, 1));

	if (scene.ellipsoid) {
		static const SphereMesh sphere;
		renderer.Mesh(sphere.xyz.data(), sphere.xyz.data(), sphere.xyz.size() / 3,
		              sphere.indices.data(), sphere.indices.size(),
		              glm::vec4(0.55f, 0.55f, 0.6f, 1), ellipsoid_matrix_);
	}

	if (RenderCloth(renderer, camera))
		return;

	// positions as x, y, z triples
	xyz_.resize(3 * n);
	for (std::size_t i = 0; i < n; i++) {
		xyz_[3 * i] = float(p.x[i]); xyz_[3 * i + 1] = float(p.y[i]); xyz_[3 * i + 2] = float(p.z[i]);	// OpenGL draws floats
	}

	// a method that colours its springs draws them instead of the edges, over
	// a grey surface
	const bool colored = ColorSprings(xyz_, lines_, line_colors_);

	if (display.solid) {
		// vertex normals: the sum of the adjacent triangles' area-weighted normals
		normals_.assign(3 * n, 0.0f);
		const std::vector<std::uint32_t>& t = cloth_.triangles;
		for (std::size_t k = 0; k + 2 < t.size(); k += 3) {
			const glm::vec3 a(xyz_[3 * t[k]], xyz_[3 * t[k] + 1], xyz_[3 * t[k] + 2]);
			const glm::vec3 b(xyz_[3 * t[k + 1]], xyz_[3 * t[k + 1] + 1], xyz_[3 * t[k + 1] + 2]);
			const glm::vec3 c(xyz_[3 * t[k + 2]], xyz_[3 * t[k + 2] + 1], xyz_[3 * t[k + 2] + 2]);
			const glm::vec3 nrm = glm::cross(b - a, c - a);
			for (int v = 0; v < 3; v++)
				for (int d = 0; d < 3; d++)
					normals_[3 * t[k + v] + d] += nrm[d];
		}
		// the wireframe is drawn over the surface: push the surface back a little
		glEnable(GL_POLYGON_OFFSET_FILL);
		glPolygonOffset(1.0f, 1.0f);
		renderer.Mesh(xyz_.data(), normals_.data(), n, t.data(), t.size(),
		              colored ? glm::vec4(0.35f, 0.35f, 0.38f, 1) : glm::vec4(0.85f, 0.45f, 0.25f, 1));
		glDisable(GL_POLYGON_OFFSET_FILL);
	}

	if (colored) {
		renderer.ColoredLines(lines_.data(), line_colors_.data(), lines_.size() / 3);
	} else if (display.wireframe) {
		lines_.clear();
		for (std::size_t e = 0; e < cloth_.num_edges(); e++)
			for (int k = 0; k < 2; k++) {
				const std::uint32_t i = cloth_.edges[2 * e + k];
				lines_.insert(lines_.end(), { xyz_[3 * i], xyz_[3 * i + 1], xyz_[3 * i + 2] });
			}
		renderer.Lines(lines_.data(), lines_.size() / 3, glm::vec4(0.15f, 0.15f, 0.2f, 1));
	}

	if (display.points)
		renderer.Points(xyz_.data(), n, 4.0f, glm::vec4(1, 1, 1, 1));

	// the dragged particle, and the mouse spring as a cyan line
	if (drag_ != -1) {
		const float* x = &xyz_[3 * drag_];
		renderer.Points(x, 1, 8.0f, glm::vec4(0, 1, 1, 1));
		const float line[6] = { x[0], x[1], x[2], float(drag_target_.x), float(drag_target_.y), float(drag_target_.z) };
		renderer.Lines(line, 2, glm::vec4(0, 1, 1, 1));
	}
}

void ClothMethod::DrawUI() {
	if (ImGui::CollapsingHeader("Scene", ImGuiTreeNodeFlags_DefaultOpen)) {
		bool changed = false;
		changed |= ImGui::SliderInt("quads per side", &scene.quads, 4, 60);
		changed |= ImGui::SliderFloat("fabric (g/m^2)", &scene.gsm, 50.0f, 500.0f, "%.0f");
		changed |= ImGui::Checkbox("ellipsoid", &scene.ellipsoid);
		if (changed)
			Init();
		const char* contacts[] = { "slide", "stop (0.1 demos)" };
		ImGui::Combo("ellipsoid contact", &scene.contact, contacts, 2);
		ImGui::SliderFloat("contact friction", &scene.friction, 0.0f, 1.0f, "%.2f");
		ImGui::SliderFloat("collision margin", &scene.margin, 0.0f, 0.2f, "%.3f");
		ImGui::TextDisabled("Quads, fabric and the ellipsoid restart the simulation.");
		ImGui::TextDisabled("\"stop\" with margin 0 is the 0.1 demos' contact.");
	}
	if (ImGui::CollapsingHeader("Display")) {
		ImGui::Checkbox("surface", &display.solid);
		ImGui::SameLine();
		ImGui::Checkbox("edges", &display.wireframe);
		ImGui::SameLine();
		ImGui::Checkbox("particles", &display.points);
	}
	if (ImGui::CollapsingHeader("Solver", ImGuiTreeNodeFlags_DefaultOpen))
		DrawSolverUI();
}
