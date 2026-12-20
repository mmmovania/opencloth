// Last modified: 20 December 2026
// app/cloth_method.cpp: see cloth_method.h
#include "cloth_method.h"
#include "camera.h"
#include "renderer.h"

#include "opencloth/interaction.h"
#include "opencloth/tet_mesh.h"

#include <GL/glew.h>
#include <algorithm>
#include <cmath>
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

// The still shapes (#30), built once: a table under the cloth's free side, as
// boxes (a triangle mesh collider), and a torus lying there (a signed distance
// field built from its mesh)
struct Shapes {
	opencloth::TriangleMesh table, torus;
	opencloth::MeshCollider table_collider;
	opencloth::SdfCollider torus_field;
	Shapes() {
		const opencloth::Real top = opencloth::Real(2.5);
		table = opencloth::BoxMesh(opencloth::Vec3(-1.2f, top - 0.08f, 0.8f), opencloth::Vec3(1.2f, top, 3.2f));
		for (float x : { -1.1f, 0.98f })
			for (float z : { 0.9f, 2.98f })
				table.Append(opencloth::BoxMesh(opencloth::Vec3(x, 0, z), opencloth::Vec3(x + 0.12f, top - 0.08f, z + 0.12f)));
		table_collider.Build(table);
		torus = opencloth::TorusMesh(opencloth::Vec3(0, 1.4f, 2), 1.0f, 0.35f, 64, 32);
		torus_field.BuildFromMesh(torus, 0.04f, 0.2f);
	}
};
const Shapes& GetShapes() {
	static const Shapes shapes;
	return shapes;
}

}	// namespace

ClothMethod::Scene ClothMethod::scene;

const std::vector<opencloth::Contact>& ClothMethod::SceneContacts(const opencloth::Points& x, const opencloth::Points* start) {
	contacts_.clear();
	opencloth::Ellipsoid e = ellipsoid_;
	e.radius = 1.0f + scene.margin;
	const std::size_t n = cloth_.particles.size();
	opencloth::FindObstacleContacts(ground_, scene.ellipsoid ? &e : nullptr, scene.friction, scene.contact == 1, x, n, contacts_);
	const std::size_t before = contacts_.size();
	const opencloth::Real keep_off = std::max(scene.margin, 0.01f);
	if (scene.shape == 1)
		GetShapes().table_collider.FindContacts(start ? *start : x, x, n, keep_off, scene.friction, contacts_);
	else if (scene.shape == 2)
		GetShapes().torus_field.FindContacts(x, n, keep_off, scene.friction, contacts_);
	for (std::size_t k = before; k < contacts_.size(); k++)
		contacts_[k].stop = scene.contact == 1;
	return contacts_;
}
ClothMethod::Display ClothMethod::display;
ClothMethod::WindSettings ClothMethod::wind;

opencloth::Wind ClothMethod::WindParams() const {
	opencloth::Wind w;
	const float a = wind.direction * 3.14159265f / 180.0f;
	w.velocity = opencloth::Vec3(wind.speed * std::sin(a), 0, wind.speed * std::cos(a));
	w.normal_drag = wind.normal_drag;
	w.tangential_drag = wind.tangential_drag;
	w.gust_strength = wind.gusts;
	w.gust_time = wind.gust_time;
	return w;
}

void ClothMethod::AdvanceWind(opencloth::Real dt) {
	air_ = wind.on && HasWind() ? gusts_.Advance(WindParams(), dt) : opencloth::Vec3(0, 0, 0);
}

const opencloth::Vec3Array* ClothMethod::WindForces(const opencloth::Vec3Array* v) {
	if (!wind.on || !HasWind())
		return nullptr;
	opencloth::ComputeWindForces(cloth_.triangles, cloth_.particles, v, air_, WindParams(), wind_f_);
	return &wind_f_;
}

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
	surface_edges_.clear();
	if (SoftBody()) {
		// the soft body: a beam 2 m long and 0.6 m square, from x = -1 to 1 over
		// the ellipsoid, held at its x = -1 end
		opencloth::TetBlockDesc d;
		d.cell[0] = d.cell[1] = d.cell[2] = kSoftBodyCell;
		d.origin[0] = -1.0f; d.origin[1] = 3.2f; d.origin[2] = -0.3f;
		d.density = scene.density;
		cloth_ = opencloth::MakeTetBlock(d);
		for (int j = 0; j <= d.nz; j++)
			for (int k = 0; k <= d.ny; k++)
				cloth_.Pin(opencloth::TetBlockIndex(d, 0, j, k));
		surface_edges_ = opencloth::UniqueTriangleEdges(cloth_.triangles);
	}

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
	gusts_.Reset(1);
	air_ = opencloth::Vec3(0, 0, 0);
	InitSolver();
}

double ClothMethod::Stretch() const {
	double most = 0;
	for (std::size_t e = 0; e < cloth_.num_edges(); e++) {
		if (cloth_.edge_kind[e] != opencloth::EdgeKind::Structural || !(cloth_.edge_rest[e] > 0))
			continue;
		const double len = double(cloth_.particles.distance(cloth_.edges[2 * e], cloth_.edges[2 * e + 1]));
		most = std::max(most, (len - double(cloth_.edge_rest[e])) / double(cloth_.edge_rest[e]));
	}
	return most;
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
		const float radius = 0.5f * Spacing();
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

	// the still shape: the table flat (every triangle its own vertices), the torus smooth
	if (scene.shape != 0) {
		const opencloth::TriangleMesh& m = scene.shape == 1 ? GetShapes().table : GetShapes().torus;
		const bool flat = scene.shape == 1;
		shape_xyz_.clear();
		shape_normals_.clear();
		shape_indices_.clear();
		if (flat) {
			for (std::size_t t = 0; t < m.num_triangles(); t++) {
				const opencloth::Vec3 a = m.vertices[m.triangles[3 * t]], b = m.vertices[m.triangles[3 * t + 1]], c = m.vertices[m.triangles[3 * t + 2]];
				const opencloth::Vec3 nrm = opencloth::Normalize(opencloth::Cross(b - a, c - a));
				for (const opencloth::Vec3& v : { a, b, c }) {
					shape_xyz_.insert(shape_xyz_.end(), { float(v.x), float(v.y), float(v.z) });
					shape_normals_.insert(shape_normals_.end(), { float(nrm.x), float(nrm.y), float(nrm.z) });
					shape_indices_.push_back(std::uint32_t(shape_indices_.size()));
				}
			}
		} else {
			shape_normals_.assign(3 * m.vertices.size(), 0.0f);
			for (const opencloth::Vec3& v : m.vertices) shape_xyz_.insert(shape_xyz_.end(), { float(v.x), float(v.y), float(v.z) });
			for (std::size_t t = 0; t < m.num_triangles(); t++) {
				const std::uint32_t* i = &m.triangles[3 * t];
				const opencloth::Vec3 nrm = opencloth::Cross(m.vertices[i[1]] - m.vertices[i[0]], m.vertices[i[2]] - m.vertices[i[0]]);
				for (int k = 0; k < 3; k++) {
					shape_normals_[3 * i[k]] += float(nrm.x); shape_normals_[3 * i[k] + 1] += float(nrm.y); shape_normals_[3 * i[k] + 2] += float(nrm.z);
				}
			}
			shape_indices_ = m.triangles;
		}
		renderer.Mesh(shape_xyz_.data(), shape_normals_.data(), shape_xyz_.size() / 3, shape_indices_.data(), shape_indices_.size(),
		              glm::vec4(0.6f, 0.58f, 0.55f, 1));
	}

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

	// a method with a debug view of its elements draws them instead of the surface
	if (!DrawElements(renderer, xyz_)) {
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
			// a soft body's surface edges only: the inner ones would hide it
			const std::vector<std::uint32_t>& edges = surface_edges_.empty() ? cloth_.edges : surface_edges_;
			lines_.clear();
			for (std::uint32_t i : edges)
				lines_.insert(lines_.end(), { xyz_[3 * i], xyz_[3 * i + 1], xyz_[3 * i + 2] });
			renderer.Lines(lines_.data(), lines_.size() / 3, glm::vec4(0.15f, 0.15f, 0.2f, 1));
		}
	}

	if (display.points)
		renderer.Points(xyz_.data(), n, 4.0f, glm::vec4(1, 1, 1, 1));

	// the air's velocity: an arrow half a metre above the middle of the held edge, 0.25 m per m/s
	if (wind.on && wind.arrow && HasWind()) {
		const glm::vec3 from(0.0f, scene.size + 1.5f, 0.0f);
		const glm::vec3 u(float(air_.x), float(air_.y), float(air_.z));
		const glm::vec3 to = from + 0.25f * u;
		const float len = glm::length(u);
		lines_.assign({ from.x, from.y, from.z, to.x, to.y, to.z });
		if (len > 1e-3f) {
			// the head: four strokes back from the tip, so that it shows from any side
			const glm::vec3 d = u / len;
			const glm::vec3 side = glm::normalize(glm::cross(d, std::fabs(d.y) < 0.9f ? glm::vec3(0, 1, 0) : glm::vec3(1, 0, 0)));
			const glm::vec3 up = glm::cross(side, d);
			for (const glm::vec3& e : { side, -side, up, -up }) {
				const glm::vec3 h = to - 0.15f * d + 0.08f * e;
				lines_.insert(lines_.end(), { to.x, to.y, to.z, h.x, h.y, h.z });
			}
		}
		renderer.Lines(lines_.data(), lines_.size() / 3, glm::vec4(0.4f, 0.8f, 1.0f, 1));
	}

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
		const char* bodies[] = { "cloth", "soft body (tetrahedra)" };
		changed |= ImGui::Combo("body", &scene.body, bodies, 2);
		if (scene.body == 0) {
			changed |= ImGui::SliderInt("quads per side", &scene.quads, 4, 60);
			changed |= ImGui::SliderFloat("fabric (g/m^2)", &scene.gsm, 50.0f, 500.0f, "%.0f");
			if (!CanSimulateCloth())
				ImGui::TextDisabled("This method simulates the soft body only.");
		}
		if (scene.body == 1 || !CanSimulateCloth()) {
			changed |= ImGui::SliderFloat("density (kg/m^3)", &scene.density, 2.0f, 200.0f, "%.0f", ImGuiSliderFlags_Logarithmic);
			if (CanSimulateSoftBody())
				ImGui::TextDisabled("%d tetrahedra (the mass-spring methods and PBD use their edges).", int(cloth_.num_tets()));
			else
				ImGui::TextDisabled("This method simulates the cloth only.");
		}
		changed |= ImGui::Checkbox("ellipsoid", &scene.ellipsoid);
		const char* shapes[] = { "none", "table (triangle mesh)", "torus (distance field)" };
		changed |= ImGui::Combo("still shape", &scene.shape, shapes, 3);
		if (changed)
			Init();
		const char* contacts[] = { "slide", "stop (0.1 demos)" };
		ImGui::Combo("ellipsoid contact", &scene.contact, contacts, 2);
		ImGui::SliderFloat("contact friction", &scene.friction, 0.0f, 1.0f, "%.2f");
		ImGui::SliderFloat("collision margin", &scene.margin, 0.0f, 0.2f, "%.3f");
		ImGui::TextDisabled("The body, quads, fabric, density, the ellipsoid and the shape restart the simulation.");
		if (scene.shape != 0)
			ImGui::TextDisabled("The GPU methods collide with the ellipsoid only.");
		ImGui::TextDisabled("\"stop\" with margin 0 is the 0.1 demos' contact.");
	}
	if (ImGui::CollapsingHeader("Wind")) {
		ImGui::Checkbox("wind", &wind.on);
		if (!HasWind())
			ImGui::TextDisabled("The GPU methods have no wind yet.");
		ImGui::SliderFloat("speed (m/s)", &wind.speed, 0.0f, 20.0f, "%.1f");
		ImGui::SliderFloat("direction (deg)", &wind.direction, -180.0f, 180.0f, "%.0f");
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("About the vertical: 0 blows along +z, off the held edge; 90 along +x.");
		ImGui::SliderFloat("gusts (m/s rms)", &wind.gusts, 0.0f, 10.0f, "%.1f");
		ImGui::SliderFloat("gust time (s)", &wind.gust_time, 0.1f, 5.0f, "%.1f");
		ImGui::SliderFloat("pressure drag C_n", &wind.normal_drag, 0.0f, 2.0f, "%.2f");
		ImGui::SliderFloat("skin friction C_t", &wind.tangential_drag, 0.0f, 0.2f, "%.3f");
		ImGui::Checkbox("arrow", &wind.arrow);
		ImGui::TextDisabled("The force on each triangle: 1/2 rho A (C_n |u_n| u_n + C_t |u_t| u_t), u the air's velocity relative to it.");
		ImGui::TextDisabled("Air %.1f, %.1f, %.1f m/s now.", double(air_.x), double(air_.y), double(air_.z));
	}
	if (ImGui::CollapsingHeader("Display")) {
		ImGui::Checkbox("surface", &display.solid);
		ImGui::SameLine();
		ImGui::Checkbox("edges", &display.wireframe);
		ImGui::SameLine();
		ImGui::Checkbox("particles", &display.points);
		DrawDisplayUI();
	}
	if (ImGui::CollapsingHeader("Solver", ImGuiTreeNodeFlags_DefaultOpen))
		DrawSolverUI();
}
