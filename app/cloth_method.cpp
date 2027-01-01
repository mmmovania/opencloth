// Last modified: 1 January 2027
// app/cloth_method.cpp: see cloth_method.h
#include "cloth_method.h"
#include "camera.h"
#include "renderer.h"

#include "opencloth/profile.h"
#include "opencloth/broad_phase.h"
#include "opencloth/interaction.h"
#include "opencloth/tet_mesh.h"

#include <GL/glew.h>
#include <algorithm>
#include <chrono>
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
ClothMethod::Collision ClothMethod::collision;
bool ClothMethod::view_pending_ = false;

namespace {
int last_view_setup = 0;		// the scene the camera was last set for (0: the 0.1 scene)
}

const opencloth::TriangleMesh* ClothMethod::StillShapeMesh() const {
	return !InContactScene() && scene.shape == 1 ? &GetShapes().table_collider.mesh() : nullptr;
}

const std::vector<opencloth::Contact>& ClothMethod::SceneContacts(const opencloth::Points& x, const opencloth::Points* start) {
	contacts_.clear();
	if (InContactScene()) {
		contact_scene_.FindContacts(x, start, cloth_.particles.size(), scene_time_, contacts_);
		return contacts_;
	}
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
	entered_contact_scene_ = InContactScene() && last_setup_ != scene.setup;
	last_setup_ = InContactScene() ? scene.setup : 0;
	if (last_setup_ != last_view_setup) {
		view_pending_ = true;
		if (last_setup_ > 0) collision.self = collision.ccd = true;		// a contact scene: its point
		last_view_setup = last_setup_;
	}
	drag_ = -1;
	gusts_.Reset(1);
	air_ = opencloth::Vec3(0, 0, 0);
	scene_time_ = next_time_ = 0;
	if (InContactScene()) {
		contact_scene_ = opencloth::MakeContactScene(scene.setup, scene.quads, scene.gsm);
		cloth_ = contact_scene_.cloth;
		ground_ = contact_scene_.ground;
		spacing_ = float(cloth_.particles.distance(0, 1));
		surface_edges_.clear();
		InitCollisionPass();
		InitSolver();
		return;
	}
	ground_ = opencloth::Ground();
	spacing_ = SoftBody() ? kSoftBodyCell : scene.size / float(scene.quads);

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
	InitCollisionPass();
	InitSolver();
}

void ClothMethod::InitCollisionPass() {
	pass_ready_ = false;
	if (!CanCollide() || SoftBody())
		return;
	std::unique_ptr<opencloth::BroadPhase> broad;
	if (collision.broad_phase == 1)
		broad.reset(new opencloth::HashBroadPhase(2 * spacing_));		// cells of twice the spacing, as the 0.1 demo
	pass_.Init(cloth_, spacing_, std::move(broad));
	pass_stats_ = opencloth::CollisionPassStats();
	pass_ready_ = true;
}

void ClothMethod::ContactModelUI(int in_solver) {
	int model = collision.ogc ? 1 : 0;
	const char* const names[] = { "proximity", "Offset Geometric Contact" };
	if (ImGui::Combo("contact model", &model, names, 2)) collision.ogc = model == 1;
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Proximity: every vertex closer than the thickness to a triangle, every edge to an edge.\n"
		                  "Offset Geometric Contact (Chen et al. 2025, #96): a vertex only with the one piece of a\n"
		                  "triangle (corner, edge, inside) whose offset block holds it, a piece triangles share once,\n"
		                  "two edges only by their insides.%s", in_solver == kAsEnergy ? "\nHere as OGC's contact energy in the solve."
		                  : in_solver == kAsConstraints ? "\nHere as hard constraints in the iterations, within OGC's displacement bounds."
		                  : in_solver == kAsProjections ? "\nHere as projective terms in the global step, within OGC's displacement bounds."
		                  : in_solver == kAsImplicit ? "\nHere as OGC's energy in the implicit step, within OGC's displacement bounds."
		                  : in_solver == kAsForces ? "\nHere as OGC's forces, capped for the explicit step, within OGC's displacement bounds." : "");
	if (collision.ogc) {		// OGC's views (DrawOgcViews), for any method
		ImGui::TextUnformatted("show");
		ImGui::SameLine();
		ImGui::Checkbox("OGC's contacts", &collision.show_ogc_contacts);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("A line from each contact's one piece to the other, through the cloth: a triangle's inside blue,\n"
			                  "its edge green, its corner orange, two edges magenta (found by the CPU's code where the cloth is).");
		ImGui::SameLine();
		ImGui::Checkbox("bounds", &collision.show_ogc_bounds);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Each particle's displacement bound (gamma 0.45 of its distance to the nearest piece it does not share):\n"
			                  "dark for 0, bright for the largest. A particle that moves no further cannot pass through the cloth.");
	}
	if ((in_solver == kAsEnergy || in_solver == kAsProjections || in_solver == kAsImplicit || in_solver == kAsForces) && collision.ogc) {
		ImGui::SliderFloat("contact energy k (N/m)", &collision.ogc_stiffness, 1e2f, 1e6f, "%.0f", ImGuiSliderFlags_Logarithmic);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip(in_solver != kAsProjections ? "OGC's energy k/2 (r - d)^2 within the thickness r, a log barrier below r/2 (Eq. 18)."
			                                         : "The projective term's weight: k/2 (d - r)^2 along the normal within the thickness r.");
	}
}

const opencloth::OgcContactEnergy* ClothMethod::SelfContactEnergy(const opencloth::Points& start, const opencloth::Points& ahead, opencloth::Real h) {
	self_in_solver_ = Collides() && pass_ready_ && collision.self && collision.ogc;
	if (!self_in_solver_)
		return nullptr;
	opencloth::SelfCollision& self = pass_.self();
	self.thickness = collision.thickness;
	// the pairs within reach that may be OGC's contacts within the substep
	// (#91): OGC's sets, two edges kept with their lines' closest points
	// within kOgcEdgeSlack of the thickness of both edges; the solver takes
	// OGC's contacts among them where the particles are
	self.ogc = true;
	self.ogc_edge_slack = opencloth::Real(opencloth::kOgcEdgeSlack) * collision.thickness;
	self.Gather(start, ahead, collision.thickness);
	self.ogc_edge_slack = 0;
	self_energy_.stiffness = opencloth::Real(collision.ogc_stiffness);
	self_energy_.radius = collision.thickness;
	self_energy_.friction = collision.self_friction;
	self_energy_.friction_epsilon = opencloth::Real(0.01) * h;		// VBD's eps_v, 0.01 m/s
	self_energy_.Build(self.mesh(), self.ogc_topology(), self.gathered());
	// the bounds at the start, as the GPU's (r_q for 10 m/s, gamma 0.45)
	const opencloth::Real gamma = opencloth::Real(0.45), max_speed = 10;
	self.Bounds(start, collision.thickness + max_speed * h / gamma, gamma, self_bounds_);
	return &self_energy_;
}

void ClothMethod::KeepWithinBounds(const opencloth::Points& start, opencloth::Vec3Array& q) const {
	if (!self_in_solver_ || self_bounds_.size() != q.size()) return;
	for (std::size_t i = 0; i < q.size(); i++) {
		const opencloth::Vec3 s = start(int(i)), e = opencloth::Vec3(q.x[i], q.y[i], q.z[i]) - s;
		const opencloth::Real l = opencloth::Length(e), b = self_bounds_[i];
		if (l > b && l > 0) {
			const opencloth::Vec3 x = s + (b / l) * e;
			q.x[i] = x.x; q.y[i] = x.y; q.z[i] = x.z;
		}
	}
}

std::function<void()> ClothMethod::SelfContactConstraints(const opencloth::Points& start, opencloth::Vec3Array& q, std::function<void()> then) {
	if (!self_in_solver_)
		return then;
	const opencloth::Real* inv_mass = cloth_.particles.inv_mass.data();
	return [this, start, &q, inv_mass, then]() {
		self_energy_.Project(opencloth::Points{ q.x.data(), q.y.data(), q.z.data() }, start, inv_mass, self_dx_);
		for (std::size_t i = 0; i < self_dx_.size() && i < q.size(); i++) {
			q.x[i] += self_dx_[i].x; q.y[i] += self_dx_[i].y; q.z[i] += self_dx_[i].z;
		}
		if (then) then();
		KeepWithinBounds(start, q);
	};
}

std::function<void()> ClothMethod::SelfBoundsAfterIteration(const opencloth::Points& start, opencloth::Vec3Array& q) {
	if (!self_in_solver_)
		return nullptr;
	return [this, start, &q]() { KeepWithinBounds(start, q); };
}

void ClothMethod::RunPass(const opencloth::Points& start, opencloth::Vec3Array& q, opencloth::Real h, bool obstacle_friction) {
	const bool on = Collides() && pass_ready_;
	pass_.self_collision = on && collision.self && !self_in_solver_;
	pass_.ccd = on && collision.ccd;
	// with the self-contacts in the solver (OGC's energy keeps a pair within the
	// thickness, its barrier from half of it in), CCD acts only below a quarter
	// of it: the fail-safe for a crossing, not a second contact response
	pass_.thickness = self_in_solver_ ? 0.25f * collision.thickness : collision.thickness;
	pass_.self_friction = collision.self_friction;
	pass_.self().ogc = collision.ogc;
	pass_.iterations = collision.iterations;
	pass_.passes = collision.passes;
	pass_.impact_zones = collision.impact_zones;
	pass_.untangle = collision.untangle;
	pass_.obstacle_friction = obstacle_friction;
	const auto t0 = std::chrono::steady_clock::now();
	pass_stats_ = pass_.Apply(start, q.x.data(), q.y.data(), q.z.data(), cloth_.particles.inv_mass.data(), h,
	                          [&](const opencloth::Points& x, const opencloth::Points* from, std::vector<opencloth::Contact>& out) {
		                          const std::vector<opencloth::Contact>& c = SceneContacts(x, from);
		                          out.insert(out.end(), c.begin(), c.end());
	                          });
	pass_ms_ += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
	KeepCollisionDebug();
}

void ClothMethod::PredictContacts(const opencloth::Points& start, opencloth::Real until, opencloth::Vec3Array& q,
                                  std::function<void()>& hook) {
	hook = nullptr;
	if (!collision.predictive || !Collides() || !pass_ready_)
		return;
	HoldStep(until, q);
	pass_.self_collision = collision.self && !self_in_solver_;		// with the self-contacts in the solver: the obstacles only
	pass_.thickness = collision.thickness;
	const auto t0 = std::chrono::steady_clock::now();
	pass_.Predict(start, opencloth::Points{ q.x.data(), q.y.data(), q.z.data() },
	              [&](const opencloth::Points& x, const opencloth::Points* from, std::vector<opencloth::Contact>& out) {
		              const std::vector<opencloth::Contact>& c = SceneContacts(x, from);
		              out.insert(out.end(), c.begin(), c.end());
	              });
	pass_ms_ += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
	const opencloth::Real* inv_mass = cloth_.particles.inv_mass.data();
	hook = [this, &q, inv_mass]() { pass_.Constrain(q.x.data(), q.y.data(), q.z.data(), inv_mass); };
}

void ClothMethod::KeepCollisionDebug() {
	const std::vector<int>& zones = pass_.self().zones();
	if (pass_stats_.ccd.zone_iterations > 0 && std::any_of(zones.begin(), zones.end(), [](int z) { return z >= 0; })) {
		shown_zones_ = zones;
		zones_hold_ = 60;
	}
	const opencloth::UntangleDebug& u = pass_.untangle_debug();
	if (!u.cut_edges.empty()) {
		shown_untangle_ = u;
		untangle_hold_ = 60;
	}
}

// OGC's contacts and bounds where the particles are now (Current(): a GPU
// method's read back), found by the CPU's code as the ogc demos do: the
// pairs OGC's sets keep within the thickness, OGC's contacts among them (a
// line from the one piece's closest point to the other's: a triangle's
// inside blue, its edge green, its corner orange, two edges magenta), and
// each particle's displacement bound as a point from dark (0) to bright (the
// largest), drawn through the cloth
void ClothMethod::DrawOgcViews(Renderer& renderer) {
	if (!collision.self || !collision.ogc || (!collision.show_ogc_contacts && !collision.show_ogc_bounds) || SoftBody())
		return;
	const opencloth::Cloth& cloth = Current();
	const opencloth::ParticleData& p = cloth.particles;
	if (cloth.triangles.empty() || p.size() == 0) return;
	if (ogc_view_particles_ != p.size()) {
		ogc_view_ = opencloth::SelfCollision();
		ogc_view_.Init(cloth);
		ogc_view_particles_ = p.size();
	}
	const opencloth::Points now{ p.x.data(), p.y.data(), p.z.data() };
	const opencloth::Real t = collision.thickness;
	glDisable(GL_DEPTH_TEST);
	if (collision.show_ogc_contacts) {
		ogc_view_.thickness = t;
		ogc_view_.ogc = true;
		ogc_view_.Gather(now, now, t);
		ogc_view_energy_.radius = t;
		ogc_view_energy_.Build(ogc_view_.mesh(), ogc_view_.ogc_topology(), ogc_view_.gathered());
		ogc_view_energy_.Contacts(now, now, ogc_view_contacts_, ogc_view_kinds_);
		static const glm::vec4 tint[4] = { glm::vec4(0.2f, 0.45f, 1.0f, 1), glm::vec4(0.1f, 0.85f, 0.3f, 1), glm::vec4(1.0f, 0.55f, 0.1f, 1),
		                                   glm::vec4(0.9f, 0.2f, 0.9f, 1) };
		for (int kind = 0; kind < 4; kind++) {
			lines_.clear();
			for (std::size_t k = 0; k < ogc_view_contacts_.size(); k++) {
				if (ogc_view_kinds_[k] != kind) continue;
				const opencloth::Contact& c = ogc_view_contacts_[k];
				opencloth::Vec3 a(0, 0, 0), b(0, 0, 0);
				for (int m = 0; m < 4; m++) {
					const opencloth::Vec3 x = now(c.i[m]);
					if (c.w[m] > 0) a += c.w[m] * x; else b -= c.w[m] * x;
				}
				lines_.insert(lines_.end(), { float(a.x), float(a.y), float(a.z), float(b.x), float(b.y), float(b.z) });
			}
			if (!lines_.empty()) renderer.Lines(lines_.data(), lines_.size() / 3, tint[kind]);
		}
	}
	if (collision.show_ogc_bounds) {		// the bounds for a substep of the contact scenes (16 a frame) at 10 m/s, gamma 0.45
		const opencloth::Real gamma = opencloth::Real(0.45), h = opencloth::Real(1.0 / 960);
		ogc_view_.thickness = t;
		ogc_view_.Bounds(now, t + 10 * h / gamma, gamma, ogc_view_bounds_);
		opencloth::Real largest = 0;
		for (opencloth::Real b : ogc_view_bounds_) largest = std::max(largest, b);
		for (int k = 0; k < 5; k++) {		// five shades
			debug_points_.clear();
			for (std::size_t i = 0; i < p.size(); i++) {
				const int shade = largest > 0 ? std::min(4, int(5 * ogc_view_bounds_[i] / largest)) : 0;
				if (shade == k) { debug_points_.push_back(float(p.x[i])); debug_points_.push_back(float(p.y[i])); debug_points_.push_back(float(p.z[i])); }
			}
			const float f = float(k) / 4;
			if (!debug_points_.empty()) renderer.Points(debug_points_.data(), debug_points_.size() / 3, 5.0f, glm::vec4(0.15f + 0.85f * f, 0.1f + 0.7f * f * f, 0.25f * (1 - f), 1));
		}
	}
	glEnable(GL_DEPTH_TEST);
}

void ClothMethod::DrawCollisionDebug(Renderer& renderer) {
	const opencloth::ParticleData& p = cloth_.particles;
	const opencloth::CollisionMesh& mesh = pass_.self().mesh();
	auto at = [&](std::vector<float>& out, int i) {
		out.push_back(float(p.x[std::size_t(i)])); out.push_back(float(p.y[std::size_t(i)])); out.push_back(float(p.z[std::size_t(i)]));
	};
	// the close pairs: a line from one side's closest point to the other's
	if (collision.show_pairs) {
		lines_.clear();
		for (const opencloth::Contact& c : pass_.self().gathered()) {
			opencloth::Vec3 a(0, 0, 0), b(0, 0, 0);
			for (int k = 0; k < c.count; k++) {
				const std::size_t i = std::size_t(c.i[k]);
				const opencloth::Vec3 x(p.x[i], p.y[i], p.z[i]);
				if (c.w[k] > 0) a += c.w[k] * x; else b -= c.w[k] * x;
			}
			lines_.insert(lines_.end(), { float(a.x), float(a.y), float(a.z), float(b.x), float(b.y), float(b.z) });
		}
		if (!lines_.empty()) renderer.Lines(lines_.data(), lines_.size() / 3, glm::vec4(1.0f, 0.9f, 0.2f, 1));
	}
	// the impact zones: each its colour, its particles and its edges
	if (collision.show_zones && zones_hold_ > 0 && shown_zones_.size() == p.size()) {
		static const glm::vec4 palette[6] = { glm::vec4(0.2f, 0.9f, 1.0f, 1.0f), glm::vec4(1.0f, 0.3f, 0.9f, 1.0f),
		                                      glm::vec4(0.5f, 1.0f, 0.3f, 1.0f), glm::vec4(1.0f, 0.6f, 0.1f, 1.0f),
		                                      glm::vec4(0.6f, 0.5f, 1.0f, 1.0f), glm::vec4(1.0f, 1.0f, 0.4f, 1.0f) };
		for (int k = 0; k < 6; k++) {
			debug_points_.clear();
			lines_.clear();
			for (std::size_t i = 0; i < p.size(); i++)
				if (shown_zones_[i] >= 0 && shown_zones_[i] % 6 == k) at(debug_points_, int(i));
			for (std::size_t e = 0; e < mesh.num_edges(); e++) {
				const int a = int(mesh.edges[2 * e]), b = int(mesh.edges[2 * e + 1]);
				const int za = shown_zones_[std::size_t(a)];
				if (za >= 0 && za == shown_zones_[std::size_t(b)] && za % 6 == k) { at(lines_, a); at(lines_, b); }
			}
			if (!debug_points_.empty()) renderer.Points(debug_points_.data(), debug_points_.size() / 3, 7.0f, palette[k]);
			if (!lines_.empty()) renderer.Lines(lines_.data(), lines_.size() / 3, palette[k]);
		}
	}
	// the untangling: the cut edges, the regions that went through, the particles moved back
	if (collision.show_untangle && untangle_hold_ > 0) {
		lines_.clear();
		for (int e : shown_untangle_.cut_edges) {
			at(lines_, int(mesh.edges[2 * std::size_t(e)]));
			at(lines_, int(mesh.edges[2 * std::size_t(e) + 1]));
		}
		if (!lines_.empty()) renderer.Lines(lines_.data(), lines_.size() / 3, glm::vec4(1.0f, 0.15f, 0.1f, 1));
		debug_points_.clear();
		for (int i : shown_untangle_.through) at(debug_points_, i);
		if (!debug_points_.empty()) renderer.Points(debug_points_.data(), debug_points_.size() / 3, 6.0f, glm::vec4(1.0f, 0.55f, 0.1f, 1));
		debug_points_.clear();
		for (int i : shown_untangle_.moved) at(debug_points_, i);
		if (!debug_points_.empty()) renderer.Points(debug_points_.data(), debug_points_.size() / 3, 9.0f, glm::vec4(1, 1, 1, 1));
	}
	if (zones_hold_ > 0) zones_hold_--;
	if (untangle_hold_ > 0) untangle_hold_--;
}

void ClothMethod::CollideStep(const opencloth::Points& start, opencloth::Real until, opencloth::Real h, opencloth::Vec3Array& q,
                              bool obstacle_friction) {
	HoldStep(until, q);
	RunPass(start, q, h, obstacle_friction);
}

void ClothMethod::AfterStep(opencloth::Real dt) {
	OPENCLOTH_PROFILE("Collisions (after the step)");
	if (PositionBased() || !Collides() || frame_start_.size() != cloth_.particles.size())
		return;
	// the step's motion, from where the particles were before it to where the
	// integrator put them: the obstacles (their friction is the integrator's
	// own), self-collision and CCD
	opencloth::ParticleData& p = cloth_.particles;
	corrected_.x = p.x; corrected_.y = p.y; corrected_.z = p.z;
	// the self-collision was on the velocities (CollideSelf): CCD here, as the fail-safe
	const bool self = collision.self;
	if (velocity_self_) collision.self = false;
	RunPass(opencloth::Points{ frame_start_.x.data(), frame_start_.y.data(), frame_start_.z.data() }, corrected_, dt, false);
	collision.self = self;
	if (velocity_self_)
		pass_stats_.gathered = pass_.self().gathered().size();		// the pairs CollideSelf() watched
	delta_.resize(p.size());
	for (std::size_t i = 0; i < p.size(); i++) {
		delta_.x[i] = corrected_.x[i] - p.x[i];
		delta_.y[i] = corrected_.y[i] - p.y[i];
		delta_.z[i] = corrected_.z[i] - p.z[i];
	}
	ApplyCorrection(delta_, dt);
}

void ClothMethod::ApplyCorrection(const opencloth::Vec3Array& delta, opencloth::Real dt) {
	opencloth::ParticleData& p = cloth_.particles;
	const opencloth::Real inv = opencloth::Real(1.0) / dt;
	for (std::size_t i = 0; i < p.size(); i++) {
		p.x[i] += delta.x[i]; p.y[i] += delta.y[i]; p.z[i] += delta.z[i];
		if (p.inv_mass[i] > 0) {
			p.vx[i] += delta.x[i] * inv; p.vy[i] += delta.y[i] * inv; p.vz[i] += delta.z[i] * inv;
		}
	}
}

void ClothMethod::BeforeStep(opencloth::Real dt) {
	OPENCLOTH_PROFILE("Collisions (before the step)");
	pass_ms_ = 0;
	if (InContactScene()) {
		scene_time_ = next_time_;
		next_time_ += dt;
		if (!PositionBased())
			for (std::size_t k = 0; k < contact_scene_.held.size(); k++)
				MovePinned(int(contact_scene_.held[k]), contact_scene_.HeldPosition(k, scene_time_));
	}
	// a force-based method's collision pass starts from here (AfterStep)
	velocity_self_ = false;
	if (!PositionBased() && Collides()) {
		const opencloth::ParticleData& p = cloth_.particles;
		frame_start_.x = p.x; frame_start_.y = p.y; frame_start_.z = p.z;
		// its self-collision: the pairs that may come within the thickness
		// over the step, on the straight paths the velocities and gravity give
		// (with the self-contacts in the solve, #96: those, in each substep)
		if (collision.self && pass_ready_ && !(collision.ogc && SubstepContacts())) {
			const auto t0 = std::chrono::steady_clock::now();
			pass_.thickness = collision.thickness;
			pass_.self_friction = collision.self_friction;
			pass_.self().ogc = collision.ogc;
			ahead_.resize(p.size());
			const opencloth::Real fall = opencloth::Real(0.5 * 9.81) * dt * dt;
			for (std::size_t i = 0; i < p.size(); i++) {
				ahead_.x[i] = p.x[i] + dt * p.vx[i];
				ahead_.y[i] = p.y[i] + dt * p.vy[i] - fall;
				ahead_.z[i] = p.z[i] + dt * p.vz[i];
			}
			pass_.GatherAhead(opencloth::Points{ p.x.data(), p.y.data(), p.z.data() },
			                  opencloth::Points{ ahead_.x.data(), ahead_.y.data(), ahead_.z.data() });
			velocity_self_ = true;
			substep_count_ = 0;
			pass_ms_ += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
		}
	} else {
		frame_start_.x.clear(); frame_start_.y.clear(); frame_start_.z.clear();
	}
}

void ClothMethod::HoldSubstep(opencloth::Real until, opencloth::Real h, opencloth::Vec3Array* x_last) {
	if (!InContactScene() || PositionBased())
		return;
	opencloth::ParticleData& p = cloth_.particles;
	if (x_last)
		for (std::uint32_t i : contact_scene_.held) {
			x_last->x[i] = p.x[i]; x_last->y[i] = p.y[i]; x_last->z[i] = p.z[i];
		}
	contact_scene_.HoldAt(scene_time_ + until, p.x.data(), p.y.data(), p.z.data());
	for (std::size_t k = 0; k < contact_scene_.held.size(); k++) {
		const opencloth::Vec3 v = (contact_scene_.HeldPosition(k, scene_time_ + until + h) - contact_scene_.HeldPosition(k, scene_time_ + until)) / h;
		p.set_velocity(int(contact_scene_.held[k]), v.x, v.y, v.z);
	}
}

const opencloth::OgcContactEnergy* ClothMethod::SubstepStart(opencloth::Real h, const opencloth::Vec3Array* x_last) {
	const opencloth::ParticleData& p = cloth_.particles;
	if (collision.ogc && SubstepContacts()) {		// the self-contacts in the step (#96)
		self_in_solver_ = false;
		if (!Collides() || !pass_ready_ || !collision.self) return nullptr;
		const auto t0 = std::chrono::steady_clock::now();
		sub_start_.x = p.x; sub_start_.y = p.y; sub_start_.z = p.z;
		const opencloth::Real fall = opencloth::Real(0.5 * 9.81) * h * h;
		ahead_.resize(p.size());
		for (std::size_t i = 0; i < p.size(); i++) {
			const opencloth::Real vx = x_last ? (p.x[i] - x_last->x[i]) / h : p.vx[i], vy = x_last ? (p.y[i] - x_last->y[i]) / h : p.vy[i],
			                      vz = x_last ? (p.z[i] - x_last->z[i]) / h : p.vz[i];
			ahead_.x[i] = p.x[i] + h * vx;
			ahead_.y[i] = p.y[i] + h * vy - fall;
			ahead_.z[i] = p.z[i] + h * vz;
		}
		const opencloth::OgcContactEnergy* e = SelfContactEnergy(opencloth::Points{ sub_start_.x.data(), sub_start_.y.data(), sub_start_.z.data() },
		                                                         opencloth::Points{ ahead_.x.data(), ahead_.y.data(), ahead_.z.data() }, h);
		pass_ms_ += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
		return e;
	}
	if (!velocity_self_)
		return nullptr;
	sub_start_.x = p.x; sub_start_.y = p.y; sub_start_.z = p.z;
	// the close pairs gathered again every collision.regather substeps, on
	// the paths over twice that
	// (and at least eight times a 1/60 s frame: a method of few substeps, as
	// implicit Euler's sixteen, still crumpled a tightening twist)
	const int per_frame = int(std::lround(1.0 / (60.0 * double(h))));
	const int every = std::min(collision.regather, std::max(1, per_frame / 8));
	if (collision.regather > 0 && ++substep_count_ % every == 0) {
		const auto t0 = std::chrono::steady_clock::now();
		const opencloth::Real span = 2 * opencloth::Real(every) * h;
		const opencloth::Real fall = opencloth::Real(0.5 * 9.81) * span * span;
		ahead_.resize(p.size());
		for (std::size_t i = 0; i < p.size(); i++) {
			ahead_.x[i] = p.x[i] + span * p.vx[i];
			ahead_.y[i] = p.y[i] + span * p.vy[i] - fall;
			ahead_.z[i] = p.z[i] + span * p.vz[i];
		}
		pass_.GatherAhead(opencloth::Points{ p.x.data(), p.y.data(), p.z.data() },
		                  opencloth::Points{ ahead_.x.data(), ahead_.y.data(), ahead_.z.data() });
		pass_ms_ += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
	}
	return nullptr;
}

void ClothMethod::AddContactForces(const opencloth::OgcContactEnergy* e, opencloth::Real h, const opencloth::Vec3Array* v, opencloth::Vec3Array& f) const {
	if (!e) return;
	const opencloth::ParticleData& p = cloth_.particles;
	const opencloth::Points x{ p.x.data(), p.y.data(), p.z.data() };
	const opencloth::Points vel = v ? opencloth::Points{ v->x.data(), v->y.data(), v->z.data() } : opencloth::Points{ p.vx.data(), p.vy.data(), p.vz.data() };
	for (std::size_t i = 0; i < p.size(); i++) {
		if (!(p.inv_mass[i] > 0)) continue;
		opencloth::Vec3 add(0, 0, 0);
		if (e->AddExplicit(int(i), x, vel, h, p.mass[i], add)) { f.x[i] += add.x; f.y[i] += add.y; f.z[i] += add.z; }
	}
}

void ClothMethod::CollideSelf(opencloth::Real h, opencloth::Vec3Array* x_last) {
	OPENCLOTH_PROFILE("Self-collision");
	if (self_in_solver_ && SubstepContacts()) {		// the self-contacts were in the step: the bounds
		opencloth::ParticleData& p = cloth_.particles;
		if (self_bounds_.size() != p.size() || sub_start_.size() != p.size()) return;
		for (std::size_t i = 0; i < p.size(); i++) {
			if (!(p.inv_mass[i] > 0)) continue;
			const opencloth::Vec3 s(sub_start_.x[i], sub_start_.y[i], sub_start_.z[i]), e = opencloth::Vec3(p.x[i], p.y[i], p.z[i]) - s;
			const opencloth::Real l = opencloth::Length(e), b = self_bounds_[i];
			if (l > b && l > 0) {
				const opencloth::Vec3 d = (b / l) * e;
				p.x[i] = s.x + d.x; p.y[i] = s.y + d.y; p.z[i] = s.z + d.z;
				p.vx[i] = d.x / h; p.vy[i] = d.y / h; p.vz[i] = d.z / h;		// the move it is left
				if (x_last) x_last->set(i, p.x[i] - d.x, p.y[i] - d.y, p.z[i] - d.z);		// Verlet's velocity, the same
			}
		}
		return;
	}
	if (!velocity_self_ || sub_start_.size() != cloth_.particles.size())
		return;
	const auto t0 = std::chrono::steady_clock::now();
	opencloth::ParticleData& p = cloth_.particles;
	const opencloth::Points from{ sub_start_.x.data(), sub_start_.y.data(), sub_start_.z.data() };
	if (!x_last) {
		pass_.ApplyVelocities(p.x.data(), p.y.data(), p.z.data(), p.vx.data(), p.vy.data(), p.vz.data(), p.inv_mass.data(), h, &from);
	} else {
		verlet_v_.resize(p.size());
		for (std::size_t i = 0; i < p.size(); i++) {
			verlet_v_.x[i] = (p.x[i] - x_last->x[i]) / h;
			verlet_v_.y[i] = (p.y[i] - x_last->y[i]) / h;
			verlet_v_.z[i] = (p.z[i] - x_last->z[i]) / h;
		}
		pass_.ApplyVelocities(p.x.data(), p.y.data(), p.z.data(), verlet_v_.x.data(), verlet_v_.y.data(), verlet_v_.z.data(),
		                      p.inv_mass.data(), h, &from);
	}
	pass_ms_ += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

bool ClothMethod::TakeView(glm::vec3& target, float& distance, float& yaw, float& pitch) {
	if (!view_pending_)
		return false;
	view_pending_ = false;
	if (InContactScene()) {
		const opencloth::ContactScene& s = contact_scene_;
		target = glm::vec3(float(s.look_at.x), float(s.look_at.y), float(s.look_at.z));
		distance = float(s.view_distance);
		yaw = float(s.view_yaw);
		pitch = float(s.view_pitch);
	} else {
		const Camera fresh;
		target = fresh.target;
		distance = fresh.distance;
		yaw = fresh.yaw;
		pitch = fresh.pitch;
	}
	return true;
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
	// the ground: a grid of 1 m squares
	lines_.clear();
	for (int i = -10; i <= 10; i++) {
		const float f = float(i);
		lines_.insert(lines_.end(), { f, 0, -10, f, 0, 10, -10, 0, f, 10, 0, f });
	}
	renderer.Lines(lines_.data(), lines_.size() / 3, glm::vec4(0.45f, 0.45f, 0.45f, 1));

	if (InContactScene()) {
		const opencloth::ContactScene& s = contact_scene_;
		if (s.sphere) {
			static const SphereMesh sphere;
			const glm::vec3 c(float(s.centre.x), float(s.centre.y), float(s.centre.z));
			const float r = float(s.radius);
			renderer.Mesh(sphere.xyz.data(), sphere.xyz.data(), sphere.xyz.size() / 3, sphere.indices.data(), sphere.indices.size(),
			              glm::vec4(0.55f, 0.55f, 0.6f, 1), glm::scale(glm::translate(glm::mat4(1), c), glm::vec3(r)));
			// eight meridians turning with it, so that its spin shows
			lines_.clear();
			const float turn = float(s.SphereAngle(scene_time_)), lift = 1.003f * r;
			for (int m = 0; m < 8; m++) {
				const float a = turn + float(m) * 3.14159265f / 4;
				for (int k = 0; k < 24; k++)
					for (int e = 0; e < 2; e++) {
						const float t = float(k + e) * 3.14159265f / 24;
						lines_.insert(lines_.end(), { c.x + lift * std::sin(t) * std::cos(a), c.y + lift * std::cos(t), c.z - lift * std::sin(t) * std::sin(a) });
					}
			}
			renderer.Lines(lines_.data(), lines_.size() / 3, glm::vec4(0.3f, 0.3f, 0.35f, 1));
		}
		if (!s.funnel.triangles.empty())
			DrawShape(renderer, s.funnel, false);
	} else if (scene.shape != 0) {
		// the still shape: the table flat (every triangle its own vertices), the torus smooth
		DrawShape(renderer, scene.shape == 1 ? GetShapes().table : GetShapes().torus, scene.shape == 1);
	}

	if (scene.ellipsoid && !InContactScene()) {
		static const SphereMesh sphere;
		renderer.Mesh(sphere.xyz.data(), sphere.xyz.data(), sphere.xyz.size() / 3,
		              sphere.indices.data(), sphere.indices.size(),
		              glm::vec4(0.55f, 0.55f, 0.6f, 1), ellipsoid_matrix_);
	}

	if (!RenderCloth(renderer, camera)) {
		DrawCloth(renderer);
		if (collision.show_bvh && Collides() && pass_ready_)
			DrawBvh(renderer);
		if (Collides() && pass_ready_)
			DrawCollisionDebug(renderer);
	}
	DrawOgcViews(renderer);		// any method, CPU or GPU
}

// one level of the collision pass's BVH over the triangles (or the leaves),
// from cool (the root) to warm (the leaves)
void ClothMethod::DrawBvh(Renderer& renderer) {
	const auto* bvh = dynamic_cast<const opencloth::BvhBroadPhase*>(&pass_.self().broad_phase());
	if (!bvh)
		return;
	lines_.clear();
	const opencloth::Bvh& tree = bvh->triangle_tree();
	const int level = collision.bvh_level;
	tree.ForEachNode([&](const opencloth::Box& b, int depth, bool leaf) {
		if (depth == level || (leaf && depth < level))
			opencloth::AppendBoxLines(b, lines_);
	});
	const float t = tree.depth() > 0 ? std::min(1.0f, float(level) / float(tree.depth())) : 0.0f;
	renderer.Lines(lines_.data(), lines_.size() / 3, glm::vec4(0.3f + 0.7f * t, 0.9f - 0.4f * t, 1.0f - 0.8f * t, 1.0f));
}

void ClothMethod::DrawCollisionUI() {
	if (!CanCollide() || SoftBody() || !ImGui::CollapsingHeader("Collision", ImGuiTreeNodeFlags_DefaultOpen))
		return;
	ImGui::Checkbox("self-collision", &collision.self);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("The cloth's layers kept the thickness apart, pushed a few times with the obstacles kept, then Coulomb "
		                  "friction between them.");
	ImGui::SameLine();
	ImGui::Checkbox("CCD", &collision.ccd);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Continuous collision detection: the motion checked from start to end, contacts pushed apart, and a "
		                  "fail-safe that puts back what still crosses, so the cloth never passes through itself; the obstacles' "
		                  "contacts are also found along the paths.\nThe GPU methods (#92): with the displacement bounds off and the "
		                  "proximity tests, 'resolve passes' passes of CCD after each substep's self-collision (no impact zones or "
		                  "fail-safe on the GPU yet).");
	ImGui::TextDisabled(PositionBased() ? "Every substep, on the solver's end positions." : "In each substep, impulses on the velocities stop close pairs (Bridson et al. 2002); once a step, CCD on the step's motion.");
	if (!collision.self && !collision.ccd)
		return;
	ImGui::SliderFloat("thickness (m)", &collision.thickness, 0.001f, 0.05f, "%.3f", ImGuiSliderFlags_Logarithmic);
	if (collision.self) {
		ContactModelUI(SelfContactsInSolver());
		ImGui::SliderFloat("friction between layers", &collision.self_friction, 0.0f, 1.0f, "%.2f");
		ImGui::SliderInt("push iterations", &collision.iterations, 1, 20);
		if (!PositionBased()) {
			ImGui::SliderInt("gather every (substeps)", &collision.regather, 1, 64);
			if (ImGui::IsItemHovered())
				ImGui::SetTooltip("The close pairs gathered again every this many substeps, on the paths the velocities give. "
				                  "Fewer: cleaner tight folds and twists, slower; more: faster, but a tightening twist crumples.");
		}
	}
	if (collision.ccd) {
		ImGui::SliderInt("resolve passes", &collision.passes, 1, 20);
		ImGui::Checkbox("impact zones", &collision.impact_zones);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Rigid impact zones (Provot 1997, Bridson et al. 2002): the particles of pairs that still cross after "
			                  "the resolve passes move together as rigid bodies, merged until nothing crosses; only then does the "
			                  "fail-safe put particles back where they started.");
		ImGui::SameLine();
		ImGui::Checkbox("predictive", &collision.predictive);
		ImGui::SameLine();
		ImGui::Checkbox("untangle", &collision.untangle);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Untangling (Baraff, Witkin and Kass 2003): a cloth already through itself (dragged through, CCD "
			                  "turned on late) has the regions that went through moved back, step after step, until it is free; "
			                  "the continuous checks wait until then.");
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Predictive contacts (PBD, XPBD, SBD): the obstacles' contacts and the close pairs found after the "
			                  "solver predicts, and kept inside its iterations with its constraints, instead of pushed apart after them.");
	}
	const char* broad[2] = { "BVH (refitted)", "spatial hash" };
	if (ImGui::Combo("broad phase", &collision.broad_phase, broad, 2))
		InitCollisionPass();
	const opencloth::CollisionPassStats& s = pass_stats_;
	ImGui::Text("obstacles %zu, close pairs %zu; CCD contacts %zu, passes %d, in %zu zones %zu, put back %zu", s.obstacles,
	            s.gathered, s.ccd.contacts, s.ccd.passes, s.ccd.zones, s.ccd.zone_particles, s.ccd.frozen);
	if (s.untangle.intersections)
		ImGui::Text("tangled: %zu crossings, %zu regions through, %zu particles moved back", s.untangle.intersections, s.untangle.regions,
		            s.untangle.moved);
	ImGui::Text("%.2f ms per step", pass_ms_);
	ImGui::TextUnformatted("show");
	ImGui::SameLine();
	ImGui::Checkbox("close pairs", &collision.show_pairs);
	if (ImGui::IsItemHovered()) ImGui::SetTooltip("Yellow: a line between the closest points of each pair of the cloth kept apart.");
	ImGui::SameLine();
	ImGui::Checkbox("zones", &collision.show_zones);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Each rigid impact zone in its colour: its particles and edges (held a second after the last step that had one).");
	ImGui::SameLine();
	ImGui::Checkbox("untangling", &collision.show_untangle);
	if (ImGui::IsItemHovered())
		ImGui::SetTooltip("Red: the edges that cross the cloth (the cut); orange: the regions that went through; white: the particles "
		                  "moved back (held a second).");
	if (const auto* bvh = pass_ready_ ? dynamic_cast<const opencloth::BvhBroadPhase*>(&pass_.self().broad_phase()) : nullptr) {
		const int depth = bvh->triangle_tree().depth();
		ImGui::Checkbox("show BVH", &collision.show_bvh);
		if (collision.show_bvh) {
			ImGui::SameLine();
			ImGui::SetNextItemWidth(120);
			ImGui::SliderInt("level", &collision.bvh_level, 0, std::max(depth, 0));
			ImGui::TextDisabled("%zu nodes, depth %d; rebuilt %d times", bvh->triangle_tree().num_nodes(), depth, bvh->rebuilds());
		}
	}
}

void ClothMethod::DrawShape(Renderer& renderer, const opencloth::TriangleMesh& m, bool flat) {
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

void ClothMethod::DrawCloth(Renderer& renderer) {
	const opencloth::ParticleData& p = cloth_.particles;
	const std::size_t n = p.size();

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
			const int layers = InContactScene() && !colored ? contact_scene_.layers : 1;
			if (layers > 1) {
				// scene 5's layers each their own colour, so that one through another shows
				static const glm::vec4 shades[3] = { glm::vec4(0.86f, 0.32f, 0.3f, 1), glm::vec4(0.3f, 0.55f, 0.86f, 1),
				                                     glm::vec4(0.93f, 0.72f, 0.25f, 1) };
				const std::size_t per = t.size() / std::size_t(layers);		// the layers are equal grids, one after another
				for (int l = 0; l < layers; l++)
					renderer.Mesh(xyz_.data(), normals_.data(), n, t.data() + std::size_t(l) * per, per, shades[l % 3]);
			} else {
				renderer.Mesh(xyz_.data(), normals_.data(), n, t.data(), t.size(),
				              colored ? glm::vec4(0.35f, 0.35f, 0.38f, 1) : glm::vec4(0.85f, 0.45f, 0.25f, 1));
			}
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
		const opencloth::Vec3& look = contact_scene_.look_at;
		const glm::vec3 from = InContactScene() ? glm::vec3(float(look.x), float(look.y) + 1.0f, float(look.z)) : glm::vec3(0.0f, scene.size + 1.5f, 0.0f);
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

// the 0.1 demos' scene: true if what changed restarts the simulation
bool ClothMethod::DrawDemoSceneUI() {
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
	const char* contacts[] = { "slide", "stop (0.1 demos)" };
	ImGui::Combo("ellipsoid contact", &scene.contact, contacts, 2);
	ImGui::SliderFloat("contact friction", &scene.friction, 0.0f, 1.0f, "%.2f");
	ImGui::SliderFloat("collision margin", &scene.margin, 0.0f, 0.2f, "%.3f");
	ImGui::TextDisabled("The body, quads, fabric, density, the ellipsoid and the shape restart the simulation.");
	if (scene.shape != 0)
		ImGui::TextDisabled("The GPU methods collide with the ellipsoid and the ground, not the shape.");
	ImGui::TextDisabled("\"stop\" with margin 0 is the 0.1 demos' contact.");
	return changed;
}

void ClothMethod::DrawUI() {
	if (ImGui::CollapsingHeader("Scene", ImGuiTreeNodeFlags_DefaultOpen)) {
		bool changed = false;
		const char* setups[] = { "the 0.1 demos' scene", "1 drape on a sphere", "2 cloth on a rotating sphere", "3 twisted cloth",
		                         "4 cloth through a funnel", "5 layers on a rotating sphere" };
		changed |= ImGui::Combo("scene", &scene.setup, setups, 1 + opencloth::kNumContactScenes);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("1 to 5: the contact benchmark scenes (#64), the same for every method, to compare their contact handling.");
		if (InContactScene()) {
			changed |= ImGui::SliderInt("quads per side", &scene.quads, 4, 60);
			changed |= ImGui::SliderFloat("fabric (g/m^2)", &scene.gsm, 50.0f, 500.0f, "%.0f");
			static const char* about[] = {
				"",
				"A 2 m cloth falls onto a sphere of 0.5 m radius and settles in folds round it.",
				"A 2 m cloth falls onto a sphere of 0.5 m radius resting on the ground, which spins up after 1.5 s: the sphere's "
				"friction (0.8) winds the cloth round it while the ground's (0.3) holds back the hem lying on it.",
				"A ribbon 1 m long and 25 cm wide, held at its ends, which turn opposite ways where they are (half a turn "
				"each in 8 s): it narrows in the middle and folds onto itself.",
				"A 1 m cloth falls flat into a funnel, nothing held: it slides down the wall, takes the funnel's shape and crumples through its 50 cm neck.",
				"Three 2 m cloths, each turned 15 degrees from the one below, fall onto the sphere of scene 2, which spins up after "
				"1.5 s; the layers drag on each other and on the ground.",
			};
			ImGui::TextWrapped("%s", about[scene.setup]);
			ImGui::TextDisabled("%.1f s of %.0f s; friction %.2f, the ground's %.2f; obstacles kept %.0f cm off.", double(scene_time_),
			                    double(contact_scene_.duration), double(contact_scene_.friction), double(contact_scene_.ground.friction),
			                    double(contact_scene_.offset) * 100);
			ImGui::TextDisabled("Entering these scenes turns on self-collision and CCD (Collision, below).");
			ImGui::TextDisabled("The cloth is softer here: every method's bending x%.3f, its shear x%.2f (the sliders keep their values).",
			                    double(contact_scene_.bend_scale), double(contact_scene_.shear_scale));
		} else {
			if (scene.setup > 0 && CanSimulateCloth())
				ImGui::TextDisabled("This method runs the 0.1 scene only.");
			changed |= DrawDemoSceneUI();
		}
		if (changed)
			Init();
	}
	DrawCollisionUI();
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
