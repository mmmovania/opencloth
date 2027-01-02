// Last modified: 1 January 2027
// app/methods/gpu_verlet_method.cpp: the GPU methods, cloth in GLSL
// fragment shaders (demos/common/gpu_cloth.h). The cloth is drawn straight
// from the solver's textures; its positions come back to the CPU only to pick
// a particle with the mouse.
//  - GPU PBD: the cloth of Simon Green, "Stupid OpenGL Shader Tricks", NVIDIA,
//    GDC 2003: Thomas Jakobsen's position-based Verlet ("Advanced Character
//    Physics", GDC 2001), with structural, shear and bending distance
//    constraints solved per particle (Jacobi). Demo glsl_pbd;
//    opencloth::JacobiVerlet computes the same on the CPU.
//  - GPU Implicit Euler: the GPU implicit Euler and conjugate gradients of
//    Rodriguez-Navarro and Susin, "Non structured meshes for Cloth GPU
//    simulation using FEM" (VRIPHYS 2006), with Baraff and Witkin's springs.
//    Demo glsl_implicit_euler; opencloth::GridImplicitEuler
//    computes the same on the CPU.
//  - GPU Mass Spring Verlet: the 0.1 demo OpenCloth_Verlet_GLSL(GPGPU):
//    mass-spring forces on the grid and position Verlet, strain limiting and
//    contact in a second pass. Demo glsl_mass_spring_verlet;
//    opencloth::GridSpringVerlet computes the same on the CPU.
//  - GPU Explicit Euler, Semi-implicit Euler, Midpoint and RK4 (#77): the
//    0.1 demos OpenCloth_ExplicitEuler and OpenCloth_SemiImplicit. Demos in
//    demos/explicit_glsl; opencloth::GridExplicitEuler on the CPU.
//  - GPU IMEX (#77): the 0.1 demo OpenCloth_IMEX (Desbrun, Schröder and
//    Barr, GI 1999), its filter by conjugate gradients. Demo
//    glsl_imex; opencloth::GridImex on the CPU.
//  - GPU XPBD (#78): extended position based dynamics (Macklin, Mueller and
//    Chentanez, MIG 2016) on the grid's springs, the multipliers in textures,
//    12 groups of springs that share no particle (or Jacobi). Demo
//    glsl_xpbd; opencloth::GridXpbd on the CPU.
//  - GPU SBD (#78): strain based dynamics (Mueller, Chentanez, Kim and
//    Macklin, SCA 2014) on the grid's triangles, 8 groups of triangles that
//    share no particle and 6 of bending triples (or Jacobi). Demo
//    glsl_sbd; opencloth::GridSbd on the CPU.
//  - GPU PD (#80): projective dynamics (Bouaziz et al. 2014), each iteration
//    the local projections and one Jacobi sweep of the global step in one
//    pass, with Chebyshev acceleration (Wang 2015). Demo
//    glsl_pd; opencloth::GridPd on the CPU.
//  - GPU VBD (#79): vertex block descent (Chen et al. 2024), the particles
//    in five colours (i + 2j mod 5), one pass a colour, each a Newton step on
//    its 3 x 3 block. Demo glsl_vbd; opencloth::GridVbd on
//    the CPU.
#include "methods.h"
#include "mass_spring_ui.h"
#include "real_slider.h"
#include "../camera.h"
#include "../cloth_method.h"
#include "../renderer.h"
#include "../../demos/common/gpu_cloth.h"
#include "../../demos/common/gpu_debug.h"
#include "../../demos/common/gpu_stages.h"
#include "../../demos/common/gpu_explicit.h"
#include "../../demos/common/gpu_implicit.h"
#include "../../demos/common/gpu_meshless.h"
#include "../../demos/common/gpu_self_collision.h"
#include "../../demos/common/gpu_imex.h"
#include "../../demos/common/gpu_pd.h"
#include "../../demos/common/gpu_precompile.h"
#include "../../demos/common/gpu_sbd.h"
#include "../../demos/common/gpu_vbd.h"
#include "../../demos/common/gpu_xpbd.h"

#include "opencloth/energy.h"
#include "opencloth/grid_spring_verlet.h"
#include "opencloth/jacobi_verlet.h"
#include "opencloth/list_corotated_fem.h"
#include "opencloth/list_meshless_fem.h"
#include "opencloth/meshless_cloth.h"
#include "opencloth/meshless_fem.h"

#include <imgui.h>

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace {

// what the two share: the GPU cloth, drawing, picking and the timer
class GpuMethod : public ClothMethod {
protected:
	bool CanSimulateSoftBody() const override { return false; }		// textures of a grid
	bool HasWind() const override { return false; }		// not in the shaders yet
	// every contact scene (#76: the ribbon's rectangle, its held ends, the
	// layers' three grids); GPU PBD keeps the cloth off itself (#76), the
	// other two can still pass through it
	bool CanRunContactScenes() const override { return true; }
	bool CanCollide() const override { return false; }			// no collision pass on the GPU
public:
	void Step(opencloth::Real dt) override {
		const gpu_obstacles::Obstacles o = SceneObstacles(dt);
		ReadTimer();
		const bool timing = !query_pending_;
		gpu_stages::Get().BeginFrame();		// --gpu-bench: the time by stage (#91; reads the last frame's first, outside the timer)
		if (timing) glBeginQuery(GL_TIME_ELAPSED, query_);
		GpuStep(dt, o);
		gpu_stages::Get().EndFrame();
		if (timing) {
			glEndQuery(GL_TIME_ELAPSED);
			query_pending_ = true;
		}
	}

	double GpuStepMs() const override { return gpu_ms_; }
	const opencloth::Cloth& Current() override {
		gpu_.Read(cloth_.particles);
		return cloth_;
	}
	double Stretch() const override { return -1.0; }		// the particles are on the GPU

	bool OnMouse(const MouseEvent& event) override {
		if (event.type == MouseEvent::Press)
			gpu_.Read(cloth_.particles);		// pick from the current positions
		return ClothMethod::OnMouse(event);
	}

protected:
	// one step with the obstacles 'o'; a solver sets their friction in the 0.1
	// scene (o.coulomb false), the contact scene's otherwise
	virtual void GpuStep(opencloth::Real dt, const gpu_obstacles::Obstacles& o) = 0;

	// what the GPU collides with: in the 0.1 scene the ground and the ellipsoid
	// (radius 0 when it is off); in a contact scene the ground, the spinning
	// sphere or the funnel (a distance field), kept 'offset' off, with
	// Coulomb's friction (the sphere's surface moving at the middle of the step)
	gpu_obstacles::Obstacles SceneObstacles(opencloth::Real dt) {
		if (!InContactScene()) {
			opencloth::Ellipsoid e = ellipsoid_;
			e.radius = scene.ellipsoid ? 1.0f + scene.margin : 0.0f;
			return gpu_obstacles::Obstacles::Ellipsoid(e);
		}
		const opencloth::ContactScene& s = contact_scene_;
		gpu_obstacles::Obstacles o;
		o.ground = true;
		o.ground_y = float(s.ground.height);
		o.offset = float(s.offset);
		o.coulomb = true;
		o.friction = float(s.friction);
		o.ground_friction = float(s.ground.friction);
		o.sphere = s.sphere;
		o.sphere_centre = s.centre;
		o.sphere_radius = float(s.radius);
		o.sphere_spin = float(s.SphereSpin(scene_time_ + dt / 2));
		if (!s.funnel.triangles.empty())
			o.field = &FunnelField(s);
		o.held_axis_point = s.axis_point;
		o.held_axis = s.axis;
		o.held_twist = float(s.twist);
		o.held_squeeze = float(s.squeeze);
		o.time = float(scene_time_);
		return o;
	}
	// the funnel as a distance field (the unsigned distance to its open
	// surface, 2 cm cells as the web app's), built once for every GPU method
	static const gpu_obstacles::Field3D& FunnelField(const opencloth::ContactScene& s) {
		static gpu_obstacles::Field3D field;
		if (field.texture)
			return field;
		const opencloth::TriangleMesh& m = s.funnel;
		opencloth::Box bounds;
		for (const opencloth::Vec3& v : m.vertices) bounds.Add(v);
		bounds.Grow(opencloth::Real(0.1));
		opencloth::SdfCollider sdf;
		sdf.Build([&](const opencloth::Vec3& p) {
			opencloth::Real best = opencloth::Real(1e30);
			s.funnel_collider.tree().Nearest(p, best, [&](int t) {
				const std::uint32_t* v = &m.triangles[3 * std::size_t(t)];
				return opencloth::Length(p - opencloth::ClosestPointOnTriangle(p, m.vertices[v[0]], m.vertices[v[1]], m.vertices[v[2]]));
			});
			return best;
		}, bounds, opencloth::Real(0.02));
		field.Create(sdf);
		return field;
	}

	// a new GPU cloth of the scene's grids (a contact scene's: the ribbon's
	// rectangle, the layers' three grids; its held particles)
	virtual void CreateGpu() {
		if (gpu_.width)
			gpu_.Release();
		if (InContactScene())
			gpu_.Create(cloth_, contact_scene_.columns, contact_scene_.rows, contact_scene_.held, contact_scene_.held_start);
		else
			gpu_.Create(cloth_, scene.quads + 1, scene.quads + 1);
		if (!query_)
			glGenQueries(1, &query_);
		vself_.Release();
		if (ForceBased()) {
			const opencloth::ParticleData& p = cloth_.particles;
			vself_.Create(gpu_, gpu_.width, gpu_.rows, float(p.distance(0, 1)));		// the spacing along a row
		}
	}

	// The force-based GPU methods' self-collision (#76), on the velocities as
	// the CPU's force-based methods' (ClothMethod: GatherAhead at the frame's
	// start and every collision.regather substeps, ApplyVelocities after each
	// substep; gpu_self_collision.h, velocity mode), with the collision
	// settings, when self-collision is on: the hooks for the solver's Step
	// (vel, vel_spare: its velocities; none for Verlet), or null
	virtual bool ForceBased() const { return true; }
	gpu_cloth::GpuSelfCollision vself_;
	// the self-collision in use (PBD: its own, on the positions)
	virtual gpu_cloth::GpuSelfCollision& Self() { return vself_; }
	void CountContacts() override { Self().stats = true; }
	bool ContactCounts(int& most, int& over, int& capacity, bool& in_solver) const override {
		gpu_cloth::GpuSelfCollision& s = const_cast<GpuMethod*>(this)->Self();
		if (!s.stats) return false;
		most = s.most_contacts; over = s.most_over; capacity = gpu_cloth::GpuSelfCollision::kAllCodes;
		in_solver = s.stats_in_solver;
		return true;
	}
	int SelfSearches() const override { return const_cast<GpuMethod*>(this)->Self().searches; }
	gpu_cloth::SubstepHooks hooks_;
	const gpu_cloth::SubstepHooks* SelfHooks(opencloth::Real dt, int substeps, gpu_cloth::Target* vel, gpu_cloth::Target* vel_spare) {
		if (!collision.self || !vself_.sweep)
			return nullptr;
		vself_.thickness = collision.thickness;
		vself_.friction = collision.self_friction;
		vself_.regather = collision.regather;
		vself_.broad_phase = collision.gpu_broad_phase;
		vself_.bounds = collision.gpu_bounds;
		vself_.ogc = collision.ogc;
		vself_.ccd = collision.ccd;			// (#92: with the bounds off and the proximity tests)
		vself_.ccd_passes = collision.passes;
		vself_.impact_zones = collision.impact_zones;	// (#93, after the CCD passes)
		const float h = float(dt / substeps), frame = float(dt);
		vself_.untangle = collision.untangle;
		const bool tangled = vself_.Tangled(gpu_, h);		// (#94: untangled instead)
		vself_.untangle_checked = false;
		if (tangled) {
			hooks_.begin = [](int) {};
			hooks_.end = [this, vel, vel_spare, h](int) { vself_.Untangle(gpu_, h, vel, vel_spare); };
			return &hooks_;
		}
		vself_.passes = 0;
		vself_.BeginVelocityFrame(gpu_, vel ? vel->texture : 0, frame, h);
		hooks_.begin = [this, vel, h, frame](int) { vself_.SubstepBegin(gpu_, vel ? vel->texture : 0, h, frame); };
		hooks_.end = [this, vel, vel_spare, h](int) { vself_.SubstepEnd(gpu_, vel, vel_spare, h, vel == nullptr); };
		return &hooks_;
	}
	// the displacement bounds (#95), in both modes' settings
	static void BoundsUI() {
		ImGui::Checkbox("displacement bounds (OGC, #95)", &collision.gpu_bounds);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Each particle moves at most 0.45 of its distance to the nearest primitive it is not part of\n"
			                  "(Offset Geometric Contact, Chen et al. 2025): in a substep for the position-based methods,\n"
			                  "between gatherings for the force-based ones; the cloth cannot pass through itself.\n"
			                  "Off: every particle at most 10 m/s, and with CCD on (and the proximity tests) CCD after each substep (#92).");
		// CCD (#92) and its resolve passes, the CPU methods' settings: with the bounds off and the proximity tests
		ImGui::Checkbox("CCD with the bounds off (#92)", &collision.ccd);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Continuous collision detection after each substep's self-collision: the paths from the substep's\n"
			                  "start tested, the pairs that meet on the way pushed apart ('CCD passes' times). Acts only with the\n"
			                  "displacement bounds off and the proximity tests (the bounds already keep the cloth from passing\n"
			                  "through itself). The contact scenes turn it on.");
		if (collision.ccd) {
			ImGui::SliderInt("CCD passes", &collision.passes, 1, 20);
			ImGui::Checkbox("impact zones (#93)", &collision.impact_zones);
			if (ImGui::IsItemHovered())
				ImGui::SetTooltip("After the CCD passes, the particles of pairs still passing through each other join rigid zones\n"
				                  "(Provot 1997, Bridson et al. 2002), each moved rigidly (2 rounds); then whatever still crosses goes\n"
				                  "back to where it started (the fail-safe, 2 rounds; with zones off, the fail-safe alone).");
			if (collision.gpu_bounds || collision.ogc) ImGui::TextDisabled("(not running: the bounds are on or the contact model is OGC's)");
		}
	}
	// untangling (#94), in both modes' settings: the CPU methods' setting
	static void UntangleUI(const gpu_cloth::GpuSelfCollision& s) {
		ImGui::Checkbox("untangle (#94)", &collision.untangle);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("A cloth through itself (its edge-triangle crossings counted every 10 frames, every frame while\n"
			                  "any) is untangled instead of collided: each crossing moves its edge and triangle apart along the\n"
			                  "direction that shortens the intersection contour (Volino and Magnenat-Thalmann 2006).");
		if (collision.untangle && s.tangled) ImGui::TextDisabled("untangling: %d crossings", s.last_crossings);
	}
	// the GPU self-collision's broad phase (#40), in both modes' settings
	static void BroadPhaseUI() {
		const char* const names[] = { "box hash", "linear BVH (Karras 2012)" };
		ImGui::Combo("broad phase", &collision.gpu_broad_phase, names, 2);
	}
	// GPU Implicit Euler, Corotated FEM, Meshless Cloth and IMEX with OGC's
	// contact model (#96): the self-contacts as OGC's energy in their implicit
	// step (IMEX's: each particle's own block); the explicit methods as forces,
	// capped for the explicit step (GPU Mass Spring Verlet with 'verlet': its
	// velocity from the positions before, VerletEnd)
	// (gpu_cloth.h's SelfInSolver; gpu_self_collision.h's ImplicitBegin,
	// EnergyBind, ImplicitEnd), else null (then SelfHooks' sweeps); vel and
	// vel_spare the solver's velocities
	gpu_cloth::SelfInSolver implicit_in_;
	const gpu_cloth::SelfInSolver* ImplicitSelfInSolver(opencloth::Real dt, int substeps, gpu_cloth::Target* vel, gpu_cloth::Target* vel_spare,
	                                                     bool verlet = false) {
		if (!collision.self || !collision.ogc || !vself_.sweep)
			return nullptr;
		vself_.thickness = collision.thickness;
		vself_.friction = collision.self_friction;
		vself_.broad_phase = collision.gpu_broad_phase;
		vself_.bounds = collision.gpu_bounds;
		vself_.ogc = true;
		vself_.energy_k = collision.ogc_stiffness;
		const float h = float(dt / substeps);
		vself_.untangle = collision.untangle;
		if (vself_.Tangled(gpu_, h)) return nullptr;		// (#94: SelfHooks untangles it instead)
		vself_.untangle_checked = false;
		vself_.BeginFrame(gpu_, h, vself_.hash_x.texture);		// each particle's radius from its last move
		implicit_in_.begin = [this, h, verlet](GLuint v) { vself_.ImplicitBegin(gpu_, v, h, verlet); };
		implicit_in_.bind = [this, h](GLuint program, int unit) { vself_.EnergyBind(gpu_, program, unit, h); };
		if (verlet)
			implicit_in_.end = [this, h] { vself_.VerletEnd(gpu_, h); };
		else
			implicit_in_.end = [this, vel, vel_spare, h] { vself_.ImplicitEnd(gpu_, *vel, *vel_spare, h); };
		return &implicit_in_;
	}
	// its settings in the panel ('in_solver': the implicit methods, kAsImplicit)
	void SelfUI(int in_solver = kNotInSolver) {
		ImGui::Checkbox("self-collision (#76)", &collision.self);
		if (collision.self) {
			ImGui::SliderFloat("thickness (m)", &collision.thickness, 0.002f, 0.03f, "%.3f");
			ImGui::SliderFloat("friction between layers", &collision.self_friction, 0.0f, 1.0f, "%.2f");
			if (!in_solver || !collision.ogc) ImGui::SliderInt("gather again every (substeps)", &collision.regather, 1, 32);
			ContactModelUI(in_solver);
			BroadPhaseUI();
			BoundsUI();
			UntangleUI(vself_);
			ImGui::TextDisabled("On the velocities, as the CPU's force-based methods:");
			ImGui::TextDisabled("the pairs gathered ahead, 4 sweeps a substep, the last");
			ImGui::TextDisabled("keeping speeds to %.0f m/s (then CCD, #92): %d passes", double(vself_.max_speed), vself_.passes);
			ImGui::TextDisabled("a frame.");
		}
	}

	// the GPU moves a dragged pinned particle in its integration pass
	void MovePinned(int, const opencloth::Vec3&) override {}

	bool RenderCloth(Renderer& renderer, const Camera& camera) override {
		const glm::mat4 view_projection = camera.Projection() * camera.View();
		gpu_.Draw(&view_projection[0][0], display.solid, display.wireframe, display.points);
		const int i = DragIndex();
		if (i != -1) {		// the dragged particle, and the mouse spring as a cyan line
			const opencloth::Vec3 x = gpu_.Position(i);
			const float line[6] = { float(x.x), float(x.y), float(x.z),
			                        float(MouseTarget().x), float(MouseTarget().y), float(MouseTarget().z) };
			renderer.Points(line, 1, 8.0f, glm::vec4(0, 1, 1, 1));
			renderer.Lines(line, 2, glm::vec4(0, 1, 1, 1));
		}
		return true;
	}

	// the GPU time of a step, from a timer query read a frame or more later
	void ReadTimer() {
		if (!query_pending_)
			return;
		GLint ready = 0;
		glGetQueryObjectiv(query_, GL_QUERY_RESULT_AVAILABLE, &ready);
		if (!ready)
			return;
		GLuint64 ns = 0;
		glGetQueryObjectui64v(query_, GL_QUERY_RESULT, &ns);
		gpu_ms_ = double(ns) * 1e-6;
		query_pending_ = false;
	}

	// the textures the debug window shows: the positions, the previous
	// positions, the normals and the pins; a solver adds its own
	virtual void DebugTextures(std::vector<gpu_debug::Shown>& out) const {
		const int w = gpu_.width, h = gpu_.height;
		out.push_back({ "positions", gpu_.cur.texture, w, h, 0, 3, "xyz (m) of particle j * columns + i at texel (i, j); w: the pushes out of the obstacles (GPU PBD)" });
		out.push_back({ "previous positions", gpu_.prev.texture, w, h, 0, 3, "xyz (m) a substep ago (Verlet's velocity)" });
		out.push_back({ "normals", gpu_.normals.texture, w, h, 0, 3, "unit, for drawing" });
		out.push_back({ "pins and masses", gpu_.pins.texture, w, h, 0, 2, "r: 1 pinned; g: mass (kg)" });
		out.push_back({ "held", gpu_.held.texture, w, h, 0, 4, "a held particle's start (w 1): the twisted ribbon's ends" });
	}

	void DrawDisplayUI() override {
		ImGui::Checkbox("GPU textures window", &display.gpu_textures);
		ImGui::SameLine();
		ImGui::TextDisabled("(?)");
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("The solver's float textures, coloured: hover a texel for its values.");
	}

	void DrawWindows() override {
		if (!display.gpu_textures || !gpu_.width)
			return;
		if (!view_.program)
			view_.Create();
		std::vector<gpu_debug::Shown> shown;
		DebugTextures(shown);
		gpu_debug::View& v = view_;
		v.shown = std::min(std::max(v.shown, 0), int(shown.size()) - 1);
		ImGui::SetNextWindowPos(ImVec2(420, 10), ImGuiCond_FirstUseEver);
		ImGui::SetNextWindowSize(ImVec2(420, 560), ImGuiCond_FirstUseEver);
		if (!ImGui::Begin("GPU textures", &display.gpu_textures)) {
			ImGui::End();
			return;
		}
		if (ImGui::BeginCombo("texture", shown[std::size_t(v.shown)].name.c_str())) {
			for (std::size_t k = 0; k < shown.size(); k++)
				if (ImGui::Selectable(shown[k].name.c_str(), int(k) == v.shown))
					v.shown = int(k);
			ImGui::EndCombo();
		}
		const gpu_debug::Shown& s = shown[std::size_t(v.shown)];
		ImGui::TextDisabled("%dx%d%s, %s", s.w, s.h, s.depth ? (std::string("x") + std::to_string(s.depth)).c_str() : "", s.note.c_str());
		ImGui::Combo("colouring", &v.colouring, gpu_debug::ColouringNames(), 4);
		if (v.colouring >= int(gpu_debug::Colouring::Channel)) {
			const char* channels[] = { "r (x)", "g (y)", "b (z)", "a (w)" };
			ImGui::Combo("channel", &v.channel, channels, s.channels);
		}
		if (s.depth) {
			const char* axes[] = { "x", "y", "z" };
			ImGui::Combo("slice across", &v.axis, axes, 3);
			ImGui::SliderInt("slice", &v.slice, 0, (v.axis == 0 ? s.w : v.axis == 1 ? s.h : s.depth) - 1);
		}
		ImGui::Checkbox("range from the texture", &v.auto_range);
		ImGui::BeginDisabled(v.auto_range);
		if (v.colouring == int(gpu_debug::Colouring::XyzAsRgb)) {
			ImGui::DragFloat3("lo (r g b)", v.lo3, 0.01f);
			ImGui::DragFloat3("hi (r g b)", v.hi3, 0.01f);
		} else {
			ImGui::DragFloat("lo", &v.lo, 0.01f);
			ImGui::DragFloat("hi", &v.hi, 0.01f);
		}
		ImGui::EndDisabled();
		if (v.colouring == int(gpu_debug::Colouring::Signed))
			ImGui::TextDisabled("blue below 0, red above, to %g; black: the zero level", double(std::max(std::fabs(v.lo), std::fabs(v.hi))));
		else if (v.colouring != int(gpu_debug::Colouring::XyzAsRgb))
			ImGui::TextDisabled("dark purple %g, yellow %g (viridis)", double(v.lo), double(v.hi));
		ImGui::SliderFloat("zoom", &v.zoom, 1.0f, 16.0f, "%.0f");
		const GLuint image = v.Render(s);
		int w, h;
		v.ImageSize(s, w, h);
		if (image) {
			// texel row 0 at the top, as the particles are numbered; the axes:
			// the texel column below, the row on the left (and the layers of
			// contact scene 5's three cloths)
			const int layer = !s.depth && s.h == gpu_.height && gpu_.rows < gpu_.height ? gpu_.rows : 0;
			const float tick = 4.0f, gap = 2.0f, text_h = ImGui::GetTextLineHeight();
			const float left = ImGui::CalcTextSize(layer ? "L3 999" : "9999").x + tick + 2 * gap + 4.0f;
			const ImVec2 start = ImGui::GetCursorScreenPos(), size(float(w) * v.zoom, float(h) * v.zoom);
			const ImVec2 at(start.x + left, start.y);
			ImGui::SetCursorScreenPos(at);
			ImGui::Image(ImTextureRef(ImTextureID(std::intptr_t(image))), size, ImVec2(0, 0), ImVec2(1, 1));
			const bool hovered = ImGui::IsItemHovered();
			ImDrawList* d = ImGui::GetWindowDrawList();
			const ImU32 ink = ImGui::GetColorU32(ImGuiCol_TextDisabled), strong = ImGui::GetColorU32(ImGuiCol_Text);
			const ImVec2 corner(at.x, at.y + size.y);
			d->AddLine(ImVec2(corner.x, corner.y + gap), ImVec2(corner.x + size.x, corner.y + gap), ink);		// x axis
			d->AddLine(ImVec2(at.x - gap, at.y), ImVec2(at.x - gap, corner.y), ink);					// y axis
			char label[32];
			const int sx = gpu_debug::TickStep(w, v.zoom, ImGui::CalcTextSize("999").x + 6.0f);
			for (int i = 0; i < w; i += sx) {
				const float x = at.x + (float(i) + 0.5f) * v.zoom;
				d->AddLine(ImVec2(x, corner.y + gap), ImVec2(x, corner.y + gap + tick), ink);
				std::snprintf(label, sizeof label, "%d", i);
				d->AddText(ImVec2(x - ImGui::CalcTextSize(label).x * 0.5f, corner.y + gap + tick), ink, label);
			}
			const int sy = gpu_debug::TickStep(h, v.zoom, text_h + 2.0f);
			for (int j = 0; j < h; j++) {
				const bool first = layer && j % layer == 0;
				if (j % sy && !first) continue;
				const float y = at.y + (float(j) + 0.5f) * v.zoom;
				d->AddLine(ImVec2(at.x - gap - tick, y), ImVec2(at.x - gap, y), first ? strong : ink);
				if (first) std::snprintf(label, sizeof label, "L%d %d", j / layer + 1, j);
				else std::snprintf(label, sizeof label, "%d", j);
				if (!first && layer && (j % layer) * v.zoom < text_h) continue;	// too close to the layer's label
				d->AddText(ImVec2(at.x - gap - tick - gap - ImGui::CalcTextSize(label).x, y - text_h * 0.5f), first ? strong : ink, label);
			}
			for (int l = layer; layer && l < h; l += layer)		// the layers' boundaries
				d->AddLine(ImVec2(at.x, at.y + float(l) * v.zoom), ImVec2(corner.x + size.x, at.y + float(l) * v.zoom), strong);
			ImGui::SetCursorScreenPos(start);
			ImGui::Dummy(ImVec2(left + size.x, size.y + gap + tick + text_h));
			if (hovered) {
				const ImVec2 m = ImGui::GetMousePos();
				const int x = std::min(w - 1, int((m.x - at.x) / v.zoom)), y = std::min(h - 1, int((m.y - at.y) / v.zoom));
				float t[4];
				v.Texel(s, x, y, t);
				if (s.depth)
					ImGui::SetTooltip("texel (%d, %d) of slice %d\n%g  %g  %g  %g", x, y, v.slice, double(t[0]), double(t[1]), double(t[2]), double(t[3]));
				else
					ImGui::SetTooltip("texel (%d, %d): particle %d\n%g  %g  %g  %g", x, y, y * s.w + x, double(t[0]), double(t[1]), double(t[2]), double(t[3]));
			}
		}
		ImGui::End();
	}

	gpu_cloth::GpuCloth gpu_;
	gpu_debug::View view_;
	GLuint query_ = 0;
	bool query_pending_ = false;
	double gpu_ms_ = 0;
};

// what GPU PBD and GPU XPBD share: the self-collision on the positions
// (#76), as the CPU's position-based methods' collision pass, after the
// solver in each substep: the displacement limit, the hash of the substep's
// paths, then the pushes apart and the friction between the layers
class GpuPositionMethod : public GpuMethod {
public:
	bool ForceBased() const override { return false; }		// its own self-collision, on the positions
	gpu_cloth::GpuSelfCollision& Self() override { return self_; }

protected:
	void CreateGpu() override {
		GpuMethod::CreateGpu();
		self_.Release();
		const opencloth::ParticleData& p = cloth_.particles;
		self_.Create(gpu_, gpu_.width, gpu_.rows, float(p.distance(0, 1)));		// the spacing along a row
	}
	// with self-collision on (the collision settings; on in the contact
	// scenes) what the solver calls after its iterations in each substep of
	// h, else null
	std::function<void()> PositionSelf(const gpu_obstacles::Obstacles& o, opencloth::Real h) {
		if (!collision.self || !self_.push)
			return nullptr;
		self_.thickness = collision.thickness;
		self_.iterations = collision.iterations;
		self_.friction = collision.self_friction;
		self_.broad_phase = collision.gpu_broad_phase;
		self_.bounds = collision.gpu_bounds;
		self_.ogc = collision.ogc;
		self_.ccd = collision.ccd;			// (#92: with the bounds off and the proximity tests)
		self_.ccd_passes = collision.passes;
		self_.impact_zones = collision.impact_zones;	// (#93, after the CCD passes)
		const float hf = float(h);
		self_.untangle = collision.untangle;
		const bool tangled = self_.Tangled(gpu_, hf);		// (#94: untangled instead)
		self_.untangle_checked = false;
		if (tangled) return [this, hf] { self_.Untangle(gpu_, hf, nullptr, nullptr); };
		self_.BeginFrame(gpu_, hf);
		return [this, o, hf] { self_.Substep(gpu_, o, hf); };
	}
	// VBD and AVBD (kAsEnergy), XPBD (kAsConstraints) and PD (kAsProjections)
	// with OGC's contact model (#96): the self-contacts in the solver
	// (gpu_cloth.h's SelfInSolver), as OGC's energy, constraints or
	// projective terms; else null (then
	// PositionSelf's pushes after it)
	const gpu_cloth::SelfInSolver* PositionSelfInSolver(opencloth::Real h, int in_solver) {
		if (!collision.self || !collision.ogc || !self_.push)
			return nullptr;
		self_.thickness = collision.thickness;
		self_.friction = collision.self_friction;
		self_.broad_phase = collision.gpu_broad_phase;
		self_.bounds = collision.gpu_bounds;
		self_.ogc = true;
		self_.energy_k = collision.ogc_stiffness;
		const float hf = float(h);
		self_.untangle = collision.untangle;
		if (self_.Tangled(gpu_, hf)) return nullptr;		// (#94: PositionSelf untangles it instead)
		self_.untangle_checked = false;
		self_.BeginFrame(gpu_, hf);
		energy_.begin = [this, hf](GLuint y) { self_.EnergyBegin(gpu_, y, hf); };
		if (in_solver == kAsEnergy)
			energy_.bind = [this, hf](GLuint program, int unit) { self_.EnergyBind(gpu_, program, unit, hf); };
		else		// XPBD's constraints, PD's projections: with the bounds
			energy_.bind = [this, hf](GLuint program, int unit) { self_.ConstraintBind(gpu_, program, unit, hf); };
		energy_.end = [this, hf] { self_.EnergyEnd(gpu_, hf); };
		return &energy_;
	}
	// its settings in the panel ('in_solver': the self-contacts in the
	// solver with OGC's contact model, kAsEnergy or kAsConstraints)
	void PositionSelfUI(int in_solver = kNotInSolver) {
		const bool energy = in_solver != kNotInSolver;
		ImGui::Checkbox("self-collision (#76)", &collision.self);
		if (collision.self) {
			ImGui::SliderFloat("thickness (m)", &collision.thickness, 0.002f, 0.03f, "%.3f");
			if (!energy || !collision.ogc) ImGui::SliderInt("pushes apart", &collision.iterations, 1, 10);
			ImGui::SliderFloat("friction between layers", &collision.self_friction, 0.0f, 1.0f, "%.2f");
			ContactModelUI(in_solver);
			BroadPhaseUI();
			BoundsUI();
			UntangleUI(self_);
			ImGui::TextDisabled("As the CPU methods' self-collision, after the");
			ImGui::TextDisabled("solver in each substep, speeds kept to %.0f m/s (then", double(self_.max_speed));
			ImGui::TextDisabled("CCD, #92); the hash of the substep's paths");
			ImGui::TextDisabled("(%.0f cm cells): %d passes a frame.", double(self_.cell) * 100, self_.passes);
		}
	}

	gpu_cloth::GpuSelfCollision self_;
	gpu_cloth::SelfInSolver energy_;
};

// GPU PBD (Green, GDC 2003): one integrate pass and one Jacobi pass per
// constraint iteration (demos/common/gpu_cloth.h); its self-collision on
// the positions, or with OGC's contact model (#96) the self-contacts as hard
// constraints in every pass, as GPU XPBD's.
class GpuPbdMethod : public GpuPositionMethod {
public:
	const char* Name() const override { return "GPU PBD (GLSL)"; }
	const char* Description() const override {
		return "Position-based Verlet in GLSL fragment shaders (Green, \"Stupid OpenGL Shader Tricks\", GDC 2003; "
		       "after Jakobsen, GDC 2001): one pass to integrate, one per constraint iteration (Jacobi).";
	}

protected:
	// in a contact scene the cloth is softer (shear and bending scaled as the
	// CPU methods' springs) and not damped (#38: the damping slowed the cloth
	// on the spinning sphere more than the friction gave back)
	void GpuStep(opencloth::Real dt, const gpu_obstacles::Obstacles& o) override {
		opencloth::JacobiVerlet j = solver_;
		if (InContactScene()) {
			j.stiffness[1] = SceneShear(j.stiffness[1]);
			j.stiffness[2] = SceneBending(j.stiffness[2]);
			j.damping = 1;
		}
		// with OGC's contact model the self-contacts as hard constraints in the passes (#96), as GPU XPBD's
		const gpu_cloth::SelfInSolver* in_solver = PositionSelfInSolver(dt / substeps_, kAsConstraints);
		gpu_.Step(j, substeps_, dt, DragIndex(), MouseTarget(), o, in_solver ? nullptr : PositionSelf(o, dt / substeps_), in_solver);
	}
	void InitSolver() override {
		SceneSubsteps(substeps_, scene_substeps_, 10, 4);
		solver_.Init(cloth_.particles, scene.quads, Spacing());
		CreateGpu();
	}

	void DrawSolverUI() override {
		opencloth::JacobiVerlet& j = solver_;
		ImGui::SliderInt("substeps", &substeps_, 1, 10);
		ImGui::SliderInt("iterations (passes)", &j.iterations, 1, 100);
		SliderReal("relaxation w", &j.relaxation, 1.0, 2.0, "%.2f");
		SliderReal("damping (kept per step)", &j.damping, 0.9, 1.0, "%.3f");
		ImGui::TextUnformatted("Constraints: on, stiffness (0 to 1)");
		const char* names[3] = { "structural", "shear", "bending" };
		for (int k = 0; k < 3; k++) {
			ImGui::PushID(k);
			ImGui::Checkbox("##on", &j.enabled[k]);
			ImGui::SameLine();
			SliderReal(names[k], &j.stiffness[k], 0.0, 1.0, "%.2f");
			ImGui::PopID();
		}
		SliderReal("gravity (m/s^2)", &j.gravity.y, -20.0, 0.0, "%.2f");
		SliderReal("mouse stiffness", &j.mouse_stiffness, 0.0, 1.0, "%.2f");
		ImGui::TextDisabled("No forces or masses: the fabric weight does not");
		ImGui::TextDisabled("apply. In the 0.1 scene no friction; in a contact");
		ImGui::TextDisabled("scene Coulomb's, after the passes; not damped there.");
		ImGui::TextDisabled("Stiffer cloth: more substeps or iterations.");
		PositionSelfUI(kAsConstraints);		// OGC's contacts as constraints in the passes with that contact model (#96)
		ImGui::Text("GPU time per step: %.3f ms", gpu_ms_);
	}

private:
	opencloth::JacobiVerlet solver_;	// the parameters (and the rest lengths)
	int substeps_ = 4;
	bool scene_substeps_ = false;
};

// GPU XPBD (#78): the CPU XPBD's springs and settings (xpbd_method.cpp: 10
// substeps of 2 iterations, the springs of Verlet with kd -0.25, softer in a
// contact scene) on the grid, the multipliers in textures, the springs group
// by group (or Jacobi) (opencloth::GridXpbd on the CPU,
// demos/common/gpu_xpbd.h); GPU PBD's self-collision on the positions, or
// with OGC's contact model (#96) the self-contacts as hard constraints in
// the iterations.
class GpuXpbdMethod : public GpuPositionMethod {
public:
	const char* Name() const override { return "GPU XPBD (GLSL)"; }
	const char* Description() const override {
		return "Extended position based dynamics (Macklin et al. 2016) in GLSL fragment shaders: the grid's springs as constraints "
		       "with compliance 1/k, their multipliers in textures, 12 groups of springs that share no particle a pass each (or Jacobi).";
	}

protected:
	void GpuStep(opencloth::Real dt, const gpu_obstacles::Obstacles& o) override {
		opencloth::GridXpbd g = solver_;
		g.stiffness = SceneSprings(solver_.stiffness);		// softer in a contact scene
		const gpu_cloth::SelfInSolver* in_solver = PositionSelfInSolver(dt / substeps_, kAsConstraints);
		xpbd_.Step(gpu_, g, substeps_, dt, DragIndex(), MouseTarget(), o, in_solver ? nullptr : PositionSelf(o, dt / substeps_), in_solver);
	}
	void InitSolver() override {
		solver_.Init(cloth_.particles, scene.quads, Spacing());
		CreateGpu();
	}
	void CreateGpu() override {
		if (xpbd_.width)
			xpbd_.Release();
		GpuPositionMethod::CreateGpu();
		xpbd_.Create(gpu_);
	}
	void DebugTextures(std::vector<gpu_debug::Shown>& out) const override {
		GpuMethod::DebugTextures(out);
		const int w = gpu_.width, h = gpu_.height;
		out.push_back({ "lambda 0", xpbd_.lambda[0][xpbd_.live[0]].texture, w, h, 0, 4,
		                "the multipliers of the springs a particle starts: directions (1,0), (0,1), (1,1), (1,-1)" });
		out.push_back({ "lambda 1", xpbd_.lambda[1][xpbd_.live[1]].texture, w, h, 0, 3,
		                "directions (2,0), (0,2); z: the mouse's (the dragged particle)" });
	}

	void DrawSolverUI() override {
		ImGui::SliderInt("substeps", &substeps_, 1, 50);
		ImGui::SliderInt("iterations", &solver_.iterations, 1, 100);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Per substep. Many substeps of one iteration (\"small steps\") converge faster than one step of many.");
		ImGui::Checkbox("Jacobi (all springs at once)", &solver_.jacobi);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("One pass an iteration instead of 12, each spring from the iteration's start; under-relaxed, so it "
			                  "converges more slowly per iteration.");
		if (solver_.jacobi)
			SliderReal("relaxation", &solver_.relaxation, 0.05, 1.0, "%.2f");
		SpringSliders(solver_.stiffness);
		ImGui::TextDisabled("Each spring: compliance 1/ks, damping beta = kd/ks (s).");
		SliderReal("gravity (m/s^2)", &solver_.gravity.y, -20.0, 0.0, "%.2f");
		MouseSliders(solver_.mouse);
		ImGui::TextDisabled("In the 0.1 scene no friction; in a contact scene");
		ImGui::TextDisabled("Coulomb's, after the iterations.");
		PositionSelfUI(kAsConstraints);		// OGC's contacts as constraints in the iterations with that contact model (#96)
		ImGui::Text("%d passes a step", xpbd_.passes);
		ImGui::Text("GPU time per step: %.3f ms", gpu_ms_);
	}

private:
	opencloth::GridXpbd solver_;		// the parameters (and the rest lengths)
	gpu_cloth::GpuXpbd xpbd_;
	int substeps_ = 10;					// the CPU XPBD's
};

// GPU SBD (#78): the CPU SBD's constraints and settings (sbd_method.cpp: one
// step of 10 iterations, 10 substeps in a contact scene; stretch 1, 1, shear
// 1, area 0, bending 0.5 a step; velocity damping 0.98, none in a contact
// scene) on the grid's triangles, group by group (or Jacobi)
// (opencloth::GridSbd on the CPU, demos/common/gpu_sbd.h); GPU PBD's
// self-collision on the positions, or with OGC's contact model (#96) the
// self-contacts as hard constraints at each iteration's end.
class GpuSbdMethod : public GpuPositionMethod {
public:
	const char* Name() const override { return "GPU SBD (GLSL)"; }
	const char* Description() const override {
		return "Strain based dynamics (Mueller et al. 2014) in GLSL fragment shaders: each triangle's stretch along the warp and the "
		       "weft, shear and area, 8 groups of triangles that share no particle a pass each, PBD's bending in 6 (or Jacobi).";
	}

protected:
	void GpuStep(opencloth::Real dt, const gpu_obstacles::Obstacles& o) override {
		// softer in a contact scene (the stiffness only for this step: solver_
		// also holds the rest shape, not copied every step)
		const opencloth::SbdStiffness k = solver_.stiffness;
		solver_.stiffness.shear_uv = SceneShear(k.shear_uv);
		solver_.stiffness.bend = SceneBending(k.bend);
		// with OGC's contact model the self-contacts as hard constraints in the iterations (#96), as GPU XPBD's
		const gpu_cloth::SelfInSolver* in_solver = PositionSelfInSolver(dt / substeps_, kAsConstraints);
		sbd_.Step(gpu_, solver_, substeps_, dt, DragIndex(), MouseTarget(), o, in_solver ? nullptr : PositionSelf(o, dt / substeps_), in_solver);
		solver_.stiffness = k;
	}
	void InitSolver() override {
		// the contact scenes: ten substeps and no velocity damping (#38), as SBD
		const bool was = scene_substeps_;
		SceneSubsteps(substeps_, scene_substeps_);
		if (was != scene_substeps_) solver_.velocity_damping = SceneVelocityDamping();
		CreateGpu();
	}
	void CreateGpu() override {
		if (sbd_.width)
			sbd_.Release();
		GpuPositionMethod::CreateGpu();
		solver_.Init(cloth_.particles, gpu_.width, gpu_.rows, gpu_.rows > 0 ? gpu_.height / gpu_.rows : 1);
		sbd_.Create(gpu_, solver_);
	}

	void DrawSolverUI() override {
		opencloth::SbdStiffness& k = solver_.stiffness;
		ImGui::SliderInt("substeps", &substeps_, 1, 20);
		ImGui::SliderInt("iterations", &solver_.iterations, 1, 100);
		ImGui::Checkbox("Jacobi (all constraints at once)", &solver_.jacobi);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("One pass an iteration instead of 14, each constraint from the iteration's start, a particle moved by "
			                  "the mean of its corrections; converges more slowly per iteration.");
		if (solver_.jacobi)
			SliderReal("relaxation", &solver_.relaxation, 0.5, 2.0, "%.2f");
		ImGui::TextUnformatted("Stiffness per step (0..1): u the warp (x), v the weft (z)");
		SliderReal("stretch u (warp)", &k.stretch_u, 0.0, 1.0, "%.3f");
		SliderReal("stretch v (weft)", &k.stretch_v, 0.0, 1.0, "%.3f");
		SliderReal("shear uv", &k.shear_uv, 0.0, 1.0, "%.3f");
		SliderReal("area", &k.area, 0.0, 1.0, "%.3f");
		SliderReal("bending", &k.bend, 0.0, 1.0, "%.3f");
		ImGui::Checkbox("stretch |f_i| - 1 (else S_ii - 1)", &solver_.modified_stretch);
		ImGui::Checkbox("shear normalised (else S_ij)", &solver_.normalized_shear);
		SliderReal("velocity damping", &solver_.velocity_damping, 0.9, 1.0, "%.3f");
		SliderReal("gravity (m/s^2)", &solver_.gravity.y, -20.0, 0.0, "%.2f");
		SliderReal("mouse stiffness", &solver_.mouse_stiffness, 0.0, 1.0, "%.2f");
		ImGui::TextDisabled("No rigid-motion damping (the CPU SBD's pull");
		ImGui::TextDisabled("towards the cloth's rigid motion). In the 0.1");
		ImGui::TextDisabled("scene no friction; in a contact scene Coulomb's.");
		PositionSelfUI(kAsConstraints);		// OGC's contacts as constraints in the iterations with that contact model (#96)
		ImGui::Text("%d passes a step", sbd_.passes);
		ImGui::Text("GPU time per step: %.3f ms", gpu_ms_);
	}

private:
	opencloth::GridSbd solver_;			// the parameters and the rest shape
	gpu_cloth::GpuSbd sbd_;
	int substeps_ = 1;					// the CPU SBD's
	bool scene_substeps_ = false;
};

// GPU PD (#80): the CPU PD's constraints (pd_method.cpp: the springs of
// Verlet, or each triangle's strain with the bending springs) with the
// global step by one Jacobi sweep an iteration and Chebyshev acceleration
// (Wang 2015) (opencloth::GridPd on the CPU, demos/common/gpu_pd.h); GPU PBD's
// self-collision on the positions, or with OGC's contact model (#96) the
// self-contacts as projective terms in the iterations.
class GpuPdMethod : public GpuPositionMethod {
public:
	const char* Name() const override { return "GPU PD (GLSL)"; }
	const char* Description() const override {
		return "Projective dynamics (Bouaziz et al. 2014) in GLSL fragment shaders: each iteration the local projections and one Jacobi "
		       "sweep of the global step in one pass, with Chebyshev acceleration (Wang 2015).";
	}

protected:
	void GpuStep(opencloth::Real dt, const gpu_obstacles::Obstacles& o) override {
		// softer in a contact scene (for this step: solver_ also holds the rest shape)
		const opencloth::SpringStiffness k = solver_.stiffness;
		solver_.stiffness = SceneSprings(k);
		if (solver_.material == 1) solver_.stiffness.ks_bend = SceneBending(k.ks_bend);
		solver_.mu = opencloth::MembraneLameFromYoung(opencloth::Real(young_), opencloth::Real(poisson_)).mu;
		solver_.rho = chebyshev_ == 0 ? opencloth::Real(0) : chebyshev_ == 1 ? opencloth::Real(rho_) : -opencloth::Real(1);
		const gpu_cloth::SelfInSolver* in_solver = PositionSelfInSolver(dt / substeps_, kAsProjections);
		pd_.Step(gpu_, solver_, cloth_.particles, substeps_, dt, DragIndex(), MouseTarget(), o, in_solver ? nullptr : PositionSelf(o, dt / substeps_),
		         in_solver);
		solver_.stiffness = k;
	}
	void InitSolver() override { CreateGpu(); }
	void CreateGpu() override {
		if (pd_.width)
			pd_.Release();
		GpuPositionMethod::CreateGpu();
		solver_.Init(cloth_.particles, gpu_.width, gpu_.rows, gpu_.rows > 0 ? gpu_.height / gpu_.rows : 1, Spacing());
		pd_.Create(gpu_, solver_);
	}

	void DrawSolverUI() override {
		const char* materials[] = { "mass-spring (the springs)", "strain (triangles)" };
		ImGui::Combo("material", &solver_.material, materials, 2);
		ImGui::SliderInt("substeps", &substeps_, 1, 50);
		ImGui::SliderInt("iterations", &solver_.iterations, 1, 200);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Per substep: one pass each, the local projections and one Jacobi sweep of the global step.");
		const char* modes[] = { "auto (a bound on Jacobi's)", "set", "off" };
		ImGui::Combo("Chebyshev rho", &chebyshev_, modes, 3);
		if (chebyshev_ == 1)
			ImGui::SliderFloat("rho", &rho_, 0.0f, 0.999f, "%.3f");
		ImGui::Text("rho used: %.3f, from iteration %d", double(pd_.rho), solver_.chebyshev_delay);
		if (solver_.material == 0) {
			SpringSliders(solver_.stiffness);
			ImGui::TextDisabled("No damping but implicit Euler's own: kd is not used.");
		} else {
			ImGui::SliderFloat("Young's modulus x thickness (N/m)", &young_, 10.0f, 1e5f, "%.3g", ImGuiSliderFlags_Logarithmic);
			ImGui::SliderFloat("Poisson's ratio", &poisson_, 0.0f, 0.49f, "%.2f");
			SliderReal("ks bend (N/m)", &solver_.stiffness.ks_bend, 10.0, 5000.0, "%.0f");
			ImGui::TextDisabled("Weight 2 mu A per triangle: |F - R|^2, R the nearest rotation.");
		}
		SliderReal("gravity (m/s^2)", &solver_.gravity.y, -20.0, 0.0, "%.2f");
		MouseSliders(solver_.mouse);
		ImGui::TextDisabled("The mouse a spring force, as PD's. In the 0.1");
		ImGui::TextDisabled("scene no friction; in a contact scene Coulomb's.");
		PositionSelfUI(kAsProjections);		// OGC's contacts as projective terms in the iterations with that contact model (#96)
		ImGui::Text("%d passes a step", pd_.passes);
		ImGui::Text("GPU time per step: %.3f ms", gpu_ms_);
	}

private:
	opencloth::GridPd solver_;			// the parameters and the rest shape
	gpu_cloth::GpuPd pd_;
	int substeps_ = 10;
	int chebyshev_ = 0;					// 0 auto, 1 rho_, 2 off
	float rho_ = 0.9f;
	float young_ = 1000.0f, poisson_ = 0.3f;		// the strain's, as PD's (corotated FEM's cloth)
};

// GPU VBD (#79): the CPU VBD's energies and settings (vbd_method.cpp: 10
// substeps of 2 iterations, Verlet's springs with kd -0.25, or StVK triangles
// with the bending springs; penalty contacts with friction) on the grid's
// particles in five colours, one pass a colour (opencloth::GridVbd on the CPU,
// demos/common/gpu_vbd.h); GPU PBD's self-collision on the positions.
// GPU AVBD (#79, 'augmented'): the CPU AVBD's (vbd_method.cpp: 20 substeps
// of 2 iterations, the structural and shear springs hard, the bending ones
// ramped, hard contacts with the friction cone), each constraint's penalty
// and multiplier in textures, warm started and updated by passes of their own.
class GpuVbdMethod : public GpuPositionMethod {
public:
	explicit GpuVbdMethod(bool augmented = false) : substeps_(augmented ? 20 : 10) { solver_.augmented = augmented; }
	const char* Name() const override { return solver_.augmented ? "GPU AVBD (GLSL)" : "GPU VBD (GLSL)"; }
	const char* Description() const override {
		if (solver_.augmented)
			return "Augmented vertex block descent (Giles et al. 2025) in GLSL fragment shaders: VBD's five colours with an augmented "
			       "Lagrangian, hard (inextensible) springs, ramped stiffness and hard contacts with Coulomb friction, its state in textures.";
		return "Vertex block descent (Chen et al. 2024) in GLSL fragment shaders: each particle a Newton step on its 3 x 3 block, "
		       "the particles in five colours (i + 2j mod 5), one pass a colour; penalty contacts with friction.";
	}

protected:
	void GpuStep(opencloth::Real dt, const gpu_obstacles::Obstacles& o) override {
		// softer in a contact scene (for this step: solver_ also holds the rest shape)
		const opencloth::SpringStiffness k = solver_.stiffness;
		solver_.stiffness = SceneSprings(k);
		if (solver_.material == 1) solver_.stiffness.ks_bend = SceneBending(k.ks_bend);
		solver_.lame = opencloth::MembraneLameFromYoung(opencloth::Real(young_), opencloth::Real(poisson_));
		// the self-collision: OGC's energy in the solve with that contact model (#96), else the pushes after it
		const gpu_cloth::SelfInSolver* energy = PositionSelfInSolver(dt / substeps_, kAsEnergy);
		vbd_.Step(gpu_, solver_, substeps_, dt, DragIndex(), MouseTarget(), o, energy ? nullptr : PositionSelf(o, dt / substeps_), energy);
		solver_.stiffness = k;
	}
	void InitSolver() override { CreateGpu(); }
	void CreateGpu() override {
		if (vbd_.width)
			vbd_.Release();
		GpuPositionMethod::CreateGpu();
		solver_.Init(cloth_.particles, gpu_.width, gpu_.rows, gpu_.rows > 0 ? gpu_.height / gpu_.rows : 1, Spacing());
		vbd_.Create(gpu_, solver_);
	}

	void DrawSolverUI() override {
		const char* materials[] = { "mass-spring (the springs)", "StVK (triangles)" };
		ImGui::Combo("material", &solver_.material, materials, 2);
		ImGui::SliderInt("substeps", &substeps_, 1, 50);
		ImGui::SliderInt("iterations", &solver_.iterations, 1, 100);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Per substep: sweeps over the five colours, one pass each. Cut short, a step is still stable.");
		ImGui::Checkbox("Hessian blocks made positive semidefinite", &solver_.project_hessians);
		if (solver_.augmented) {
			if (solver_.material == 0) {
				ImGui::Checkbox("inextensible (hard structural and shear springs)", &solver_.hard);
				if (ImGui::IsItemHovered())
					ImGui::SetTooltip("Each a hard constraint l <= rest: no stretch at all, whatever ks; the bending springs stay springs.");
			}
			SliderReal("alpha (error left)", &solver_.avbd.alpha, 0.0, 1.0, "%.2f");
			if (ImGui::IsItemHovered()) ImGui::SetTooltip("The part of a hard constraint's error at the start of a step left for later.");
			SliderReal("beta (k ramp, N/m per m)", &solver_.avbd.beta, 1.0, 1e6, "%.3g", ImGuiSliderFlags_Logarithmic);
			SliderReal("gamma (warm start)", &solver_.avbd.gamma, 0.5, 1.0, "%.3f");
			SliderReal("k start (x m/h^2)", &solver_.avbd.k_start, 0.01, 100.0, "%.3g", ImGuiSliderFlags_Logarithmic);
		}
		if (solver_.material == 0) {
			SpringSliders(solver_.stiffness);
			ImGui::TextDisabled("Rayleigh damping of each spring: beta = -kd/ks (s).");
		} else {
			ImGui::SliderFloat("Young's modulus x thickness (N/m)", &young_, 10.0f, 1e5f, "%.3g", ImGuiSliderFlags_Logarithmic);
			ImGui::SliderFloat("Poisson's ratio", &poisson_, 0.0f, 0.49f, "%.2f");
			SliderReal("Rayleigh damping beta (s)", &solver_.triangle_beta, 0.0, 0.05, "%.4f");
			SliderReal("ks bend (N/m)", &solver_.stiffness.ks_bend, 10.0, 5000.0, "%.0f");
		}
		if (!solver_.augmented) {		// AVBD's contacts are hard
			SliderReal("contact stiffness (N/m)", &solver_.contact_stiffness, 1e3, 1e7, "%.3g", ImGuiSliderFlags_Logarithmic);
			SliderReal("friction eps_v (m/s)", &solver_.friction_epsilon, 0.001, 1.0, "%.3f", ImGuiSliderFlags_Logarithmic);
		}
		SliderReal("gravity (m/s^2)", &solver_.gravity.y, -20.0, 0.0, "%.2f");
		MouseSliders(solver_.mouse);
		ImGui::TextDisabled("Starts from y (the CPU VBD: adaptive); no");
		if (solver_.augmented) {
			ImGui::TextDisabled("Chebyshev. Contacts found at y, hard with the");
			ImGui::TextDisabled("friction cone in the solve, then pushed out.");
		} else {
			ImGui::TextDisabled("Chebyshev. Contacts found at y, penalties with");
			ImGui::TextDisabled("friction in the solve, then pushed out.");
		}
		PositionSelfUI(kAsEnergy);		// OGC's energy in the solve with that contact model (#96)
		ImGui::Text("%d passes a step", vbd_.passes);
		ImGui::Text("GPU time per step: %.3f ms", gpu_ms_);
	}

private:
	opencloth::GridVbd solver_;			// the parameters and the rest shape
	gpu_cloth::GpuVbd vbd_;
	int substeps_;
	float young_ = 1000.0f, poisson_ = 0.3f;		// StVK's, as VBD's
};

// The springs need small steps on the light particles of a fine grid (see
// explicit_euler_method.cpp): "auto substeps" raises the substeps to
// opencloth::VerletStableStep of the springs' largest rates, with a 5 % margin.
class GpuMassSpringMethod : public GpuMethod {
public:
	const char* Name() const override { return "GPU Mass Spring Verlet (GLSL)"; }
	const char* Description() const override {
		return "Mass-spring cloth and position Verlet in GLSL fragment shaders (the 0.1 demo OpenCloth_Verlet_GLSL(GPGPU)): "
		       "one pass for the forces and Verlet, one for strain limiting and contact.";
	}

protected:
	void GpuStep(opencloth::Real dt, const gpu_obstacles::Obstacles& o) override {
		FollowRates();
		solver_.friction = scene.contact == 1 ? opencloth::Real(1) : opencloth::Real(scene.friction);	// "stop": no sliding
		opencloth::GridSpringVerlet g = solver_;
		g.stiffness = SceneSprings(solver_.stiffness);		// softer in a contact scene
		gpu_obstacles::Obstacles with = o;
		if (!o.coulomb) with.friction = float(solver_.friction);
		// with OGC's contact model the self-contacts as forces in the pass (#96), else the sweeps
		const gpu_cloth::SelfInSolver* in_solver = ImplicitSelfInSolver(dt, Substeps(), nullptr, nullptr, true);
		gpu_.StepSprings(g, Substeps(), dt, DragIndex(), MouseTarget(), with, in_solver ? nullptr : SelfHooks(dt, Substeps(), nullptr, nullptr), in_solver);
	}
	void InitSolver() override {
		solver_.Init(cloth_.particles, scene.quads, Spacing());
		UpdateRates();
		CreateGpu();
	}

	// the springs' rates (on the CPU springs of the same grid) and the
	// substeps they need; followed as the cloth folds, from the positions read
	// back every few steps (opencloth::SpringRateFollower)
	void UpdateRates() {
		springs_ = opencloth::MakeSprings(cloth_, SceneSprings(solver_.stiffness));
		required_ = RequiredSubsteps(double(opencloth::VerletStableStep(follower_.Start(cloth_.particles, springs_))));
	}
	void FollowRates() {
		if (!follower_.Tick())
			return;
		gpu_.Read(cloth_.particles);
		required_ = RequiredSubsteps(double(opencloth::VerletStableStep(follower_.Update(cloth_.particles, springs_))));
	}
	int Substeps() const { return EffectiveSubsteps(auto_substeps_, substeps_, required_); }

	void DrawSolverUI() override {
		ImGui::SliderInt("substeps", &substeps_, 1, 200);
		AutoSubstepsUI(auto_substeps_, substeps_, required_);
		if (SpringSliders(solver_.stiffness))
			UpdateRates();
		ForceSliders(solver_.forces);
		ImGui::Checkbox("strain limiting (Provot)", &solver_.strain_limit);
		if (solver_.strain_limit)
			SliderReal("max stretch", &solver_.max_stretch, 1.0, 1.5, "%.2f");
		MouseSliders(solver_.mouse);
		ImGui::TextDisabled("Contact: 'stop' is friction 1 here.");
		SelfUI(kAsForces);		// with OGC's contact model, the self-contacts as forces (#96)
		ImGui::Text("GPU time per step: %.3f ms", gpu_ms_);
	}

private:
	opencloth::GridSpringVerlet solver_;	// the parameters (and the rest lengths)
	std::vector<opencloth::Spring> springs_;	// the CPU springs of the grid, for the rates
	opencloth::SpringRateFollower follower_;
	int substeps_ = 24;
	bool auto_substeps_ = true;
	int required_ = 1;
};

// The GPU's implicit Euler: one pass for b, then per conjugate gradient
// iteration a product A p, one reduction of four dot products and one update
// pass; always all the iterations (no read back), each a no-op once converged.
// GPU Corotated FEM (#52, 'fem'): the same solver with the triangles as
// corotated linear membranes (the CPU Corotated FEM's cloth: 1000 N/m,
// Poisson's ratio 0.3, mass damping 0.5 /s, the bending springs; 4 substeps),
// each triangle's rotation found once a step (gpu_implicit.h).
// GPU ESIC (#99, 'esic'): the structural edges as fast projection's
// constraints (Goldenthal et al. 2007), the soft springs in the implicit
// step, then 4 projections of 20 conjugate gradient iterations (gpu_implicit.h).
class GpuImplicitMethod : public GpuMethod {
public:
	explicit GpuImplicitMethod(bool fem = false, bool esic = false) : substeps_(fem ? 4 : 2) {
		solver_.fem = fem;
		solver_.esic = esic;
		if (esic) {
			solver_.iterations = 20;
			solver_.projection_iterations = 20;
		}
	}
	const char* Name() const override { return solver_.fem ? "GPU Corotated FEM (GLSL)" : solver_.esic ? "GPU ESIC (GLSL)" : "GPU Implicit Euler (GLSL)"; }
	const char* Description() const override {
		if (solver_.esic)
			return "Inextensible cloth by fast projection (Goldenthal et al., SIGGRAPH 2007) in GLSL fragment shaders: the structural edges "
			       "constraints, the soft springs in GPU Implicit Euler's step, then Newton projections, each (dC W dC^T) y = C by matrix-free "
			       "conjugate gradients (two passes a product: W dC^T p at the particles, dC of it at the edges).";
		if (solver_.fem)
			return "Corotated linear finite elements in GLSL fragment shaders, on the GPU implicit Euler of Rodriguez-Navarro and "
			       "Susin (VRIPHYS 2006): the cloth's triangles as membranes (Etzmuss et al. 2003) or the soft body's tetrahedra "
			       "(Mueller et al. 2002; each particle gathers its tetrahedra from an index texture); each element's rotation once "
			       "a step, conjugate gradients on the GPU.";
		return "Mass-spring cloth, backward Euler in GLSL fragment shaders, conjugate gradients on the GPU (Rodriguez-Navarro "
		       "and Susin, VRIPHYS 2006): per iteration one pass for A p, one reduction, one update.";
	}

protected:
	// GPU Corotated FEM also simulates the soft body (#81), as the CPU's
	bool CanSimulateSoftBody() const override { return solver_.fem; }
	bool ForceBased() const override { return !SoftBody(); }		// no self-collision on a body yet
	void GpuStep(opencloth::Real dt, const gpu_obstacles::Obstacles& o) override {
		if (SoftBody()) {
			BodySettings();
			implicit_.Step(gpu_, body_, opencloth::Vec3(0, solver_.forces.gravity.y, 0), body_substeps_, dt, DragIndex(), MouseTarget(), o);
			return;
		}
		solver_.friction = scene.contact == 1 ? opencloth::Real(1) : opencloth::Real(scene.friction);	// "stop": no sliding
		opencloth::GridImplicitEuler g = solver_;
		g.stiffness = SceneSprings(solver_.stiffness);		// softer in a contact scene
		if (g.fem) {		// the CPU Corotated FEM's bending springs (corotated_fem_method.cpp)
			g.stiffness.ks_bend = SceneBending(solver_.stiffness.ks_bend);
			g.stiffness.kd_bend = SceneBending(solver_.stiffness.kd_bend);
		}
		gpu_obstacles::Obstacles with = o;
		if (!o.coulomb) with.friction = float(solver_.friction);
		// with OGC's contact model the self-contacts in the implicit step (#96), else the sweeps
		const gpu_cloth::SelfInSolver* in_solver = ImplicitSelfInSolver(dt, substeps_, &implicit_.vel, &implicit_.vel_spare);
		implicit_.Step(gpu_, g, substeps_, dt, DragIndex(), MouseTarget(), with, in_solver ? nullptr : SelfHooks(dt, substeps_, &implicit_.vel, &implicit_.vel_spare),
		               in_solver);
	}
	// 16 substeps in a contact scene, as the CPU implicit Euler: its contacts
	// are outside its solve. And 25 conjugate gradient iterations there, not
	// 50: the GPU runs them all (it reads nothing back to stop), and with the
	// small substeps they reach the tolerance (|r| <= 0.001 |b|) in at most
	// 25 in every scene (the funnel's the most; 15 on the spheres), measured
	// on the GPU's residual. A pass costs its overhead, about 10 us, so the
	// iterations are most of the time.
	void InitSolver() override {
		const bool was = scene_substeps_;
		SceneSubsteps(substeps_, scene_substeps_, 16, solver_.fem ? 4 : 2);
		if (was != scene_substeps_ && !solver_.esic) solver_.iterations = scene_substeps_ ? 25 : 50;
		if (SoftBody())
			body_.Init(cloth_);		// the rest shape: the body as it is made
		else
			solver_.Init(cloth_.particles, scene.quads, Spacing());
		CreateGpu();
	}
	void DebugTextures(std::vector<gpu_debug::Shown>& out) const override {
		GpuMethod::DebugTextures(out);
		const int w = gpu_.width, h = gpu_.height;
		out.push_back({ "velocities", implicit_.vel.texture, w, h, 0, 3, "v (m/s) at the end of the last substep" });
		if (SoftBody()) {
			const int tr = implicit_.tet_rows;
			out.push_back({ "tetrahedra", implicit_.tet.texture, w, tr, 0, 4, "each tetrahedron's corners (particle indices)" });
			out.push_back({ "Dm^-1 (column 0)", implicit_.dm[0].texture, w, tr, 0, 4, "each tetrahedron's rest Dm^-1, its first column; w its volume (m^3)" });
			out.push_back({ "R (column 0)", implicit_.trot[0].texture, w, tr, 0, 3, "each tetrahedron's rotation, its first column" });
			out.push_back({ "tetrahedra's heads", implicit_.tets.heads.texture, w, h, 0, 2, "each particle's list of its tetrahedra: first item, count" });
		}
		out.push_back({ "b", implicit_.b.texture, w, h, 0, 3, "the right-hand side M v + h f - h df/dv v" });
		out.push_back({ "A p", implicit_.u.texture, w, h, 0, 3, "the last product of the matrix" });
		const char* names[3] = { "CG x", "CG r", "CG p" };
		const char* notes[3] = { "the new velocities being solved for", "the residual b - A x", "the search direction" };
		for (int k = 0; k < 3; k++)
			out.push_back({ names[k], implicit_.cg[solver_.iterations % 2][k].texture, w, h, 0, 3, notes[k] });	// the last iteration's
	}
	void CreateGpu() override {
		if (implicit_.width)
			implicit_.Release();
		if (SoftBody()) {		// a texel a particle, and a texel a tetrahedron
			vself_.Release();
			if (gpu_.width)
				gpu_.Release();
			gpu_.CreateBody(cloth_, 16);
			if (!query_)
				glGenQueries(1, &query_);
			implicit_.Create(gpu_);
			implicit_.CreateTets(body_, cloth_.particles);
			return;
		}
		GpuMethod::CreateGpu();
		implicit_.Create(gpu_);
		if (solver_.fem) implicit_.CreateFem(cloth_.particles);		// the rest shape: the cloth as it is made
		if (solver_.esic) implicit_.CreateEsic();
	}

	void DrawSolverUI() override {
		if (SoftBody()) {		// the CPU Corotated FEM's soft beam (corotated_fem_method.cpp)
			ImGui::SliderInt("substeps", &body_substeps_, 1, 20);
			ImGui::SliderInt("CG iterations", &body_.iterations, 1, 400);
			SliderReal("CG tolerance", &body_.tolerance, 1e-5, 0.1, "%.5f", ImGuiSliderFlags_Logarithmic);
			SliderReal("Young's modulus (Pa)", &body_.young, 5e3, 1e7, "%.3g", ImGuiSliderFlags_Logarithmic);
			SliderReal("Poisson's ratio", &body_.poisson, 0.0, 0.49, "%.2f");
			SliderReal("mass damping (1/s)", &body_.mass_damping, 0.0, 10.0, "%.2f");
			SliderReal("stiffness damping (s)", &body_.stiffness_damping, 0.0, 0.1, "%.4f");
			SliderReal("gravity (m/s^2)", &solver_.forces.gravity.y, -20.0, 0.0, "%.2f");
			MouseSliders(solver_.mouse);
			ImGui::TextDisabled("%d tetrahedra; all iterations always run.", int(body_.NumTets()));
			ImGui::Text("GPU time per step: %.3f ms", gpu_ms_);
			return;
		}
		ImGui::SliderInt("substeps", &substeps_, 1, 20);
		ImGui::SliderInt("CG iterations", &solver_.iterations, 1, 200);
		SliderReal("CG tolerance", &solver_.tolerance, 1e-5, 0.1, "%.5f", ImGuiSliderFlags_Logarithmic);
		if (solver_.fem) {
			SliderReal("Young's modulus x thickness (N/m)", &solver_.young, 10.0, 1e5, "%.3g", ImGuiSliderFlags_Logarithmic);
			SliderReal("Poisson's ratio", &solver_.poisson, 0.0, 0.49, "%.2f");
			SliderReal("mass damping (1/s)", &solver_.mass_damping, 0.0, 10.0, "%.2f");
			SliderReal("stiffness damping (s)", &solver_.stiffness_damping, 0.0, 0.1, "%.4f");
			SliderReal("ks bend (N/m)", &solver_.stiffness.ks_bend, 0.0, 5000.0, "%.0f");
			SliderReal("kd bend (N s/m)", &solver_.stiffness.kd_bend, -5.0, 0.0, "%.2f");
			SliderReal("gravity (m/s^2)", &solver_.forces.gravity.y, -20.0, 0.0, "%.2f");
		} else {
			SpringSliders(solver_.stiffness);
			ForceSliders(solver_.forces);
		}
		if (solver_.esic) {		// GPU ESIC: the projections
			ImGui::SliderInt("projections", &solver_.newton_iterations, 1, 20);
			ImGui::SliderInt("projection CG iterations", &solver_.projection_iterations, 1, 200);
			SliderReal("permissible strain", &solver_.esic_strain, 0.0, 0.2, "%.3f");
			SliderReal("regularisation", &solver_.esic_regularization, 0.0, 0.1, "%.4f", ImGuiSliderFlags_Logarithmic);
		}
		if (!solver_.fem && !solver_.esic) ImGui::Checkbox("strain limiting (Provot)", &solver_.strain_limit);
		if (solver_.strain_limit && !solver_.fem && !solver_.esic) {
			SliderReal("max stretch", &solver_.max_stretch, 1.0, 1.5, "%.2f");
			ImGui::SliderInt("strain passes", &solver_.strain_passes, 1, 10);
		}
		MouseSliders(solver_.mouse);
		ImGui::TextDisabled("All iterations always run (no read back);");
		ImGui::TextDisabled("once converged they change nothing.");
		SelfUI(kAsImplicit);		// with OGC's contact model, the self-contacts in the implicit step (#96)
		ImGui::Text("GPU time per step: %.3f ms", gpu_ms_);
	}

private:
	opencloth::GridImplicitEuler solver_;		// the parameters (and the rest lengths)
	gpu_cloth::GpuImplicit implicit_;
	int substeps_;
	bool scene_substeps_ = false;
	// the soft body (GPU Corotated FEM): its tetrahedra and material, as the
	// CPU Corotated FEM's foam beam (3e4 Pa, 0.33, 1 /s, one substep a step)
	opencloth::ListCorotatedFem body_;
	int body_substeps_ = 1;
	void BodySettings() {
		body_.mouse = solver_.mouse;
		body_.friction = scene.contact == 1 ? opencloth::Real(1) : opencloth::Real(scene.friction);
	}
};

// The GPU's explicit and semi-implicit Euler, midpoint and RK4 (#77): per
// substep one pass for the forces, the velocities, the positions and the
// obstacles (midpoint 2, RK4 4: one a stage), then strain limiting; the CPU
// methods' settings (explicit_euler_method.cpp: midpoint and RK4 are its
// explicit Euler's other integrators), with auto substeps from the same
// stable steps (explicit Euler's and midpoint's from opencloth::SpringRateBound).
class GpuExplicitMethod : public GpuMethod {
public:
	explicit GpuExplicitMethod(opencloth::GridExplicitEuler::Integrator integrator) {
		solver_.integrator = integrator;
		if (Semi()) {		// OpenCloth_SemiImplicit's: 24 substeps, kd -0.25
			substeps_ = 24;
			solver_.stiffness.kd_struct = solver_.stiffness.kd_shear = solver_.stiffness.kd_bend = -opencloth::Real(0.25);
		}
	}
	const char* Name() const override {
		static const char* const names[] = { "GPU Explicit Euler (GLSL)", "GPU Semi-implicit Euler (GLSL)", "GPU Midpoint (GLSL)",
		                                     "GPU RK4 (GLSL)" };
		return names[solver_.integrator];
	}
	const char* Description() const override {
		static const char* const text[] = {
			"Mass-spring cloth, explicit (forward) Euler in GLSL fragment shaders: one pass for the forces, the velocities "
			"and the positions, one for strain limiting.",
			"Mass-spring cloth, semi-implicit (symplectic) Euler in GLSL fragment shaders: one pass for the forces, the "
			"velocities and the positions, one for strain limiting.",
			"Mass-spring cloth, midpoint (RK2) in GLSL fragment shaders: one pass for each of its 2 stages, one for strain "
			"limiting.",
			"Mass-spring cloth, classic Runge-Kutta (RK4) in GLSL fragment shaders: one pass for each of its 4 stages, one for "
			"strain limiting.",
		};
		return text[solver_.integrator];
	}

protected:
	void GpuStep(opencloth::Real dt, const gpu_obstacles::Obstacles& o) override {
		FollowRates();
		solver_.friction = scene.contact == 1 ? opencloth::Real(1) : opencloth::Real(scene.friction);	// "stop": no sliding
		opencloth::GridExplicitEuler g = solver_;
		g.stiffness = SceneSprings(solver_.stiffness);		// softer in a contact scene
		gpu_obstacles::Obstacles with = o;
		if (!o.coulomb) with.friction = float(solver_.friction);
		// with OGC's contact model the self-contacts as forces in the passes (#96), else the sweeps
		const gpu_cloth::SelfInSolver* in_solver = ImplicitSelfInSolver(dt, Substeps(), &explicit_.vel, &explicit_.vel_spare);
		explicit_.Step(gpu_, g, Substeps(), dt, DragIndex(), MouseTarget(), with, in_solver ? nullptr : SelfHooks(dt, Substeps(), &explicit_.vel, &explicit_.vel_spare),
		               in_solver);
	}
	void InitSolver() override {
		solver_.Init(cloth_.particles, scene.quads, Spacing());
		UpdateRates();
		CreateGpu();
	}
	void CreateGpu() override {
		if (explicit_.width)
			explicit_.Release();
		GpuMethod::CreateGpu();
		explicit_.Create(gpu_);
	}
	void DebugTextures(std::vector<gpu_debug::Shown>& out) const override {
		GpuMethod::DebugTextures(out);
		out.push_back({ "velocities", explicit_.vel.texture, gpu_.width, gpu_.height, 0, 3, "v (m/s) at the end of the last substep" });
	}

	// the springs' rates (on the CPU springs of the same grid) and the
	// substeps the method needs for them, as the CPU method's; followed as the
	// cloth folds, from the positions read back every few steps
	// (opencloth::SpringRateFollower)
	void UpdateRates() {
		springs_ = opencloth::MakeSprings(cloth_, SceneSprings(solver_.stiffness));
		bound_required_ = RequiredSubsteps(double(opencloth::ExplicitStableStep(opencloth::SpringRateBound(cloth_.particles, springs_))));
		Required(follower_.Start(cloth_.particles, springs_));
	}
	void FollowRates() {
		if (!follower_.Tick())
			return;
		gpu_.Read(cloth_.particles);
		Required(follower_.Update(cloth_.particles, springs_));
	}
	void Required(const opencloth::SpringRates& r) {
		required_ = RequiredSubsteps(double(Semi() ? opencloth::SemiImplicitStableStep(r) : opencloth::ExplicitStableStep(r)));
	}
	bool Semi() const { return solver_.integrator == opencloth::GridExplicitEuler::kSemiImplicitEuler; }
	// explicit Euler and midpoint: from the bound that holds however the cloth folds
	bool Bounded() const {
		typedef opencloth::GridExplicitEuler G;
		return solver_.integrator == G::kExplicitEuler || solver_.integrator == G::kMidpoint;
	}
	int Substeps() const { return EffectiveSubsteps(auto_substeps_, substeps_, Bounded() ? bound_required_ : required_); }

	void DrawSolverUI() override {
		ImGui::SliderInt("substeps", &substeps_, 1, 200);
		AutoSubstepsUI(auto_substeps_, substeps_, Bounded() ? bound_required_ : required_);
		if (SpringSliders(solver_.stiffness))
			UpdateRates();
		ForceSliders(solver_.forces);
		ImGui::Checkbox("strain limiting (Provot)", &solver_.strain_limit);
		if (solver_.strain_limit) {
			SliderReal("max stretch", &solver_.max_stretch, 1.0, 1.5, "%.2f");
			ImGui::SliderInt("strain passes", &solver_.strain_passes, 1, 10);
		}
		MouseSliders(solver_.mouse);
		ImGui::TextDisabled("Contact: 'stop' is friction 1 here.");
		SelfUI(kAsForces);		// with OGC's contact model, the self-contacts as forces (#96)
		ImGui::Text("GPU time per step: %.3f ms", gpu_ms_);
	}

private:
	opencloth::GridExplicitEuler solver_;		// the parameters (and the rest lengths)
	gpu_cloth::GpuExplicit explicit_;
	std::vector<opencloth::Spring> springs_;		// the CPU springs of the grid, for the rates
	opencloth::SpringRateFollower follower_;
	int substeps_ = 48;		// OpenCloth_ExplicitEuler's (for all three of its integrators)
	bool auto_substeps_ = true;
	int required_ = 1;
	int bound_required_ = 1;		// explicit Euler's and midpoint's (opencloth::SpringRateBound)
};

// The GPU's IMEX (#77): the CPU IMEX's settings (imex_method.cpp: 8
// substeps, 16 in a contact scene; the corrector on in the 0.1 scene, off in
// the contact scenes; implicit damping), the filter solved by conjugate
// gradients (opencloth::GridImex on the CPU, demos/common/gpu_imex.h).
class GpuImexMethod : public GpuMethod {
public:
	const char* Name() const override { return "GPU IMEX (GLSL)"; }
	const char* Description() const override {
		return "Mass-spring cloth, implicit-explicit (Desbrun et al. 1999) in GLSL fragment shaders: the forces filtered "
		       "through M + h^2 L by conjugate gradients, the springs' damping exactly in 12 passes, the rotation removed.";
	}

protected:
	void GpuStep(opencloth::Real dt, const gpu_obstacles::Obstacles& o) override {
		solver_.friction = scene.contact == 1 ? opencloth::Real(1) : opencloth::Real(scene.friction);	// "stop": no sliding
		opencloth::GridImex g = solver_;
		g.stiffness = SceneSprings(solver_.stiffness);		// softer in a contact scene
		gpu_obstacles::Obstacles with = o;
		if (!o.coulomb) with.friction = float(solver_.friction);
		// with OGC's contact model the self-contacts in the step, each particle's own block (#96), else the sweeps
		const gpu_cloth::SelfInSolver* in_solver = ImplicitSelfInSolver(dt, substeps_, &imex_.vel, &imex_.vel_spare);
		imex_.Step(gpu_, g, substeps_, dt, DragIndex(), MouseTarget(), with, in_solver ? nullptr : SelfHooks(dt, substeps_, &imex_.vel, &imex_.vel_spare), in_solver);
	}
	void InitSolver() override {
		// as the CPU IMEX: the corrector assumes a free cloth (off in the
		// contact scenes, which hold it or let it lie on obstacles), and 16
		// substeps there
		if (InContactScene() != scene_corrector_) solver_.correct_rotation = !InContactScene();
		scene_corrector_ = InContactScene();
		SceneSubsteps(substeps_, scene_substeps_, 16, 8);
		solver_.Init(cloth_.particles, scene.quads, Spacing());
		CreateGpu();
	}
	void DebugTextures(std::vector<gpu_debug::Shown>& out) const override {
		GpuMethod::DebugTextures(out);
		const int w = gpu_.width, h = gpu_.height;
		out.push_back({ "velocities", imex_.vel.texture, w, h, 0, 3, "v (m/s) at the end of the last substep" });
		out.push_back({ "f", imex_.b.texture, w, h, 0, 3, "the forces, the filter's right-hand side" });
		out.push_back({ "y", imex_.Solution(), w, h, 0, 3, "the filtered force per kg, A y = f" });
	}
	void CreateGpu() override {
		if (imex_.width)
			imex_.Release();
		GpuMethod::CreateGpu();
		imex_.Create(gpu_);
	}

	void DrawSolverUI() override {
		ImGui::SliderInt("substeps", &substeps_, 1, 64);
		ImGui::SliderInt("CG iterations", &solver_.iterations, 1, 200);
		SliderReal("CG tolerance", &solver_.tolerance, 1e-5, 0.1, "%.5f", ImGuiSliderFlags_Logarithmic);
		ImGui::Checkbox("angular momentum correction", &solver_.correct_rotation);
		ImGui::Checkbox("implicit damping", &solver_.implicit_damping);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("The springs' damping applied exactly to each spring, 12 groups of springs that share no particle, one pass "
			                  "each; off, explicit in the forces, as the 0.1 demo.");
		SpringSliders(solver_.stiffness);
		ForceSliders(solver_.forces);
		ImGui::Checkbox("strain limiting (Provot)", &solver_.strain_limit);
		if (solver_.strain_limit) {
			SliderReal("max stretch", &solver_.max_stretch, 1.0, 1.5, "%.2f");
			ImGui::SliderInt("strain passes", &solver_.strain_passes, 1, 10);
		}
		MouseSliders(solver_.mouse);
		ImGui::TextDisabled("Contact: 'stop' is friction 1 here.");
		SelfUI(kAsImplicit);		// with OGC's contact model, the self-contacts in the step (#96)
		ImGui::Text("GPU time per step: %.3f ms", gpu_ms_);
	}

private:
	opencloth::GridImex solver_;		// the parameters (and the rest lengths)
	gpu_cloth::GpuImex imex_;
	int substeps_ = 8;					// OpenCloth_IMEX's
	bool scene_corrector_ = false;
	bool scene_substeps_ = false;
};

// GPU Meshless FEM (#81): meshless finite elements (Mueller et al. 2004, the
// CPU Meshless FEM's: opencloth/meshless_fem.h) on the soft body, the first
// GPU method that is not on a grid (demos/common/gpu_meshless.h): the
// particles a texel each, each phyxel's neighbours and holders in index
// lists, each force evaluation a pass for the phyxels' F and a pass where
// each particle gathers its forces; leapfrog substeps as the CPU's, the
// material and the stable substeps (found on the CPU, MeshlessFem::Rates)
// too. opencloth::ListMeshlessFem computes the same on the CPU.
class GpuMeshlessFemMethod : public GpuMethod {
public:
	const char* Name() const override { return "GPU Meshless FEM (GLSL)"; }
	const char* Description() const override {
		return "Meshless finite elements (Mueller et al. 2004) in GLSL fragment shaders: the soft body's phyxels a texel each, their "
		       "neighbours in index textures, each particle gathering its forces; leapfrog steps. Solids only.";
	}

protected:
	bool CanSimulateCloth() const override { return false; }
	bool CanSimulateSoftBody() const override { return true; }
	bool CanRunContactScenes() const override { return false; }
	bool ForceBased() const override { return false; }		// no self-collision on a body yet

	void InitSolver() override {
		Settings();
		// the masses from the scene's density, scaled to the beam's weight (as the CPU's)
		opencloth::Real total = 0;
		for (opencloth::Real m : cloth_.particles.mass) total += m;
		fem_.Init(cloth_.particles, opencloth::Real(scene.density), neighbours_, total);
		twin_.Init(fem_, cloth_.particles);
		rated_ = false;
		CreateGpu();
	}
	void CreateGpu() override {
		meshless_.Release();
		if (gpu_.width)
			gpu_.Release();
		gpu_.CreateBody(cloth_, 16);
		if (!query_)
			glGenQueries(1, &query_);
		meshless_.Create(gpu_, twin_, cloth_.particles);
	}
	void GpuStep(opencloth::Real dt, const gpu_obstacles::Obstacles& o) override {
		Settings();
		const int substeps = EffectiveSubsteps(auto_substeps_, substeps_, Required());
		twin_.friction = opencloth::Real(scene.friction);
		meshless_.Step(gpu_, twin_, opencloth::Vec3(0, gravity_, 0), mouse_spring_, substeps, float(dt), MouseIndex(), MouseTarget(), o);
	}
	void DebugTextures(std::vector<gpu_debug::Shown>& out) const override {
		GpuMethod::DebugTextures(out);
		const int w = gpu_.width, h = gpu_.height;
		out.push_back({ "velocities", meshless_.vel.texture, w, h, 0, 3, "v (m/s) at the end of the last substep" });
		out.push_back({ "a0", meshless_.a0.texture, w, h, 0, 3, "the accelerations at the substep's start (m/s^2)" });
		out.push_back({ "F (column 0)", meshless_.f[0].texture, w, h, 0, 3, "each phyxel's -2 V J sigma - V kv (det J - 1) cof J, its first column" });
		out.push_back({ "rest", meshless_.rest.texture, w, h, 0, 4, "each phyxel's rest position; w its volume (m^3)" });
		out.push_back({ "neighbours' heads", meshless_.neighbours.heads.texture, w, h, 0, 2, "each phyxel's list of neighbours: first item, count" });
		out.push_back({ "holders' heads", meshless_.holders.heads.texture, w, h, 0, 2, "each particle's list of the phyxels it is a neighbour of" });
	}
	void DrawSolverUI() override {
		if (scene.body == 0)
			ImGui::TextDisabled("Solids only: this method shows the soft body.");
		ImGui::SliderInt("substeps", &substeps_, 1, 64);
		AutoSubstepsUI(auto_substeps_, substeps_, Required());
		ImGui::SliderFloat("Young's modulus (Pa)", &young_, 5e3f, 1e6f, "%.3g", ImGuiSliderFlags_Logarithmic);
		ImGui::SliderFloat("Poisson's ratio", &poisson_, 0.0f, 0.49f, "%.2f");
		ImGui::SliderFloat("volume stiffness kv", &kv_, 0.0f, 1e4f, "%.0f", ImGuiSliderFlags_Logarithmic);
		ImGui::SliderFloat("mass damping (1/s)", &mass_damping_, 0.0f, 10.0f, "%.2f");
		if (ImGui::SliderInt("neighbours", &neighbours_, 4, 26))
			Init();		// a new rest shape: restarts
		ImGui::TextDisabled("%d phyxels; %d passes a step (6 a substep).", int(fem_.NumPhyxels()), meshless_.passes);
		ImGui::SliderFloat("gravity (m/s^2)", &gravity_, -20.0f, 0.0f, "%.2f");
		MouseSliders(mouse_spring_);
	}

private:
	// the CPU Meshless FEM's (meshless_fem_method.cpp)
	int substeps_ = 16, neighbours_ = 10;
	bool auto_substeps_ = true, rated_ = false;
	int required_ = 1;
	float rated_for_[4] = { 0, 0, 0, 0 };
	float young_ = 3e4f, poisson_ = 0.33f, kv_ = 100.0f, mass_damping_ = 1.0f, gravity_ = -9.81f;
	opencloth::MouseSpring mouse_spring_;
	opencloth::MeshlessFem fem_;		// the rest shape and the moving least squares (on the CPU, once)
	opencloth::ListMeshlessFem twin_;	// its lists, and the material for the passes
	gpu_cloth::GpuMeshless meshless_;

	void Settings() {
		fem_.young = young_;
		fem_.poisson = poisson_;
		fem_.volume_stiffness = kv_;
		fem_.damping = 0;
		fem_.mass_damping = mass_damping_;
		twin_.young = young_;
		twin_.poisson = poisson_;
		twin_.volume_stiffness = kv_;
		twin_.damping = 0;
		twin_.mass_damping = mass_damping_;
	}
	// the substeps the material needs, as the CPU's (its rates at the rest shape, on the CPU)
	int Required() {
		const float now[4] = { young_, poisson_, kv_, mass_damping_ };
		if (!rated_ || !std::equal(now, now + 4, rated_for_)) {
			Settings();
			opencloth::Cloth rest = cloth_;
			const double stable = double(opencloth::SemiImplicitStableStep(fem_.Rates(rest.particles)));
			required_ = std::max(1, int(std::ceil((1.5 / 60) / stable)));
			std::copy(now, now + 4, rated_for_);
			rated_ = true;
		}
		return required_;
	}
};

// GPU Meshless Cloth (#90): the meshless Kirchhoff-Love shell (Yuan et al.
// 2009) on GPU Implicit Euler's passes, as the CPU Meshless Cloth
// (meshless_cloth_method.cpp): the shape functions and each node's cell
// stiffness built once on the CPU (opencloth::MeshlessCloth), then each
// node's rotation a pass and each particle gathering R K R^T from the cells
// that hold it (index lists); plain conjugate gradients, a fixed number of
// iterations; GPU self-collision on the velocities.
class GpuMeshlessClothMethod : public GpuMethod {
public:
	const char* Name() const override { return "GPU Meshless Cloth (GLSL)"; }
	const char* Description() const override {
		return "Meshless cloth (Yuan et al. 2009) in GLSL fragment shaders: a Kirchhoff-Love shell with radial basis shape functions in the "
		       "cloth's (u, v) plane, each node's rotation a pass, the matrix's blocks R K R^T added up once a substep from index textures, on GPU "
		       "Implicit Euler's conjugate gradients.";
	}

protected:
	void GpuStep(opencloth::Real dt, const gpu_obstacles::Obstacles& o) override {
		Settings();
		solver_.friction = scene.contact == 1 ? opencloth::Real(1) : opencloth::Real(scene.friction);	// "stop": no sliding
		const gpu_cloth::SelfInSolver* in_solver = ImplicitSelfInSolver(dt, substeps_, &implicit_.vel, &implicit_.vel_spare);
		implicit_.Step(gpu_, solver_, opencloth::Vec3(0, gravity_, 0), mouse_spring_, substeps_, dt, DragIndex(), MouseTarget(), o,
		               in_solver ? nullptr : SelfHooks(dt, substeps_, &implicit_.vel, &implicit_.vel_spare), in_solver);
	}
	// 16 substeps of 25 iterations in a contact scene (its contacts are
	// outside its solve; the small substeps converge sooner), as GPU Implicit Euler
	void InitSolver() override {
		const bool was = scene_substeps_;
		SceneSubsteps(substeps_, scene_substeps_, 16, 2);
		if (was != scene_substeps_) iterations_ = scene_substeps_ ? 25 : 50;
		Settings();
		int columns = scene.quads + 1, rows = scene.quads + 1;
		if (InContactScene()) {
			columns = contact_scene_.columns;
			rows = contact_scene_.rows;
		}
		solver_.young = young_;
		solver_.thickness = thickness_mm_ * 0.001f * std::sqrt(SceneBending(1.0f));		// a contact scene's softer bending
		solver_.poisson = poisson_;
		solver_.support = support_;
		solver_.Init(cloth_.particles, columns, rows, opencloth::Real(Spacing()));
		CreateGpu();
	}
	void CreateGpu() override {
		if (implicit_.width)
			implicit_.Release();
		GpuMethod::CreateGpu();
		implicit_.Create(gpu_);
		implicit_.CreateCells(solver_, cloth_.particles);
	}
	void DebugTextures(std::vector<gpu_debug::Shown>& out) const override {
		GpuMethod::DebugTextures(out);
		const int w = gpu_.width, h = gpu_.height;
		out.push_back({ "velocities", implicit_.vel.texture, w, h, 0, 3, "v (m/s) at the end of the last substep" });
		out.push_back({ "b", implicit_.b.texture, w, h, 0, 3, "the right-hand side M v + h f - h df/dv v" });
		out.push_back({ "R (column 0)", implicit_.crot[implicit_.crot_k][0].texture, w, h, 0, 3, "each node's rotation (Higham's iteration), its first column" });
		out.push_back({ "support heads", implicit_.support.heads.texture, w, h, 0, 2, "each node's support list: first item, count" });
		out.push_back({ "cells heads", implicit_.cells.heads.texture, w, h, 0, 2, "each particle's cells list: first item, count" });
		out.push_back({ "K (block rows 0)", implicit_.krow[0].texture, gpu_cloth::GpuImplicit::kBlocksWidth, std::max(1, implicit_.k_rows), 0, 3,
		                "the cells' stiffness blocks, their first rows (N/m)" });
	}
	void DrawSolverUI() override {
		ImGui::SliderInt("substeps", &substeps_, 1, 20);
		ImGui::SliderInt("CG iterations", &iterations_, 1, 400);
		ImGui::SliderFloat("CG tolerance", &tolerance_, 1e-5f, 0.1f, "%.5f", ImGuiSliderFlags_Logarithmic);
		bool rebuild = false;
		rebuild |= ImGui::SliderFloat("Young's modulus x thickness (N/m)", &young_, 10.0f, 1e5f, "%.3g", ImGuiSliderFlags_Logarithmic);
		rebuild |= ImGui::SliderFloat("thickness (mm, bending)", &thickness_mm_, 0.05f, 10.0f, "%.2f", ImGuiSliderFlags_Logarithmic);
		rebuild |= ImGui::SliderFloat("Poisson's ratio", &poisson_, 0.0f, 0.49f, "%.2f");
		rebuild |= ImGui::SliderFloat("support (spacings)", &support_, 1.5f, 4.0f, "%.1f");
		if (rebuild)
			InitSolver();		// K depends on them (built on the CPU); the positions start again
		ImGui::SliderFloat("mass damping (1/s)", &mass_damping_, 0.0f, 10.0f, "%.2f");
		ImGui::SliderFloat("stiffness damping (s)", &stiffness_damping_, 0.0f, 0.1f, "%.4f");
		ImGui::SliderFloat("gravity (m/s^2)", &gravity_, -20.0f, 0.0f, "%.2f");
		MouseSliders(mouse_spring_);
		ImGui::TextDisabled("All iterations always run (no read back);");
		ImGui::TextDisabled("once converged they change nothing.");
		SelfUI(kAsImplicit);		// with OGC's contact model, the self-contacts in the implicit step (#96)
		ImGui::Text("GPU time per step: %.3f ms", gpu_ms_);
	}

private:
	// the CPU Meshless Cloth's (meshless_cloth_method.cpp)
	int substeps_ = 2, iterations_ = 50;
	bool scene_substeps_ = false;
	float young_ = 1000.0f, thickness_mm_ = 1.0f, poisson_ = 0.3f, support_ = 2.5f;
	float mass_damping_ = 0.5f, stiffness_damping_ = 0.0f, tolerance_ = 0.001f, gravity_ = -9.81f;
	opencloth::MouseSpring mouse_spring_;
	opencloth::MeshlessCloth solver_;		// the shape functions and K (on the CPU, once), the parameters
	gpu_cloth::GpuImplicit implicit_;
	void Settings() {
		solver_.mass_damping = mass_damping_;
		solver_.stiffness_damping = stiffness_damping_;
		solver_.iterations = iterations_;
		solver_.tolerance = tolerance_;
	}
};

}	// namespace

std::unique_ptr<Method> MakeGpuExplicitEuler() { return std::unique_ptr<Method>(new GpuExplicitMethod(opencloth::GridExplicitEuler::kExplicitEuler)); }
std::unique_ptr<Method> MakeGpuSemiImplicitEuler() { return std::unique_ptr<Method>(new GpuExplicitMethod(opencloth::GridExplicitEuler::kSemiImplicitEuler)); }
std::unique_ptr<Method> MakeGpuMidpoint() { return std::unique_ptr<Method>(new GpuExplicitMethod(opencloth::GridExplicitEuler::kMidpoint)); }
std::unique_ptr<Method> MakeGpuRK4() { return std::unique_ptr<Method>(new GpuExplicitMethod(opencloth::GridExplicitEuler::kRK4)); }
std::unique_ptr<Method> MakeGpuImex() { return std::unique_ptr<Method>(new GpuImexMethod()); }
std::unique_ptr<Method> MakeGpuImplicit() { return std::unique_ptr<Method>(new GpuImplicitMethod()); }
std::unique_ptr<Method> MakeGpuVbd() { return std::unique_ptr<Method>(new GpuVbdMethod()); }
std::unique_ptr<Method> MakeGpuAvbd() { return std::unique_ptr<Method>(new GpuVbdMethod(true)); }
std::unique_ptr<Method> MakeGpuCorotatedFem() { return std::unique_ptr<Method>(new GpuImplicitMethod(true)); }
void GpuProfileEnable(bool on) { gpu_cloth::GpuProfiler::Get().enabled = on; }
void GpuProfileFrameEnd() { gpu_cloth::GpuProfiler::Get().FrameEnd(); }
void GpuDebugSteps(int n, float from_time) { gpu_cloth::GpuCloth::DebugSteps() = n; gpu_cloth::GpuCloth::DebugAt() = from_time; }
std::unique_ptr<Method> MakeGpuEsic() { return std::unique_ptr<Method>(new GpuImplicitMethod(false, true)); }
std::unique_ptr<Method> MakeGpuMeshlessFem() { return std::unique_ptr<Method>(new GpuMeshlessFemMethod()); }
std::unique_ptr<Method> MakeGpuMeshlessCloth() { return std::unique_ptr<Method>(new GpuMeshlessClothMethod()); }

namespace {
gpu_cloth::Precompiler& ThePrecompiler() {
	static gpu_cloth::Precompiler precompiler;
	return precompiler;
}
}	// namespace
void StartGpuPrecompile() { ThePrecompiler().Start(); }
int StepGpuPrecompile(double budget_ms) {
	ThePrecompiler().Step(budget_ms);
	return ThePrecompiler().Left();
}
void WarmUpGpuPrograms() { gpu_cloth::WarmUpNewPrograms(); }
std::unique_ptr<Method> MakeGpuPd() { return std::unique_ptr<Method>(new GpuPdMethod()); }
std::unique_ptr<Method> MakeGpuSbd() { return std::unique_ptr<Method>(new GpuSbdMethod()); }
std::unique_ptr<Method> MakeGpuXpbd() { return std::unique_ptr<Method>(new GpuXpbdMethod()); }
std::unique_ptr<Method> MakeGpuPbd() { return std::unique_ptr<Method>(new GpuPbdMethod()); }
std::unique_ptr<Method> MakeGpuMassSpring() { return std::unique_ptr<Method>(new GpuMassSpringMethod()); }
