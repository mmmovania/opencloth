// Last modified: 30 December 2026
// app/cloth_method.h: what the cloth methods share: the scene of the 0.1
// demos (a cloth held at two corners above an ellipsoid and the ground), or
// a soft body made of tetrahedra (#56), or one of the contact benchmark
// scenes (#64, opencloth/contact_scenes.h), drawing it, and picking and
// dragging particles. Each method adds its solver:
// InitSolver(), Step() and DrawSolverUI().
#pragma once

#include "method.h"

#include "opencloth/cloth.h"
#include "opencloth/colliders.h"
#include "opencloth/contact.h"
#include "opencloth/collision_pass.h"
#include "opencloth/contact_scenes.h"
#include "opencloth/mesh_collider.h"
#include "opencloth/vec3.h"
#include "opencloth/wind.h"

#include <glm/glm.hpp>
#include <functional>
#include <vector>

class ClothMethod : public Method {
public:
	// the cloth as it is now (--gpu-bench): a GPU method reads its particles back first
	virtual const opencloth::Cloth& Current() { return cloth_; }
	bool RunsContactScene() const { return InContactScene(); }
	// --gpu-bench: a GPU method's self-collision counts each search's contacts
	// (CountContacts), then gives the most a particle had and the most
	// particles that had more than its contact lists hold, false if it has none
	virtual void CountContacts() {}
	// (in_solver: the lists were the in-solver contacts', where a particle
	// over them keeps the first, rather than searching again)
	virtual bool ContactCounts(int& /*most*/, int& /*over*/, int& /*capacity*/, bool& /*in_solver*/) const { return false; }
	// a GPU method's self-collision searches since it was made (-1: not a GPU method)
	virtual int SelfSearches() const { return -1; }
	// how far the contact scene has run (s): the end of the last step
	double SceneTime() const { return double(next_time_); }
	// the scene, shared by all methods so they can be compared
	struct Scene {
		// 0: the 0.1 demos' scene, below; 1 to 5: a contact benchmark scene
		// (drape on a sphere, cloth on a rotating sphere, twisted cloth, cloth
		// through a funnel, layers on a rotating sphere) with its own obstacles, and the quads and fabric
		// below. The GPU methods and meshless FEM run the 0.1 scene only.
		int setup = 0;
		int quads = 20;				// quads along each side
		float size = 4.0f;			// side length (m)
		float gsm = 200.0f;			// fabric weight (g/m^2)
		bool ellipsoid = true;		// collide with the ellipsoid
		// a particle that hits the ellipsoid: 0 slides along it (the part of its
		// velocity into the surface is removed, the rest reduced by the
		// friction), 1 stops, as in the 0.1 demos
		int contact = 0;
		float friction = 0.2f;
		// the cloth keeps this fraction of the radius off the ellipsoid, so its
		// triangles do not cut into it between the particles (0: the 0.1 demos)
		float margin = 0.05f;
		// a still shape under the cloth's free side (#30): 0 none, 1 a table (a
		// triangle mesh collider), 2 a torus (a signed distance field built from
		// its mesh). The cloth keeps 'margin' metres off it. The GPU methods
		// collide with the ellipsoid only.
		int shape = 0;
		// what is simulated: 0 the cloth, 1 a soft body, a beam of 10 x 3 x 3
		// cubes of 20 cm cut into tetrahedra (opencloth/tet_mesh.h), held at its
		// x = -1 end over the ellipsoid. The springs and constraints are its
		// tetrahedra's edges; the GPU methods simulate the cloth only.
		int body = 0;
		float density = 15.0f;		// the soft body's (kg/m^3; expanded polystyrene is about 15 to 30)
	};
	static Scene scene;				// changing it resets the method

	// the wind (#59, opencloth/wind.h), shared by the methods; changing it
	// does not reset them
	struct WindSettings {
		bool on = false;
		float speed = 3.0f;			// the mean wind (m/s)
		float direction = 0.0f;		// degrees about y: 0 blows along +z (off the held edge), 90 along +x
		float gusts = 1.0f;			// m/s rms
		float gust_time = 1.0f;		// s
		float normal_drag = 1.0f, tangential_drag = 0.02f;
		bool arrow = true;			// draw the air's velocity
	};
	static WindSettings wind;

	struct Display {
		bool solid = true;			// lit cloth surface
		bool wireframe = true;		// the springs / constraints' edges
		bool points = false;		// the particles
		bool gpu_textures = false;	// the GPU methods' textures window
	};
	static Display display;

	// The collision pass (opencloth/collision_pass.h) every CPU cloth method
	// can turn on, shared by all of them: self-collision (the cloth's layers
	// kept apart, with friction between them) and CCD (its motion checked
	// continuously, so that it never passes through itself, and the
	// obstacles' contacts found along the paths). The position-based methods
	// run it in each substep, the force-based ones once a step on the step's
	// motion. The contact scenes turn both on.
	struct Collision {
		bool self = false, ccd = false;
		float thickness = 0.01f;		// kept between layers (m)
		float self_friction = 0.3f;		// Coulomb friction between layers
		int iterations = 4;				// times the close pairs are pushed apart
		int passes = 2;					// CCD resolve passes before the fail-safe
		bool impact_zones = true;		// rigid impact zones (#36) before the last fail-safe
		bool predictive = true;
		bool untangle = true;			// untangling (#37) a step that starts through itself
		// the force-based methods' self-collision: its close pairs gathered
		// again every this many substeps, and at least eight times a frame (on
		// the paths the velocities give over twice as long); gathered once a
		// step, they went stale over the hundred-odd substeps of a step and a
		// tightening twist crumpled
		int regather = 8;
		int broad_phase = 0;			// 0 a refitted BVH, 1 a spatial hash
		int gpu_broad_phase = 1;		// the GPU methods': 0 the box hash, 1 the linear BVH (#40; 11 to 48 % less time than the hash on the contact scenes)
		bool gpu_bounds = true;			// the GPU methods' displacement bounds (OGC, #95)
		// the contact model: Offset Geometric Contact's sets (#96; CPU and GPU,
		// in every cloth method's solver but IPC's), or the proximity tests
		bool ogc = true;
		// OGC's views (any method, from the positions as they are): its contacts,
		// a line each coloured by the piece it meets, and the displacement bounds
		bool show_ogc_contacts = false, show_ogc_bounds = false;
		float ogc_stiffness = 1e4f;		// OGC's contact energy's k (N/m), in the solvers that take it (VBD, AVBD)
		bool show_bvh = false;			// draw one level of the BVH
		int bvh_level = 3;
		// debug drawing: the close pairs (yellow), the rigid impact zones
		// (each zone its colour, its particles and edges; held a second
		// after the last step that had one), the untangling (the cut edges
		// red, the regions that went through orange, the particles moved
		// back white; held a second)
		bool show_pairs = false, show_zones = false, show_untangle = false;
	};
	static Collision collision;

	void Init() override;
	// the benchmark scene's held particles where they are at the step's start
	void BeforeStep(opencloth::Real dt) override;
	// a force-based method's collision pass, on the step's motion
	void AfterStep(opencloth::Real dt) override;
	bool TakeView(glm::vec3& target, float& distance, float& yaw, float& pitch) override;
	void Render(Renderer& renderer, const Camera& camera) override;
	void DrawUI() override;
	bool OnMouse(const MouseEvent& event) override;
	int NumParticles() const override { return (int)cloth_.particles.size(); }
	// the largest stretch of a structural edge (the soft body: of any edge)
	double Stretch() const override;

protected:
	// how a solver takes the self-contacts with OGC's contact model (#96):
	// after it (the collision pass's pushes), inside it as OGC's energy (VBD,
	// AVBD), as hard constraints (XPBD), as projective terms (PD) or as terms
	// of an implicit step for the velocities (implicit Euler, corotated FEM,
	// meshless cloth, IMEX) or as forces in an explicit one (explicit and
	// semi-implicit Euler, midpoint, RK4, Verlet)
	enum { kNotInSolver = 0, kAsEnergy = 1, kAsConstraints = 2, kAsProjections = 3, kAsImplicit = 4, kAsForces = 5 };
	// kAsImplicit or kAsForces: the contacts found at each substep's start (SubstepStart)
	bool SubstepContacts() const { return SelfContactsInSolver() == kAsImplicit || SelfContactsInSolver() == kAsForces; }
	// the contact model setting (#96), in the CPU's and the GPU's panels;
	// with kAsEnergy or kAsProjections the contacts' stiffness
	static void ContactModelUI(int in_solver = kNotInSolver);
	// how the solver takes the self-contacts (SelfContactEnergy)
	virtual int SelfContactsInSolver() const { return kNotInSolver; }
	// the self-contacts in the solver (OGC's energy, #96): with self-collision
	// and OGC's contact model on, the pairs the particles may meet on their
	// way from 'start' to 'ahead' (within twice the thickness), for the
	// solver to take as energies, RunPass then leaving the self-collision to
	// it (CCD stays, if on); else nullptr
	const opencloth::OgcContactEnergy* SelfContactEnergy(const opencloth::Points& start, const opencloth::Points& ahead, opencloth::Real h);
	// with them: the solver's positions q kept within OGC's displacement
	// bounds from 'start' (found by SelfContactEnergy there), as the GPU's
	// (nothing else stops a fast pair crossing between the contacts' checks)
	void KeepWithinBounds(const opencloth::Points& start, opencloth::Vec3Array& q) const;
	// XPBD's (kAsConstraints): what its iterations do after each, with the
	// self-contacts in the solver: OGC's contacts as hard constraints on q
	// (OgcContactEnergy::Project, Jacobi), then 'then' (the predictive
	// contacts, if any), then q within the bounds; else 'then' alone
	std::function<void()> SelfContactConstraints(const opencloth::Points& start, opencloth::Vec3Array& q, std::function<void()> then);
	// PD's (kAsProjections): q kept within the bounds after each iteration
	// with the self-contacts in the solver, else nullptr
	std::function<void()> SelfBoundsAfterIteration(const opencloth::Points& start, opencloth::Vec3Array& q);
	// false for a method that simulates the grid cloth only (the GPU methods):
	// it gets the cloth whatever the scene's body
	virtual bool CanSimulateSoftBody() const { return true; }
	// false for a method without the wind (the GPU methods, for now)
	virtual bool HasWind() const { return true; }
	// false for a method that simulates solids only (meshless FEM): it gets
	// the soft body whatever the scene's body
	virtual bool CanSimulateCloth() const { return true; }
	// false for a method that runs the 0.1 scene only (the GPU methods)
	virtual bool CanRunContactScenes() const { return true; }
	// whether this method is simulating the soft body
	bool SoftBody() const { return !InContactScene() && CanSimulateSoftBody() && (scene.body == 1 || !CanSimulateCloth()); }
	// whether this method is running a contact benchmark scene (#64)
	bool InContactScene() const { return scene.setup > 0 && CanRunContactScenes() && CanSimulateCloth(); }
	// true in InitSolver() when the method has just entered a contact scene
	// (from the 0.1 scene, or another method): the methods with optional
	// self-collision turn it on then
	bool EnteredContactScene() const { return entered_contact_scene_; }
	// the distance between neighbouring particles at rest (m)
	float Spacing() const { return spacing_; }
	static constexpr float kSoftBodyCell = 0.2f;

	virtual void InitSolver() = 0;
	virtual void DrawSolverUI() = 0;
	// a method can colour the springs: from the positions xyz (x, y, z per
	// particle) it fills the springs' ends as pairs of points (x, y, z) and a
	// colour (r, g, b) for each end, and returns true. The surface is then drawn
	// grey and the springs in their colours, instead of the edges.
	virtual bool ColorSprings(const std::vector<float>& /*xyz*/, std::vector<float>& /*line_xyz*/,
	                          std::vector<float>& /*line_rgb*/) { return false; }
	// a method can draw its elements itself (corotated FEM's debug view): from
	// the positions xyz it draws them and returns true, instead of the surface
	// and the edges
	virtual bool DrawElements(Renderer& /*renderer*/, const std::vector<float>& /*xyz*/) { return false; }
	// a method's own display settings (corotated FEM's elements), under Display
	virtual void DrawDisplayUI() {}
	// moves a pinned particle that is being dragged (it follows the mouse
	// directly); Verlet also moves its previous position
	virtual void MovePinned(int i, const opencloth::Vec3& p);

	// the wind: AdvanceWind() once a step (the gusts move on), then
	// WindForces() wherever the method takes its forces: the force on each
	// particle (N), from the velocities v (Verlet's) or the particles' own, or
	// null when the wind is off
	void AdvanceWind(opencloth::Real dt);
	const opencloth::Vec3Array* WindForces(const opencloth::Vec3Array* v = nullptr);

	// the particle the mouse pulls (a free particle being dragged), or -1, and
	// the mouse position in the world
	int MouseIndex() const { return (drag_ != -1 && cloth_.particles.inv_mass[drag_] > 0) ? drag_ : -1; }
	const opencloth::Vec3& MouseTarget() const { return drag_target_; }
	// the particle being dragged, free or pinned, or -1
	int DragIndex() const { return drag_; }

	// a method can draw its cloth itself (the GPU method, from its textures):
	// it returns true, and Render() draws only the ground and the ellipsoid
	virtual bool RenderCloth(Renderer& /*renderer*/, const Camera& /*camera*/) { return false; }

	// The ground and, if the scene has them, the ellipsoid and the still shape
	// as contacts (opencloth/contact.h): with the scene's contact ("slide" with
	// its friction, or "stop") and margin. 'start': where the particles were at
	// the start of the step (PBD), so that the table's mesh also catches a
	// particle that crossed it; without it, only where they are counts.
	const std::vector<opencloth::Contact>& SceneContacts(const opencloth::Points& x, const opencloth::Points* start = nullptr);
	// the 0.1 scene's still shape as a triangle mesh (the table), or null
	// (none, or the torus, which is a distance field)
	const opencloth::TriangleMesh* StillShapeMesh() const;
	// after a substep h of the velocity methods, 'until' seconds into the
	// step: in a contact scene the held particles where they are then (with
	// their velocity), then the obstacles: pushed out, then the velocity
	// slides or stops
	void CollideScene(opencloth::Real until, opencloth::Real h) {
		HoldSubstep(until, h);
		opencloth::ParticleData& p = cloth_.particles;
		for (const opencloth::Contact& c : SceneContacts(opencloth::Points{ p.x.data(), p.y.data(), p.z.data() })) {
			opencloth::ApplyContactPosition(c, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data());
			opencloth::ApplyContactVelocity(c, p.vx.data(), p.vy.data(), p.vz.data(), p.inv_mass.data());
		}
	}
	// In a contact scene, within each substep before the self-collision: the
	// held particles where they are at the substep's end, 'until' seconds
	// after the step's start, in the end positions q, so that the
	// self-collision sees their motion. A method that does this says so with
	// PositionBased(); the others' held particles move at the start of each step.
	void HoldStep(opencloth::Real until, opencloth::Vec3Array& q) const {
		if (InContactScene())
			contact_scene_.HoldAt(scene_time_ + until, q.x.data(), q.y.data(), q.z.data());
	}
	// A force-based method's held particles in a contact scene, after a
	// substep h ending 'until' seconds into the step: where they are then,
	// moving at their rate (moved all at once at the step's start, a twisted
	// ribbon's ends tore from their neighbours in the explicit methods).
	// Verlet's x_last: they were where they are, at rest relative to it.
	void HoldSubstep(opencloth::Real until, opencloth::Real h, opencloth::Vec3Array* x_last = nullptr);
	// A force-based method's self-collision, on the velocities (Bridson et
	// al. 2002, opencloth/collision_pass.h): SubstepStart() at each
	// substep's start; CollideSelf() at its end, after the obstacles and the
	// strain limit: the close pairs gathered at the step's start (BeforeStep),
	// and again every collision.regather substeps (SubstepStart(h)), are
	// stopped at the thickness by impulses. Verlet passes x_last, its
	// velocity being (x - x_last) / h.
	// A method of kAsImplicit or kAsForces with OGC's contact model has its
	// self-contacts in its step instead (#96): SubstepStart() returns them
	// (the pairs from where the particles are to where their velocities and
	// gravity take them in h; Verlet's velocities from x_last; else nullptr),
	// and CollideSelf() keeps the particles within OGC's displacement bounds
	// from the substep's start, one cut back moving at the velocity of the
	// move it is left (Verlet's x_last moved for it).
	const opencloth::OgcContactEnergy* SubstepStart(opencloth::Real h, const opencloth::Vec3Array* x_last = nullptr);
	// with them, kAsForces: every free particle's contact forces at the
	// positions and velocities now (OgcContactEnergy::AddExplicit) added to f
	void AddContactForces(const opencloth::OgcContactEnergy* e, opencloth::Real h, const opencloth::Vec3Array* v, opencloth::Vec3Array& f) const;
	int substep_count_ = 0;
	void CollideSelf(opencloth::Real h, opencloth::Vec3Array* x_last = nullptr);
	// true for the position-based methods (PBD, XPBD, SBD, VBD, PD, ESIC):
	// they call CollideStep() in each substep; the others get the collision
	// pass once a step (AfterStep)
	virtual bool PositionBased() const { return false; }
	// false for the GPU methods, which have none of it
	virtual bool CanCollide() const { return true; }
	// whether the collision pass's self-collision or CCD is on for this method
	// (the cloth; a soft body gets the obstacles only)
	bool Collides() const { return CanCollide() && !SoftBody() && (collision.self || collision.ccd); }
	// A position-based method's substep, from 'start' (the particles at its
	// start) to its end positions q, 'until' seconds after the step's start:
	// the held particles where they are then, the obstacles' contacts with
	// friction (none if the solver has its own: VBD), and, when they are on,
	// self-collision and CCD
	void CollideStep(const opencloth::Points& start, opencloth::Real until, opencloth::Real h, opencloth::Vec3Array& q,
	                 bool obstacle_friction = true);
	// Predictive contacts (#34) for the solvers that iterate (PBD, XPBD,
	// SBD): after predicting q from 'start', the held particles where they
	// are at 'until', then the obstacles' contacts and the close pairs found
	// at q; 'hook' (the solver's after_iteration) keeps them in each of its
	// iterations. Off (hook empty) when the panel's "predictive contacts" is,
	// or there is no collision pass.
	void PredictContacts(const opencloth::Points& start, opencloth::Real until, opencloth::Vec3Array& q, std::function<void()>& hook);
	// the ground for a solver's own projection: none (far below), so that the
	// collision pass's ground, with friction, is the one that acts
	static const opencloth::Ground& NoGround() {
		static const opencloth::Ground none(-opencloth::Real(1e30));
		return none;
	}
	// a force-based method's correction from the collision pass: the
	// positions moved by 'delta' over a step of dt; by default the velocities
	// change by delta / dt (Verlet moves its last positions instead)
	virtual void ApplyCorrection(const opencloth::Vec3Array& delta, opencloth::Real dt);
	const opencloth::CollisionPassStats& PassStats() const { return pass_stats_; }
	// In a contact scene the cloth is softer than the 0.1 demos'
	// (ContactScene::Soften): the springs' bending and shear, and a method's
	// own bending stiffness, scaled down; the sliders keep their values
	opencloth::SpringStiffness SceneSprings(opencloth::SpringStiffness k) const {
		if (InContactScene()) contact_scene_.Soften(k);
		return k;
	}
	// PBD's and SBD's velocity damping: the 0.1 demos' 0.98 each 1/60 s in the
	// 0.1 scene, none in a contact scene (#38). It slows every velocity, the
	// cloth's motion with an obstacle included: on the spinning sphere it took
	// 2 % of the cloth's speed a frame, more than the friction gave back, and
	// the cloth slid off (285 degrees of the sphere's 1031; XPBD, which has
	// none, 944). Their rigid-motion damping (Mueller et al.'s k_damp) stays.
	opencloth::Real SceneVelocityDamping() const { return InContactScene() ? opencloth::Real(1.0) : opencloth::Real(0.98); }
	// A method's substeps in the contact scenes: PBD's and SBD's demos take one
	// step a frame, ten in a contact scene (one step stretched them 20-55 % and
	// let them sink 2 cm into the sphere); implicit Euler two and sixteen (its
	// contacts are outside its solve: with two, the twisted ribbon's folds
	// were left to the CCD and the impact zones, which tore it). A number the
	// user chose stays until the scene changes.
	void SceneSubsteps(int& substeps, bool& in_scene, int scene = 10, int plain = 1) const {
		if (InContactScene() != in_scene) substeps = InContactScene() ? scene : plain;
		in_scene = InContactScene();
	}
	template <typename T> T SceneBending(T k) const { return InContactScene() ? T(k * contact_scene_.bend_scale) : k; }
	template <typename T> T SceneShear(T k) const { return InContactScene() ? T(k * contact_scene_.shear_scale) : k; }
	// the same for Verlet, whose velocity over a step of h is x - x_last
	void CollideSceneVerlet(opencloth::Vec3Array& x_last, opencloth::Real until, opencloth::Real h) {
		HoldSubstep(until, h, &x_last);
		opencloth::ParticleData& p = cloth_.particles;
		const opencloth::Points x{ p.x.data(), p.y.data(), p.z.data() };
		for (const opencloth::Contact& c : SceneContacts(x)) {
			opencloth::ApplyContactPosition(c, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data());
			opencloth::ApplyContactVerlet(c, x, x_last.x.data(), x_last.y.data(), x_last.z.data(), p.inv_mass.data(), h);
		}
	}

	opencloth::Cloth cloth_;
	opencloth::Ellipsoid ellipsoid_;
	opencloth::Ground ground_;
	std::vector<opencloth::Contact> contacts_;		// SceneContacts()
	opencloth::ContactScene contact_scene_;		// in a contact scene
	opencloth::Real scene_time_ = 0;			// the step's start in the scene (s)

private:
	opencloth::CollisionPass pass_;
	bool pass_ready_ = false;			// built for this cloth (not for a soft body, nor the GPU methods)
	bool self_in_solver_ = false;		// the self-contacts are the solver's (SelfContactEnergy)
	opencloth::OgcContactEnergy self_energy_;
	std::vector<opencloth::Real> self_bounds_;
	std::vector<opencloth::Vec3> self_dx_;		// SelfContactConstraints' corrections
	opencloth::CollisionPassStats pass_stats_;
	double pass_ms_ = 0;				// the collision pass, per step
	opencloth::Vec3Array frame_start_, corrected_, delta_;		// AfterStep()
	bool velocity_self_ = false;		// a force-based method's self-collision is on the velocities this step
	opencloth::Vec3Array ahead_, sub_start_, verlet_v_;		// BeforeStep(), SubstepStart(), CollideSelf()
	void InitCollisionPass();
	void RunPass(const opencloth::Points& start, opencloth::Vec3Array& q, opencloth::Real h, bool obstacle_friction);
	void DrawCollisionUI();
	void DrawBvh(Renderer& renderer);
	void DrawCollisionDebug(Renderer& renderer);
	// OGC's views (collision.show_ogc_contacts, show_ogc_bounds), for any
	// method: found by the CPU's code at Current()'s positions
	void DrawOgcViews(Renderer& renderer);
	opencloth::SelfCollision ogc_view_;
	opencloth::OgcContactEnergy ogc_view_energy_;
	std::vector<opencloth::Contact> ogc_view_contacts_;
	std::vector<int> ogc_view_kinds_;
	std::vector<opencloth::Real> ogc_view_bounds_;
	std::size_t ogc_view_particles_ = 0;
	void KeepCollisionDebug();		// after a pass: what the debug drawing shows
	std::vector<int> shown_zones_;
	opencloth::UntangleDebug shown_untangle_;
	int zones_hold_ = 0, untangle_hold_ = 0;		// frames left to show them
	std::vector<float> debug_points_;
	float spacing_ = 0.2f;
	bool entered_contact_scene_ = false;
	int last_setup_ = -1;				// the scene this method last built
	static bool view_pending_;			// the scene changed: TakeView() moves the camera
	opencloth::Real next_time_ = 0;
	glm::mat4 ellipsoid_matrix_ = glm::mat4(1.0f);
	std::vector<float> shape_xyz_, shape_normals_;		// the still shape, drawn
	std::vector<std::uint32_t> shape_indices_;
	void DrawShape(Renderer& renderer, const opencloth::TriangleMesh& m, bool flat);
	void DrawCloth(Renderer& renderer);
	bool DrawDemoSceneUI();
	int drag_ = -1;						// particle being dragged
	opencloth::Real drag_depth_ = 0;				// its distance from the camera along the ray
	opencloth::Vec3 drag_target_;

	// drawing
	std::vector<float> xyz_, normals_, lines_, line_colors_;
	std::vector<std::uint32_t> surface_edges_;		// a soft body's: its surface's edges only
	opencloth::Gusts gusts_;
	opencloth::Vec3 air_ = opencloth::Vec3(0, 0, 0);	// the air's velocity this step
	opencloth::Vec3Array wind_f_;
	opencloth::Wind WindParams() const;
};
