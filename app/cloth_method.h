// Last modified: 16 December 2026
// app/cloth_method.h: what the cloth methods share: the scene of the 0.1
// demos (a cloth held at two corners above an ellipsoid and the ground),
// drawing it, and picking and dragging particles. Each method adds its solver:
// InitSolver(), Step() and DrawSolverUI().
#pragma once

#include "method.h"

#include "opencloth/cloth.h"
#include "opencloth/colliders.h"
#include "opencloth/vec3.h"

#include <glm/glm.hpp>
#include <vector>

class ClothMethod : public Method {
public:
	// the scene, shared by all methods so they can be compared
	struct Scene {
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
	};
	static Scene scene;				// changing it resets the method

	struct Display {
		bool solid = true;			// lit cloth surface
		bool wireframe = true;		// the springs / constraints' edges
		bool points = false;		// the particles
	};
	static Display display;

	void Init() override;
	void Render(Renderer& renderer, const Camera& camera) override;
	void DrawUI() override;
	bool OnMouse(const MouseEvent& event) override;
	int NumParticles() const override { return (int)cloth_.particles.size(); }

protected:
	virtual void InitSolver() = 0;
	virtual void DrawSolverUI() = 0;
	// a method can colour the springs: from the positions xyz (x, y, z per
	// particle) it fills the springs' ends as pairs of points (x, y, z) and a
	// colour (r, g, b) for each end, and returns true. The surface is then drawn
	// grey and the springs in their colours, instead of the edges.
	virtual bool ColorSprings(const std::vector<float>& /*xyz*/, std::vector<float>& /*line_xyz*/,
	                          std::vector<float>& /*line_rgb*/) { return false; }
	// moves a pinned particle that is being dragged (it follows the mouse
	// directly); Verlet also moves its previous position
	virtual void MovePinned(int i, const opencloth::Vec3& p);

	// the particle the mouse pulls (a free particle being dragged), or -1, and
	// the mouse position in the world
	int MouseIndex() const { return (drag_ != -1 && cloth_.particles.inv_mass[drag_] > 0) ? drag_ : -1; }
	const opencloth::Vec3& MouseTarget() const { return drag_target_; }
	// the particle being dragged, free or pinned, or -1
	int DragIndex() const { return drag_; }

	// a method can draw its cloth itself (the GPU method, from its textures):
	// it returns true, and Render() draws only the ground and the ellipsoid
	virtual bool RenderCloth(Renderer& /*renderer*/, const Camera& /*camera*/) { return false; }

	// the ground and, if the scene has it, the ellipsoid, on positions x, y, z;
	// on_hit(i) for each particle pushed out of the ellipsoid
	template <class OnHit>
	void CollideScene(opencloth::Real* x, opencloth::Real* y, opencloth::Real* z, OnHit on_hit) const {
		const std::size_t n = cloth_.particles.size();
		opencloth::CollideGround(ground_, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {});
		if (scene.ellipsoid) {
			opencloth::Ellipsoid e = ellipsoid_;
			e.radius = 1.0f + scene.margin;
			opencloth::CollideEllipsoid(e, x, y, z, n, on_hit);
		}
	}

	// the velocity of particle i after it hit the ellipsoid (Scene::contact)
	void Contact(std::size_t i) {
		opencloth::ParticleData& p = cloth_.particles;
		if (scene.contact == 1) {
			p.set_velocity(i, 0, 0, 0);
			return;
		}
		const opencloth::Vec3 n = ellipsoid_.Normal(opencloth::Vec3(p.x[i], p.y[i], p.z[i]));
		const opencloth::Vec3 v = opencloth::ContactVelocity(opencloth::Vec3(p.vx[i], p.vy[i], p.vz[i]), n, scene.friction);
		p.set_velocity(i, v.x, v.y, v.z);
	}
	// the same for Verlet, whose velocity is x - x_last
	void ContactVerlet(std::size_t i, opencloth::Vec3Array& x_last) {
		const opencloth::ParticleData& p = cloth_.particles;
		const opencloth::Vec3 x(p.x[i], p.y[i], p.z[i]);
		if (scene.contact == 1) {
			x_last.set(i, x.x, x.y, x.z);
			return;
		}
		const opencloth::Vec3 last(x_last.x[i], x_last.y[i], x_last.z[i]);
		const opencloth::Vec3 v = opencloth::ContactVelocity(x - last, ellipsoid_.Normal(x), scene.friction);
		x_last.set(i, x.x - v.x, x.y - v.y, x.z - v.z);
	}

	opencloth::Cloth cloth_;
	opencloth::Ellipsoid ellipsoid_;
	opencloth::Ground ground_;

private:
	glm::mat4 ellipsoid_matrix_ = glm::mat4(1.0f);
	int drag_ = -1;						// particle being dragged
	opencloth::Real drag_depth_ = 0;				// its distance from the camera along the ray
	opencloth::Vec3 drag_target_;

	// drawing
	std::vector<float> xyz_, normals_, lines_, line_colors_;
};
