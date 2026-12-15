// Last modified: 15 December 2026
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
	// moves a pinned particle that is being dragged (it follows the mouse
	// directly); Verlet also moves its previous position
	virtual void MovePinned(int i, const opencloth::Vec3& p);

	// the particle the mouse pulls (a free particle being dragged), or -1, and
	// the mouse position in the world
	int MouseIndex() const { return (drag_ != -1 && cloth_.particles.inv_mass[drag_] > 0) ? drag_ : -1; }
	const opencloth::Vec3& MouseTarget() const { return drag_target_; }

	// the ground and, if the scene has it, the ellipsoid, on positions x, y, z;
	// on_hit(i) for each particle pushed out of the ellipsoid
	template <class OnHit>
	void CollideScene(float* x, float* y, float* z, OnHit on_hit) const {
		const std::size_t n = cloth_.particles.size();
		opencloth::CollideGround(ground_, x, y, z, nullptr, nullptr, nullptr, n, [](std::size_t) {});
		if (scene.ellipsoid)
			opencloth::CollideEllipsoid(ellipsoid_, x, y, z, n, on_hit);
	}

	opencloth::Cloth cloth_;
	opencloth::Ellipsoid ellipsoid_;
	opencloth::Ground ground_;

private:
	glm::mat4 ellipsoid_matrix_ = glm::mat4(1.0f);
	int drag_ = -1;						// particle being dragged
	float drag_depth_ = 0;				// its distance from the camera along the ray
	opencloth::Vec3 drag_target_;

	// drawing
	std::vector<float> xyz_, normals_, lines_;
};
