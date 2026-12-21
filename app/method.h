// Last modified: 21 December 2026
// app/method.h: the interface every simulation method of the OpenCloth app
// implements. The app owns the window, the camera, the user interface frame,
// time stepping and timing; a method owns its simulation and draws it.
//
//   Init()     builds the scene and the solver (also on Reset)
//   BeforeStep(dt)  moves what the scene animates (held edges) to the step's start
//   Step(dt)   advances the simulation by one fixed step dt (s)
//   AfterStep(dt)   the collision pass of a force-based cloth method, on the step's motion
//   Render()   draws the simulation with the app's renderer
//   DrawUI()   draws the method's parameter sliders (inside the app's panel)
//   OnMouse()  picking and dragging: the app passes the mouse ray
#pragma once

#include "opencloth/real.h"

#include <glm/glm.hpp>

class Renderer;
struct Camera;

// a mouse event, as a ray from the camera through the mouse position
struct MouseEvent {
	enum Type { Press, Move, Release };
	Type type;
	glm::vec3 origin;		// camera position
	glm::vec3 direction;	// unit vector
};

class Method {
public:
	virtual ~Method() {}

	virtual const char* Name() const = 0;
	// one line about the method, shown under the method selector
	virtual const char* Description() const = 0;

	virtual void Init() = 0;
	virtual void BeforeStep(opencloth::Real /*dt*/) {}
	virtual void Step(opencloth::Real dt) = 0;
	virtual void AfterStep(opencloth::Real /*dt*/) {}
	virtual void Render(Renderer& renderer, const Camera& camera) = 0;
	virtual void DrawUI() = 0;
	// windows of the method's own, besides the panel (e.g. plots of the
	// solver's state); drawn after the panel
	virtual void DrawWindows() {}
	// returns true if the method uses the event (a particle was picked on
	// Press); the app then sends Move and Release to it instead of moving the
	// camera
	virtual bool OnMouse(const MouseEvent& event) = 0;

	// for the statistics line
	virtual int NumParticles() const = 0;

	// once after the scene changed: where the camera should look from (its
	// target, distance and yaw and pitch in degrees); false otherwise
	virtual bool TakeView(glm::vec3& /*target*/, float& /*distance*/, float& /*yaw*/, float& /*pitch*/) { return false; }

	// A method that computes on the GPU returns the GPU time of its last
	// measured step (ms; 0 until one is measured), which the timing plots show
	// instead of the CPU time around Step(): for those methods Step() only
	// sends commands, and its CPU time is mostly the driver waiting for the
	// previous frame (vsync). -1: time it on the CPU.
	virtual double GpuStepMs() const { return -1.0; }

	// The largest stretch of the cloth's warp and weft (structural) edges,
	// (length - rest) / rest, for the stretch plots (#60); -1 for a method
	// whose particles are not on the CPU (the GPU methods, which would have to
	// read them back every frame)
	virtual double Stretch() const { return -1.0; }
};
