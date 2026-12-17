// Last modified: 17 December 2026
// opencloth/wind.h: wind (#59), an aerodynamic force on every triangle, for
// every method.
//
// The 0.1 demo OpenCloth_ExplicitEuler_Wind added the wind to gravity, as an
// acceleration of every particle, and let it wander by a random walk. That
// pushes a sheet edge-on as hard as face-on. Here the force depends on how
// each triangle meets the air. With the air's velocity w, a triangle's
// velocity v (the mean of its corners'), its area A and unit normal n, the
// relative velocity u = w - v splits into u_n = (u . n) n across the triangle
// and u_t = u - u_n along it, and
//
//   f = 1/2 rho_air A (C_n |u_n| u_n + C_t |u_t| u_t)
//
// a pressure drag across the triangle (C_n about 1 for a flat plate) and a
// small skin friction along it, a third on each corner. Drag on each
// triangle from its normal and the relative air velocity is the model of
// Meyer, Debunne, Desbrun and Barr, "Interactive Animation of Cloth-like
// Objects in Virtual Reality" (J. of Visualization and Computer Animation
// 2001), and of the triangle-based model in Keckeisen, Kimmerle, Thomaszewski
// and Wacker, "Modelling Effects of Wind Fields in Cloth Animations" (WSCG
// 2004); the quadratic law is the flat plate's. It is the same from either side, so it needs no
// orientation. With still air (w = 0) it is air drag: a falling sheet
// reaches the terminal speed sqrt(2 m g / (rho_air C_n A)).
//
// Gusts: the air's velocity is w = the mean wind plus an offset that follows
// an Ornstein-Uhlenbeck process, a random walk pulled back to zero with the
// time constant gust_time, whose spread settles at gust_strength (m/s, rms;
// half that vertically). Its random numbers come from a seeded xorshift
// generator, so a run can be repeated.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/vec3.h"

#include <cstdint>
#include <vector>

namespace opencloth {

struct Wind {
	Vec3 velocity = Vec3(0, 0, 0);		// the mean wind (m/s)
	Real air_density = Real(1.2);		// kg/m^3
	Real normal_drag = Real(1.0);		// C_n, across a triangle
	Real tangential_drag = Real(0.02);	// C_t, along it
	Real gust_strength = Real(0.0);		// m/s rms of the gusts; 0: steady
	Real gust_time = Real(1.0);			// s, how long a gust lasts
};

// Adds the wind's force on the triangles (three indices each) to f (one
// entry per particle, sized by the caller), with the air moving at
// air_velocity. v: the particles' velocities (for Verlet, VerletVelocities),
// or null for p's own. Fixed particles (inverse mass 0) get none.
void AddWindForces(const std::vector<std::uint32_t>& triangles, const ParticleData& p, const Vec3Array* v,
                   const Vec3& air_velocity, const Wind& wind, Vec3Array& f);

// The same into f, resized to the particles and zeroed first.
void ComputeWindForces(const std::vector<std::uint32_t>& triangles, const ParticleData& p, const Vec3Array* v,
                       const Vec3& air_velocity, const Wind& wind, Vec3Array& f);

// The gusts: Advance() moves the offset on by dt and returns the air's
// velocity, wind.velocity + Offset().
class Gusts {
public:
	explicit Gusts(std::uint32_t seed = 1) { Reset(seed); }
	void Reset(std::uint32_t seed = 1);
	Vec3 Advance(const Wind& wind, Real dt);
	const Vec3& Offset() const { return offset_; }

private:
	Vec3 offset_ = Vec3(0, 0, 0);
	std::uint32_t state_ = 1;
	Real Normal();		// about normally distributed, mean 0, variance 1
};

}	// namespace opencloth
