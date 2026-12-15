// Last modified: 15 December 2026
// cloth_params.h
// The simulation constants, set once in main.cpp and handed to every backend
// (the CPU code, the GLSL shader as uniforms, the CUDA kernel as an argument
// and the OpenCL kernel as arguments), so they can no longer drift apart.
#pragma once

struct ClothParams {
	float ksStruct, kdStruct;	// structural springs: stiffness (N/m), damping
	float ksShear,  kdShear;	// shear springs
	float ksBend,   kdBend;		// bend springs
	float gx, gy, gz;			// gravity, an acceleration (m/s^2)
	float damp;					// air drag per kg (1/s)
	float mass;					// mass of an interior particle (kg); edges half, corners a quarter
	float dt;					// one substep (s)
	float ellipsoid[16];		// ellipsoid transform (column major, as glm stores it)
	float invEllipsoid[16];		// its inverse
	float mouse[4];				// mouse spring: mouse position, index of the dragged particle (-1: none)
	float mouseSpring[4];		// mouse spring: stiffness, damping, force limit, unused
};
