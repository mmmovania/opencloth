// Last modified: 31 December 2026
// app/methods/methods.h: the methods the app hosts. Adding a method: write a
// class that implements Method (cloth methods derive from ClothMethod), add a
// Make function here and a line in MakeMethods() in main.cpp.
#pragma once

#include "../method.h"
#include <memory>

std::unique_ptr<Method> MakeExplicitEuler();
std::unique_ptr<Method> MakeSemiImplicitEuler();
std::unique_ptr<Method> MakeVerlet();
std::unique_ptr<Method> MakeImplicitEuler();
std::unique_ptr<Method> MakeImex();
std::unique_ptr<Method> MakeCorotatedFem();
std::unique_ptr<Method> MakeMeshlessFem();	// after Mueller et al., SCA 2004 (#58)
std::unique_ptr<Method> MakePbd();
std::unique_ptr<Method> MakeXpbd();		// XPBD, Macklin et al. 2016 (#31)
std::unique_ptr<Method> MakeSbd();		// strain based dynamics, Mueller et al. 2014 (#61)
std::unique_ptr<Method> MakeVbd();		// vertex block descent, Chen et al. 2024 (#32)
std::unique_ptr<Method> MakeAvbd();		// augmented vertex block descent, Giles et al. 2025 (#62)
std::unique_ptr<Method> MakePd();		// projective dynamics, Liu et al. 2013, Bouaziz et al. 2014 (#33)
std::unique_ptr<Method> MakeEsic();		// inextensible cloth by fast projection, Goldenthal et al. 2007
std::unique_ptr<Method> MakeIpc();		// incremental potential contact, Li et al. 2020 (#66)
std::unique_ptr<Method> MakeMeshlessCloth();	// a meshless Kirchhoff-Love shell, Yuan et al. 2009 (#90)
std::unique_ptr<Method> MakeGpuPbd();		// GPU PBD (GLSL), after Green, GDC 2003
std::unique_ptr<Method> MakeGpuMassSpring();	// GPU Mass Spring Verlet (GLSL), the 0.1 demo Verlet_GLSL(GPGPU)
std::unique_ptr<Method> MakeGpuImplicit();	// GPU Implicit Euler (GLSL), after Rodriguez-Navarro and Susin, VRIPHYS 2006
std::unique_ptr<Method> MakeGpuExplicitEuler();		// GPU Explicit Euler (GLSL), the 0.1 demo ExplicitEuler on the GPU (#77)
std::unique_ptr<Method> MakeGpuSemiImplicitEuler();	// GPU Semi-implicit Euler (GLSL), the 0.1 demo SemiImplicit on the GPU (#77)
std::unique_ptr<Method> MakeGpuMidpoint();			// GPU Midpoint (GLSL), the 0.1 demo ExplicitEuler's midpoint on the GPU (#77)
std::unique_ptr<Method> MakeGpuRK4();				// GPU RK4 (GLSL), the 0.1 demo ExplicitEuler's RK4 on the GPU (#77)
std::unique_ptr<Method> MakeGpuImex();				// GPU IMEX (GLSL), the 0.1 demo IMEX on the GPU (#77)
std::unique_ptr<Method> MakeGpuXpbd();				// GPU XPBD (GLSL), XPBD on the grid's springs (#78)
std::unique_ptr<Method> MakeGpuSbd();				// GPU SBD (GLSL), SBD on the grid's triangles (#78)
std::unique_ptr<Method> MakeGpuPd();				// GPU PD (GLSL), projective dynamics, Chebyshev Jacobi (#80)
std::unique_ptr<Method> MakeGpuVbd();				// GPU VBD (GLSL), vertex block descent in five colours (#79)
std::unique_ptr<Method> MakeGpuAvbd();				// GPU AVBD (GLSL), augmented VBD, its state in textures (#79)
std::unique_ptr<Method> MakeGpuCorotatedFem();		// GPU Corotated FEM (GLSL), corotated membranes on GPU implicit Euler (#52)
std::unique_ptr<Method> MakeGpuEsic();
// the GPU passes' times for the Statistics window (gpu_cloth::GpuProfiler): on or off, and the frame's into opencloth::profile
void GpuProfileEnable(bool on);
void GpuProfileFrameEnd();
// #98: the GPU methods print each stage's numbers for n substeps from the scene time from_time on (--debug-steps n, --debug-at s; GPU IMEX)
void GpuDebugSteps(int n, float from_time);		// GPU ESIC (GLSL), inextensible cloth by fast projection on GPU implicit Euler (#99)
std::unique_ptr<Method> MakeGpuMeshlessFem();		// GPU Meshless FEM (GLSL), phyxels with index lists (#81)
std::unique_ptr<Method> MakeGpuMeshlessCloth();		// GPU Meshless Cloth (GLSL), the meshless shell's cells with index lists (#90)

// the GPU methods' shaders compiled ahead (gpu_verlet_method.cpp, demos/common/gpu_precompile.h):
void StartGpuPrecompile();						// every pass's program linked, on the driver's threads where it has them
int StepGpuPrecompile(double budget_ms);		// a frame's share kept as program binaries; the programs left
void WarmUpGpuPrograms();						// the programs made since the last call drawn once (compiled now)
