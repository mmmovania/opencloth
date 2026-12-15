# OpenCloth

I made this project during my PhD study from Nanyang Technological University in 2011. After more than a decade, I am doing a revisit to it. I have already started addressing the issues with the existing code and trying to add in more recent and current state-of-the-art methods. So methods like XPBD, VBD are also on my roadmap. The other plan is to package it more as an opensource cloth simulation library which could be used as a middleware. 

# Introduction

Introducing an OpenGL based cloth simulation code base. We implement all of the existing cloth simulation algorithms in as simplistic an approach as possible so that learners may know exactly what is needed to get a cloth simulation system up and running in OpenGL with a minimum of fuss. OpenCloth project has been initiated with a view that it may help beginners and researchers alike to implement the basic algorithms for cloth simulation using OpenGL API. It is not intended as another library that you can plugin into your game engine directly. Rather, you can learn from it and then implement a technique or two in you own game/physics engine. With a little bit of effort, it should be straight forward to implement the discussed algorithms on other platforms and Graphics API. Focus is on how to handle the bare minimum required to implement the techniques. Rather than wrapping code into classes, we implement the whole code in a single source file.

# Publications using OpenCloth

M. Vo, S. G. Narasimhan, and Y. Sheikh, <a target="_blank"
href="http://ieeexplore.ieee.org/xpl/articleDetails.jsp?arnumber=7121014&filter%3DAND%28p_IS_Number%3A4359286%29">Texture Illumination Separation for Single-shot Structured Light Reconstruction</a> in
 IEEE Transactions on Pattern Analysis and Machine Intelligence (IEEE PAMI), Vol(PP), No(99), June 2015.

M. Vo, S. G. Narasimhan, and Y. Sheikh, <a target="_blank" href="https://www.cs.cmu.edu/~ILIM/projects/IL/TextIllumSep/papers/CCD14.pdf">Separating Texture and Illumination for Single-Shot Structured Light Reconstruction</a> in The IEEE Conference on Computer Vision and Pattern Recognition (CVPR) Workshops, June 2014.

Hanwen, Li and Yi Wan, <a href="http://ieeexplore.ieee.org/xpl/login.jsp?tp=&arnumber=6221705&url=http%3A%2F%2Fieeexplore.ieee.org%2Fxpls%2Fabs_all.jsp%3Farnumber%3D6221705">An object-oriented system for dynamics-based 3D cloth simulation</a> in the IEEE International Conference on Information Science and Technology (ICIST), 23-25 March 2012.

Stephen Spinks, <a href="http://www.stephenspinks.com/project.html">Mass Spring Particle Systems</a> Bachelor of Science (Hons.) Final Year Report, University of Glamorgan, May 2012.
 
# Tell us if OpenCloth has helped you in your research

If this project has helped you with your research or project, please let me know. I would like to know more about how the project helped.

# Details

Currently. this project contains complete implementations of (in alphabetical order)
  * Co-Rotated Linear FEM
  * Explicit Euler integration
  * Explicit Euler integration with texture mapping and lighting
  * Explicit Euler integration with wind
  * Implicit Explicit (IMEX) method 
  * Implicit Euler integration (Baraff & Witkin's model)
  * Meshless FEM
  * Position based dynamics
  * Position based dynamics with self-collision (spatial hashing)
  * Position based dynamics with self-collision using continuous collision detection (hanging cloth, ribbon around a turning cylinder, cloth on a rotating sphere and falling ribbon scenes)
  * Semi-Implicit integration (Symplectic Euler)
  * Verlet integration
  * Verlet integration on CUDA, GLSL (using GPGPU technique) and OpenCL
  * WebGL port of the mass-spring cloth (semi-implicit Euler) using three.js r187 ES modules: standalone_demos/OpenCloth_WebGL/cloth.js is the simulation, app.js the scene and mouse dragging

# What's new in this release

All demos were reviewed and corrected, and they now share one consistent setup:

* **Real units.** Gravity is -9.81 m/s², the cloth's mass comes from its fabric weight in gsm (`FABRIC_GSM`, 200 g/m² by default: medium cotton), spread over the particles by the area each one covers, and spring stiffness is in N/m, so the parameters can be compared between demos and with the literature.
* **Fixed time stepping.** Every demo advances in fixed 1/60 s steps, independent of the frame rate, and catches up by at most 5 steps after a slow frame. Explicit integrators split each step into substeps so they stay stable at real stiffness values.
* **Strain limiting.** Provot's dynamic inverse limits how far the springs can stretch. The velocity-based integrators correct positions and velocities; Verlet corrects positions only. The GPU Verlet demos run it as extra GLSL, CUDA and OpenCL passes.
* **Per-method fixes**
  * Explicit Euler, midpoint, RK4, semi-implicit (symplectic) Euler, Verlet: correct force and damping terms, and gravity applied as a force (m·g).
  * Implicit Euler (Baraff & Witkin): sparse system solved matrix-free with conjugate gradients.
  * IMEX (Desbrun et al.): filtered implicit step with the angular momentum correction.
  * Position based dynamics: corrected triangle bending constraint, including the folded case.
  * Co-rotated linear FEM: corrected stiffness warping and plasticity.
  * Meshless FEM: corrected integration and retuned material parameters.
  * Wind and WebGL demos: gravity and wind scaled correctly by mass.
* **GPU Verlet demos (GLSL, and CUDA/OpenCL/GLSL/CPU)** share one set of constants between all backends, collide with the same ellipsoid, and support dragging points in every mode.
* **64-bit build.** All projects build as x64 with Visual Studio 2019 or later, and the executables are written straight to `bin`.
* 
# Live WebGL Demos

* <a target="_blank" href="https://raw.githack.com/mmmovania/opencloth/master/standalone_demos/OpenCloth_WebGL/WebGLOpenCloth.html">Live WebGL Demo 1</a>
* <a target="_blank" href="http://raw.githack.com/mmmovania/opencloth/master/standalone_demos/OpenCloth_WebGL/WebGLOpenClothTextured.html">Live WebGL Demo 2</a>

# Demo Videos

This section will add more recent videos that reflect the recent contents of OpenCloth.

TODO

# Quick start

Download or clone the repository. The 64-bit Windows executables are in the `bin` folder, together with the required DLLs (freeglut.dll, glew32.dll), the GLSL shaders and the OpenCL kernel. Double click any exe.

# Building from source

## Visual Studio (Windows)

1. Open `opencloth\opencloth.sln` in Visual Studio 2019 or later.
2. Select **Release | x64** and build the solution.
3. Every demo is written to `bin`. The build also copies the 64-bit DLLs, the `shaders` folder and `verlet_kernel.cl` there, so each exe runs straight away, from Visual Studio (F5) or by double clicking.

Debug | x64 builds also go to `bin`, with a `_d` suffix, so they don't overwrite the Release builds. The CUDA demo (OpenCloth_Verlet_CUDA_GLSL_OPENCL_CPU) needs the CUDA 11.8 toolkit and an NVIDIA GPU. The CUDA runtime is linked statically, so running it needs only the NVIDIA driver.

## CMake (Windows, Linux, macOS)

```
cmake -S . -B build
cmake --build build --config Release
```

The demos, their shaders and (on Windows) the DLLs are written to `build/bin` (`build/bin/Release` with Visual Studio). Run them from that folder. CMake uses local copies of the libraries when it finds them: the prebuilt freeglut and GLEW in `dep` on Windows, the system packages on Linux (`sudo apt install build-essential cmake freeglut3-dev libglew-dev`) or Homebrew on macOS (`brew install cmake freeglut glew`, untested), and the GLM in `dep/glm`. Any library it does not find is downloaded from GitHub with git (git must be installed) and built as a static library: freeglut 3.6.0, GLEW 2.2.0 and GLM 0.9.5.4. Building freeglut on Linux needs the X11 development headers (`libx11-dev libxext-dev`). `-DOPENCLOTH_DOWNLOAD_DEPS=OFF` turns the downloads off, `-DOPENCLOTH_FORCE_DOWNLOAD=ON` downloads all three even when local copies exist. The CUDA demo is built only when the CUDA toolkit and OpenCL are found. See the [Building and Running](https://github.com/mmmovania/opencloth/wiki/Building-and-Running) wiki page for details.

## Core library

`core/` holds `opencloth_core`, the cloth data shared by the demos with no OpenGL: particle data as a structure of arrays, edges, triangles, bending triples, pinned particles and a rectangular-grid generator, plus picking, the mouse spring, the ground and ellipsoid colliders and fixed time stepping. CMake builds it with the demos, and `ctest --test-dir build` runs its tests. It also builds on its own with `cmake -S core -B build-core`. All demos keep their particles in it. See [core/README.md](core/README.md).

# Controls

* **Left mouse drag:** rotate the camera
* **Middle mouse drag:** zoom
* **Left click on a point and drag:** pulls that point towards the mouse with a damped spring, shown as a cyan line (all demos except the position based dynamics ones, which move the point directly; pinned points are always moved directly)
* **Space** (GPU Verlet demos): switch mode. The GLSL GPGPU demo switches between CPU and GPU; the CUDA demo cycles CPU, CPU optimized, GLSL, CUDA and OpenCL.
* **Space** (Co-rotated FEM): toggle stiffness warping
* **W** (Wind): toggle wind
* **M** (Texture mapped): toggle drawing the points
* **PBD self-collision:** R releases the pinned corners so the cloth falls onto the ellipsoid and folds, C toggles self-collision, W toggles wireframe, Space resets the cloth
* **PBD self-collision with CCD:** 1 hanging cloth scene (R releases it), 2 ribbon twisted around a cylinder, 3 cloth on a rotating sphere, 4 long falling ribbon, C toggles self-collision, D cycles the broad-phase debug view (hash grid cells, particle boxes, candidate pairs), W toggles wireframe, Space resets the scene
* **Meshless FEM:** A / D select a particle, F show forces, J show Jacobians, X / S / E choose what is visualised, `,` / `.` decrease or increase Young's modulus, `[` / `]` decrease or increase Poisson's ratio
