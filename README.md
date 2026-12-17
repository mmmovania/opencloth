<h1 align="center">OpenCloth</h1>

<p align="center">
  <b>Cloth simulation methods in C++ and OpenGL, from mass-spring systems to position based dynamics, written to be read.</b>
</p>

<p align="center">
  <a href="LICENSE"><img alt="License: BSD 2-Clause" src="https://img.shields.io/badge/license-BSD%202--Clause-blue.svg"></a>
  <img alt="Version 0.4" src="https://img.shields.io/badge/version-0.4-orange.svg">
  <img alt="C++14" src="https://img.shields.io/badge/C%2B%2B-14-00599C.svg">
  <img alt="OpenGL" src="https://img.shields.io/badge/OpenGL-5586A4.svg">
  <img alt="Platforms: Windows, Linux, macOS" src="https://img.shields.io/badge/platforms-Windows%20%7C%20Linux%20%7C%20macOS-lightgrey.svg">
</p>

<p align="center">
  <img width="800" alt="The OpenCloth app" src="https://github.com/user-attachments/assets/536767c6-5bb0-46f2-9c5c-154db4872714" />
</p>

<p align="center">
  <a href="https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothApp.html">Live WebGL demo</a> ·
  <a href="https://github.com/mmmovania/opencloth/wiki">Documentation</a> ·
  <a href="https://github.com/mmmovania/opencloth/wiki/Release-History">Release history</a> ·
  <a href="https://github.com/mmmovania/opencloth/wiki/Roadmap">Roadmap</a>
</p>

## About

OpenCloth implements the classic cloth simulation algorithms as simply as possible, so that students, researchers and engine developers can see exactly what it takes to get a cloth simulation running, and then re-implement a technique in their own engine, on another platform or with another graphics API.

I started OpenCloth in 2011, during my PhD at Nanyang Technological University. More than a decade later I am revisiting it: the existing methods have been reviewed and corrected, and the project is growing into an open-source cloth simulation library that can be used as middleware, with current methods such as XPBD and Vertex Block Descent on the [roadmap](https://github.com/mmmovania/opencloth/wiki/Roadmap).

*— Muhammad Mobeen Movania*

## Features

- **Twelve methods, each a standalone demo.** Every method is one readable source file with the whole simulation, from explicit Euler to continuous collision detection.
- **A core library without OpenGL.** `opencloth_core` holds the cloth data, the explicit Euler, semi-implicit Euler, Verlet, implicit Euler, IMEX, corotated FEM, meshless FEM and PBD solvers, wind, picking, colliders and fixed time stepping. It needs only a C++14 compiler and is covered by tests that check the solvers against the original demos to the last bit.
- **Collision.** One contact type for every solver, a refitted BVH and a spatial hash, continuous collision detection and a fail-safe, so the cloth never passes through itself, even in stacks, with Coulomb friction. Obstacles can be triangle meshes (OBJ) and signed distance fields. See the [Collision](https://github.com/mmmovania/opencloth/wiki/Collision) page.
- **The OpenCloth app.** One window with the core's methods: switch between them, change their parameters while they run, drag the cloth and compare their timings. It also runs in the browser: [try it live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothApp.html).
- **Small demos on the core.** `demos/` has one short program per core method, a window and the solver step and nothing else, to read and learn from.
- **Real units.** Gravity in m/s², fabric weight in g/m², stiffness in N/m and fixed 1/60 s steps, so parameters compare between methods and with the literature.
- **GPU versions.** Position-based cloth, mass-spring Verlet and implicit Euler with conjugate gradients in GLSL fragment shaders (also in WebGL), and the 0.1 Verlet in GLSL, CUDA and OpenCL.
- **Builds everywhere.** A Visual Studio solution, and CMake for Windows, Linux and macOS that downloads any missing library.

## Gallery

<table>
<tr>
<td align="center"><img width="405" alt="The OpenCloth app: PBD with self-collision, its panel and timing plots" src="docs/images/app-self-collision.jpg" /><br><sub>The OpenCloth app (C++): PBD + self-collision</sub></td>
<td align="center"><img width="405" alt="The OpenCloth app in the browser, with the BVH shown" src="docs/images/web-app.jpg" /><br><sub>The app in WebGL, the BVH shown (<a href="https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothApp.html">live</a>)</sub></td>
</tr>
</table>

Self-collision (`demos/self_collision`, and in the browser: [WebGLOpenClothSelfCollision.html](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothSelfCollision.html)): continuous collision detection keeps the cloth from ever passing through itself.

<table>
<tr>
<td align="center"><img width="270" alt="A falling ribbon coiled into a pile" src="docs/images/self-collision-ribbon-pile.jpg" /><br><sub>Falling ribbon</sub></td>
<td align="center"><img width="270" alt="Cloth wound round a spinning sphere" src="docs/images/self-collision-spinning-sphere.jpg" /><br><sub>Cloth on a spinning sphere</sub></td>
<td align="center"><img width="270" alt="Ten sheets stacked over a sphere" src="docs/images/self-collision-ten-sheets.jpg" /><br><sub>Ten sheets</sub></td>
</tr>
<tr>
<td align="center"><img width="270" alt="A small cloth resting on a sheet held at its corners" src="docs/images/self-collision-cloth-on-cloth.jpg" /><br><sub>Cloth on cloth</sub></td>
<td align="center"><img width="270" alt="A ribbon twisted from its lower end" src="docs/images/self-collision-twisting-ribbon.jpg" /><br><sub>Twisting ribbon</sub></td>
<td align="center"><img width="270" alt="A ribbon braided between two turning cylinders" src="docs/images/self-collision-two-cylinders.jpg" /><br><sub>Ribbon between two cylinders</sub></td>
</tr>
<tr>
<td align="center"><img width="270" alt="A cylinder winding up a ribbon sling" src="docs/images/self-collision-sling.jpg" /><br><sub>Cylinder winding up a sling</sub></td>
<td align="center"><img width="270" alt="PBD cloth over the ellipsoid, from demos/pbd" src="docs/images/demo-pbd.jpg" /><br><sub>Small demo on the core (PBD)</sub></td>
<td align="center"><img width="270" alt="Implicit Euler in GLSL fragment shaders" src="docs/images/gpu-implicit-euler.jpg" /><br><sub>GPU Implicit Euler (GLSL)</sub></td>
</tr>
</table>

More in the [wiki's gallery](https://github.com/mmmovania/opencloth/wiki/Gallery).

## Methods

| Method | 0.1 demo (`v0.1_demos/`) | In the core, `demos/` and the app |
|---|---|---|
| Explicit Euler, midpoint, RK4 | `OpenCloth_ExplicitEuler`, with wind: `_Wind`, textured and lit: `_TextureMapped_Lit` | ✓ |
| Wind: an aerodynamic force on every triangle (pressure drag and skin friction), with gusts | `OpenCloth_ExplicitEuler_Wind` (the wind as an acceleration of every particle) | ✓ `opencloth/wind.h`; `demos/wind`; "Wind" in both apps, for every CPU method and the soft body |
| Semi-implicit (symplectic) Euler | `OpenCloth_SemiImplicit` | ✓ `demos/semi_implicit_euler`; in both apps, with its region of stability next to explicit Euler's |
| Verlet | `OpenCloth_Verlet` | ✓ |
| Implicit Euler (Baraff & Witkin) | `OpenCloth_ImplicitEuler` | ✓ |
| Implicit-explicit, IMEX (Desbrun et al.) | `OpenCloth_IMEX` | ✓ `demos/imex`; in both apps, with the angular momentum correction as a switch |
| Position based dynamics | `OpenCloth_PositionBasedDynamics` | ✓ |
| PBD with self-collision (spatial hashing) | `OpenCloth_PBD_SelfCollision` | |
| PBD with continuous collision detection | `OpenCloth_PBD_SelfCollision_CCD` | ✓ `demos/self_collision` (`OpenCloth_Demo_self_collision`) and "PBD + self-collision" in the C++ and web apps, on the core (`web/app/collision.js` in the web app): CCD, a refitted BVH or a spatial hash; the demo's ten scenes in WebGL: `web/WebGLOpenClothSelfCollision.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothSelfCollision.html)) |
| Colliders: triangle meshes (OBJ, with paths through a triangle caught) and signed distance fields | | ✓ `opencloth/mesh_collider.h`; a table and a torus in `demos/self_collision` (scenes 9 and 0) and as the "still shape" in both apps |
| Soft bodies: tetrahedral meshes | (the bodies of the two FEM demos below) | ✓ `opencloth/tet_mesh.h`; "soft body" in both apps, a beam of tetrahedra simulated by the mass-spring methods and PBD on its edges |
| Co-rotated linear FEM | `OpenCloth_CoRotated_Linear_FEM` | ✓ `opencloth/corotated_fem.h`, for the soft body's tetrahedra (the 0.1 demo) and the cloth's triangles (Etzmuss et al. 2003); `demos/corotated_fem`; "Corotated FEM" in both apps |
| Meshless FEM | `OpenCloth_MeshlessFEM` | ✓ `opencloth/meshless_fem.h` (Müller et al. 2004): the 0.1 demo's block of 250 phyxels, within 4 µm of the demo with its neighbour lists; `demos/meshless_fem`; "Meshless FEM" in both apps, for the soft body |
| Verlet on the GPU: GLSL, CUDA, OpenCL | `OpenCloth_Verlet_GLSL(GPGPU)`, `OpenCloth_Verlet_CUDA_GLSL_OPENCL_CPU` | |
| GPU PBD: position-based Verlet in GLSL fragment shaders (Green, GDC 2003, after Jakobsen, GDC 2001) | | ✓ `demos/pbd_glsl` (`OpenCloth_PBD_GLSL(GPGPU)`); in WebGL: `web/WebGLOpenClothGPU.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPU.html)); in both apps |
| GPU Mass Spring Verlet: mass-spring forces and position Verlet in GLSL fragment shaders (after `OpenCloth_Verlet_GLSL(GPGPU)`) | | ✓ `demos/spring_verlet_glsl` (`OpenCloth_MassSpring_Verlet_GLSL(GPGPU)`); in WebGL: `web/WebGLOpenClothGPUMassSpring.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUMassSpring.html)); in both apps |
| Mass-spring in WebGL (three.js) | `web/WebGLOpenCloth.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenCloth.html), [textured](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothTextured.html)) | |
| GPU Implicit Euler: backward Euler and conjugate gradients in GLSL fragment shaders (Rodriguez-Navarro and Susin, VRIPHYS 2006), with Baraff and Witkin's springs | | ✓ `demos/implicit_glsl` (`OpenCloth_ImplicitEuler_GLSL(GPGPU)`); in WebGL: `web/WebGLOpenClothGPUImplicit.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUImplicit.html)); in both apps |
| The OpenCloth app in WebGL: the core methods (with PBD + self-collision) and the three GPU methods | `web/WebGLOpenClothApp.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothApp.html)) | ✓ |

The wiki explains each method, with the equations and the code: see the [documentation](https://github.com/mmmovania/opencloth/wiki).

## Quick start

**In the browser:** open the [OpenCloth app in WebGL](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothApp.html). Nothing to install.

**Windows, prebuilt:** clone or download the repository and run any executable in `bin/`. The DLLs, shaders and OpenCL kernel it needs are next to it. Start with `OpenCloth_App.exe`.

**Any platform, from source:**

```sh
git clone https://github.com/mmmovania/opencloth.git
cd opencloth
cmake -S . -B build
cmake --build build --config Release
./build/bin/OpenCloth_App          # build/bin/Release/ with Visual Studio
```

## Building

### Visual Studio (Windows)

There are two solutions in `visual_studio_project\`, for Visual Studio 2019 or later:

- `opencloth.sln`: the OpenCloth app and the demos in `demos\`. The core, GLFW and Dear ImGui are built once as static libraries (the projects in the solution's `libraries` folder) and linked into each program.
- `opencloth_v0.1.sln`: the 0.1 demos.

Open one, select **Release | x64** and build the solution. Every program is written to `bin\`, with the DLLs, shaders and kernel it needs, so it runs straight away from Visual Studio or by double clicking. Debug builds get a `_d` suffix.

The CUDA demo (in the 0.1 solution) needs a CUDA toolkit with its Visual Studio integration (the project uses the newest one it finds) and an NVIDIA GPU. Without CUDA the solution still loads and everything else builds.

### CMake (Windows, Linux, macOS)

CMake uses the libraries it finds: the prebuilt freeglut and GLEW in `dep/` on Windows, system packages on Linux, Homebrew on macOS, and GLM, GLFW, Dear ImGui and ImPlot from `dep/`. Anything missing is downloaded from GitHub and built statically.

```sh
# Ubuntu / Debian
sudo apt install build-essential cmake git freeglut3-dev libglew-dev \
                 libx11-dev libxrandr-dev libxinerama-dev libxcursor-dev libxi-dev
# macOS (untested)
brew install cmake freeglut glew
```

| Option | Default | |
|---|---|---|
| `OPENCLOTH_APP` | `ON` | Build the OpenCloth app |
| `OPENCLOTH_DEMOS` | `ON` | Build the demos in `demos/` |
| `OPENCLOTH_BUILD_TESTS` | `ON` | Build the core's tests (`ctest --test-dir build`) |
| `OPENCLOTH_DOUBLE` | `ON` | The core computes in double precision (`OFF`: float). The 0.1 demos always use the core in float |
| `OPENCLOTH_CUDA` | `ON` | Build the CUDA demo when CUDA and OpenCL are found |
| `OPENCLOTH_DOWNLOAD_DEPS` | `ON` | Download libraries that are not found |
| `OPENCLOTH_FORCE_DOWNLOAD` | `OFF` | Download freeglut, GLEW and GLM even when local copies exist |

More in the wiki's [Building and Running](https://github.com/mmmovania/opencloth/wiki/Building-and-Running).

### Running the tests

The tests run without a window: the core's data structures, every solver against the 0.1 demos, and every method checked for NaNs, bounded energy and settling. They need only CMake and a C++ compiler (on Windows, use a *Developer Command Prompt for VS*):

```sh
cmake -S core -B build-core
cmake --build build-core --config Release
ctest --test-dir build-core -C Release --output-on-failure
```

`build-core/Release/test_stability` (`build-core/test_stability` with single-configuration generators) prints a table of each method's energy, settling and self-intersections (the edges through a triangle at the worst step; only the methods with self-collision must have none). `bench_broad_phase` (built with the tests, not run by ctest) times the two broad phases of self-collision; see [core/README.md](core/README.md#which-broad-phase). `sh tools/check.sh` (Git Bash on Windows) runs all the tests in one go; see [Contributing](#contributing) to have git run it before every commit.

### Testing the web app

**Automated tests.** The web app's methods have the same stability test, and its collision code (`web/app/collision.js`) the same checks as the core's contact, broad phase and CCD tests. Run them with [Node.js](https://nodejs.org) 18 or later (about two minutes, nothing else to install); the first should end with `0 failed`, the second with `all checks passed`:

```sh
node web/app/test_collision.mjs
node web/app/test_stability.mjs
```

**In the browser, before pushing.** Browsers do not load the page's JavaScript modules from a file opened from disk, so serve the folder locally, with Python or Node.js:

```sh
cd web
python -m http.server 8000        # or: npx serve -l 8000
```

Then open <http://localhost:8000/WebGLOpenClothApp.html> (the other WebGL demos are in the same folder, e.g. `WebGLOpenCloth.html`, `WebGLOpenClothGPU.html` and `WebGLOpenClothSelfCollision.html`), and stop the server with Ctrl+C. three.js still comes from the CDN, so an internet connection is needed.

**The GPU methods against their CPU versions.** In the browser's console (F12) on that page, `openclothApp.checkGpu(300)` for GPU PBD and `openclothApp.checkGpu(120, 'springs')` for GPU Mass Spring Verlet and `openclothApp.checkGpu(120, 'implicit')` for GPU Implicit Euler (on the GPU pages: `openclothGpu.check(300)`) run the steps on the GPU and on the CPU from the same start and return the largest distance between them. GPU PBD: about a millimetre after the cloth has settled (the GPU computes in float, the CPU in double; a few centimetres while it slides over the ellipsoid). GPU Mass Spring Verlet runs without the ellipsoid, whose slide is chaotic for it: a fraction of a millimetre after 30 steps, a centimetre or two after 120 as the cloth lands, as far apart as the CPU in float and in double. GPU Implicit Euler: under a micrometre after a step, 2 mm after 120. They restart the simulation. The C++ demos do the same with `OpenCloth_PBD_GLSL_GPGPU --check 300` `OpenCloth_MassSpring_Verlet_GLSL_GPGPU --check 120` and `OpenCloth_ImplicitEuler_GLSL_GPGPU --check 120`.

- After editing the JavaScript, reload with **Ctrl+F5** (Cmd+Shift+R on macOS), or the browser may keep the old files.
- `?method=N` in the address starts with method N: 0 explicit Euler, 1 semi-implicit Euler, 2 Verlet, 3 implicit Euler, 4 IMEX, 5 corotated FEM, 6 meshless FEM, 7 PBD, 8 PBD + self-collision, 9 GPU PBD, 10 GPU Mass Spring Verlet, 11 GPU Implicit Euler; `?shape=N` with still shape N (1 the table, 2 the torus); `?body=1` with the soft body (a beam of tetrahedra); `?wind=S` with the wind on at S m/s.
- After a push, the [live version](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothApp.html) can take a few minutes to update; Ctrl+F5 there too.

## Using the core library

`opencloth_core` (`core/`) has no OpenGL and no dependency beyond the C++14 standard library. One explicit Euler substep of the cloth falling onto an ellipsoid:

```cpp
#include "opencloth/cloth.h"
#include "opencloth/contact.h"
#include "opencloth/mass_spring.h"
using namespace opencloth;

Cloth cloth = MakeGrid(grid);                 // particles, edges, triangles, bending
cloth.Pin(0);
ParticleData& p = cloth.particles;            // positions, velocities, masses as arrays
std::vector<Spring> springs = MakeSprings(cloth, SpringStiffness());

ComputeForces(p, springs, ForceParams(), MouseDrag(), forces);
IntegrateExplicitEuler(p, forces, h);
std::vector<Contact> contacts;                // the ground and the ellipsoid
FindObstacleContacts(Ground(), &ellipsoid, 0.2, false, Points{ p.x.data(), p.y.data(), p.z.data() }, p.size(), contacts);
for (const Contact& c : contacts) {           // pushed out, then slides with friction 0.2
    ApplyContactPosition(c, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data());
    ApplyContactVelocity(c, p.vx.data(), p.vy.data(), p.vz.data(), p.inv_mass.data());
}
LimitStrain(p, springs, h);
```

It builds on its own (`cmake -S core -B build-core`) and is documented in [core/README.md](core/README.md). The demos in [demos/](demos/README.md) show how to put the pieces together, one short file per method; the app's methods do the same with every parameter on a slider (see [app/README.md](app/README.md)).

## Repository layout

```
core/                   opencloth_core: cloth data, solvers, picking, colliders, time stepping, tests
app/                    the OpenCloth app (GLFW, Dear ImGui, ImPlot, OpenGL 3.3)
demos/                  one short program per core method (GLFW, OpenGL 3.3)
v0.1_demos/             the 0.1 demos, one program per method, and their shared helpers
web/                    the WebGL demos and the OpenCloth app in the browser
visual_studio_project/  the Visual Studio solutions and their shared settings
bin/                    prebuilt 64-bit Windows executables
dep/                    third-party libraries: freeglut, GLEW, GLM, GLFW, Dear ImGui, ImPlot
tools/                  the checks and git hooks
```

## Controls

**OpenCloth app:** left drag on the cloth pulls a particle; left drag elsewhere turns the camera, right or middle drag moves it, and the wheel zooms. Space pauses, S steps when paused, R resets. Everything else is in its panels.

**Demos (`demos/`):** left drag on the cloth pulls a particle; left drag elsewhere turns the camera, right drag moves it, and the wheel zooms. Esc quits.

<details>
<summary><b>Standalone demos</b></summary>

| Input | Action |
|---|---|
| Left mouse drag | Rotate the camera |
| Middle mouse drag | Zoom |
| Left click on a point and drag | Pull the point with a damped spring, shown as a cyan line (the PBD demos move it directly; pinned points always move directly) |
| Space (GPU Verlet) | Switch mode: CPU / GPU in the GLSL demo; CPU, CPU optimised, GLSL, CUDA, OpenCL in the CUDA demo |
| Space (co-rotated FEM) | Toggle stiffness warping |
| W (wind) | Toggle the wind |
| M (texture mapped) | Toggle drawing the points |
| PBD self-collision | R releases the pinned corners, C toggles self-collision, W wireframe, Space resets |
| PBD with CCD | 1 hanging cloth (R releases it), 2 ribbon around a cylinder, 3 cloth on a rotating sphere, 4 falling ribbon; C self-collision, D broad-phase debug view, W wireframe, Space resets |
| Meshless FEM | A / D select a particle, F forces, J Jacobians, X / S / E what is shown, `,` / `.` Young's modulus, `[` / `]` Poisson's ratio |

</details>

## What's new in 0.4

Every 0.1 method is now on the core, in both apps and with a short demo, checked against the 0.1 demo it comes from.

- **Semi-implicit Euler**, with its region of stability, and **IMEX** (Desbrun et al. 1999, its filter factored once by a banded Cholesky factorization).
- **Soft bodies:** a beam of tetrahedra in both apps, simulated by every CPU method.
- **Corotated FEM** for tetrahedra and for cloth triangles, and **meshless FEM** (Müller et al. 2004), each with a debug view of its elements under Display.
- **Wind:** a force on every triangle, with gusts, for every CPU method.
- **A shared energy layer** (`opencloth/energy.h`): springs, bending, triangle and tetrahedron elements, each with energy, gradient, Hessian and constraint form, for the solvers of 0.45.

**0.4 is the last release with the 0.1 demos.** From 0.45 on, `v0.1_demos/` and `opencloth_v0.1.sln` are no longer in the repository; every 0.1 method lives on in the core, the apps and `demos/`. The original demos stay available in the [`v0.4` tag](https://github.com/mmmovania/opencloth/tree/v0.4/v0.1_demos) (and in `v0.1`, as first written).

## What's new in 0.3

- **Collision in the core:** one contact representation for every solver, a refitted BVH and a spatial hash (with a benchmark), vertex–triangle and edge–edge proximity, continuous collision detection and a fail-safe, all tested in both precisions; the stability tests count self-intersections after every step, and the methods with self-collision must have none. See the [Collision](https://github.com/mmmovania/opencloth/wiki/Collision) page.
- **Self-collision:** "PBD + self-collision" in both apps, with the BVH shown, and `demos/self_collision` with ten scenes: a falling ribbon, a cloth on a spinning sphere, ten sheets, cloth on cloth, twisting ribbons, a ribbon sling, a table and a torus. Stacks hold: close pairs are kept apart inside PBD's iterations, with Coulomb friction between layers. Also in the browser ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothSelfCollision.html)).
- **Meshes and distance fields** as obstacles: triangle meshes from OBJ files, which catch a particle passing through a thin wall in one step, and signed distance fields from a function or a mesh; a table or a torus in both apps.
- **GPU methods in GLSL:** GPU PBD (Green, GDC 2003), GPU Mass Spring Verlet and GPU Implicit Euler (Rodriguez-Navarro and Susin, VRIPHYS 2006), in both apps, as C++ demos and as web pages.
- **Stable steps and stability plots:** auto substeps from the springs' stiffest modes, and each integrator's region of stability with the cloth's modes.
- **Double precision** by default in the core, with every test in both precisions.
- **The web app** has everything the C++ app has, the collision code included (`web/app/collision.js`).

The full list, and the changes of 0.2 and 0.1, are in the [release history](https://github.com/mmmovania/opencloth/wiki/Release-History).

## Publications using OpenCloth

- M. Vo, S. G. Narasimhan and Y. Sheikh. [Texture Illumination Separation for Single-shot Structured Light Reconstruction](http://ieeexplore.ieee.org/xpl/articleDetails.jsp?arnumber=7121014). *IEEE Transactions on Pattern Analysis and Machine Intelligence*, June 2015.
- M. Vo, S. G. Narasimhan and Y. Sheikh. [Separating Texture and Illumination for Single-Shot Structured Light Reconstruction](https://www.cs.cmu.edu/~ILIM/projects/IL/TextIllumSep/papers/CCD14.pdf). *IEEE Conference on Computer Vision and Pattern Recognition (CVPR) Workshops*, June 2014.
- Li Hanwen and Yi Wan. [An object-oriented system for dynamics-based 3D cloth simulation](http://ieeexplore.ieee.org/xpl/login.jsp?tp=&arnumber=6221705). *IEEE International Conference on Information Science and Technology (ICIST)*, March 2012.
- Stephen Spinks. [Mass Spring Particle Systems](http://www.stephenspinks.com/project.html). BSc (Hons) final year report, University of Glamorgan, May 2012.

Has OpenCloth helped your research or project? Please [let me know](https://github.com/mmmovania/opencloth/issues): I would like to hear how.

## Contributing

Bug reports, questions and pull requests are welcome on the [issue tracker](https://github.com/mmmovania/opencloth/issues). Planned work is on the [roadmap](https://github.com/mmmovania/opencloth/wiki/Roadmap).

The tests make sure new methods do not break existing ones: every solver is checked against the 0.1 demos, and every method is run without a window and checked for NaNs, bounded energy, settling and, with self-collision, the cloth never passing through itself (`core/tests`, and `web/app/test_collision.mjs` and `web/app/test_stability.mjs` for the web app). Run them with `sh tools/check.sh`, or let git run them before every commit:

```sh
git config core.hooksPath tools/hooks      # once per clone; needs CMake on the PATH
```

The hook builds the core and runs its tests (about 10 s once built) when a commit changes code, and the web app's test (with Node.js) when it changes the web app; it runs for patches applied with `git am` too. `git commit --no-verify` skips it once.

## License

OpenCloth is released under the [BSD 2-Clause License](LICENSE). The libraries in `dep/` keep their own licences: freeglut (MIT/X), GLEW (modified BSD), GLM (MIT), GLFW (zlib/libpng), Dear ImGui (MIT) and ImPlot (MIT).

_Last modified: 17 December 2026_
