 
<h1 align="center"><img width="50" height="50" src="./web/opencloth.png" alt="Project Logo" /> OpenCloth</h1>

<p align="center">
  <b>Cloth and soft-body simulation in C++ and OpenGL, from mass-spring systems, finite elements and position based dynamics to XPBD, strain based dynamics, vertex block descent (and its augmented Lagrangian form), projective dynamics and inextensible cloth by fast projection, with continuous collision detection, rigid impact zones and incremental potential contact, written to be read.</b>
</p>

<p align="center">
  <a href="LICENSE"><img alt="License: BSD 2-Clause" src="https://img.shields.io/badge/license-BSD%202--Clause-blue.svg"></a>
  <img alt="Version 0.5" src="https://img.shields.io/badge/version-0.5-orange.svg">
  <img alt="C++14" src="https://img.shields.io/badge/C%2B%2B-14-00599C.svg">
  <img alt="OpenGL 3.3 and WebGL" src="https://img.shields.io/badge/OpenGL%203.3%20%7C%20WebGL-5586A4.svg">
  <img alt="Platforms: Windows, Linux, macOS, browser" src="https://img.shields.io/badge/platforms-Windows%20%7C%20Linux%20%7C%20macOS%20%7C%20browser-lightgrey.svg">
</p>

<p align="center">
  <img width="800" alt="The OpenCloth app: XPBD draping a cloth over a torus, with its panel and every method's time per step side by side" src="docs/images/app.jpg" />
  <br><sub>The OpenCloth app: its methods on the same scene, here XPBD draping a cloth over a torus, with every method's cost side by side.</sub>
</p>

<p align="center">
  <a href="https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothApp.html"><b>Try it in the browser</b></a> ·
  <a href="https://github.com/mmmovania/opencloth/wiki">Documentation</a> ·
  <a href="https://github.com/mmmovania/opencloth/releases">Releases</a> ·
  <a href="https://github.com/mmmovania/opencloth/wiki/Release-History">Release history</a> ·
  <a href="https://github.com/mmmovania/opencloth/wiki/Roadmap">Roadmap</a>
</p>

## At a glance
| Feature | Details |
|---|---|
| **Integrators** | explicit Euler (with midpoint and RK4), semi-implicit Euler, position Verlet, leapfrog (velocity Verlet, for meshless FEM), implicit Euler (Baraff and Witkin; also for corotated FEM and ESIC's soft springs), IMEX (Desbrun et al.) |
| **Constraints** | Provot's strain limiting, position based dynamics, XPBD and small steps (Macklin et al.), strain based dynamics (Müller et al.), inextensible cloth by fast projection (ESIC, Goldenthal et al. 2007): the warp and weft held within 0.1 % by a few Newton steps |
| **Optimisation** | vertex block descent (Chen et al. 2024): implicit Euler's step as an energy minimum, one particle at a time, on springs or StVK elements, and augmented (AVBD, Giles et al. 2025): hard constraints, an inextensible cloth, hard contacts with Coulomb friction; projective dynamics (Liu et al. 2013, Bouaziz et al. 2014): local projections and one prefactored global matrix |
| **Finite elements** | corotated linear FEM for tetrahedra and cloth membranes, meshless FEM (Müller et al.) |
| **On the GPU** | position-based cloth, mass-spring Verlet and implicit Euler with conjugate gradients, in GLSL and WebGL |
| **Collision** | one collision pass for every CPU method: a refitted BVH or a spatial hash, continuous collision detection with rigid impact zones, predictive contacts, untangling of a cloth already through itself, velocity-level self-collision for the force-based methods, triangle meshes and signed distance fields, Coulomb friction: stacks of cloth that never pass through themselves |
| **Contact** | incremental potential contact (IPC, Li et al. 2020; C-IPC, Li et al. 2021): a barrier on every contact and a line search that never lets the cloth pass through itself, with lagged friction and the cloth's thickness |
| **Scenes** | cloth or a soft body (a beam of tetrahedra), an ellipsoid, a table or a torus, wind with gusts, the mouse; five contact benchmark scenes (a drape, a rotating sphere, a twisted ribbon, a funnel, three layers) for every CPU method |
| **Run it** | [in the browser](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothApp.html), from the prebuilt Windows executables in `bin/`, or built with CMake or Visual Studio on Windows, Linux and macOS |
| **Trust it** | every solver checked against the original 0.1 demos, every method run without a window and checked for NaNs, bounded energy and settling, in double and float; the same for the web app |

## Quick start

**In the browser:** open the [OpenCloth app in WebGL](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothApp.html). Nothing to install.

**Windows, prebuilt:** clone or download the repository and run any executable in `bin/`. The DLL it needs is next to it. Start with `OpenCloth_App.exe`.

**Any platform, from source:**

```sh
git clone https://github.com/mmmovania/opencloth.git
cd opencloth
cmake -S . -B build
cmake --build build --config Release
./build/bin/OpenCloth_App          # build/bin/Release/ with Visual Studio
```

## About

OpenCloth implements cloth simulation algorithms as simply as possible, so that students, researchers and engine developers can see exactly what it takes to get a cloth simulation running, and then re-implement a technique in their own engine, on another platform or with another graphics API. Each method comes three ways: in the core library, as a short demo that does nothing else, and in the app next to every other method, with its parameters on sliders. The [wiki](https://github.com/mmmovania/opencloth/wiki) explains each one, with the equations, the code and the references.

I started OpenCloth in 2011, during my PhD at Nanyang Technological University. More than a decade later I am revisiting it: the original methods have been reviewed, corrected and moved into a tested core library, and the project is growing into an open-source cloth simulation library that can be used as middleware, with current methods: XPBD, strain based dynamics, Vertex Block Descent, Augmented VBD, Projective Dynamics and inextensible cloth by fast projection are in, and a comparison of the solvers is next on the [roadmap](https://github.com/mmmovania/opencloth/wiki/Roadmap).

*— Muhammad Mobeen Movania*

## Features

- **A core library without OpenGL.** `opencloth_core` holds the cloth and soft-body data, the explicit Euler, semi-implicit Euler, Verlet, implicit Euler, IMEX, corotated FEM, meshless FEM, PBD, XPBD, strain based dynamics, vertex block descent (also augmented), projective dynamics and fast projection (inextensible cloth) and incremental potential contact solvers, a shared layer of energies and constraints, collision, wind, picking and fixed time stepping. It needs only a C++14 compiler and is covered by tests that check the solvers against the original 0.1 demos to the last bit.
- **The OpenCloth app.** One window with every method on the same scene: switch between them, change their parameters while they run, drag the cloth, add wind, and compare their timings and how far they stretch the cloth side by side. Debug views show each finite element's strain, stress, volume change and rotation, and each integrator's region of stability. It also runs in the browser: [try it live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothApp.html).
- **Small demos on the core.** `demos/` has one short program per method, a window and the solver step and nothing else, to read and learn from: `cpu_<method>` on the CPU and `glsl_<method>` in GLSL, in the solution folders Demos/CPU and Demos/GPU/GLSL (Visual Studio and CMake alike).
- **Collision.** One contact type and one collision pass for every solver: a refitted BVH and a spatial hash, continuous collision detection with rigid impact zones, predictive contacts for the position-based solvers, impulses on the velocities for the force-based ones, and untangling for a cloth that is already through itself, so the cloth never passes through itself, even in stacks, with Coulomb friction. Obstacles can be triangle meshes (OBJ) and signed distance fields. Incremental potential contact (IPC) makes contact part of the step instead. Five contact benchmark scenes compare every method's contact handling. See the [Collision](https://github.com/mmmovania/opencloth/wiki/Collision), [Incremental Potential Contact](https://github.com/mmmovania/opencloth/wiki/Incremental-Potential-Contact) and [Contact Benchmarks](https://github.com/mmmovania/opencloth/wiki/Contact-Benchmarks) pages.
- **Real units.** Gravity in m/s², fabric weight in g/m², stiffness in N/m, Young's modulus in Pa, wind in m/s and fixed 1/60 s steps, so parameters compare between methods and with the literature.
- **GPU versions.** Position-based cloth, mass-spring Verlet and implicit Euler with conjugate gradients in GLSL fragment shaders, also in WebGL, each checked against its CPU version.
- **Builds everywhere.** A Visual Studio solution, and CMake for Windows, Linux and macOS that downloads any missing library.

## Gallery

<table>
<tr>
<td align="center"><img width="270" alt="A beam of tetrahedra coloured by von Mises stress, with each element's rotation frame" src="docs/images/method-corotated-fem.jpg" /><br><sub>Corotated FEM: the beam's stress</sub></td>
<td align="center"><img width="270" alt="A cloth of triangle membranes coloured by area change" src="docs/images/method-corotated-fem-cloth.jpg" /><br><sub>Corotated FEM: cloth membranes</sub></td>
<td align="center"><img width="270" alt="A beam of phyxels coloured by rotation, with the links to their neighbours" src="docs/images/method-meshless-fem.jpg" /><br><sub>Meshless FEM: phyxels and neighbours</sub></td>
</tr>
<tr>
<td align="center"><img width="270" alt="A cloth held at two corners blown by the wind" src="docs/images/method-xpbd-wind.jpg" /><br><sub>XPBD in the wind</sub></td>
<td align="center"><img width="270" alt="A cloth draped over a table, a triangle mesh collider, with self-collision" src="docs/images/method-table.jpg" /><br><sub>A cloth draped over a table (triangle mesh)</sub></td>
<td align="center"><img width="270" alt="Implicit Euler in GLSL fragment shaders" src="docs/images/gpu-implicit-euler.jpg" /><br><sub>GPU Implicit Euler (GLSL)</sub></td>
</tr>
<tr>
<td align="center"><img width="270" alt="A cloth whose particles are drawn in their VBD colours, each a cell of its own colour" src="docs/images/method-vbd-colours.jpg" /><br><sub>VBD: the particles' colours</sub></td>
<td align="center"><img width="270" alt="A cloth of StVK triangles falling onto a torus, simulated by VBD" src="docs/images/method-vbd-torus.jpg" /><br><sub>VBD: StVK triangles on a torus</sub></td>
<td align="center"><img width="270" alt="A cloth whose weft is soft and stretches to the ground, its warp stiff" src="docs/images/method-sbd-weft.jpg" /><br><sub>SBD: a soft weft, a stiff warp</sub></td>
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
</table>

<p align="center"><img width="600" alt="The OpenCloth app in the browser, with the BVH shown" src="docs/images/web-app.jpg" /><br><sub>The same app in WebGL, here with the BVH of self-collision drawn (<a href="https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothApp.html">live</a>)</sub></p>

More in the [wiki's gallery](https://github.com/mmmovania/opencloth/wiki/Gallery).

## Methods

Every method is in the core library, in both apps (C++ and WebGL) and, unless noted, in a short demo in `demos/`. The 0.1 demos they came from are in the [`v0.4` tag](https://github.com/mmmovania/opencloth/tree/v0.4/v0.1_demos).

| Method | In OpenCloth | From the 0.1 demo |
|---|---|---|
| Explicit Euler, midpoint, RK4 | `opencloth/mass_spring.h`; `demos/explicit_euler`; auto substeps from the springs' stiffest modes, and the region of stability | `OpenCloth_ExplicitEuler` |
| Semi-implicit (symplectic) Euler | `opencloth/mass_spring.h`; `demos/semi_implicit_euler`; its region of stability next to explicit Euler's | `OpenCloth_SemiImplicit` |
| Verlet | `opencloth/mass_spring.h`; `demos/verlet` | `OpenCloth_Verlet` |
| Implicit Euler (Baraff and Witkin 1998) | `opencloth/mass_spring.h`; `demos/implicit_euler`; its df/dx and df/dv as heatmaps | `OpenCloth_ImplicitEuler` |
| Strain limiting (Provot 1995): a spring stretched past 10 % has its ends moved back together, their velocities with them | `opencloth/mass_spring.h` (`LimitStrain`, and `LimitStrainPositions` for Verlet); in explicit, semi-implicit and implicit Euler, Verlet and the GPU mass-spring methods, with the maximum stretch on a slider | every 0.1 mass-spring demo |
| Implicit-explicit, IMEX (Desbrun et al. 1999) | `opencloth/imex.h`; `demos/imex`; the angular momentum correction as a switch; pinned particles fixed in the filter and the springs' damping applied exactly per spring, so light cloth stays stable | `OpenCloth_IMEX` |
| Corotated linear FEM | `opencloth/corotated_fem.h`, for the soft body's tetrahedra (with plasticity) and the cloth's triangles (Etzmuss et al. 2003); `demos/corotated_fem`; the elements' debug view | `OpenCloth_CoRotated_Linear_FEM` |
| Meshless FEM (Müller et al. 2004) | `opencloth/meshless_fem.h`; within 4 µm of the 0.1 demo with its neighbour lists; `demos/meshless_fem`; for the soft body | `OpenCloth_MeshlessFEM` |
| Meshless cloth (Yuan et al. 2009): a Kirchhoff-Love thin shell, membrane and bending from one continuum, interpolated by radial basis functions with a quadratic polynomial in the cloth's (u, v) plane; MLPG integration over each particle's cell, each cell corotated by its particle's rotation (Higham's iteration); implicit Euler | `opencloth/meshless_cloth.h`; `demos/meshless_cloth`; reproduces quadratics exactly, a clamped strip within 4 % of plate theory (`test_meshless_cloth`) | |
| Position based dynamics (Müller et al. 2007) | `opencloth/pbd.h`; `demos/pbd`; or on XPBD's springs, as soft as XPBD's cloth (the contact scenes' default) | `OpenCloth_PositionBasedDynamics` |
| Self-collision and CCD for every CPU method: one collision pass (layers kept apart with friction between them; continuous collision detection with rigid impact zones (Bridson et al. 2002) and a fail-safe; predictive contacts kept inside PBD's, XPBD's and SBD's iterations; impulses on the velocities for the force-based methods; untangling of a cloth already through itself (Baraff et al. 2003)), a refitted BVH or a spatial hash | `opencloth/collision_pass.h`, `ccd.h`, `broad_phase.h`; the Collision panel of both apps; `demos/self_collision` with ten scenes, also in WebGL ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothSelfCollision.html)) | `OpenCloth_PBD_SelfCollision`, `_CCD` |
| Offset Geometric Contact (Chen, Hsu, Liu, Macklin, Yang and Yuksel, SIGGRAPH 2025; #95, #96): the default contact model. A vertex meets only the piece of a triangle whose offset block holds it, two edges only by their insides; each particle's displacement bound keeps the cloth from passing through itself without CCD. Inside every cloth method's solver but IPC's, in its form: energy, hard constraints, projective terms, implicit terms, capped forces | `opencloth/ogc.h`, `ccd.h` (`Bounds`); `shaders/collision/ogc_*.glsl`, `self_bound.frag`; `demos/ogc` and `demos/ogc_glsl`, in WebGL `web/WebGLOpenClothOGC.html`; both apps' views of its contacts and bounds | |
| XPBD and small steps (Macklin et al. 2016, 2019): the springs as constraints with their real stiffness | `opencloth/xpbd.h`; `demos/xpbd`; with the collision pass and predictive contacts | |
| Strain based dynamics (Müller et al. 2014): PBD on the strain tensor, each stretch, shear and the area or volume with its own stiffness | `opencloth/sbd.h`; `demos/sbd`; for the cloth's triangles and the soft body's tetrahedra | the author's Game Engine Gems 3 chapter (2016) |
| Vertex block descent (Chen et al. 2024): implicit Euler's step as the minimum of the incremental potential, a Newton step per particle on its 3 x 3 block, the particles coloured to be independent; Chebyshev acceleration | `opencloth/vbd.h`; `demos/vbd`; on the springs or on StVK triangles and tetrahedra, contacts as penalty energies with friction; the colours under Display | |
| Augmented vertex block descent (Giles et al. 2025): VBD with an augmented Lagrangian: hard springs (an inextensible cloth), stiff springs ramped up to their stiffness, hard contacts with the Coulomb friction cone | `opencloth/vbd.h` (`augmented`); `demos/avbd` | |
| Projective dynamics (Liu et al. 2013, Bouaziz et al. 2014): implicit Euler's step by local projections (each spring to its rest length, each element to its nearest rotation) and a global solve with one matrix, factored once | `opencloth/pd.h`; `demos/pd`; on the springs or on strain constraints on triangles and tetrahedra; Chebyshev acceleration (Wang 2015) | |
| Efficient simulation of inextensible cloth, ESIC (Goldenthal et al. 2007): the warp and weft edges as constraints, kept within the permissible strain by fast projection, a Newton step of one sparse solve at a time; shear and bending as soft springs | `opencloth/fast_projection.h`; `demos/esic`, which starts with the paper's figure 1 (10 %, 1 % and 0.1 % patches; also in WebGL, [live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothPaperScenes.html)); the shear and bending springs implicit or explicit; the constraint forces under Display; for the cloth | |
| Incremental potential contact, IPC (Li et al. 2020; C-IPC, Li et al. 2021): implicit Euler's step as the minimum of the incremental potential with a barrier on every contact, by Newton's method and a line search that never lets the cloth pass through itself; lagged friction, the cloth's thickness | `opencloth/ipc.h`; method 14 of both apps (`web/app/ipc.js`); the ground, spheres, ellipsoids and a still mesh as the barrier's obstacles | |
| GPU PBD: position-based Verlet in GLSL (Green, GDC 2003, after Jakobsen 2001) | `demos/pbd_glsl`; in WebGL: `web/WebGLOpenClothGPU.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPU.html)) | |
| GPU Mass Spring Verlet: mass-spring forces and position Verlet in GLSL | `demos/spring_verlet_glsl`; in WebGL: `web/WebGLOpenClothGPUMassSpring.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUMassSpring.html)) | `OpenCloth_Verlet_GLSL(GPGPU)`; its CUDA and OpenCL versions (`OpenCloth_Verlet_CUDA_GLSL_OPENCL_CPU`) are planned for 0.6 |
| GPU Implicit Euler: conjugate gradients in GLSL (Rodriguez-Navarro and Susin, VRIPHYS 2006) | `demos/implicit_glsl`; in WebGL: `web/WebGLOpenClothGPUImplicit.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUImplicit.html)) | |
| GPU Explicit Euler, GPU Semi-implicit Euler, GPU Midpoint and GPU RK4: the 0.1 demos ExplicitEuler (with its three integrators) and SemiImplicit in GLSL (#77) | `demos/explicit_glsl` (`glsl_explicit_euler`, `glsl_semi_implicit_euler`, `glsl_midpoint`, `glsl_rk4`); in WebGL: `web/WebGLOpenClothGPUExplicit.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUExplicit.html)), `web/WebGLOpenClothGPUSemiImplicit.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUSemiImplicit.html)), `web/WebGLOpenClothGPUMidpoint.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUMidpoint.html)), `web/WebGLOpenClothGPURK4.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPURK4.html)) | |
| GPU IMEX: the 0.1 demo IMEX in GLSL, the filter by conjugate gradients (#77) | `demos/imex_glsl` (`glsl_imex`); in WebGL: `web/WebGLOpenClothGPUIMEX.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUIMEX.html)) | |
| GPU XPBD: extended position based dynamics on the grid's springs in GLSL, the multipliers in textures, 12 groups of springs that share no particle a pass each, or Jacobi (#78) | `demos/xpbd_glsl` (`glsl_xpbd`); in WebGL: `web/WebGLOpenClothGPUXPBD.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUXPBD.html)) | |
| GPU SBD: strain based dynamics on the grid's triangles in GLSL, 8 groups of triangles and 6 of bending triples that share no particle a pass each, or Jacobi (#78) | `demos/sbd_glsl` (`glsl_sbd`); in WebGL: `web/WebGLOpenClothGPUSBD.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUSBD.html)) | |
| GPU PD: projective dynamics in GLSL, each iteration the local projections and one Jacobi sweep of the global step in one pass, with Chebyshev acceleration (#80) | `demos/pd_glsl` (`glsl_pd`); in WebGL: `web/WebGLOpenClothGPUPD.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUPD.html)) | |
| GPU VBD: vertex block descent in GLSL, the particles in five colours (i + 2j mod 5), one pass a colour, each a Newton step on its 3 x 3 block (#79) | `demos/vbd_glsl` (`glsl_vbd`); in WebGL: `web/WebGLOpenClothGPUVBD.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUVBD.html)) | |
| GPU AVBD: augmented vertex block descent in GLSL, VBD's five colours with hard springs and hard contacts, each constraint's penalty and multiplier in textures (#79) | `demos/vbd_glsl` (`glsl_avbd`); in WebGL: `web/WebGLOpenClothGPUAVBD.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUAVBD.html)) | |
| GPU Corotated FEM: corotated linear membranes on the grid's triangles in GLSL, on GPU Implicit Euler's conjugate gradients, each triangle's rotation once a step (#52) | `demos/implicit_glsl` (`glsl_corotated_fem`); in WebGL: `web/WebGLOpenClothGPUFEM.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUFEM.html)) | |
| GPU Corotated FEM on tetrahedra: the soft body's corotated linear tetrahedra in GLSL, each particle gathering its tetrahedra from an index texture, on GPU Implicit Euler's conjugate gradients (#81) | `demos/fem_tets_glsl` (`glsl_corotated_fem_tets`); in WebGL: `web/WebGLOpenClothGPUFEMTets.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUFEMTets.html)) | |
| GPU ESIC: inextensible cloth by fast projection in GLSL (#99): the structural edges constraints, the soft springs in GPU Implicit Euler's step, then a fixed number of Newton projections, each (dC W dC^T) y = C by matrix-free conjugate gradients (two passes a product), slightly regularised (the 0.1 scene's taut row makes the system singular) | `demos/implicit_glsl` (`glsl_esic`); in WebGL: `web/WebGLOpenClothGPUESIC.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUESIC.html)) | |
| GPU Meshless FEM: meshless finite elements on the soft body in GLSL, the first GPU method beyond the grid: the phyxels a texel each, their neighbours in index textures (#81) | `demos/meshless_glsl` (`glsl_meshless_fem`); in WebGL: `web/WebGLOpenClothGPUMeshless.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUMeshless.html)) | |
| GPU Meshless Cloth: the meshless Kirchhoff-Love shell in GLSL, each node's rotation a pass, each particle gathering its cells' R K R^T from index textures on GPU Implicit Euler's conjugate gradients (#90) | `demos/meshless_cloth_glsl` (`glsl_meshless_cloth`); in WebGL: `web/WebGLOpenClothGPUMeshlessCloth.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothGPUMeshlessCloth.html)) | |
| Wind: pressure drag and skin friction on every triangle, with gusts | `opencloth/wind.h`; `demos/wind`; for every CPU method and the soft body | `OpenCloth_ExplicitEuler_Wind` (the wind as an acceleration of every particle) |
| Soft bodies: tetrahedral meshes | `opencloth/tet_mesh.h`; a beam of 450 tetrahedra, simulated by every CPU method (springs or constraints on its edges, or finite elements) | the bodies of the two FEM demos |
| Contact benchmark scenes: drape on a sphere, cloth on a rotating sphere, twisted cloth, cloth through a funnel, layers on a rotating sphere | `opencloth/contact_scenes.h`; the "scene" menu of both apps, for every CPU method (`web/app/contact_scenes.js`); scenes 11 to 15 of `web/WebGLOpenClothSelfCollision.html`; `bench_solvers --part E` | |
| Colliders: triangle meshes (OBJ, with paths through a triangle caught) and signed distance fields | `opencloth/mesh_collider.h`; a table and a torus in `demos/self_collision` and as the "still shape" in both apps | |
| Energies and constraints shared by the solvers: springs, bending, StVK triangles and tetrahedra | `opencloth/energy.h`, each with energy, gradient, Hessian (and a vertex's own block, for VBD) and constraint form | |
| Mass-spring cloth in WebGL (three.js) | `web/WebGLOpenCloth.html` ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenCloth.html), [textured](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothTextured.html)) | the WebGL demos of 0.1 |

The wiki explains each method, with the equations and the code: see the [documentation](https://github.com/mmmovania/opencloth/wiki).

## Building

### Visual Studio (Windows)

`visual_studio_project\opencloth.sln`, for Visual Studio 2019 or later, has the OpenCloth app and the demos in `demos\`. The core, GLFW and Dear ImGui are built once as static libraries (the projects in the solution's `libraries` folder) and linked into each program.

Open it, select **Release | x64** and build the solution. Every program is written to `bin\`, with the GLEW DLL it needs, so it runs straight away from Visual Studio or by double clicking. Debug builds get a `_d` suffix.

The 0.1 demos and their solution, `opencloth_v0.1.sln`, were removed after 0.4; they are in the [`v0.4` tag](https://github.com/mmmovania/opencloth/tree/v0.4).

### CMake (Windows, Linux, macOS)

CMake uses the libraries it finds: the prebuilt GLEW in `dep/` on Windows, system packages on Linux, Homebrew on macOS, and GLM, GLFW, Dear ImGui and ImPlot from `dep/`. Anything missing is downloaded from GitHub and built statically.

```sh
# Ubuntu / Debian
sudo apt install build-essential cmake git libglew-dev \
                 libx11-dev libxrandr-dev libxinerama-dev libxcursor-dev libxi-dev
# macOS (untested)
brew install cmake glew
```

| Option | Default | |
|---|---|---|
| `OPENCLOTH_APP` | `ON` | Build the OpenCloth app |
| `OPENCLOTH_DEMOS` | `ON` | Build the demos in `demos/` |
| `OPENCLOTH_BUILD_TESTS` | `ON` | Build the core's tests (`ctest --test-dir build`) |
| `OPENCLOTH_DOUBLE` | `ON` | The core computes in double precision (`OFF`: float); the tests run in both |
| `OPENCLOTH_DOWNLOAD_DEPS` | `ON` | Download libraries that are not found |
| `OPENCLOTH_FORCE_DOWNLOAD` | `OFF` | Download GLEW and GLM even when local copies exist |

More in the wiki's [Building and Running](https://github.com/mmmovania/opencloth/wiki/Building-and-Running).

### Running the tests

The tests run without a window: the core's data structures, every solver against values recorded from the 0.1 demos, and every method checked for NaNs, bounded energy and settling. They need only CMake and a C++ compiler (on Windows, use a *Developer Command Prompt for VS*):

```sh
cmake -S core -B build-core
cmake --build build-core --config Release
ctest --test-dir build-core -C Release --output-on-failure
```

`build-core/Release/test_stability` (`build-core/test_stability` with single-configuration generators) prints a table of each method's energy, settling and self-intersections (the edges through a triangle at the worst step; only the methods with self-collision must have none). `bench_broad_phase` (built with the tests, not run by ctest) times the two broad phases of self-collision; see [core/README.md](core/README.md#which-broad-phase). `sh tools/check.sh` (Git Bash on Windows) runs all the tests in one go; see [Contributing](#contributing) to have git run it before every commit.

**Comparing the solvers.** `bench_solvers` is built with the tests (not run by ctest). In a Release build it prints the solver comparison's four tables (`--part A` to `D`), and with `--csv out` writes them for `python3 tools/plot_solver_comparison.py out` (matplotlib). They take about 3 minutes; `--quick` is shorter. See the [Solver Comparison](https://github.com/mmmovania/opencloth/wiki/Solver-Comparison) page. Its fifth part, `--part E` (about two hours: 45 minutes of it the three layers of scene 5, which `--skip-scene 5` leaves out, and 20 ESIC on the twisted ribbon), runs the contact benchmark scenes for every method: see the [Contact Benchmarks](https://github.com/mmmovania/opencloth/wiki/Contact-Benchmarks) page.

### Testing the web app

**Automated tests.** The web app's methods have the same stability test, and its collision code (`web/app/collision.js`) the same checks as the core's contact, broad phase and CCD tests, and its collision pass (impact zones, untangling, predictive contacts, the velocity-level self-collision) and contact scenes those of `test_collision_pass` and `test_contact_scenes`, in `test_collision_pass.mjs`, and its incremental potential contact (`web/app/ipc.js`) those of `test_ipc`. Run them with [Node.js](https://nodejs.org) 18 or later (about two minutes, nothing else to install); the first three should end with `0 failed`, the last with `all checks passed`:

```sh
node web/app/test_collision.mjs
node web/app/test_collision_pass.mjs
node web/app/test_ipc.mjs
node web/app/test_stability.mjs
```

**In the browser, before pushing.** Browsers do not load the page's JavaScript modules from a file opened from disk, so serve the folder locally, with Python or Node.js:

```sh
cd web
python -m http.server 8000        # or: npx serve -l 8000
```

Then open <http://localhost:8000/WebGLOpenClothApp.html> (the other WebGL demos are in the same folder, e.g. `WebGLOpenCloth.html`, `WebGLOpenClothGPU.html` and `WebGLOpenClothSelfCollision.html`), and stop the server with Ctrl+C. three.js still comes from the CDN, so an internet connection is needed.

**The GPU methods against their CPU versions.** In the browser's console (F12) on that page, `openclothApp.checkGpu(300)` for GPU PBD and `openclothApp.checkGpu(120, 'springs')` for GPU Mass Spring Verlet and `openclothApp.checkGpu(120, 'implicit')` for GPU Implicit Euler, `'explicit'`, `'semi'`, `'midpoint'`, `'rk4'` and `'imex'` for GPU Explicit Euler, Semi-implicit Euler, Midpoint, RK4 and IMEX (on the GPU pages: `openclothGpu.check(300)`) run the steps on the GPU and on the CPU from the same start and return the largest distance between them. GPU PBD: about a millimetre after the cloth has settled (the GPU computes in float, the CPU in double; a few centimetres while it slides over the ellipsoid). GPU Mass Spring Verlet runs without the ellipsoid, whose slide is chaotic for it: a fraction of a millimetre after 30 steps, a centimetre or two after 120 as the cloth lands, as far apart as the CPU in float and in double. GPU Implicit Euler: under a micrometre after a step, a few millimetres after 120. They restart the simulation. The C++ demos do the same with `glsl_pbd --check 300` `glsl_mass_spring_verlet --check 120`, `glsl_implicit_euler --check 120`, `glsl_explicit_euler --check 120`, `glsl_semi_implicit_euler --check 120`, `glsl_midpoint --check 120`, `glsl_rk4 --check 120` and `glsl_imex --check 120`.

**The GPU methods' shaders** are written once, in `shaders/` (a folder per technique), and used by both apps: `python3 tools/embed_shaders.py` turns them into `demos/common/gpu_shaders.h` and `web/app/gpu_shaders.js` after a shader is edited, and `tools/check.sh` fails when those are out of date. See [shaders/README.md](shaders/README.md).

**The GPU building blocks (0.6, #74).** The pieces the GPU collision and solvers of 0.6 stand on (scatter-add, by blending into float textures or by sorting and gathering where a browser cannot blend them; a bitonic sort and its lower bounds; distance fields in 3D textures) are checked against the CPU by `gpu_checks` (C++, OpenGL 3.3; `demos/gpu_checks`) and by `web/test_gpu_blocks.html` (WebGL2; serve `web/` as above and open it, or run `sh tools/check_gpu_web.sh`, which needs Chrome and opens it headless). Each prints its checks and ends with `all checks passed`.

- After editing the JavaScript, reload with **Ctrl+F5** (Cmd+Shift+R on macOS), or the browser may keep the old files.
- `?method=N` in the address starts with method N: 0 explicit Euler, 1 semi-implicit Euler, 2 Verlet, 3 implicit Euler, 4 IMEX, 5 corotated FEM, 6 meshless FEM, 7 PBD, 8 XPBD, 9 SBD, 10 VBD, 11 AVBD, 12 PD, 13 ESIC, 14 IPC, 15 meshless cloth, 16 GPU PBD, 17 GPU Mass Spring Verlet, 18 GPU Implicit Euler, ..., 31 GPU Meshless Cloth, 32 GPU ESIC (the same numbers as the C++ app's `--method`); `?scene=N` with contact benchmark scene N (1 to 5); `?shape=N` with still shape N (1 the table, 2 the torus); `?body=1` with the soft body (a beam of tetrahedra); `?wind=S` with the wind on at S m/s; `?gputextures=1` with the GPU methods' textures window open (under Display; the C++ app's `--gpu-textures`).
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

The same cloth with XPBD, on the same springs (their stiffness becomes the constraints' compliance):

```cpp
#include "opencloth/xpbd.h"

XpbdSolver xpbd;
xpbd.iterations = 2;                          // per substep; 10 substeps a frame
xpbd.Init(springs);                           // compliance 1/ks, damping kd/ks
xpbd.Predict(p, h);                           // v += h g, predicted = x + h v
xpbd.Project(p, MouseDrag(), Ground(), h);    // the constraints, 'iterations' times
// ... contacts on xpbd.predicted, as above, with ApplyContactPosition ...
xpbd.Finish(p, h);                            // v = (predicted - x) / h, x = predicted
```

And with vertex block descent, which solves implicit Euler's step as an energy minimum:

```cpp
#include "opencloth/vbd.h"

VbdSolver vbd;
vbd.iterations = 2;                           // per substep: sweeps over the colours
vbd.AddSprings(springs);                      // or AddTriangles / AddTets: StVK
vbd.Build(p.size());                          // each particle's energies, the colours
vbd.Predict(p, h);                            // y = x + h v + h^2 g, the initial guess
// ... vbd.contacts: the obstacles' contacts at vbd.Inertia(), as above ...
vbd.Solve(p, MouseDrag(), h);                 // a Newton step per particle, colour by colour
vbd.Finish(p, h);                             // v = (positions - x) / h, x = positions
```

Projective dynamics solves the same step with one matrix, factored once:

```cpp
#include "opencloth/pd.h"

PdSolver pd;
pd.iterations = 2;                            // local and global steps per substep
pd.AddSprings(springs);                       // or AddTriangles / AddTets: strain constraints
pd.Predict(p, h);                             // y; the matrix M/h^2 + L factored the first time
pd.Solve(p, h);                               // project every constraint, then three solves
// ... contacts on pd.positions, as for XPBD ...
pd.Finish(p, h);                              // v = (positions - x) / h, x = positions
```

Fast projection holds the warp and weft at their length (an inextensible cloth), one velocity filter after another:

```cpp
#include "opencloth/fast_projection.h"

FastProjectionSolver fp;
fp.tolerance = 0.001;                         // the permissible strain, 0.1 %
fp.AddCloth(cloth, SpringStiffness());        // the structural edges as constraints, shear and bending as springs
fp.Step(p, h, nullptr, MouseDrag(), [&](const ParticleData& p0, Vec3Array& q, Real h) {
	// ... contacts on q, the projected positions, as for XPBD ...
});                                           // forces, fast projection, contacts, v = (q - x) / h
```

It builds on its own (`cmake -S core -B build-core`) and is documented in [core/README.md](core/README.md). The demos in [demos/](demos/README.md) show how to put the pieces together, one short file per method; the app's methods do the same with every parameter on a slider (see [app/README.md](app/README.md)).

## Repository layout

```
core/                   opencloth_core: cloth data, solvers, picking, colliders, time stepping, tests
app/                    the OpenCloth app (GLFW, Dear ImGui, ImPlot, OpenGL 3.3)
demos/                  one short program per core method (GLFW, OpenGL 3.3)
web/                    the WebGL demos and the OpenCloth app in the browser
shaders/                the GPU methods' GLSL, one file per pass, for both apps (shaders/README.md)
visual_studio_project/  the Visual Studio solutions and their shared settings
bin/                    prebuilt 64-bit Windows executables
dep/                    third-party libraries: GLEW, GLM, GLFW, Dear ImGui, ImPlot
tools/                  the checks, git hooks and embed_shaders.py
```

## Controls

**OpenCloth app:** left drag on the cloth pulls a particle; left drag elsewhere turns the camera, right or middle drag moves it, and the wheel zooms. Space pauses, S steps when paused, R resets. Everything else is in its panels.

**Demos (`demos/`):** left drag on the cloth pulls a particle; left drag elsewhere turns the camera, right drag moves it, and the wheel zooms. Esc quits.

### On master since 0.5

Towards 0.6, every method on the GPU in GLSL (see the [roadmap](https://github.com/mmmovania/opencloth/wiki/Roadmap)):

- **Scenes from the papers** (#97, one paper at a time): each demo to show the comparison its paper's figure makes. Provot's figures 2, 4 and 6 (1995) are the default scenes of `cpu_explicit_euler`, `cpu_semi_implicit_euler` and `cpu_verlet`, each on its own integrator: three sheets hanging by two corners, elastic (its corner springs stretched past 100 %, the super-elastic effect), 10 % on the structural springs, 10 % on the structural and shear springs, then an elastic and a semi-rigid (5 %) flag in the wind; also on the web page (`?scene=provot-sheets`, `provot-flags`). XPBD's figure 6 (Macklin et al. 2016) is the default scene of `cpu_xpbd` and `cpu_pbd`: a hanging cloth with 20, 40, 80 and 160 iterations a step, PBD above hanging higher the more iterations it gets, XPBD below hanging the same, drawn as the figure (eight panels, teal cloths hanging from rods over a checkered floor in a spotlight; `?scene=xpbd`). The demos' viewer has panels (`Viewer::Panel`) and textured floors for it. Baraff and Witkin's figures 1 and 2 (1998) are the default scenes of `cpu_implicit_euler`, one implicit Euler step of 1/60 s a frame: a cloth falling onto a round table in the figure's tiled fabric, then a sheet held by two corners swinging down onto a cylinder in its speckled fabric, on the figures' navy (`PaperScene::solids`, `backdrop`, `fabric`; `?scene=baraff-table`, `baraff-cylinder`); the contacts are outside the solve, three rounds of strain limiting and pushing out after it. IMEX's figure 7 (Desbrun, Schröder and Barr 1999) is the default scene of `cpu_imex`: four cloths hanging by one corner, from soft to stiff springs (10 to 1,000 N/m), one IMEX step of 1/60 s a frame, drawn as the figure (white panels, the springs as black lines; `PaperScene::panel_wireframe`, `?scene=imex`); the rotation corrector is off there, since a cloth held by a corner is not free and with it the stiff cloths blew up. SBD's figure 3 (Müller et al. 2014) is the default scene of `cpu_sbd`: three cloths on an irregular Delaunay mesh (`opencloth/delaunay.h`, `core.makeDelaunaySheet`: Poisson disk points and Bowyer and Watson's triangulation, the same mesh in C++ and JS), each held by its top corners and pulled out at its bottom left corner, stiff in every mode, soft in shear, soft along x (`?scene=sbd`). PD's figures 4 and 5 (Bouaziz et al. 2014) are the default scenes of `cpu_pd`: a hanging cloth at 4, 20, 40 and 80 iterations a step, PBD's hanging higher with more and PD's the same, then a sheet sagging into a U on four Delaunay meshes from fine to coarse, sagging alike (`?scene=pd-iterations`, `pd-meshes`); `PdSolver` orders its rows by reverse Cuthill-McKee when that narrows the band, and the Delaunay triangulation uses the in-circle determinant (its cocircular ties had made the holes fall apart). VBD's figure 2 (Chen et al. 2024), with two ribbons for its two beams, is the default scene of `cpu_vbd`: clamps twist a pink and a blue ribbon round each other, three turns, into a coiled rope, their contacts as Offset Geometric Contact's energy in VBD's step with friction and no crossings (`?scene=vbd-ribbons`). AVBD's figure 5 (Giles et al. 2025) is the default scene of `cpu_avbd`: a flag held at two corners, blown by gusts, VBD at 20 iterations and AVBD at 5 and 20, the attachments AVBD's hard equality constraints (`VbdSpring::equality`), in white with an original emblem (`--flag-texture`, `?flagtexture=` for a picture of your own; `?scene=avbd-flag`). The meshless cloth paper's twisted sleeves (Yuan et al. 2009) are the default scene of `cpu_meshless_cloth`: a sleeve with no seam (`MeshlessCloth::wrap_columns`) twisted half a turn at each rim, in a tartan (`?scene=meshless-sleeve`). OGC's figure 10 (Chen et al. 2025) is the default scene of `cpu_ogc`: 10, 20 or 50 layers dropped onto a lying cylinder slide off onto the floor, one VBD cloth with OGC's contacts and displacement bounds, no crossings (`PaperScene::Solid::lying`, `backdrop_floor`; `?scene=ogc-layers`). IPC's figure 14 (Li et al. 2020) is the default scene of the new `cpu_ipc`: a mat twisted 8 turns by its clamped ends coils into a rope with no crossings (`?scene=ipc-twist`). The meshless FEM paper's figure 6 (Müller et al. 2004) is the default scene of `cpu_meshless_fem`: two bars stretched to 1.2 times, with Poisson's ratio 0.49 narrowing in the middle and keeping its volume, with 0 neither (`?scene=meshless-poisson`). First ESIC's figure 1 (Goldenthal et al. 2007): three 1 m square patches, each pinned at two corners 1 m apart, relax under gravity at 10 %, 1 % and 0.1 % permissible strain, in the figure's fabric with its label printed on it, or coloured by their stretch (V; the demos' viewer draws textures now). `opencloth/paper_scenes.h` and `web/app/paper_scenes.js`; the default scene of `cpu_esic` (P the ellipsoid scene) and of `web/WebGLOpenClothPaperScenes.html`. Fast projection has a `strain_limit` for it (C++ and JS): each edge held at l (1 + e), so a patch allowed 10 % sits at 10 % rather than springing back from 0 each step; 0, the default, keeps the old behaviour.
- **The GPU building blocks** (#74): scatter-add, a bitonic sort and its lower bounds, distance fields in 3D textures, checked against the CPU by `gpu_checks` and `web/test_gpu_blocks.html`.
- **The GPU textures window** in both apps: every float texture of a GPU method, coloured, with each texel's values.
- **One GLSL source for both apps**: `shaders/`, a folder per technique (`tools/embed_shaders.py`).
- **The GPU methods in the contact scenes** (#75): the drape, the spinning sphere and the funnel, with Coulomb's friction, in both apps; `OpenCloth_App --gpu-bench` measures them as `bench_solvers --part E` does the CPU methods.
- **All five contact scenes on the GPU** (#76, first step): the GPU textures hold any rectangle and several grids (the ribbon, the three layers), and the ribbon's held ends move on the GPU; the GPU self-collision comes next.
- **The GPU spatial hash** (#76, second step): the particles in cells hashed to slots, sorted by slot on the GPU with each slot's first, in both apps from the same shaders (`shaders/collision/hash.glsl`); `gpu_checks` and `web/test_gpu_blocks.html` check each particle's neighbours through it against all pairs. The self-collision builds on it next.
- **GPU PBD self-collision as the CPU's** (#76, third step): the CPU methods' self-collision (CollisionPass, step 2) in fragment shaders, after the solver in each substep: the close pairs (a vertex within the thickness of a triangle, an edge of an edge; `shaders/collision/proximity.glsl`, `proximity.cpp` line for line) found through the hash, pushed apart `iterations` times with the obstacles kept after each (`self_push.frag`), then the friction between the layers (`self_friction.frag`); in Jacobi form, as a fragment writes only its own particle. `opencloth::SelfCollision` (and the web app's) has the same Jacobi form (`jacobi`), and `gpu_checks` and `web/test_gpu_blocks.html` check the GPU against it. On in the contact scenes, with the CPU methods' settings; CCD, impact zones and untangling come later (#83).
- **The GPU self-collision's broad phase as the CPU's** (#76): `opencloth::HashBroadPhase` in fragment shaders (`shaders/collision/box_hash.glsl`): the cloth's vertices, triangles and edges entered into the cells their bounding boxes overlap (at most 8 each), sorted with each key's first; a particle tests only the primitives whose boxes overlap its own and its triangles' and edges', each pair in one cell (the lowest corner of the two boxes' overlap). It replaces the particles' hash with 27 cells of four spacings, whose every neighbour went to the proximity tests: the same contacts, fewer tests. In both apps (`gpu_blocks.h` `BoxHash`, `gpu_blocks.js`); the GPU checks unchanged.
- **The GPU self-collision searches once a substep** (#76): the pushes apart and the friction each searched the hash again from the same positions, five times a substep for the same contacts. Now one pass searches (`shaders/collision/self_gather.frag`, as the CPU's `Gather`) and keeps each particle's contacts as codes (the role, its own triangle or edge, the other primitive) in four textures, up to 15 and their number; the pushes and the friction test those again (`gathered_contacts`), the same contacts in the same order, as `ApplyGathered` loops over the gathered pairs. A particle with more searches again. One scan of the cells round a particle's triangles serves its three roles. The 3D field moved to texture unit 15 (units 8 to 11: the codes).
- **GPU Meshless Cloth** (#90): the meshless cloth in GLSL, in both apps (method 31) and the demo `glsl_meshless_cloth` (`demos/meshless_cloth_glsl`), on GPU Implicit Euler's passes as the soft body's tetrahedra are: `opencloth::MeshlessCloth` builds the shape functions and each node's cell stiffness once; each node's support and each particle's cells are index lists, the cells' 3 x 3 blocks three textures of block rows 2048 wide; `meshless_cloth/rotation.frag` finds each node's rotation by Higham's iteration, `meshless_cloth/assemble.frag` adds up the matrix's blocks R K R^T once a substep (one per pair of particles sharing a cell), and `implicit_euler/b.frag` and `multiply.frag` compiled with `CELLS` gather the forces from each particle's cells and the products from its blocks (`meshless_cloth/cells.glsl`; about 81 blocks a particle instead of 21 x 21 cells' in every product of the conjugate gradients: 3 times faster). `MeshlessCloth::StepGpu` and `core.MeshlessCloth.stepGpu` are the CPU twins (`--check N`, `checkGpu(N, 'mcloth')`; 0.5 µm after 1 step, 30 µm after 10); run to convergence the twin equals the CPU method's PCG step to 1e-11 m. The web app's GPU Corotated FEM, Meshless Cloth and their soft body share one matrix-free step now (`matrixFreeStep`), and `common/lists.glsl` is included outside the `#ifdef`s in b.frag and multiply.frag (an include is put in once, so the second variant lost it).
- **CCD on the GPU** (#92): with CCD on, the displacement bounds off and the proximity tests, every GPU cloth method runs the collision settings' resolve passes of continuous collision detection after each substep's self-collision, in both apps: `shaders/collision/ccd.glsl` is `core/src/ccd.cpp`'s vertex-triangle and edge-edge tests in float (the points relative to the pair's first; "close at a root" 10 µm + 5 % of the thickness), `self_ccd.frag` the broad phase of the paths built again and each particle moved by the mean of its contacts' pushes (the force-based methods' velocities given the moves). `gpu_checks` and `web/test_gpu_blocks.html` check the tests against the CPU's on 4,096 motions (every CPU hit found, on the same side) and `gpu_checks` the passes on contact scene 5's layers (21 crossings, 0 after one pass). The impact zones and the fail-safe are #93 and #94.
- **Rigid impact zones and the fail-safe on the GPU** (#93): after the CCD passes, in both apps, the particles of the pairs still passing through each other join zones (`zone_label.frag`: each takes the least label of itself and its crossing partners, then its label's label), each zone's mass, centre, motion, angular momentum and inertia are summed by drawing a point per particle into its root's texel with additive blending (`zone_sum.vert`; the web app needs EXT_float_blend, else the fail-safe alone), and each zone moves rigidly (`zone_move.frag`, `SelfCollision::MoveZones`), 2 rounds; then 2 rounds of the fail-safe put every free particle still crossing back to its start (`zone_failsafe.frag`). `gpu_checks` moves scene 5's middle layer half through the bottom one: with no CCD passes the GPU's zones take 354 particles (the CPU's one zone 353), rigid to 2e-7 m, and no crossing is left. The "impact zones (#93)" checkbox sits under the GPU methods' CCD. Also fixed: the force-based methods' CCD pass drew with its obstacle field's 3D sampler on unit 0 (an invalid draw: no CCD there), and a zones' labels pass before the first search.
- **Untangling on the GPU** (#94): with "untangle (#94)" on (the CPU methods' setting, under the GPU methods' CCD checkbox), every 10 frames (every frame while tangled) the GPU counts the cloth's edge-triangle crossings where it is (`untangle.frag` with `COUNT`, read back; the same test as `CountIntersections`), and while there are any, each substep's self-collision (and OGC's contacts in the solvers) is replaced by 4 passes of Volino and Magnenat-Thalmann's intersection contour minimization (SIGGRAPH 2006, `collision/icm.glsl`): each crossing moves its edge and triangle apart by a tenth of the spacing along the direction that shortens the intersection contour, each particle taking the mean of its crossings' moves. `gpu_checks`: a bump of scene 5's middle layer pushed through the bottom one (48 crossings, the GPU counting 48) is untangled in 6 passes. A contour across the whole cloth, from border to border, is not: there contour minimization has no direction to go (the method's known limit), and the crossings stay. Also: `gpu_cloth::Program` now prints link errors (a function declared and never defined said nothing before).
- **Meshless cloth** (#90): a meshless method for the cloth itself, after Yuan, Chen and Gagalowicz, "Meshless Virtual Cloth" (MIRAGE 2009) and their MLPG paper (CMES 2008): method 15 of both apps (the GPU methods are 16 to 30 now), the demo `cpu_meshless_cloth`, `opencloth::MeshlessCloth` and `core.MeshlessCloth`. The cloth is a Kirchhoff-Love thin shell; its displacement is interpolated by radial basis functions (multiquadric) with a quadratic polynomial in its own (u, v) plane, so a flat cloth is no problem (Meshless FEM's 3D fit needs a solid). Membrane and bending come from one continuum (Cirak et al.'s linear strains, E t and the thickness), integrated over each particle's cell with 3 x 3 Gauss points; each cell is turned by its particle's rotation (Higham's iteration on the deformation gradient at the particle); implicit Euler with block-Jacobi PCG on R K R^T. The block matrix and its PCG are one helper now, shared with Corotated FEM (`opencloth/block_sparse.h`, `core.blockPattern` and `core.blockJacobiPcg`). `test_meshless_cloth`: the shape functions reproduce quadratics with their derivatives to 1e-14, a rigid motion makes no force, a clamped strip bends within 4 % of q L^4 / (8 D). The JavaScript port is within 25 µm of the C++ after 60 steps (float positions).
- **GPU Corotated FEM on tetrahedra** (#81, B): GPU Corotated FEM (method 29) now also simulates the soft body, as the CPU Corotated FEM does: the body's tetrahedra (Müller, Dorsey, McMillan, Jagnow and Cutler, SCA 2002; Erleben et al., "Physics-Based Animation", chapter 10) in GLSL, in both apps and the demo `glsl_corotated_fem_tets` (`demos/fem_tets_glsl`, the 0.1 demo's beam). The particles and the tetrahedra are a texel each (their corners, Dm^-1's columns and volume); `fem/tet_rotation.frag` finds each one's rotation once a step (`polar_rotation3` in `common/rotation.glsl`, on the Jacobi eigen solver now shared with GPU VBD in `common/eigen.glsl`); `implicit_euler/b.frag` and `multiply.frag` compiled with `TETS` have each particle gather its tetrahedra from an index list (`fem/tetrahedra.glsl`: f = -R K (R^T x - X), and R K R^T w, nothing stored), on GPU Implicit Euler's conjugate gradients and integration. `opencloth::ListCorotatedFem` and `core.ListCorotatedFem` are the CPU twins (`--check N`, `checkGpu(N, 'tets')`); fully converged the C++ twin equals `CorotatedFem`'s steps to 1e-14 m (`test_corotated_fem`). GPU Implicit Euler's conjugate gradients are one CPU function for the twins now (`opencloth::GpuConjugateGradients`, `core.gpuConjugateGradients`).
- **GPU Meshless FEM** (#81, A): the CPU Meshless FEM (Müller et al., SCA 2004) in GLSL, in both apps (method 30) and the demo `glsl_meshless_fem` (the 0.1 demo's block), the first GPU method that is not on a grid. Index lists in textures (`shaders/common/lists.glsl`, `IndexLists` in `gpu_cloth.h`, `indexLists()` in `gpu_method.js`): a body's particles a texel each, and per particle a list of vec4 items, so a shader loops over its own list and nothing is added into another particle's texel. Each phyxel's neighbours and each particle's holders (the phyxels it is a neighbour of) are such lists, with the moving least squares' vectors in their items: `meshless/stress.frag` fits each phyxel's F, `meshless/forces.frag` has each particle gather its forces, `move.frag` and `velocity.frag` are leapfrog's two halves. `GpuCloth::CreateBody()` lays out any body, and its normals come from each particle's surface triangles, a list too (`common/mesh_normals.frag`). `opencloth::ListMeshlessFem` and `core.ListMeshlessFem` are the CPU twins (`--check N`, `checkGpu(N, 'meshless')`); the C++ twin equals `MeshlessFem`'s steps to 1e-14 m.
- **GPU Corotated FEM** (#52): the CPU Corotated FEM's cloth (Etzmuss, Keckeisen and Strasser, Pacific Graphics 2003) in GLSL, in both apps (method 30) and the demo `glsl_corotated_fem` (`demos/implicit_glsl` built with `OPENCLOTH_FEM`), on GPU Implicit Euler's solver, as Rodriguez-Navarro and Susin's own GPU FEM (VRIPHYS 2006): `fem/rotation.frag` finds each triangle's rotation once a step (the polar decomposition, `common/rotation.glsl`, now shared with GPU PD); `implicit_euler/b.frag` and `multiply.frag` compiled with `FEM` add each particle's corotated membranes (`fem/membrane.glsl`, the element stiffness from the rest shape's textures, no matrix stored) to the right-hand side and the product; plain conjugate gradients. `GridImplicitEuler` with `fem` (core and web) is the CPU twin, `--check N` and `checkGpu(N, 'fem')`; fully converged it equals `opencloth::CorotatedFem`'s step (2e-8 m after 30 steps). The rest shapes in JS are one function now, `core.gridTriangleRests`.
- **Shaders compiled before the first steps, with a notice**: a GPU method's first steps used to wait for the driver to compile all its passes, with nothing on the screen to say so. Now "Compiling shaders..." is written on the screen while they compile, from the first frame (the C++ app and the demos; the demos also in the window title; the web pages from their first paint), and the steps start once they are done. The C++ app compiles every GPU method's shaders in the background, a few each frame (on the driver's threads where it has `KHR_parallel_shader_compile`), keeping the programs' binaries in memory (`demos/common/gpu_precompile.h`), so switching to another GPU method loads them rather than compiling. The web app does the same with three.js's `compileAsync` where the browser compiles in parallel, and skips three.js's shader error check (which waits for each compile) unless the page has `?debug`. Each GPU method prints how long its shaders and first step took to the console.
- **GPU AVBD** (#79, B): augmented vertex block descent (Giles, Diaz and Yuksel, SIGGRAPH 2025) in GLSL, in both apps (method 29) and the demo `glsl_avbd` (`demos/vbd_glsl` built with `OPENCLOTH_AVBD`), as the CPU AVBD: the structural and shear springs hard (an inextensible cloth, l <= rest), the bending springs ramped up to their ks, each particle's contact a hard inequality with the friction cone. Each spring belongs to the particle at its start (6 slots); its penalty k, multiplier lambda and error at the start, and each contact's, live in textures (`shaders/vbd/avbd.glsl`), warm started once a substep and updated after each iteration (the dual step) by `vbd/avbd_springs.frag` and `vbd/avbd_contacts.frag`. The solve is `vbd/solve.frag` compiled with `AVBD` (16 textures, WebGL 2's least, so the obstacles' push out is a pass of the VBD solve after the iterations). 20 substeps of 2 iterations. `GridVbd` with `augmented` (core and web) is the CPU twin: `--check N` (`--soft`, `--stvk`) and `checkGpu(N, 'avbd')`.
- **GPU VBD** (#79, A): vertex block descent (Chen, Liu, Yang and Yuksel, SIGGRAPH 2024) in GLSL, in both apps (method 28) and the demo `glsl_vbd`, with the CPU VBD's energies: the springs with their Rayleigh damping, or StVK triangles (`StvkVertex` and `ProjectPositiveSemidefinite` ported to GLSL, `shaders/vbd/stvk.glsl`) with the bending springs; the mouse a zero-length spring; each particle's contact found at y (`vbd/contacts.frag`) as a penalty with smoothed friction. The particles are coloured (i + 2j) mod 5, five colours where the roadmap had nine: no spring or triangle of the grid has two particles of a colour, so one pass a colour (`vbd/solve.frag`) moves them all, each by a Newton step on its 3 x 3 block. Starts from y (the CPU VBD's default is adaptive), no Chebyshev (the apps leave it off); GPU PBD's self-collision after the solve. `opencloth::GridVbd` (core) and `core.GridVbd` (web) are the same on the CPU: `--check N` (`--stvk`) and `checkGpu(N, 'vbd')`. The quads' triangle rest shapes are now shared by GPU PD and GPU VBD (`GridTriangleRests`).
- **GPU PD** (#80): projective dynamics (Liu et al. 2013; Bouaziz et al. 2014) in GLSL, in both apps (method 27) and the demo `glsl_pd`, with the CPU PD's constraints: the springs, or each triangle's strain with the bending springs. The CPU factors the global step's matrix once; a fragment pass cannot run its substitutions, so each iteration is one pass (`shaders/pd/iterate.frag`) that does the local projections and one Jacobi sweep of the global step at once, then Chebyshev's blend with the iterate before last (Wang, SIGGRAPH Asia 2015), its spectral radius by default a bound computed from the masses, h and the weights. y is GPU PBD's prediction pass, which now also takes the mouse as a spring force. `opencloth::GridPd` (core) and `core.GridPd` (web) are the same on the CPU: `--check N` (`--strain`) and `checkGpu(N, 'pd')`; `--check` also shows one step of `GridPd` converging to `PdSolver`'s as the iterations grow. The grid's triangles are now shared by GPU SBD and GPU PD (`opencloth/grid_triangles.h`, `shaders/common/triangles.glsl`).
- **GPU SBD** (#78): strain based dynamics (Müller, Chentanez, Kim and Macklin, SCA 2014; Movania, Game Engine Gems 3) in GLSL, in both apps (method 26) and the demo `glsl_sbd`: each triangle's stretch along the warp and the weft, its shear and optionally its area, as the CPU SBD projects them, then PBD's triangle bending on the row and column triples. A fragment writes only its own particle, so the triangles go in 8 groups that share no particle (the quads of one column and row parity, one of their two triangles) and the triples in 6 (one direction, the start's coordinate mod 3), one pass a group (`shaders/sbd/`): every corner of a triangle computes its projection from the same texels and keeps its own corner, the CPU's sweep in another order; or Jacobi, one pass an iteration, the corrections averaged. Each quad's triangles' Q⁻¹ and each triple's rest distance are textures. The prediction and the friction are GPU PBD's passes, with PBD's velocity damping (not its pull towards the rigid motion); GPU PBD's self-collision keeps the layers apart. `opencloth::GridSbd` (core) and `core.GridSbd` (web) are the same on the CPU: `--check N` (`--jacobi`) and `checkGpu(N, 'sbd')`.
- **GPU XPBD** (#78): extended position based dynamics (Macklin, Müller and Chentanez, MIG 2016; "small steps", Macklin et al., SCA 2019) in GLSL, in both apps (method 25) and the demo `glsl_xpbd`: the grid's springs as constraints with compliance 1/ks and damping -kd/ks, their multipliers in two textures. A fragment writes only its own particle, so the springs go in the 12 groups that share no particle (the 6 spring directions split by column or row, as GPU IMEX's damping), one pass each (`shaders/xpbd/group.frag`): the CPU XPBD's sweep in another order; or Jacobi, one pass an iteration (`xpbd/jacobi.frag`), under-relaxed. The prediction and the friction are GPU PBD's passes, and GPU PBD's self-collision on the positions keeps the layers apart. `opencloth::GridXpbd` (core) and `core.GridXpbd` (web) are the same on the CPU: `--check N` (`--jacobi`) and `checkGpu(N, 'xpbd')`. The CPU XPBD no longer makes a spring of ks 0 a rigid constraint (the bending springs when the triangle bending takes their place).
- **Longer GPU contact lists** (#76): the desktop's search draws each particle's contacts into the 8 layers of one texture array at once (`glFramebufferTextureLayer`), up to 31 codes instead of 15, so the crowded particles of a pile or a sphere scene no longer search again in every pass; the web app keeps four textures (three.js draws no array layers), `#define LIST_TEXTURES` before the same shaders. `--gpu-bench` adds the most contacts a particle had and the most particles over the lists (read through a pixel buffer a search later, so the GPU never waits).
- **Self-collision for the GPU's force-based methods** (#76): GPU Mass Spring Verlet, Explicit and Semi-implicit Euler, Midpoint, RK4, Implicit Euler and IMEX keep the layers apart on the velocities, as the CPU's force-based methods (`CollisionPass::GatherAhead`, `ApplyVelocities`; Bridson, Fedkiw and Anderson 2002): at the frame's start and every `regather` substeps the pairs gathered ahead (where the velocities and gravity take the particles, `shaders/collision/self_ahead.frag`; the box hash of the paths; the search within twice the thickness), then after each substep 4 sweeps (`self_velocity.frag`) stop each pair's approach at the thickness, inelastic, with Coulomb friction, where the pair is now. `gpu_self_collision.h` (velocity mode) through substep hooks of the solvers' Step, the web app's `VelocitySelf`; `gpu_checks` and `web/test_gpu_blocks.html` check the sweeps against `CollisionPass::ApplyVelocities`. On with self-collision (the contact scenes), with the CPU methods' settings; no CCD fail-safe on the GPU yet (#83).
- **GPU Explicit Euler and GPU Semi-implicit Euler** (#77): the 0.1 demos' mass-spring cloth with explicit and semi-implicit Euler in GLSL, one pass a substep, in both apps and the demos `glsl_explicit_euler` and `glsl_semi_implicit_euler`; `opencloth::GridExplicitEuler` computes the same on the CPU (`--check N`). The mass-spring force (`shaders/mass_spring/forces.glsl`) and the obstacles' response with a velocity (`collision/respond.glsl`) are shared with GPU Mass Spring Verlet and GPU Implicit Euler.
- **GPU Midpoint and GPU RK4** (#77): the 0.1 demo ExplicitEuler's other two integrators in GLSL, one pass a stage (`shaders/explicit_euler/stage.frag`: the next state to evaluate and the running sum in four render targets), in both apps and the demos `glsl_midpoint` and `glsl_rk4`; `opencloth::GridExplicitEuler` computes the same on the CPU with `IntegrateMidpoint` and `IntegrateRK4`.
- **GPU IMEX** (#77): the 0.1 demo OpenCloth_IMEX (Desbrun, Schröder and Barr, GI 1999) in GLSL, in both apps and the demo `glsl_imex`. The CPU factors the filter M + h² L once; a fragment shader cannot back-substitute, so the GPU solves it by conjugate gradients from the last substep's solution, with GPU Implicit Euler's passes (the reductions now shared: `demos/common/gpu_reduce.h`). The springs' exact damping, one spring after another on the CPU, runs as 12 passes of groups of springs that share no particle; the corrector's centre of mass, angular momentum and inertia come from reductions. `opencloth::GridImex` computes the same on the CPU (`--check N`).
- **Auto substeps follow the cloth as it folds**: the springs' largest rates depend on their directions, and a folded cloth (a corner flat on the floor under its neighbours, the pile in the funnel) lines several springs of a particle up, above the rates of the cloth at the start, so a stable step stopped being one (GPU Midpoint blew up in contact scene 4). `opencloth::SpringRateFollower` estimates them again every 4 steps at the current positions (10 power iterations from the last top modes); the CPU's explicit Euler (midpoint, RK4), semi-implicit Euler and Verlet and the GPU's mass-spring methods follow them, the GPU from positions read back every 4 steps. In both apps.

## What is new in 0.5

0.5 (23 December 2026, tag [`v0.5`](https://github.com/mmmovania/opencloth/releases/tag/v0.5)) brings robust contact: benchmark scenes for every CPU method, one collision pass they all share, and incremental potential contact, in the core, both apps and the browser.

- **Contact benchmark scenes** (#64): drape on a sphere, cloth on a rotating sphere, twisted cloth, cloth through a funnel and three layers on a rotating sphere, the same for every CPU method, in the core, both apps' scene menu and `bench_solvers --part E`.
- **One collision pass for every CPU method**, in both apps' Collision panel: self-collision and CCD with rigid impact zones (#36), predictive contacts for PBD, XPBD and SBD (#34), untangling of a cloth already through itself (#37), and for the force-based methods impulses on the velocities in every substep with the close pairs gathered again every few substeps. Debug drawing of the close pairs, the zones, the untangling and the BVH.
- **Incremental potential contact** (#66; Li et al. 2020, C-IPC 2021): method 14 of both apps, with lagged friction, spinning spheres, ellipsoids and meshes as obstacles, and the cloth's thickness.
- **Fixes found by the scenes:** IMEX's pinned particles and damping (it blew up on the twisted ribbon and stuck in the funnel), PBD's damping per 1/60 s and no velocity damping in the contact scenes (its cloth slid off the spinning sphere), PBD on XPBD's springs, and the position-based methods' friction on the whole push of their constraints and of the layers above (their stacked layers slid off the spinning sphere).
- **Results:** no method's cloth passes through itself in any scene, and none blows up; see the [Contact Benchmarks](https://github.com/mmmovania/opencloth/wiki/Contact-Benchmarks) page.

<details>
<summary><b>What was new in 0.45</b></summary>

0.45 (20 December 2026, tag [`v0.45`](https://github.com/mmmovania/opencloth/releases/tag/v0.45)) brings six newer solvers to the core, both apps and `demos/`, and compares every method on the same scenes.

- **XPBD** and small steps (#31; Macklin et al. 2016, 2019): the mass-spring methods' springs as constraints with their real stiffness, so the cloth stretches as much as its springs say whatever the iterations (6.3 % on the hanging cloth, as implicit Euler on the same springs, where PBD goes from 39 % to 2 % as it is given 5 to 100 iterations). In the core, both apps and `demos/xpbd`, with self-collision as an option.
- **Strain based dynamics** (#61; Müller et al. 2014, after the author's Game Engine Gems 3 chapter): PBD on each triangle's or tetrahedron's strain tensor, so a cloth can be soft across its weft and stiff along its warp, or keep its area while it shears. In the core, both apps and `demos/sbd`.
- **Vertex block descent** (#32; Chen et al. 2024): implicit Euler's step as the minimum of the incremental potential, found one particle at a time by a Newton step on its own 3 x 3 block, the particles coloured so that those of a colour are independent. On the mass-spring springs or StVK triangles and tetrahedra, with Rayleigh damping, Chebyshev acceleration and contacts as penalty energies with friction; a converged step is the minimum Newton's method finds, to 1e-14 m. In the core, both apps (with the colours under Display) and `demos/vbd`.
- **Augmented vertex block descent** (#62; Giles, Diaz and Yuksel 2025): VBD with an augmented Lagrangian. A spring can be hard (|x_a - x_b| <= rest: the cloth is inextensible but folds freely), a stiff spring's stiffness ramps up to its own so that it converges (springs of 10^7 N/m make VBD's cloth gain energy; AVBD's never does), and contacts are hard with the Coulomb friction cone (a particle on a slope gentler than its friction holds still, one on a steeper slope slides as g (sin - mu cos) says). In the core (`VbdSolver::augmented`), both apps ("AVBD") and `demos/avbd`.
- **Projective dynamics** (#33; Liu et al. 2013, Bouaziz et al. 2014): implicit Euler's step by a local step, each spring projected to its rest length and each triangle or tetrahedron to its nearest rotation, and a global step, one linear system whose matrix never changes and is factored once (the banded Cholesky factorization IMEX uses). On the springs a converged step is VBD's to 1e-14 m: two solvers, one minimum. Chebyshev acceleration (Wang 2015) as an option. In the core, both apps and `demos/pd`.
- **Inextensible cloth by fast projection** (#63; Goldenthal, Harmon, Fattal, Bercovier and Grinspun 2007, "ESIC"): the warp and weft edges are not springs but constraints, |x_b - x_a|^2 / l - l = 0. After the other forces have moved the cloth (shear and bending springs, implicitly or explicitly), fast projection takes the shortest steps back onto the constraints, each a Newton step with one sparse (banded Cholesky) solve, until every edge is within the permissible strain: 0.1 % in about one step per substep, converging quadratically. A step that does not converge is taken again as two halves, as the paper suggests, and a backtracking line search (not in the paper) keeps the iterations going downhill near a taut row. In the core, both apps ("ESIC", with the constraint forces under Display) and `demos/esic`.
- **The timing plot** compares every method side by side, a horizontal bar each with its time per step, in both apps; `OpenCloth_App --compare N` runs them all in turn.
- **The 0.1 demos have left the repository**: every method in them is in the core, the apps and `demos/`. They are in the [`v0.4` tag](https://github.com/mmmovania/opencloth/tree/v0.4/v0.1_demos).
- **The solvers compared** (#60): `bench_solvers` runs every CPU method on fixed scenes. Its four comparisons:
  - the apps' defaults on the ellipsoid scene;
  - the springs' methods on one equation against an RK4 reference, error against cost;
  - stretch against cost for the inextensible methods;
  - cost against resolution.
  `tools/plot_solver_comparison.py` draws the first two plots. In both apps the Timing window has a Stretch tab next to the time per frame. Results and what they mean: the [Solver Comparison](https://github.com/mmmovania/opencloth/wiki/Solver-Comparison) page.

</details>

<details>
<summary><b>What was new in 0.4</b></summary>

Every 0.1 method is now on the core, in both apps and with a short demo, checked against the 0.1 demo it comes from.

- **Semi-implicit Euler**, with its region of stability, and **IMEX** (Desbrun et al. 1999, its filter factored once by a banded Cholesky factorization).
- **Soft bodies:** a beam of tetrahedra in both apps, simulated by every CPU method.
- **Corotated FEM** for tetrahedra and for cloth triangles, and **meshless FEM** (Müller et al. 2004), each with a debug view of its elements under Display.
- **Wind:** a force on every triangle, with gusts, for every CPU method.
- **A shared energy layer** (`opencloth/energy.h`): springs, bending, triangle and tetrahedron elements, each with energy, gradient, Hessian and constraint form, for the solvers of 0.45.

**0.4 is the last release with the 0.1 demos.** From 0.45 on, `v0.1_demos/` and `opencloth_v0.1.sln` are no longer in the repository; every 0.1 method lives on in the core, the apps and `demos/`. The original demos stay available in the [`v0.4` tag](https://github.com/mmmovania/opencloth/tree/v0.4/v0.1_demos) (and in `v0.1`, as first written).

</details>

<details>
<summary><b>What was new in 0.3</b></summary>

- **Collision in the core:** one contact representation for every solver, a refitted BVH and a spatial hash (with a benchmark), vertex–triangle and edge–edge proximity, continuous collision detection and a fail-safe, all tested in both precisions; the stability tests count self-intersections after every step, and the methods with self-collision must have none. See the [Collision](https://github.com/mmmovania/opencloth/wiki/Collision) page.
- **Self-collision:** "PBD + self-collision" in both apps, with the BVH shown, and `demos/self_collision` with ten scenes: a falling ribbon, a cloth on a spinning sphere, ten sheets, cloth on cloth, twisting ribbons, a ribbon sling, a table and a torus. Stacks hold: close pairs are kept apart inside PBD's iterations, with Coulomb friction between layers. Also in the browser ([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothSelfCollision.html)).
- **Meshes and distance fields** as obstacles: triangle meshes from OBJ files, which catch a particle passing through a thin wall in one step, and signed distance fields from a function or a mesh; a table or a torus in both apps.
- **GPU methods in GLSL:** GPU PBD (Green, GDC 2003), GPU Mass Spring Verlet and GPU Implicit Euler (Rodriguez-Navarro and Susin, VRIPHYS 2006), in both apps, as C++ demos and as web pages.
- **Stable steps and stability plots:** auto substeps from the springs' stiffest modes, and each integrator's region of stability with the cloth's modes.
- **Double precision** by default in the core, with every test in both precisions.
- **The web app** has everything the C++ app has, the collision code included (`web/app/collision.js`).

</details>

The full list, and the changes of 0.2 and 0.1, are in the [release history](https://github.com/mmmovania/opencloth/wiki/Release-History).

## Publications using OpenCloth

- M. Vo, S. G. Narasimhan and Y. Sheikh. [Texture Illumination Separation for Single-shot Structured Light Reconstruction](http://ieeexplore.ieee.org/xpl/articleDetails.jsp?arnumber=7121014). *IEEE Transactions on Pattern Analysis and Machine Intelligence*, June 2015.
- M. Vo, S. G. Narasimhan and Y. Sheikh. [Separating Texture and Illumination for Single-Shot Structured Light Reconstruction](https://www.cs.cmu.edu/~ILIM/projects/IL/TextIllumSep/papers/CCD14.pdf). *IEEE Conference on Computer Vision and Pattern Recognition (CVPR) Workshops*, June 2014.
- Li Hanwen and Yi Wan. [An object-oriented system for dynamics-based 3D cloth simulation](http://ieeexplore.ieee.org/xpl/login.jsp?tp=&arnumber=6221705). *IEEE International Conference on Information Science and Technology (ICIST)*, March 2012.
- Stephen Spinks. [Mass Spring Particle Systems](http://www.stephenspinks.com/project.html). BSc (Hons) final year report, University of Glamorgan, May 2012.

## Citation

If you find this project useful in your research, please consider cite:

```bibtex
@misc{opencloth,
    title={OpenCloth},
    author={Muhammad Mobeen Movania},
    howpublished = {\url{https://github.com/mmmovania/opencloth}},
    year={2026}
}
```

## Contributing

Bug reports, questions and pull requests are welcome on the [issue tracker](https://github.com/mmmovania/opencloth/issues). Planned work is on the [roadmap](https://github.com/mmmovania/opencloth/wiki/Roadmap).

The tests make sure new methods do not break existing ones: every solver is checked against values recorded from the 0.1 demos, and every method is run without a window and checked for NaNs, bounded energy, settling and, with self-collision, the cloth never passing through itself (`core/tests`, and `web/app/test_collision.mjs` and `web/app/test_stability.mjs` for the web app). Run them with `sh tools/check.sh`, or let git run them before every commit:

```sh
git config core.hooksPath tools/hooks      # once per clone; needs CMake on the PATH
```

The hook builds the core and runs its tests (about 10 s once built) when a commit changes code, and the web app's test (with Node.js) when it changes the web app; it runs for patches applied with `git am` too. `git commit --no-verify` skips it once. To remove the hook, use the following command.

```
git config --unset core.hooksPath
```

## License

OpenCloth is released under the [BSD 2-Clause License](LICENSE). The libraries in `dep/` keep their own licences: GLEW (modified BSD), GLM (MIT), GLFW (zlib/libpng), Dear ImGui (MIT) and ImPlot (MIT).

_Last modified: 1 January 2027_
