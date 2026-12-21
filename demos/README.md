# Demos on the core

One short program per method of `opencloth_core`: a window, the solver step and the mouse, and nothing else. Each `main.cpp` is meant to be read from top to bottom; it shows how the core's pieces make up one method. For sliders, plots and switching between methods, use the [OpenCloth app](../app/README.md).

| Demo | Method | Step (each 1/60 s) |
|---|---|---|
| [explicit_euler](explicit_euler/main.cpp) | Mass-spring, explicit (forward) Euler | 48 substeps: forces, `IntegrateExplicitEuler`, collisions, strain limiting |
| [semi_implicit_euler](semi_implicit_euler/main.cpp) | Mass-spring, semi-implicit (symplectic) Euler | 24 substeps: forces, `IntegrateSemiImplicitEuler`, collisions, strain limiting |
| [verlet](verlet/main.cpp) | Mass-spring, position Verlet | 24 substeps: forces, `IntegrateVerlet`, collisions, strain limiting on positions |
| [implicit_euler](implicit_euler/main.cpp) | Mass-spring, implicit (backward) Euler (Baraff & Witkin) | 2 substeps: forces, `ImplicitEuler::Step` (conjugate gradients), collisions, strain limiting |
| [imex](imex/main.cpp) | Mass-spring, implicit-explicit (Desbrun, Schröder and Barr 1999) | 8 substeps: forces, `Imex::Step` (the forces filtered through M + h^2 L, factored once; the added rotation removed), collisions, strain limiting |
| [corotated_fem](corotated_fem/main.cpp) | Corotated linear finite elements: the 0.1 demo's beam of 450 tetrahedra (key 1), or the cloth as 800 triangle membranes (key 2, Etzmuss et al. 2003) | Implicit Euler (`CorotatedFem::Step`: each element's rotation from the polar decomposition, K' = R K R^T assembled, conjugate gradients), collisions; Space toggles stiffness warping, P plasticity |
| [meshless_fem](meshless_fem/main.cpp) | Meshless finite elements (Müller et al. 2004): the 0.1 demo's block of 10 x 5 x 5 phyxels, held at one end | Leapfrog (`MeshlessFem::Step`: each phyxel's J from its ten nearest neighbours by moving least squares, strain, stress, elastic and volume forces), the ground; L the neighbour links, J each phyxel's J |
| [wind](wind/main.cpp) | The cloth in the wind, after the 0.1 demo `OpenCloth_ExplicitEuler_Wind`, with an aerodynamic force on every triangle and gusts | Explicit Euler with `ComputeWindForces` (`opencloth/wind.h`) through `ForceParams::external`; W wind, G gusts, arrows its direction and speed |
| [pbd](pbd/main.cpp) | Position based dynamics (Müller et al.) | `PbdSolver`: `Predict`, `Project` (10 iterations), the ellipsoid, `Finish` |
| [xpbd](xpbd/main.cpp) | Extended position based dynamics (Macklin et al. 2016, 2019) on the springs of the mass-spring demos | `XpbdSolver`: `Predict`, `Project` (compliance 1/ks, Lagrange multipliers), the ellipsoid with friction, `Finish`; Up/Down the iterations, Left/Right the substeps, the largest stretch in the title |
| [sbd](sbd/main.cpp) | Strain based dynamics (Müller et al. 2014; Game Engine Gems 3): each triangle's stretch along the warp and the weft, shear and area as PBD constraints | `SbdSolver`: `Predict`, `Project` (10 iterations), the ellipsoid, `Finish`; U and V soften the warp or the weft, S the shear, A keeps the area |
| [vbd](vbd/main.cpp) | Vertex block descent (Chen et al. 2024) on the springs of the mass-spring demos, or StVK triangles (key M) | 10 substeps: `VbdSolver`: `Predict`, the ground's and the ellipsoid's contacts at `Inertia()` as penalty energies, `Solve` (2 sweeps over the colours, a Newton step per particle, Chebyshev acceleration: key C), what is still inside pushed out, `Finish`; Up/Down the iterations, the colours and the largest stretch in the title |
| [avbd](avbd/main.cpp) | Augmented vertex block descent (Giles et al. 2025): the structural and shear springs hard, an inextensible cloth (key I), hard contacts with friction | 20 substeps: `VbdSolver` with `augmented`: `Predict` (the multipliers warm started), the contacts at `Inertia()`, `Solve` (2 sweeps over the colours, each followed by the dual step), what is still inside pushed out, `Finish`; Up/Down the iterations, the largest stretch in the title |
| [pd](pd/main.cpp) | Projective dynamics (Liu et al. 2013; Bouaziz et al. 2014) on the springs of the mass-spring demos, or strain constraints on the triangles (key M) | 10 substeps: `PdSolver`: `Predict` (the matrix factored the first time), `Solve` (2 local and global steps), the ground and the ellipsoid with friction, `Finish`; Up/Down the iterations, C the Chebyshev acceleration, the largest stretch in the title |
| [esic](esic/main.cpp) | Efficient simulation of inextensible cloth (Goldenthal et al. 2007): the warp and weft edges as constraints, held by fast projection; shear and bending springs | 10 substeps: `FastProjectionSolver::Step` (the forces, fast projection, the ground and the ellipsoid with friction last); T cycles the permissible strain (10 %, 1 %, 0.1 %, 0.01 %), E the springs between implicit and explicit Euler, the largest strain, projection steps and halvings in the title |
| [self_collision](self_collision/main.cpp) | PBD with self-collision (continuous collision detection, the 0.1 CCD demo on the core) | 1 or 2 substeps: `Predict`, `SelfCollision::Gather` (the pairs of cloth closer than twice the thickness), ten iterations of the constraints, the ground, the obstacles (a sphere or ellipsoid, capsules) and `ApplyGathered`, then Coulomb friction (ground, obstacle, between layers), `SelfCollision::Resolve` from where the particles were to where PBD put them, `Finish`. Scenes (keys 1 to 9 and 0, or `--scene N`): a falling ribbon coiling into a pile, a cloth on a spinning sphere, ten sheets falling onto a sphere, a small cloth falling onto another held at its corners, a twisting ribbon (both ends held in place, the bottom turned), a ribbon braided between two cylinders turning opposite ways, a cylinder that drops into a ribbon sling and winds it up, the cloth on the ellipsoid to fold by dragging, a cloth on a table (a triangle mesh collider) and a cloth on a torus (a signed distance field built from its mesh). B shows the BVH, V picks its level, R restarts; the title shows the step's time. The same ten scenes in WebGL: `web/WebGLOpenClothSelfCollision.html`, which also has the four contact benchmark scenes (11 to 14, `opencloth/contact_scenes.h`) |
| [pbd_glsl](pbd_glsl/main.cpp) (`OpenCloth_PBD_GLSL(GPGPU)`) | Position-based Verlet in GLSL fragment shaders, after Simon Green, "Stupid OpenGL Shader Tricks", NVIDIA, GDC 2003 (itself after Jakobsen, "Advanced Character Physics", GDC 2001) | On the GPU, 4 substeps: 1 integrate pass, 20 constraint passes (Jacobi, structural, shear and bending neighbours, the ground and the ellipsoid), then a normals pass; drawn from the textures. `opencloth::JacobiVerlet` is the same on the CPU |
| [spring_verlet_glsl](spring_verlet_glsl/main.cpp) (`OpenCloth_MassSpring_Verlet_GLSL(GPGPU)`) | Mass-spring cloth and position Verlet in GLSL fragment shaders, after the 0.1 demo `OpenCloth_Verlet_GLSL(GPGPU)` | On the GPU, 24 substeps of 2 passes: forces and Verlet (12 springs per particle on the grid), then strain limiting and contact into two textures at once; a normals pass; drawn from the textures. `opencloth::GridSpringVerlet` is the same on the CPU |
| [implicit_glsl](implicit_glsl/main.cpp) (`OpenCloth_ImplicitEuler_GLSL(GPGPU)`) | Mass-spring cloth, implicit (backward) Euler in GLSL fragment shaders, after Rodriguez-Navarro and Susin, "Non structured meshes for Cloth GPU simulation using FEM", VRIPHYS 2006 | On the GPU, 2 substeps: b, then 50 conjugate gradient iterations of three passes each (A p from the springs' 3x3 blocks, one reduction of four dot products, one update into three textures), the colliders, 4 passes of strain limiting; drawn from the textures. `opencloth::GridImplicitEuler` is the same on the CPU |

All of them show the scene of the 0.1 demos: a 4 m cloth of 20 × 20 quads held at two corners, falling onto an ellipsoid and the ground. A particle pushed out of the ellipsoid slides along it with a little friction. [common/viewer.h](common/viewer.h) has the rest: the GLFW window, the camera, drawing lines with OpenGL 3.3, and picking a particle with the mouse.

## Building and running

The demos build with the rest of the repository (CMake option `OPENCLOTH_DEMOS`, on by default) and are written to `bin/` with the other programs:

```sh
cmake -S . -B build
cmake --build build --config Release
./build/bin/OpenCloth_Demo_pbd          # build/bin/Release/ with Visual Studio
```

In Visual Studio, they are the `OpenCloth_Demo_*` projects, `OpenCloth_PBD_GLSL(GPGPU)`, `OpenCloth_MassSpring_Verlet_GLSL(GPGPU)` and `OpenCloth_ImplicitEuler_GLSL(GPGPU)` of `visual_studio_project\opencloth.sln` (x64). With CMake the GPU demos are `OpenCloth_PBD_GLSL_GPGPU`, `OpenCloth_MassSpring_Verlet_GLSL_GPGPU` and `OpenCloth_ImplicitEuler_GLSL_GPGPU` (CMake target names cannot contain brackets); `--check N` runs N steps on the GPU and on the CPU and prints how far apart they are (the mass-spring one without the ellipsoid, whose slide is chaotic).

**Mouse:** left drag on the cloth pulls a particle; left drag elsewhere turns the camera, right drag moves it, and the wheel zooms. Esc quits.

**Without a person:** `--frames N` quits after N frames of exactly 1/60 s, and `--screenshot file.ppm` saves the last one.

## Adding a demo

Copy a folder, change its `main.cpp`, and add `folder=Target` to `demo_targets` at the end of the top `CMakeLists.txt`. For Visual Studio, rename the copied project, give it a new `ProjectGuid`, and add it to `visual_studio_project\opencloth.sln`.

_Last modified: 21 December 2026_
