# Shaders

The GLSL of the GPU methods, written once for both apps: the C++ app and demos (OpenGL 3.3) and the web app (WebGL2). Each file is one fragment (or vertex) shader of a pass, or a piece that others include.

| Folder | What | Used by |
|---|---|---|
| `common/` | how the cloth lies in its textures and its springs (`grid.glsl`), the dragged particle (`drag.glsl`); the grid's triangles (`triangles.glsl`) and their rotations, and a tetrahedron's (`rotation.glsl`); a symmetric 3 x 3 matrix's eigen decomposition (`eigen.glsl`); index lists for bodies beyond the grid (`lists.glsl`) and their normals (`mesh_normals.frag`); the normals for drawing; copying textures | every GPU method |
| `linear_algebra/` | conjugate gradients (start, update) and the reductions to one texel (the dot products, or the sum of a texture), in two passes or 2 x 2 texels a pass (`demos/common/gpu_reduce.h`) | GPU Implicit Euler, GPU IMEX, GPU Corotated FEM |
| `pbd/` | GPU PBD (Green, GDC 2003, after Jakobsen 2001): Verlet integration, one Jacobi pass of the distance constraints, Coulomb friction with the obstacles | GPU PBD; its integration and friction also GPU XPBD, GPU SBD and GPU PD; its integration GPU VBD |
| `meshless/` | GPU Meshless FEM: each phyxel's F from its neighbours' list (`stress.frag`), each particle's force gathered from its holders' list (`forces.frag`), leapfrog's position and velocity with the obstacles (`move.frag`, `velocity.frag`) | GPU Meshless FEM (#81) |
| `meshless_cloth/` | GPU Meshless Cloth: each node's rotation by Higham's iteration (`rotation.frag`); a particle's share of the cells that hold it, their forces and their part of A w (`cells.glsl`, included by `implicit_euler/b.frag` and `multiply.frag` compiled with `CELLS`) | GPU Meshless Cloth (#90) |
| `mass_spring/` | the mass-spring force on one particle (`forces.glsl`, as `opencloth::ComputeForces`); GPU Mass Spring Verlet (the 0.1 demo `OpenCloth_Verlet_GLSL(GPGPU)`): Verlet, strain limiting and contact | GPU Mass Spring Verlet, and the mass-spring methods of 0.6 (#77) |
| `fem/` | GPU Corotated FEM: each triangle's rotation once a step (`rotation.frag`); a particle's corotated membranes, their forces and their part of A w (`membrane.glsl`, included by `implicit_euler/b.frag` and `multiply.frag` compiled with `FEM`); on a soft body each tetrahedron's rotation (`tet_rotation.frag`) and a particle's tetrahedra from its index list (`tetrahedra.glsl`, included with `TETS`) | GPU Corotated FEM (#52, #81) |
| `imex/` | GPU IMEX (Desbrun, Schröder and Barr, GI 1999): the forces, the springs' damping one group of springs a pass, A w for the filter M + h² L, the corrector's moments and rotation, the positions and contact | GPU IMEX (#77) |
| `implicit_euler/` | GPU Implicit Euler (Rodriguez-Navarro and Susin, VRIPHYS 2006): the springs' 3 x 3 blocks, b, A w, the positions and contact, strain limiting with the velocities | GPU Implicit Euler and, compiled with `FEM` or `TETS`, GPU Corotated FEM on cloth or a soft body, and with `CELLS`, GPU Meshless Cloth; its strain limiting also GPU Explicit and Semi-implicit Euler, Midpoint, RK4 and IMEX |
| `pd/` | GPU PD (Bouaziz et al. 2014; Wang 2015): one iteration, the local projections of a particle's springs and triangles and one Jacobi sweep of the global step, then Chebyshev's blend, the obstacles after the last (`iterate.frag`); y is `pbd/integrate.frag`'s, with the mouse as a force | GPU PD (#80) |
| `sbd/` | GPU SBD (Müller, Chentanez, Kim and Macklin, SCA 2014) on the grid's triangles: the triangles and triples of a group, a triangle's strain constraints one after another and PBD's triangle bending of a triple, the mouse and the obstacles after an iteration (`strain.glsl`); one group of triangles that share no particle a pass (`triangles.frag`), one group of bending triples (`bending.frag`), or every constraint at once (`jacobi.frag`); the prediction and the friction are `pbd/`'s | GPU SBD (#78) |
| `vbd/` | GPU VBD (Chen et al. 2024): each particle's contact at y (`contacts.frag`); one colour's Newton steps, the springs, the StVK triangles, the mouse and the contact (`solve.frag`); StVK's vertex gradient and block, and blocks made positive semidefinite by Jacobi rotations (`stvk.glsl`); y is `pbd/integrate.frag`'s. GPU AVBD (Giles et al. 2025): the state's layout (`avbd.glsl`), the springs' and the contacts' warm start and dual step (`avbd_springs.frag`, `avbd_contacts.frag`), and `solve.frag` compiled with `AVBD` (hard springs, ramped stiffness, hard contacts with the friction cone) | GPU VBD, GPU AVBD (#79) |
| `xpbd/` | GPU XPBD (Macklin, Müller and Chentanez, MIG 2016) on the grid's springs: one distance constraint's change of multiplier and the mouse and the obstacles after an iteration (`spring.glsl`); one group of springs that share no particle a pass (`group.frag`, Gauss-Seidel), or every spring at once (`jacobi.frag`); the prediction and the friction are `pbd/`'s | GPU XPBD (#78) |
| `explicit_euler/` | GPU Explicit Euler and GPU Semi-implicit Euler (the 0.1 demos `OpenCloth_ExplicitEuler` and `OpenCloth_SemiImplicit`): the force, the velocity and the position of each particle, and the obstacles, in one pass (`step.frag`); midpoint and RK4: one pass a stage (`stage.frag`) | GPU Explicit Euler, GPU Semi-implicit Euler, GPU Midpoint, GPU RK4 (#77) |
| `collision/` | what the methods collide with: the obstacles, a distance field in a 3D texture, a moved particle's response with its velocity (`respond.glsl`); the spatial hash (cells hashed to slots, the pairs sorted, each slot's first); the box hash, the self-collision's broad phase as the CPU's `HashBroadPhase` (`box_hash.glsl`, `box_keys.frag`, `boxes.glsl`; the cloth's mesh in `cloth_mesh.glsl`); the self-collision as the CPU's (`proximity.glsl` from `proximity.cpp`, the contacts of one particle, searched once a substep and kept as codes (`self_gather.frag`), the pushes apart and the friction between the layers; for the force-based methods the pairs gathered ahead (`self_ahead.frag`) and the velocity sweeps (`self_velocity.frag`)) | the obstacles of 0.6 (#75); the self-collision (#76) |
| `blocks/` | the building blocks of 0.6 (#74): scatter-add (by blending, or by sorting and gathering), the bitonic sort, its lower bounds | the self-collision of 0.6 (#76) |
| `debug/` | the GPU textures window's colouring; the checks of `demos/gpu_checks` and `web/test_gpu_blocks.html` | |

Each later GPU method gets a folder of its own as it comes (`tet/`, ...; see the [Roadmap](https://github.com/mmmovania/opencloth/wiki/Roadmap)).

## How the apps get them

`tools/embed_shaders.py` turns the folder into two generated files, both committed, so that building needs no Python:

- `demos/common/gpu_shaders.h`: C++ strings with `#version 330 core` first (`gpu_shaders::kPbdIntegrate` for `pbd/integrate.frag`);
- `web/app/gpu_shaders.js`: JavaScript strings without the version line, which three.js (or `gpu_blocks.js`) puts first with the precisions (`PBD_INTEGRATE`).

After editing a shader, run

```sh
python3 tools/embed_shaders.py
```

`sh tools/check.sh` (and the git hooks) fail when the generated files are out of date (`--check`).

## Writing a shader here

- No `#version` or `precision` lines: the apps add their own.
- `#include "collision/field3d.glsl"` puts a file in, named from this folder; the script resolves it, once per shader (a file two includes include goes in the first time).
- GLSL that both OpenGL 3.3 and GLSL ES 3.0 accept: explicit conversions (`float(i)`, not `i` where a float is meant), `layout(location = N) out vec4 ...` for every output, `texelFetch` on float textures (WebGL2 does not filter them everywhere).
- Uniforms in snake_case, as the apps set them (`x_tex`, `drag_texel`).
- What is particular to one app stays there: the full-screen pass's vertex shader (the C++ app draws one triangle from `gl_VertexID`, three.js a quad) and the cloth's drawing (the C++ renderer, three.js's materials).

_Last modified: 26 December 2026_
