# OpenCloth app

One window with every method of the core: choose a method, change its parameters while it runs,
pause, step or reset it, drag the cloth with the mouse, and compare how long the methods take.
It uses GLFW for the window, Dear ImGui for the panels, ImPlot for the timing plots and
OpenGL 3.3 for drawing. All three libraries are in `dep/`, so it builds offline.

The same app runs in the browser: `web/WebGLOpenClothApp.html`
([live](https://raw.githack.com/mmmovania/opencloth/master/web/WebGLOpenClothApp.html)),
with the core ported to JavaScript (`web/app/core.js`), the same methods and defaults
in `app/methods.js`, three.js for drawing and lil-gui for the panel. `?method=N` starts it with
method N. Its methods include the GPU methods (`web/app/gpu_method.js`), as in the C++ app;
each also has a page of its own: `web/WebGLOpenClothGPU.html`, `web/WebGLOpenClothGPUMassSpring.html`,
`web/WebGLOpenClothGPUImplicit.html`, `web/WebGLOpenClothGPUExplicit.html`,
`web/WebGLOpenClothGPUSemiImplicit.html`, `web/WebGLOpenClothGPUMidpoint.html`, `web/WebGLOpenClothGPURK4.html`,
`web/WebGLOpenClothGPUIMEX.html`, `web/WebGLOpenClothGPUXPBD.html`, `web/WebGLOpenClothGPUSBD.html`, `web/WebGLOpenClothGPUPD.html`, `web/WebGLOpenClothGPUVBD.html`, `web/WebGLOpenClothGPUAVBD.html`, `web/WebGLOpenClothGPUFEM.html`, `web/WebGLOpenClothGPUFEMTets.html`, `web/WebGLOpenClothGPUMeshless.html`, `web/WebGLOpenClothGPUMeshlessCloth.html` and `web/WebGLOpenClothGPUESIC.html`.

The methods are the four solvers of the core library and the GPU methods in
GLSL fragment shaders, with the 0.1 demos' scene (a 4 m cloth held
at two corners, falling onto an ellipsoid) and their default parameters, with two differences: the
cloth slides over the ellipsoid and keeps a small margin from it (see Scene below), and implicit
Euler takes 2 substeps a frame instead of 1 (with 1, the falling cloth lands deep in the ellipsoid
and gains energy when it is pushed out). With the contact set to "stop", the margin to 0 and
implicit Euler's substeps to 1, each method gives exactly the positions of its standalone demo.

| Method | Solver | Defaults (from the standalone demo) |
|---|---|---|
| Explicit Euler | explicit Euler, midpoint or RK4, Provot strain limiting | 48 substeps (more if the cloth needs them, see below), ks 500/500/600 N/m, kd -1, air drag -1.25 /s |
| Semi-implicit Euler | semi-implicit (symplectic) Euler: the new velocity moves the particles, Provot strain limiting. The same steps as Verlet | 24 substeps (more if needed), kd -0.25, air drag -1.25 /s |
| Verlet | position Verlet, positions-only strain limiting | 24 substeps (more if needed), kd -0.25, air drag -1.25 /s |
| Implicit Euler | backward Euler (Baraff and Witkin), conjugate gradients | 2 substeps per 1/60 s (the demo: 1), kd -2, no air drag |
| IMEX | implicit-explicit (Desbrun, Schröder and Barr 1999): the forces filtered through the constant matrix M + h^2 L, factored once (a banded Cholesky factorization), the springs' damping applied exactly along each spring after the step ("implicit damping", on; off: explicit, as the 0.1 demo), pinned particles fixed in it, then the rotation the filter added removed ("angular momentum correction", a switch: off in the contact scenes, which hold the cloth, as the corrector assumes a free one); Provot strain limiting. Fast and stable, not accurate under large deformation: the filter is the rest shape's Laplacian, the same in every direction, so it treats folding like stretching; with a light cloth it needs more substeps (h^2 ks / m about 1) or the cloth turns stiff as a card | 8 substeps (16 in the contact scenes), kd -2, air drag -1.25 /s |
| Corotated FEM | corotated linear finite elements (`opencloth/corotated_fem.h`): the soft body's tetrahedra as an elastic (optionally plastic) solid, as the 0.1 demo, or the cloth's triangles as membranes (Etzmuss et al. 2003) with bending springs; each element's rotation taken out ("stiffness warping", a switch), implicit Euler with conjugate gradients | soft body: 1 step a frame, Young's modulus 30 kPa, Poisson's ratio 0.33, mass damping 1 /s; cloth: 4 substeps, 1000 N/m, 0.3, bending springs 600 N/m |
| Meshless FEM | meshless finite elements (`opencloth/meshless_fem.h`), after Müller et al., "Point Based Animation of Elastic, Plastic and Melting Objects" (SCA 2004), as the 0.1 demo: the soft body's particles as phyxels, no tetrahedra; each phyxel's deformation gradient fitted to its nearest neighbours by moving least squares, Green strain, a volume-conserving force; leapfrog steps, with auto substeps: the substeps the material needs (its stiffest mode by power iteration on the forces, `MeshlessFem::Rates`), with h within two thirds of the stable step because the contacts push phyxels within a step, found again when the material changes. Young's modulus from 5 kPa: softer, the beam's phyxels turn inside out under its weight. Solids only: with the cloth scene it shows the soft body | 16 substeps (auto: more if the material needs them; 14 at the defaults, 77 at 1 MPa), 10 neighbours, Young's modulus 30 kPa, Poisson's ratio 0.33, volume stiffness 100, mass damping 1 /s (the beam sags about 9 cm, where corotated FEM's tetrahedra sag 30) |
| PBD | position based dynamics, distance and triangle bending constraints; the velocity damping per 1/60 s, whatever the substeps | 10 iterations, stretch 1, bending 0.5; one step a frame. In the contact scenes ten substeps and XPBD's springs (a distance constraint on each, its stiffness per step from ks: w / (w + 1 / (ks h^2)), what one XPBD iteration closes), so the cloth is as soft as XPBD's; a **constraints** choice switches; no velocity damping in the contact scenes (#38: it slowed the cloth turning with the spinning sphere, which it slid off), the rigid-motion damping kept |
| XPBD | extended position based dynamics (`opencloth/xpbd.h`, Macklin et al. 2016): the mass-spring methods' springs as constraints with compliance 1/ks and damping kd/ks, Lagrange multipliers summed over a step's iterations, so the cloth's stiffness is the springs' whatever the iterations; small steps of few iterations (Macklin et al. 2019); PBD's triangle bending instead of the bending springs as an option; the collision pass on the predicted positions (Collision). The panel shows the largest stretch | 10 substeps of 2 iterations, ks 500/500/600 N/m, kd -0.25 |
| SBD | strain based dynamics (`opencloth/sbd.h`, Müller et al. 2014, after the author's Game Engine Gems 3 chapter): PBD on each element's strain tensor F = P Q^-1, S = F^T F: stretch along the warp and the weft (|f_i| - 1, or S_ii - 1), shear between them (normalised, or S_ij) and the area, each with its own stiffness per step; for the soft body three stretches, three shears and the volume of each tetrahedron. Bending, damping, the mouse and the contacts as PBD's | 10 iterations, every stretch and shear 1, area 0, bending 0.5; one step a frame, ten substeps in the contact scenes; no velocity damping in the contact scenes (#38: it slowed the cloth turning with the spinning sphere, which it slid off), the rigid-motion damping kept |
| VBD | vertex block descent (`opencloth/vbd.h`, Chen, Liu, Yang and Yuksel, SIGGRAPH 2024): implicit Euler's step as the minimum of the incremental potential G(x) = sum m/(2h^2) \|x - y\|^2 + E(x), found one particle at a time by a Newton step on its own 3 x 3 block (made positive semidefinite), the particles coloured so that those of a colour do not depend on each other. The material is the mass-spring methods' springs, or StVK triangles (the soft body: StVK tetrahedra) with the bending springs, with Rayleigh damping; Chebyshev acceleration, four initial guesses (adaptive by default); the obstacles' contacts are found where the particles would go without the elastic forces and added as penalty energies with friction, and what is still inside after the solve is pushed out; the collision pass after the solve (without its obstacle friction: the solve has VBD's own). The panel shows the colours and the largest stretch | 10 substeps of 2 iterations, no Chebyshev acceleration (rho 0: with 2 iterations a step it overshoots and adds energy), ks 500/500/600 N/m, kd -0.25; StVK: 1000 N/m, 0.3, beta 0.0005 s (soft body 30 kPa, 0.33, 0.002 s); contact stiffness 10^4 N/m |
| AVBD | augmented vertex block descent (`opencloth/vbd.h` with `augmented`, Giles, Diaz and Yuksel, SIGGRAPH 2025): VBD with an augmented Lagrangian, each constraint with a penalty k and a multiplier lambda updated after every iteration; the structural and shear springs hard, l <= rest ("inextensible", a checkbox), the bending springs' stiffness ramped up to their ks, the obstacles' contacts hard with the Coulomb friction cone; alpha, beta, gamma and k start as sliders | 20 substeps of 2 iterations, inextensible, alpha 0.9, beta 10, gamma 0.99, k start m/h^2 |
| PD | projective dynamics (`opencloth/pd.h`, Liu et al. 2013, Bouaziz et al. 2014): implicit Euler's step by local projections (each spring to its rest length, each triangle or tetrahedron to the nearest rotation, weight 2 mu times its area or volume) and a global solve, (M/h^2 + L)(x - y) = sum w A^T (p - A y), with one matrix factored once (a banded Cholesky factorization) and three solves an iteration; the springs or strain constraints with the bending springs; Chebyshev acceleration (Wang 2015) after 4 iterations; the collision pass on the solved positions, as XPBD's. No damping but implicit Euler's own. The panel shows the matrix's size and bandwidth and how often it was factored | 10 substeps of 2 iterations, ks 500/500/600 N/m; strain: 1000 N/m, 0.3 (soft body 30 kPa, 0.33) |
| ESIC | efficient simulation of inextensible cloth (`opencloth/fast_projection.h`, Goldenthal, Harmon, Fattal, Bercovier and Grinspun, SIGGRAPH 2007): the warp and weft (structural) edges are constraints C = \|x_b - x_a\|^2 / l - l; the shear and bending springs move the cloth first (implicit Euler, or explicit with the substeps it needs to be stable), then fast projection, while some edge is strained more than the permissible strain: (dC W dC^T) y = C, x -= W dC^T y, one banded Cholesky solve with a row per edge, a Newton step that converges quadratically (with a backtracking line search on \|C\|^2); a step that does not converge is taken again as two halves; then the collision pass, as XPBD's, and v = (x - x_start) / h. The cloth only (the soft body's tetrahedra would lock). Display > Constraint forces colours the warp and weft by the forces that held them. The panel shows the largest strain, the projection steps per step, the halvings and the matrix's size and bandwidth | 10 substeps, permissible strain 0.1 %, at most 10 projection steps and 3 halvings, shear 500 N/m and bending 600 N/m with kd -1, implicit |
| IPC | incremental potential contact (`opencloth/ipc.h`, #66, Li et al. 2020; C-IPC, Li et al. 2021): implicit Euler's step as the minimum of the incremental potential, the inertia, the springs and a barrier -(d - dhat)^2 ln(d / dhat) on every contact closer than dhat (vertex-triangle and edge-edge of the cloth, the ground, the contact scenes' spheres), by Newton's method (each spring's Hessian projected to its positive part, each contact's kappa b'' g g^T, preconditioned conjugate gradients) and a line search that keeps every pair 10 % of its distance apart (the step bounded by the pair's largest motion) and then backtracks until the energy falls: the cloth never passes through itself, by construction. Lagged friction (Coulomb's, smoothed below epsilon_v h) with the obstacles and between the layers (0.3); the ellipsoid, the funnel and the still table are the barrier's too (the torus, a distance field, is pushed out after the step); **thickness** (C-IPC's offset) keeps the layers that far apart. The panel shows the Newton and CG iterations, the contacts and the closest | 2 substeps, dhat 1 cm, kappa from the masses, tolerance 1 mm/s, springs 500/500/600 N/m |
| Meshless Cloth | a meshless Kirchhoff-Love thin shell (`opencloth/meshless_cloth.h`, #90), after Yuan, Chen and Gagalowicz, "Meshless Virtual Cloth" (MIRAGE 2009): the displacement interpolated by radial basis functions with a quadratic polynomial in the cloth's (u, v) plane, membrane and bending stiffness from one continuum integrated over each particle's cell (MLPG), each cell corotated by its particle's rotation (Higham's iteration); implicit Euler with block-Jacobi preconditioned conjugate gradients. Cloth only; the 0.1 scene and the contact scenes with the collision pass | E t 1000 N/m (the Corotated FEM cloth's membrane), Poisson's ratio 0.3, 1 mm thick for bending, mass damping 0.5 /s, support 2.5 spacings (21 particles), 2 substeps (16 in a contact scene) |
| GPU PBD (GLSL) | Jakobsen's position-based Verlet in GLSL fragment shaders, after Simon Green, "Stupid OpenGL Shader Tricks" (NVIDIA, GDC 2003): distance constraints to the structural, shear and bending neighbours, Jacobi passes, drawn from the GPU's textures; in a contact scene Coulomb's friction with the obstacles after the passes, on all their pushes out | 4 substeps of 20 passes, relaxation 1.5, damping 0.99, no masses; contact scenes: 10 substeps, no damping |
| GPU Mass Spring Verlet (GLSL) | mass-spring forces on the grid's structural, shear and bending neighbours and position Verlet in GLSL fragment shaders, after the 0.1 demo `OpenCloth_Verlet_GLSL(GPGPU)`: one pass for the forces and Verlet, one for strain limiting and contact (two render targets), drawn from the GPU's textures | as Verlet: 24 substeps (more if needed), kd -0.25, air drag -1.25 /s |
| GPU Implicit Euler (GLSL) | backward Euler for the grid's springs in GLSL fragment shaders, with the GPU conjugate gradients of Rodriguez-Navarro and Susin, "Non structured meshes for Cloth GPU simulation using FEM" (VRIPHYS 2006): per iteration one pass for A p (the matrix never stored), one reduction of r.r, p.u, r.u and u.u together (two passes), one update of x, r and p into three textures; then contact and 4 Jacobi passes of strain limiting | as implicit Euler: 2 substeps of 50 iterations (16 substeps of 25 in a contact scene, where 25 reach the tolerance), kd -2, no air drag |
| GPU Explicit Euler (GLSL), GPU Semi-implicit Euler (GLSL) | the mass-spring cloth of the 0.1 demos `OpenCloth_ExplicitEuler` and `OpenCloth_SemiImplicit` in GLSL fragment shaders (#77): per substep one pass for each particle's force (its 12 springs, gravity, air drag, the mouse: `shaders/mass_spring/forces.glsl`), its velocity and position (x + h v, or x + h v' for semi-implicit Euler) and the obstacles, then Jacobi strain limiting (`opencloth::GridExplicitEuler` on the CPU) | as explicit Euler (48 substeps, kd -1) or semi-implicit Euler (24 substeps, kd -0.25), air drag -1.25 /s, auto substeps, one strain pass |
| GPU Midpoint (GLSL), GPU RK4 (GLSL) | the 0.1 demo `OpenCloth_ExplicitEuler`'s midpoint (RK2) and Runge-Kutta (RK4) in GLSL fragment shaders (#77): per substep one pass a stage (`shaders/explicit_euler/stage.frag`: each particle's slope (v, f/m) at the state being evaluated, into the next state and the running sum, four render targets), the last into the new state and through the obstacles, then Jacobi strain limiting (`opencloth::GridExplicitEuler` on the CPU) | as explicit Euler: 48 substeps, kd -1, air drag -1.25 /s, auto substeps, one strain pass |
| GPU IMEX (GLSL) | the 0.1 demo `OpenCloth_IMEX` (Desbrun, Schröder and Barr, GI 1999) in GLSL fragment shaders (#77): the forces, the springs' damping exactly in 12 passes (groups of springs that share no particle), the filter M + h² L solved by conjugate gradients from the last substep's solution (the CPU factors it once), the corrector's rotation from reductions, then the positions, contact and strain limiting (`opencloth::GridImex` on the CPU) | as IMEX: 8 substeps (16 in a contact scene), kd -2, the corrector in the 0.1 scene only, 20 CG iterations |
| GPU XPBD (GLSL) | extended position based dynamics (Macklin, Müller and Chentanez, MIG 2016) on the grid's springs in GLSL fragment shaders (#78): the prediction (GPU PBD's Verlet pass), then each iteration either the springs in 12 groups that share no particle, one pass a group (Gauss-Seidel, the CPU XPBD's sweep in another order), or all at once in one pass (Jacobi, under-relaxed), the multipliers in two textures; the mouse a constraint, then the obstacles; GPU PBD's self-collision on the positions and its friction (`opencloth::GridXpbd` on the CPU) | as XPBD: 10 substeps of 2 iterations, ks 500/500/600 N/m, kd -0.25 |
| GPU SBD (GLSL) | strain based dynamics (Müller, Chentanez, Kim and Macklin, SCA 2014) on the grid's triangles in GLSL fragment shaders (#78): the prediction (GPU PBD's Verlet pass with PBD's velocity damping), then each iteration either the triangles' strain constraints (stretch along the warp and the weft, shear, area) in 8 groups of triangles that share no particle and PBD's triangle bending in 6 groups of triples, one pass a group (Gauss-Seidel, the CPU SBD's sweep in another order), or all at once in one pass (Jacobi, the corrections averaged); the mouse, then the obstacles; GPU PBD's self-collision on the positions and its friction (`opencloth::GridSbd` on the CPU) | as SBD: one step of 10 iterations (10 substeps in the contact scenes), stretch 1, 1, shear 1, area 0, bending 0.5 a step |
| GPU PD (GLSL) | projective dynamics (Bouaziz et al. 2014) in GLSL fragment shaders (#80), the CPU PD's constraints (the springs, or each triangle's strain with the bending springs): y (GPU PBD's prediction pass, the mouse as a spring force), then each iteration one pass that does the local projections and one Jacobi sweep of the global step, then Chebyshev's blend (Wang 2015; rho a bound on the Jacobi sweep's by default); the obstacles after the last; GPU PBD's self-collision and friction (`opencloth::GridPd` on the CPU) | 10 substeps of 10 iterations, the springs 500/500/600 N/m; the strain: Young's modulus 1000 N/m, Poisson's ratio 0.3, ks bend 600 N/m |
| GPU VBD (GLSL) | vertex block descent (Chen et al. 2024) in GLSL fragment shaders (#79), the CPU VBD's energies (the springs with Rayleigh damping, or StVK triangles with the bending springs): y (GPU PBD's prediction pass), each particle's contact at y, then each iteration five passes, one a colour ((i + 2j) mod 5), each particle of the colour a Newton step on its 3 x 3 block with the mouse and its penalty contact with friction; pushed out after the last; GPU PBD's self-collision (`opencloth::GridVbd` on the CPU) | as VBD: 10 substeps of 2 iterations, the springs 500/500/600 N/m with kd -0.25; StVK: 1000 N/m, 0.3, beta 0.0005 s; contacts 10^4 N/m |
| GPU AVBD (GLSL) | augmented VBD (Giles, Diaz and Yuksel 2025) in GLSL fragment shaders (#79), as AVBD: GPU VBD's passes with the structural and shear springs hard (l <= rest), the bending springs ramped, the contacts hard with the friction cone; each constraint's penalty and multiplier in textures, warm started once a substep and updated after each iteration by passes of their own; the push out after the iterations (`opencloth::GridVbd` with `augmented` on the CPU) | as AVBD: 20 substeps of 2 iterations, alpha 0.9, beta 10, gamma 0.99, k start 1 |
| GPU Corotated FEM (GLSL) | corotated linear finite elements in GLSL fragment shaders, on GPU Implicit Euler's solver (Rodriguez-Navarro and Susin, VRIPHYS 2006): for cloth (#52, Etzmuss et al. 2003) each triangle's rotation once a step, the membranes' forces and products gathered by each particle from its 6 triangles, the bending springs (`opencloth::GridImplicitEuler` with `fem` on the CPU); for the soft body (#81) its tetrahedra a texel each, each one's rotation once a step, each particle gathering its tetrahedra from an index texture (`opencloth::ListCorotatedFem` on the CPU); plain conjugate gradients, no strain limiting | as Corotated FEM: the cloth 1000 N/m, Poisson's ratio 0.3, mass damping 0.5 /s, bending 600 N/m, 4 substeps of 50 iterations; the soft body 30 kPa, 0.33, 1 /s, one step of 50 iterations |
| GPU ESIC (GLSL) | inextensible cloth by fast projection in GLSL fragment shaders (#99, Goldenthal et al. 2007): the structural edges constraints held at their length, the shear and bending springs in GPU Implicit Euler's step, then 4 Newton projections, each (dC W dC^T + r D) y = C by 20 matrix-free conjugate gradient iterations (W dC^T p at the particles, then dC of it at the edges), x -= W dC^T y; no step halving or backtracking (nothing is read back), the regularisation r 1 % of the diagonal (`opencloth::GridImplicitEuler` with `esic` on the CPU) | the 0.1 scene's springs for shear and bending, 2 substeps of 20 iterations; edges within about 0.5 % |
| GPU Meshless FEM (GLSL) | meshless finite elements (Mueller et al. 2004) in GLSL fragment shaders on the soft body (#81): the phyxels a texel each, each one's neighbours and each particle's holders in index textures; each force evaluation a pass for the phyxels' F and a pass where each particle gathers its forces; leapfrog (`opencloth::ListMeshlessFem` on the CPU) | as Meshless FEM: 16 substeps (or the stable ones), Young's modulus 30 kPa, Poisson's ratio 0.33, kv 100, mass damping 1 /s, 10 neighbours |
| GPU Meshless Cloth (GLSL) | the meshless Kirchhoff-Love shell (Yuan et al. 2009) in GLSL fragment shaders (#90), on GPU Implicit Euler's solver: the shape functions and each node's cell stiffness built once on the CPU (`opencloth::MeshlessCloth`), each node's rotation a pass (Higham's iteration), each particle gathering its cells' R K R^T from index textures in b and every product A w; plain conjugate gradients, a fixed number of iterations; GPU self-collision on the velocities (`MeshlessCloth::StepGpu` on the CPU) | as Meshless Cloth: 1000 N/m, 1 mm, mass damping 0.5 /s; 2 substeps of 50 iterations (16 of 25 in a contact scene) |

## Using it

* **Method**: the selector at the top. Switching restarts the simulation with that method.
* **Pause / Step / Reset**: also Space, S (when paused) and R.
* **Scene**: the number of quads per side and the fabric weight (both restart the simulation),
  and whether the ellipsoid is there. The scene is shared by all methods, so they can be compared.
  * **scene**: the 0.1 demos' scene (the default, with the settings below), or one of the four
    contact benchmark scenes (#64, `opencloth/contact_scenes.h`), each with its own obstacles,
    friction and camera: **1 drape on a sphere** (a 2 m cloth onto a sphere of 0.5 m radius), **2
    cloth on a rotating sphere** (a 3 m cloth on a sphere resting on the ground, spinning up after
    1 s), **3 twisted cloth** (a ribbon 1 m by 25 cm, its ends turned opposite ways, half a turn
    each in 8 s, where they are) and **4 cloth through a funnel** (a 1 m cloth falling flat into
    a funnel, nothing held, sliding down it and through its 50 cm neck) and **5 layers on a rotating sphere** (three 2 m
    cloths, each turned 15 degrees from the one below, onto scene 2's sphere, spinning up after 1.5 s). The quads and fabric apply (the ribbon has
    twice the quads along and half across); the cloth is softer than the 0.1 scene's (every method's bending ×0.001 and shear ×0.01; the sliders keep their values), scene 5's layers are drawn red, blue and yellow, and entering one turns on self-collision and
    CCD (Collision, below). The position-based methods move the held particles within each substep,
    so that the CCD sees the motion; the others at each step's start. Meshless FEM runs the 0.1 scene only. The GPU methods run them all: the ground, the spinning sphere and the funnel (a distance field) in `shaders/collision/obstacles.glsl` with Coulomb's friction on the whole push (#75), the ribbon's held ends moved on the GPU (`shaders/collision/held.glsl`) and the layers as three grids one above the other in the textures (#76); without the GPU self-collision yet their cloth can pass through itself.
  * **body**: the cloth, or a soft body (#56): a beam of 10 x 3 x 3 cubes of 20 cm cut into 450
    tetrahedra (`opencloth/tet_mesh.h`), held at its x = -1 end over the ellipsoid, with its
    **density** (15 kg/m^3 by default, about expanded polystyrene). The mass-spring methods put
    springs on its tetrahedra's edges and PBD distance constraints, so it sags and wobbles as a
    spring network does; "Corotated FEM" simulates it as an elastic solid, "Meshless FEM" as a cloud of phyxels. Only its
    surface's edges are drawn. The GPU methods simulate the cloth only, meshless FEM the soft body only.
  * **ellipsoid contact**: "slide" (the default) removes the part of a particle's velocity that
    goes into the ellipsoid and reduces the part along it by the **contact friction**; "stop" sets
    the whole velocity to zero, as the 0.1 demos do, which makes the cloth stick to the ellipsoid.
  * **collision margin**: the particles keep this fraction of the radius off the ellipsoid (0.05
    by default), so that the triangles between them do not cut into it.
  * **still shape** (#30): a table under the cloth's free side, a triangle mesh collider (a
    particle cannot pass through its top in one step), or a torus, a signed distance field built
    from its mesh (`opencloth/mesh_collider.h`). The cloth keeps the margin, in metres, off it,
    with the same contact and friction. The GPU methods collide with the ellipsoid and the ground here, not the still shapes.
* **Collision** (every CPU method on the cloth; `opencloth/collision_pass.h`): two checkboxes for one
  collision pass any integrator can use. **self-collision** keeps the cloth's layers the **thickness**
  apart (1 cm): the pairs closer than that pushed apart a few times (**push iterations**, 4), the
  obstacles' contacts applied again after each time so that a stack does not push its bottom layer
  into the ground, then Coulomb **friction between layers** (0.3). **CCD** checks the motion
  continuously, pushes the contacts apart (**resolve passes**, 2), moves what still crosses as rigid
  **impact zones** (#36: the particles of crossing pairs moved together with their momentum, zones
  merged until nothing crosses) and only then puts back what still crosses (the last fail-safe), and
  **untangle** (#37) moves back what a cloth that is already through itself has put through, step
  after step, until it is free (the checks wait until then), so
  the cloth never passes through itself, and finds the obstacles' contacts along the
  paths (a mesh's triangle crossed in a step). The position-based methods (PBD, XPBD, SBD, VBD, AVBD,
  PD, ESIC) run it in every substep on the solver's end positions (PBD, XPBD and SBD with
  **predictive** contacts, #34: the obstacles' contacts and the close pairs found after their
  prediction and kept inside their iterations), with the obstacles' Coulomb
  friction (VBD's solve has its own). The force-based ones (explicit, semi-implicit, Verlet, implicit,
  IMEX, corotated FEM) take many small substeps, and pushing positions apart once a step tore a
  twisted cloth, so their self-collision is on the velocities (Bridson, Fedkiw and Anderson 2002):
  the pairs that may come within the thickness are gathered at the step's start and again every
  **gather every** substeps (8, and at least eight times a frame: gathered once a step, they went
  stale over a hundred-odd substeps and a tightening twist crumpled), and in every
  substep impulses stop their approach at the thickness (inelastic, with friction; Jacobi sweeps,
  so two sheets meeting stop together rather than bounce apart); CCD then runs once a step on the
  step's motion as the fail-safe, its correction added to their velocities (Verlet: to its last
  positions). Their held particles (the twisted ribbon's ends) move in every substep too, and
  implicit Euler and corotated FEM take sixteen substeps in the contact scenes (their contacts are
  outside their solves). The
  thickness is at most a fifth of the cloth's spacing. The **broad phase** is a refitted BVH (rebuilt when it grows
  loose) or a spatial hash; **show BVH**, and **show** close pairs (yellow lines between each pair's closest points), zones (each rigid impact zone in its colour) and untangling (the cut edges red, the regions that went through orange, the particles moved back white; zones and untangling held a second) draws one level of it. Both are off in the 0.1 scene and
  turned on by the contact scenes. PBD, XPBD and SBD leave the ground to the pass, so it has its
  friction (their own projections put a particle back on it without). This replaces "PBD +
  self-collision" and the methods' own self-collision checkboxes.
* **Wind** (#59, `opencloth/wind.h`), shared by the methods, and not restarting them: on or off, the
  mean **speed** (3 m/s by default) and **direction** (degrees about the vertical: 0 blows along +z,
  off the held edge), **gusts** (m/s rms, 1 by default) lasting about the **gust time**, and the
  drag coefficients. Each triangle feels 1/2 rho A (C_n |u_n| u_n + C_t |u_t| u_t), u the air's
  velocity relative to it (u_n across it, u_t along it), a third on each corner, so the cloth catches
  the wind like a sail face-on and hardly edge-on. Every CPU method takes it where it takes its
  forces (PBD in its prediction, the FEM methods in their steps), for the cloth and the soft body's
  surface; the GPU methods have none yet. An arrow above the held edge shows the air's velocity.
* **Display**: the cloth's surface, its edges and its particles. For the GPU methods, **GPU textures
  window**: the solver's float textures (positions, previous positions or velocities, normals, pins
  and masses; GPU Implicit Euler also b, A p and the conjugate gradients' x, r and p), each coloured
  as xyz to rgb, the length of xyz or one channel on viridis, or one channel signed (blue below
  zero, red above, the zero level black), over a range from the texture or set by hand, with each
  texel's particle and values on hover. Texel row 0 is at the top, as the particles are numbered,
  with the texel column's axis below and the row's on the left (each layer's first row marked in
  the three-layer scene). Reading a texture back stalls the GPU: a debug view, not
  for timing. The web app has the same window under Display (`?gputextures=1` opens it), and the
  textures of 0.6's collision (sort keys, distance fields, sliced) will show there as they come.
* **Solver**: the method's own parameters, applied while it runs.
* **Timing**, two tabs. **Time**: the simulation time of every frame for the current method, and
  the mean time per 1/60 s step of every method that has run, side by side: a horizontal bar each,
  with its time in ms (the GPU methods report the GPU's own time). **Stretch** (#60): the largest
  stretch of a warp or weft edge after every frame, (length - rest) / rest (for the soft body, of
  any edge), and every method's mean, side by side; the GPU methods keep their particles on the
  GPU and show none. `--compare N` fills both for every method at once.
* **Statistics**, the Timing window's third tab: the device, the render frames and physics steps, the frame
  rate, the CPU and GPU time of the last frame's steps, the particles, the solver's time per frame
  ("Solver: x ms (y FPS)"), and **Solver timing**: each stage of the current method in the last
  frame, its mean and its share, the two slowest in orange, then KernelSum and Total. CPU methods'
  stages are the core's `OPENCLOTH_PROFILE` marks (`opencloth/profile.h`), nested ones indented;
  GPU methods' are their passes, by shader file, timed with timestamp queries
  (`gpu_cloth::GpuProfiler`). Timed only while the table is open.
* **Implicit Euler: derivatives and stability.** Under **Derivatives** in its solver settings:
  * **color springs by** df/dx or df/dv: each spring in the colour of the size (Frobenius norm)
    of its 3x3 block in the solver's matrix, over a grey surface, with a colour scale. The auto
    range spans the 5th to 95th percentile of the shown springs. df/dx grows as a spring
    stretches; df/dv = kd n n^T has the same size for every spring.
  * **plots**: a window with two tabs. **df/dx and df/dv**: both 3n x 3n matrices as heatmaps,
    one cell per particle pair (hover for the value). **Stability**: the circle test of Witkin
    and Baraff's course notes: on x' = w (-y, x) the exact solution goes round a circle, explicit
    Euler spirals out and implicit Euler spirals in (midpoint and RK4 for comparison), for a step
    of h w radians; "the cloth's" sets h w to a structural spring of the current cloth.
* **Auto substeps** (explicit and semi-implicit Euler, Verlet and GPU Mass Spring Verlet, on by default). The spring
  damping kd is per spring, so per kilogram it grows as the particles get lighter, as quads^2.
  A strongly damped mode lambda needs h |lambda| <= 2: with 48 substeps, explicit Euler blows up
  from 37 quads per side, and Verlet, with 24, from about 40 (at 58 it needs 47; strain limiting keeps
  it together, but it never settles). The app finds the springs' largest damping and stiffness rates
  (`opencloth::MaxSpringRates`, power iteration) and raises the substeps to the stable step
  (`ExplicitStableStep`, `SemiImplicitStableStep`, `VerletStableStep`) with a 5 % margin; the note beside the checkbox
  says from how many substeps the cloth is stable.
* **Explicit and semi-implicit Euler: stability.** "plots: stability" opens the stability tab for
  explicit or semi-implicit Euler.
  Both it and implicit Euler's show the plane of h lambda with each integrator's region of
  stability (|R(h lambda)| <= 1: explicit Euler the disk round -1, implicit Euler everything
  outside the disk round 1), the circle test's point i h w, and the cloth's stiffest mode at one
  substep (white squares): inside the region, the step is stable. Semi-implicit Euler has no
  R(h lambda), since it steps the position and the velocity one after the other: in the circle test
  it stays on a closed curve up to h w = 2, and its region is that of a pair of modes a +- ib, the
  circle (a - 2)^2 + b^2 = 8 left of the imaginary axis. With the default cloth it is stable from
  12 substeps, where explicit Euler with the same springs needs 39.
* **Display > Elements**, for Corotated FEM (a debug view of the finite elements, cloth and soft body). **Colour
  by** each element's corotated strain, von Mises stress (Pa, or N/m for the membranes), volume
  change (magenta: a tetrahedron inside out), plastic strain or rotation angle, in the viridis colours
  over the 2nd to 98th percentile (or a range you set), with a colour bar. **Shrink** draws each
  element on its own, shrunk towards its centre, so the tetrahedra inside the beam show; **rotation
  frames** draws each element's rotation R at its centre (x red, y green, z blue, a triangle's normal
  blue). The beam's stress is largest at its held end, top and bottom, as a cantilever's should be.
* **Display > Phyxels**, for Meshless FEM: the surface coloured by each phyxel's strain, von Mises
  stress, volume change (det J; magenta: inside out) or rotation angle, as for the elements;
  **neighbour links** draws each phyxel's lines to the neighbours its deformation is fitted to,
  **rotation frames** its rotation (the polar decomposition of its J).
* **Display > Vertex colours (VBD)**: each particle's cell of the surface (its corners' share of
  the triangles round it) in its colour. No spring or element has two particles of one colour, so
  VBD can move all the particles of a colour at once; the springs, which reach two particles
  along a row, need 7 colours, StVK triangles 5.
* **Display > Constraint forces (ESIC)**: the warp and weft edges, over a grey surface, in the
  colours of the forces that held them in the last projection, |dC^T lambda| with lambda the sum
  of the projection's y over h^2 (viridis, on a log scale from the 5th to the 95th percentile).
  The edges between the pinned corners and down the cloth's sides carry its weight; a fold's
  inside goes slack.
* **Mouse**: left drag on the cloth pulls a particle (a mouse spring for the force-based methods,
  a constraint for PBD; a pinned corner follows the mouse directly). Left drag elsewhere turns the
  camera, right or middle drag moves it, the wheel zooms.

The simulation advances in fixed steps of 1/60 s, independent of the frame rate, and catches up
by at most 5 steps after a slow frame (`opencloth::FixedTimeStep`).

For testing without a screen: `--method N` starts with method N, `--frames N` quits after N frames
(stepping exactly 1/60 s per frame), `--screenshot file.ppm` saves the last frame, `--scene N` starts
with contact benchmark scene N (1 to 5), `--collision` with self-collision and CCD on, `--shape N`
starts with still shape N (1 the table, 2 the torus), `--body 1` with the soft body, `--wind S` with
the wind on at S m/s, `--gpu-textures` with the GPU textures window open, `--gpu-bench` (with `--method N --scene S`) runs the method through contact scene S for its duration and prints `bench_solvers --part E`'s row for it (`app/contact_bench.h`: the GPU methods' benchmark, timed by the GPU's own timer; with self-collision on, also the most contacts on one particle and the most particles over the GPU's contact lists), `--debug-steps N --debug-at t` prints, for N substeps of GPU IMEX from the scene time t on, each stage's numbers (#98: the velocities after the solve, the bounds, the limit's cuts), `--compare N` first runs every method for N frames in turn, so that the
timing plot compares them, before the start method's frames, `--contact-model proximity` uses the
proximity tests instead of Offset Geometric Contact's sets, and `--show-ogc contacts|bounds|both` turns on
OGC's views.

**The contact model (#96).** With self-collision on, every cloth method but IPC (its own barrier) takes
Offset Geometric Contact's contacts (Chen et al., SIGGRAPH 2025) inside its solver by default, in the form
the solver takes: OGC's energy (VBD, AVBD; the implicit step of Implicit Euler, Corotated FEM and Meshless
Cloth; each particle's own block in IMEX), hard constraints (XPBD, PBD, SBD; after ESIC's projection),
projective terms (PD), or capped, damped forces (the explicit methods), on the CPU and the GPU alike, each
particle kept within its displacement bound. The Collision panel switches to the proximity tests (the
collision pass's pushes and sweeps, with CCD). "show OGC's contacts" draws each contact as a line coloured
by the piece it meets (a triangle's inside blue, its edge green, its corner orange, two edges magenta), and
"bounds" the displacement bounds, for any method (found where the cloth is by the CPU's code). See the wiki's
Offset Geometric Contact page.

## The code

| File | |
|---|---|
| `method.h` | The interface every method implements: `Init`, `Step`, `Render`, `DrawUI`, `OnMouse`, and optionally `DrawWindows` for windows of its own. |
| `main.cpp` | The window, the method selector, pause/step/reset, fixed time stepping, timing (with its Statistics tab) and the plots. |
| `camera.h` | The orbit camera, and the ray through the mouse for picking. |
| `renderer.h/.cpp` | Lines (in one colour or a colour per vertex), points and lit triangle meshes with OpenGL 3.3. |
| `cloth_method.h/.cpp` | What the cloth methods share: the scene, drawing it, picking and dragging. |
| `methods/` | One file per method: the solver calls of its step and its sliders. |

A method's step is a few calls into the core. Explicit Euler, for example:

```cpp
for (int s = 0; s < substeps_; s++) {
    opencloth::ComputeForces(p, springs_, forces_, mouse, f_);
    opencloth::IntegrateExplicitEuler(p, f_, h);
    CollideScene(p.x.data(), p.y.data(), p.z.data(),
                 [&](std::size_t i) { p.vx[i] = p.vy[i] = p.vz[i] = 0; });
    opencloth::LimitStrain(p, springs_, h, max_stretch_);
}
```

### Adding a method

1. Write a class in `methods/` that implements `Method`. A cloth method derives from
   `ClothMethod`, which provides the scene, drawing and the mouse; it then only implements
   `Name`, `Description`, `InitSolver`, `Step` and `DrawSolverUI`.
2. Add its `Make` function to `methods/methods.h` and a line to `MakeMethods()` in `main.cpp`.
3. Add the file to `CMakeLists.txt` and `OpenCloth_App.vcxproj`.

## Building

CMake builds it with everything else (`cmake -S . -B build`, then `build/bin/OpenCloth_App`);
`-DOPENCLOTH_APP=OFF` leaves it out. On Linux, GLFW needs the X11 development headers
(`sudo apt install libx11-dev libxrandr-dev libxinerama-dev libxcursor-dev libxi-dev`), or an
installed GLFW 3.3 or later (`libglfw3-dev`), which CMake then uses. In Visual Studio, build the
`OpenCloth_App` project of `visual_studio_project\opencloth.sln` as Release | x64; it is written to `bin\`.

_Last modified: 31 December 2026_
