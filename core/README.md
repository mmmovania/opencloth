# OpenCloth core

`opencloth_core` holds the cloth data that the demos share, the solvers of the explicit Euler,
semi-implicit Euler, Verlet, implicit Euler, IMEX, corotated FEM, meshless FEM, position based dynamics, XPBD, strain based dynamics, vertex block descent and AVBD, projective dynamics, inextensible cloth (fast projection), incremental potential contact and meshless cloth demos, the CPU twins of every GPU method (`grid_*.h`, `list_*.h`), the collision pipeline with Offset Geometric Contact's contact sets, energy and displacement bounds (`ogc.h`), and what the demos do around them:
picking and dragging particles, the ground and ellipsoid colliders, and fixed time stepping. It
has no OpenGL and no dependency beyond the C++14 standard library, so it builds anywhere,
including headless machines, and its arrays can be handed straight to a GPU buffer.

The app, `demos/` and the web app's port keep their particles in it. The FEM methods are not
cloths: they use `ParticleData` and `Vec3Array` for their nodes, with their own tetrahedra or
neighbours. `MakeGrid()` creates the same cloth data, in the same order, as the 0.1 demos' own
loops did, so the tests can compare the solvers with values recorded from those demos (they are
in the `v0.4` tag).

## Precision

Every number the core stores, computes or takes as a parameter is an `opencloth::Real`
(`opencloth/real.h`): `double` by default, `float` when `OPENCLOTH_FLOAT` is defined. Collision
(the narrow phase and continuous collision detection) needs double precision.

CMake builds the core twice: `opencloth_core` in double (or float with `-DOPENCLOTH_DOUBLE=OFF`)
for the app and `demos/`, and `opencloth_core_float`, with which every test runs a second time. The
0.1 demos used the float build, and in it the solvers give their results to the last bit. Code that
hands the core's numbers to OpenGL converts them to `float` itself.

## What is in it

`#include "opencloth/cloth.h"`, everything in namespace `opencloth`:

| Item | Details |
|---|---|
| `Vec3Array` | Three float arrays `x, y, z` for other per-particle vectors a solver keeps: forces, predicted positions, saved states. |
| `ParticleData` | Structure of arrays: `x, y, z` positions, `vx, vy, vz` velocities, `mass` and `inv_mass`, one `std::vector<float>` each. `inv_mass` 0 means the solver must not move the particle. |
| `Cloth` | The particles plus the mesh. |
| `Cloth::edges` | Structural and shear links, two indices per edge, with `edge_rest` (rest length) and `edge_kind` (`Structural` or `Shear`). These are the springs of the mass-spring demos and the distance constraints of the PBD demos. |
| `Cloth::triangles` | Three indices per triangle, all facing the same way. |
| `Cloth::bending` | Particles two apart along a row or a column plus the one between them: `(end a, end b, middle)`, with `bending_rest`, the distance between the ends. Mass-spring demos use the two ends as a bend spring, PBD demos all three for triangle bending. |
| `Cloth::pinned` | Particles held still. `Pin(i)` and `Unpin(i)` keep the list and `inv_mass` in step. |
| `Cloth::ComputeRestLengths()` | Takes the rest lengths from the current positions. |
| `Cloth::Append(other)` | Adds another cloth's particles and mesh (its indices moved past this one's): several pieces of cloth as one, so that self-collision keeps them apart from each other too. |
| `UniqueTriangleEdges()` | The mesh edges of a triangle list (one diagonal per quad), for collision detection. |
| `MakeGrid(GridDesc)` | A rectangular cloth of `nx` x `ny` quads in any plane. |

`GridDesc` sets the number of quads, the size in metres, the corner `origin`, the two in-plane
directions `axis_u` and `axis_v`, the fabric weight `gsm` (g/m²) for the masses, alternating or
uniform quad diagonals, and whether to add shear edges and bending triples. Particle `(i, j)` has
index `GridIndex(nx, i, j) = j*(nx+1) + i`.

```cpp
#include "opencloth/cloth.h"
using namespace opencloth;

GridDesc d;                     // 20 x 20 quads, 4 m x 4 m, 200 g/m^2
d.origin[0] = -2.0f; d.origin[1] = 5.0f; d.origin[2] = 0.0f;
Cloth cloth = MakeGrid(d);      // horizontal at y = 5, from x = -2 to 2 and z = 0 to 4
cloth.Pin(GridIndex(d.nx, 0, 0));
cloth.Pin(GridIndex(d.nx, d.nx, 0));

ParticleData& p = cloth.particles;
for (size_t i = 0; i < p.size(); i++)
    p.vy[i] -= 9.81f * dt * (p.inv_mass[i] > 0);
```

## Picking, colliders, contacts and time stepping

More headers, also without OpenGL. The demos still turn the mouse position into a point in
the world (that needs the camera and the depth buffer); from there on it is all in the core.

| Header | Details |
|---|---|
| `opencloth/vec3.h` | `Vec3` (`+ - * /`, `Dot`, `Length`) and `Mat4` (column major, `Transform(v, w)`), computed in the same order as GLM. |
| `opencloth/interaction.h` | `PickParticle(particles, point, radius)`: the particle nearest to a point, within a radius, or -1. An overload takes positions stored together (`stride` 4 for a GPU buffer of x, y, z, w). `PickParticleOnRay(particles, origin, direction, radius)`: the particle nearest to the camera within a radius of the mouse ray, for applications that do not read the depth buffer. |
| | `MouseSpring`: a damped spring of rest length 0 from a particle to the mouse, `ks`, `kd`, `max_force`, for the force-based solvers. `Force(x, v, target)`. |
| | `ProjectToTarget(x, target, rest, k)`: the same as a PBD distance constraint whose other end does not move. |
| | `MoveTowards(x, target, max_step)`: a kinematic drag at a limited speed. |
| `opencloth/collision_pass.h` | One collision pass for any integrator (the apps' Collision panel): given where the particles were at a step's start and where the integrator put them, `CollisionPass::Apply` moves them off the obstacles (the caller's contacts, with Coulomb friction unless `obstacle_friction` is off), keeps the cloth's layers `thickness` apart when `self_collision` is on (the close pairs pushed apart `iterations` times, the obstacles' contacts applied again after each, then Coulomb friction between the layers, and the obstacles' contacts found again, as the pushes can move a particle into an obstacle), and with `ccd` checks the motion continuously (`SelfCollision::Resolve`, with its fail-safe) and finds the obstacles' contacts along the paths; if its pushes moved a particle into an obstacle, it goes back onto it and the motion is checked once more. Position-based solvers run it on their end positions every substep; PBD, XPBD and SBD also get predictive contacts (#34): `Predict` after their prediction finds the obstacles' contacts and the close pairs, and `Constrain`, from their `after_iteration` hook, keeps them (one-sided) in every iteration, so `Apply` afterwards only pushes once more, applies the friction (the obstacles' with the depth the prediction had) and runs the CCD. Force-based ones keep their layers apart on the velocities (Bridson et al. 2002): `GatherAhead` at the step's start finds the pairs that may come within the thickness, `ApplyVelocities` after each substep stops their approach by impulses (inelastic, Coulomb friction, Jacobi sweeps), and `Apply` with `self_collision` off runs the CCD once a step as the fail-safe, the correction added to their velocities. The thickness is at most `max_thickness` (a fifth) of the spacing. |
| `opencloth/colliders.h` | `Ground` (`height`, `friction`): a particle below the plane is put on it; with friction, its sideways motion in the step is scaled by `1 - friction`. |
| | `Ellipsoid` (`transform`, `inverse`, `radius`): a sphere seen through a transform; a particle inside is pushed out to the surface. |
| | `CollideGround()` and `CollideEllipsoid()` do all particles and call `on_hit(i)` for each one they move, where a solver sets the velocity to zero or resets the Verlet previous position. The 0.1 reproductions (`test_solvers`) use these; everything else goes through the contacts below. |
| `opencloth/contact.h` | `Contact`: one contact representation for every solver (#29). Up to four particles `i[k]` with weights `w[k]` and a unit normal `n`, so that the separation is `n . sum w[k] x[i[k]]`: one particle against an obstacle (with the `target` the obstacle puts it at, the obstacle's `velocity`), or a vertex–triangle or edge–edge pair of the cloth. Also `distance`, `friction` and `stop` (the 0.1 demos' contact). |
| | `Capsule` (a segment and a radius: a cylinder with round ends) and `CapsuleContact()`: a particle inside it as a contact, its normal from the segment, its target on the surface; the caller sets the `velocity` of a moving one. |
| | `GroundContact()`, `EllipsoidContact()`, `FindObstacleContacts(ground, ellipsoid, friction, stop, x, n, out)`: the scene's obstacles as contacts, with exactly the positions of the colliders. |
| | `ApplyContactPosition()` (push out; a cloth pair to the thickness, in proportion to the inverse masses), `ApplyContactVelocity()` (no velocity into the contact, friction on the sliding: Coulomb for a cloth pair), `ApplyContactVerlet()` (the same with the velocity in `x - x_last`), `ApplyContactPositionFriction()` (for position-based solvers: an obstacle contact takes back part of the sliding along its surface since `start`, relative to the obstacle's `velocity`, so a spinning sphere carries the cloth along). |
| `opencloth/proximity.h` | The narrow phase (#27): `VertexTriangleProximity()` and `EdgeEdgeProximity()` return a `Contact` when a vertex is closer than the thickness to a triangle, or an edge to an edge, from `ClosestOnTriangle()` and `ClosestOnSegments()` (Ericson, "Real-Time Collision Detection"). Moved from the 0.1 CCD demo. |
| `opencloth/broad_phase.h` | The broad phase (#25, #26): from the particles' boxes (`ParticleBoxes()`: positions at the start and the end of a step, grown by a margin), the vertex–triangle and edge–edge pairs whose boxes overlap (`Candidates`), over a `CollisionMesh` (the triangles and their edges, each once). `BvhBroadPhase`: a bounding volume hierarchy built once and refitted every step (the topology never changes), and built again when the refitted tree has grown 1.5 times looser than when built (`Bvh::Looseness`, the inner nodes' surface area over the leaves': layers of cloth built as one tree and then sliding apart made every query visit most of it, ten times slower); the vertex–triangle pairs from each particle's box against the triangles' tree, the edge–edge pairs from the edges' tree against itself (`Bvh::SelfPairs()`). `HashBroadPhase`: a spatial hash with a counting sort, from the 0.1 CCD demo. Both find exactly the pairs that testing all of them finds (`FindCandidatesBruteForce()`, for the tests). |
| `opencloth/ccd.h` | Continuous collision detection (#28), moved from the 0.1 CCD demo. `VertexTriangleCcd()` and `EdgeEdgeCcd()`: over a step in which every particle moves on a straight line, the times the four points are coplanar (`CubicRoots()`, the coplanarity cubic), the closest points then, and a backup for nearly coplanar motion; in double whatever `Real` is. With `proximity`, a pair ending closer than the thickness also counts. The contact's normal points to the side the pair started on. |
| | `SelfCollision`: one step of self-collision. `Init(cloth)` (a refitted BVH, or another `BroadPhase`), then `Resolve(x0, x1...)` moves the end positions in `passes` passes (each detects the pairs, then applies them `sweeps` times, forwards and backwards) until no pair crosses or ends closer than `thickness`; what still crosses then goes into rigid impact zones (#36, `impact_zones`; Provot 1997, Bridson et al. 2002): the particles of each crossing pair are merged (union-find), each zone moves rigidly from its start with its particles' mean motion and the rotation of their angular momentum, and zones still crossing merge again, at most `zone_iterations` times; what crosses after that goes back to its start (the last fail-safe), and `frozen` says which particles did (the stats count the zones and their particles). `FindIntersections` lists the crossing edge-triangle pairs; `Untangle` (#37, after Baraff, Witkin and Kass 2003) cuts the cloth along the crossing edges, flood-fills it into regions, takes every region but each piece's largest as gone through, and moves each crossing edge's end in such a region (or, where the curve runs off the border, its shallower end) back through the triangle, the thickness beyond it; `CollisionPass` runs it, round after round, instead of the self-collision and the CCD on a step that starts tangled (`untangle`). The broad phase runs once for the passes and once for the fail-safe; a pair whose motion boxes, or whose intervals along the triangle's (or the two edges') normal, stay more than `thickness` apart skips the narrow phase. |
| | For solvers that iterate, such as PBD: `Gather(x0, x1, margin)` finds the pairs closer than `thickness + margin` at the predicted positions, `ApplyGathered()` keeps them apart inside the solver's iterations (with its constraints and colliders, so that layers of cloth stack up instead of sinking into each other), and `ApplyGatheredFriction()` adds Coulomb friction between them; `Resolve()` afterwards still checks the motion. `demos/self_collision` steps this way. |
| | `CountIntersections(mesh, x)`: the edges that properly cross a triangle; none for a cloth free of self-intersection. |
| `opencloth/contact_scenes.h` | The contact benchmark scenes (#64), the same for every method: `MakeContactScene(kind, quads, gsm)` gives `ContactScene` 1 drape on a sphere (a 2 m cloth onto a sphere of 0.5 m radius, 5 s), 2 cloth on a rotating sphere (a 3 m cloth onto a sphere of 0.35 m resting on the ground, spinning up to 3 rad/s after 1 s, friction 0.8, 8 s), 3 twisted cloth (a ribbon 1 m by 25 cm held at its ends, which turn opposite ways where they are, half a turn each in 8 s), 4 cloth through a funnel (a 1 m cloth falling into an open cone, `FunnelMesh`, 1.6 m across with a 50 cm neck, falling flat into it with nothing held), and 5 layers on a rotating sphere (three 2 m cloths, `layers`, each turned 15 degrees from the one below and 6 cm above it, onto scene 2's sphere, spinning up after 1.5 s): the cloth with its held particles pinned, the duration, the friction, the camera, and a softer cloth than the 0.1 demos' (`Soften`: every method's bending ×0.001 and shear ×0.01). `FindContacts(x, start, n, time, out)` gives the ground's, the sphere's (moving with its surface: `SphereVelocity`) and the funnel's (a `MeshCollider`) contacts, as `contact.h`'s, 2 cm off. The held particles: `MoveHeld(time, p)` at a step's start, or `HoldAt(time, x, y, z)` into a solver's end positions before the self-collision, so that its CCD sees their motion. |
| `opencloth/delaunay.h` | A square cloth on an irregular triangle mesh (#97, SBD's figure 3): `DelaunaySheetPoints` (the corners and sides, then Poisson disk darts from a seeded xorshift32; `boundary_spacing` for fine sides round a coarse inside), `DelaunayTriangulate` (Bowyer and Watson, the in-circle determinant from the point, a point on the circle outside) and `MakeDelaunaySheet(desc)` (masses from the triangles' areas, structural edges, bending triples through the neighbours most nearly in line). All in doubles, in the same order as `core.makeDelaunaySheet`, so the C++ and the web page make the same mesh. |
| `opencloth/mesh_collider.h` | Still shapes to collide with (#30). `TriangleMesh` (read from OBJ with `ReadObj` / `LoadObj`, or `BoxMesh`, `TorusMesh`, joined with `Append`). `MeshCollider`: a BVH over its triangles; a particle moving from `x0` to `x1` gets an obstacle contact if it ends closer than the thickness to the surface or its path crossed a triangle, so it cannot pass through a thin wall in one step; open meshes work too. `SdfCollider`: the signed distance on a grid, trilinear in between, built from any distance function (`BoxSdf`, `TorusSdf`, `SphereSdf`) or from a closed mesh (the nearest triangle through `Bvh::Nearest`, the sign from a ray's crossings); one lookup a particle, pushed out along the gradient. Both give the obstacle contacts of `contact.h`, so the friction functions take them. |
| `opencloth/tet_mesh.h` | Volumetric (soft) bodies (#56). A body is a `Cloth` with tetrahedra (`Cloth::tets`, four indices each, positive volume), its surface in `triangles` (facing out) and the tetrahedra's edges in `edges`, so collision, picking, drawing, springs and distance constraints work on it as on a cloth. `MakeTetBlock(TetBlockDesc)`: a box of nx x ny x nz cubes, five tetrahedra each, in the particle order of the 0.1 demo `OpenCloth_CoRotated_Linear_FEM` (its 10 x 3 x 3 block by default), with lumped masses from the density. `TetSurface()`, `TetEdges()`, `TetVolume()`, `TotalVolume()`, `SetMassesFromDensity()`. |
| `opencloth/profile.h` | Stage timers for the apps' Statistics tab: `OPENCLOTH_PROFILE("name")` times the rest of a scope as a stage (nested stages one level deeper), only while `profile::Enable(true)`; `profile::Add(name, ms)` adds a time measured elsewhere (a GPU pass's); `profile::FrameEnd()` makes this frame's stages, in the order they first ran and summed over its steps, `LastFrame()`, each with its mean over about 60 frames. Not thread safe: one thread runs the solvers. |
| `opencloth/stepping.h` | `FixedTimeStep`: the frame times add up, and the simulation takes as many steps of the same length as fit, at most `max_steps` after a slow frame. |

```cpp
opencloth::FixedTimeStep stepper(1.0f / 60.0f, 5);
opencloth::Ellipsoid ellipsoid;     // transform and inverse set from the scene
opencloth::Ground ground;           // y = 0, no friction

// every frame
stepper.AddTime(frame_seconds);
while (stepper.TakeStep()) {
    Step(stepper.step);             // the solver, maybe in substeps
    contacts.clear();               // the ground and the ellipsoid as contacts
    opencloth::FindObstacleContacts(ground, &ellipsoid, 0.2f, false, opencloth::Points{ p.x.data(), p.y.data(), p.z.data() },
                                    p.size(), contacts);
    for (const opencloth::Contact& c : contacts) {
        opencloth::ApplyContactPosition(c, p.x.data(), p.y.data(), p.z.data(), p.inv_mass.data());
        opencloth::ApplyContactVelocity(c, p.vx.data(), p.vy.data(), p.vz.data(), p.inv_mass.data());
    }
}
```

All demos use these. The only change in behaviour: picking takes the nearest particle in range,
where the demos took the first one they found. That matters only when several particles are in
range, which happens in the two GPU demos with their finer cloth; everywhere else the demos run
bit for bit as before.

### Collision in a PBD step

The pipeline (broad phase, candidate pairs, narrow phase and CCD, contacts, the solver's response)
is described on the wiki's [Collision](https://github.com/mmmovania/opencloth/wiki/Collision) page.
A position solver uses it like this: a cloth falling onto a table (a triangle mesh) without passing
through it or through itself (`cloth` the cloth, `solver` its `PbdSolver`, `p` its particles, `q` the
solver's predicted positions, `h` the step):

```cpp
using namespace opencloth;
SelfCollision self;
self.Init(cloth);                    // a refitted BVH over the cloth's triangles and edges
self.thickness = 0.01f;              // the cloth keeps 1 cm from itself
MeshCollider table;
table.Build(BoxMesh(Vec3(-1, 0.7f, -1), Vec3(1, 0.75f, 1)));
std::vector<Contact> contacts;

// one PBD step
solver.Predict(p, h);
solver.Project(p, mouse, ground);
const Points x0{ p.x.data(), p.y.data(), p.z.data() }, x1{ q.x.data(), q.y.data(), q.z.data() };
contacts.clear();                    // the table: from where each particle was to where PBD put it
table.FindContacts(x0, x1, p.size(), 0.02f, 0.5f, contacts);
for (const Contact& c : contacts) {
    ApplyContactPosition(c, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
    ApplyContactPositionFriction(c, x0, h, q.x.data(), q.y.data(), q.z.data());
}
SelfCollisionStats stats = self.Resolve(x0, q.x.data(), q.y.data(), q.z.data(), p.inv_mass.data());
solver.Finish(p, h);                 // v = (q - x) / h, x = q
```

The table's contacts are applied to the predicted positions with Coulomb friction; `Resolve()` then
checks every particle's motion from `x0` to the predicted positions against the rest of the cloth.
A force-based solver takes the same contacts with `ApplyContactVelocity()` (or `ApplyContactVerlet()`)
after its step, as in the example above. For stacks of cloth, `demos/self_collision` also keeps the
gathered pairs apart inside the iterations (`Gather()`, `ApplyGathered()`, `ApplyGatheredFriction()`).

### Which broad phase

`bench_broad_phase` (built with the tests, not run by ctest; run it in a Release build) times both on
three cloths at three resolutions, 60 steps each: a cloth draping over the ellipsoid (PBD), one pushed
into moving folds 0.3 m deep, and one rolled up one and a half turns with its layers 5 cm apart. The
margin is 1 cm plus a quarter of the particle spacing; the hash's cells are twice the spacing, as in the
0.1 demo. On one core of the machine these patches were made on (the times depend on it, the pair
counts do not):

| cloth | quads | particles | BVH, refitted | BVH, rebuilt | spatial hash | vertex-triangle pairs | edge-edge pairs |
|---|---|---|---|---|---|---|---|
| draping | 20 | 441 | 0.676 ms | 1.052 ms | 0.924 ms | 1013 | 2461 |
| draping | 40 | 1681 | 3.443 ms | 5.195 ms | 3.548 ms | 6346 | 16075 |
| draping | 80 | 6561 | 16.585 ms | 22.737 ms | 16.558 ms | 49290 | 124535 |
| folded | 20 | 441 | 1.121 ms | 1.267 ms | 1.020 ms | 2254 | 6724 |
| folded | 40 | 1681 | 5.152 ms | 5.936 ms | 5.872 ms | 9954 | 27020 |
| folded | 80 | 6561 | 28.383 ms | 26.411 ms | 23.704 ms | 33888 | 89418 |
| rolled | 20 | 441 | 1.519 ms | 1.987 ms | 2.016 ms | 7045 | 18336 |
| rolled | 40 | 1681 | 5.907 ms | 7.905 ms | 8.034 ms | 27036 | 72564 |
| rolled | 80 | 6561 | 31.251 ms | 37.957 ms | 41.760 ms | 124368 | 344633 |

The two are close. The hash is faster on the folded cloth at 80 × 80 quads (it has no tree to walk), the
refitted BVH on the rolled cloth, where the layers fill the hash's cells. The BVH finds the edge-edge
pairs by walking the edges' tree against itself, so each pair is found once. Refitting costs less
than building again, and the tree stays good because cloth bends but does not tear: its triangles stay
where their neighbours are. Most pairs at this margin are a vertex and the triangles of its second ring of
neighbours; the narrow phase rejects them quickly, and a BVH with normal cones could skip whole flat
regions (the Roadmap). Both stay, behind the same `BroadPhase` interface, so the self-collision of 0.3
can use either.

## Solvers

Four integrators, ported from the 0.1 demos with every operation in the same order, so they give
the same results to the last bit (`tests/test_solvers.cpp` checks this against positions recorded
from the demos).

`#include "opencloth/mass_spring.h"`: the mass-spring cloth.

| Function | Details |
|---|---|
| `Spring`, `MakeSprings(cloth, SpringStiffness)` | One spring per edge (structural or shear stiffness), then one between the ends of each bending triple, as the demos build them. |
| `ComputeForces()` | Gravity on the particles that can move, air drag (`ForceParams::damping`, per kg), damped springs and the mouse spring (`MouseDrag`). Takes the particles' velocities, or an array of them for Verlet. |
| `IntegrateExplicitEuler()`, `IntegrateMidpoint()`, `IntegrateRK4()` | Explicit Euler, and the midpoint and Runge-Kutta options of the explicit Euler demo, which recompute the forces through a callback. |
| `IntegrateSemiImplicitEuler()` | Semi-implicit (symplectic) Euler: v += dt f/m, then x += dt v with the new velocity. The same steps as position Verlet, written with the velocity. |
| `IntegrateVerlet()`, `VerletVelocities()` | Position Verlet with the previous positions in `x_last`, and the velocities (x - x_last)/dt for the damping terms. |
| `ImplicitEuler` | Backward Euler (Baraff and Witkin), linearised once per step and solved for the new velocities with conjugate gradients, matrix-free, with the mouse spring implicit too. |
| `LimitStrain()`, `LimitStrainPositions()` | Provot's strain limiting with the velocity correction, and the positions-only version for Verlet. |

`#include "opencloth/imex.h"`: `Imex`, implicit-explicit integration (Desbrun, Schröder and Barr,
Graphics Interface 1999). `Init()` builds the filter A = M + h^2 L from the springs' stiffness (L
their Laplacian, as if they had no rest length) and factors it once; `Step()` filters the forces,
dv = h A^-1 f, removes the angular momentum the filter added as a rigid rotation about the centre of
mass (`correct_rotation`, on by default; it assumes a free cloth, whose angular momentum is
conserved), or, with `rotation_about_held` (on), about the held particles: about one held point,
about the line of held points in one (only that component), none for held points not in a line
(`FindHeldPivot`, `CorrectorRotation`; a cloth hanging by one corner blew up with the centre of
mass version, #97), and moves the particles. `implicit_damping` (on) takes the springs' damping out of the
forces and applies it to each spring exactly after the step (the ends' relative velocity along it
decays by exp(-kd h (1/m_a + 1/m_b))): explicit, it blew up with light particles (a twisted
ribbon's 0.1 g, kd h / m far above 2), and in the filter (A = M + h^2 L + h D) it damped the
cloth's sliding and folding too, the filter being the same in every direction; off reproduces the
0.1 demo. Pinned particles (inv_mass 0) are fixed in the filter:
their springs hold the free particles in full, and none of the filtered force goes to them. IMEX
is fast and stable but not accurate under large deformation: L is the rest shape's, the same in
every direction, while a spring pulls only along itself, so the filter treats folding like
stretching. With light particles (h^2 ks / m well above 1) it smooths the folding away and the
cloth turns stiff as a card (a 1 m cloth wedged in the contact benchmark's funnel at 8 substeps;
the apps take 16 in the contact scenes). Implicit Euler, which builds its matrix from the current
directions, and IPC do not have this limit. The
factorization is
`BandedCholesky` (`opencloth/banded_cholesky.h`): a grid cloth's springs join particles at most two
rows apart, so A is banded, and a solve costs 2 n b against n^2 for the 0.1 demo's dense inverse
(about 5 times fewer operations for a 20 x 20 cloth, 10 for 40 x 40).

`#include "opencloth/corotated_fem.h"`: `CorotatedFem`, corotated linear finite elements (#57).
`InitTets()` takes a soft body's tetrahedra (the 0.1 demo `OpenCloth_CoRotated_Linear_FEM`, after
Erleben et al., *Physics-Based Animation*, chapter 10), `InitTriangles()` a cloth's triangles as
membranes in plane stress (Etzmuss, Keckeisen and Strasser, Pacific Graphics 2003) with bending
springs. Each element keeps the linear stiffness K of its rest shape; every step takes out its
rotation R (`PolarRotation()` in `energy.h`, the polar decomposition of F = Ds Dm^-1), assembles
K' = R K R^T, and takes one implicit Euler step (mass and stiffness damping, the bending springs'
and the mouse's Jacobians) solved with block-Jacobi preconditioned conjugate gradients.
`stiffness_warping = false` gives plain linear elasticity; `plasticity` the 0.1 demo's yield and
creep. `ElasticForces()` and `ElasticEnergy()` for tests; `ElementStates()` gives each element's rotation,
corotated strain, von Mises stress, plastic strain, volume ratio and turn angle, for a debug view.

`#include "opencloth/meshless_fem.h"`: `MeshlessFem`, meshless finite elements (#58), after Müller,
Keiser, Nealen, Pauly, Gross and Alexa, "Point Based Animation of Elastic, Plastic and Melting
Objects" (SCA 2004), as the 0.1 demo `OpenCloth_MeshlessFEM`. `Init()` takes the particles as
phyxels: each one's k nearest neighbours (`NearestNeighbours()`, ties by index, or lists of your
own), the poly6 kernel weights over three times their mean distance, the masses, densities and
volumes, and the moment matrices. `Step()` is a leapfrog step: each phyxel's deformation gradient
J = I + sum (u_j - u_i) d_j^T by moving least squares, the strain J^T J - I, the stress, the elastic
and volume-conserving forces on it and its neighbours. With ten neighbours the masses do not add up
to the body's (the demo's 4 t block weighs 34 t, and is as much stiffer); `total_mass` scales the
masses and the volumes together. `PhyxelStates()` gives each phyxel's J, rotation, strain, von Mises
stress, det J and turn angle, for a debug view. Leapfrog is explicit: `Rates()` gives the fastest
damping and stiffness rates at the current state (the stiffest mode of M^-1 K by power iteration,
K v from a forward difference of the forces), and `SemiImplicitStableStep(rates)` the largest stable
step. `test_meshless_fem` checks it both ways: for soft, stiff and nearly incompressible beams,
leapfrog at the substeps it asks for is stable, at two thirds of them it blows up.

`#include "opencloth/wind.h"`: the wind (#59). `AddWindForces()` / `ComputeWindForces()` give each
triangle the force 1/2 rho_air A (C_n |u_n| u_n + C_t |u_t| u_t), u the air's velocity relative to the
triangle (u_n across it, u_t along it), a third on each corner: pressure drag and skin friction, the
same from either side (after Meyer et al. 2001 and Keckeisen et al. 2004). With still air it is air
drag. `Gusts` adds an Ornstein-Uhlenbeck offset to the mean wind, from a seeded xorshift generator so
that a run repeats. Every solver takes the forces: `ForceParams::external` for the mass-spring
methods (and through them implicit Euler and IMEX), an `external` argument to `PbdSolver::Predict()`,
`CorotatedFem::Step()` and `MeshlessFem::Step()`. The 0.1 demo `OpenCloth_ExplicitEuler_Wind` added
the wind to gravity instead, the same acceleration on every particle.

`#include "opencloth/pbd.h"`: `PbdSolver`, position based dynamics. `Init()` puts a distance
constraint on every edge and a triangle bending constraint on every bending triple. A step is
`Predict()` (velocity and centre-of-mass damping, predicted positions), `Project()` (the
constraints, the mouse and the ground, `iterations` times), the caller's collisions on
`predicted`, and `Finish()` (new velocities and positions).

`#include "opencloth/xpbd.h"`: `XpbdSolver`, extended position based dynamics (#31; Macklin, Müller
and Chentanez 2016, and "small steps", Macklin et al. 2019). `Init()` makes every spring of
`MakeSprings()` a distance constraint with compliance 1/ks and damping beta = kd/ks;
`AddTriangleBending()` adds PBD's triangle bending (`EvalBendingConstraint()` of `energy.h`) with a
stiffness of its own. Each constraint keeps a Lagrange multiplier over a step's iterations, so the
cloth settles where the springs' forces put it, whatever the iterations: as implicit Euler does on the
same springs. A step is `Predict()` (gravity and external forces, predicted positions), `Project()`
(the constraints, the mouse as a zero-length spring limited to its `max_force`, the ground),
the caller's collisions on `predicted`, and `Finish()`. `MaxStretch()` gives the largest stretch.

`#include "opencloth/sbd.h"`: `SbdSolver`, strain based dynamics (#61; Müller, Chentanez, Kim and Macklin
2014, and the author's Game Engine Gems 3 chapter). `Init()` builds an element per triangle of a cloth
(its rest edges Q in a frame along a warp direction, x by default, and across it) or per tetrahedron of
a soft body; each iteration projects, per element, the stretch along each material axis (|f_i| - 1, the
paper's single-step form, or S_ii - 1), the shear between them (S_ij / (|f_i| |f_j|) or S_ij) and the
area or volume (|f_1 x f_2| - 1, det F - 1), each with its own stiffness in `SbdStiffness`, then PBD's
triangle bending, the mouse and the ground. The prediction, damping and `Finish()` are `PbdSolver`'s.

`#include "opencloth/vbd.h"`: `VbdSolver`, vertex block descent (#32; Chen, Liu, Yang and Yuksel,
SIGGRAPH 2024). Implicit Euler's step is the minimum of the incremental potential G(x) = sum m/(2h^2)
|x - y|^2 + E(x), y = x + h v + h^2 a; VBD moves one particle at a time to the minimum of G with the
others held still, by a Newton step on its own 3x3 block (`f = -m/h^2 (x_i - y_i) - dE/dx_i`,
`H = m/h^2 I + d2E/dx_i^2`, each element's block made positive semidefinite). The energies are added
with `AddSprings()` (the springs of `MakeSprings()`, Rayleigh damping beta = -kd/ks along each spring), `AddTriangles()`
and `AddTets()` (StVK, with a beta of their own; the damping acts on the relative motion only); `Build()` lists each particle's energies and colours
the particles greedily, so that no energy has two of a colour and those of a colour can move in any
order (on a GPU, at once). A step is `Predict()` (y and the initial guess: the previous position,
inertia, inertia and acceleration, or adaptive, in `positions`), the caller's obstacle contacts in
`contacts` (found at `Inertia()`, added as penalty energies k_c/2 d^2 with smoothed Coulomb friction),
`Solve()` (`iterations` sweeps over the colours, with Chebyshev acceleration when `rho` > 0, and the
mouse as a zero-length spring limited to its `max_force`), and `Finish()`. `IncrementalPotential()` and
`PotentialGradient()` give G and its gradient, for the tests.

With `augmented` it is augmented vertex block descent (#62; Giles, Diaz and Yuksel 2025): every
constraint C gets a penalty k and a multiplier lambda, its energy k/2 C^2 + lambda C, and after every
iteration lambda = k C + lambda and k += beta |C| (`AvbdParams`: alpha, beta, gamma, k_start as a
multiple of the particles' m/h^2, k_max). A `VbdSpring` with `hard` is the constraint
|x_a - x_b| <= rest (tension only: an inextensible cloth that folds freely); a finite spring's k
ramps up to its ks; an obstacle's contact is hard, lambda <= 0, with Coulomb friction as a constraint
on the sliding in the cone |lambda_t| <= mu |lambda_n|. Each step warm starts from the last;
`SpringPenalty()`, `SpringLambda()` and `ContactForce()` show the state.

`#include "opencloth/pd.h"`: `PdSolver`, projective dynamics (#33; Liu, Bargteil, O'Brien and Kavan
2013, and Bouaziz, Martin, Liu, Kavan and Pauly 2014). Every energy is a weighted distance to a set,
w/2 |A x - p|^2: `AddSprings()` (A x = x_a - x_b, p of the rest length, weight ks: the mass-spring
spring), `AddTriangles()` and `AddTets()` (A x = F, p its nearest rotation, `PolarRotation()`;
weight 2 mu times the area or volume: the shear part of corotated elasticity). `Solve()` alternates
the local step (every p, on its own) and the global step (M/h^2 + sum w A^T A)(x - y) =
sum w A^T (p - A y), whose matrix depends on the masses, h and the constraints only: `Predict()`
factors it (`BandedCholesky`, its rows in reverse Cuthill-McKee order when that narrows the band, as on a Delaunay sheet) when one of them changed, and each iteration is three solves. Pinned
particles stay where the caller puts them. The mouse is a force on y; contacts are the caller's, on
`positions`; Chebyshev acceleration (Wang 2015) with `rho` > 0 after `chebyshev_delay` iterations. With `self_contacts` (#96, OGC's contact model) the cloth's
contacts with itself are projective terms in the global step, which then assembles its matrix with them
(`block_sparse.h`) and solves it by block-Jacobi preconditioned conjugate gradients from the iterate;
`after_iteration` keeps the positions within OGC's displacement bounds.

`#include "opencloth/fast_projection.h"`: `FastProjectionSolver`, inextensible cloth by fast
projection (Goldenthal, Harmon, Fattal, Bercovier and Grinspun, "Efficient Simulation of
Inextensible Cloth", SIGGRAPH 2007). `AddCloth(cloth, k)` makes every structural (warp and weft)
edge a constraint C = |x_b - x_a|^2 / l - l (`AddConstraint()` adds one) and the shear and bending
edges soft springs (`AddSprings()`). A step is a chain of velocity filters: `Predict()` moves the
cloth with the other forces (`ComputeForces()`; implicit Euler, `ImplicitEuler`, or with `implicit`
off semi-implicit Euler) to x_0; `Project()` then takes fast projection steps while some edge's
strain |len - l| / l is over `tolerance`: (dC W dC^T) y = C and x -= W dC^T y, all at the current
x, the shortest move onto the constraints' linearisation (a Newton step; the matrix has a row per
edge, in the order of the edges' lower particle, so it is banded, and is factored with
`BandedCholesky` each step), halved until |C|^2 falls (a backtracking line search, not in the
paper); the caller's contacts come last, on `positions`, and `Finish()` sets v = (x - x_start) / h.
`Step()` does all of it, with the contacts as a callback, and takes a step whose projection does not
converge in `max_iterations` again as two halves (the paper's remedy for its case Q3), up to
`max_halvings` deep. `ConstraintForce()` gives the force that held each edge, `MaxStrain()` the
largest strain.

`#include "opencloth/ipc.h"`: `IpcSolver`, incremental potential contact (#66; Li, Ferguson,
Schneider, Langlois, Zorin, Panozzo, Jiang and Kaufman, SIGGRAPH 2020, and C-IPC, Li, Kaufman and
Jiang, SIGGRAPH 2021). `Init(cloth, springs)`, then `Step(p, h)`: implicit Euler as the minimum of
the incremental potential, the inertia m/(2h^2) |x - x^|^2, the springs 1/2 ks (len - l)^2 and
`kappa` times the barrier -(d - dhat)^2 ln(d / dhat) on every contact closer than `dhat` (a vertex and
a triangle or two edges of the cloth, from the proximity tests, and a particle and the `ground` or
one of the `spheres`). Newton's method, the Hessian positive semi-definite (each spring's projected
to its positive part, each contact's kappa b''(d) g g^T with g the distance's gradient), solved by
conjugate gradients with the diagonal as preconditioner; the line search keeps every pair 10 % of
its distance apart (its distance can fall by at most its two sides' largest vertex motions, so the
step is at most 0.9 d over that), then backtracks until the energy falls: the cloth never passes
through itself. `kappa` 0 sets it from the masses (ten times a particle's weight at dhat / 2).
Pinned and held particles stay where the caller puts them. Lagged friction (`self_friction`, `ground_friction`, each obstacle's), still meshes (`SetMesh`) and ellipsoids as obstacles, and `thickness`, C-IPC's offset: the cloth's pieces kept at least that far apart, the barrier acting beyond it.

`#include "opencloth/meshless_cloth.h"`: `MeshlessCloth`, meshless cloth (#90), after Yuan, Chen and
Gagalowicz, "Meshless Virtual Cloth" (MIRAGE 2009): the cloth a Kirchhoff-Love thin shell on moving
least squares shape functions, stepped implicitly; with `wrap_columns` the grid's columns go round, a
sleeve with no seam (the paper's twisted sleeves). `#include "opencloth/block_sparse.h"`: a sparse
symmetric matrix of 3 x 3 blocks, a row of blocks a particle, and block-Jacobi preconditioned
conjugate gradients on it, the implicit solve of `CorotatedFem` and `MeshlessCloth`.

`#include "opencloth/ogc.h"`: Offset Geometric Contact (#95, #96; Chen, Hsu, Liu, Macklin, Yang and
Yuksel, SIGGRAPH 2025). `OgcTopology` and `OgcVertexTriangle()` / `OgcEdgeEdge()` filter the
proximity tests' contacts to OGC's sets (a vertex only with the piece of a triangle, a corner, an
edge or the inside, whose block holds it, a piece triangles share once; two edges only by their
insides); `SelfCollision::ogc` gathers through them (with `ogc_edge_slack`, #91: the
in-solver contacts' search also keeps two edges whose lines' closest points are within the slack of both). `OgcContactEnergy`: OGC's contact energy
(k/2 (r - d)^2, a log barrier below r/2, lagged friction) for a solver's vertex steps, in
`VbdSolver` and `GridVbd` (`self_contacts`); `Correct()` / `Project()`: the same contacts as hard
constraints (zero compliance, position-based friction) for XPBD's iterations; `Projections()` /
`AddProjection()`: as projective terms (the normal part at the radius, the tangential part where the pair
started) for PD's global step. `ImplicitTerms()` / `AddImplicit()`: as terms of an implicit step for the velocities (their push in
b, their blocks h^2 M in A; `OgcAddForces`, `OgcAddProduct`, `OgcImplicitExtra` apply them) for `ImplicitEuler`,
`CorotatedFem` and `MeshlessCloth` (`self_contacts`; the latter two through `BlockJacobiPcg`'s `BlockExtra`). `SelfCollision::Bounds()`: OGC's per-vertex
displacement bounds. `test_ogc` checks them against brute force and the energy's gradient.

The GPU methods' CPU twins, each the same computation as the shaders operation for operation, so
that the GPU can be checked against it: `grid_spring_verlet.h` (`GridSpringVerlet`),
`grid_explicit_euler.h` (explicit, semi-implicit, midpoint and RK4 Euler), `grid_implicit_euler.h`,
`grid_imex.h`, `grid_xpbd.h`, `grid_sbd.h`, `grid_vbd.h` (VBD and AVBD), `grid_pd.h`, with
`grid_triangles.h` (the grids' triangles as the shaders find them); `list_corotated_fem.h` and
`list_meshless_fem.h` for the soft bodies. The GPU methods' pages in the wiki say how each is checked.

`#include "opencloth/jacobi_verlet.h"`: `JacobiVerlet`, Jakobsen's position-based Verlet ("Advanced
Character Physics", GDC 2001) as fragment shaders compute it, after Simon Green, "Stupid OpenGL
Shader Tricks" (NVIDIA, GDC 2003): a Verlet step with damping and gravity, then `iterations` Jacobi
passes in which every particle moves by the mean of its distance constraints to its structural,
shear and bending neighbours on the grid (and the mouse), followed by the caller's collisions. No
forces or masses. It is the CPU version of the GPU demo `demos/pbd_glsl` and of the web app's GPU
Verlet, to check them against.

A step of each 0.1 demo put together from these pieces:

```cpp
// explicit Euler, 48 substeps of h
ComputeForces(p, springs, params, mouse, f);
IntegrateExplicitEuler(p, f, h);
CollideGround(...); CollideEllipsoid(...);          // velocity 0 on an ellipsoid hit
LimitStrain(p, springs, h);

// Verlet, 24 substeps
VerletVelocities(p, x_last, h, v);
ComputeForces(p, v, springs, params, mouse, f);
IntegrateVerlet(p, x_last, f, h);
CollideGround(...); CollideEllipsoid(...);          // x_last = x on an ellipsoid hit
LimitStrainPositions(p, springs);

// implicit Euler, one step of 1/60 s
ComputeForces(p, springs, params, mouse, f);
implicit.Step(p, springs, f, mouse, dt);
CollideGround(...); CollideEllipsoid(...);
LimitStrain(p, springs, dt);

// PBD, one step of 1/60 s
pbd.Predict(p, dt);
pbd.Project(p, pbd_mouse, ground);
CollideEllipsoid(..., pbd.predicted ...);
pbd.Finish(p, dt);
```

`opencloth/vec3.h` also has `Cross`, `Normalize` and a `Mat3` (column major, `Inverse`,
`Transpose`, `OuterProduct`) for the implicit solver and the PBD damping, computed as GLM does.

The demos in `demos/` use the core's solvers, each in one short file.

## Energies and constraints

`#include "opencloth/energy.h"`: the elastic energies, written once for every solver. Each gives its
energy, its gradient dE/dx_i per particle (the force is minus that), its Hessian as 3x3 blocks
d2E/dx_i dx_j, and a constraint form C(x) with dC/dx_i for position based solvers.

| Function | Details |
|---|---|
| `DistanceHessian()`, `EvalDistance()` | The distance energy E = k/2 (l - rest)^2, l the length of a combination u of particles: its 3x3 Hessian with respect to u, exact or clamped (the part across u dropped under compression, so that it stays positive definite), and C = l - rest with n = u/l. |
| `SpringEnergy()`, `SpringGradient()`, `SpringHessian()` | A spring, u = x_a - x_b. Implicit Euler's df/dx is minus the clamped Hessian, and PBD's distance constraint is this C and n. |
| `BendingEnergy()`, `BendingGradient()`, `BendingHessian()`, `EvalBendingConstraint()` | PBD's triangle bending (Kelager et al. 2010) as an energy: u = x_c - (x_a + x_b + x_c)/3, the middle particle's offset from the triangle's centre. |
| `Lame`, `LameFromYoung()`, `MembraneLameFromYoung()` | Lame parameters from Young's modulus and Poisson's ratio, for a volume or for a membrane in plane stress. |
| `TriangleRest`, `MakeTriangleRest()`, `TetRest`, `MakeTetRest()`, `DeformationGradient()` | An element's rest shape (Dm^-1 and its area or volume) and its deformation gradient F = Ds Dm^-1. |
| `StvkEnergy()`, `StvkGradient()`, `StvkHessian()`, `StvkVertex()` | St. Venant-Kirchhoff elasticity of a triangle or a tetrahedron, with the exact Hessian; `StvkVertex()` gives one vertex's gradient and its own block only, for vertex block descent. |
| `ProjectPositiveSemidefinite()` | The nearest positive semidefinite matrix to a 3x3 block: its negative eigenvalues set to 0 (a positive definite block is returned as it is). |
| `PolarRotation()` | The rotation R of F = R S (polar decomposition, from the eigenvectors of F^T F), for a 3 x 3 F or a triangle's 3 x 2 one; always a proper rotation, also for an inverted or flat element (Irving et al. 2004). Used by the corotated elements. |
| `EnergyConstraint()` | Any energy as a constraint, C = sqrt(2 E), dC/dx = (dE/dx)/C, as XPBD uses for finite elements. |

The references for each formula (Baraff and Witkin 1998, Choi and Ko 2002, Müller et al. 2007,
Kelager et al. 2010, Sifakis and Barbič 2012, Bonet and Wood 2008, Volino et al. 2009, Timoshenko and
Goodier 1970, Macklin et al. 2016, Servin et al. 2006, Müller et al. 2002, Irving et al. 2004, Chen et al. 2024) are listed in
`energy.h`.

Damping is not an energy, so each solver keeps its own. `tests/test_energy.cpp` checks every
gradient and Hessian against central differences, at rest, under a rigid rotation and against closed
forms; implicit Euler and PBD give the same results as before to the last bit.

## Orders

The particle, edge, triangle and bending orders are the demos' own, so a demo moving to the core
keeps the same results, including the order a PBD solver visits its constraints:

- **Particles:** row by row (`j`), along each row by `i`.
- **Edges:** along `u` row by row, then along `v` column by column, then both diagonals of each quad.
- **Triangles:** two per quad, quad by quad, with diagonals alternating like a checkerboard.
- **Bending:** along `v` column by column, then along `u`.

One difference from the mass-spring demos' old loops: they added the last bend spring of every row and
column twice, and in a different order. The core has each bending triple once, so those demos moved
slightly when they changed to the core: a few millimetres to about 1.5 cm in the first second of the
hanging cloth, on a 4 m cloth. The CCD demo also changed slightly: its collision edges now come from
`UniqueTriangleEdges()`, in a different order than its own loop had, so collisions are resolved in a
different order, and its ribbons and the sphere cloth are placed by `MakeGrid()`, which can round a
position differently in the last bit. Everything else is bit for bit the same.

## Building and testing

The core is built with the rest of the project, and `ctest --test-dir build` runs its tests. It also
builds on its own, without OpenGL:

```
cmake -S core -B build-core
cmake --build build-core
ctest --test-dir build-core
```

Every test is built twice and runs in both precisions: `test_x` with `opencloth_core` and
`test_x_float` with `opencloth_core_float`.

`tests/bench_solvers.cpp` (#60) is not a test: built with them, run by hand in a Release build, it
compares the CPU cloth methods on fixed scenes and prints four tables:
- A: the apps' defaults on their ellipsoid scene: the time per frame, the stretch and the kinetic
  energy at the end;
- B: the methods on springs given the same undamped springs, against RK4 at 400 substeps: the error
  after 1 s against the time per frame as their substeps and iterations change;
- C: the inextensible methods (PBD, SBD, AVBD, ESIC): stretch against time;
- D: the time per frame at 10, 20 and 40 quads per side;
- E: the contact benchmark scenes (`contact_scenes.h`, #64), every method with self-collision where
  the apps have it (IPC with its own barrier, as in the app): the time per frame, the cloth's crossings at the end and the most at any frame
  (`CountIntersections`), the particles moved in impact zones and those the fail-safe put back, the stretch, the deepest a particle
  went into the ground or the sphere, how far the cloth turned with the spinning sphere and how
  much of it got through the funnel's neck.
`--csv dir` writes them for `tools/plot_solver_comparison.py`; `--quick` runs a short version;
`--part X` runs one part, and in E `--scene N` one scene and `--method name` the methods whose
names contain it. `--skip-scene N` leaves a scene out
(`--skip-scene 5`: the three layers, about 45 minutes of E's two hours). Each
method is a short loop over the core's solvers, as in `test_stability`. The results are on the
wiki's Solver Comparison page.

`tests/test_energy.cpp` checks the energies of `energy.h` (see above).

`tests/test_corotated_fem.cpp` checks the polar decomposition (also of inverted and flat elements and
a triangle's 3 x 2 F), that a body at rest and a rigidly moved one have no elastic force with stiffness
warping (and do without), that small strains give the linear (St. Venant-Kirchhoff) energy, the 0.1
demo's block against the demo after one second (4 mm apart, 1 cm allowed: the demo stopped its conjugate gradients
after 20 iterations, which damps the swing), the settled sag against a beam, and a hanging cloth of
triangles.

`tests/test_meshless_fem.cpp` checks the nearest neighbours, that phyxels at rest or moved rigidly have
no strain and do not move, that a uniform stretch gives every phyxel its J, strain and stress (moving
least squares reproduces a linear displacement), the 0.1 demo's block against the demo after one second
with the demo's neighbour lists (4 µm apart, 0.1 mm allowed) and with the core's own (5 cm: other
neighbours among those at the same distance), and the app's beam with its masses scaled.

`tests/test_wind.cpp` checks the wind: none in still air or with the air, the face-on pressure drag and
the edge-on skin friction against 1/2 rho C A u^2 and how they are shared, the same force from either
side, none on fixed particles, a falling sheet's terminal speed sqrt(2 m g / (rho C_n A)) (to 0.5 %),
repeatable gusts with the spread asked for, and every solver blown downwind.

`tests/test_xpbd.cpp` checks XPBD: a mass on a spring settles at m g / k with 1 iteration or 50, and the
multiplier is the spring's tension; a hanging cloth settles within 1 cm of implicit Euler's shape on the
same springs with 20 or 100 iterations, or 20 small steps of one; one converged step from a stretched
cloth within 10 % of implicit Euler's; rigid motion; damping; the mouse's force limit; and triangle
bending holding a clamped cloth up. `test_stability` runs XPBD and XPBD with self-collision.
`tests/test_sbd.cpp` checks strain based dynamics: every constraint's gradient against central
differences (triangle and tetrahedron, both forms), nothing moving at rest or under a rigid motion,
the stretch |f_i| - 1 met in one projection (S_ii - 1 is not), the normalised shear leaving a pure
stretch alone and removing a shear, area and volume restored, a cloth soft across its weft stretching
there (27 %) and not along its warp, and the soft body settling. `test_stability` runs SBD too.

`tests/test_vbd.cpp` checks vertex block descent on springs, StVK triangles and StVK tetrahedra: no
energy has two particles of a colour, and each colour's particles moved the other way round give the
same steps to the last bit; a step solved to convergence is the minimum of G (its gradient about
1e-11 m g) and the minimum that Newton's method finds on the whole system with its exact Hessian (to
1e-14 m), and G never goes up from one iteration to the next; Chebyshev acceleration gets nearer in the
same iterations; on the same springs a converged step is within 3 % of XPBD's (which drops the change
of the gradients) and 10 % of the linearised implicit Euler step; a hanging cloth settles where
implicit Euler's does with 10 iterations, or 5 substeps of 2; a spring loses exactly implicit Euler's
energy, 1 / (1 + (omega h)^2) a step, and Rayleigh damping takes the rest; a particle sliding with
friction mu stops after v^2 / (2 mu g) (3 %); a dropped cloth rests on the ground; rigid motion, which
Rayleigh damping leaves alone (it damps the relative motion only).

`test_stability` runs VBD on the springs and on StVK triangles.

`tests/test_avbd.cpp` checks augmented vertex block descent: with nothing hard and every spring below
k_start it is VBD to the last bit; a pendulum on a hard rod keeps its length within 0.01 % and never
gains energy, a chain of ten hard links within 2 %; springs of 10^7 N/m make VBD's cloth gain energy
and never AVBD's; an inextensible hanging cloth stretches less than 1 %; a 1 kg particle rests on the
ground pushed by exactly its weight, with no penetration (a penalty of 10^4 N/m lets it sink 8 mm); a
particle on a 20 degree slope holds with friction 0.5 and slides with 0.2 as g (sin - mu cos) says
(to 0.1 %), and one sliding on the ground stops after v^2 / (2 mu g) (0.5 %). `test_stability` runs
AVBD with an inextensible cloth.

`tests/test_pd.cpp` checks projective dynamics on springs, triangle strain and tetrahedron strain: a
step solved to convergence is the minimum of G (its gradient about 1e-11 m g) and G never goes up;
on the springs a converged step is VBD's to 1e-14 m; Chebyshev acceleration gets nearer in the same
iterations; the matrix is factored once, and again only when a particle is pinned or unpinned or h
changes, and a pinned corner moved by the caller pulls the cloth along; a hanging cloth settles where
implicit Euler's does; a spring loses exactly implicit Euler's energy; rigid motion; the mouse.

`test_stability` runs PD on the springs and on strain constraints.

`tests/test_fast_projection.cpp` checks fast projection: a pendulum's projection lands on the closest
point of its circle (fast projection is exact for one constraint), keeps the rod's length to 1e-10 m
and never gains energy; the strain falls quadratically from one projection step to the next (0.11,
0.01, 4e-4, 3e-7, 5e-14); each link of a chain hanging at rest holds the weight below it (to g h^2 / l);
a hanging cloth keeps every warp and weft edge within the permissible strain at every step for 10 %,
1 %, 0.1 % and 0.01 %, at about one projection step a step; a free cloth keeps its momentum to
rounding; a taut row pushed sideways (near case Q3) stays finite and goes back to its line; the
contacts run once per (half) step, after the projection, and a dropped cloth comes to rest on the
ground.

`test_stability` runs ESIC with the apps' defaults.

`tests/test_tet_mesh.cpp` checks the tetrahedral blocks: counts, positive volumes that fill the box, the
masses, a closed surface whose edges are each used once in each direction and which encloses the
box's volume (so it faces out), and the 0.1 demo's particle and tetrahedron order.

`tests/test_interaction.cpp` checks the colliders, picking, the mouse spring and the stepper.

`tests/test_ccd.cpp` checks the cubic's roots; a vertex falling through a triangle, a triangle rising
through a vertex, an edge through an edge, a pair passing beside each other, a pair ending close, and a
tiny motion through the plane (the backup); and `SelfCollision` on a sheet tilting through another (free
or pinned) and a cloth folded onto itself for 40 steps, with no intersection left.

`tests/test_broad_phase.cpp` checks that the BVH (built, refitted, rebuilt, and built again by itself when three stacked cloths slide apart, but not for a small motion) and the spatial hash
(with large and small cells) find exactly the pairs of testing all pairs, on a flat, a folded and a
crumpled cloth, and that the tree is balanced.

`tests/test_contact_scenes.cpp` checks the benchmark scenes: the cloths, the held particles and the
obstacles, clear of each other at the start; the sphere's spin (its angle the integral of its rate,
its surface's velocity); the ribbon's ends (where they start, turned the opposite ways, half a turn
mirrored across the axis, still 1 m apart at the end, MoveHeld's velocity their rate, HoldAt where
they are); the layers turned 15 degrees apart; the contacts of the ground, the sphere
and the funnel (a path through its wall caught, back to the side it came from); and two seconds of
each scene with PBD and the collision pass: finite, above the ground, off the sphere, no crossings (the
collision pass's last CCD check can leave a fold a little inside an obstacle: the test allows 1.5 cm).

`tests/test_collision_pass.cpp` checks the collision pass: an upper sheet falling 10 cm through a
lower one in one step ends under it without CCD (and with self-collision alone, which keeps close
layers apart) and stays above it, the thickness apart, with CCD; self-collision's friction slows
one sheet sliding over another; a stack pressed onto the ground comes apart without the bottom
sheet going into the ground; the obstacles' friction slows a particle sliding along the ground.

`tests/test_contact.cpp` checks the contacts: the obstacles give the colliders' positions and
`ContactVelocity`, the responses separate a pair to the thickness and keep its momentum and centre
of mass, friction stops at most the sliding, and the closest points and normals of the narrow phase.
`tests/test_solvers.cpp` runs the explicit Euler, semi-implicit Euler, Verlet, implicit Euler, IMEX and 
PBD demos' scene (the hanging cloth falling onto the ellipsoid) for one second with the core's solvers and compares the
positions with `tests/reference_0_1.h`, recorded from the 0.1 demos. In float, with GCC and Clang
they match to the last bit; the test allows 1 mm for compilers that round differently or fuse
multiply-adds (about 0.4 mm at most with GCC's `-ffp-contract=fast`). In double the demos' float
rounding is gone and contact with the ellipsoid amplifies the difference to about 2 mm, so the
double test allows 1 cm. It also checks that semi-implicit Euler and Verlet take the same steps (their
cloths differ by rounding only), and the stable step of semi-implicit Euler on a single spring.
IMEX solves its filter with a banded Cholesky factorization where the 0.1 demo inverted the matrix,
so it matches to rounding (a few micrometres), not to the last bit; the test also checks the factorization against a dense solve,
and that IMEX's corrector makes the angular momentum change exactly as the true forces say.

`tests/test_stability.cpp` runs every method without a window for 10 s of the apps' scene: the cloth
falls onto the ellipsoid, its free corner is dragged around and under it, then it is let go. After
every step all positions and velocities must be finite, no particle below the ground or deep in the
ellipsoid, and without a pull the energy (kinetic, gravitational and spring) may not grow by more
than 2 % of the initial energy; at the end the cloth must have settled. It runs with the apps'
defaults and both ellipsoid contacts. The no-intersection check (#48): after every step it counts the
edges that properly cross a triangle (`CountIntersections`). "PBD + self-collision" (PBD with
`SelfCollision`) must have none at any step; for the other methods, which have no self-collision, the
table's "crossings" column shows the most at any step, 13 to 121: the drag folds their cloth through
itself.

`tests/test_cloth.cpp` checks counts, masses, rest lengths, triangle orientation and area, mesh
topology and pinning, and compares `MakeGrid()` with a copy of the demos' setup loops for the cloth
sizes the demos use.

_Last modified: 31 December 2026_
