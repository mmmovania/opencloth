# OpenCloth core

`opencloth_core` holds the cloth data that the demos share. It has no OpenGL and no dependency
beyond the C++14 standard library, so it builds anywhere, including headless machines, and its
arrays can be handed straight to a GPU buffer.

All demos keep their particles in it: the mass-spring, position based dynamics (PBD), CCD, FEM and
GPU demos. The GPU demos pack the positions into RGBA floats for their textures, buffers
and kernels. The FEM demos are not cloths: they use `ParticleData` and `Vec3Array` for
their nodes, with their own tetrahedra or neighbours. Each demo builds its
cloth with `MakeGrid()`, which creates the same data, in the same order, as the demos' own loops
did.

## What is in it

`#include "opencloth/cloth.h"`, everything in namespace `opencloth`:

| | |
|---|---|
| `Vec3Array` | Three float arrays `x, y, z` for other per-particle vectors a solver keeps: forces, predicted positions, saved states. |
| `ParticleData` | Structure of arrays: `x, y, z` positions, `vx, vy, vz` velocities, `mass` and `inv_mass`, one `std::vector<float>` each. `inv_mass` 0 means the solver must not move the particle. |
| `Cloth` | The particles plus the mesh. |
| `Cloth::edges` | Structural and shear links, two indices per edge, with `edge_rest` (rest length) and `edge_kind` (`Structural` or `Shear`). These are the springs of the mass-spring demos and the distance constraints of the PBD demos. |
| `Cloth::triangles` | Three indices per triangle, all facing the same way. |
| `Cloth::bending` | Particles two apart along a row or a column plus the one between them: `(end a, end b, middle)`, with `bending_rest`, the distance between the ends. Mass-spring demos use the two ends as a bend spring, PBD demos all three for triangle bending. |
| `Cloth::pinned` | Particles held still. `Pin(i)` and `Unpin(i)` keep the list and `inv_mass` in step. |
| `Cloth::ComputeRestLengths()` | Takes the rest lengths from the current positions. |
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

## Using it from GLM code

The demos do their maths with GLM. `common/cloth_glm.h` (outside the core, since the core does not
depend on GLM) lets them index the arrays as if they were `glm::vec3`s:

```cpp
#include "cloth_glm.h"
opencloth::Vec3Span X = opencloth::Positions(cloth.particles), V = opencloth::Velocities(cloth.particles);
X[i] += h * V.get(i);              // reads and writes x[i], y[i], z[i]
X[i].y = 0;                        // one component
glm::vec3 d = X[a] - X[b];
float l = glm::length(X[a] - X[b]);
```

`X[i]` is a reference to the three floats; it converts to `glm::vec3` wherever one is expected. GLM's
function templates do not convert their arguments, so they take `X.get(i)` or `X[i].get()`. Every
operation works on the components as GLM does, so the results are bit for bit those of a
`std::vector<glm::vec3>`. `Copy()`, `Fill()` and `Snapshot()` copy, fill and save whole arrays.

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

The core is built with the rest of the project, and `ctest --test-dir build` runs its test. It also
builds on its own, without OpenGL:

```
cmake -S core -B build-core
cmake --build build-core
ctest --test-dir build-core
```

`tests/test_cloth.cpp` checks counts, masses, rest lengths, triangle orientation and area, mesh
topology and pinning, and compares `MakeGrid()` with a copy of the demos' setup loops for the cloth
sizes the demos use.
