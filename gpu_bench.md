# GPU checks and benchmarks

## gpu_checks

```
OpenGL 3.3.0 NVIDIA 621.47, NVIDIA GeForce RTX 5090/PCIe/SSE2
  ok   scatter-add by blending: 5292 contributions into 1323 texels, largest error 4.8e-07 (0.35 ms)
  ok   scatter-add by sorting and gathering: largest error 4.8e-07 (105 sort passes, 1.09 ms)
  ok   bitonic sort of 1323 pairs (4096 texels): as std::sort, 78 passes (0.94 ms)
  ok   lower bounds of 5292 keys: as std::lower_bound
  ok   spatial hash of 1323 particles (21x63, 4096 slots): built in 80 passes (0.41 ms), 3.6 neighbours each as all pairs (0.14 ms)
  ok   spatial hash: each particle's nearest as all pairs (0 differ); longest slot 8
  ok   self-collision of scene 5's layers (the box hash, built in 138 passes, 0.77 ms): 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 23.10 ms, at most 49 contacts a particle; a push 0.44 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision of scene 5's layers (the linear BVH, built and refitted, built in 135 passes, 0.79 ms): 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 10.29 ms, at most 49 contacts a particle; a push 0.29 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision: the linear BVH finds the box hash's contacts for every particle (0 differ)
  ok   displacement bounds (OGC) on scene 5's layers through the box hash: GPU as the CPU's brute force to 6.3e-08 m (bounds 0 to 0.034 m)
  ok   displacement bounds, each particle's query radius its own (mean 0.0594 m, of 0.08 m): GPU as the CPU's brute force to 6.3e-08 m (bounds 0 to 0.034 m)
  ok   displacement bounds (OGC) on scene 5's layers through the linear BVH: GPU as the CPU's brute force to 6.3e-08 m (bounds 0 to 0.034 m)
  ok   displacement bounds, each particle's query radius its own (mean 0.0594 m, of 0.08 m): GPU as the CPU's brute force to 6.3e-08 m (bounds 0 to 0.034 m)
  ok   self-collision on the velocities (scene 5's layers): 2992 pairs gathered ahead, 4 sweeps change 33 velocities, GPU as CollisionPass::ApplyVelocities to 8.6e-08 m and 1.1e-05 m/s (the search 12.47 ms, at most 91 contacts a particle; the sweeps 11.18 ms)
  ok   displacement bounds in the last sweep: 368 particles cut back, each within its bound to 5.9e-08 m, at its move's velocity to 3.3e-08 m/s
  ok   self-collision of scene 5's layers (the box hash, Offset Geometric Contact's sets, built in 138 passes, 0.85 ms): 498 pairs (115 vertex-triangle, 383 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 2.1e-06 m (the search 15.07 ms, at most 27 contacts a particle; a push 0.20 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 2.2e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision of scene 5's layers (the linear BVH, built and refitted, Offset Geometric Contact's sets, built in 135 passes, 0.92 ms): 498 pairs (115 vertex-triangle, 383 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 2.1e-06 m (the search 11.02 ms, at most 27 contacts a particle; a push 0.26 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 2.2e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   Offset Geometric Contact's sets: the linear BVH finds the box hash's for every particle (0 differ)
  ok   self-collision on the velocities (scene 5's layers, Offset Geometric Contact's sets): 1440 pairs gathered ahead, 4 sweeps change 4 velocities, GPU as CollisionPass::ApplyVelocities to 8e-08 m and 1.5e-06 m/s (the search 9.43 ms, at most 34 contacts a particle; the sweeps 0.61 ms)
  ok   OGC's contact energy (1434 pairs within 2r): 287 particles in contact, the forces as OgcContactEnergy's to 13 N (of 7.6e+04), the Hessian blocks to 1.2e+06 N/m (of 6.7e+09), 0 counts differ
  ok   OGC's contacts as constraints (1434 pairs within 2r): 287 particles in contact, the corrections as OgcContactEnergy::Correct's to 3.6e-07 m (of 0.0082), 0 counts differ
  ok   OGC's contacts as projective terms (1434 pairs within 2r): 287 particles in contact, b, the neighbours' sum and A's blocks as OgcContactEnergy::AddProjection's to 0.053 N (of 1.4e+03), 0.11 N (of 6e+02), 83 N/m (of 3.5e+05), 0 counts differ
  ok   OGC's contacts in an implicit step and IMEX's own blocks (1434 pairs within 2r): 287 particles in contact, the pushes as OgcContactEnergy::AddImplicit's to 1.8 N (of 3.3e+03), the blocks times a vector to 3.5e+04 (of 4e+07), 0 counts differ
  ok   OGC's contacts as the explicit methods' capped forces: as OgcContactEnergy::AddExplicit's to 37 N (of 2.4e+05)
  ok   OGC's grid topology by arithmetic: 1323 particles' owners and neighbours, 3720 edges' owners and far corners as OgcTopology's (0, 0 differ)
  ok   funnel field 91x56x91 (20 mm cells, built in 1729 ms): GPU as SdfCollider to 1.6e-07 m
  ok   funnel field: gradient as SdfCollider::Normal to 8.4e-06
  ok   funnel field within 3 cm of the wall: 8.3 mm from the exact distance (the interpolation, under half a cell)
all checks passed
```

## method 16, scene 1

GPU PBD (GLSL): set up in 7671.8 ms (shaders compiled), first 2 steps in 14809.7 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 34.79 | 0 | 0 | | | 0.8 % | 0.0 cm |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 5 % (1.70 ms), limit 0 % (0.05 ms), broad phase 1 % (0.42 ms), search 41 % (14.46 ms), bounds 52 % (18.24 ms)
  self-collision lists: at most 10 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 16, scene 2

GPU PBD (GLSL): set up in 32.1 ms (shaders compiled), first 2 steps in 91.4 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 31.87 | 0 | 0 | | | 0.8 % | 0.0 cm | 1038 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 5 % (1.61 ms), limit 0 % (0.05 ms), broad phase 1 % (0.42 ms), search 48 % (15.36 ms), bounds 45 % (14.50 ms)
  self-collision lists: at most 6 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 16, scene 3

GPU PBD (GLSL): set up in 30.8 ms (shaders compiled), first 2 steps in 94.2 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 92.80 | 0 | 0 | | | 8.2 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 13 % (12.36 ms), limit 0 % (0.05 ms), broad phase 0 % (0.42 ms), search 49 % (45.26 ms), bounds 37 % (34.80 ms)
  self-collision lists: at most 70 pairs on a particle (they hold 63), at most 1 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 16, scene 4

GPU PBD (GLSL): set up in 31.5 ms (shaders compiled), first 2 steps in 491.3 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 82.55 | 0 | 0 | | | 0.6 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 20 % (16.40 ms), limit 0 % (0.05 ms), broad phase 1 % (0.43 ms), search 44 % (36.86 ms), bounds 35 % (29.14 ms)
  self-collision lists: at most 55 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 16, scene 5

GPU PBD (GLSL): set up in 32.5 ms (shaders compiled), first 2 steps in 117.1 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 189.02 | 0 | 0 | | | 1.2 % | 0.0 cm | 859 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 18 % (34.51 ms), limit 0 % (0.07 ms), broad phase 0 % (0.64 ms), search 51 % (96.73 ms), bounds 30 % (57.30 ms)
  self-collision lists: at most 67 pairs on a particle (they hold 63), at most 2 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 17, scene 1

GPU Mass Spring Verlet (GLSL): set up in 41.6 ms (shaders compiled), first 2 steps in 752.6 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 72.59 | 0 | 0 | | | 3.2 % | 0.0 cm |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (0.55 ms), limit 0 % (0.20 ms), broad phase 1 % (1.01 ms), search 48 % (34.88 ms), bounds 50 % (36.21 ms)
  self-collision lists: at most 4 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 17, scene 2

GPU Mass Spring Verlet (GLSL): set up in 35.4 ms (shaders compiled), first 2 steps in 154.2 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 69.42 | 0 | 0 | | | 2.9 % | 0.0 cm | 964 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (0.54 ms), limit 0 % (0.19 ms), broad phase 1 % (1.01 ms), search 53 % (36.97 ms), bounds 44 % (30.86 ms)

## method 17, scene 3

GPU Mass Spring Verlet (GLSL): set up in 34.3 ms (shaders compiled), first 2 steps in 711.1 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 748.57 | 0 | 0 | | | 11.7 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (3.90 ms), limit 1 % (4.76 ms), broad phase 1 % (7.14 ms), search 63 % (470.75 ms), bounds 35 % (262.77 ms)
  self-collision lists: at most 44 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 17, scene 4

GPU Mass Spring Verlet (GLSL): set up in 43.3 ms (shaders compiled), first 2 steps in 654.2 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 277.98 | 0 | 0 | | | 3.6 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (1.60 ms), limit 0 % (0.44 ms), broad phase 1 % (2.04 ms), search 69 % (191.05 ms), bounds 30 % (82.73 ms)
  self-collision lists: at most 32 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 17, scene 5

GPU Mass Spring Verlet (GLSL): set up in 37.0 ms (shaders compiled), first 2 steps in 205.6 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 149.07 | 0 | 0 | | | 3.0 % | 0.0 cm | 309 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (1.01 ms), limit 1 % (0.87 ms), broad phase 1 % (1.60 ms), search 57 % (85.75 ms), bounds 40 % (60.10 ms)
  self-collision lists: at most 29 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 18, scene 1

GPU Implicit Euler (GLSL): set up in 78.9 ms (shaders compiled), first 2 steps in 1183.5 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 61.92 | 0 | 0 | | | 2.1 % | 0.0 cm |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 16 % (9.71 ms), limit 0 % (0.31 ms), broad phase 2 % (0.95 ms), search 38 % (23.74 ms), bounds 44 % (27.38 ms)
  self-collision lists: at most 3 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 18, scene 2

GPU Implicit Euler (GLSL): set up in 36.7 ms (shaders compiled), first 2 steps in 150.4 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 57.36 | 0 | 0 | | | 1.8 % | 0.0 cm | 1035 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 17 % (9.64 ms), limit 0 % (0.19 ms), broad phase 1 % (0.74 ms), search 44 % (25.36 ms), bounds 37 % (21.54 ms)
  self-collision lists: at most 3 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 18, scene 3

GPU Implicit Euler (GLSL): set up in 38.2 ms (shaders compiled), first 2 steps in 140.9 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 120.37 | 0 | 0 | | | 8.5 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 18 % (21.86 ms), limit 1 % (0.87 ms), broad phase 1 % (0.69 ms), search 45 % (54.35 ms), bounds 35 % (42.75 ms)
  self-collision lists: at most 33 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 18, scene 4

GPU Implicit Euler (GLSL): set up in 36.8 ms (shaders compiled), first 2 steps in 531.6 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 299.44 | 0 | 0 | | | 0.9 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 17 % (50.23 ms), limit 1 % (1.58 ms), broad phase 0 % (0.68 ms), search 58 % (174.72 ms), bounds 24 % (72.84 ms)
  self-collision lists: at most 58 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 18, scene 5

GPU Implicit Euler (GLSL): set up in 37.1 ms (shaders compiled), first 2 steps in 189.0 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 303.59 | 0 | 0 | | | 10.0 % | 0.0 cm | 1007 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 22 % (67.53 ms), limit 0 % (0.91 ms), broad phase 0 % (1.04 ms), search 50 % (152.04 ms), bounds 27 % (82.51 ms)
  self-collision lists: at most 64 pairs on a particle (they hold 63), at most 1 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 19, scene 1

GPU Explicit Euler (GLSL): set up in 117.1 ms (shaders compiled), first 2 steps in 1543.4 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Explicit Euler (GLSL) | 164.83 | 0 | 0 | | | 1.7 % | 0.0 cm |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (1.07 ms), limit 0 % (0.45 ms), broad phase 1 % (2.37 ms), search 49 % (80.53 ms), bounds 49 % (80.67 ms)
  self-collision lists: at most 5 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 19, scene 2

GPU Explicit Euler (GLSL): set up in 37.1 ms (shaders compiled), first 2 steps in 277.2 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Explicit Euler (GLSL) | 158.43 | 0 | 0 | | | 1.4 % | 0.0 cm | 1019 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (1.08 ms), limit 0 % (0.43 ms), broad phase 1 % (2.36 ms), search 54 % (85.82 ms), bounds 43 % (68.93 ms)

## method 19, scene 3

GPU Explicit Euler (GLSL): set up in 33.4 ms (shaders compiled), first 2 steps in 3639.4 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Explicit Euler (GLSL) | 3748.17 | 0 | 0 | | | 10.4 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (19.56 ms), limit 0 % (6.54 ms), broad phase 1 % (33.68 ms), search 63 % (2356.18 ms), bounds 36 % (1336.17 ms)
  self-collision lists: at most 51 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 19, scene 4

GPU Explicit Euler (GLSL): set up in 41.9 ms (shaders compiled), first 2 steps in 1451.6 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Explicit Euler (GLSL) | 553.27 | blew up | | | | | | |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (6.92 ms), limit 0 % (1.70 ms), broad phase 2 % (9.89 ms), search 66 % (367.84 ms), bounds 30 % (166.90 ms)
  self-collision lists: at most 116 pairs on a particle (they hold 63), at most 12 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 19, scene 5

GPU Explicit Euler (GLSL): set up in 40.2 ms (shaders compiled), first 2 steps in 406.0 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Explicit Euler (GLSL) | 243.63 | blew up | | | | | | |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (2.56 ms), limit 0 % (0.47 ms), broad phase 1 % (3.59 ms), search 58 % (140.68 ms), bounds 39 % (96.09 ms)
  self-collision lists: at most 73 pairs on a particle (they hold 63), at most 1 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 20, scene 1

GPU Semi-implicit Euler (GLSL): set up in 47.2 ms (shaders compiled), first 2 steps in 152.4 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Semi-implicit Euler (GLSL) | 69.78 | 0 | 0 | | | 1.7 % | 0.0 cm |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (0.56 ms), limit 0 % (0.21 ms), broad phase 1 % (1.02 ms), search 48 % (33.83 ms), bounds 49 % (34.42 ms)
  self-collision lists: at most 10 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 20, scene 2

GPU Semi-implicit Euler (GLSL): set up in 35.3 ms (shaders compiled), first 2 steps in 145.7 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Semi-implicit Euler (GLSL) | 69.32 | 0 | 0 | | | 1.4 % | 0.0 cm | 1008 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (0.56 ms), limit 0 % (0.20 ms), broad phase 1 % (1.02 ms), search 53 % (36.63 ms), bounds 45 % (31.09 ms)
  self-collision lists: at most 10 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 20, scene 3

GPU Semi-implicit Euler (GLSL): set up in 36.6 ms (shaders compiled), first 2 steps in 749.2 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Semi-implicit Euler (GLSL) | 735.79 | 0 | 0 | | | 11.5 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (3.80 ms), limit 0 % (1.18 ms), broad phase 1 % (6.56 ms), search 62 % (453.12 ms), bounds 37 % (271.84 ms)
  self-collision lists: at most 43 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 20, scene 4

GPU Semi-implicit Euler (GLSL): set up in 35.9 ms (shaders compiled), first 2 steps in 677.8 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Semi-implicit Euler (GLSL) | 291.85 | 0 | 0 | | | 2.3 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (1.60 ms), limit 0 % (0.39 ms), broad phase 1 % (2.03 ms), search 69 % (200.24 ms), bounds 30 % (87.23 ms)
  self-collision lists: at most 34 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 20, scene 5

GPU Semi-implicit Euler (GLSL): set up in 35.3 ms (shaders compiled), first 2 steps in 202.6 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Semi-implicit Euler (GLSL) | 159.44 | 0 | 0 | | | 3.4 % | 0.0 cm | 342 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (0.97 ms), limit 0 % (0.23 ms), broad phase 1 % (1.54 ms), search 57 % (91.53 ms), bounds 41 % (65.38 ms)
  self-collision lists: at most 29 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 21, scene 1

GPU Midpoint (GLSL): set up in 36.0 ms (shaders compiled), first 2 steps in 290.7 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Midpoint (GLSL) | 161.75 | 0 | 0 | | | 2.0 % | 0.0 cm |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (1.64 ms), limit 0 % (0.44 ms), broad phase 1 % (2.36 ms), search 50 % (80.24 ms), bounds 48 % (77.36 ms)
  self-collision lists: at most 3 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 21, scene 2

GPU Midpoint (GLSL): set up in 35.8 ms (shaders compiled), first 2 steps in 299.9 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Midpoint (GLSL) | 158.86 | 0 | 0 | | | 1.4 % | 0.0 cm | 1020 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (1.63 ms), limit 0 % (0.43 ms), broad phase 1 % (2.36 ms), search 54 % (85.58 ms), bounds 43 % (69.04 ms)

## method 21, scene 3

GPU Midpoint (GLSL): set up in 33.8 ms (shaders compiled), first 2 steps in 3628.2 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Midpoint (GLSL) | 3790.10 | 0 | 0 | | | 10.0 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (33.47 ms), limit 0 % (9.75 ms), broad phase 1 % (34.45 ms), search 63 % (2371.91 ms), bounds 35 % (1343.94 ms)
  self-collision lists: at most 43 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 21, scene 4

GPU Midpoint (GLSL): set up in 29.2 ms (shaders compiled), first 2 steps in 1438.4 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Midpoint (GLSL) | 938.08 | 0 | 0 | | | 0.0 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (7.58 ms), limit 0 % (1.85 ms), broad phase 1 % (10.03 ms), search 68 % (635.86 ms), bounds 30 % (282.87 ms)
  self-collision lists: at most 32 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 21, scene 5

GPU Midpoint (GLSL): set up in 31.4 ms (shaders compiled), first 2 steps in 399.7 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Midpoint (GLSL) | 324.60 | 0 | 0 | | | 3.3 % | 0.0 cm | 337 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 1 % (3.43 ms), limit 0 % (0.87 ms), broad phase 1 % (3.65 ms), search 59 % (191.91 ms), bounds 38 % (124.63 ms)
  self-collision lists: at most 49 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 22, scene 1

GPU RK4 (GLSL): set up in 27.9 ms (shaders compiled), first 2 steps in 249.1 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU RK4 (GLSL) | 139.62 | 0 | 0 | | | 1.6 % | 0.0 cm |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 2 % (2.58 ms), limit 0 % (0.38 ms), broad phase 1 % (2.01 ms), search 49 % (68.02 ms), bounds 48 % (66.90 ms)
  self-collision lists: at most 5 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 22, scene 2

GPU RK4 (GLSL): set up in 29.2 ms (shaders compiled), first 2 steps in 248.1 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU RK4 (GLSL) | 137.54 | 0 | 0 | | | 1.7 % | 0.0 cm | 1018 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 2 % (2.58 ms), limit 0 % (0.50 ms), broad phase 1 % (2.03 ms), search 53 % (73.22 ms), bounds 43 % (59.39 ms)

## method 22, scene 3

GPU RK4 (GLSL): set up in 28.9 ms (shaders compiled), first 2 steps in 2568.1 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU RK4 (GLSL) | 2720.85 | 0 | 0 | | | 10.2 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 2 % (52.50 ms), limit 0 % (5.80 ms), broad phase 1 % (23.42 ms), search 62 % (1675.26 ms), bounds 35 % (966.25 ms)
  self-collision lists: at most 47 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 22, scene 4

GPU RK4 (GLSL): set up in 29.5 ms (shaders compiled), first 2 steps in 1009.3 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU RK4 (GLSL) | 520.94 | 0 | 0 | | | 0.0 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 2 % (7.86 ms), limit 0 % (1.47 ms), broad phase 1 % (5.75 ms), search 66 % (345.10 ms), bounds 31 % (160.92 ms)
  self-collision lists: at most 29 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 22, scene 5

GPU RK4 (GLSL): set up in 32.6 ms (shaders compiled), first 2 steps in 350.3 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU RK4 (GLSL) | 316.21 | 0 | 0 | | | 2.5 % | 0.0 cm | 355 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 2 % (6.23 ms), limit 0 % (0.61 ms), broad phase 1 % (3.08 ms), search 58 % (184.39 ms), bounds 39 % (121.80 ms)
  self-collision lists: at most 62 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 23, scene 1

GPU IMEX (GLSL): set up in 66.4 ms (shaders compiled), first 2 steps in 766.9 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU IMEX (GLSL) | 56.29 | 0 | 0 | | | 1.8 % | 0.0 cm |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 11 % (6.25 ms), limit 0 % (0.19 ms), broad phase 1 % (0.67 ms), search 41 % (22.95 ms), bounds 47 % (26.38 ms)
  self-collision lists: at most 16 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 23, scene 2

GPU IMEX (GLSL): set up in 32.3 ms (shaders compiled), first 2 steps in 117.4 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU IMEX (GLSL) | 74.25 | 0 | 0 | | | 32.2 % | 0.0 cm | 10 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 9 % (6.54 ms), limit 0 % (0.22 ms), broad phase 1 % (0.68 ms), search 49 % (36.71 ms), bounds 41 % (30.19 ms)
  self-collision lists: at most 31 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 23, scene 3

GPU IMEX (GLSL): set up in 30.5 ms (shaders compiled), first 2 steps in 124.0 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU IMEX (GLSL) | 121.49 | 0 | 0 | | | 26.7 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 6 % (7.86 ms), limit 0 % (0.22 ms), broad phase 1 % (0.67 ms), search 55 % (67.12 ms), bounds 38 % (45.75 ms)
  self-collision lists: at most 71 pairs on a particle (they hold 63), at most 2 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 23, scene 4

GPU IMEX (GLSL): set up in 31.3 ms (shaders compiled), first 2 steps in 495.5 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU IMEX (GLSL) | 95.74 | 0 | 0 | | | 3.2 % | 0.0 cm | 26 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 7 % (6.56 ms), limit 0 % (0.21 ms), broad phase 1 % (0.67 ms), search 58 % (55.15 ms), bounds 35 % (33.25 ms)
  self-collision lists: at most 27 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 23, scene 5

GPU IMEX (GLSL): set up in 31.3 ms (shaders compiled), first 2 steps in 152.6 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU IMEX (GLSL) | 234.45 | 0 | 0 | | | 13.6 % | 0.0 cm | 6 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 4 % (8.56 ms), limit 0 % (0.25 ms), broad phase 0 % (1.02 ms), search 62 % (145.91 ms), bounds 34 % (79.01 ms)
  self-collision lists: at most 71 pairs on a particle (they hold 63), at most 1 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 24, scene 1

GPU XPBD (GLSL): set up in 116.9 ms (shaders compiled), first 2 steps in 1663.8 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 36.75 | 0 | 0 | | | 1.5 % | 0.0 cm |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 3 % (1.21 ms), limit 0 % (0.06 ms), broad phase 1 % (0.42 ms), search 39 % (14.39 ms), bounds 56 % (20.73 ms)
  self-collision lists: at most 11 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 24, scene 2

GPU XPBD (GLSL): set up in 29.5 ms (shaders compiled), first 2 steps in 83.2 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 31.63 | 0 | 0 | | | 1.3 % | 0.0 cm | 1038 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 4 % (1.29 ms), limit 0 % (0.06 ms), broad phase 1 % (0.42 ms), search 49 % (15.39 ms), bounds 46 % (14.53 ms)
  self-collision lists: at most 13 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 24, scene 3

GPU XPBD (GLSL): set up in 27.0 ms (shaders compiled), first 2 steps in 87.0 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 55.91 | 0 | 0 | | | 24.1 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 3 % (1.73 ms), limit 0 % (0.06 ms), broad phase 1 % (0.42 ms), search 51 % (28.42 ms), bounds 45 % (25.38 ms)
  self-collision lists: at most 30 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 24, scene 4

GPU XPBD (GLSL): set up in 27.8 ms (shaders compiled), first 2 steps in 458.1 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 33.53 | 0 | 0 | | | 0.1 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 4 % (1.37 ms), limit 0 % (0.06 ms), broad phase 1 % (0.42 ms), search 45 % (15.37 ms), bounds 49 % (16.70 ms)
  self-collision lists: at most 34 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 24, scene 5

GPU XPBD (GLSL): set up in 28.6 ms (shaders compiled), first 2 steps in 105.0 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 159.38 | 0 | 0 | | | 2.1 % | 0.0 cm | 920 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 3 % (5.28 ms), limit 0 % (0.07 ms), broad phase 0 % (0.64 ms), search 61 % (96.59 ms), bounds 36 % (57.04 ms)
  self-collision lists: at most 70 pairs on a particle (they hold 63), at most 2 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 25, scene 1

GPU SBD (GLSL): set up in 130.7 ms (shaders compiled), first 2 steps in 1662.9 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU SBD (GLSL) | 47.49 | 0 | 0 | | | 0.2 % | 0.0 cm |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 17 % (7.95 ms), limit 0 % (0.06 ms), broad phase 1 % (0.42 ms), search 36 % (17.07 ms), bounds 46 % (22.06 ms)
  self-collision lists: at most 33 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 25, scene 2

GPU SBD (GLSL): set up in 27.5 ms (shaders compiled), first 2 steps in 91.8 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU SBD (GLSL) | 36.30 | 0 | 0 | | | 0.1 % | 0.0 cm | 1038 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 14 % (5.00 ms), limit 0 % (0.05 ms), broad phase 1 % (0.42 ms), search 44 % (15.91 ms), bounds 41 % (15.00 ms)
  self-collision lists: at most 29 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 25, scene 3

GPU SBD (GLSL): set up in 28.1 ms (shaders compiled), first 2 steps in 91.9 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU SBD (GLSL) | 114.75 | 0 | 0 | | | 11.2 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 15 % (17.45 ms), limit 0 % (0.06 ms), broad phase 0 % (0.42 ms), search 54 % (61.71 ms), bounds 31 % (35.14 ms)
  self-collision lists: at most 148 pairs on a particle (they hold 63), at most 46 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 25, scene 4

GPU SBD (GLSL): set up in 28.5 ms (shaders compiled), first 2 steps in 470.5 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU SBD (GLSL) | 135.67 | 0 | 0 | | | 0.2 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 15 % (20.14 ms), limit 0 % (0.06 ms), broad phase 0 % (0.42 ms), search 55 % (75.59 ms), bounds 29 % (40.20 ms)
  self-collision lists: at most 80 pairs on a particle (they hold 63), at most 3 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 25, scene 5

GPU SBD (GLSL): set up in 29.0 ms (shaders compiled), first 2 steps in 110.8 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU SBD (GLSL) | 126.71 | 0 | 0 | | | 4.2 % | 0.0 cm | 543 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 11 % (14.43 ms), limit 0 % (0.06 ms), broad phase 1 % (0.64 ms), search 51 % (65.14 ms), bounds 37 % (46.60 ms)
  self-collision lists: at most 67 pairs on a particle (they hold 63), at most 1 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 26, scene 1

GPU PD (GLSL): set up in 83.3 ms (shaders compiled), first 2 steps in 1084.9 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 34.68 | 0 | 0 | | | 1.2 % | 0.0 cm |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 3 % (0.99 ms), limit 0 % (0.05 ms), broad phase 1 % (0.42 ms), search 41 % (14.33 ms), bounds 55 % (18.95 ms)
  self-collision lists: at most 9 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 26, scene 2

GPU PD (GLSL): set up in 26.7 ms (shaders compiled), first 2 steps in 80.2 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 31.31 | 0 | 0 | | | 0.9 % | 0.0 cm | 1038 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 3 % (1.01 ms), limit 0 % (0.05 ms), broad phase 1 % (0.43 ms), search 49 % (15.38 ms), bounds 46 % (14.51 ms)
  self-collision lists: at most 12 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 26, scene 3

GPU PD (GLSL): set up in 27.1 ms (shaders compiled), first 2 steps in 83.8 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 74.91 | 0 | 0 | | | 6.9 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 7 % (5.03 ms), limit 0 % (0.06 ms), broad phase 1 % (0.42 ms), search 51 % (37.92 ms), bounds 42 % (31.57 ms)
  self-collision lists: at most 58 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 26, scene 4

GPU PD (GLSL): set up in 27.9 ms (shaders compiled), first 2 steps in 457.0 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 31.58 | 0 | 0 | | | 0.0 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 5 % (1.46 ms), limit 0 % (0.05 ms), broad phase 1 % (0.43 ms), search 45 % (14.32 ms), bounds 49 % (15.56 ms)
  self-collision lists: at most 37 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 26, scene 5

GPU PD (GLSL): set up in 27.2 ms (shaders compiled), first 2 steps in 101.7 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 173.19 | 0 | 0 | | | 1.5 % | 0.0 cm | 1003 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 11 % (19.09 ms), limit 0 % (0.06 ms), broad phase 0 % (0.65 ms), search 56 % (97.06 ms), bounds 33 % (56.54 ms)
  self-collision lists: at most 67 pairs on a particle (they hold 63), at most 1 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 27, scene 1

GPU VBD (GLSL): set up in 960.5 ms (shaders compiled), first 2 steps in 2847.4 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 40.88 | 0 | 0 | | | 1.2 % | 0.0 cm |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 3 % (1.40 ms), limit 0 % (0.06 ms), broad phase 1 % (0.43 ms), search 35 % (14.45 ms), bounds 60 % (24.58 ms)
  self-collision lists: at most 9 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 27, scene 2

GPU VBD (GLSL): set up in 32.9 ms (shaders compiled), first 2 steps in 84.9 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 31.83 | 0 | 0 | | | 1.3 % | 0.0 cm | 1033 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 4 % (1.39 ms), limit 0 % (0.06 ms), broad phase 1 % (0.42 ms), search 49 % (15.50 ms), bounds 46 % (14.52 ms)
  self-collision lists: at most 9 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 27, scene 3

GPU VBD (GLSL): set up in 33.6 ms (shaders compiled), first 2 steps in 87.0 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 70.88 | 0 | 0 | | | 9.2 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 4 % (2.90 ms), limit 0 % (0.06 ms), broad phase 1 % (0.42 ms), search 49 % (35.02 ms), bounds 46 % (32.51 ms)
  self-collision lists: at most 56 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 27, scene 4

GPU VBD (GLSL): set up in 33.8 ms (shaders compiled), first 2 steps in 463.1 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 131.16 | 0 | 0 | | | 0.8 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 4 % (5.01 ms), limit 0 % (0.06 ms), broad phase 0 % (0.42 ms), search 58 % (76.87 ms), bounds 37 % (49.05 ms)
  self-collision lists: at most 57 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 27, scene 5

GPU VBD (GLSL): set up in 35.2 ms (shaders compiled), first 2 steps in 106.9 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 161.95 | 0 | 0 | | | 2.1 % | 0.0 cm | 1001 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 6 % (9.09 ms), limit 0 % (0.08 ms), broad phase 0 % (0.65 ms), search 59 % (96.11 ms), bounds 35 % (56.17 ms)
  self-collision lists: at most 96 pairs on a particle (they hold 63), at most 2 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 28, scene 1

GPU AVBD (GLSL): set up in 34.6 ms (shaders compiled), first 2 steps in 135.0 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 63.56 | 0 | 0 | | | 0.2 % | 0.0 cm |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 6 % (3.68 ms), limit 0 % (0.12 ms), broad phase 1 % (0.85 ms), search 46 % (29.31 ms), bounds 47 % (29.77 ms)
  self-collision lists: at most 28 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 28, scene 2

GPU AVBD (GLSL): set up in 33.3 ms (shaders compiled), first 2 steps in 134.2 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 61.42 | 0 | 0 | | | 0.2 % | 0.0 cm | 1033 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 6 % (3.54 ms), limit 0 % (0.12 ms), broad phase 1 % (0.85 ms), search 50 % (30.88 ms), bounds 42 % (26.16 ms)
  self-collision lists: at most 16 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 28, scene 3

GPU AVBD (GLSL): set up in 33.8 ms (shaders compiled), first 2 steps in 140.1 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 130.65 | 0 | 0 | | | 8.8 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 5 % (7.14 ms), limit 0 % (0.12 ms), broad phase 1 % (0.84 ms), search 55 % (72.11 ms), bounds 39 % (50.61 ms)
  self-collision lists: at most 67 pairs on a particle (they hold 63), at most 1 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 28, scene 4

GPU AVBD (GLSL): set up in 34.5 ms (shaders compiled), first 2 steps in 509.6 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 197.87 | 0 | 0 | | | 20.5 % | 0.0 cm | 91 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 4 % (7.53 ms), limit 0 % (0.12 ms), broad phase 0 % (0.84 ms), search 64 % (127.62 ms), bounds 31 % (62.02 ms)
  self-collision lists: at most 40 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 28, scene 5

GPU AVBD (GLSL): set up in 33.4 ms (shaders compiled), first 2 steps in 176.5 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 322.47 | 0 | 0 | | | 0.4 % | 0.0 cm | 1005 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 6 % (20.25 ms), limit 0 % (0.12 ms), broad phase 0 % (1.29 ms), search 62 % (200.97 ms), bounds 31 % (100.25 ms)
  self-collision lists: at most 71 pairs on a particle (they hold 63), at most 3 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 29, scene 1

GPU Corotated FEM (GLSL): set up in 80.9 ms (shaders compiled), first 2 steps in 1256.4 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Corotated FEM (GLSL) | 74.96 | 0 | 0 | | | 1.7 % | 0.0 cm |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 25 % (19.15 ms), limit 0 % (0.26 ms), broad phase 1 % (0.69 ms), search 35 % (26.55 ms), bounds 38 % (28.48 ms)
  self-collision lists: at most 26 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 29, scene 2

GPU Corotated FEM (GLSL): set up in 34.1 ms (shaders compiled), first 2 steps in 136.1 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Corotated FEM (GLSL) | 58.97 | 0 | 0 | | | 1.9 % | 0.0 cm | 984 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 18 % (10.80 ms), limit 0 % (0.16 ms), broad phase 1 % (0.67 ms), search 43 % (25.63 ms), bounds 37 % (21.84 ms)
  self-collision lists: at most 18 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 29, scene 3

GPU Corotated FEM (GLSL): set up in 33.9 ms (shaders compiled), first 2 steps in 132.5 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Corotated FEM (GLSL) | 123.17 | 0 | 0 | | | 12.7 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 18 % (21.89 ms), limit 0 % (0.30 ms), broad phase 1 % (0.67 ms), search 46 % (56.35 ms), bounds 36 % (44.09 ms)
  self-collision lists: at most 34 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 29, scene 4

GPU Corotated FEM (GLSL): set up in 33.2 ms (shaders compiled), first 2 steps in 509.7 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Corotated FEM (GLSL) | 139.20 | 0 | 0 | | | 0.7 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 24 % (33.57 ms), limit 0 % (0.17 ms), broad phase 0 % (0.67 ms), search 47 % (65.83 ms), bounds 28 % (39.33 ms)
  self-collision lists: at most 45 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 29, scene 5

GPU Corotated FEM (GLSL): set up in 34.9 ms (shaders compiled), first 2 steps in 166.9 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Corotated FEM (GLSL) | 276.87 | 0 | 0 | | | 9.6 % | 0.0 cm | 947 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 23 % (63.48 ms), limit 0 % (0.18 ms), broad phase 0 % (1.03 ms), search 49 % (134.80 ms), bounds 28 % (77.71 ms)
  self-collision lists: at most 63 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 31, scene 1

GPU Meshless Cloth (GLSL): set up in 161.4 ms (shaders compiled), first 2 steps in 1213.7 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Meshless Cloth (GLSL) | 112.29 | 0 | 0 | | | 2.9 % | 0.0 cm |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 55 % (62.37 ms), limit 0 % (0.16 ms), broad phase 1 % (0.68 ms), search 20 % (22.58 ms), bounds 24 % (26.86 ms)

## method 31, scene 2

GPU Meshless Cloth (GLSL): set up in 128.8 ms (shaders compiled), first 2 steps in 241.1 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Meshless Cloth (GLSL) | 109.00 | 0 | 0 | | | 2.2 % | 0.0 cm | 988 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 57 % (62.32 ms), limit 0 % (0.15 ms), broad phase 1 % (0.68 ms), search 22 % (24.37 ms), bounds 20 % (21.69 ms)

## method 31, scene 3

GPU Meshless Cloth (GLSL): set up in 127.7 ms (shaders compiled), first 2 steps in 232.9 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Meshless Cloth (GLSL) | 135.78 | 0 | 0 | | | 17.4 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 49 % (67.34 ms), limit 0 % (0.17 ms), broad phase 0 % (0.67 ms), search 28 % (38.50 ms), bounds 22 % (29.36 ms)
  self-collision lists: at most 32 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 31, scene 4

GPU Meshless Cloth (GLSL): set up in 130.6 ms (shaders compiled), first 2 steps in 614.6 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Meshless Cloth (GLSL) | 124.43 | 0 | 0 | | | 4.8 % | 0.0 cm | 0 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 50 % (62.37 ms), limit 0 % (0.17 ms), broad phase 1 % (0.68 ms), search 29 % (36.15 ms), bounds 20 % (25.39 ms)

## method 31, scene 5

GPU Meshless Cloth (GLSL): set up in 319.8 ms (shaders compiled), first 2 steps in 269.5 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Meshless Cloth (GLSL) | 298.71 | 0 | 0 | | | 7.3 % | 0.0 cm | 646 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 36 % (106.92 ms), limit 0 % (0.17 ms), broad phase 0 % (1.02 ms), search 40 % (118.20 ms), bounds 24 % (72.54 ms)
  self-collision lists: at most 65 pairs on a particle (they hold 63), at most 1 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)
