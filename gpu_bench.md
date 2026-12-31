# GPU checks and benchmarks

## gpu_checks

```
OpenGL 3.3.0 NVIDIA 621.47, NVIDIA GeForce RTX 5090/PCIe/SSE2
  ok   scatter-add by blending: 5292 contributions into 1323 texels, largest error 4.8e-07 (4.54 ms)
  ok   scatter-add by sorting and gathering: largest error 4.8e-07 (105 sort passes, 1.45 ms)
  ok   bitonic sort of 1323 pairs (4096 texels): as std::sort, 78 passes (1.06 ms)
  ok   lower bounds of 5292 keys: as std::lower_bound
  ok   spatial hash of 1323 particles (21x63, 4096 slots): built in 80 passes (0.41 ms), 3.6 neighbours each as all pairs (0.22 ms)
  ok   spatial hash: each particle's nearest as all pairs (0 differ); longest slot 8
  ok   self-collision of scene 5's layers (the box hash, built in 138 passes, 0.84 ms): 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 17.45 ms, at most 49 contacts a particle; a push 0.25 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision of scene 5's layers (the linear BVH, built and refitted, built in 135 passes, 0.93 ms): 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 10.67 ms, at most 49 contacts a particle; a push 0.19 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision: the linear BVH finds the box hash's contacts for every particle (0 differ)
  ok   displacement bounds (OGC) on scene 5's layers through the box hash: GPU as the CPU's brute force to 6.3e-08 m (bounds 0 to 0.034 m)
  ok   displacement bounds, each particle's query radius its own (mean 0.0594 m, of 0.08 m): GPU as the CPU's brute force to 6.3e-08 m (bounds 0 to 0.034 m)
  ok   displacement bounds (OGC) on scene 5's layers through the linear BVH: GPU as the CPU's brute force to 6.3e-08 m (bounds 0 to 0.034 m)
  ok   displacement bounds, each particle's query radius its own (mean 0.0594 m, of 0.08 m): GPU as the CPU's brute force to 6.3e-08 m (bounds 0 to 0.034 m)
  ok   self-collision on the velocities (scene 5's layers): 2992 pairs gathered ahead, 4 sweeps change 33 velocities, GPU as CollisionPass::ApplyVelocities to 8.6e-08 m and 1.1e-05 m/s (the search 10.35 ms, at most 91 contacts a particle; the sweeps 12.89 ms)
  ok   displacement bounds in the last sweep: 368 particles cut back, each within its bound to 5.9e-08 m, at its move's velocity to 3.3e-08 m/s
  ok   self-collision of scene 5's layers (the box hash, Offset Geometric Contact's sets, built in 138 passes, 0.65 ms): 498 pairs (115 vertex-triangle, 383 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 2.1e-06 m (the search 13.48 ms, at most 27 contacts a particle; a push 0.16 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 2.2e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision of scene 5's layers (the linear BVH, built and refitted, Offset Geometric Contact's sets, built in 135 passes, 0.85 ms): 498 pairs (115 vertex-triangle, 383 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 2.1e-06 m (the search 10.28 ms, at most 27 contacts a particle; a push 0.14 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 2.2e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   Offset Geometric Contact's sets: the linear BVH finds the box hash's for every particle (0 differ)
  ok   self-collision on the velocities (scene 5's layers, Offset Geometric Contact's sets): 1440 pairs gathered ahead, 4 sweeps change 4 velocities, GPU as CollisionPass::ApplyVelocities to 8e-08 m and 1.5e-06 m/s (the search 8.57 ms, at most 34 contacts a particle; the sweeps 2.30 ms)
  ok   OGC's contact energy (1434 pairs within 2r): 287 particles in contact, the forces as OgcContactEnergy's to 13 N (of 7.6e+04), the Hessian blocks to 1.2e+06 N/m (of 6.7e+09), 0 counts differ
  ok   OGC's contacts as constraints (1434 pairs within 2r): 287 particles in contact, the corrections as OgcContactEnergy::Correct's to 3.6e-07 m (of 0.0082), 0 counts differ
  ok   OGC's contacts as projective terms (1434 pairs within 2r): 287 particles in contact, b, the neighbours' sum and A's blocks as OgcContactEnergy::AddProjection's to 0.053 N (of 1.4e+03), 0.11 N (of 6e+02), 83 N/m (of 3.5e+05), 0 counts differ
  ok   OGC's contacts in an implicit step and IMEX's own blocks (1434 pairs within 2r): 287 particles in contact, the pushes as OgcContactEnergy::AddImplicit's to 1.8 N (of 3.3e+03), the blocks times a vector to 3.5e+04 (of 4e+07), 0 counts differ
  ok   OGC's contacts as the explicit methods' capped forces: as OgcContactEnergy::AddExplicit's to 37 N (of 2.4e+05)
  ok   IMEX's self-contact blocks (#98; 4096, diagonals up to 9e+01 apart): solve_spd3's residual 1e-07, 0 fallbacks, 0 not finite (inverse(): residual 6.3e-07, 0 not finite)
  ok   OGC's grid topology by arithmetic: 1323 particles' owners and neighbours, 3720 edges' owners and far corners as OgcTopology's (0, 0 differ)
  ok   funnel field 91x56x91 (20 mm cells, built in 1735 ms): GPU as SdfCollider to 1.6e-07 m
  ok   funnel field: gradient as SdfCollider::Normal to 8.4e-06
  ok   funnel field within 3 cm of the wall: 8.3 mm from the exact distance (the interpolation, under half a cell)
all checks passed
```

## method 23, scene 1

GPU IMEX (GLSL): set up in 73.0 ms (shaders compiled), first 2 steps in 763.9 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU IMEX (GLSL) | 56.23 | 0 | 0 | | | 1.8 % | 0.0 cm |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 11 % (6.26 ms), limit 0 % (0.16 ms), broad phase 1 % (0.68 ms), search 41 % (22.97 ms), bounds 47 % (26.31 ms)
  self-collision lists: at most 16 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 23, scene 2

GPU IMEX (GLSL): set up in 33.5 ms (shaders compiled), first 2 steps in 116.1 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU IMEX (GLSL) | 67.46 | 0 | 0 | | | 29.2 % | 0.0 cm | 7 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 10 % (6.46 ms), limit 0 % (0.17 ms), broad phase 1 % (0.68 ms), search 47 % (32.04 ms), bounds 42 % (28.21 ms)
  self-collision lists: at most 21 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 23, scene 3

GPU IMEX (GLSL): set up in 33.2 ms (shaders compiled), first 2 steps in 124.2 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU IMEX (GLSL) | 109.20 | 0 | 0 | | | 38.1 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 7 % (7.62 ms), limit 0 % (0.16 ms), broad phase 1 % (0.67 ms), search 53 % (58.26 ms), bounds 39 % (42.60 ms)
  self-collision lists: at most 60 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 23, scene 4

GPU IMEX (GLSL): set up in 32.2 ms (shaders compiled), first 2 steps in 489.9 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU IMEX (GLSL) | 97.81 | 0 | 0 | | | 4.7 % | 0.0 cm | 27 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 7 % (6.56 ms), limit 0 % (0.34 ms), broad phase 1 % (0.68 ms), search 58 % (56.77 ms), bounds 34 % (33.56 ms)
  self-collision lists: at most 30 pairs on a particle (they hold 63), at most 0 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)

## method 23, scene 5

GPU IMEX (GLSL): set up in 33.3 ms (shaders compiled), first 2 steps in 158.9 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU IMEX (GLSL) | 246.39 | 0 | 0 | | | 13.6 % | 0.0 cm | 6 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 3 % (8.63 ms), limit 0 % (0.53 ms), broad phase 0 % (1.03 ms), search 64 % (157.03 ms), bounds 32 % (79.52 ms)
  self-collision lists: at most 66 pairs on a particle (they hold 63), at most 2 particles over (the contacts in the solver: those keep their first pairs, the others DROPPED)
