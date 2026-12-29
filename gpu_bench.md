# GPU checks and benchmarks

## OpenCloth_GpuChecks

```
OpenGL 3.3.0 NVIDIA 621.24, NVIDIA GeForce RTX 2060/PCIe/SSE2
  ok   scatter-add by blending: 5292 contributions into 1323 texels, largest error 4.8e-07 (0.82 ms)
  ok   scatter-add by sorting and gathering: largest error 4.8e-07 (105 sort passes, 3.63 ms)
  ok   bitonic sort of 1323 pairs (4096 texels): as std::sort, 78 passes (2.34 ms)
  ok   lower bounds of 5292 keys: as std::lower_bound
  ok   spatial hash of 1323 particles (21x63, 4096 slots): built in 80 passes (1.01 ms), 3.6 neighbours each as all pairs (0.38 ms)
  ok   spatial hash: each particle's nearest as all pairs (0 differ); longest slot 8
  ok   self-collision of scene 5's layers (the box hash, built in 138 passes, 2.00 ms): 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 286.48 ms, at most 49 contacts a particle; a push 1.29 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision of scene 5's layers (the linear BVH, built and refitted, built in 135 passes, 3.22 ms): 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 140.36 ms, at most 49 contacts a particle; a push 6.47 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision: the linear BVH finds the box hash's contacts for every particle (0 differ)
  ok   displacement bounds (OGC) on scene 5's layers through the box hash: GPU as the CPU's brute force to 6.3e-08 m (bounds 2.7e-06 to 0.034 m)
  ok   displacement bounds, each particle's query radius its own (mean 0.0594 m, of 0.08 m): GPU as the CPU's brute force to 6.3e-08 m (bounds 2.7e-06 to 0.034 m)
  ok   displacement bounds (OGC) on scene 5's layers through the linear BVH: GPU as the CPU's brute force to 6.3e-08 m (bounds 2.7e-06 to 0.034 m)
  ok   displacement bounds, each particle's query radius its own (mean 0.0594 m, of 0.08 m): GPU as the CPU's brute force to 6.3e-08 m (bounds 2.7e-06 to 0.034 m)
  ok   self-collision on the velocities (scene 5's layers): 2992 pairs gathered ahead, 4 sweeps change 33 velocities, GPU as CollisionPass::ApplyVelocities to 8.6e-08 m and 1.1e-05 m/s (the search 198.22 ms, at most 91 contacts a particle; the sweeps 92.97 ms)
  ok   displacement bounds in the last sweep: 368 particles cut back, each within its bound to 5.9e-08 m, at its move's velocity to 3.3e-08 m/s
  ok   self-collision of scene 5's layers (the box hash, Offset Geometric Contact's sets, built in 138 passes, 2.93 ms): 498 pairs (115 vertex-triangle, 383 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 2.1e-06 m (the search 275.17 ms, at most 27 contacts a particle; a push 2.19 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 2.2e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision of scene 5's layers (the linear BVH, built and refitted, Offset Geometric Contact's sets, built in 135 passes, 4.40 ms): 498 pairs (115 vertex-triangle, 383 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 2.1e-06 m (the search 203.20 ms, at most 27 contacts a particle; a push 2.44 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 2.2e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   Offset Geometric Contact's sets: the linear BVH finds the box hash's for every particle (0 differ)
  ok   self-collision on the velocities (scene 5's layers, Offset Geometric Contact's sets): 1440 pairs gathered ahead, 4 sweeps change 4 velocities, GPU as CollisionPass::ApplyVelocities to 8e-08 m and 1.5e-06 m/s (the search 138.14 ms, at most 34 contacts a particle; the sweeps 11.42 ms)
  ok   OGC's contact energy (1434 pairs within 2r): 287 particles in contact, the forces as OgcContactEnergy's to 13 N (of 7.6e+04), the Hessian blocks to 1.2e+06 N/m (of 6.7e+09), 0 counts differ
  ok   funnel field 91x56x91 (20 mm cells, built in 4182 ms): GPU as SdfCollider to 1.6e-07 m
  ok   funnel field: gradient as SdfCollider::Normal to 8.4e-06
  ok   funnel field within 3 cm of the wall: 8.3 mm from the exact distance (the interpolation, under half a cell)
all checks passed
```

## method 27, scene 4

GPU VBD (GLSL): set up in 20939.2 ms (shaders compiled), first 2 steps in 44182.3 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 290.92 | 0 | 0 | | | 0.9 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 6 % (16.39 ms), limit 0 % (0.08 ms), broad phase 7 % (20.88 ms), search 57 % (166.63 ms), bounds 30 % (87.43 ms)
  self-collision lists: at most 202 contacts on a particle (they hold 63), at most 44 particles over (searched again)

## method 27, scene 5

GPU VBD (GLSL): set up in 76.6 ms (shaders compiled), first 2 steps in 260.0 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 296.76 | 0 | 0 | | | 2.1 % | 0.0 cm | 993 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 8 % (22.46 ms), limit 0 % (0.09 ms), broad phase 1 % (2.83 ms), search 63 % (188.39 ms), bounds 28 % (83.44 ms)
  self-collision lists: at most 198 contacts on a particle (they hold 63), at most 98 particles over (searched again)

## method 28, scene 4

GPU AVBD (GLSL): set up in 78.3 ms (shaders compiled), first 2 steps in 1066.7 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 326.92 | 0 | 0 | | | 0.1 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 9 % (29.20 ms), limit 0 % (0.16 ms), broad phase 1 % (1.84 ms), search 66 % (217.53 ms), bounds 24 % (79.19 ms)
  self-collision lists: at most 503 contacts on a particle (they hold 63), at most 205 particles over (searched again)

## method 28, scene 5

GPU AVBD (GLSL): set up in 76.8 ms (shaders compiled), first 2 steps in 363.2 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 588.05 | 0 | 0 | | | 0.4 % | 0.0 cm | 886 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: Offset Geometric Contact (#96)
  GPU time a frame by stage: solver 9 % (55.39 ms), limit 0 % (0.18 ms), broad phase 1 % (5.67 ms), search 66 % (388.35 ms), bounds 24 % (138.96 ms)
  self-collision lists: at most 208 contacts on a particle (they hold 63), at most 171 particles over (searched again)
