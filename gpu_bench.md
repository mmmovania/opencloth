# GPU checks and benchmarks

## OpenCloth_GpuChecks

```
OpenGL 3.3.0 NVIDIA 621.47, NVIDIA GeForce RTX 5090/PCIe/SSE2
  ok   scatter-add by blending: 5292 contributions into 1323 texels, largest error 4.8e-07 (0.42 ms)
  ok   scatter-add by sorting and gathering: largest error 4.8e-07 (105 sort passes, 1.25 ms)
  ok   bitonic sort of 1323 pairs (4096 texels): as std::sort, 78 passes (0.90 ms)
  ok   lower bounds of 5292 keys: as std::lower_bound
  ok   spatial hash of 1323 particles (21x63, 4096 slots): built in 80 passes (0.44 ms), 3.6 neighbours each as all pairs (0.20 ms)
  ok   spatial hash: each particle's nearest as all pairs (0 differ); longest slot 8
  ok   self-collision of scene 5's layers (the box hash, built in 138 passes, 0.83 ms): 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 17.23 ms, at most 49 contacts a particle; a push 0.22 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision of scene 5's layers (the linear BVH, built and refitted, built in 135 passes, 0.98 ms): 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 11.50 ms, at most 49 contacts a particle; a push 0.28 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision: the linear BVH finds the box hash's contacts for every particle (0 differ)
  ok   displacement bounds (OGC) on scene 5's layers through the box hash: GPU as the CPU's brute force to 6.3e-08 m (bounds 2.7e-06 to 0.034 m)
  ok   displacement bounds, each particle's query radius its own (mean 0.0594 m, of 0.08 m): GPU as the CPU's brute force to 6.3e-08 m (bounds 2.7e-06 to 0.034 m)
  ok   displacement bounds (OGC) on scene 5's layers through the linear BVH: GPU as the CPU's brute force to 6.3e-08 m (bounds 2.7e-06 to 0.034 m)
  ok   displacement bounds, each particle's query radius its own (mean 0.0594 m, of 0.08 m): GPU as the CPU's brute force to 6.3e-08 m (bounds 2.7e-06 to 0.034 m)
  ok   self-collision on the velocities (scene 5's layers): 2992 pairs gathered ahead, 4 sweeps change 33 velocities, GPU as CollisionPass::ApplyVelocities to 8.6e-08 m and 1.1e-05 m/s (the search 12.15 ms, at most 91 contacts a particle; the sweeps 11.88 ms)
  ok   displacement bounds in the last sweep: 368 particles cut back, each within its bound to 5.9e-08 m, at its move's velocity to 3.3e-08 m/s
  ok   funnel field 91x56x91 (20 mm cells, built in 1728 ms): GPU as SdfCollider to 1.6e-07 m
  ok   funnel field: gradient as SdfCollider::Normal to 8.4e-06
  ok   funnel field within 3 cm of the wall: 8.3 mm from the exact distance (the interpolation, under half a cell)
all checks passed
```

## method 16, scene 4

GPU PBD (GLSL): set up in 9417.3 ms (shaders compiled), first 2 steps in 7068.5 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 75.58 | 0 | 0 | | | 0.9 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on
  GPU time a frame by stage: solver 2 % (1.28 ms), limit 0 % (0.05 ms), broad phase 1 % (0.44 ms), search 43 % (32.94 ms), bounds 49 % (37.33 ms), pushes 4 % (2.94 ms), friction 1 % (0.78 ms)
  self-collision lists: at most 112 contacts on a particle (they hold 63), at most 34 particles over (searched again)

## method 16, scene 5

GPU PBD (GLSL): set up in 38.3 ms (shaders compiled), first 2 steps in 82.8 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 108.27 | 0 | 0 | | | 0.7 % | 0.0 cm | 598 |
  broad phase: linear BVH (#40); displacement bounds (#95) on
  GPU time a frame by stage: solver 1 % (1.56 ms), limit 0 % (0.07 ms), broad phase 1 % (0.67 ms), search 42 % (45.65 ms), bounds 50 % (53.76 ms), pushes 5 % (5.28 ms), friction 1 % (1.42 ms)
  self-collision lists: at most 176 contacts on a particle (they hold 63), at most 5 particles over (searched again)

## method 24, scene 4

GPU XPBD (GLSL): set up in 35.8 ms (shaders compiled), first 2 steps in 480.4 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 41.77 | 0 | 0 | | | 0.1 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on
  GPU time a frame by stage: solver 3 % (1.11 ms), limit 0 % (0.06 ms), broad phase 1 % (0.44 ms), search 42 % (17.54 ms), bounds 51 % (21.68 ms), pushes 3 % (1.08 ms), friction 1 % (0.28 ms)
  self-collision lists: at most 106 contacts on a particle (they hold 63), at most 8 particles over (searched again)

## method 24, scene 5

GPU XPBD (GLSL): set up in 28.4 ms (shaders compiled), first 2 steps in 84.2 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 108.57 | 0 | 0 | | | 1.6 % | 0.0 cm | 629 |
  broad phase: linear BVH (#40); displacement bounds (#95) on
  GPU time a frame by stage: solver 1 % (1.29 ms), limit 0 % (0.07 ms), broad phase 1 % (0.66 ms), search 41 % (44.78 ms), bounds 49 % (53.62 ms), pushes 6 % (6.52 ms), friction 2 % (1.76 ms)
  self-collision lists: at most 173 contacts on a particle (they hold 63), at most 5 particles over (searched again)

## method 25, scene 4

GPU SBD (GLSL): set up in 28.5 ms (shaders compiled), first 2 steps in 461.4 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU SBD (GLSL) | 68.95 | 0 | 0 | | | 0.2 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on
  GPU time a frame by stage: solver 6 % (3.94 ms), limit 0 % (0.05 ms), broad phase 1 % (0.44 ms), search 38 % (26.38 ms), bounds 49 % (34.04 ms), pushes 6 % (4.06 ms), friction 2 % (1.08 ms)
  self-collision lists: at most 162 contacts on a particle (they hold 63), at most 9 particles over (searched again)

## method 25, scene 5

GPU SBD (GLSL): set up in 27.1 ms (shaders compiled), first 2 steps in 89.4 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU SBD (GLSL) | 144.98 | 0 | 0 | | | 6.0 % | 0.0 cm | 404 |
  broad phase: linear BVH (#40); displacement bounds (#95) on
  GPU time a frame by stage: solver 3 % (3.93 ms), limit 0 % (0.06 ms), broad phase 0 % (0.66 ms), search 33 % (47.77 ms), bounds 33 % (48.00 ms), pushes 24 % (35.38 ms), friction 7 % (9.60 ms)
  self-collision lists: at most 184 contacts on a particle (they hold 63), at most 17 particles over (searched again)

## method 26, scene 4

GPU PD (GLSL): set up in 27.6 ms (shaders compiled), first 2 steps in 450.9 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 43.70 | 0 | 0 | | | 0.0 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on
  GPU time a frame by stage: solver 2 % (0.69 ms), limit 0 % (0.05 ms), broad phase 1 % (0.44 ms), search 43 % (18.70 ms), bounds 52 % (22.84 ms), pushes 2 % (0.91 ms), friction 1 % (0.24 ms)
  self-collision lists: at most 95 contacts on a particle (they hold 63), at most 8 particles over (searched again)

## method 26, scene 5

GPU PD (GLSL): set up in 27.5 ms (shaders compiled), first 2 steps in 83.2 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 113.66 | 0 | 0 | | | 1.0 % | 0.0 cm | 627 |
  broad phase: linear BVH (#40); displacement bounds (#95) on
  GPU time a frame by stage: solver 1 % (0.83 ms), limit 0 % (0.07 ms), broad phase 1 % (0.66 ms), search 43 % (48.58 ms), bounds 49 % (55.51 ms), pushes 6 % (6.53 ms), friction 2 % (1.77 ms)
  self-collision lists: at most 173 contacts on a particle (they hold 63), at most 7 particles over (searched again)

## method 27, scene 4

GPU VBD (GLSL): set up in 34.1 ms (shaders compiled), first 2 steps in 462.7 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 67.45 | 0 | 0 | | | 0.5 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on
  GPU time a frame by stage: solver 2 % (1.39 ms), limit 0 % (0.06 ms), broad phase 1 % (0.45 ms), search 42 % (28.76 ms), bounds 52 % (35.17 ms), pushes 2 % (1.55 ms), friction 1 % (0.41 ms)
  self-collision lists: at most 90 contacts on a particle (they hold 63), at most 2 particles over (searched again)

## method 27, scene 5

GPU VBD (GLSL): set up in 34.7 ms (shaders compiled), first 2 steps in 83.7 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 113.70 | 0 | 0 | | | 1.3 % | 0.0 cm | 457 |
  broad phase: linear BVH (#40); displacement bounds (#95) on
  GPU time a frame by stage: solver 1 % (1.62 ms), limit 0 % (0.07 ms), broad phase 1 % (0.66 ms), search 42 % (48.26 ms), bounds 50 % (56.60 ms), pushes 5 % (5.21 ms), friction 1 % (1.41 ms)
  self-collision lists: at most 174 contacts on a particle (they hold 63), at most 6 particles over (searched again)

## method 28, scene 4

GPU AVBD (GLSL): set up in 35.6 ms (shaders compiled), first 2 steps in 499.8 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 91.22 | 0 | 0 | | | 0.0 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) on
  GPU time a frame by stage: solver 4 % (3.76 ms), limit 0 % (0.12 ms), broad phase 1 % (0.88 ms), search 43 % (39.63 ms), bounds 49 % (44.79 ms), pushes 2 % (1.70 ms), friction 0 % (0.43 ms)
  self-collision lists: at most 138 contacts on a particle (they hold 63), at most 11 particles over (searched again)

## method 28, scene 5

GPU AVBD (GLSL): set up in 35.8 ms (shaders compiled), first 2 steps in 145.9 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 229.66 | 0 | 0 | | | 0.2 % | 0.0 cm | 524 |
  broad phase: linear BVH (#40); displacement bounds (#95) on
  GPU time a frame by stage: solver 2 % (4.35 ms), limit 0 % (0.14 ms), broad phase 1 % (1.33 ms), search 46 % (104.73 ms), bounds 49 % (111.91 ms), pushes 3 % (5.97 ms), friction 1 % (1.61 ms)
  self-collision lists: at most 168 contacts on a particle (they hold 63), at most 3 particles over (searched again)
