# GPU checks and benchmarks

## OpenCloth_GpuChecks

```
OpenGL 3.3.0 NVIDIA 621.47, NVIDIA GeForce RTX 5090/PCIe/SSE2
  ok   scatter-add by blending: 5292 contributions into 1323 texels, largest error 4.8e-07 (0.47 ms)
  ok   scatter-add by sorting and gathering: largest error 4.8e-07 (105 sort passes, 1.27 ms)
  ok   bitonic sort of 1323 pairs (4096 texels): as std::sort, 78 passes (1.26 ms)
  ok   lower bounds of 5292 keys: as std::lower_bound
  ok   spatial hash of 1323 particles (21x63, 4096 slots): built in 80 passes (0.44 ms), 3.6 neighbours each as all pairs (0.20 ms)
  ok   spatial hash: each particle's nearest as all pairs (0 differ); longest slot 8
  ok   self-collision of scene 5's layers (the box hash, built in 138 passes, 0.96 ms): 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 16.71 ms, at most 49 contacts a particle; a push 2.19 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision of scene 5's layers (the linear BVH, built and refitted, built in 135 passes, 0.86 ms): 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 9.94 ms, at most 49 contacts a particle; a push 0.83 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision: the linear BVH finds the box hash's contacts for every particle (0 differ)
  ok   displacement bounds (OGC) on scene 5's layers through the box hash: GPU as the CPU's brute force to 6.3e-08 m (bounds 2.7e-06 to 0.034 m)
  ok   displacement bounds (OGC) on scene 5's layers through the linear BVH: GPU as the CPU's brute force to 6.3e-08 m (bounds 2.7e-06 to 0.034 m)
  ok   self-collision on the velocities (scene 5's layers): 2992 pairs gathered ahead, 4 sweeps change 33 velocities, GPU as CollisionPass::ApplyVelocities to 8.6e-08 m and 1.1e-05 m/s (the search 6.68 ms, at most 91 contacts a particle; the sweeps 19.50 ms)
  ok   displacement bounds in the last sweep: 368 particles cut back, each within its bound to 5.9e-08 m, at its move's velocity to 3.3e-08 m/s
  ok   funnel field 91x56x91 (20 mm cells, built in 1736 ms): GPU as SdfCollider to 1.6e-07 m
  ok   funnel field: gradient as SdfCollider::Normal to 8.4e-06
  ok   funnel field within 3 cm of the wall: 8.3 mm from the exact distance (the interpolation, under half a cell)
all checks passed
```

## method 16, scene 4

GPU PBD (GLSL): set up in 2750.4 ms (shaders compiled), first 2 steps in 2540.8 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 26.88 | 3 | 3 | | | 2.1 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) off
  self-collision lists: at most 210 contacts on a particle (they hold 31), at most 145 particles over (searched again)

## method 16, scene 5

GPU PBD (GLSL): set up in 23.5 ms (shaders compiled), first 2 steps in 49.0 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 54.67 | 0 | 0 | | | 0.8 % | 0.0 cm | 625 |
  broad phase: linear BVH (#40); displacement bounds (#95) off
  self-collision lists: at most 179 contacts on a particle (they hold 31), at most 30 particles over (searched again)

## method 24, scene 4

GPU XPBD (GLSL): set up in 25.4 ms (shaders compiled), first 2 steps in 423.4 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 22.01 | 0 | 0 | | | 0.1 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) off
  self-collision lists: at most 128 contacts on a particle (they hold 31), at most 22 particles over (searched again)

## method 24, scene 5

GPU XPBD (GLSL): set up in 26.1 ms (shaders compiled), first 2 steps in 50.0 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 61.94 | 0 | 0 | | | 1.3 % | 0.0 cm | 564 |
  broad phase: linear BVH (#40); displacement bounds (#95) off
  self-collision lists: at most 174 contacts on a particle (they hold 31), at most 15 particles over (searched again)

## method 25, scene 4

GPU SBD (GLSL): set up in 32.3 ms (shaders compiled), first 2 steps in 444.1 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU SBD (GLSL) | 57.61 | 38 | 43 | | | 4.6 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) off
  self-collision lists: at most 186 contacts on a particle (they hold 31), at most 119 particles over (searched again)

## method 25, scene 5

GPU SBD (GLSL): set up in 26.2 ms (shaders compiled), first 2 steps in 54.7 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU SBD (GLSL) | 47.83 | 0 | 10 | | | 3.5 % | 0.0 cm | 453 |
  broad phase: linear BVH (#40); displacement bounds (#95) off
  self-collision lists: at most 181 contacts on a particle (they hold 31), at most 24 particles over (searched again)

## method 26, scene 4

GPU PD (GLSL): set up in 32.6 ms (shaders compiled), first 2 steps in 462.5 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 14.50 | 0 | 0 | | | 0.0 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) off
  self-collision lists: at most 107 contacts on a particle (they hold 31), at most 42 particles over (searched again)

## method 26, scene 5

GPU PD (GLSL): set up in 25.3 ms (shaders compiled), first 2 steps in 48.8 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 61.77 | 0 | 0 | | | 1.0 % | 0.0 cm | 644 |
  broad phase: linear BVH (#40); displacement bounds (#95) off
  self-collision lists: at most 173 contacts on a particle (they hold 31), at most 12 particles over (searched again)

## method 27, scene 4

GPU VBD (GLSL): set up in 33.3 ms (shaders compiled), first 2 steps in 427.1 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 41.93 | 7 | 20 | | | 2.8 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) off
  self-collision lists: at most 143 contacts on a particle (they hold 31), at most 47 particles over (searched again)

## method 27, scene 5

GPU VBD (GLSL): set up in 33.7 ms (shaders compiled), first 2 steps in 51.6 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 46.83 | 0 | 0 | | | 1.4 % | 0.0 cm | 477 |
  broad phase: linear BVH (#40); displacement bounds (#95) off
  self-collision lists: at most 172 contacts on a particle (they hold 31), at most 20 particles over (searched again)

## method 28, scene 4

GPU AVBD (GLSL): set up in 34.0 ms (shaders compiled), first 2 steps in 451.2 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 49.26 | 0 | 0 | | | 0.0 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40); displacement bounds (#95) off
  self-collision lists: at most 141 contacts on a particle (they hold 31), at most 44 particles over (searched again)

## method 28, scene 5

GPU AVBD (GLSL): set up in 33.1 ms (shaders compiled), first 2 steps in 80.3 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 123.27 | 0 | 0 | | | 0.1 % | 0.0 cm | 509 |
  broad phase: linear BVH (#40); displacement bounds (#95) off
  self-collision lists: at most 168 contacts on a particle (they hold 31), at most 8 particles over (searched again)
