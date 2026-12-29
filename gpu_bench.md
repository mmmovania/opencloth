# GPU checks and benchmarks

## OpenCloth_GpuChecks

```
OpenGL 3.3.0 NVIDIA 621.47, NVIDIA GeForce RTX 5090/PCIe/SSE2
  ok   scatter-add by blending: 5292 contributions into 1323 texels, largest error 4.8e-07 (0.40 ms)
  ok   scatter-add by sorting and gathering: largest error 4.8e-07 (105 sort passes, 1.12 ms)
  ok   bitonic sort of 1323 pairs (4096 texels): as std::sort, 78 passes (0.97 ms)
  ok   lower bounds of 5292 keys: as std::lower_bound
  ok   spatial hash of 1323 particles (21x63, 4096 slots): built in 80 passes (0.45 ms), 3.6 neighbours each as all pairs (0.18 ms)
  ok   spatial hash: each particle's nearest as all pairs (0 differ); longest slot 8
  ok   self-collision of scene 5's layers (the box hash, built in 138 passes, 0.83 ms): 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 15.88 ms, at most 49 contacts a particle; a push 2.34 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision of scene 5's layers (the linear BVH, built and refitted, built in 135 passes, 0.97 ms): 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 9.68 ms, at most 49 contacts a particle; a push 0.93 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision: the linear BVH finds the box hash's contacts for every particle (0 differ)
  ok   displacement bounds (OGC) on scene 5's layers through the box hash: GPU as the CPU's brute force to 6.3e-08 m (bounds 2.7e-06 to 0.034 m)
  ok   displacement bounds (OGC) on scene 5's layers through the linear BVH: GPU as the CPU's brute force to 6.3e-08 m (bounds 2.7e-06 to 0.034 m)
  ok   self-collision on the velocities (scene 5's layers): 2992 pairs gathered ahead, 4 sweeps change 33 velocities, GPU as CollisionPass::ApplyVelocities to 8.6e-08 m and 1.1e-05 m/s (the search 9.23 ms, at most 91 contacts a particle; the sweeps 20.12 ms)
  ok   funnel field 91x56x91 (20 mm cells, built in 1728 ms): GPU as SdfCollider to 1.6e-07 m
  ok   funnel field: gradient as SdfCollider::Normal to 8.4e-06
  ok   funnel field within 3 cm of the wall: 8.3 mm from the exact distance (the interpolation, under half a cell)
all checks passed
```

## method 16, scene 4

GPU PBD (GLSL): set up in 1000.9 ms (shaders compiled), first 2 steps in 1122.9 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 215.51 | 0 | 0 | | | 0.5 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40)
  self-collision lists: at most 112 contacts on a particle (they hold 31), at most 70 particles over (searched again)

## method 16, scene 5

GPU PBD (GLSL): set up in 25.1 ms (shaders compiled), first 2 steps in 291.9 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 217.03 | 0 | 0 | | | 0.8 % | 0.0 cm | 617 |
  broad phase: linear BVH (#40)
  self-collision lists: at most 176 contacts on a particle (they hold 31), at most 16 particles over (searched again)

## method 24, scene 4

GPU XPBD (GLSL): set up in 26.2 ms (shaders compiled), first 2 steps in 523.3 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 103.29 | 0 | 0 | | | 0.1 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40)
  self-collision lists: at most 106 contacts on a particle (they hold 31), at most 15 particles over (searched again)

## method 24, scene 5

GPU XPBD (GLSL): set up in 26.7 ms (shaders compiled), first 2 steps in 300.1 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 256.98 | 0 | 0 | | | 1.5 % | 0.0 cm | 570 |
  broad phase: linear BVH (#40)
  self-collision lists: at most 172 contacts on a particle (they hold 31), at most 17 particles over (searched again)

## method 25, scene 4

GPU SBD (GLSL): set up in 27.9 ms (shaders compiled), first 2 steps in 523.3 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU SBD (GLSL) | 184.17 | 0 | 0 | | | 0.2 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40)
  self-collision lists: at most 178 contacts on a particle (they hold 31), at most 40 particles over (searched again)

## method 25, scene 5

GPU SBD (GLSL): set up in 25.8 ms (shaders compiled), first 2 steps in 296.0 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU SBD (GLSL) | 231.20 | 0 | 0 | | | 4.5 % | 0.0 cm | 436 |
  broad phase: linear BVH (#40)
  self-collision lists: at most 183 contacts on a particle (they hold 31), at most 23 particles over (searched again)

## method 26, scene 4

GPU PD (GLSL): set up in 26.3 ms (shaders compiled), first 2 steps in 527.4 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 117.27 | 0 | 0 | | | 0.0 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40)
  self-collision lists: at most 95 contacts on a particle (they hold 31), at most 14 particles over (searched again)

## method 26, scene 5

GPU PD (GLSL): set up in 25.0 ms (shaders compiled), first 2 steps in 293.8 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 240.02 | 0 | 0 | | | 1.1 % | 0.0 cm | 622 |
  broad phase: linear BVH (#40)
  self-collision lists: at most 175 contacts on a particle (they hold 31), at most 14 particles over (searched again)

## method 27, scene 4

GPU VBD (GLSL): set up in 32.8 ms (shaders compiled), first 2 steps in 538.4 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 199.87 | 0 | 0 | | | 0.3 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40)
  self-collision lists: at most 89 contacts on a particle (they hold 31), at most 6 particles over (searched again)

## method 27, scene 5

GPU VBD (GLSL): set up in 31.6 ms (shaders compiled), first 2 steps in 291.6 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 208.39 | 0 | 0 | | | 1.4 % | 0.0 cm | 456 |
  broad phase: linear BVH (#40)
  self-collision lists: at most 174 contacts on a particle (they hold 31), at most 16 particles over (searched again)

## method 28, scene 4

GPU AVBD (GLSL): set up in 33.1 ms (shaders compiled), first 2 steps in 640.2 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 169.68 | 0 | 0 | | | 0.0 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40)
  self-collision lists: at most 138 contacts on a particle (they hold 31), at most 45 particles over (searched again)

## method 28, scene 5

GPU AVBD (GLSL): set up in 32.6 ms (shaders compiled), first 2 steps in 203.0 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 338.58 | 0 | 0 | | | 0.1 % | 0.0 cm | 528 |
  broad phase: linear BVH (#40)
  self-collision lists: at most 168 contacts on a particle (they hold 31), at most 8 particles over (searched again)
