# GPU checks and benchmarks

## OpenCloth_GpuChecks

```
OpenGL 3.3.0 NVIDIA 621.24, NVIDIA GeForce RTX 2060/PCIe/SSE2
  ok   scatter-add by blending: 5292 contributions into 1323 texels, largest error 4.8e-07 (0.88 ms)
  ok   scatter-add by sorting and gathering: largest error 4.8e-07 (105 sort passes, 6.85 ms)
  ok   bitonic sort of 1323 pairs (4096 texels): as std::sort, 78 passes (6.30 ms)
  ok   lower bounds of 5292 keys: as std::lower_bound
  ok   spatial hash of 1323 particles (21x63, 4096 slots): built in 80 passes (1.91 ms), 3.6 neighbours each as all pairs (0.94 ms)
  ok   spatial hash: each particle's nearest as all pairs (0 differ); longest slot 8
  ok   self-collision of scene 5's layers (the box hash, built in 138 passes, 3.57 ms): 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 134.51 ms, at most 49 contacts a particle; a push 0.84 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision of scene 5's layers (the linear BVH, built and refitted, built in 135 passes, 5.80 ms): 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 53.68 ms, at most 49 contacts a particle; a push 8.68 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision: the linear BVH finds the box hash's contacts for every particle (0 differ)
  ok   displacement bounds (OGC) on scene 5's layers through the box hash: GPU as the CPU's brute force to 6.3e-08 m (bounds 2.7e-06 to 0.034 m)
  ok   displacement bounds, each particle's query radius its own (mean 0.0594 m, of 0.08 m): GPU as the CPU's brute force to 6.3e-08 m (bounds 2.7e-06 to 0.034 m)
  ok   displacement bounds (OGC) on scene 5's layers through the linear BVH: GPU as the CPU's brute force to 6.3e-08 m (bounds 2.7e-06 to 0.034 m)
  ok   displacement bounds, each particle's query radius its own (mean 0.0594 m, of 0.08 m): GPU as the CPU's brute force to 6.3e-08 m (bounds 2.7e-06 to 0.034 m)
  ok   self-collision on the velocities (scene 5's layers): 2992 pairs gathered ahead, 4 sweeps change 33 velocities, GPU as CollisionPass::ApplyVelocities to 8.6e-08 m and 1.1e-05 m/s (the search 31.62 ms, at most 91 contacts a particle; the sweeps 32.82 ms)
  ok   displacement bounds in the last sweep: 368 particles cut back, each within its bound to 5.9e-08 m, at its move's velocity to 3.3e-08 m/s
  ok   self-collision of scene 5's layers (the box hash, Offset Geometric Contact's sets, built in 138 passes, 27.34 ms): 498 pairs (115 vertex-triangle, 383 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 2.1e-06 m (the search 59.62 ms, at most 27 contacts a particle; a push 98.32 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 2.2e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision of scene 5's layers (the linear BVH, built and refitted, Offset Geometric Contact's sets, built in 135 passes, 10.73 ms): 498 pairs (115 vertex-triangle, 383 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 2.1e-06 m (the search 55.44 ms, at most 27 contacts a particle; a push 46.62 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 2.2e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   Offset Geometric Contact's sets: the linear BVH finds the box hash's for every particle (0 differ)
  ok   self-collision on the velocities (scene 5's layers, Offset Geometric Contact's sets): 1440 pairs gathered ahead, 4 sweeps change 4 velocities, GPU as CollisionPass::ApplyVelocities to 8e-08 m and 1.5e-06 m/s (the search 43.95 ms, at most 34 contacts a particle; the sweeps 7.36 ms)
  ok   funnel field 91x56x91 (20 mm cells, built in 10452 ms): GPU as SdfCollider to 1.6e-07 m
  ok   funnel field: gradient as SdfCollider::Normal to 8.4e-06
  ok   funnel field within 3 cm of the wall: 8.3 mm from the exact distance (the interpolation, under half a cell)
all checks passed
```

## method 16, scene 4

The process cannot access the file because it is being used by another process.

## method 16, scene 5

The process cannot access the file because it is being used by another process.

## method 24, scene 4

The process cannot access the file because it is being used by another process.

## method 24, scene 5

The process cannot access the file because it is being used by another process.

## method 25, scene 4

The process cannot access the file because it is being used by another process.

## method 25, scene 5

The process cannot access the file because it is being used by another process.

## method 26, scene 4

The process cannot access the file because it is being used by another process.

## method 26, scene 5

The process cannot access the file because it is being used by another process.

## method 27, scene 4

The process cannot access the file because it is being used by another process.

## method 27, scene 5

The process cannot access the file because it is being used by another process.

## method 28, scene 4

The process cannot access the file because it is being used by another process.

## method 28, scene 5

The process cannot access the file because it is being used by another process.
