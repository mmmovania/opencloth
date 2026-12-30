# GPU checks and benchmarks

## gpu_checks

```
OpenGL 3.3.0 NVIDIA 621.24, NVIDIA GeForce RTX 2060/PCIe/SSE2
  ok   scatter-add by blending: 5292 contributions into 1323 texels, largest error 4.8e-07 (11.66 ms)
  ok   scatter-add by sorting and gathering: largest error 4.8e-07 (105 sort passes, 3.42 ms)
  ok   bitonic sort of 1323 pairs (4096 texels): as std::sort, 78 passes (2.46 ms)
  ok   lower bounds of 5292 keys: as std::lower_bound
  ok   spatial hash of 1323 particles (21x63, 4096 slots): built in 80 passes (1.16 ms), 3.6 neighbours each as all pairs (0.40 ms)
  ok   spatial hash: each particle's nearest as all pairs (0 differ); longest slot 8
  ok   self-collision of scene 5's layers (the box hash, built in 138 passes, 2.08 ms): 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 41.29 ms, at most 49 contacts a particle; a push 0.51 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision of scene 5's layers (the linear BVH, built and refitted, built in 135 passes, 2.91 ms): 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 21.25 ms, at most 49 contacts a particle; a push 0.87 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision: the linear BVH finds the box hash's contacts for every particle (0 differ)
  ok   displacement bounds (OGC) on scene 5's layers through the box hash: GPU as the CPU's brute force to 6.3e-08 m (bounds 0 to 0.034 m)
  ok   displacement bounds, each particle's query radius its own (mean 0.0594 m, of 0.08 m): GPU as the CPU's brute force to 6.3e-08 m (bounds 0 to 0.034 m)
  ok   displacement bounds (OGC) on scene 5's layers through the linear BVH: GPU as the CPU's brute force to 6.3e-08 m (bounds 0 to 0.034 m)
  ok   displacement bounds, each particle's query radius its own (mean 0.0594 m, of 0.08 m): GPU as the CPU's brute force to 6.3e-08 m (bounds 0 to 0.034 m)
  ok   self-collision on the velocities (scene 5's layers): 2992 pairs gathered ahead, 4 sweeps change 33 velocities, GPU as CollisionPass::ApplyVelocities to 8.6e-08 m and 1.1e-05 m/s (the search 25.89 ms, at most 91 contacts a particle; the sweeps 26.75 ms)
  ok   displacement bounds in the last sweep: 368 particles cut back, each within its bound to 5.9e-08 m, at its move's velocity to 3.3e-08 m/s
  ok   self-collision of scene 5's layers (the box hash, Offset Geometric Contact's sets, built in 138 passes, 1.99 ms): 498 pairs (115 vertex-triangle, 383 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 2.1e-06 m (the search 35.87 ms, at most 27 contacts a particle; a push 0.36 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 2.2e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision of scene 5's layers (the linear BVH, built and refitted, Offset Geometric Contact's sets, built in 135 passes, 3.15 ms): 498 pairs (115 vertex-triangle, 383 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 2.1e-06 m (the search 23.14 ms, at most 27 contacts a particle; a push 0.42 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 2.2e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   Offset Geometric Contact's sets: the linear BVH finds the box hash's for every particle (0 differ)
  ok   self-collision on the velocities (scene 5's layers, Offset Geometric Contact's sets): 1440 pairs gathered ahead, 4 sweeps change 4 velocities, GPU as CollisionPass::ApplyVelocities to 8e-08 m and 1.5e-06 m/s (the search 20.22 ms, at most 34 contacts a particle; the sweeps 4.95 ms)
  ok   OGC's contact energy (1434 pairs within 2r): 287 particles in contact, the forces as OgcContactEnergy's to 13 N (of 7.6e+04), the Hessian blocks to 1.2e+06 N/m (of 6.7e+09), 0 counts differ
  ok   OGC's contacts as constraints (1434 pairs within 2r): 287 particles in contact, the corrections as OgcContactEnergy::Correct's to 3.6e-07 m (of 0.0082), 0 counts differ
  ok   OGC's contacts as projective terms (1434 pairs within 2r): 287 particles in contact, b, the neighbours' sum and A's blocks as OgcContactEnergy::AddProjection's to 0.053 N (of 1.4e+03), 0.11 N (of 6e+02), 83 N/m (of 3.5e+05), 0 counts differ
  ok   OGC's contacts in an implicit step and IMEX's own blocks (1434 pairs within 2r): 287 particles in contact, the pushes as OgcContactEnergy::AddImplicit's to 1.8 N (of 3.3e+03), the blocks times a vector to 3.5e+04 (of 4e+07), 0 counts differ
  ok   OGC's contacts as the explicit methods' capped forces: as OgcContactEnergy::AddExplicit's to 37 N (of 2.4e+05)
  ok   OGC's grid topology by arithmetic: 1323 particles' owners and neighbours, 3720 edges' owners and far corners as OgcTopology's (0, 0 differ)
  ok   funnel field 91x56x91 (20 mm cells, built in 4091 ms): GPU as SdfCollider to 1.6e-07 m
  ok   funnel field: gradient as SdfCollider::Normal to 8.4e-06
  ok   funnel field within 3 cm of the wall: 8.3 mm from the exact distance (the interpolation, under half a cell)
all checks passed
```

## method 23, scene 2

GPU IMEX (GLSL): set up in 78.4 ms (shaders compiled), first 2 steps in 8219.5 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU IMEX (GLSL) | 47.40 | 0 | 0 | | | 1.8 % | 0.0 cm | 1005 |
  broad phase: linear BVH (#40); displacement bounds (#95) on; contact model: proximity
  GPU time a frame by stage: solver 17 % (7.93 ms), broad phase 3 % (1.52 ms), search 40 % (18.78 ms), bounds 38 % (18.19 ms), sweeps 2 % (1.10 ms)
  self-collision lists: at most 18 pairs on a particle (they hold 63), at most 0 particles over (searched again)
