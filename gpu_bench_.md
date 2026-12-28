# GPU checks and benchmarks

## OpenCloth_GpuChecks

```
OpenGL 3.3.0 NVIDIA 621.24, NVIDIA GeForce RTX 2060/PCIe/SSE2
  ok   scatter-add by blending: 5292 contributions into 1323 texels, largest error 4.8e-07 (1.32 ms)
  ok   scatter-add by sorting and gathering: largest error 4.8e-07 (105 sort passes, 2.78 ms)
  ok   bitonic sort of 1323 pairs (4096 texels): as std::sort, 78 passes (2.18 ms)
  ok   lower bounds of 5292 keys: as std::lower_bound
  ok   spatial hash of 1323 particles (21x63, 4096 slots): built in 80 passes (1.12 ms), 3.6 neighbours each as all pairs (0.30 ms)
  ok   spatial hash: each particle's nearest as all pairs (0 differ); longest slot 8
  ok   self-collision of scene 5's layers: 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 224.40 ms, at most 49 contacts a particle; a push 6.05 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision on the velocities (scene 5's layers): 2992 pairs gathered ahead, 4 sweeps change 33 velocities, GPU as CollisionPass::ApplyVelocities to 8.6e-08 m and 1.1e-05 m/s (the search 54.61 ms, at most 91 contacts a particle; the sweeps 142.77 ms)
  ok   funnel field 91x56x91 (20 mm cells, built in 4291 ms): GPU as SdfCollider to 1.6e-07 m
  ok   funnel field: gradient as SdfCollider::Normal to 8.4e-06
  ok   funnel field within 3 cm of the wall: 8.3 mm from the exact distance (the interpolation, under half a cell)
all checks passed
```

## method 16, scene 1

GPU PBD (GLSL): set up in 58.8 ms (shaders compiled), first 2 steps in 96.2 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 83.82 | 0 | 0 | | | 0.7 % | 0.0 cm |
  self-collision lists: at most 33 contacts on a particle (they hold 31), at most 8 particles over (searched again)

## method 16, scene 2

GPU PBD (GLSL): set up in 46.5 ms (shaders compiled), first 2 steps in 122.7 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 82.21 | 0 | 0 | | | 0.8 % | 0.0 cm | 1037 |
  self-collision lists: at most 33 contacts on a particle (they hold 31), at most 2 particles over (searched again)

## method 16, scene 3

GPU PBD (GLSL): set up in 49.3 ms (shaders compiled), first 2 steps in 101.9 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 98.84 | 0 | 0 | | | 7.7 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 81 contacts on a particle (they hold 31), at most 2 particles over (searched again)

## method 16, scene 4

GPU PBD (GLSL): set up in 49.6 ms (shaders compiled), first 2 steps in 961.1 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 253.42 | 19 | 19 | | | 2.7 % | 0.0 cm | 100 % |
  self-collision lists: at most 151 contacts on a particle (they hold 31), at most 103 particles over (searched again)

## method 16, scene 5

GPU PBD (GLSL): set up in 49.1 ms (shaders compiled), first 2 steps in 404.8 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 313.73 | 0 | 0 | | | 0.8 % | 0.0 cm | 529 |
  self-collision lists: at most 179 contacts on a particle (they hold 31), at most 25 particles over (searched again)

## method 17, scene 1

GPU Mass Spring Verlet (GLSL): set up in 50.9 ms (shaders compiled), first 2 steps in 59.9 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 52.64 | 0 | 0 | | | 2.8 % | 0.0 cm |
  self-collision lists: at most 63 contacts on a particle (they hold 31), at most 4 particles over (searched again)

## method 17, scene 2

GPU Mass Spring Verlet (GLSL): set up in 52.2 ms (shaders compiled), first 2 steps in 59.4 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 47.58 | 0 | 0 | | | 4.0 % | 0.0 cm | 989 |
  self-collision lists: at most 63 contacts on a particle (they hold 31), at most 14 particles over (searched again)

## method 17, scene 3

GPU Mass Spring Verlet (GLSL): set up in 51.6 ms (shaders compiled), first 2 steps in 247.5 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 1475.61 | 0 | 0 | | | 9.9 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 199 contacts on a particle (they hold 31), at most 59 particles over (searched again)

## method 17, scene 4

GPU Mass Spring Verlet (GLSL): set up in 49.7 ms (shaders compiled), first 2 steps in 937.4 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 1235.08 | 0 | 0 | | | 0.7 % | 0.0 cm | 100 % |
  self-collision lists: at most 322 contacts on a particle (they hold 31), at most 186 particles over (searched again)

## method 17, scene 5

GPU Mass Spring Verlet (GLSL): set up in 55.9 ms (shaders compiled), first 2 steps in 222.5 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 1633.15 | 0 | 5 | | | 6.8 % | 0.0 cm | 860 |
  self-collision lists: at most 204 contacts on a particle (they hold 31), at most 261 particles over (searched again)

## method 18, scene 1

GPU Implicit Euler (GLSL): set up in 105.5 ms (shaders compiled), first 2 steps in 82.0 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 57.68 | 0 | 0 | | | 2.6 % | 0.0 cm |
  self-collision lists: at most 33 contacts on a particle (they hold 31), at most 2 particles over (searched again)

## method 18, scene 2

GPU Implicit Euler (GLSL): set up in 60.6 ms (shaders compiled), first 2 steps in 82.6 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 55.35 | 0 | 0 | | | 1.9 % | 0.0 cm | 1034 |
  self-collision lists: at most 33 contacts on a particle (they hold 31), at most 2 particles over (searched again)

## method 18, scene 3

GPU Implicit Euler (GLSL): set up in 63.7 ms (shaders compiled), first 2 steps in 97.4 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 328.85 | 0 | 0 | | | 12.0 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 146 contacts on a particle (they hold 31), at most 71 particles over (searched again)

## method 18, scene 4

GPU Implicit Euler (GLSL): set up in 62.8 ms (shaders compiled), first 2 steps in 962.6 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 873.73 | 0 | 0 | | | 5.8 % | 0.0 cm | 100 % |
  self-collision lists: at most 208 contacts on a particle (they hold 31), at most 145 particles over (searched again)

## method 18, scene 5

GPU Implicit Euler (GLSL): set up in 63.5 ms (shaders compiled), first 2 steps in 250.0 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 1261.93 | 0 | 0 | | | 4.2 % | 0.0 cm | 1021 |
  self-collision lists: at most 195 contacts on a particle (they hold 31), at most 313 particles over (searched again)

## method 19, scene 1

GPU Explicit Euler (GLSL): set up in 56.6 ms (shaders compiled), first 2 steps in 61.3 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Explicit Euler (GLSL) | 49.98 | 0 | 0 | | | 1.7 % | 0.0 cm |
  self-collision lists: at most 31 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 19, scene 2

GPU Explicit Euler (GLSL): set up in 56.4 ms (shaders compiled), first 2 steps in 60.9 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Explicit Euler (GLSL) | 46.93 | 0 | 0 | | | 1.6 % | 0.0 cm | 1019 |
  self-collision lists: at most 5 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 19, scene 3

GPU Explicit Euler (GLSL): set up in 63.4 ms (shaders compiled), first 2 steps in 539.0 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Explicit Euler (GLSL) | 3212.58 | 0 | 0 | | | 8.0 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 175 contacts on a particle (they hold 31), at most 69 particles over (searched again)

## method 19, scene 4

GPU Explicit Euler (GLSL): set up in 58.8 ms (shaders compiled), first 2 steps in 949.8 ms

## method 19, scene 5

GPU Explicit Euler (GLSL): set up in 63.7 ms (shaders compiled), first 2 steps in 222.1 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Explicit Euler (GLSL) | 3167.94 | 0 | 0 | | | 10.0 % | 0.0 cm | 973 |
  self-collision lists: at most 192 contacts on a particle (they hold 31), at most 212 particles over (searched again)

## method 20, scene 1

GPU Semi-implicit Euler (GLSL): set up in 55.3 ms (shaders compiled), first 2 steps in 58.0 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Semi-implicit Euler (GLSL) | 50.07 | 0 | 0 | | | 1.7 % | 0.0 cm |
  self-collision lists: at most 33 contacts on a particle (they hold 31), at most 8 particles over (searched again)

## method 20, scene 2

GPU Semi-implicit Euler (GLSL): set up in 72.2 ms (shaders compiled), first 2 steps in 59.2 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Semi-implicit Euler (GLSL) | 48.08 | 0 | 0 | | | 1.3 % | 0.0 cm | 1009 |
  self-collision lists: at most 36 contacts on a particle (they hold 31), at most 8 particles over (searched again)

## method 20, scene 3

GPU Semi-implicit Euler (GLSL): set up in 56.4 ms (shaders compiled), first 2 steps in 246.2 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Semi-implicit Euler (GLSL) | 1209.03 | 0 | 0 | | | 7.5 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 133 contacts on a particle (they hold 31), at most 47 particles over (searched again)

## method 20, scene 4

GPU Semi-implicit Euler (GLSL): set up in 56.5 ms (shaders compiled), first 2 steps in 929.2 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Semi-implicit Euler (GLSL) | 1371.42 | 0 | 0 | | | 0.7 % | 0.0 cm | 100 % |
  self-collision lists: at most 129 contacts on a particle (they hold 31), at most 61 particles over (searched again)

## method 20, scene 5

GPU Semi-implicit Euler (GLSL): set up in 63.4 ms (shaders compiled), first 2 steps in 219.8 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Semi-implicit Euler (GLSL) | 1739.72 | 0 | 0 | | | 4.7 % | 0.0 cm | 951 |
  self-collision lists: at most 206 contacts on a particle (they hold 31), at most 238 particles over (searched again)

## method 21, scene 1

GPU Midpoint (GLSL): set up in 61.4 ms (shaders compiled), first 2 steps in 63.9 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Midpoint (GLSL) | 51.56 | 0 | 0 | | | 2.1 % | 0.0 cm |
  self-collision lists: at most 31 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 21, scene 2

GPU Midpoint (GLSL): set up in 62.5 ms (shaders compiled), first 2 steps in 66.6 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Midpoint (GLSL) | 50.77 | 0 | 0 | | | 1.4 % | 0.0 cm | 1018 |
  self-collision lists: at most 14 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 21, scene 3

GPU Midpoint (GLSL): set up in 58.6 ms (shaders compiled), first 2 steps in 578.7 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Midpoint (GLSL) | 4836.18 | 0 | 0 | | | 7.8 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 98 contacts on a particle (they hold 31), at most 31 particles over (searched again)

## method 21, scene 4

GPU Midpoint (GLSL): set up in 58.3 ms (shaders compiled), first 2 steps in 981.1 ms

## method 21, scene 5

GPU Midpoint (GLSL): set up in 69.6 ms (shaders compiled), first 2 steps in 224.3 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Midpoint (GLSL) | 3226.47 | 0 | 0 | | | 5.9 % | 0.0 cm | 984 |
  self-collision lists: at most 192 contacts on a particle (they hold 31), at most 220 particles over (searched again)

## method 22, scene 1

GPU RK4 (GLSL): set up in 63.5 ms (shaders compiled), first 2 steps in 66.8 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU RK4 (GLSL) | 50.95 | 0 | 0 | | | 1.8 % | 0.0 cm |
  self-collision lists: at most 27 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 22, scene 2

GPU RK4 (GLSL): set up in 58.8 ms (shaders compiled), first 2 steps in 67.4 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU RK4 (GLSL) | 50.23 | 0 | 0 | | | 1.7 % | 0.0 cm | 1018 |

## method 22, scene 3

GPU RK4 (GLSL): set up in 61.4 ms (shaders compiled), first 2 steps in 578.9 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU RK4 (GLSL) | 5083.55 | 0 | 0 | | | 8.4 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 103 contacts on a particle (they hold 31), at most 34 particles over (searched again)

## method 22, scene 4

GPU RK4 (GLSL): set up in 58.0 ms (shaders compiled), first 2 steps in 986.5 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU RK4 (GLSL) | 4665.77 | 0 | 0 | | | 0.6 % | 0.0 cm | 100 % |
  self-collision lists: at most 128 contacts on a particle (they hold 31), at most 83 particles over (searched again)

## method 22, scene 5

GPU RK4 (GLSL): set up in 67.8 ms (shaders compiled), first 2 steps in 228.3 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU RK4 (GLSL) | 1786.35 | 0 | 0 | | | 4.8 % | 0.0 cm | 421 |
  self-collision lists: at most 192 contacts on a particle (they hold 31), at most 214 particles over (searched again)

## method 23, scene 1

GPU IMEX (GLSL): set up in 66.9 ms (shaders compiled), first 2 steps in 75.5 ms

## method 23, scene 2


## method 23, scene 3

