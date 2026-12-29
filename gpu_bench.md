# GPU checks and benchmarks

## OpenCloth_GpuChecks

```
OpenGL 3.3.0 NVIDIA 621.47, NVIDIA GeForce RTX 5090/PCIe/SSE2
  ok   scatter-add by blending: 5292 contributions into 1323 texels, largest error 4.8e-07 (0.43 ms)
  ok   scatter-add by sorting and gathering: largest error 4.8e-07 (105 sort passes, 1.38 ms)
  ok   bitonic sort of 1323 pairs (4096 texels): as std::sort, 78 passes (0.88 ms)
  ok   lower bounds of 5292 keys: as std::lower_bound
  ok   spatial hash of 1323 particles (21x63, 4096 slots): built in 80 passes (0.45 ms), 3.6 neighbours each as all pairs (0.18 ms)
  ok   spatial hash: each particle's nearest as all pairs (0 differ); longest slot 8
  ok   self-collision of scene 5's layers: 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 16.67 ms, at most 49 contacts a particle; a push 2.61 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision on the velocities (scene 5's layers): 2992 pairs gathered ahead, 4 sweeps change 33 velocities, GPU as CollisionPass::ApplyVelocities to 8.6e-08 m and 1.1e-05 m/s (the search 7.21 ms, at most 91 contacts a particle; the sweeps 21.00 ms)
  ok   funnel field 91x56x91 (20 mm cells, built in 1742 ms): GPU as SdfCollider to 1.6e-07 m
  ok   funnel field: gradient as SdfCollider::Normal to 8.4e-06
  ok   funnel field within 3 cm of the wall: 8.3 mm from the exact distance (the interpolation, under half a cell)
all checks passed
```

## method 16, scene 1

GPU PBD (GLSL): set up in 7733.8 ms (shaders compiled), first 2 steps in 44.6 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 44.62 | 0 | 0 | | | 0.7 % | 0.0 cm |
  self-collision lists: at most 33 contacts on a particle (they hold 31), at most 8 particles over (searched again)

## method 16, scene 2

GPU PBD (GLSL): set up in 20.8 ms (shaders compiled), first 2 steps in 68.7 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 45.33 | 0 | 0 | | | 0.8 % | 0.0 cm | 1037 |
  self-collision lists: at most 33 contacts on a particle (they hold 31), at most 2 particles over (searched again)

## method 16, scene 3

GPU PBD (GLSL): set up in 22.3 ms (shaders compiled), first 2 steps in 48.6 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 47.91 | 0 | 0 | | | 7.7 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 81 contacts on a particle (they hold 31), at most 2 particles over (searched again)

## method 16, scene 4

GPU PBD (GLSL): set up in 21.9 ms (shaders compiled), first 2 steps in 439.8 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 157.60 | 19 | 19 | | | 2.7 % | 0.0 cm | 100 % |
  self-collision lists: at most 151 contacts on a particle (they hold 31), at most 103 particles over (searched again)

## method 16, scene 5

GPU PBD (GLSL): set up in 21.9 ms (shaders compiled), first 2 steps in 204.8 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 178.94 | 0 | 0 | | | 0.8 % | 0.0 cm | 529 |
  self-collision lists: at most 179 contacts on a particle (they hold 31), at most 25 particles over (searched again)

## method 17, scene 1

GPU Mass Spring Verlet (GLSL): set up in 25.2 ms (shaders compiled), first 2 steps in 30.9 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 28.21 | 0 | 0 | | | 2.8 % | 0.0 cm |
  self-collision lists: at most 63 contacts on a particle (they hold 31), at most 4 particles over (searched again)

## method 17, scene 2

GPU Mass Spring Verlet (GLSL): set up in 22.2 ms (shaders compiled), first 2 steps in 31.3 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 25.85 | 0 | 0 | | | 4.0 % | 0.0 cm | 989 |
  self-collision lists: at most 63 contacts on a particle (they hold 31), at most 14 particles over (searched again)

## method 17, scene 3

GPU Mass Spring Verlet (GLSL): set up in 22.8 ms (shaders compiled), first 2 steps in 122.5 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 924.24 | 0 | 0 | | | 9.9 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 199 contacts on a particle (they hold 31), at most 59 particles over (searched again)

## method 17, scene 4

GPU Mass Spring Verlet (GLSL): set up in 23.4 ms (shaders compiled), first 2 steps in 448.9 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 807.42 | 0 | 0 | | | 0.7 % | 0.0 cm | 100 % |
  self-collision lists: at most 322 contacts on a particle (they hold 31), at most 186 particles over (searched again)

## method 17, scene 5

GPU Mass Spring Verlet (GLSL): set up in 25.2 ms (shaders compiled), first 2 steps in 113.4 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 915.45 | 0 | 5 | | | 6.8 % | 0.0 cm | 860 |
  self-collision lists: at most 204 contacts on a particle (they hold 31), at most 261 particles over (searched again)

## method 18, scene 1

GPU Implicit Euler (GLSL): set up in 98.5 ms (shaders compiled), first 2 steps in 46.8 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 32.90 | 0 | 0 | | | 2.6 % | 0.0 cm |
  self-collision lists: at most 33 contacts on a particle (they hold 31), at most 2 particles over (searched again)

## method 18, scene 2

GPU Implicit Euler (GLSL): set up in 25.9 ms (shaders compiled), first 2 steps in 47.2 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 32.61 | 0 | 0 | | | 1.9 % | 0.0 cm | 1034 |
  self-collision lists: at most 33 contacts on a particle (they hold 31), at most 2 particles over (searched again)

## method 18, scene 3

GPU Implicit Euler (GLSL): set up in 26.3 ms (shaders compiled), first 2 steps in 53.3 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 198.62 | 0 | 0 | | | 12.0 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 146 contacts on a particle (they hold 31), at most 71 particles over (searched again)

## method 18, scene 4

GPU Implicit Euler (GLSL): set up in 26.7 ms (shaders compiled), first 2 steps in 454.0 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 557.55 | 0 | 0 | | | 5.8 % | 0.0 cm | 100 % |
  self-collision lists: at most 208 contacts on a particle (they hold 31), at most 145 particles over (searched again)

## method 18, scene 5

GPU Implicit Euler (GLSL): set up in 26.6 ms (shaders compiled), first 1 step in 67.1 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 621.44 | 0 | 0 | | | 4.0 % | 0.0 cm | 933 |
  self-collision lists: at most 195 contacts on a particle (they hold 31), at most 313 particles over (searched again)

## method 19, scene 1

GPU Explicit Euler (GLSL): set up in 26.0 ms (shaders compiled), first 2 steps in 33.5 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Explicit Euler (GLSL) | 26.84 | 0 | 0 | | | 1.7 % | 0.0 cm |
  self-collision lists: at most 31 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 19, scene 2

GPU Explicit Euler (GLSL): set up in 24.4 ms (shaders compiled), first 2 steps in 32.9 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Explicit Euler (GLSL) | 26.25 | 0 | 0 | | | 1.6 % | 0.0 cm | 1019 |
  self-collision lists: at most 5 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 19, scene 3

GPU Explicit Euler (GLSL): set up in 25.7 ms (shaders compiled), first 2 steps in 275.9 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Explicit Euler (GLSL) | 2013.06 | 0 | 0 | | | 8.0 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 175 contacts on a particle (they hold 31), at most 69 particles over (searched again)

## method 19, scene 4

GPU Explicit Euler (GLSL): set up in 25.2 ms (shaders compiled), first 2 steps in 458.2 ms

## method 19, scene 5

GPU Explicit Euler (GLSL): set up in 27.1 ms (shaders compiled), first 2 steps in 113.7 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Explicit Euler (GLSL) | 58.50 | 0 | 0 | | | 0.0 % | 0.0 cm | 0 |

## method 20, scene 1

GPU Semi-implicit Euler (GLSL): set up in 24.6 ms (shaders compiled), first 2 steps in 31.2 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Semi-implicit Euler (GLSL) | 27.47 | 0 | 0 | | | 1.7 % | 0.0 cm |
  self-collision lists: at most 33 contacts on a particle (they hold 31), at most 8 particles over (searched again)

## method 20, scene 2

GPU Semi-implicit Euler (GLSL): set up in 25.8 ms (shaders compiled), first 2 steps in 31.4 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Semi-implicit Euler (GLSL) | 25.79 | 0 | 0 | | | 1.3 % | 0.0 cm | 1009 |
  self-collision lists: at most 36 contacts on a particle (they hold 31), at most 8 particles over (searched again)

## method 20, scene 3

GPU Semi-implicit Euler (GLSL): set up in 25.3 ms (shaders compiled), first 2 steps in 123.0 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Semi-implicit Euler (GLSL) | 774.32 | 0 | 0 | | | 7.5 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 133 contacts on a particle (they hold 31), at most 47 particles over (searched again)

## method 20, scene 4

GPU Semi-implicit Euler (GLSL): set up in 24.8 ms (shaders compiled), first 2 steps in 441.9 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Semi-implicit Euler (GLSL) | 844.59 | 0 | 0 | | | 0.7 % | 0.0 cm | 100 % |
  self-collision lists: at most 129 contacts on a particle (they hold 31), at most 61 particles over (searched again)

## method 20, scene 5

GPU Semi-implicit Euler (GLSL): set up in 27.9 ms (shaders compiled), first 2 steps in 114.9 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Semi-implicit Euler (GLSL) | 930.69 | 0 | 0 | | | 4.7 % | 0.0 cm | 951 |
  self-collision lists: at most 206 contacts on a particle (they hold 31), at most 238 particles over (searched again)

## method 21, scene 1

GPU Midpoint (GLSL): set up in 25.4 ms (shaders compiled), first 2 steps in 34.1 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Midpoint (GLSL) | 27.20 | 0 | 0 | | | 2.1 % | 0.0 cm |
  self-collision lists: at most 31 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 21, scene 2

GPU Midpoint (GLSL): set up in 24.1 ms (shaders compiled), first 2 steps in 33.7 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Midpoint (GLSL) | 26.87 | 0 | 0 | | | 1.4 % | 0.0 cm | 1018 |
  self-collision lists: at most 14 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 21, scene 3

GPU Midpoint (GLSL): set up in 25.4 ms (shaders compiled), first 2 steps in 280.1 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Midpoint (GLSL) | 3072.04 | 0 | 0 | | | 7.8 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 98 contacts on a particle (they hold 31), at most 31 particles over (searched again)

## method 21, scene 4

GPU Midpoint (GLSL): set up in 25.9 ms (shaders compiled), first 2 steps in 462.4 ms

## method 21, scene 5

GPU Midpoint (GLSL): set up in 27.3 ms (shaders compiled), first 2 steps in 114.1 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Midpoint (GLSL) | 1747.79 | 0 | 0 | | | 5.9 % | 0.0 cm | 984 |
  self-collision lists: at most 192 contacts on a particle (they hold 31), at most 220 particles over (searched again)

## method 22, scene 1

GPU RK4 (GLSL): set up in 24.5 ms (shaders compiled), first 2 steps in 36.3 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU RK4 (GLSL) | 27.80 | 0 | 0 | | | 1.8 % | 0.0 cm |
  self-collision lists: at most 27 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 22, scene 2

GPU RK4 (GLSL): set up in 24.5 ms (shaders compiled), first 2 steps in 36.8 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU RK4 (GLSL) | 27.40 | 0 | 0 | | | 1.7 % | 0.0 cm | 1018 |

## method 22, scene 3

GPU RK4 (GLSL): set up in 24.7 ms (shaders compiled), first 2 steps in 297.6 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU RK4 (GLSL) | 3226.43 | 0 | 0 | | | 8.4 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 103 contacts on a particle (they hold 31), at most 34 particles over (searched again)

## method 22, scene 4

GPU RK4 (GLSL): set up in 25.3 ms (shaders compiled), first 2 steps in 473.3 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU RK4 (GLSL) | 3071.07 | 0 | 0 | | | 0.6 % | 0.0 cm | 100 % |
  self-collision lists: at most 128 contacts on a particle (they hold 31), at most 83 particles over (searched again)

## method 22, scene 5

GPU RK4 (GLSL): set up in 27.9 ms (shaders compiled), first 2 steps in 115.9 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU RK4 (GLSL) | 1695.72 | 0 | 0 | | | 6.1 % | 0.0 cm | 983 |
  self-collision lists: at most 192 contacts on a particle (they hold 31), at most 214 particles over (searched again)

## method 23, scene 1

GPU IMEX (GLSL): set up in 31.2 ms (shaders compiled), first 2 steps in 42.6 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU IMEX (GLSL) | 31.70 | 0 | 0 | | | 1.9 % | 0.0 cm |
  self-collision lists: at most 17 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 23, scene 2

GPU IMEX (GLSL): set up in 28.8 ms (shaders compiled), first 2 steps in 43.1 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU IMEX (GLSL) | 31.11 | 0 | 0 | | | 1.7 % | 0.0 cm | 1006 |
  self-collision lists: at most 17 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 23, scene 3

GPU IMEX (GLSL): set up in 27.1 ms (shaders compiled), first 2 steps in 48.5 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU IMEX (GLSL) | 249.00 | 111 | 111 | | | 9.3 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 313 contacts on a particle (they hold 31), at most 121 particles over (searched again)

## method 23, scene 4

GPU IMEX (GLSL): set up in 27.9 ms (shaders compiled), first 2 steps in 457.4 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU IMEX (GLSL) | 347.42 | 0 | 0 | | | 1.1 % | 0.0 cm | 100 % |
  self-collision lists: at most 164 contacts on a particle (they hold 31), at most 117 particles over (searched again)

## method 23, scene 5

GPU IMEX (GLSL): set up in 28.9 ms (shaders compiled), first 2 steps in 124.5 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU IMEX (GLSL) | 685.92 | 0 | 0 | | | 3.8 % | 0.0 cm | 945 |
  self-collision lists: at most 194 contacts on a particle (they hold 31), at most 299 particles over (searched again)

## method 24, scene 1

GPU XPBD (GLSL): set up in 165.5 ms (shaders compiled), first 2 steps in 39.2 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 43.80 | 0 | 0 | | | 1.6 % | 0.0 cm |
  self-collision lists: at most 6 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 24, scene 2

GPU XPBD (GLSL): set up in 23.6 ms (shaders compiled), first 2 steps in 67.7 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 44.90 | 0 | 0 | | | 1.1 % | 0.0 cm | 1038 |
  self-collision lists: at most 14 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 24, scene 3

GPU XPBD (GLSL): set up in 24.1 ms (shaders compiled), first 2 steps in 47.9 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 54.22 | 0 | 0 | | | 22.6 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 47 contacts on a particle (they hold 31), at most 4 particles over (searched again)

## method 24, scene 4

GPU XPBD (GLSL): set up in 23.2 ms (shaders compiled), first 2 steps in 443.0 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 64.86 | 0 | 0 | | | 0.1 % | 0.0 cm | 100 % |
  self-collision lists: at most 99 contacts on a particle (they hold 31), at most 18 particles over (searched again)

## method 24, scene 5

GPU XPBD (GLSL): set up in 24.6 ms (shaders compiled), first 2 steps in 205.2 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 157.90 | 0 | 0 | | | 1.6 % | 0.0 cm | 605 |
  self-collision lists: at most 172 contacts on a particle (they hold 31), at most 15 particles over (searched again)

## method 25, scene 1

GPU SBD (GLSL): set up in 203.0 ms (shaders compiled), first 2 steps in 44.8 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU SBD (GLSL) | 49.88 | 0 | 0 | | | 0.2 % | 0.0 cm |
  self-collision lists: at most 81 contacts on a particle (they hold 31), at most 8 particles over (searched again)

## method 25, scene 2

GPU SBD (GLSL): set up in 24.2 ms (shaders compiled), first 2 steps in 73.8 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU SBD (GLSL) | 47.51 | 0 | 0 | | | 0.1 % | 0.0 cm | 1038 |
  self-collision lists: at most 84 contacts on a particle (they hold 31), at most 8 particles over (searched again)

## method 25, scene 3

GPU SBD (GLSL): set up in 23.4 ms (shaders compiled), first 2 steps in 54.4 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU SBD (GLSL) | 193.64 | 0 | 0 | | | 10.6 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 261 contacts on a particle (they hold 31), at most 81 particles over (searched again)

## method 25, scene 4

GPU SBD (GLSL): set up in 24.2 ms (shaders compiled), first 2 steps in 449.9 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU SBD (GLSL) | 205.16 | 21 | 24 | | | 3.5 % | 0.0 cm | 100 % |
  self-collision lists: at most 243 contacts on a particle (they hold 31), at most 111 particles over (searched again)

## method 25, scene 5

GPU SBD (GLSL): set up in 23.1 ms (shaders compiled), first 2 steps in 210.8 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU SBD (GLSL) | 183.59 | 3 | 3 | | | 5.4 % | 0.0 cm | 465 |
  self-collision lists: at most 182 contacts on a particle (they hold 31), at most 22 particles over (searched again)

## method 26, scene 1

GPU PD (GLSL): set up in 133.1 ms (shaders compiled), first 2 steps in 38.2 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 42.69 | 0 | 0 | | | 1.2 % | 0.0 cm |
  self-collision lists: at most 33 contacts on a particle (they hold 31), at most 8 particles over (searched again)

## method 26, scene 2

GPU PD (GLSL): set up in 23.3 ms (shaders compiled), first 2 steps in 67.5 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 43.60 | 0 | 0 | | | 0.9 % | 0.0 cm | 1038 |
  self-collision lists: at most 11 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 26, scene 3

GPU PD (GLSL): set up in 23.8 ms (shaders compiled), first 2 steps in 48.6 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 42.74 | 0 | 0 | | | 7.0 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 27 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 26, scene 4

GPU PD (GLSL): set up in 23.0 ms (shaders compiled), first 2 steps in 443.2 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 71.93 | 6 | 8 | | | 1.9 % | 0.0 cm | 100 % |
  self-collision lists: at most 107 contacts on a particle (they hold 31), at most 42 particles over (searched again)

## method 26, scene 5

GPU PD (GLSL): set up in 23.1 ms (shaders compiled), first 2 steps in 205.1 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 202.90 | 0 | 0 | | | 1.3 % | 0.0 cm | 634 |
  self-collision lists: at most 174 contacts on a particle (they hold 31), at most 14 particles over (searched again)

## method 27, scene 1

GPU VBD (GLSL): set up in 1026.6 ms (shaders compiled), first 2 steps in 38.8 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 43.05 | 0 | 0 | | | 1.1 % | 0.0 cm |
  self-collision lists: at most 12 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 27, scene 2

GPU VBD (GLSL): set up in 36.7 ms (shaders compiled), first 2 steps in 69.0 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 44.14 | 0 | 0 | | | 1.2 % | 0.0 cm | 1032 |
  self-collision lists: at most 12 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 27, scene 3

GPU VBD (GLSL): set up in 30.3 ms (shaders compiled), first 2 steps in 49.2 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 62.11 | 0 | 0 | | | 9.1 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 82 contacts on a particle (they hold 31), at most 6 particles over (searched again)

## method 27, scene 4

GPU VBD (GLSL): set up in 30.1 ms (shaders compiled), first 2 steps in 442.5 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 287.01 | 4 | 15 | | | 3.7 % | 0.0 cm | 100 % |
  self-collision lists: at most 138 contacts on a particle (they hold 31), at most 42 particles over (searched again)

## method 27, scene 5

GPU VBD (GLSL): set up in 29.5 ms (shaders compiled), first 2 steps in 210.5 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU VBD (GLSL) | 153.37 | 0 | 0 | | | 1.3 % | 0.0 cm | 458 |
  self-collision lists: at most 174 contacts on a particle (they hold 31), at most 16 particles over (searched again)

## method 28, scene 1

GPU AVBD (GLSL): set up in 29.4 ms (shaders compiled), first 2 steps in 75.5 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 76.03 | 0 | 0 | | | 0.2 % | 0.0 cm |
  self-collision lists: at most 10 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 28, scene 2

GPU AVBD (GLSL): set up in 30.7 ms (shaders compiled), first 2 steps in 133.8 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 94.20 | 0 | 0 | | | 0.2 % | 0.0 cm | 1035 |
  self-collision lists: at most 7 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 28, scene 3

GPU AVBD (GLSL): set up in 30.0 ms (shaders compiled), first 2 steps in 96.2 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 88.02 | 0 | 0 | | | 8.5 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 28 contacts on a particle (they hold 31), at most 0 particles over (searched again)

## method 28, scene 4

GPU AVBD (GLSL): set up in 31.2 ms (shaders compiled), first 2 steps in 503.5 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 257.70 | 18 | 20 | | | 10.6 % | 0.0 cm | 100 % |
  self-collision lists: at most 102 contacts on a particle (they hold 31), at most 24 particles over (searched again)

## method 28, scene 5

GPU AVBD (GLSL): set up in 31.2 ms (shaders compiled), first 2 steps in 407.7 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU AVBD (GLSL) | 393.64 | 0 | 0 | | | 0.2 % | 0.0 cm | 479 |
  self-collision lists: at most 168 contacts on a particle (they hold 31), at most 8 particles over (searched again)

## method 29, scene 1

GPU Corotated FEM (GLSL): set up in 131.9 ms (shaders compiled), first 2 steps in 49.9 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Corotated FEM (GLSL) | 64.31 | 0 | 0 | | | 2.1 % | 0.0 cm |
  self-collision lists: at most 103 contacts on a particle (they hold 31), at most 42 particles over (searched again)

## method 29, scene 2

GPU Corotated FEM (GLSL): set up in 28.3 ms (shaders compiled), first 2 steps in 49.8 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Corotated FEM (GLSL) | 38.54 | 0 | 0 | | | 2.0 % | 0.0 cm | 1003 |
  self-collision lists: at most 103 contacts on a particle (they hold 31), at most 24 particles over (searched again)

## method 29, scene 3

GPU Corotated FEM (GLSL): set up in 28.7 ms (shaders compiled), first 2 steps in 56.5 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Corotated FEM (GLSL) | 173.52 | 0 | 0 | | | 13.6 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 107 contacts on a particle (they hold 31), at most 47 particles over (searched again)

## method 29, scene 4

GPU Corotated FEM (GLSL): set up in 29.5 ms (shaders compiled), first 2 steps in 468.2 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Corotated FEM (GLSL) | 260.64 | 8 | 92 | | | 2.8 % | 0.0 cm | 100 % |
  self-collision lists: at most 243 contacts on a particle (they hold 31), at most 141 particles over (searched again)

## method 29, scene 5

GPU Corotated FEM (GLSL): set up in 30.2 ms (shaders compiled), first 2 steps in 132.8 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Corotated FEM (GLSL) | 554.15 | 4 | 14 | | | 4.2 % | 0.0 cm | 974 |
  self-collision lists: at most 288 contacts on a particle (they hold 31), at most 265 particles over (searched again)

## method 30, scene 1

--gpu-bench: method 30 cannot run contact scene 1

## method 30, scene 2

--gpu-bench: method 30 cannot run contact scene 2

## method 30, scene 3

--gpu-bench: method 30 cannot run contact scene 3

## method 30, scene 4

--gpu-bench: method 30 cannot run contact scene 4

## method 30, scene 5

--gpu-bench: method 30 cannot run contact scene 5

## method 31, scene 1

GPU Meshless Cloth (GLSL): set up in 190.6 ms (shaders compiled), first 2 steps in 153.9 ms
Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Meshless Cloth (GLSL) | 96.61 | 0 | 0 | | | 2.9 % | 0.0 cm |

## method 31, scene 2

GPU Meshless Cloth (GLSL): set up in 188.3 ms (shaders compiled), first 2 steps in 182.9 ms
Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Meshless Cloth (GLSL) | 104.32 | 0 | 0 | | | 2.2 % | 0.0 cm | 988 |

## method 31, scene 3

GPU Meshless Cloth (GLSL): set up in 227.0 ms (shaders compiled), first 2 steps in 188.9 ms
Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Meshless Cloth (GLSL) | 143.51 | 0 | 0 | | | 16.9 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.
  self-collision lists: at most 99 contacts on a particle (they hold 31), at most 33 particles over (searched again)

## method 31, scene 4

GPU Meshless Cloth (GLSL): set up in 124.8 ms (shaders compiled), first 2 steps in 559.8 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Meshless Cloth (GLSL) | 96.25 | 0 | 0 | | | 4.8 % | 0.0 cm | 0 % |

## method 31, scene 5

GPU Meshless Cloth (GLSL): set up in 323.1 ms (shaders compiled), first 2 steps in 237.7 ms
