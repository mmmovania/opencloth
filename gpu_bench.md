# GPU checks and benchmarks

## OpenCloth_GpuChecks

```
OpenGL 3.3.0 NVIDIA 621.47, NVIDIA GeForce RTX 5090/PCIe/SSE2
  ok   scatter-add by blending: 5292 contributions into 1323 texels, largest error 4.8e-07 (0.50 ms)
  ok   scatter-add by sorting and gathering: largest error 4.8e-07 (105 sort passes, 1.38 ms)
  ok   bitonic sort of 1323 pairs (4096 texels): as std::sort, 78 passes (1.00 ms)
  ok   lower bounds of 5292 keys: as std::lower_bound
  ok   spatial hash of 1323 particles (21x63, 4096 slots): built in 80 passes (0.43 ms), 3.6 neighbours each as all pairs (0.19 ms)
  ok   spatial hash: each particle's nearest as all pairs (0 differ); longest slot 8
  ok   self-collision of scene 5's layers: 728 pairs (163 vertex-triangle, 565 edge-edge), one push apart moves 540 particles, GPU as SelfCollision (Jacobi) to 1.5e-06 m (the search 17.61 ms, at most 49 contacts a particle; a push 3.09 ms)
  ok   self-collision: the friction between the layers as SelfCollision (Jacobi) to 1.5e-06 m
  ok   self-collision: the pushes out of the obstacles (w) kept
  ok   self-collision on the velocities (scene 5's layers): 2992 pairs gathered ahead, 4 sweeps change 33 velocities, GPU as CollisionPass::ApplyVelocities to 8.6e-08 m and 1.1e-05 m/s (the search 6.35 ms, at most 91 contacts a particle; the sweeps 23.15 ms)
  ok   funnel field 91x56x91 (20 mm cells, built in 1736 ms): GPU as SdfCollider to 1.6e-07 m
  ok   funnel field: gradient as SdfCollider::Normal to 8.4e-06
  ok   funnel field within 3 cm of the wall: 8.3 mm from the exact distance (the interpolation, under half a cell)
all checks passed
```

## method 16, scene 1

Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 28.08 | 0 | 0 | | | 2.9 % | 0.0 cm |

## method 16, scene 2

Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 25.76 | 0 | 0 | | | 4.0 % | 0.0 cm | 989 |

## method 16, scene 3

Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 1408.29 | 0 | 0 | | | 8.8 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.

## method 16, scene 4

Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 842.79 | 0 | 0 | | | 0.6 % | 0.0 cm | 100 % |

## method 16, scene 5

Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Mass Spring Verlet (GLSL) | 1108.35 | 0 | 7 | | | 9.0 % | 0.0 cm | 893 |

## method 17, scene 1

Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 32.77 | 0 | 0 | | | 2.6 % | 0.0 cm |

## method 17, scene 2

Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 32.32 | 0 | 0 | | | 1.9 % | 0.0 cm | 1034 |

## method 17, scene 3

Scene 3, twisted cloth, 480 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 283.19 | 0 | 0 | | | 13.0 % | 0.0 cm |
At 8.033 s the held particles are at most 0.00 mm from where the scene puts them.

## method 17, scene 4

Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 658.81 | 0 | 0 | | | 2.6 % | 0.0 cm | 100 % |

## method 17, scene 5

Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 718.58 | 0 | 0 | | | 4.6 % | 0.0 cm | 1018 |

## method 18, scene 1

Scene 1, drape on a sphere, 300 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere |
|---|---|---|---|---|---|---|---|
| GPU Explicit Euler (GLSL) | 36.12 | 0 | 0 | | | 1.7 % | 0.0 cm |

## method 18, scene 2

Scene 2, cloth on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Explicit Euler (GLSL) | 35.06 | 0 | 0 | | | 1.6 % | 0.0 cm | 1019 |

## method 18, scene 3

^C
## method 18, scene 4

^C
## method 18, scene 5

^C
## method 19, scene 1

^C
## method 19, scene 2

^C
## method 19, scene 3

^C
## method 19, scene 4

^C
## method 19, scene 5

^C
## method 20, scene 1

^C
## method 20, scene 2

^C
## method 20, scene 3

^C
## method 20, scene 4

^C
## method 20, scene 5

^C
## method 21, scene 1

^C
## method 21, scene 2

^C
## method 21, scene 3

^C
## method 21, scene 4

^C
## method 21, scene 5

^C
## method 22, scene 1

^C
## method 22, scene 2

^C
## method 22, scene 3

^C
## method 22, scene 4

^C
## method 22, scene 5

^C