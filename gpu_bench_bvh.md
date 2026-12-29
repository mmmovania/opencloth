GPU PBD (GLSL): set up in 5827.6 ms (shaders compiled), first 2 steps in 5922.7 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 26.19 | 3 | 3 | | | 2.1 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40)
  self-collision lists: at most 210 contacts on a particle (they hold 31), at most 145 particles over (searched again)
GPU PBD (GLSL): set up in 22.1 ms (shaders compiled), first 2 steps in 48.2 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 54.53 | 0 | 0 | | | 0.8 % | 0.0 cm | 625 |
  broad phase: linear BVH (#40)
  self-collision lists: at most 179 contacts on a particle (they hold 31), at most 30 particles over (searched again)
GPU XPBD (GLSL): set up in 25.1 ms (shaders compiled), first 2 steps in 421.3 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 21.67 | 0 | 0 | | | 0.1 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40)
  self-collision lists: at most 128 contacts on a particle (they hold 31), at most 22 particles over (searched again)
GPU XPBD (GLSL): set up in 24.4 ms (shaders compiled), first 2 steps in 48.5 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 61.69 | 0 | 0 | | | 1.3 % | 0.0 cm | 564 |
  broad phase: linear BVH (#40)
  self-collision lists: at most 174 contacts on a particle (they hold 31), at most 15 particles over (searched again)
GPU Implicit Euler (GLSL): set up in 26.7 ms (shaders compiled), first 2 steps in 430.7 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 318.83 | 0 | 3 | | | 4.8 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40)
  self-collision lists: at most 189 contacts on a particle (they hold 31), at most 110 particles over (searched again)
GPU Implicit Euler (GLSL): set up in 29.1 ms (shaders compiled), first 2 steps in 69.3 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 555.30 | 0 | 0 | | | 4.5 % | 0.0 cm | 1017 |
  broad phase: linear BVH (#40)
  self-collision lists: at most 195 contacts on a particle (they hold 31), at most 293 particles over (searched again)
GPU PD (GLSL): set up in 25.8 ms (shaders compiled), first 2 steps in 419.8 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 13.98 | 0 | 0 | | | 0.0 % | 0.0 cm | 100 % |
  broad phase: linear BVH (#40)
  self-collision lists: at most 107 contacts on a particle (they hold 31), at most 42 particles over (searched again)
GPU PD (GLSL): set up in 23.4 ms (shaders compiled), first 2 steps in 47.6 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 62.01 | 0 | 0 | | | 1.0 % | 0.0 cm | 644 |
  broad phase: linear BVH (#40)
  self-collision lists: at most 173 contacts on a particle (they hold 31), at most 12 particles over (searched again)
