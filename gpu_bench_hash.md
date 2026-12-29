GPU PBD (GLSL): set up in 23.3 ms (shaders compiled), first 2 steps in 425.9 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 39.94 | 0 | 0 | | | 0.4 % | 0.0 cm | 100 % |
  broad phase: box hash
  self-collision lists: at most 200 contacts on a particle (they hold 31), at most 145 particles over (searched again)
GPU PBD (GLSL): set up in 21.4 ms (shaders compiled), first 2 steps in 101.5 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PBD (GLSL) | 67.89 | 0 | 0 | | | 0.8 % | 0.0 cm | 553 |
  broad phase: box hash
  self-collision lists: at most 178 contacts on a particle (they hold 31), at most 27 particles over (searched again)
GPU XPBD (GLSL): set up in 23.6 ms (shaders compiled), first 2 steps in 418.3 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 31.47 | 0 | 0 | | | 0.1 % | 0.0 cm | 100 % |
  broad phase: box hash
  self-collision lists: at most 128 contacts on a particle (they hold 31), at most 24 particles over (searched again)
GPU XPBD (GLSL): set up in 24.7 ms (shaders compiled), first 2 steps in 101.3 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU XPBD (GLSL) | 69.05 | 0 | 0 | | | 1.5 % | 0.0 cm | 550 |
  broad phase: box hash
  self-collision lists: at most 172 contacts on a particle (they hold 31), at most 15 particles over (searched again)
GPU Implicit Euler (GLSL): set up in 25.5 ms (shaders compiled), first 2 steps in 435.1 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 452.06 | 0 | 0 | | | 5.5 % | 0.0 cm | 100 % |
  broad phase: box hash
  self-collision lists: at most 212 contacts on a particle (they hold 31), at most 152 particles over (searched again)
GPU Implicit Euler (GLSL): set up in 28.3 ms (shaders compiled), first 2 steps in 101.1 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU Implicit Euler (GLSL) | 677.39 | 0 | 0 | | | 5.0 % | 0.0 cm | 1030 |
  broad phase: box hash
  self-collision lists: at most 196 contacts on a particle (they hold 31), at most 268 particles over (searched again)
GPU PD (GLSL): set up in 25.1 ms (shaders compiled), first 2 steps in 427.1 ms
Scene 4, cloth through a funnel, 420 frames
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | below the neck |
|---|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 26.83 | 0 | 0 | | | 0.0 % | 0.0 cm | 100 % |
  broad phase: box hash
  self-collision lists: at most 107 contacts on a particle (they hold 31), at most 42 particles over (searched again)
GPU PD (GLSL): set up in 23.2 ms (shaders compiled), first 2 steps in 100.4 ms
Scene 5, layers on a rotating sphere, 480 frames
The sphere turns 1031 degrees.
| Method | ms per frame | crossings at the end | most | in zones | frozen | largest stretch at the end | deepest in the ground or sphere | corners turned |
|---|---|---|---|---|---|---|---|---|
| GPU PD (GLSL) | 86.86 | 0 | 0 | | | 1.0 % | 0.0 cm | 561 |
  broad phase: box hash
  self-collision lists: at most 173 contacts on a particle (they hold 31), at most 14 particles over (searched again)
