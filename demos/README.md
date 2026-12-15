# Demos on the core

One short program per method of `opencloth_core`: a window, the solver step and the mouse, and nothing else. Each `main.cpp` is meant to be read from top to bottom; it shows how the core's pieces make up one method. For sliders, plots and switching between methods, use the [OpenCloth app](../app/README.md).

| Demo | Method | Step (each 1/60 s) |
|---|---|---|
| [explicit_euler](explicit_euler/main.cpp) | Mass-spring, explicit (forward) Euler | 48 substeps: forces, `IntegrateExplicitEuler`, collisions, strain limiting |
| [verlet](verlet/main.cpp) | Mass-spring, position Verlet | 24 substeps: forces, `IntegrateVerlet`, collisions, strain limiting on positions |
| [implicit_euler](implicit_euler/main.cpp) | Mass-spring, implicit (backward) Euler (Baraff & Witkin) | 2 substeps: forces, `ImplicitEuler::Step` (conjugate gradients), collisions, strain limiting |
| [pbd](pbd/main.cpp) | Position based dynamics (Müller et al.) | `PbdSolver`: `Predict`, `Project` (10 iterations), the ellipsoid, `Finish` |

All four show the scene of the 0.1 demos: a 4 m cloth of 20 × 20 quads held at two corners, falling onto an ellipsoid and the ground. A particle pushed out of the ellipsoid slides along it with a little friction. [common/viewer.h](common/viewer.h) has the rest: the GLFW window, the camera, drawing lines with OpenGL 3.3, and picking a particle with the mouse.

## Building and running

The demos build with the rest of the repository (CMake option `OPENCLOTH_DEMOS`, on by default) and are written to `bin/` with the other programs:

```sh
cmake -S . -B build
cmake --build build --config Release
./build/bin/OpenCloth_Demo_pbd          # build/bin/Release/ with Visual Studio
```

In Visual Studio, they are the `OpenCloth_Demo_*` projects of `visual_studio_project\opencloth.sln` (x64).

**Mouse:** left drag on the cloth pulls a particle; left drag elsewhere turns the camera, right drag moves it, and the wheel zooms. Esc quits.

**Without a person:** `--frames N` quits after N frames of exactly 1/60 s, and `--screenshot file.ppm` saves the last one.

## Adding a demo

Copy a folder, change its `main.cpp`, and add its name to the `foreach` over the demos at the end of the top `CMakeLists.txt`. For Visual Studio, rename the copied project, give it a new `ProjectGuid`, and add it to `visual_studio_project\opencloth.sln`.

_Last modified: 15 December 2026_
