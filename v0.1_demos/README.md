# The 0.1 demos

The demos of OpenCloth 0.1, one program per method, as they were written; since 0.2 they keep their cloth in the core library. For the newer programs on the core, see the [app](../app/README.md) and [demos/](../demos/README.md) at the top of the repository.

## Visual Studio

`OpenCloth_v0.1.sln` holds every demo in this folder, including the CUDA demo, so all of them can be built at once. Open it in Visual Studio 2019 or later, select Release | x64 and build the solution; the executables are written to `bin\` at the top of the repository. Each demo folder also has a solution of its own.

The projects share the property sheet `opencloth_common.props`: the paths to freeglut, GLEW and GLM in `dep\`, to `common\` (the helpers the demos share, in this folder) and to the core library, and the core's sources, which every demo compiles. Changing a path there applies to all projects.

The CUDA demo needs a CUDA toolkit with its Visual Studio integration; without one, the solution still loads and the other demos build.

The app and `demos\` are in a separate solution, `opencloth.sln`, at the top of the repository.

## CMake

For Linux, macOS, or Windows without Visual Studio, use the CMake build described in the main README: it builds these demos together with everything else.

_Last modified: 15 December 2026_
