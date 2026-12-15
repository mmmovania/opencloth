Open Cloth solution for the C++ projects.

opencloth.sln holds every demo of standalone_demos\, including the CUDA demo, so all of them can be built at once. Open it in Visual Studio 2019 or later, select Release | x64 and build the solution; the executables are written to bin\.

The projects share the property sheet opencloth_common.props: the paths to freeglut, GLEW and GLM in dep\, to common\ and to the core library, and the core's sources, which every demo compiles. Changing a path there applies to all projects.

The CUDA demo needs a CUDA toolkit with its Visual Studio integration; without one, the solution still loads and the other demos build.

For Linux, macOS, or Windows without Visual Studio, use the CMake build described in the main README.

_Last modified: 15 December 2026_
