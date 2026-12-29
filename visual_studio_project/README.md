# Visual Studio

The Visual Studio solution, for Visual Studio 2019 or later. Open it, select **Release | x64** and build the solution; every program is written to `bin\` at the top of the repository, with the GLEW DLL it needs, so it runs straight away from Visual Studio or by double clicking. Debug builds get a `_d` suffix.

| Solution | Projects | Shared settings |
|---|---|---|
| `opencloth.sln` | the OpenCloth app (`app\`), the demos on the core (`demos\`), and three static libraries in this folder (under `libraries`): `opencloth_core`, `glfw` and `imgui` (Dear ImGui and ImPlot, for the app), x64 | `opencloth_common.props`: GLEW, GLM and the core's headers from the repository |

The libraries are built once per configuration, into `x64\Release\` or `x64\Debug\` here, and each program links the ones it references, so a program's project lists only its own files and a full rebuild compiles the shared code once. A new core source file goes into `opencloth_core.vcxproj` (and its `.filters`) only.

Changing a path in the property sheet applies to every project that imports it. The projects themselves stay next to their sources.

In the solution, `OpenCloth_App` is at the top; the demos are in solution folders by where they run, **Demos/CPU** (`cpu_<method>`) and **Demos/GPU/GLSL** (`glsl_<method>`), with CUDA and OpenCL folders to come; **Tests** holds `gpu_checks`, and **libraries** the core, GLFW and ImGui. A project's name is also its executable's (`bin\glsl_vbd.exe`), and CMake gives its targets the same names and folders.

The 0.1 demos and their solution, `opencloth_v0.1.sln`, were removed after 0.4; they are in the `v0.4` tag.

For Linux, macOS, or Windows without Visual Studio, use the CMake build described in the main README.

_Last modified: 29 December 2026_
