# Visual Studio

The Visual Studio solutions, for Visual Studio 2019 or later. Open one, select **Release | x64** and build the solution; every program is written to `bin\` at the top of the repository, with the DLLs, shaders and kernels it needs, so it runs straight away from Visual Studio or by double clicking. Debug builds get a `_d` suffix.

| Solution | Projects | Shared settings |
|---|---|---|
| `opencloth.sln` | the OpenCloth app (`app\`), the demos on the core (`demos\`), and three static libraries in this folder (under `libraries`): `opencloth_core`, `glfw` and `imgui` (Dear ImGui and ImPlot, for the app), x64 | `opencloth_common.props`: GLEW, GLM and the core's headers from the repository |
| `opencloth_v0.1.sln` | the 0.1 demos (`v0.1_demos\`), including the CUDA demo | `opencloth_v0.1_common.props`: freeglut, GLEW and GLM from `dep\`, `v0.1_demos\common\`, and the core's sources |

The libraries are built once per configuration, into `x64\Release\` or `x64\Debug\` here, and each program links the ones it references, so a program's project lists only its own files and a full rebuild compiles the shared code once. A new core source file goes into `opencloth_core.vcxproj` (and its `.filters`) only.

Changing a path in a property sheet applies to every project that imports it. The projects themselves stay next to their sources; each 0.1 demo folder also keeps a solution of its own.

The CUDA demo needs a CUDA toolkit with its Visual Studio integration; without one, the solution still loads and the other demos build. The 0.1 demos also have Win32 configurations, which build to `Release\` / `Debug\` in this folder and need the 32-bit DLLs from `dep\`.

For Linux, macOS, or Windows without Visual Studio, use the CMake build described in the main README.

_Last modified: 17 December 2026_
