# The 0.1 demos

The demos of OpenCloth 0.1, one program per method, as they were written; since 0.2 they keep their cloth in the core library. For the newer programs on the core, see the [app](../app/README.md) and [demos/](../demos/README.md) at the top of the repository.

`common/` holds the helpers these demos share: `portable.h` (the few Windows functions they use, for other platforms) and `cloth_glm.h` (the core's arrays seen as `glm::vec3`s).

## Building

- **Visual Studio:** `visual_studio_project\opencloth_v0.1.sln` holds every demo in this folder, including the CUDA demo, so all of them can be built at once. Each demo folder also has a solution of its own. See [visual_studio_project](../visual_studio_project/README.md).
- **CMake** (Linux, macOS, or Windows without Visual Studio): the build described in the main README builds these demos together with everything else.

_Last modified: 15 December 2026_
