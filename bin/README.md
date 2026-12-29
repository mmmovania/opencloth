Open Cloth executables

Build visual_studio_project\opencloth.sln (the app and the demos on the core) in Visual Studio 2019 or later as Release | x64 and every program is written straight into this folder. The build also copies the 64-bit glew32.dll here, so each exe can be started by double-clicking it.

Debug | x64 builds also go here, with a _d suffix (for example OpenCloth_App_d.exe), so they do not overwrite the Release builds.

The demos are cpu_<method>.exe (the core on the CPU) and glsl_<method>.exe (GLSL), and the GPU checks gpu_checks.exe, the names of their projects. Executables with the names before 29 December 2026 (OpenCloth_Demo_*.exe, OpenCloth_*_GLSL(GPGPU).exe, OpenCloth_GpuChecks.exe) are left over from older builds and can be deleted.

The 0.1 demos' executables were removed after 0.4; they are in the v0.4 tag (and its release).

_Last modified: 29 December 2026_
