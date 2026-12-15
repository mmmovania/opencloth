Open Cloth executables

Build visual_studio_project\opencloth.sln (the app and the demos on the core) or visual_studio_project\opencloth_v0.1.sln (the 0.1 demos) in Visual Studio 2019 or later as Release | x64 and every program is written straight into this folder. The build also copies the 64-bit glew32.dll and freeglut.dll, the GLSL shaders (shaders\) and the OpenCL kernel (verlet_kernel.cl) here, so each exe can be started by double-clicking it.

Debug | x64 builds also go here, with a _d suffix (for example OpenCloth_Verlet_d.exe), so they do not overwrite the Release builds.

The CUDA demo (OpenCloth_Verlet_CUDA) needs a CUDA toolkit to build (the project uses the newest one Visual Studio has integration for). The CUDA runtime is linked statically, so no CUDA DLL is needed to run it, only an NVIDIA driver.

The GLSL GPGPU demo uses shaders\verlet.fs and the CUDA demo uses shaders\verlet_cuda.fs.

Win32 builds of the 0.1 demos go to visual_studio_project\Release and visual_studio_project\Debug; they need the 32-bit DLLs from dep\.

_Last modified: 15 December 2026_
