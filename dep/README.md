Dependencies needed for Open Cloth C++ projects are:

freeglut
glew
glm

Dependencies needed for the CUDA Open Cloth C++ project are:

CUDA
openCL

(note: As of January of 2020, I haven't tried downloading or installing or compiling with CUDA, so I can't say much here.  Only thing of note is that the CUDA dll that appears in the bin directory is version 3.0, so you may want to start with that version.)

The OpenCloth app (app/) uses three more libraries, each with its licence
file, kept to the files the app compiles:

imgui    Dear ImGui 1.93.1 (MIT), with its GLFW and OpenGL 3 backends
implot   ImPlot 1.1 (MIT)
glfw     GLFW 3.4 (zlib/libpng): include/, src/, its CMake files and
         deps/mingw. CMake builds it from here unless GLFW 3.3 or later is
         installed; the Visual Studio project compiles its Windows sources.

The Open Cloth WebGL demos need no files here: they load three.js r187 (with its
OrbitControls, Stats and lil-gui addons) as ES modules from the jsDelivr CDN, via
the import map in each HTML page.
