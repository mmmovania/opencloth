The C++ programs (the app and demos/) use:

glew     GLEW (modified BSD), prebuilt for Windows (CMake uses the system's
         GLEW elsewhere, or downloads it)
glm      GLM 0.9.0 (MIT), headers only

freeglut, which only the 0.1 demos used, was removed with them after 0.4.

The OpenCloth app (app/) and demos/ use three more libraries, each with its licence
file, kept to the files the app compiles:

imgui    Dear ImGui 1.93.1 (MIT), with its GLFW and OpenGL 3 backends
implot   ImPlot 1.1 (MIT)
glfw     GLFW 3.4 (zlib/libpng): include/, src/, its CMake files and
         deps/mingw. CMake builds it from here unless GLFW 3.3 or later is
         installed; the Visual Studio project compiles its Windows sources.

The Open Cloth WebGL demos need no files here: they load three.js r187 (with its
OrbitControls, Stats and lil-gui addons) as ES modules from the jsDelivr CDN, via
the import map in each HTML page.

Last modified: 17 December 2026
