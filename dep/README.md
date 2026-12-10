Dependencies needed for Open Cloth C++ projects are:

freeglut
glew
glm

Dependencies needed for the CUDA Open Cloth C++ project are:

CUDA
openCL

(note: As of January of 2020, I haven't tried downloading or installing or compiling with CUDA, so I can't say much here.  Only thing of note is that the CUDA dll that appears in the bin directory is version 3.0, so you may want to start with that version.)

The Open Cloth WebGL demos need no files here: they load three.js r187 (with its
OrbitControls, Stats and lil-gui addons) as ES modules from the jsDelivr CDN, via
the import map in each HTML page.
