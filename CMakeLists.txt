# Last modified: 17 December 2026
# OpenCloth: CMake build for Windows, Linux and macOS.
#
#   cmake -S . -B build
#   cmake --build build --config Release
#
# The executables, their shaders and (on Windows) the freeglut and GLEW DLLs end
# up together in build/bin (build/bin/Release with Visual Studio). Run a demo
# from that folder, since the GPU demos load shaders/ from the working folder.
#
# Dependencies: freeglut, GLEW and GLM. A local copy is used when there is one:
#   Windows       the prebuilt freeglut and GLEW in dep/
#   Linux         system packages: sudo apt install freeglut3-dev libglew-dev
#   macOS         Homebrew: brew install freeglut glew   (untested, see the wiki)
#   GLM           the GLM 0.9.0 in dep/glm, on every platform
# Whatever is missing is downloaded from GitHub with git while CMake configures
# (into build/_deps) and built as a static library: freeglut 3.6.0, GLEW 2.2.0
# (glew-cmake) and GLM 0.9.5.4, the last GLM that, like 0.9.0, takes angles in
# degrees. Building freeglut on Linux needs the X11 headers (libx11-dev,
# libxext-dev; libxrandr-dev and libxi-dev are optional), on macOS XQuartz.
#   -DOPENCLOTH_DOWNLOAD_DEPS=OFF     never download, fail if something is missing
#   -DOPENCLOTH_FORCE_DOWNLOAD=ON     download all three, ignore local copies
#
# CUDA demo: built only when the CUDA toolkit and OpenCL are found.
#
# core/ (opencloth_core): the cloth data and solvers with no OpenGL;
# ctest --test-dir build runs its tests; -DOPENCLOTH_BUILD_TESTS=OFF leaves them out.
#
# v0.1_demos/: the 0.1 demos, one program each, built as before.

cmake_minimum_required(VERSION 3.18)
project(OpenCloth VERSION 0.3.0 LANGUAGES C CXX)	# C for freeglut and GLEW when they are downloaded

set(CMAKE_CXX_STANDARD 14)	# GLM 0.9.0 uses the register keyword, which C++17 removed
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
	set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

option(OPENCLOTH_CUDA "Build the CUDA/OpenCL/GLSL Verlet demo when CUDA and OpenCL are found" ON)
option(OPENCLOTH_DOWNLOAD_DEPS "Download freeglut, GLEW and GLM when no local copy is found" ON)
option(OPENCLOTH_FORCE_DOWNLOAD "Download freeglut, GLEW and GLM even when a local copy exists" OFF)

# ---------------------------------------------------------------- core
# opencloth_core: cloth data and solvers with no OpenGL (core/README.md); test with ctest
option(OPENCLOTH_BUILD_TESTS "Build the core's tests (run them with ctest)" ON)
if(OPENCLOTH_BUILD_TESTS)
	enable_testing()
endif()
add_subdirectory(core)

# ---------------------------------------------------------------- dependencies
find_package(OpenGL REQUIRED)
include(FetchContent)
set(dep ${CMAKE_SOURCE_DIR}/dep)

# stops with a hint when a library is missing and downloads are switched off
function(opencloth_need_download what hint)
	if(NOT OPENCLOTH_DOWNLOAD_DEPS)
		message(FATAL_ERROR "OpenCloth: ${what} not found. ${hint}, or configure with -DOPENCLOTH_DOWNLOAD_DEPS=ON to download it.")
	endif()
	if(OPENCLOTH_FORCE_DOWNLOAD)
		message(STATUS "OpenCloth: downloading ${what} (OPENCLOTH_FORCE_DOWNLOAD)")
	else()
		message(STATUS "OpenCloth: ${what} not found locally, downloading it")
	endif()
endfunction()

# freeglut and GLEW use cmake_minimum_required versions that CMake 4 no longer
# accepts; this lets them configure (older CMake ignores the variable and may
# print a deprecation warning for them, which is harmless). Their developer
# warnings are not ours to fix, so they are silenced.
if(NOT DEFINED CMAKE_POLICY_VERSION_MINIMUM)
	set(CMAKE_POLICY_VERSION_MINIMUM 3.5)
endif()
set(CMAKE_SUPPRESS_DEVELOPER_WARNINGS ON)

# ---- freeglut
set(GLUT_TARGET "")
if(NOT OPENCLOTH_FORCE_DOWNLOAD)
	if(WIN32)
		# prebuilt freeglut in dep/, for 64-bit or 32-bit builds
		if(CMAKE_SIZEOF_VOID_P EQUAL 8)
			set(glut_dir x64/)
		else()
			set(glut_dir "")
		endif()
		set(glut_lib ${dep}/freeglut/lib/${glut_dir}freeglut.lib)
		set(glut_dll ${dep}/freeglut/bin/${glut_dir}freeglut.dll)
		if(EXISTS ${glut_lib} AND EXISTS ${glut_dll} AND EXISTS ${dep}/freeglut/include/GL/freeglut.h)
			add_library(opencloth_freeglut SHARED IMPORTED)
			set_target_properties(opencloth_freeglut PROPERTIES
				IMPORTED_IMPLIB ${glut_lib}
				IMPORTED_LOCATION ${glut_dll}
				INTERFACE_INCLUDE_DIRECTORIES ${dep}/freeglut/include
				INTERFACE_LINK_DIRECTORIES ${dep}/freeglut/lib/${glut_dir})	# for its #pragma comment(lib)
			set(GLUT_TARGET opencloth_freeglut)
		endif()
	elseif(APPLE)
		# The GLUT that comes with macOS has no GL/freeglut.h, so use freeglut from Homebrew
		find_path(FREEGLUT_INCLUDE_DIR GL/freeglut.h HINTS /opt/homebrew/include /usr/local/include)
		find_library(FREEGLUT_LIBRARY NAMES glut freeglut HINTS /opt/homebrew/lib /usr/local/lib NO_CMAKE_SYSTEM_PATH)
		if(FREEGLUT_INCLUDE_DIR AND FREEGLUT_LIBRARY)
			add_library(opencloth_freeglut UNKNOWN IMPORTED)
			set_target_properties(opencloth_freeglut PROPERTIES
				IMPORTED_LOCATION ${FREEGLUT_LIBRARY}
				INTERFACE_INCLUDE_DIRECTORIES ${FREEGLUT_INCLUDE_DIR})
			set(GLUT_TARGET opencloth_freeglut)
		endif()
	else()
		find_package(GLUT QUIET)
		if(GLUT_FOUND AND TARGET GLUT::GLUT)
			# the demos need freeglut, not just any GLUT
			find_path(FREEGLUT_INCLUDE_DIR GL/freeglut.h HINTS ${GLUT_INCLUDE_DIR})
			if(FREEGLUT_INCLUDE_DIR)
				set(GLUT_TARGET GLUT::GLUT)
			endif()
		endif()
	endif()
endif()
set(GLUT_DOWNLOADED OFF)
if(NOT GLUT_TARGET)
	if(WIN32)
		opencloth_need_download(freeglut "Put the prebuilt freeglut in dep/freeglut")
	elseif(APPLE)
		opencloth_need_download(freeglut "brew install freeglut")
	else()
		opencloth_need_download(freeglut "sudo apt install freeglut3-dev (or your distribution's freeglut package)")
	endif()
	set(FREEGLUT_BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)
	set(FREEGLUT_BUILD_STATIC_LIBS ON CACHE BOOL "" FORCE)
	set(FREEGLUT_BUILD_DEMOS OFF CACHE BOOL "" FORCE)
	FetchContent_Declare(freeglut
		GIT_REPOSITORY https://github.com/freeglut/freeglut.git
		GIT_TAG v3.6.0
		GIT_SHALLOW TRUE)
	FetchContent_MakeAvailable(freeglut)
	# freeglut sets its include folder for its own directory only
	set_target_properties(freeglut_static PROPERTIES INTERFACE_INCLUDE_DIRECTORIES $<BUILD_INTERFACE:${freeglut_SOURCE_DIR}/include>)
	set(GLUT_TARGET freeglut_static)
	set(GLUT_DOWNLOADED ON)
endif()

# ---- GLEW
set(GLEW_TARGET "")
if(NOT OPENCLOTH_FORCE_DOWNLOAD)
	if(WIN32)
		# prebuilt GLEW in dep/
		if(CMAKE_SIZEOF_VOID_P EQUAL 8)
			set(glew_dir x64)
		else()
			set(glew_dir Win32)
		endif()
		set(glew_lib ${dep}/glew/lib/Release/${glew_dir}/glew32.lib)
		set(glew_dll ${dep}/glew/bin/Release/${glew_dir}/glew32.dll)
		if(EXISTS ${glew_lib} AND EXISTS ${glew_dll} AND EXISTS ${dep}/glew/include/GL/glew.h)
			add_library(opencloth_glew SHARED IMPORTED)
			set_target_properties(opencloth_glew PROPERTIES
				IMPORTED_IMPLIB ${glew_lib}
				IMPORTED_LOCATION ${glew_dll}
				INTERFACE_INCLUDE_DIRECTORIES ${dep}/glew/include
				INTERFACE_LINK_DIRECTORIES ${dep}/glew/lib/Release/${glew_dir})
			set(GLEW_TARGET opencloth_glew)
		endif()
	else()
		find_package(GLEW QUIET)
		if(GLEW_FOUND AND TARGET GLEW::GLEW)
			set(GLEW_TARGET GLEW::GLEW)
		endif()
	endif()
endif()
set(GLEW_DOWNLOADED OFF)
if(NOT GLEW_TARGET)
	if(WIN32)
		opencloth_need_download(GLEW "Put the prebuilt GLEW in dep/glew")
	elseif(APPLE)
		opencloth_need_download(GLEW "brew install glew")
	else()
		opencloth_need_download(GLEW "sudo apt install libglew-dev (or your distribution's GLEW package)")
	endif()
	set(glew-cmake_BUILD_SHARED OFF CACHE BOOL "" FORCE)
	set(glew-cmake_BUILD_STATIC ON CACHE BOOL "" FORCE)
	set(ONLY_LIBS ON CACHE BOOL "" FORCE)
	FetchContent_Declare(glew
		GIT_REPOSITORY https://github.com/Perlmint/glew-cmake.git
		GIT_TAG glew-cmake-2.2.0
		GIT_SHALLOW TRUE)
	FetchContent_MakeAvailable(glew)
	set(GLEW_TARGET libglew_static)
	set(GLEW_DOWNLOADED ON)
endif()

# ---- GLM (header only)
if(NOT OPENCLOTH_FORCE_DOWNLOAD AND EXISTS ${dep}/glm/glm/glm.hpp)
	set(GLM_INCLUDE_DIR ${dep}/glm)
else()
	opencloth_need_download(GLM "Restore dep/glm from the repository")
	FetchContent_Declare(glm
		GIT_REPOSITORY https://github.com/g-truc/glm.git
		GIT_TAG 0.9.5.4
		GIT_SHALLOW TRUE
		SOURCE_SUBDIR no-cmake)	# headers only: do not add GLM's own CMake project
	FetchContent_MakeAvailable(glm)
	set(GLM_INCLUDE_DIR ${glm_SOURCE_DIR})
endif()

# everything a 0.1 demo needs: OpenGL, GLU, freeglut, GLEW, GLM and v0.1_demos/common/portable.h
add_library(opencloth_deps INTERFACE)
target_include_directories(opencloth_deps INTERFACE ${GLM_INCLUDE_DIR} ${CMAKE_SOURCE_DIR}/v0.1_demos/common)
target_link_libraries(opencloth_deps INTERFACE ${GLEW_TARGET} ${GLUT_TARGET} OpenGL::GLU OpenGL::GL)
if(MSVC)
	target_compile_definitions(opencloth_deps INTERFACE _CRT_SECURE_NO_WARNINGS)
	if(GLUT_DOWNLOADED)
		# the libraries are linked by CMake, not by the #pragma comment(lib) in freeglut_std.h
		target_compile_definitions(opencloth_deps INTERFACE FREEGLUT_LIB_PRAGMAS=0)
	endif()
	if(GLEW_DOWNLOADED)
		# the demos' #pragma comment(lib, "glew32.lib") names the prebuilt GLEW DLL's import library
		target_link_options(opencloth_deps INTERFACE /NODEFAULTLIB:glew32.lib)
	endif()
elseif(APPLE)
	target_compile_definitions(opencloth_deps INTERFACE GL_SILENCE_DEPRECATION)
endif()
if(WIN32)
	# DLLs to copy next to each executable (none for downloaded static libraries)
	set(opencloth_dlls "")
	foreach(lib ${GLUT_TARGET} ${GLEW_TARGET})
		get_target_property(lib_type ${lib} TYPE)
		if(lib_type STREQUAL "SHARED_LIBRARY")
			list(APPEND opencloth_dlls $<TARGET_FILE:${lib}>)
		endif()
	endforeach()
endif()

# adds a demo; extra arguments are its source files
function(opencloth_demo name)
	add_executable(${name} ${ARGN})
	target_link_libraries(${name} PRIVATE opencloth_deps opencloth_core_float)	# the 0.1 demos use the core in float (core/include/opencloth/real.h)
	if(opencloth_dlls)
		# the DLLs go next to the executable
		add_custom_command(TARGET ${name} POST_BUILD
			COMMAND ${CMAKE_COMMAND} -E copy_if_different ${opencloth_dlls} $<TARGET_FILE_DIR:${name}>
			VERBATIM)
	endif()
endfunction()

# copies a demo's shaders/ folder (and other data files) next to its executable,
# on every build, so edited shaders are picked up without relinking the demo
function(opencloth_data name)
	set(copy_commands "")
	foreach(item ${ARGN})
		if(IS_DIRECTORY ${item})
			get_filename_component(folder ${item} NAME)
			list(APPEND copy_commands COMMAND ${CMAKE_COMMAND} -E copy_directory ${item} $<TARGET_FILE_DIR:${name}>/${folder})
		else()
			list(APPEND copy_commands COMMAND ${CMAKE_COMMAND} -E copy_if_different ${item} $<TARGET_FILE_DIR:${name}>)
		endif()
	endforeach()
	add_custom_target(${name}_data ALL ${copy_commands} VERBATIM)
	add_dependencies(${name}_data ${name})
endfunction()

# ---------------------------------------------------------------- 0.1 demos
# The 0.1 demos, each a program of its own, in v0.1_demos/
set(demos ${CMAKE_SOURCE_DIR}/v0.1_demos)

# CPU demos
foreach(demo
		OpenCloth_ExplicitEuler
		OpenCloth_ExplicitEuler_TextureMapped_Lit
		OpenCloth_ExplicitEuler_Wind
		OpenCloth_SemiImplicit
		OpenCloth_Verlet
		OpenCloth_ImplicitEuler
		OpenCloth_IMEX
		OpenCloth_PositionBasedDynamics
		OpenCloth_CoRotated_Linear_FEM
		OpenCloth_MeshlessFEM)
	opencloth_demo(${demo} ${demos}/${demo}/${demo}/main.cpp)
endforeach()

# the self-collision demos have their main.cpp directly in their folder
foreach(demo OpenCloth_PBD_SelfCollision OpenCloth_PBD_SelfCollision_CCD)
	opencloth_demo(${demo} ${demos}/${demo}/main.cpp)
endforeach()

# GPU demos
# (CMake target names cannot contain brackets, so GLSL(GPGPU) becomes GLSL_GPGPU)
set(gpgpu "${demos}/OpenCloth_Verlet_GLSL(GPGPU)/OpenCloth_Verlet_GLSL(GPGPU)")
opencloth_demo(OpenCloth_Verlet_GLSL_GPGPU ${gpgpu}/main.cpp ${gpgpu}/GLSLShader.cpp)
opencloth_data(OpenCloth_Verlet_GLSL_GPGPU ${gpgpu}/shaders)

if(OPENCLOTH_CUDA)
	include(CheckLanguage)
	check_language(CUDA)
	find_package(OpenCL QUIET)
	if(CMAKE_CUDA_COMPILER AND OpenCL_FOUND)
		enable_language(CUDA)
		find_package(CUDAToolkit REQUIRED)
		set(cuda_demo ${demos}/OpenCloth_Verlet_CUDA_GLSL_OPENCL_CPU/OpenCloth_Verlet_CUDA)
		opencloth_demo(OpenCloth_Verlet_CUDA_GLSL_OPENCL_CPU
			${cuda_demo}/main.cpp ${cuda_demo}/GLSLShader.cpp ${cuda_demo}/verlet_cl.cpp
			${cuda_demo}/verlet.cu ${cuda_demo}/verlet_kernel.cu)
		target_link_libraries(OpenCloth_Verlet_CUDA_GLSL_OPENCL_CPU PRIVATE CUDA::cudart_static OpenCL::OpenCL)
		if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES OR CMAKE_CUDA_ARCHITECTURES STREQUAL "52")
			set_target_properties(OpenCloth_Verlet_CUDA_GLSL_OPENCL_CPU PROPERTIES CUDA_ARCHITECTURES native)
		endif()
		opencloth_data(OpenCloth_Verlet_CUDA_GLSL_OPENCL_CPU ${cuda_demo}/shaders ${cuda_demo}/verlet_kernel.cl)
		message(STATUS "OpenCloth: building the CUDA/OpenCL/GLSL Verlet demo")
	else()
		message(STATUS "OpenCloth: CUDA or OpenCL not found, skipping the CUDA/OpenCL/GLSL Verlet demo")
	endif()
endif()

# ---------------------------------------------------------------- showcase app
# app/: one window with every method (GLFW, Dear ImGui and ImPlot, OpenGL 3.3).
# Dear ImGui, ImPlot and GLFW are in dep/; a GLFW 3.3 or later installed on the
# system is used instead when CMake finds one.
option(OPENCLOTH_APP "Build the showcase app" ON)
option(OPENCLOTH_DEMOS "Build the small demos in demos/" ON)
if(OPENCLOTH_APP OR OPENCLOTH_DEMOS)
	if(NOT OPENCLOTH_FORCE_DOWNLOAD)
		find_package(glfw3 3.3 QUIET CONFIG)
	endif()
	if(TARGET glfw)
		message(STATUS "OpenCloth: using the system's GLFW for the app and the demos")
	else()
		set(GLFW_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
		set(GLFW_BUILD_TESTS OFF CACHE BOOL "" FORCE)
		set(GLFW_BUILD_DOCS OFF CACHE BOOL "" FORCE)
		set(GLFW_INSTALL OFF CACHE BOOL "" FORCE)
		set(GLFW_BUILD_WAYLAND OFF CACHE BOOL "" FORCE)	# X11 on Linux, like freeglut
		add_subdirectory(${dep}/glfw ${CMAKE_BINARY_DIR}/_deps/glfw EXCLUDE_FROM_ALL)
	endif()
endif()

if(OPENCLOTH_APP)
	set(imgui ${dep}/imgui)
	set(implot ${dep}/implot)
	add_library(opencloth_imgui STATIC
		${imgui}/imgui.cpp ${imgui}/imgui_draw.cpp ${imgui}/imgui_tables.cpp ${imgui}/imgui_widgets.cpp
		${imgui}/backends/imgui_impl_glfw.cpp ${imgui}/backends/imgui_impl_opengl3.cpp
		${implot}/implot.cpp ${implot}/implot_items.cpp)
	target_include_directories(opencloth_imgui PUBLIC ${imgui} ${imgui}/backends ${implot})
	target_link_libraries(opencloth_imgui PUBLIC glfw OpenGL::GL)

	set(app ${CMAKE_SOURCE_DIR}/app)
	add_executable(OpenCloth_App
		${app}/main.cpp ${app}/renderer.cpp ${app}/cloth_method.cpp
		${app}/methods/explicit_euler_method.cpp ${app}/methods/verlet_method.cpp ${app}/methods/imex_method.cpp ${app}/methods/corotated_fem_method.cpp ${app}/methods/meshless_fem_method.cpp
		${app}/methods/implicit_euler_method.cpp ${app}/methods/pbd_method.cpp
		${app}/methods/gpu_verlet_method.cpp ${CMAKE_SOURCE_DIR}/demos/common/gpu_cloth.h
		${CMAKE_SOURCE_DIR}/demos/common/gpu_implicit.h)
	target_include_directories(OpenCloth_App PRIVATE ${GLM_INCLUDE_DIR})
	target_link_libraries(OpenCloth_App PRIVATE opencloth_imgui opencloth_core ${GLEW_TARGET} OpenGL::GL)
	if(MSVC)
		target_compile_definitions(OpenCloth_App PRIVATE _CRT_SECURE_NO_WARNINGS)
	elseif(APPLE)
		target_compile_definitions(OpenCloth_App PRIVATE GL_SILENCE_DEPRECATION)
	endif()
	if(opencloth_dlls)
		add_custom_command(TARGET OpenCloth_App POST_BUILD
			COMMAND ${CMAKE_COMMAND} -E copy_if_different ${opencloth_dlls} $<TARGET_FILE_DIR:OpenCloth_App>
			VERBATIM)
	endif()
endif()

# demos/: one small program per method on opencloth_core, a GLFW window and
# nothing else (no ImGui), to read and learn from
if(OPENCLOTH_DEMOS)
	# demos/<folder> -> target; the GDC 2003 GPU cloth is OpenCloth_PBD_GLSL(GPGPU)
	# in Visual Studio, but CMake target names cannot contain brackets
	set(demo_targets explicit_euler=OpenCloth_Demo_explicit_euler semi_implicit_euler=OpenCloth_Demo_semi_implicit_euler
		verlet=OpenCloth_Demo_verlet
		implicit_euler=OpenCloth_Demo_implicit_euler imex=OpenCloth_Demo_imex corotated_fem=OpenCloth_Demo_corotated_fem meshless_fem=OpenCloth_Demo_meshless_fem wind=OpenCloth_Demo_wind pbd=OpenCloth_Demo_pbd pbd_glsl=OpenCloth_PBD_GLSL_GPGPU
		spring_verlet_glsl=OpenCloth_MassSpring_Verlet_GLSL_GPGPU implicit_glsl=OpenCloth_ImplicitEuler_GLSL_GPGPU
		self_collision=OpenCloth_Demo_self_collision)
	foreach(pair ${demo_targets})
		string(REPLACE "=" ";" pair ${pair})
		list(GET pair 0 demo)
		list(GET pair 1 target)
		add_executable(${target} ${CMAKE_SOURCE_DIR}/demos/${demo}/main.cpp ${CMAKE_SOURCE_DIR}/demos/common/viewer.h)
		target_link_libraries(${target} PRIVATE opencloth_core glfw ${GLEW_TARGET} OpenGL::GL)
		if(APPLE)
			target_compile_definitions(${target} PRIVATE GL_SILENCE_DEPRECATION)
		endif()
		set_target_properties(${target} PROPERTIES FOLDER demos)
		if(opencloth_dlls)
			add_custom_command(TARGET ${target} POST_BUILD
				COMMAND ${CMAKE_COMMAND} -E copy_if_different ${opencloth_dlls} $<TARGET_FILE_DIR:${target}>
				VERBATIM)
		endif()
	endforeach()
endif()
