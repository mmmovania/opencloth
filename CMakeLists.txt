# Last modified: 31 December 2026
# OpenCloth: CMake build for Windows, Linux and macOS.
#
#   cmake -S . -B build
#   cmake --build build --config Release
#
# The executables and (on Windows) the GLEW DLL end up together in build/bin
# (build/bin/Release with Visual Studio).
#
# Dependencies: GLEW, GLM, GLFW, Dear ImGui and ImPlot. A local copy is used
# when there is one:
#   Windows       the prebuilt GLEW in dep/
#   Linux         system packages: sudo apt install libglew-dev
#   macOS         Homebrew: brew install glew   (untested, see the wiki)
#   GLM           the GLM 0.9.0 in dep/glm, on every platform
#   GLFW          dep/glfw, unless GLFW 3.3 or later is installed
#   Dear ImGui, ImPlot   dep/imgui, dep/implot
# GLEW or GLM, when missing, is downloaded from GitHub with git while CMake
# configures (into build/_deps): GLEW 2.2.0 (glew-cmake), built as a static
# library, and GLM 0.9.5.4, the last GLM that, like 0.9.0, takes angles in
# degrees. GLFW on Linux needs the X11 headers (libx11-dev, libxrandr-dev,
# libxinerama-dev, libxcursor-dev, libxi-dev).
#   -DOPENCLOTH_DOWNLOAD_DEPS=OFF     never download, fail if something is missing
#   -DOPENCLOTH_FORCE_DOWNLOAD=ON     download GLEW and GLM, ignore local copies
#
# core/ (opencloth_core): the cloth data and solvers with no OpenGL;
# ctest --test-dir build runs its tests; -DOPENCLOTH_BUILD_TESTS=OFF leaves them out.
# app/: the OpenCloth app; demos/: one short program per method.
#
# The 0.1 demos were removed after 0.4; they are in the v0.4 tag.

cmake_minimum_required(VERSION 3.18)
project(OpenCloth VERSION 0.5.0 LANGUAGES C CXX)	# C for GLEW when it is downloaded
# the targets in folders in IDEs that show them (Visual Studio): Demos/CPU,
# Demos/GPU/GLSL, Tests, libraries, as visual_studio_project/opencloth.sln
set_property(GLOBAL PROPERTY USE_FOLDERS ON)

set(CMAKE_CXX_STANDARD 14)	# GLM 0.9.0 uses the register keyword, which C++17 removed
set(CMAKE_CXX_STANDARD_REQUIRED ON)
# C++17 in a C++14 build an error, not GCC's and Clang's warning: the Visual
# Studio projects build as C++14 (/std:c++14) and refuse it (an inline
# variable got through as a warning here and failed there, C7525)
include(CheckCXXCompilerFlag)
check_cxx_compiler_flag(-Werror=c++17-extensions OPENCLOTH_HAS_CXX17_EXTENSIONS_ERROR)
if(OPENCLOTH_HAS_CXX17_EXTENSIONS_ERROR)
	add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-Werror=c++17-extensions>)
endif()
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
	set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

option(OPENCLOTH_DOWNLOAD_DEPS "Download GLEW and GLM when no local copy is found" ON)
option(OPENCLOTH_FORCE_DOWNLOAD "Download GLEW and GLM even when a local copy exists" OFF)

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

# GLEW's CMake files use a cmake_minimum_required version that CMake 4 no
# longer accepts; this lets it configure (older CMake ignores the variable and
# may print a deprecation warning for it, which is harmless). Its developer
# warnings are not ours to fix, so they are silenced.
if(NOT DEFINED CMAKE_POLICY_VERSION_MINIMUM)
	set(CMAKE_POLICY_VERSION_MINIMUM 3.5)
endif()
set(CMAKE_SUPPRESS_DEVELOPER_WARNINGS ON)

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

if(WIN32)
	# DLLs to copy next to each executable (none for a downloaded static GLEW)
	set(opencloth_dlls "")
	get_target_property(lib_type ${GLEW_TARGET} TYPE)
	if(lib_type STREQUAL "SHARED_LIBRARY")
		list(APPEND opencloth_dlls $<TARGET_FILE:${GLEW_TARGET}>)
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
		set(GLFW_BUILD_WAYLAND OFF CACHE BOOL "" FORCE)	# X11 on Linux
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
	set_target_properties(opencloth_imgui PROPERTIES FOLDER libraries)

	set(app ${CMAKE_SOURCE_DIR}/app)
	add_executable(OpenCloth_App
		${app}/main.cpp ${app}/renderer.cpp ${app}/cloth_method.cpp
		${app}/methods/explicit_euler_method.cpp ${app}/methods/verlet_method.cpp ${app}/methods/imex_method.cpp ${app}/methods/corotated_fem_method.cpp ${app}/methods/meshless_fem_method.cpp ${app}/methods/meshless_cloth_method.cpp
		${app}/methods/implicit_euler_method.cpp ${app}/methods/pbd_method.cpp ${app}/methods/xpbd_method.cpp ${app}/methods/sbd_method.cpp ${app}/methods/vbd_method.cpp ${app}/methods/pd_method.cpp ${app}/methods/esic_method.cpp ${app}/methods/ipc_method.cpp
		${app}/methods/gpu_verlet_method.cpp ${CMAKE_SOURCE_DIR}/demos/common/gpu_cloth.h
		${CMAKE_SOURCE_DIR}/demos/common/gpu_implicit.h ${CMAKE_SOURCE_DIR}/demos/common/gpu_debug.h ${CMAKE_SOURCE_DIR}/demos/common/gpu_shaders.h
		${CMAKE_SOURCE_DIR}/demos/common/gpu_obstacles.h ${app}/contact_bench.h)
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
	# demos/<folder> -> target: cpu_<method> for the CPU demos, glsl_<method>
	# for the GLSL ones, gpu_checks; the same names as the Visual Studio
	# projects, in the same folders (Demos/CPU, Demos/GPU/GLSL, Tests)
	set(demo_targets explicit_euler=cpu_explicit_euler semi_implicit_euler=cpu_semi_implicit_euler
		verlet=cpu_verlet
		implicit_euler=cpu_implicit_euler imex=cpu_imex corotated_fem=cpu_corotated_fem meshless_fem=cpu_meshless_fem meshless_cloth=cpu_meshless_cloth wind=cpu_wind pbd=cpu_pbd xpbd=cpu_xpbd sbd=cpu_sbd vbd=cpu_vbd avbd=cpu_avbd pd=cpu_pd esic=cpu_esic ipc=cpu_ipc pbd_glsl=glsl_pbd
		spring_verlet_glsl=glsl_mass_spring_verlet implicit_glsl=glsl_implicit_euler
		explicit_glsl=glsl_explicit_euler imex_glsl=glsl_imex xpbd_glsl=glsl_xpbd sbd_glsl=glsl_sbd pd_glsl=glsl_pd vbd_glsl=glsl_vbd meshless_glsl=glsl_meshless_fem fem_tets_glsl=glsl_corotated_fem_tets meshless_cloth_glsl=glsl_meshless_cloth
		bvh_glsl=glsl_bvh self_collision=cpu_self_collision ogc=cpu_ogc ogc_glsl=glsl_ogc gpu_checks=gpu_checks)
	function(opencloth_demo target demo)
		add_executable(${target} ${CMAKE_SOURCE_DIR}/demos/${demo}/main.cpp ${CMAKE_SOURCE_DIR}/demos/common/viewer.h)
		target_link_libraries(${target} PRIVATE opencloth_core glfw ${GLEW_TARGET} OpenGL::GL)
		if(APPLE)
			target_compile_definitions(${target} PRIVATE GL_SILENCE_DEPRECATION)
		endif()
		if(target MATCHES "^cpu_")
			set_target_properties(${target} PROPERTIES FOLDER Demos/CPU)
		elseif(target MATCHES "^glsl_")
			set_target_properties(${target} PROPERTIES FOLDER Demos/GPU/GLSL)
		else()
			set_target_properties(${target} PROPERTIES FOLDER Tests)
		endif()
		if(opencloth_dlls)
			add_custom_command(TARGET ${target} POST_BUILD
				COMMAND ${CMAKE_COMMAND} -E copy_if_different ${opencloth_dlls} $<TARGET_FILE_DIR:${target}>
				VERBATIM)
		endif()
	endfunction()
	foreach(pair ${demo_targets})
		string(REPLACE "=" ";" pair ${pair})
		list(GET pair 0 demo)
		list(GET pair 1 target)
		opencloth_demo(${target} ${demo})
	endforeach()
	# glsl_semi_implicit_euler: demos/explicit_glsl with semi-implicit Euler
	opencloth_demo(glsl_semi_implicit_euler explicit_glsl)
	target_compile_definitions(glsl_semi_implicit_euler PRIVATE OPENCLOTH_SEMI_IMPLICIT)
	# glsl_midpoint, glsl_rk4: the same with midpoint (RK2) and RK4
	opencloth_demo(glsl_midpoint explicit_glsl)
	target_compile_definitions(glsl_midpoint PRIVATE OPENCLOTH_MIDPOINT)
	opencloth_demo(glsl_rk4 explicit_glsl)
	target_compile_definitions(glsl_rk4 PRIVATE OPENCLOTH_RK4)
	# glsl_corotated_fem: demos/implicit_glsl with corotated finite elements
	opencloth_demo(glsl_corotated_fem implicit_glsl)
	target_compile_definitions(glsl_corotated_fem PRIVATE OPENCLOTH_FEM)
	# glsl_esic: demos/implicit_glsl with inextensible cloth by fast projection (#99)
	opencloth_demo(glsl_esic implicit_glsl)
	target_compile_definitions(glsl_esic PRIVATE OPENCLOTH_ESIC)
	# glsl_avbd: demos/vbd_glsl with augmented VBD
	opencloth_demo(glsl_avbd vbd_glsl)
	target_compile_definitions(glsl_avbd PRIVATE OPENCLOTH_AVBD)
endif()
