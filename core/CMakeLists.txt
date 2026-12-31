# Last modified: 31 December 2026
# opencloth_core: the cloth data and solvers shared by the demos (see README.md). It needs
# only a C++14 compiler: no OpenGL, no window library, nothing from dep/.
#
# Built as part of the main project, or on its own (for example on a machine
# without OpenGL, or for continuous integration):
#   cmake -S core -B build-core
#   cmake --build build-core
#   ctest --test-dir build-core

cmake_minimum_required(VERSION 3.18)
project(OpenClothCore LANGUAGES CXX)

if(PROJECT_IS_TOP_LEVEL OR CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
	set(CMAKE_CXX_STANDARD 14)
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
	option(OPENCLOTH_BUILD_TESTS "Build the core's tests" ON)
endif()

option(OPENCLOTH_DOUBLE "The core computes in double precision (OFF: float)" ON)

# The core's sources, built twice: opencloth_core in the precision chosen with
# OPENCLOTH_DOUBLE (double by default), and opencloth_core_float always in float,
# for the 0.1 demos (see include/opencloth/real.h).
set(opencloth_core_sources
	include/opencloth/broad_phase.h
	include/opencloth/ccd.h
	include/opencloth/cloth.h
	include/opencloth/collision_pass.h
	include/opencloth/colliders.h
	include/opencloth/contact.h
	include/opencloth/contact_scenes.h
	include/opencloth/fast_projection.h
	include/opencloth/ipc.h
	include/opencloth/interaction.h
	include/opencloth/grid_explicit_euler.h
	include/opencloth/grid_imex.h
	include/opencloth/grid_implicit_euler.h
	include/opencloth/grid_pd.h
	include/opencloth/grid_sbd.h
	include/opencloth/grid_spring_verlet.h
	include/opencloth/grid_triangles.h
	include/opencloth/grid_vbd.h
	include/opencloth/grid_xpbd.h
	include/opencloth/jacobi_verlet.h
	include/opencloth/mass_spring.h
	include/opencloth/ogc.h
	include/opencloth/paper_scenes.h
	include/opencloth/pbd.h
	include/opencloth/pd.h
	include/opencloth/proximity.h
	include/opencloth/real.h
	include/opencloth/stepping.h
	include/opencloth/vbd.h
	include/opencloth/vec3.h
	src/banded_cholesky.cpp
	src/block_sparse.cpp
	src/broad_phase.cpp
	src/ccd.cpp
	src/cloth.cpp
	src/collision_pass.cpp
	src/contact.cpp
	src/contact_scenes.cpp
	src/delaunay.cpp
	src/profile.cpp
	src/corotated_fem.cpp
	src/energy.cpp
	src/fast_projection.cpp
	src/ipc.cpp
	src/interaction.cpp
	src/grid_explicit_euler.cpp
	src/grid_imex.cpp
	src/grid_implicit_euler.cpp
	src/grid_pd.cpp
	src/grid_sbd.cpp
	src/grid_spring_verlet.cpp
	src/grid_vbd.cpp
	src/grid_xpbd.cpp
	src/imex.cpp
	src/jacobi_verlet.cpp
	src/list_corotated_fem.cpp
	src/list_meshless_fem.cpp
	src/mass_spring.cpp
	src/mesh_collider.cpp
	src/meshless_cloth.cpp
	src/meshless_fem.cpp
	src/paper_scenes.cpp
	src/pbd.cpp
	src/pd.cpp
	src/sbd.cpp
	src/ogc.cpp
	src/proximity.cpp
	src/tet_mesh.cpp
	src/vbd.cpp
	src/wind.cpp
	src/xpbd.cpp)
foreach(lib opencloth_core opencloth_core_float)
	add_library(${lib} STATIC ${opencloth_core_sources})
	target_include_directories(${lib} PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
	target_compile_features(${lib} PUBLIC cxx_std_14)
	set_target_properties(${lib} PROPERTIES FOLDER libraries)
	if(MSVC)
		target_compile_options(${lib} PRIVATE /W4)
	else()
		target_compile_options(${lib} PRIVATE -Wall -Wextra)
	endif()
endforeach()
target_compile_definitions(opencloth_core_float PUBLIC OPENCLOTH_FLOAT)
if(NOT OPENCLOTH_DOUBLE)
	target_compile_definitions(opencloth_core PUBLIC OPENCLOTH_FLOAT)
endif()

# every test runs in both precisions: test_x with opencloth_core, test_x_float
# with opencloth_core_float (in a float-only build the two are the same)
if(OPENCLOTH_BUILD_TESTS)
	enable_testing()
	foreach(test test_avbd test_broad_phase test_ccd test_cloth test_collision_pass test_contact test_contact_scenes test_corotated_fem test_energy test_fast_projection test_imex test_interaction test_ipc test_mesh_collider test_meshless_cloth test_ogc test_meshless_fem test_paper_scenes test_pd test_sbd test_solvers test_stability test_tet_mesh test_vbd test_wind test_xpbd)
		foreach(variant "" _float)
			add_executable(${test}${variant} tests/${test}.cpp)
			target_link_libraries(${test}${variant} PRIVATE opencloth_core${variant})
			add_test(NAME ${test}${variant} COMMAND ${test}${variant})
			set_target_properties(${test}${variant} PROPERTIES FOLDER Tests)
		endforeach()
	endforeach()
	target_sources(test_solvers PRIVATE tests/reference_0_1.h)
	# the broad phase benchmark (#26): not a test, run it by hand in a Release build
	add_executable(bench_broad_phase tests/bench_broad_phase.cpp)
	target_link_libraries(bench_broad_phase PRIVATE opencloth_core)
	# the solver comparison (#60): not a test either, run it by hand in a Release build
	add_executable(bench_solvers tests/bench_solvers.cpp)
	target_link_libraries(bench_solvers PRIVATE opencloth_core)
	set_target_properties(bench_broad_phase bench_solvers PROPERTIES FOLDER Tests)
endif()
