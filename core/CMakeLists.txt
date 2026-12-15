# Last modified: 15 December 2026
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
	if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
		set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
	endif()
	option(OPENCLOTH_BUILD_TESTS "Build the core's tests" ON)
endif()

add_library(opencloth_core STATIC
	include/opencloth/cloth.h
	include/opencloth/colliders.h
	include/opencloth/interaction.h
	include/opencloth/mass_spring.h
	include/opencloth/pbd.h
	include/opencloth/stepping.h
	include/opencloth/vec3.h
	src/cloth.cpp
	src/interaction.cpp
	src/mass_spring.cpp
	src/pbd.cpp)
target_include_directories(opencloth_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(opencloth_core PUBLIC cxx_std_14)
if(MSVC)
	target_compile_options(opencloth_core PRIVATE /W4)
else()
	target_compile_options(opencloth_core PRIVATE -Wall -Wextra)
endif()

if(OPENCLOTH_BUILD_TESTS)
	enable_testing()
	add_executable(test_cloth tests/test_cloth.cpp)
	target_link_libraries(test_cloth PRIVATE opencloth_core)
	add_test(NAME test_cloth COMMAND test_cloth)
	add_executable(test_interaction tests/test_interaction.cpp)
	target_link_libraries(test_interaction PRIVATE opencloth_core)
	add_test(NAME test_interaction COMMAND test_interaction)
	add_executable(test_solvers tests/test_solvers.cpp tests/reference_0_1.h)
	target_link_libraries(test_solvers PRIVATE opencloth_core)
	add_test(NAME test_solvers COMMAND test_solvers)
	add_executable(test_stability tests/test_stability.cpp)
	target_link_libraries(test_stability PRIVATE opencloth_core)
	add_test(NAME test_stability COMMAND test_stability)
endif()
