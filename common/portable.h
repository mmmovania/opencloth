// Last modified: 15 December 2026
// portable.h: the few Windows functions the OpenCloth demos use, so that the
// same sources build on Windows (Visual Studio or MinGW), Linux and macOS.
//
// Include it after <GL/glew.h> (and <GL/wglew.h> on Windows). It provides
//   DisableVSync()                 everywhere
//   LARGE_INTEGER,
//   QueryPerformanceFrequency/Counter (a high resolution clock),
//   MAX_PATH and Sleep             outside Windows
//   sprintf_s(char array, ...)     outside Visual Studio
#pragma once

#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>		// memset, memcpy: Visual Studio's headers bring them in implicitly

#ifdef _WIN32

// as freeglut does: no min/max macros (they break std::min/std::max), and only
// the core of windows.h
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>

// render as fast as possible instead of waiting for the monitor's refresh, so
// the frame time shows the cost of the simulation
inline void DisableVSync() {
	if (wglSwapIntervalEXT)
		wglSwapIntervalEXT(0);
}

#else

#include <chrono>
#include <thread>

typedef union {
	long long QuadPart;
} LARGE_INTEGER;

inline int QueryPerformanceFrequency(LARGE_INTEGER* frequency) {
	frequency->QuadPart = 1000000000LL;		// the counter below counts nanoseconds
	return 1;
}

inline int QueryPerformanceCounter(LARGE_INTEGER* count) {
	count->QuadPart = (long long)std::chrono::duration_cast<std::chrono::nanoseconds>(
		std::chrono::steady_clock::now().time_since_epoch()).count();
	return 1;
}

#ifndef MAX_PATH
#define MAX_PATH 260
#endif

inline void Sleep(unsigned int milliseconds) {
	std::this_thread::sleep_for(std::chrono::milliseconds(milliseconds));
}

// vsync is left to the driver here (with Mesa, run with vblank_mode=0 to turn it off)
inline void DisableVSync() {}

#endif

#ifndef _MSC_VER
// Visual Studio's sprintf_s for char arrays (the buffer size comes from the array)
template <size_t N, typename... Args>
int sprintf_s(char (&buffer)[N], const char* format, Args... args) {
	return snprintf(buffer, N, format, args...);
}
#endif
