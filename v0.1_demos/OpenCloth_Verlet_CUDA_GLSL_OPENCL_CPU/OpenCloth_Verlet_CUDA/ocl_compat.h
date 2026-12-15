// Last modified: 15 December 2026
// ocl_compat.h
// Small replacement for the parts of the legacy NVIDIA OpenCL SDK utilities
// (oclUtils.h / shrUtils.h) that this demo used. Needs only the standard
// OpenCL headers and OpenCL.lib, both of which ship with the CUDA toolkit.
#pragma once

#ifndef CL_TARGET_OPENCL_VERSION
#define CL_TARGET_OPENCL_VERSION 120	// the demo uses the OpenCL 1.2 API (clCreateCommandQueue)
#endif
#include <CL/cl.h>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#define shrTRUE  1
#define LOGBOTH  0
#define CLOSELOG 0
#define ERRORMSG 0
#define STDERROR "\n"

#define oclCheckError(a, b) do {                                              \
        if ((a) != (b)) {                                                     \
            fprintf(stderr, "OpenCL error %d at %s:%d\n", (int)(a),           \
                    __FILE__, __LINE__);                                      \
            exit(EXIT_FAILURE);                                               \
        }                                                                     \
    } while (0)

inline void shrLogEx(int, int err, const char* msg) {
    if (err) fprintf(stderr, "error %d: ", err);
    fprintf(stderr, "%s", msg);
}

// Picks the first OpenCL platform that has a GPU, preferring NVIDIA's.
inline cl_int oclGetPlatformID(cl_platform_id* platform) {
    cl_uint n = 0;
    cl_int err = clGetPlatformIDs(0, NULL, &n);
    if (err != CL_SUCCESS || n == 0) return CL_INVALID_PLATFORM;
    std::vector<cl_platform_id> ids(n);
    clGetPlatformIDs(n, &ids[0], NULL);
    *platform = NULL;
    for (cl_uint i = 0; i < n; ++i) {
        cl_uint gpus = 0;
        if (clGetDeviceIDs(ids[i], CL_DEVICE_TYPE_GPU, 0, NULL, &gpus) != CL_SUCCESS || gpus == 0) continue;
        char name[256] = {0};
        clGetPlatformInfo(ids[i], CL_PLATFORM_NAME, sizeof(name), name, NULL);
        if (*platform == NULL || strstr(name, "NVIDIA")) *platform = ids[i];
    }
    return *platform ? CL_SUCCESS : CL_DEVICE_NOT_FOUND;
}

inline void oclPrintDevName(int, cl_device_id dev) {
    char name[256] = {0};
    clGetDeviceInfo(dev, CL_DEVICE_NAME, sizeof(name), name, NULL);
    printf("OpenCL device: %s\n", name);
}
inline void oclPrintDevInfo(int flags, cl_device_id dev) { oclPrintDevName(flags, dev); }

inline cl_device_id oclGetFirstDev(cl_context ctx) {
    size_t bytes = 0;
    clGetContextInfo(ctx, CL_CONTEXT_DEVICES, 0, NULL, &bytes);
    std::vector<cl_device_id> devs(bytes / sizeof(cl_device_id));
    if (devs.empty()) return NULL;
    clGetContextInfo(ctx, CL_CONTEXT_DEVICES, bytes, &devs[0], NULL);
    return devs[0];
}

inline void oclLogBuildInfo(cl_program prog, cl_device_id dev) {
    size_t len = 0;
    clGetProgramBuildInfo(prog, dev, CL_PROGRAM_BUILD_LOG, 0, NULL, &len);
    std::vector<char> log(len + 1, 0);
    if (len) clGetProgramBuildInfo(prog, dev, CL_PROGRAM_BUILD_LOG, len, &log[0], NULL);
    fprintf(stderr, "OpenCL build log:\n%s\n", &log[0]);
}
inline void oclLogPtx(cl_program, cl_device_id, const char*) {}	// not needed

// Reads a kernel source file; the caller frees the returned buffer with free().
inline char* oclLoadProgSource(const char* file, const char* preamble, size_t* length) {
    FILE* f = fopen(file, "rb");
    if (!f) { fprintf(stderr, "Cannot open OpenCL source '%s'\n", file); return NULL; }
    fseek(f, 0, SEEK_END); long size = ftell(f); fseek(f, 0, SEEK_SET);
    size_t pre = strlen(preamble);
    char* src = (char*)malloc(pre + size + 1);
    memcpy(src, preamble, pre);
    size_t got = fread(src + pre, 1, size, f);
    fclose(f);
    src[pre + got] = 0;
    if (length) *length = pre + got;
    return src;
}
