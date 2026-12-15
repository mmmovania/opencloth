// Last modified: 15 December 2026
// cuda_compat.h
// Small replacement for the parts of the legacy NVIDIA GPU Computing SDK
// (cutil_inline.h / cutil_math.h) that this demo used. cutil was removed after
// CUDA 4.x; this header works with current toolkits (tested target: CUDA 11.8).
#pragma once

#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>

// cutil_math.h also provided these typedefs (MSVC has no 'uint')
typedef unsigned int   uint;
typedef unsigned short ushort;

// ---- error checking (was cutilSafeCall / cutilCheckMsg in cutil_inline.h) ----
#define cutilSafeCall(call) do {                                              \
        cudaError_t err_ = (call);                                            \
        if (err_ != cudaSuccess) {                                            \
            fprintf(stderr, "CUDA error %d (%s) at %s:%d\n", (int)err_,       \
                    cudaGetErrorString(err_), __FILE__, __LINE__);            \
            exit(EXIT_FAILURE);                                               \
        }                                                                     \
    } while (0)

#define cutilCheckMsg(msg) do {                                               \
        cudaError_t err_ = cudaGetLastError();                                \
        if (err_ != cudaSuccess) {                                            \
            fprintf(stderr, "%s: CUDA error %d (%s) at %s:%d\n", (msg),       \
                    (int)err_, cudaGetErrorString(err_), __FILE__, __LINE__); \
            exit(EXIT_FAILURE);                                               \
        }                                                                     \
    } while (0)

// ---- vector maths (the subset of cutil_math.h used by the kernels) ----
inline __host__ __device__ float2 operator*(float2 a, float2 b) { return make_float2(a.x * b.x, a.y * b.y); }
inline __host__ __device__ float2 operator*(float2 a, float s)  { return make_float2(a.x * s, a.y * s); }
inline __host__ __device__ float  length(float2 v)              { return sqrtf(v.x * v.x + v.y * v.y); }

inline __host__ __device__ float3 operator+(float3 a, float3 b) { return make_float3(a.x + b.x, a.y + b.y, a.z + b.z); }
inline __host__ __device__ float3 operator-(float3 a, float3 b) { return make_float3(a.x - b.x, a.y - b.y, a.z - b.z); }
inline __host__ __device__ float3 operator-(float3 a)           { return make_float3(-a.x, -a.y, -a.z); }
inline __host__ __device__ float3 operator*(float3 a, float s)  { return make_float3(a.x * s, a.y * s, a.z * s); }
inline __host__ __device__ float3 operator*(float s, float3 a)  { return make_float3(a.x * s, a.y * s, a.z * s); }
inline __host__ __device__ float3 operator/(float3 a, float s)  { float inv = 1.0f / s; return a * inv; }
inline __host__ __device__ void   operator+=(float3& a, float3 b) { a.x += b.x; a.y += b.y; a.z += b.z; }
inline __host__ __device__ void   operator-=(float3& a, float3 b) { a.x -= b.x; a.y -= b.y; a.z -= b.z; }
inline __host__ __device__ float  dot(float3 a, float3 b)       { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline __host__ __device__ float  length(float3 v)              { return sqrtf(dot(v, v)); }
inline __host__ __device__ float3 normalize(float3 v)           { return v * (1.0f / sqrtf(dot(v, v))); }
