// Last modified: 15 December 2026
#include "cuda_compat.h"	//replaces the legacy cutil_inline.h and cutil_math.h
#include "cloth_params.h"

#include <cassert>

float4* X[2];
float4* X_last[2];

float4 * X_in, *X_out;
float4 * X_last_in, *X_last_out;

extern int readID, writeID;
__global__ void verlet(	float4 * pos_vbo, float4 * g_pos_in, float4 * g_pos_old_in, float4 * g_pos_out, float4 * g_pos_old_out, 
							int2 texsize, float2 step, ClothParams params, float2 inv_cloth_size);

__global__ void strainLimit(float4* pos_vbo, float4* g_pos_in, float4* g_pos_old_in, float4* g_pos_out, float4* g_pos_old_out,
	int2 texsize, float2 inv_cloth_size, float relax);

void InitCUDA(const unsigned int size) {
	const unsigned int num_threads = size;
	const unsigned int mem_size = sizeof(float4) * num_threads;
	
	// allocate device memory for float4 version
	cutilSafeCall(cudaMalloc((void**) &X[0], mem_size));	// positions
	cutilSafeCall(cudaMalloc((void**) &X[1], mem_size));	// positions
	cutilSafeCall(cudaMalloc((void**) &X_last[0], mem_size));	// old positions
	cutilSafeCall(cudaMalloc((void**) &X_last[1], mem_size));	// old positions		
}

void ShutdownCUDA()
{
	// cleanup memory
	if (X[0] != NULL) 
	{
		cutilSafeCall(cudaFree(X[0]));
		cutilSafeCall(cudaFree(X[1]));
		X[0] = NULL;
		X[1] = NULL;
	}

	if (X_last[0] != NULL)
	{
		cutilSafeCall(cudaFree(X_last[0]));
		cutilSafeCall(cudaFree(X_last[1]));
		X_last[0] = NULL;
		X_last[1] = NULL;
	}
}

//Overwrite one particle (current and previous position) in the buffers the next
//kernel launch reads from. UploadCUDA swaps readID after every launch, so the
//latest positions are always in X[readID] / X_last[readID]. Used for mouse dragging.
void SetPointCUDA(int index, const float* pos)
{
	cutilSafeCall(cudaMemcpy(X[readID] + index, pos, sizeof(float4), cudaMemcpyHostToDevice));
	cutilSafeCall(cudaMemcpy(X_last[readID] + index, pos, sizeof(float4), cudaMemcpyHostToDevice));
}

//Copy the whole cloth state between the host and the CUDA buffers the next
//launch reads from (X[readID] / X_last[readID]). Used when switching modes,
//so the new mode continues from where the previous one stopped.
void GetStateCUDA(float* positions, float* positions_old, const int size)
{
	const size_t mem_size = sizeof(float4) * size;
	cutilSafeCall(cudaMemcpy(positions, X[readID], mem_size, cudaMemcpyDeviceToHost));
	cutilSafeCall(cudaMemcpy(positions_old, X_last[readID], mem_size, cudaMemcpyDeviceToHost));
}

void SetStateCUDA(const float* positions, const float* positions_old, const int size)
{
	const size_t mem_size = sizeof(float4) * size;
	cutilSafeCall(cudaMemcpy(X[readID], positions, mem_size, cudaMemcpyHostToDevice));
	cutilSafeCall(cudaMemcpy(X_last[readID], positions_old, mem_size, cudaMemcpyHostToDevice));
}

void computeGridSize(uint n, uint blockSize, uint &numBlocks, uint &numThreads)
{
    numThreads = min(blockSize, n); 
    numBlocks = (n % numThreads != 0) ? (n / numThreads + 1) : (n / numThreads);
}  

//Selects the buffers of the next Verlet launch and swaps readID/writeID.
//(The cloth state itself is uploaded by SetStateCUDA when CUDA mode is entered.)
void UploadCUDA(float * positions, float * positions_old, const int size)
{
	assert(X[0] != NULL); 
	assert(X_last[0] != NULL); 

	X_in  = X[readID];	
	X_out = X[writeID];
	X_last_in  = X_last[readID];	
	X_last_out = X_last[writeID];

	int tmp=readID;
	readID = writeID;
	writeID=tmp;
}

void VerletCUDA(float4 * pos_vbo, int2 texsize, float2 step, const ClothParams & params, float2 inv_cloth_size)
{   
	// setup execution parameters 
	uint numThreads, numBlocks;
	uint numParticles = texsize.x*texsize.y;

	computeGridSize(numParticles, 256, numBlocks, numThreads);

//	printf("%3d particles, %3d blocks, %3d threads\n", numParticles, numBlocks, numThreads);

	// execute the kernel
	//	printf("numParticles: %d,   numThreads: %d   numBlocks: %d\n", numParticles, numThreads, numBlocks);
	verlet<<< numBlocks, numThreads >>>(pos_vbo, X_in, X_last_in, X_out, X_last_out, texsize, step, params, inv_cloth_size);

	// stop the CPU until the kernel has been executed
	cudaDeviceSynchronize();

	// check if kernel execution generated and error
	cutilCheckMsg("Cuda kernel execution failed.");
}

//One strain limiting pass. UploadCUDA + VerletCUDA leave the newest positions
//in X[readID]; this reads them, writes X[writeID] and swaps, so the next
//pass (or the next substep) reads the corrected positions.
void StrainCUDA(float4* pos_vbo, int2 texsize, float2 inv_cloth_size, float relax)
{
	uint numThreads, numBlocks;
	computeGridSize(texsize.x * texsize.y, 256, numBlocks, numThreads);
	strainLimit << < numBlocks, numThreads >> > (pos_vbo, X[readID], X_last[readID], X[writeID], X_last[writeID], texsize, inv_cloth_size, relax);
	cudaDeviceSynchronize();
	cutilCheckMsg("Cuda strain limiting kernel failed.");

	int tmp = readID;
	readID = writeID;
	writeID = tmp;
}