// Last modified: 15 December 2026
#include "cuda_compat.h"	//replaces the legacy cutil_math.h
#include <math_constants.h>
#include "cloth_params.h"	//spring constants, gravity, mass etc. come from main.cpp

//#define USE_SMEM
#define BLOCKSIZE (128 + 2) * (128 + 2)

 



__device__ int2 getNextNeighbor(int n, const ClothParams& p, float& ks, float& kd) { 
    //structural springs (adjacent neighbors)
    //        o
    //        |
    //     o--m--o
    //        |
    //        o
    if(n<4) {
       ks = p.ksStruct;
       kd = p.kdStruct;
    }
	if (n == 0)	return make_int2( 1,  0);
	if (n == 1)	return make_int2( 0, -1);
	if (n == 2)	return make_int2(-1,  0);
	if (n == 3)	return make_int2( 0,  1);
	
	//shear springs (diagonal neighbors)
	//     o  o  o
	//      \   /
	//     o  m  o
	//      /   \
	//     o  o  o
	if(n<8) {
       ks = p.ksShear;
       kd = p.kdShear;
    }
	if (n == 4) return make_int2( 1,  -1);
	if (n == 5) return make_int2( -1, -1);	
	if (n == 6) return make_int2(-1,  1);
	if (n == 7) return make_int2( 1,  1);
	
	//bend spring (adjacent neighbors 1 node away)
	//
	//o   o   o   o   o
	//        | 
	//o   o   |   o   o
	//        |   
	//o-------m-------o
	//        |  
	//o   o   |   o   o
	//        |
	//o   o   o   o   o 
	if(n<12) {
       ks = p.ksBend;
       kd = p.kdBend;
    }
	if (n == 8)	return make_int2( 2, 0);
	if (n == 9) return make_int2( 0, -2);
	if (n ==10) return make_int2(-2, 0);
	if (n ==11) return make_int2( 0, 2);
	return make_int2(0, 0);	//not reached (n < 12)
}

//transforms p (w = 1 for a point, 0 for a direction) by a column major 4x4 matrix
__device__ float3 xform(const float* m, float3 p, float w) {
	return make_float3(m[0] * p.x + m[4] * p.y + m[8] * p.z + m[12] * w,
		m[1] * p.x + m[5] * p.y + m[9] * p.z + m[13] * w,
		m[2] * p.x + m[6] * p.y + m[10] * p.z + m[14] * w);
}

///////////////////////////////////////////////////////////////////////////////
//! kernel for cloth simulating via verlet integration
//! @param g_odata  memory to process (in and out)
///////////////////////////////////////////////////////////////////////////////
__global__ void verlet(	float4 * pos_vbo, float4 * g_pos_in, float4 * g_pos_old_in, float4 * g_pos_out, float4 * g_pos_old_out, 
							int2 texsize, float2 step, ClothParams params, float2 inv_cloth_size)
{
	const float dt = params.dt;
	const float damp = params.damp;
	float mass = params.mass;

    uint index = blockIdx.x * blockDim.x + threadIdx.x;
	
	//the grid is rounded up to whole blocks, so the extra threads
	//must not read or write past the end of the buffers
	if (index >= (uint)(texsize.x * texsize.y))
		return;

	int ix = index % texsize.x; 
	int iy = index / texsize.x; 

	//g_pos[index] = make_float4(threadIdx.x, blockIdx.x, blockDim.x, index);
	//return;
    float ks=0, kd=0;
#ifdef USE_SMEM
    __shared__ float4 smem_pos[BLOCKSIZE];
    __shared__ float4 smem_last_pos[BLOCKSIZE];

	int ix_smem = threadIdx.x % texsize.x;  
	int iy_smem = threadIdx.x / texsize.x; 

	smem_pos[threadIdx.x] = g_pos_in[index]; 
	smem_last_pos[threadIdx.x] = g_pos_old_in[index]; 

	for (int k = 0; k < 12; k++)
	{
		int2 coord = getNextNeighbor(k, params, ks, kd);
		int j = coord.x;
		int i = coord.y;

		if (((iy_smem + i) < 0) || ((iy_smem + i) > (texsize.x - 1)))
			continue;

		if (((ix_smem + j) < 0) || ((ix_smem + j) > (texsize.x - 1)))
			continue;

		int index_neigh_smem = (iy_smem + i) * texsize.x + ix_smem + j;
		int index_neigh = (iy + i) * texsize.x + ix + j;

		smem_pos[index_neigh_smem] = g_pos_in[index_neigh]; 
		smem_last_pos[index_neigh_smem] = g_pos_old_in[index_neigh]; 
	}

	__syncthreads();

	volatile float4 posData = smem_pos[threadIdx.x];    // ensure coalesced read
    volatile float4 posOldData = smem_last_pos[threadIdx.x];
#else
	volatile float4 posData = g_pos_in[index];    // ensure coalesced read
    volatile float4 posOldData = g_pos_old_in[index];
#endif


    float3 pos = make_float3(posData.x, posData.y, posData.z);
    float3 pos_old = make_float3(posOldData.x, posOldData.y, posOldData.z);
	float3 vel = (pos - pos_old) / dt;
	 
	const float3 gravity=make_float3(params.gx, params.gy, params.gz);
	//lumped mass: 'mass' is that of an interior particle; particles on an edge
	//carry half of it and the corners a quarter
	if (ix == 0 || ix == texsize.x - 1)
		mass *= 0.5f;
	if (iy == 0 || iy == texsize.y - 1)
		mass *= 0.5f;
	float3 force = (gravity + vel*damp)*mass;	//damp: air drag per kg
	  
	if (index==0 || index== (uint)(texsize.x - 1))
		 mass = 0.0;
	

	
	for (int k = 0; k < 12; k++)
	{
		int2 coord = getNextNeighbor(k, params, ks, kd);//nextNeigh(k);
		int j = coord.x;
		int i = coord.y;

#ifdef USE_SMEM
		if (((iy_smem + i) < 0) || ((iy_smem + i) > (texsize.x - 1)))
			continue;

		if (((ix_smem + j) < 0) || ((ix_smem + j) > (texsize.x - 1)))
			continue;

		int index_neigh_smem = (iy_smem + i) * texsize.x + ix_smem + j;

		volatile float4 pos_neighData = smem_pos[index_neigh_smem];
		volatile float4 pos_lastData = smem_last_pos[index_neigh_smem];
		
#else
		if (((iy + i) < 0) || ((iy + i) > (texsize.y - 1)))
			continue;

		if (((ix + j) < 0) || ((ix + j) > (texsize.x - 1)))
			continue;

		int index_neigh = (iy + i) * texsize.x + ix + j;

		volatile float4 pos_neighData = g_pos_in[index_neigh];
		volatile float4 pos_lastData = g_pos_old_in[index_neigh];
#endif
		float3 p2 = make_float3(pos_neighData.x, pos_neighData.y, pos_neighData.z);
        float3 p2_last = make_float3(pos_lastData.x, pos_lastData.y, pos_lastData.z);
		float2 coord_neigh = make_float2(ix + j, iy + i) * step;
		
		float rest_length = length(make_float2(coord.x*inv_cloth_size.x, coord.y*inv_cloth_size.y));
		 
		 
		float3 v2 = (p2- p2_last)/dt;
		float3 deltaP = pos - p2;	
		float3 deltaV = vel - v2;	 
		float dist = length(deltaP);
				
		float   leftTerm = -ks * (dist-rest_length);
		float  rightTerm = kd * (dot(deltaV, deltaP)/dist);		
		float3 springForce = (leftTerm + rightTerm)*normalize(deltaP);
		force += springForce;	
	}

	//mouse spring: params.mouse = (mouse position, index of the dragged particle or -1),
	//params.mouseSpring = (stiffness, damping, force limit)
	if ((float)index == params.mouse[3] && mass != 0) {
		float3 d = pos - make_float3(params.mouse[0], params.mouse[1], params.mouse[2]);
		float len = length(d);
		if (len > 1e-6f) {
			float3 dir = d / len;
			float stretch = fminf(len, params.mouseSpring[2] / params.mouseSpring[0]);
			force += (-params.mouseSpring[0] * stretch + params.mouseSpring[1] * dot(vel, dir)) * dir;
		}
	}

	float3 acc = make_float3(0, 0, 0);
	if(mass!=0)
		acc = force / mass;

	
	// verlet
	float3 tmp = pos; 
	pos = pos * 2 - pos_old + acc * dt * dt;
	pos_old = tmp;

	//collision with the ellipsoid: in its object space it is the unit sphere,
	//so push the point out to the surface there and transform the push back
	float3 x0 = xform(params.invEllipsoid, pos, 1.0f);
	float dist = length(x0);
	if (dist < 1.0f) {
		float3 delta0 = (1.0f - dist) * x0 / dist;
		pos += xform(params.ellipsoid, delta0, 0.0f);
		pos_old = pos;	//zero velocity, otherwise the point keeps popping out
	}

	//ground plane, after integration
	if(pos.y<0)
	   pos.y=0;

#ifdef USE_SMEM
	syncthreads();
#endif
	pos_vbo[index] = make_float4(pos.x, pos.y, pos.z, posData.w);
	g_pos_out[index] = make_float4(pos.x, pos.y, pos.z, posData.w);
	g_pos_old_out[index] = make_float4(pos_old.x, pos_old.y, pos_old.z, posOldData.w);

}

///////////////////////////////////////////////////////////////////////////////
//! Provot strain limiting, one Jacobi pass (same as shaders/strain.fs).
//! Every particle moves towards each structural/shear neighbour whose spring
//! is longer than its rest length, by half the excess (the whole excess if
//! the neighbour is pinned). The corrections are averaged over the stretched
//! springs and scaled by relax, and x_last moves with x, so the velocity
//! does not change.
//! Only the position changes; the previous position is passed through.
///////////////////////////////////////////////////////////////////////////////
__device__ int2 strainNeighbor(int n) {
	const int2 offsets[8] = { {1,0}, {0,-1}, {-1,0}, {0,1},		//structural
							  {1,-1}, {-1,-1}, {-1,1}, {1,1} };	//shear
	return offsets[n];
}

__device__ bool isPinned(int ix, int iy, int2 texsize) {
	return iy == 0 && (ix == 0 || ix == texsize.x - 1);
}

__global__ void strainLimit(float4* pos_vbo, float4* g_pos_in, float4* g_pos_old_in, float4* g_pos_out, float4* g_pos_old_out,
	int2 texsize, float2 inv_cloth_size, float relax)
{
	uint index = blockIdx.x * blockDim.x + threadIdx.x;
	if (index >= (uint)(texsize.x * texsize.y))
		return;

	int ix = index % texsize.x;
	int iy = index / texsize.x;

	float4 posData = g_pos_in[index];
	float3 pos = make_float3(posData.x, posData.y, posData.z);
	float4 oldData = g_pos_old_in[index];

	if (!isPinned(ix, iy, texsize)) {
		float3 correction = make_float3(0, 0, 0);
		int stretched = 0;	//number of stretched springs
		for (int k = 0; k < 8; k++) {	//structural (0-3) and shear (4-7) neighbours
			int2 coord = strainNeighbor(k);
			int nx = ix + coord.x;
			int ny = iy + coord.y;
			if (ny < 0 || ny > texsize.y - 1 || nx < 0 || nx > texsize.x - 1)
				continue;

			float4 p2Data = g_pos_in[ny * texsize.x + nx];
			float3 d = make_float3(p2Data.x, p2Data.y, p2Data.z) - pos;
			float len = length(d);
			float rest_length = length(make_float2(coord.x * inv_cloth_size.x, coord.y * inv_cloth_size.y));
			if (len > rest_length) {
				float share = isPinned(nx, ny, texsize) ? 1.0f : 0.5f;
				correction += share * (len - rest_length) * d / len;
				stretched++;
			}
		}
		if (stretched > 0) {
			//average over the stretched springs, and move x_last with x so that the
			//velocity (x - x_last)/dt does not change (see shaders/strain.fs)
			float3 moved = pos;
			pos += (relax / stretched) * correction;
			if (pos.y < 0)
				pos.y = 0;
			oldData.x += pos.x - moved.x;
			oldData.y += pos.y - moved.y;
			oldData.z += pos.z - moved.z;
		}
	}

	float4 out = make_float4(pos.x, pos.y, pos.z, posData.w);
	pos_vbo[index] = out;
	g_pos_out[index] = out;
	g_pos_old_out[index] = oldData;
}