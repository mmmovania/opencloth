// Last modified: 15 December 2026
//#define USE_SMEM
#define BLOCKSIZE (128 + 2) * (128 + 2)

//transforms p (w = 1 for a point, 0 for a direction) by a column major 4x4 matrix
float3 xform(float16 m, float3 p, float w) {
	return (float3)(m.s0*p.x + m.s4*p.y + m.s8*p.z + m.sc*w,
					m.s1*p.x + m.s5*p.y + m.s9*p.z + m.sd*w,
					m.s2*p.x + m.s6*p.y + m.sa*p.z + m.se*w);
}

//the spring constants and gravity are kernel arguments set from main.cpp,
//so the OpenCL path uses exactly the same values as the other modes
typedef struct { float ksStruct, kdStruct, ksShear, kdShear, ksBend, kdBend; } Springs;

int2 getNextNeighbor(int n, const Springs* p, float* ks, float* kd) { 
    //structural springs (adjacent neighbors)
    //        o
    //        |
    //     o--m--o
    //        |
    //        o
    if(n<4) {
       *ks = p->ksStruct;
       *kd = p->kdStruct;
    }
	if (n == 0)	return (int2)( 1,  0);
	if (n == 1)	return (int2)( 0, -1);
	if (n == 2)	return (int2)(-1,  0);
	if (n == 3)	return (int2)( 0,  1);
	
	//shear springs (diagonal neighbors)
	//     o  o  o
	//      \   /
	//     o  m  o
	//      /   \
	//     o  o  o
	if(n<8) {
       *ks = p->ksShear;
       *kd = p->kdShear;
    }
	if (n == 4) return (int2)( 1,  -1);
	if (n == 5) return (int2)( -1, -1);	
	if (n == 6) return (int2)(-1,  1);
	if (n == 7) return (int2)( 1,  1);
	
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
      *ks = p->ksBend;
      *kd = p->kdBend;
    }
	if (n == 8)	return (int2)( 2, 0);
	if (n == 9) return (int2)( 0, -2);
	if (n ==10) return (int2)(-2, 0);
	if (n ==11) return (int2)( 0, 2);
	return (int2)(0, 0);	//not reached (n < 12)
}

///////////////////////////////////////////////////////////////////////////////
//! kernel for cloth simulating via verlet integration
//! @param g_odata  memory to process (in and out)
///////////////////////////////////////////////////////////////////////////////
__kernel void verlet(__global float4 * pos_vbo, 
					 __global float4 * g_pos_in, 
					 __global float4 * g_pos_old_in,
					 __global float4 * g_pos_out, 
					 __global float4 * g_pos_old_out, 
					 int texsizeX, 
					 int texsizeY, 
					 float stepX,  
					 float stepY,
					 float damp, 
					 float mass, 
					 float dt, 
					 float inv_cloth_sizeX,
					 float inv_cloth_sizeY,
					 float ksStruct, float kdStruct,
					 float ksShear,  float kdShear,
					 float ksBend,   float kdBend,
					 float gx, float gy, float gz,
					 float16 ellipsoid,
					 float16 inv_ellipsoid,
					 float4 mouse,
					 float4 mouse_spring)
{
	Springs springs = { ksStruct, kdStruct, ksShear, kdShear, ksBend, kdBend };
	float3 gravity = (float3)(gx, gy, gz);
	int2   texsize = (int2)(texsizeX, texsizeY);
	int index = get_global_id(0);
	//the global size is rounded up to a multiple of the work-group size,
	//so the extra work-items must not read or write past the end of the buffers
	if (index >= texsizeX * texsizeY)
		return;
	int ix = index % texsize.x; 
	int iy = index / texsize.x; 

    float ks=0, kd=0;

	float4 pos = g_pos_in[index];    // ensure coalesced read
    float4 pos_old= g_pos_old_in[index];
	float3 vel = (pos.xyz - pos_old.xyz) / dt;
	 
	float2 step = (float2)(stepX, stepY);
	float2 inv_cloth_size = (float2)(inv_cloth_sizeX, inv_cloth_sizeY);
	
	//lumped mass: 'mass' is that of an interior particle; particles on an edge
	//carry half of it and the corners a quarter
	if (ix == 0 || ix == texsize.x - 1)
		mass *= 0.5f;
	if (iy == 0 || iy == texsize.y - 1)
		mass *= 0.5f;
	float3 force = (gravity + vel*damp)*mass;	//damp: air drag per kg
	  
	if (index==0 || index== (texsize.x - 1))
		 mass = 0.0;
	
	for (int k = 0; k < 12; k++)
	{
		int2 coord = getNextNeighbor(k, &springs, &ks, &kd);//nextNeigh(k);
		int j = coord.x;
		int i = coord.y;

		if (((iy + i) < 0) || ((iy + i) > (texsize.y - 1)))
			continue;

		if (((ix + j) < 0) || ((ix + j) > (texsize.x - 1)))
			continue;

		int index_neigh = (iy + i) * texsize.x + ix + j;

		float4 pos_neighData = g_pos_in[index_neigh];
		float4 pos_lastData = g_pos_old_in[index_neigh];

		float3 p2 = pos_neighData.xyz;
        float3 p2_last = pos_lastData.xyz;
		float2 coord_neigh = (float2)(ix + j, iy + i) * step;
		
		float rest_length = length((float2)(coord.x*inv_cloth_size.x, coord.y*inv_cloth_size.y));
		 
		 
		float3 v2 = (p2.xyz - p2_last.xyz)/dt;
		float3 deltaP = pos.xyz - p2.xyz;	
		float3 deltaV = vel.xyz - v2.xyz;	 
		float dist = length(deltaP);
				
		float   leftTerm = -ks * (dist-rest_length);
		float  rightTerm = kd * (dot(deltaV, deltaP)/dist);		
		float3 springForce = (leftTerm + rightTerm)*normalize(deltaP);
		force += springForce;	
	}

	//mouse spring: mouse = (mouse position, index of the dragged particle or -1),
	//mouse_spring = (stiffness, damping, force limit)
	if ((float)index == mouse.w && mass != 0) {
		float3 d = pos.xyz - mouse.xyz;
		float len = length(d);
		if (len > 1e-6f) {
			float3 dir = d / len;
			float stretch = fmin(len, mouse_spring.z / mouse_spring.x);
			force += (-mouse_spring.x * stretch + mouse_spring.y * dot(vel, dir)) * dir;
		}
	}

	float3 acc = (float3)(0, 0, 0);
	if(mass!=0)
		acc = force / mass;

	
	// verlet (xyz only: acc is a float3, and w is carried through unchanged)
	float4 tmp = pos; 
	pos.xyz = pos.xyz * 2.0f - pos_old.xyz + acc * dt * dt;
	pos_old = tmp;
	
	//collision with the ellipsoid: in its object space it is the unit sphere,
	//so push the point out to the surface there and transform the push back
	float3 x0 = xform(inv_ellipsoid, pos.xyz, 1.0f);
	float dist = length(x0);
	if (dist < 1.0f) {
		pos.xyz += xform(ellipsoid, (1.0f - dist) * x0 / dist, 0.0f);
		pos_old.xyz = pos.xyz;	//zero velocity, otherwise the point keeps popping out
	}

	//ground plane, after integration
	if(pos.y<0)
	   pos.y=0;
 

	pos_vbo[index] = pos;
	g_pos_out[index] = pos;
	g_pos_old_out[index] = pos_old;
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
int2 strainNeighbor(int n) {
	if (n == 0) return (int2)( 1,  0);	//structural
	if (n == 1) return (int2)( 0, -1);
	if (n == 2) return (int2)(-1,  0);
	if (n == 3) return (int2)( 0,  1);
	if (n == 4) return (int2)( 1, -1);	//shear
	if (n == 5) return (int2)(-1, -1);
	if (n == 6) return (int2)(-1,  1);
	return (int2)( 1,  1);
}

bool isPinned(int ix, int iy, int texsizeX) {
	return iy == 0 && (ix == 0 || ix == texsizeX - 1);
}

__kernel void strainLimit(__global float4 * pos_vbo,
						  __global float4 * g_pos_in,
						  __global float4 * g_pos_old_in,
						  __global float4 * g_pos_out,
						  __global float4 * g_pos_old_out,
						  int texsizeX,
						  int texsizeY,
						  float inv_cloth_sizeX,
						  float inv_cloth_sizeY,
						  float relax)
{
	int index = get_global_id(0);
	if (index >= texsizeX * texsizeY)
		return;
	int ix = index % texsizeX;
	int iy = index / texsizeX;

	float4 pos = g_pos_in[index];
	float4 old = g_pos_old_in[index];

	if (!isPinned(ix, iy, texsizeX)) {
		float3 correction = (float3)(0.0f, 0.0f, 0.0f);
		int stretched = 0;	//number of stretched springs
		for (int k = 0; k < 8; k++) {
			int2 coord = strainNeighbor(k);
			int nx = ix + coord.x;
			int ny = iy + coord.y;
			if (ny < 0 || ny > texsizeY - 1 || nx < 0 || nx > texsizeX - 1)
				continue;

			float3 d = g_pos_in[ny * texsizeX + nx].xyz - pos.xyz;
			float len = length(d);
			float rest_length = length((float2)(coord.x * inv_cloth_sizeX, coord.y * inv_cloth_sizeY));
			if (len > rest_length) {
				float share = isPinned(nx, ny, texsizeX) ? 1.0f : 0.5f;
				correction += share * (len - rest_length) * d / len;
				stretched++;
			}
		}
		if (stretched > 0) {
			//average over the stretched springs, and move x_last with x so that the
			//velocity (x - x_last)/dt does not change (see shaders/strain.fs)
			float3 moved = pos.xyz;
			pos.xyz += (relax / stretched) * correction;
			if (pos.y < 0.0f)
				pos.y = 0.0f;
			old.xyz += pos.xyz - moved;
		}
	}

	pos_vbo[index] = pos;
	g_pos_out[index] = pos;
	g_pos_old_out[index] = old;
}