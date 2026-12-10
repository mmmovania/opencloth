/*
Copyright (c) 2011, Movania Muhammad Mobeen
All rights reserved.

Redistribution and use in source and binary forms, with or without modification,
are permitted provided that the following conditions are met:

Redistributions of source code must retain the above copyright notice, this list
of conditions and the following disclaimer.
Redistributions in binary form must reproduce the above copyright notice, this list
of conditions and the following disclaimer in the documentation and/or other
materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY
EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES
OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT
SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED
TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS;
OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH
DAMAGE.
*/

//A cloth with self-collision, using position based dynamics as in the SIGGRAPH course notes
//"Realtime Physics" http://www.matthiasmueller.info/realtimephysics/coursenotes.pdf using 
//GLUT,GLEW and GLM libraries. This code is intended for beginners so that they may 
//understand what is required to implement position based dynamics based cloth simulation.
//
//This code is under BSD license. If you make some improvements,
//or are using this in your research, do let me know and I would appreciate
//if you acknowledge this in your code or in your publication.
//
//Self-collision: every particle keeps at least 'thickness' (one grid spacing) away from every
//particle that is not its near neighbour on the grid. Candidate pairs are
//found with a spatial hash once per substep and projected like any other
//PBD constraint inside the solver loop.
//
//Limitation: this keeps particles apart but does not know which side of the
//cloth a particle belongs on. If the cloth is pulled through itself (for
//example by dragging a corner violently through it), the constraint holds the
//layers apart in the crossed state and the cloth stays tangled; press space to
//reset. Preventing this needs continuous collision detection (Bridson et al.
//2002); undoing it needs an untangling method (Baraff et al. 2003). See the
//"PBD Self-Collision" page of the wiki.
//
//Controls:
//left click on any empty region to rotate, middle click to zoom 
//left click and drag any point to drag it (the cyan line shows where the mouse
//is pulling it), right click and drag on an empty region to pan.
//r: release the two pinned corners so the cloth falls and folds
//c: toggle self-collision (compare how the cloth passes through itself)
//w: toggle wireframe
//space: reset the cloth
//
//Author: Movania Muhammad Mobeen
//Email : mova0002@e.ntu.edu.sg 
//
//Special thanks to DevO from physics simulation forum for rectification of code and help.
//Details: http://www.bulletphysics.org/Bullet/phpBB3/viewtopic.php?f=6&t=7013&p=24420#p24420


#include <GL/glew.h>
#ifdef _WIN32
#include <GL/wglew.h>
#endif
#include "portable.h"	//timer and the few other Windows functions on Linux and macOS
#include <GL/freeglut.h>
#include <vector>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <algorithm>
#include <glm/glm.hpp>
#include <glm/gtc/matrix_transform.hpp> //for matrices
#include <glm/gtc/type_ptr.hpp>

#pragma comment(lib, "glew32.lib")

using namespace std;
const int width = 1024, height = 1024;

#define EPSILON  0.0000001f

//==== SIMULATION STATE BEGIN ====
int numX = 30, numY=30; //number of quads: finer than the plain PBD demo, so the
						//particles are close enough together to stop each other
const size_t total_points = (numX+1)*(numY+1);
float fullsize = 4.0f;
float halfsize = fullsize/2.0f;

float timeStep = 1.0f/60.0f;
const int SUBSTEPS = 4;		//smaller steps: a particle must not move further than
							//'thickness' in one substep, or it can tunnel through a layer
float global_dampening = 0.98f; //velocity is multiplied by this once per 1/60 s

const size_t solver_iterations = 10; //number of solver iterations per substep

float kBend = 0.5f;
float kStretch = 1.0f;
float kDamp = 0.00125f;
glm::vec3 gravity=glm::vec3(0.0f,-9.81f,0.0f);
float ground_friction = 0.5f;	//fraction of the sideways motion removed on ground contact

//Fabric weight. Real fabric is specified in gsm (grams per square metre): about
//100 for silk or shirting, 150 for a T-shirt, 200 for medium cotton and 300 or
//more for canvas or denim.
const float FABRIC_GSM = 200.0f;
vector<float> M;		//mass of each particle (kg), from FABRIC_GSM in ComputeMasses()

//Lumped masses: every quad of the grid gives a quarter of its mass to each of its
//four corners. An interior particle so carries the mass of one quad, an edge
//particle half of that and a corner particle a quarter, and together they weigh
//exactly as much as the whole cloth (FABRIC_GSM g/m^2 times its area).
void ComputeMasses() {
	const float density = FABRIC_GSM / 1000.0f;					//kg/m^2
	const float quad_mass = density * (fullsize / numX) * (fullsize / numY);	//kg
	M.assign(total_points, 0.0f);
	for (int j = 0; j < numY; j++) {
		for (int i = 0; i < numX; i++) {
			int i0 = j * (numX + 1) + i;		//the quad's four corners
			int i1 = i0 + 1;
			int i2 = i0 + (numX + 1);
			int i3 = i2 + 1;
			M[i0] += 0.25f * quad_mass;
			M[i1] += 0.25f * quad_mass;
			M[i2] += 0.25f * quad_mass;
			M[i3] += 0.25f * quad_mass;
		}
	}
}

struct DistanceConstraint {	int p1, p2;	float rest_length, k; float k_prime; };
struct BendingConstraint {	int p1, p2, p3;	float rest_length,  w,  k; float k_prime;};	//Kelager's triangle bending

vector<DistanceConstraint> d_constraints;
vector<BendingConstraint> b_constraints;

//particle system
vector<glm::vec3> X;		//position
vector<glm::vec3> tmp_X;	//predicted position
vector<glm::vec3> V;		//velocity
vector<glm::vec3> F;
vector<float> W;			//inverse particle mass
vector<glm::vec3> Ri;		//Ri = Xi-Xcm

//self-collision
bool bSelfCollision = true;
float thickness = 0;		//minimum distance between non-neighbouring particles, set in InitCloth
vector<int> cell_start;		//spatial hash: for each table entry, where its particles start in cell_entries
vector<int> cell_entries;	//particle indices sorted by hash table entry
vector<int> last_pair;		//avoids reporting the same pair twice
struct CollisionPair { int p1, p2; };
vector<CollisionPair> collision_pairs;

//dragging: the mouse moves drag_target, and the dragged particle follows it by
//at most half the thickness per substep. Jumping straight to the mouse position
//would let it pass through other layers, and self-collision would then hold the
//cloth in that tangled state.
int selected_index = -1;
glm::vec3 drag_target;

//ellipsoid
glm::mat4 ellipsoid, inverse_ellipsoid;
float fRadius = 1;
glm::vec3 center = glm::vec3(0,0,0); //object space center of ellipsoid
float radius = 1;					 //object space radius of ellipsoid
//==== SIMULATION STATE END ====

DistanceConstraint mouse_constraint;
glm::vec3 mouse_position;


vector<GLushort> indices;
vector<glm::vec3> N;		//vertex normals for shading

int oldX=0, oldY=0;
float rX=15, rY=0;
float tx = 0, ty = 0, tz = -23;
int state =1 ; 
const int GRID_SIZE=10;
bool bWireframe = false;

float currentTime = 0;
double accumulator = timeStep;

GLint viewport[4];
GLdouble MV[16];
GLdouble P[16];

LARGE_INTEGER frequency;        // ticks per second
LARGE_INTEGER t1, t2;           // ticks
double frameTimeQP=0;
float frameTime =0 ;

glm::vec3 Up=glm::vec3(0,1,0), Right, viewDir;
float startTime =0, fps=0;
int totalFrames=0;
char info[MAX_PATH]={0};

int iStacks = 30;
int iSlices = 30;

void StepPhysics(float dt);
void InitCloth();
//==== PHYSICS BEGIN ====
inline int getIndex(int i, int j) {
	return j*(numX+1) + i;
}

void AddDistanceConstraint(int a, int b, float k) {
	DistanceConstraint c;
	c.p1=a;
	c.p2=b;
	c.k =k;
	c.k_prime = 1.0f-pow((1.0f-c.k), 1.0f/solver_iterations);
	if(c.k_prime>1.0)
		c.k_prime = 1.0;
	c.rest_length = glm::length(X[c.p1]-X[c.p2]);
	d_constraints.push_back(c);
}

void AddBendingConstraint(int pa, int pb, int pc, float k) {
	BendingConstraint c;
	c.p1=pa;
	c.p2=pb;
	c.p3=pc;
	c.w = W[pa] + W[pb] + 2*W[pc];
	glm::vec3 center = (X[pa] + X[pb] + X[pc]) / 3.0f;
	c.rest_length = glm::length(X[pc]-center);
	c.k = k;
	c.k_prime = 1.0f-pow((1.0f-c.k), 1.0f/solver_iterations);
	if(c.k_prime>1.0)
		c.k_prime = 1.0;
	b_constraints.push_back(c);
}

//the bending constraints cache the sum of the inverse masses, so update it
//when particles are pinned or released
void UpdateBendingWeights() {
	for(size_t i=0;i<b_constraints.size();i++) {
		BendingConstraint& c = b_constraints[i];
		c.w = W[c.p1] + W[c.p2] + 2*W[c.p3];
	}
}

//(re)creates the cloth: positions, masses, constraints and the ellipsoid
void InitCloth() {
	int u = numX+1;
	int v = numY+1;

	X.resize(total_points);
	tmp_X.resize(total_points);
	V.assign(total_points, glm::vec3(0));
	F.resize(total_points);
	ComputeMasses();
	Ri.resize(total_points);
	d_constraints.clear();
	b_constraints.clear();

	//fill in positions: a vertical sheet hanging above the ellipsoid, held at its
	//two top corners. The small ripple in z makes it buckle into folds instead of
	//staying perfectly flat when it lands.
	size_t count = 0;
	for(int j=0;j<=numY;j++) {
		for(int i=0;i<=numX;i++) {
			float fx = float(i)/(u-1), fy = float(j)/(v-1);
			//X[count++] = glm::vec3( (fx*2-1)* halfsize, 3.0f + fullsize - fy*fullsize, 0.03f*sin(7.0f*fx + 5.0f*fy));
			X[count++] = glm::vec3(((float(i) / (u - 1)) * 2 - 1) * halfsize, fullsize + 1, ((float(j) / (v - 1)) * fullsize));
		}
	}
	tmp_X = X;

	//inverse masses, 2 fixed points
	W.resize(total_points);
	for(size_t i=0;i<total_points;i++)
		W[i] = 1.0f/M[i];
	W[0] = 0.0;
	W[numX] = 0.0;

	//distance constraints: horizontal, vertical and shear
	for (int l1 = 0; l1 < v; l1++)
		for (int l2 = 0; l2 < (u - 1); l2++)
			AddDistanceConstraint((l1 * u) + l2,(l1 * u) + l2 + 1, kStretch);
	for (int l1 = 0; l1 < u; l1++)
		for (int l2 = 0; l2 < (v - 1); l2++)
			AddDistanceConstraint((l2 * u) + l1,((l2 + 1) * u) + l1, kStretch);
	for (int l1 = 0; l1 < (v - 1); l1++)
		for (int l2 = 0; l2 < (u - 1); l2++) {
			AddDistanceConstraint((l1 * u) + l2,((l1 + 1) * u) + l2 + 1, kStretch);
			AddDistanceConstraint(((l1 + 1) * u) + l2,(l1 * u) + l2 + 1, kStretch);
		}

	//bending constraints along both grid directions
	for(int i=0;i<=numX;i++)
		for(int j=0;j<numY-1 ;j++)
			AddBendingConstraint(getIndex(i,j), getIndex(i,(j+2)), getIndex(i,j+1), kBend);
	for(int i=0;i<numX-1;i++)
		for(int j=0;j<=numY;j++)
			AddBendingConstraint(getIndex(i,j), getIndex(i+2,j), getIndex(i+1,j), kBend);

	//self-collision: a particle crossing a quad passes its centre at 0.707 grid
	//spacings from the corners. A thickness of one spacing leaves a clear margin
	//above that, so a particle cannot be squeezed through the gap even when the
	//cloth is pulled hard (with 0.75 spacings, fast dragging tangled the cloth)
	float spacing = fullsize / numX;
	thickness = spacing;
	cell_start.assign(2*total_points + 1, 0);
	cell_entries.assign(total_points, 0);
	last_pair.assign(total_points, -1);
	collision_pairs.clear();

	//create a basic ellipsoid object
	ellipsoid = glm::translate(glm::mat4(1),glm::vec3(0,2,0));
	ellipsoid = glm::rotate(ellipsoid, 45.0f ,glm::vec3(1,0,0));
	ellipsoid = glm::scale(ellipsoid, glm::vec3(fRadius,fRadius,fRadius/2));
	inverse_ellipsoid = glm::inverse(ellipsoid);
}

//let the cloth fall: give the two pinned corners a normal mass
void ReleaseCorners() {
	W[0] = 1.0f/M[0];
	W[numX] = 1.0f/M[numX];
	UpdateBendingWeights();
}

void ComputeForces( ) {
	for(size_t i=0;i<total_points;i++) {
		F[i] = glm::vec3(0);
		if(W[i]>0)
			F[i] += gravity;	//F is used as an acceleration here
	}
}

void IntegrateExplicitWithDamping(float deltaTime) {
	size_t i=0;
	//global_dampening is per 1/60 s; spread it over the substeps
	const float damping = pow(global_dampening, deltaTime/timeStep);

	glm::vec3 Xcm = glm::vec3(0);
	glm::vec3 Vcm = glm::vec3(0);
	float sumM = 0;
	for(i=0;i<total_points;i++) {
		V[i] *= damping;
		V[i] = V[i] + F[i]*deltaTime;

		//centre of mass position and velocity for the damping below
		Xcm += (X[i]*M[i]);
		Vcm += (V[i]*M[i]);
		sumM += M[i];
	}
	Xcm /= sumM;
	Vcm /= sumM;

	glm::mat3 I = glm::mat3(0);
	glm::vec3 L = glm::vec3(0);
	glm::vec3 w = glm::vec3(0);//angular velocity

	for(i=0;i<total_points;i++) {
		Ri[i] = (X[i] - Xcm);
		L += glm::cross(Ri[i],M[i]*V[i]);
		glm::mat3 tmp = glm::mat3(0,-Ri[i].z,  Ri[i].y,
							 Ri[i].z,       0,-Ri[i].x,
							 -Ri[i].y,Ri[i].x,        0);
		I +=(tmp*glm::transpose(tmp))*M[i];
	}
	w = glm::inverse(I)*L;

	//damp the velocities towards a rigid body motion
	for(i=0;i<total_points;i++) {
		glm::vec3 delVi = Vcm + glm::cross(w,Ri[i])-V[i];
		V[i] += kDamp*delVi;
	}

	//predicted positions
	for(i=0;i<total_points;i++) {
		if(W[i] <= 0.0)
			tmp_X[i] = X[i]; //fixed points
		else
			tmp_X[i] = X[i] + (V[i]*deltaTime);
	}
}

void Integrate(float deltaTime) {
	float inv_dt = 1.0f/deltaTime;
	for(size_t i=0;i<total_points;i++) {
		V[i] = (tmp_X[i] - X[i])*inv_dt;
		X[i] = tmp_X[i];
	}
}

void UpdateDistanceConstraint(int i) {
	DistanceConstraint c = d_constraints[i];
	glm::vec3 dir = tmp_X[c.p1] - tmp_X[c.p2];
	float len = glm::length(dir);
	if(len <= EPSILON)
		return;
	float w1 = W[c.p1];
	float w2 = W[c.p2];
	float invMass = w1+ w2;
	if(invMass <= EPSILON)
		return;
	glm::vec3 dP = (1.0f/invMass) * (len-c.rest_length ) * (dir/len)* c.k_prime;
	if(w1 > 0.0)
		tmp_X[c.p1] -= dP*w1;
	if(w2 > 0.0)
		tmp_X[c.p2] += dP*w2;
}

void UpdateBendingConstraint(int index) {
	//triangle bending constraint (Kelager et al., "A Triangle Bending Constraint
	//Model for Position-Based Dynamics")
	BendingConstraint c = b_constraints[index];
	glm::vec3 center = (tmp_X[c.p1] + tmp_X[c.p2] + tmp_X[c.p3]) / 3.0f;
	glm::vec3 dir_center = tmp_X[c.p3]-center;
	float dist_center = glm::length(dir_center);
	if (dist_center < EPSILON || c.w <= EPSILON) return;

	float diff = 1.0f - (c.rest_length / dist_center);
	glm::vec3 dir_force = dir_center * diff;
	glm::vec3 fa = c.k_prime * ((2.0f*W[c.p1])/c.w) * dir_force;
	glm::vec3 fb = c.k_prime * ((2.0f*W[c.p2])/c.w) * dir_force;
	glm::vec3 fc = -c.k_prime * ((4.0f*W[c.p3])/c.w) * dir_force;
	if(W[c.p1] > 0.0) tmp_X[c.p1] += fa;
	if(W[c.p2] > 0.0) tmp_X[c.p2] += fb;
	if(W[c.p3] > 0.0) tmp_X[c.p3] += fc;
}

//---------------------------------------------------------------------------
// Self-collision
//---------------------------------------------------------------------------
//Spatial hash (as in Teschner et al., "Optimized Spatial Hashing for Collision
//Detection of Deformable Objects"): space is divided into cubic cells and every
//cell is mapped to an entry of a table with 2*total_points entries. Particles
//are sorted by table entry, so all particles of a cell can be found quickly.
inline int HashCell(int xi, int yi, int zi) {
	unsigned int h = ((unsigned int)xi * 92837111u) ^ ((unsigned int)yi * 689287499u) ^ ((unsigned int)zi * 283923481u);
	return (int)(h % (unsigned int)(cell_start.size() - 1));
}

inline int CellCoord(float x, float cell) {
	return (int)floor(x / cell);
}

//particles that are this close on the grid are kept apart by the distance and
//bending constraints, and touch each other already in the rest pose
inline bool AreGridNeighbours(int a, int b) {
	int ax = a % (numX+1), ay = a / (numX+1);
	int bx = b % (numX+1), by = b / (numX+1);
	return abs(ax-bx) <= 2 && abs(ay-by) <= 2;
}

//Collects the pairs of particles that are closer than 1.5*thickness in the
//predicted positions. Done once per substep; the solver then keeps these
//pairs at least 'thickness' apart in every iteration.
void FindCollisionPairs() {
	const float cell = 1.5f * thickness;	//search radius = cell size, so the 3x3x3 neighbour cells suffice
	const int tableSize = (int)cell_start.size() - 1;
	size_t i;

	//count the particles per table entry
	fill(cell_start.begin(), cell_start.end(), 0);
	for(i=0;i<total_points;i++) {
		int h = HashCell(CellCoord(tmp_X[i].x,cell), CellCoord(tmp_X[i].y,cell), CellCoord(tmp_X[i].z,cell));
		cell_start[h]++;
	}
	//running sum: cell_start[h] becomes the end of entry h
	int sum = 0;
	for(int h=0;h<tableSize;h++) {
		sum += cell_start[h];
		cell_start[h] = sum;
	}
	cell_start[tableSize] = sum;
	//fill in the particles; afterwards entry h holds cell_entries[cell_start[h] .. cell_start[h+1]-1]
	for(i=0;i<total_points;i++) {
		int h = HashCell(CellCoord(tmp_X[i].x,cell), CellCoord(tmp_X[i].y,cell), CellCoord(tmp_X[i].z,cell));
		cell_start[h]--;
		cell_entries[cell_start[h]] = (int)i;
	}

	//look for close particles in the 27 surrounding cells
	collision_pairs.clear();
	fill(last_pair.begin(), last_pair.end(), -1);
	const float r2 = cell*cell;
	for(i=0;i<total_points;i++) {
		int ix = CellCoord(tmp_X[i].x,cell);
		int iy = CellCoord(tmp_X[i].y,cell);
		int iz = CellCoord(tmp_X[i].z,cell);
		for(int dz=-1;dz<=1;dz++)
		for(int dy=-1;dy<=1;dy++)
		for(int dx=-1;dx<=1;dx++) {
			int h = HashCell(ix+dx, iy+dy, iz+dz);
			for(int k=cell_start[h]; k<cell_start[h+1]; k++) {
				int j = cell_entries[k];
				if(j <= (int)i || last_pair[j] == (int)i)
					continue;	//each pair once (two cells can share a table entry)
				last_pair[j] = (int)i;
				if(AreGridNeighbours((int)i, j) || (W[i] == 0 && W[j] == 0))
					continue;
				glm::vec3 d = tmp_X[i] - tmp_X[j];
				if(glm::dot(d,d) < r2) {
					CollisionPair p = { (int)i, j };
					collision_pairs.push_back(p);
				}
			}
		}
	}
}

//pushes every close pair apart to 'thickness', weighted by the inverse masses.
//Note: the push is along the line between the two particles, whichever side of
//the cloth they are on, so layers that have already crossed are held crossed.
void SolveSelfCollisions() {
	const float t2 = thickness*thickness;
	for(size_t k=0;k<collision_pairs.size();k++) {
		int a = collision_pairs[k].p1;
		int b = collision_pairs[k].p2;
		glm::vec3 d = tmp_X[a] - tmp_X[b];
		float len2 = glm::dot(d,d);
		if(len2 >= t2 || len2 < EPSILON)
			continue;
		float w = W[a] + W[b];
		if(w <= EPSILON)
			continue;
		float len = sqrt(len2);
		glm::vec3 corr = ((thickness - len) / (len * w)) * d;
		tmp_X[a] += W[a] * corr;
		tmp_X[b] -= W[b] * corr;
	}
}

//---------------------------------------------------------------------------
//collision with the ground, with friction: a particle touching the ground keeps
//only part of its sideways motion, so the cloth piles up instead of sliding flat
void GroundCollision() {
	for(size_t i=0;i<total_points;i++) {
		if(tmp_X[i].y<0) {
			tmp_X[i].y=0;
			tmp_X[i].x = X[i].x + (tmp_X[i].x - X[i].x)*(1.0f - ground_friction);
			tmp_X[i].z = X[i].z + (tmp_X[i].z - X[i].z)*(1.0f - ground_friction);
		}
	}
}

void EllipsoidCollision() {
	for(size_t i=0;i<total_points;i++) {
		glm::vec4 X_0 = (inverse_ellipsoid*glm::vec4(tmp_X[i],1));
		glm::vec3 delta0 = glm::vec3(X_0.x, X_0.y, X_0.z) - center;
		float distance = glm::length(delta0);
		if (distance < 1.0f) {
			delta0 = (radius - distance) * delta0 / distance;
			// Transform the delta back to original space
			glm::vec3 delta = glm::vec3(ellipsoid * glm::vec4(delta0, 0.0f));
			tmp_X[i] +=  delta ;
		}
	}
}

void UpdateInternalConstraints(float deltaTime) {
	for (size_t si=0;si<solver_iterations;++si) {
		for(size_t i=0;i<d_constraints.size();i++)
			UpdateDistanceConstraint((int)i);
		for(size_t i=0;i<b_constraints.size();i++)
			UpdateBendingConstraint((int)i);
		if(bSelfCollision)
			SolveSelfCollisions();
		GroundCollision();
	}
}

//moves the dragged particle towards drag_target, limited so that it cannot
//jump through the cloth in one substep
void MoveDraggedParticle() {
	if(selected_index == -1)
		return;
	glm::vec3 d = drag_target - X[selected_index];
	float len = glm::length(d);
	float max_move = 0.25f * thickness;	//about 8 m/s
	if(len > max_move)
		d *= max_move / len;
	X[selected_index] += d;
	V[selected_index] = glm::vec3(0);
}

void StepPhysics(float dt ) {
	float h = dt / SUBSTEPS;
	for(int s=0;s<SUBSTEPS;s++) {
		MoveDraggedParticle();
		ComputeForces();
		IntegrateExplicitWithDamping(h);

		if(bSelfCollision)
			FindCollisionPairs();
		else
			collision_pairs.clear();

		UpdateInternalConstraints(h);
		EllipsoidCollision();

		Integrate(h);
	}
}
//==== PHYSICS END ====

//---------------------------------------------------------------------------
// Interaction and rendering
//---------------------------------------------------------------------------
float selected_W = 0;	//inverse mass of the dragged particle, restored on release
float winZ = 0;

void OnMouseDown(int button, int s, int x, int y)
{
	if (s == GLUT_DOWN)
	{
		oldX = x;
		oldY = y;
		int window_y = (height - y);
		int window_x = x ;
		 
		glReadPixels( x, height-y, 1, 1, GL_DEPTH_COMPONENT, GL_FLOAT, &winZ );
		if(winZ==1)
			winZ=0;
		double objX=0, objY=0, objZ=0;
		gluUnProject(window_x,window_y, winZ,  MV,  P, viewport, &objX, &objY, &objZ);
		glm::vec3 pt(objX,objY, objZ);
		for(size_t i=0;i<total_points;i++) {
			if( glm::distance(X[i],pt)<0.1) {
				selected_index = (int)i;

				//every particle, the pinned corners too, follows drag_target
				mouse_constraint.p1 = (int)i;
				mouse_constraint.p2 = -1;
				mouse_position = X[i];

				//hold the particle while it is dragged: with zero inverse mass the
				//solver moves its neighbours instead of pulling it back
				selected_W = W[i];
				W[i] = 0;
				drag_target = X[i];
				UpdateBendingWeights();
				printf("Intersected at %d\n",(int)i);
				break;
			}
		}
	}

	if (button == GLUT_MIDDLE_BUTTON)
		state = 0;
	else if (button == GLUT_RIGHT_BUTTON)
		state = 2;
	else
		state = 1;

	if(s==GLUT_UP) {
		mouse_constraint.p1 = -1;
		if(selected_index != -1) {
			W[selected_index] = selected_W;
			UpdateBendingWeights();
		}
		selected_index= -1;
		glutSetCursor(GLUT_CURSOR_INHERIT);
	}
}

void OnMouseMove(int x, int y)
{
	if(selected_index == -1) {
		if (state == 0)
			tz *= (1 + (y - oldY) / 60.0f);
		else if (state == 2) {
			tx -= (x - oldX) / 50.0f;
			ty += (y - oldY) / 50.0f;
		}
		else
		{
			rY += (x - oldX) / 5.0f;
			rX += (y - oldY) / 5.0f;
		}
	}
	else {
		//the mouse moves in the plane at the depth of the picked point
		double objX = 0, objY = 0, objZ = 0;
		int window_y = (viewport[3] - y);
		gluUnProject(x, window_y, winZ, MV, P, viewport, &objX, &objY, &objZ);
		mouse_position = glm::vec3((float)objX, (float)objY, (float)objZ);
		if (mouse_position.y < 0)
			mouse_position.y = 0;	//do not pull the cloth into the floor

		//StepPhysics moves the particle towards the target, at a limited speed
		drag_target = mouse_position;
	}
	oldX = x;
	oldY = y;

	glutPostRedisplay();
}

void OnKey(unsigned char key, int, int) {
	switch(key) {
		case 'r': case 'R':
			ReleaseCorners();
			printf("Corners released\n");
			break;
		case 'c': case 'C':
			bSelfCollision = !bSelfCollision;
			printf("Self-collision %s\n", bSelfCollision ? "on" : "off");
			break;
		case 'w': case 'W':
			bWireframe = !bWireframe;
			break;
		case ' ':
			selected_index = -1;
			mouse_constraint.p1 = -1;
			InitCloth();
			printf("Cloth reset\n");
			break;
	}
	glutPostRedisplay();
}

void DrawGrid()
{
	glBegin(GL_LINES);
	glColor3f(0.5f, 0.5f, 0.5f);
	for(int i=-GRID_SIZE;i<=GRID_SIZE;i++)
	{
		glVertex3f((float)i,0,(float)-GRID_SIZE);
		glVertex3f((float)i,0,(float)GRID_SIZE);

		glVertex3f((float)-GRID_SIZE,0,(float)i);
		glVertex3f((float)GRID_SIZE,0,(float)i);
	}
	glEnd();
}

//averaged vertex normals, for shading the cloth
void ComputeNormals() {
	N.assign(total_points, glm::vec3(0));
	for(size_t i=0;i<indices.size();i+=3) {
		glm::vec3 p1 = X[indices[i]];
		glm::vec3 p2 = X[indices[i+1]];
		glm::vec3 p3 = X[indices[i+2]];
		glm::vec3 n = glm::cross(p2-p1, p3-p1);	//area weighted
		N[indices[i]] += n;
		N[indices[i+1]] += n;
		N[indices[i+2]] += n;
	}
	for(size_t i=0;i<total_points;i++) {
		float len = glm::length(N[i]);
		if(len > EPSILON)
			N[i] /= len;
	}
}

void InitGL() {

	mouse_constraint.p1 = -1;
	mouse_constraint.k = 0.5f;
	mouse_constraint.k_prime = 1.0f - pow((1.0f - mouse_constraint.k), 1.0f / solver_iterations);  //1.0f-pow((1.0f-c.k), 1.0f/ns);

	if (mouse_constraint.k_prime > 1.0)
		mouse_constraint.k_prime = 1.0;

	mouse_constraint.rest_length = 0.001f;

	startTime = (float)glutGet(GLUT_ELAPSED_TIME);
	currentTime = startTime;

	// get ticks per second
	QueryPerformanceFrequency(&frequency);

	// start timer
	QueryPerformanceCounter(&t1);

	glEnable(GL_DEPTH_TEST);

	InitCloth();

	//fill in indices
	indices.resize( numX*numY*2*3);
	GLushort* id=&indices[0];
	for (int i = 0; i < numY; i++) {
		for (int j = 0; j < numX; j++) {
			int i0 = i * (numX+1) + j;
			int i1 = i0 + 1;
			int i2 = i0 + (numX+1);
			int i3 = i2 + 1;
			if ((j+i)%2) {
				*id++ = i0; *id++ = i2; *id++ = i1;
				*id++ = i1; *id++ = i2; *id++ = i3;
			} else {
				*id++ = i0; *id++ = i2; *id++ = i3;
				*id++ = i0; *id++ = i3; *id++ = i1;
			}
		}
	}

	//lighting: two-sided with a different colour on each side, so the folds and
	//the layers lying on top of each other are easy to tell apart
	GLfloat front[] = {0.85f, 0.85f, 0.95f, 1.0f};
	GLfloat back[]  = {0.95f, 0.55f, 0.25f, 1.0f};
	GLfloat ambient[] = {0.25f, 0.25f, 0.25f, 1.0f};
	glLightModeli(GL_LIGHT_MODEL_TWO_SIDE, GL_TRUE);
	glLightModelfv(GL_LIGHT_MODEL_AMBIENT, ambient);
	glMaterialfv(GL_FRONT, GL_AMBIENT_AND_DIFFUSE, front);
	glMaterialfv(GL_BACK, GL_AMBIENT_AND_DIFFUSE, back);
	glEnable(GL_LIGHT0);

	glPointSize(5);

	DisableVSync();
}

void OnReshape(int nw, int nh) {
	glViewport(0,0,nw, nh);
	glMatrixMode(GL_PROJECTION);
	glLoadIdentity();
	gluPerspective(60, (GLfloat)nw / (GLfloat)nh, 1.f, 100.0f);

	glGetIntegerv(GL_VIEWPORT, viewport);
	glGetDoublev(GL_PROJECTION_MATRIX, P);

	glMatrixMode(GL_MODELVIEW);
}

void OnRender() {
	size_t i=0;
	float newTime = (float) glutGet(GLUT_ELAPSED_TIME);
	frameTime = newTime-currentTime;
	currentTime = newTime;

	//Using high res. counter
	QueryPerformanceCounter(&t2);
	// compute and print the elapsed time in millisec
	frameTimeQP = (t2.QuadPart - t1.QuadPart) * 1000.0 / frequency.QuadPart;
	t1=t2;
	accumulator += frameTimeQP / 1000.0f;	//frameTimeQP is in milliseconds, timeStep in seconds
	if (accumulator > 5 * timeStep)			//after a very slow frame, skip ahead instead of
		accumulator = 5 * timeStep;			//trying to catch up with many steps at once

	++totalFrames;
	if((newTime-startTime)>1000)
	{
		float elapsedTime = (newTime-startTime);
		fps = (totalFrames/ elapsedTime)*1000 ;
		startTime = newTime;
		totalFrames=0;
	}

	sprintf_s(info, "FPS: %3.2f, Frame time (QP): %3.3f msecs, Self-collision: %s (c), contacts: %d",
			  fps, frameTimeQP, bSelfCollision ? "on" : "off", (int)collision_pairs.size());
	glutSetWindowTitle(info);

	glClear(GL_COLOR_BUFFER_BIT| GL_DEPTH_BUFFER_BIT);
	glLoadIdentity();

	//headlight: a directional light along the view direction, set before the view transform
	GLfloat light_dir[] = {0.0f, 0.0f, 1.0f, 0.0f};
	glLightfv(GL_LIGHT0, GL_POSITION, light_dir);

	//set viewing transformation
	glTranslatef(tx, ty, tz);
	glRotatef(rX,1,0,0);
	glRotatef(rY,0,1,0);

	glGetDoublev(GL_MODELVIEW_MATRIX, MV);
	viewDir.x = (float)-MV[2];
	viewDir.y = (float)-MV[6];
	viewDir.z = (float)-MV[10];
	Right.x = (float)MV[0];
	Right.y = (float)MV[4];
	Right.z = (float)MV[8];
	Up.x = (float)MV[1];
	Up.y = (float)MV[5];
	Up.z = (float)MV[9];

	//draw grid
	DrawGrid();

	//draw ellipsoid
	glColor3f(0,1,0);
	glPushMatrix();
		glMultMatrixf(glm::value_ptr(ellipsoid));
			glutWireSphere(fRadius, iSlices, iStacks);
	glPopMatrix();

	//draw the cloth
	if(bWireframe) {
		glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);
		glColor3f(1,1,1);
	} else {
		glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
		glEnable(GL_LIGHTING);
		ComputeNormals();
	}
	glBegin(GL_TRIANGLES);
	for(i=0;i<indices.size();i++) {
		glm::vec3 p = X[indices[i]];
		if(!bWireframe) {
			glm::vec3 n = N[indices[i]];
			glNormal3f(n.x, n.y, n.z);
		}
		glVertex3f(p.x,p.y,p.z);
	}
	glEnd();
	glDisable(GL_LIGHTING);
	glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);

	//draw the dragged point
	if(selected_index != -1) {
		glm::vec3 p = X[selected_index];
		
		glBegin(GL_POINTS);
			glColor3f(1, 0, 0);
			glVertex3f(p.x,p.y,p.z);
		glEnd();
	}

	//draw mouse line
	if (mouse_constraint.p1 != -1) {
		glBegin(GL_LINES);
		glColor3f(0, 1, 1);
			glVertex3fv(&X[mouse_constraint.p1].x);
			glVertex3f(mouse_position.x, mouse_position.y, mouse_position.z);
		glEnd();
	}

	glutSwapBuffers();
}

void OnShutdown() {
	d_constraints.clear();
	b_constraints.clear();
	indices.clear();
	X.clear();
	F.clear();
	V.clear();
	W.clear();
	tmp_X.clear();
	Ri.clear();
	N.clear();
	collision_pairs.clear();
}

void OnIdle() {
	//Fixed time stepping + rendering at different fps
	while ( accumulator >= timeStep )
	{
		StepPhysics(timeStep );
		accumulator -= timeStep;
	}

	glutPostRedisplay();
}

int main(int argc, char** argv) {

	glutInit(&argc, argv);
	glutInitDisplayMode(GLUT_DOUBLE | GLUT_RGBA | GLUT_DEPTH);
	glutInitWindowSize(width, height);
	glutCreateWindow("GLUT Cloth Demo [Position based Dynamics with self-collision]");

	glutDisplayFunc(OnRender);
	glutReshapeFunc(OnReshape);
	glutIdleFunc(OnIdle);

	glutMouseFunc(OnMouseDown);
	glutMotionFunc(OnMouseMove);
	glutKeyboardFunc(OnKey);

	glutCloseFunc(OnShutdown);

	glewInit();
	InitGL();

	glutMainLoop();
}
