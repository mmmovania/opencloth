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

//A cloth with self-collision based on continuous collision detection (CCD), using
//position based dynamics as in the SIGGRAPH course notes "Realtime Physics"
//http://www.matthiasmueller.info/realtimephysics/coursenotes.pdf, and the GLUT,
//GLEW and GLM libraries.
//
//Unlike OpenCloth_PBD_SelfCollision, which only keeps particles apart, this demo
//tests the moving triangles and edges themselves. In every substep each particle
//moves in a straight line from X (start) to tmp_X (end). For every vertex and
//nearby triangle, and every pair of nearby edges, we solve for the times at which
//the four points become coplanar, and check whether they actually touch then
//(Bridson, Fedkiw and Anderson, "Robust Treatment of Collisions, Contact and
//Friction for Cloth Animation", SIGGRAPH 2002). Collisions are resolved by moving
//the end positions apart along the contact normal, back to the side they started
//on. Whatever is still colliding after a few passes is frozen at its start
//position, which is collision free. So as long as the cloth starts without
//intersections, it can never pass through itself, however hard it is dragged.
//
//To keep this fast, the candidate pairs are found once per frame with a spatial
//hash and reused in the substeps, and the particle speed is limited to one grid
//spacing per substep. Frozen particles lose their motion for that substep, so a
//very violent drag can make the cloth look briefly stuck instead of passing
//through itself.
//
//Controls:
//left click on any empty region to rotate, middle click to zoom
//left click and drag any point to drag it (the cyan line shows where the mouse
//is pulling it), right click and drag on an empty region to pan.
//1: hanging cloth scene (r releases the two pinned corners)
//2: ribbon around a cylinder: a cylinder hangs in a loop of ribbon whose two
//   upper ends are held still. The cylinder turns about the vertical axis, so the
//   two strands twist into a rope, which tightens and lifts the cylinder (as in
//   Bridson et al. 2002)
//3: cloth on a rotating sphere: a square cloth drapes over a sphere, which then
//   starts to spin and drags the cloth into spiral folds by friction
//4: falling ribbon: a long ribbon drops from high up and piles up in coils
//5: twisting ribbon: a floating ribbon whose ends turn in opposite directions and
//   move together, so it coils up like an over-twisted rubber band
//c: toggle self-collision (compare how the cloth passes through itself)
//d: debug view of the broad phase: hash grid cells, particle boxes, candidate pairs
//w: toggle wireframe
//space: reset the current scene
//
//Author: Movania Muhammad Mobeen
//Email : mova0002@e.ntu.edu.sg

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
#include <unordered_map>
#include <glm/glm.hpp>
#include <glm/gtc/matrix_transform.hpp> //for matrices
#include <glm/gtc/type_ptr.hpp>

#pragma comment(lib, "glew32.lib")

using namespace std;
const int width = 1024, height = 1024;

#define EPSILON  0.0000001f

//==== SIMULATION STATE BEGIN ====
int scene = 1;				//1: hanging cloth, 2: ribbon around a cylinder, 3: rotating sphere,
							//4: falling ribbon, 5: twisting ribbon
int numX = 30, numY = 30;	//number of quads in each direction (set per scene)
size_t total_points = 0;
float spacing = 0;			//rest distance between neighbouring particles

float timeStep = 1.0f/60.0f;
const int SUBSTEPS = 4;
float global_dampening = 0.98f; //velocity is multiplied by this once per 1/60 s

const size_t solver_iterations = 10; //number of solver iterations per substep

float kBend = 0.5f;
float kStretch = 1.0f;
float kDamp = 0.00125f;
glm::vec3 gravity=glm::vec3(0.0f,-9.81f,0.0f);
float ground_friction = 0.5f;	//fraction of the sideways motion removed on ground contact

//colliders of scenes 2 and 3: the cloth keeps this distance from their surface,
//and they have Coulomb friction (see FrictionCorrection)
const float COLLIDER_OFFSET = 0.01f;
const float CYLINDER_MU = 0.5f;				//friction coefficient between ribbon and cylinder

//scene 2: a horizontal cylinder hanging in a loop of ribbon. The ribbon's two
//upper end rows are held still while the cylinder turns about the vertical axis
//through its centre, carrying the loop around, so the two strands twist into a
//rope. Winding the strands around each other takes up ribbon length, so the
//rope tightens and lifts the cylinder, whose weight keeps the ribbon taut. The
//cylinder can only move up and down; its turning is prescribed.
const float CYLINDER_START_HEIGHT = 1.0f;
const float CYLINDER_MASS = 0.05f;			//kg: a light, hollow cylinder (the ribbon weighs about 0.16 kg).
											//Heavier ones stretch the ribbon: position based constraints give way
											//under a load hundreds of times the mass of the particles.
const float CYLINDER_RADIUS = 0.2f;
const float CYLINDER_LENGTH = 0.8f;
const float CYLINDER_TURNS_PER_SECOND = 0.25f;
const float CYLINDER_SPIN_DURATION = 10.0f;	//seconds of turning (2.5 turns), then it stops
const float WRAP_END_GAP = 0.05f;			//the two held end rows are this far from the middle (m)
float wrap_radius = 0;						//radius of the loop under the cylinder (set in InitScene)
float cylinder_angle = 0;					//how far the cylinder has turned (rad)
glm::vec3 cylinder_center;					//moves up and down
float cylinder_velocity = 0;				//vertical velocity (m/s)
float cylinder_start_y = 0;					//height at the start of the substep

//scene 3: a sphere resting on the ground; it starts to spin about the vertical
//axis once the cloth has draped over it
const glm::vec3 SPHERE_CENTER(0.0f, 0.5f, 0.0f);
const float SPHERE_RADIUS = 0.5f;
const float SPHERE_SPIN = 2.0f;				//angular speed (rad/s): 1 m/s at the equator
const float SPHERE_SPIN_START = 2.0f;		//seconds of draping before it starts to spin
const float SPHERE_BEND = 0.02f;			//bending stiffness of this cloth (kBend = 0.5 elsewhere): a soft,
											//drapey fabric that wrinkles into many small folds as it twists
const float SPHERE_MU = 5.0f;				//friction coefficient between cloth and sphere: it grips (rubbery)
const float SPHERE_GROUND_MU = 0.8f;		//and between cloth and ground in this scene, so the cloth
											//on the ground holds on and the cloth on the sphere twists into folds
float sphere_angle = 0;						//how far it has turned (rad), for drawing

//scene 5: the two end rows turn about the ribbon's long axis in opposite
//directions while they move towards each other. With a slow twist and the ends
//coming close, the ribbon has time to pass the twist along its length and slack
//to form a loop, which winds around itself into a tight coil (a plectoneme, as
//in an over-twisted rubber band). A wider ribbon, more turns or a faster twist
//stretch it instead.
const float TWIST_TURNS_PER_SECOND = 0.25f;	//per end: the ribbon twists by half a turn per second
const float TWIST_DURATION = 20.0f;			//seconds of twisting (10 turns), then the ends stop
const float TWIST_END_APPROACH = 0.8f;		//fraction of the length the ends move together over that time
const float TWIST_HEIGHT = 1.5f;			//height of the ribbon's axis (m)

float scene_time = 0;						//simulated time since the scene started (s)
float ribbon_length = 0, ribbon_width = 0;

//Fabric weight. Real fabric is specified in gsm (grams per square metre): about
//100 for silk or shirting, 150 for a T-shirt, 200 for medium cotton and 300 or
//more for canvas or denim.
const float FABRIC_GSM = 200.0f;
vector<float> M;		//mass of each particle (kg), from FABRIC_GSM in ComputeMasses(), set per scene

//Lumped masses: every quad of the grid gives a quarter of its mass to each of its
//four corners. An interior particle so carries the mass of one quad, an edge
//particle half of that and a corner particle a quarter, and together they weigh
//exactly as much as the whole cloth (FABRIC_GSM g/m^2 times its area).
//sizeX, sizeY: size of the cloth (m)
void ComputeMasses(float sizeX, float sizeY) {
	const float density = FABRIC_GSM / 1000.0f;					//kg/m^2
	const float quad_mass = density * (sizeX / numX) * (sizeY / numY);	//kg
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
vector<glm::vec3> X;		//position at the start of the substep (collision free)
vector<glm::vec3> tmp_X;	//predicted / corrected position at the end of the substep
vector<glm::vec3> V;		//velocity
vector<glm::vec3> F;
vector<float> W;			//inverse particle mass
vector<glm::vec3> Ri;		//Ri = Xi-Xcm

//mesh
vector<GLushort> indices;	//three per triangle
vector<int> edges;			//two per unique edge

//self-collision
bool bSelfCollision = true;
float thickness = 0.02f;	//cloth thickness: surfaces are kept at least this far apart
const int CCD_ITERATIONS = 5;	//resolve passes before the fail-safe freezes what is left
int num_contacts = 0;		//collisions found in the last substep (for the window title)
int num_frozen = 0;			//particles frozen by the fail-safe in the last substep

//dragging: the mouse moves drag_target, the dragged particle follows it
int selected_index = -1;
glm::vec3 drag_target;
DistanceConstraint mouse_constraint;	//only p1 is used: the particle the mouse line is drawn from
glm::vec3 mouse_position;				//drag_target follows this
float winZ = 0;							//depth of the picked point

//ellipsoid
glm::mat4 ellipsoid, inverse_ellipsoid;
float fRadius = 1;
glm::vec3 center = glm::vec3(0,0,0); //object space center of ellipsoid
float radius = 1;					 //object space radius of ellipsoid
//==== SIMULATION STATE END ====

vector<glm::vec3> N;		//vertex normals for shading

int oldX=0, oldY=0;
float rX=15, rY=0;
int state =1 ;
float tx = 0, ty = 0, tz = -23;

//camera for a scene
void SetCamera(int s) {
	rY = 0; tx = 0;	//(scene 2 turns the camera)
	if(s == 2)      { rX = 10; rY = 50; ty = -1.6f; tz = -4.5f; }	//ribbon around the cylinder, from the side
	else if(s == 3) { rX = 25; ty = -0.6f; tz = -5.5f; }	//cloth on the sphere
	else if(s == 4) { rX = 10; ty = -5.0f; tz = -25.0f; }	//the long ribbon starts 12 m up
	else if(s == 5) { rX = 20; ty = -1.4f; tz = -5.0f; }	//twisting ribbon
	else            { rX = 15; ty = 0.0f; tz = -23.0f; }
}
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
char info[512]={0};

int iStacks = 30;
int iSlices = 30;

void StepPhysics(float dt);
void InitScene(int s);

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

//(re)creates the cloth of scene s: positions, masses, mesh and constraints
void InitScene(int s) {
	scene = s;
	float sizeX, sizeY;
	if(scene == 1) {	//hanging cloth: a 4x4 m sheet above the ellipsoid, held at two corners
		numX = 30; numY = 30;
		sizeX = 4.0f; sizeY = 4.0f;
	} else if(scene == 2) {	//ribbon around the cylinder: 0.2 m wide, 3.9 m long
		numX = 4; numY = 78;
		sizeX = 0.2f; sizeY = 3.9f;
	} else if(scene == 3) {	//cloth on the sphere: 3.2 x 3.2 m, so a wide border lies on the ground
		numX = 40; numY = 40;
		sizeX = 3.2f; sizeY = 3.2f;
	} else if(scene == 5) {	//twisting ribbon: 0.2 m wide, 3 m long
		numX = 4; numY = 60;
		sizeX = 0.2f; sizeY = 3.0f;
	} else {			//falling ribbon: a long narrow strip, 0.3 m wide and 10 m long
		numX = 4; numY = 134;
		sizeX = 0.3f; sizeY = 10.05f;
	}
	int u = numX+1;
	int v = numY+1;
	total_points = u*v;
	spacing = sizeY / numY;
	ComputeMasses(sizeX, sizeY);

	X.resize(total_points);
	V.assign(total_points, glm::vec3(0));
	F.resize(total_points);
	Ri.resize(total_points);
	d_constraints.clear();
	b_constraints.clear();
	selected_index = -1;
	mouse_constraint.p1 = -1;
	scene_time = 0;
	sphere_angle = 0;
	cylinder_angle = 0;
	cylinder_center = glm::vec3(0.0f, CYLINDER_START_HEIGHT, 0.0f);
	cylinder_velocity = 0;
	ribbon_width = sizeX;
	ribbon_length = sizeY;

	//fill in flat positions; the rest lengths of the constraints are taken from
	//these, and some scenes are bent into their starting shape afterwards
	size_t count = 0;
	for(int j=0;j<=numY;j++) {
		for(int i=0;i<=numX;i++) {
			float fx = float(i)/(u-1), fy = float(j)/(v-1);
			if(scene == 1)		//above the ellipsoid
				//X[count++] = glm::vec3( (fx*2-1)*sizeX/2, 3.0f + sizeY - fy*sizeY, 0.0f);
				X[count++] = glm::vec3(((float(i) / (u - 1)) * 2 - 1) * sizeX / 2, sizeY + 1, ((float(j) / (v - 1)) * sizeY));
			else if(scene == 2)	//a vertical strip, wrapped around the cylinder below
				X[count++] = glm::vec3(0.0f, 3.0f - fy*sizeY, (fx*2-1)*sizeX/2);
			else if(scene == 3)	//horizontal, just above the sphere
				X[count++] = glm::vec3((fx*2-1)*sizeX/2, 1.25f, (fy*2-1)*sizeY/2);
			else if(scene == 5)	//horizontal, along the x axis, floating
				X[count++] = glm::vec3((fy - 0.5f)*sizeY, TWIST_HEIGHT, (fx*2-1)*sizeX/2);
			else				//in front of the ellipsoid, hanging from 12 m down to 2 m
				X[count++] = glm::vec3( (fx*2-1)*sizeX/2, 2.0f + sizeY - fy*sizeY, 1.8f);
		}
	}
	tmp_X = X;

	//inverse masses; the hanging cloth is held at its two top corners
	W.resize(total_points);
	for(size_t i=0;i<total_points;i++)
		W[i] = 1.0f/M[i];
	if(scene == 1) {
		W[0] = 0.0;
		W[numX] = 0.0;
	} else if(scene == 2 || scene == 5) {	//the two end rows: held still (2) or driven by DrivenEndPosition() (5)
		for(int i=0;i<=numX;i++) {
			W[getIndex(i,0)] = 0.0;
			W[getIndex(i,numY)] = 0.0;
		}
	}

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
	const float bend = (scene == 3) ? SPHERE_BEND : kBend;
	for(int i=0;i<=numX;i++)
		for(int j=0;j<numY-1 ;j++)
			AddBendingConstraint(getIndex(i,j), getIndex(i,(j+2)), getIndex(i,j+1), bend);
	for(int i=0;i<numX-1;i++)
		for(int j=0;j<=numY;j++)
			AddBendingConstraint(getIndex(i,j), getIndex(i+2,j), getIndex(i+1,j), bend);

	//now that the rest lengths are taken, bend the strip a little: it then buckles
	//into folds when it lands instead of staying perfectly flat. The ribbon gets a
	//loose wave, so it coils up on the ground.
	for(int j=0;j<=numY;j++) {
		for(int i=0;i<=numX;i++) {
			float fx = float(i)/(u-1), fy = float(j)/(v-1);
			glm::vec3& x = X[getIndex(i,j)];
			if(scene == 1)
				x.z += 0.03f*sin(7.0f*fx + 5.0f*fy);
			else if(scene == 2) {
				//a U around the cylinder: down the left side, a half circle under the
				//cylinder, up the right side (s: distance along the ribbon)
				wrap_radius = CYLINDER_RADIUS + COLLIDER_OFFSET + 0.02f;
				float strand = 0.5f*(sizeY - 3.14159265f*wrap_radius);	//length of each straight part
				float s = fy*sizeY;
				//the straight parts slant inwards to the held ends, close together at
				//the top, keeping their length
				float inward = wrap_radius - WRAP_END_GAP;
				float rise = sqrt(strand*strand - inward*inward);
				if(s < strand) {
					float f = (strand - s) / strand;	//1 at the held end, 0 at the cylinder
					x = glm::vec3(-wrap_radius + inward*f, CYLINDER_START_HEIGHT + rise*f, x.z);
				}
				else if(s < strand + 3.14159265f*wrap_radius) {
					float a = 3.14159265f + (s - strand)/wrap_radius;	//pi..2pi: under the cylinder
					x = glm::vec3(wrap_radius*cos(a), CYLINDER_START_HEIGHT + wrap_radius*sin(a), x.z);
				} else {
					float f = (s - strand - 3.14159265f*wrap_radius) / strand;
					x = glm::vec3(wrap_radius - inward*f, CYLINDER_START_HEIGHT + rise*f, x.z);
				}
			} else if(scene == 3) {	//a slight unevenness, so the folds do not form symmetrically
				x.y += 0.005f*sin(11.0f*fx + 7.0f*fy);
			} else if(scene == 5) {	//a tiny unevenness, so it does not stay perfectly symmetric
				if(j > 0 && j < numY)
					x.y += 0.002f*sin(13.0f*fy + 3.0f*fx);
			} else {
				x.x += 0.2f*sin(9.0f*fy);
				x.z += 0.2f*cos(9.0f*fy);
			}
		}
	}
	tmp_X = X;

	//triangles (alternating diagonals) and their unique edges
	indices.clear();
	edges.clear();
	for (int i = 0; i < numY; i++) {
		for (int j = 0; j < numX; j++) {
			int i0 = i * (numX+1) + j;
			int i1 = i0 + 1;
			int i2 = i0 + (numX+1);
			int i3 = i2 + 1;
			int diag0, diag1;
			if ((j+i)%2) {
				GLushort t[6] = { (GLushort)i0, (GLushort)i2, (GLushort)i1, (GLushort)i1, (GLushort)i2, (GLushort)i3 };
				indices.insert(indices.end(), t, t+6);
				diag0 = i1; diag1 = i2;
			} else {
				GLushort t[6] = { (GLushort)i0, (GLushort)i2, (GLushort)i3, (GLushort)i0, (GLushort)i3, (GLushort)i1 };
				indices.insert(indices.end(), t, t+6);
				diag0 = i0; diag1 = i3;
			}
			//top and left edge of every quad, its diagonal, and the right/bottom edges on the border
			edges.push_back(i0); edges.push_back(i1);
			edges.push_back(i0); edges.push_back(i2);
			edges.push_back(diag0); edges.push_back(diag1);
			if(j == numX-1) { edges.push_back(i1); edges.push_back(i3); }
			if(i == numY-1) { edges.push_back(i2); edges.push_back(i3); }
		}
	}

	//create a basic ellipsoid object
	ellipsoid = glm::translate(glm::mat4(1),glm::vec3(0,2,0));
	ellipsoid = glm::rotate(ellipsoid, 45.0f ,glm::vec3(1,0,0));
	ellipsoid = glm::scale(ellipsoid, glm::vec3(fRadius,fRadius,fRadius/2));
	inverse_ellipsoid = glm::inverse(ellipsoid);
}

//let the hanging cloth fall: give the two pinned corners a normal mass
void ReleaseCorners() {
	if(scene != 1)
		return;
	if(selected_index != 0) W[0] = 1.0f/M[0];
	if(selected_index != numX) W[numX] = 1.0f/M[numX];
	UpdateBendingWeights();
}

void ComputeForces( ) {
	for(size_t i=0;i<total_points;i++) {
		F[i] = glm::vec3(0);
		if(W[i]>0 && scene != 5)	//the twisting ribbon floats
			F[i] += gravity;	//F is used as an acceleration here
	}
}

//position at time t of particle i of a driven end row (j = 0 or j = numY) of the
//twisting ribbon (scene 5)
glm::vec3 DrivenEndPosition(int i, int j, float t) {
	float across = (float(i) / numX * 2.0f - 1.0f) * 0.5f * ribbon_width;	//offset across the ribbon
	float side = (j == 0) ? -1.0f : 1.0f;
	//scene 5: each end row turns about the ribbon's long axis (opposite ways),
	//and both move towards the middle
	float s = min(t, TWIST_DURATION);
	float angle = side * 2.0f * 3.14159265f * TWIST_TURNS_PER_SECOND * s;
	float half = side * 0.5f * ribbon_length * (1.0f - TWIST_END_APPROACH * s / TWIST_DURATION);
	return glm::vec3(half, TWIST_HEIGHT - across * sin(angle), across * cos(angle));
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

	//limit the speed to one grid spacing per substep (32 m/s for the hanging cloth);
	//this keeps the collision search boxes small
	const float max_speed = spacing / deltaTime;
	for(i=0;i<total_points;i++) {
		float speed = glm::length(V[i]);
		if(speed > max_speed)
			V[i] *= max_speed / speed;
	}

	//predicted positions
	for(i=0;i<total_points;i++) {
		if(W[i] <= 0.0)
			tmp_X[i] = X[i]; //fixed points
		else
			tmp_X[i] = X[i] + (V[i]*deltaTime);
	}

	//the dragged particle follows drag_target, at most half a grid spacing per
	//substep. It moves through tmp_X like everything else, so the collision
	//handling sees the motion and can stop it at the cloth.
	if(selected_index != -1) {
		glm::vec3 d = drag_target - X[selected_index];
		float len = glm::length(d);
		float max_move = 0.5f * spacing;
		if(len > max_move)
			d *= max_move / len;
		tmp_X[selected_index] = X[selected_index] + d;
	}

	//the driven ends move to where they are at the end of this substep. Like the
	//dragged particle they move through tmp_X, so the collision handling sees it.
	if(scene == 5) {
		for(int i=0;i<=numX;i++) {
			tmp_X[getIndex(i,0)] = DrivenEndPosition(i, 0, scene_time + deltaTime);
			tmp_X[getIndex(i,numY)] = DrivenEndPosition(i, numY, scene_time + deltaTime);
		}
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

//collision with the ground, with friction: a particle touching the ground keeps
//only part of its sideways motion, so the cloth piles up instead of sliding flat
//Coulomb friction for a contact, position based (Macklin et al., "Unified
//Particle Physics for Real-Time Applications", 2014). slide: how far the particle
//moved along the surface, relative to it, in this substep; depth: how far the
//contact had to push it out. The normal force is proportional to depth, so the
//particle sticks while it slides less than mu*depth, and otherwise slides on,
//slowed down by mu*depth. Returns the correction to add.
glm::vec3 FrictionCorrection(const glm::vec3& slide, float depth, float mu) {
	float len = glm::length(slide);
	if(len <= mu * depth)
		return -slide;					//static friction: it sticks
	return -slide * (mu * depth / len);	//kinetic friction
}

void GroundCollision() {
	for(size_t i=0;i<total_points;i++) {
		if(tmp_X[i].y<0 && scene == 3) {	//cloth on the sphere: Coulomb friction on the ground
			float depth = -tmp_X[i].y;
			tmp_X[i].y = 0;
			glm::vec3 slide = tmp_X[i] - X[i];
			slide.y = 0;
			tmp_X[i] += FrictionCorrection(slide, depth, SPHERE_GROUND_MU);
		} else if(tmp_X[i].y<0) {
			tmp_X[i].y=0;
			tmp_X[i].x = X[i].x + (tmp_X[i].x - X[i].x)*(1.0f - ground_friction);
			tmp_X[i].z = X[i].z + (tmp_X[i].z - X[i].z)*(1.0f - ground_friction);
		}
	}
}

//angular speed of the cylinder of scene 2 at time t (rad/s): it speeds up over
//half a second, turns for CYLINDER_SPIN_DURATION, then stops
float CylinderSpin(float t) {
	if(t > CYLINDER_SPIN_DURATION)
		return 0;
	return 2.0f * 3.14159265f * CYLINDER_TURNS_PER_SECOND * min(t / 0.5f, 1.0f);
}

//scene 2: keeps the cloth outside the turning cylinder. Its axis starts along z
//and turns about the vertical axis by cylinder_angle. The friction acts on the
//motion relative to the moving surface.
void CylinderCollision(float h) {
	const float r_min = CYLINDER_RADIUS + COLLIDER_OFFSET;
	const glm::vec3 axis(sin(cylinder_angle), 0.0f, cos(cylinder_angle));
	const glm::vec3 omega(0.0f, CylinderSpin(scene_time), 0.0f);
	for(size_t i=0;i<total_points;i++) {
		if(W[i] <= 0)
			continue;
		glm::vec3 d = tmp_X[i] - cylinder_center;
		float along = glm::dot(d, axis);
		if(fabs(along) > 0.5f*CYLINDER_LENGTH)
			continue;
		glm::vec3 radial = d - along * axis;	//from the axis to the particle
		float r = glm::length(radial);
		if(r >= r_min || r < 1e-6f)
			continue;
		glm::vec3 n = radial / r;				//outward normal
		float depth = r_min - r;
		//push the particle out and the cylinder back, shared by inverse mass
		//(the cylinder only moves vertically)
		const float w_cyl = 1.0f / CYLINDER_MASS;
		float share = W[i] / (W[i] + w_cyl * n.y * n.y);
		tmp_X[i] += share * depth * n;
		cylinder_center.y -= (1.0f - share) * depth * n.y;
		glm::vec3 surface = glm::cross(omega, tmp_X[i] - cylinder_center) * h;	//how far the surface moves this substep
		glm::vec3 slide = (tmp_X[i] - X[i]) - surface;
		slide -= glm::dot(slide, n) * n;		//the motion relative to the surface, along it
		tmp_X[i] += FrictionCorrection(slide, depth, CYLINDER_MU);
	}
}

//angular speed of the sphere of scene 3 at time t: still while the cloth drapes,
//then speeding up to SPHERE_SPIN over one second
float SphereSpin(float t) {
	if(t < SPHERE_SPIN_START)
		return 0;
	return SPHERE_SPIN * min(t - SPHERE_SPIN_START, 1.0f);
}

//scene 3: keeps the cloth outside the spinning sphere. The friction acts on the
//motion relative to the sphere's surface, so the spinning surface drags the
//cloth along.
void SphereCollision(float h) {
	const float r_min = SPHERE_RADIUS + COLLIDER_OFFSET;
	const glm::vec3 omega(0.0f, SphereSpin(scene_time), 0.0f);
	for(size_t i=0;i<total_points;i++) {
		if(W[i] <= 0)
			continue;
		glm::vec3 d = tmp_X[i] - SPHERE_CENTER;
		float r = glm::length(d);
		if(r >= r_min || r < 1e-6f)
			continue;
		glm::vec3 n = d / r;
		float depth = r_min - r;
		tmp_X[i] = SPHERE_CENTER + r_min * n;
		glm::vec3 surface = glm::cross(omega, tmp_X[i] - SPHERE_CENTER) * h;	//how far the surface moves this substep
		glm::vec3 slide = (tmp_X[i] - X[i]) - surface;
		slide -= glm::dot(slide, n) * n;	//the motion relative to the surface, along it
		tmp_X[i] += FrictionCorrection(slide, depth, SPHERE_MU);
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
		GroundCollision();
	}
}

//---------------------------------------------------------------------------
// Self-collision with continuous collision detection
//---------------------------------------------------------------------------
//Within a substep every particle moves on a straight line, x(t) = X + t*(tmp_X - X),
//t in [0,1]. A vertex can only pass through a triangle, or an edge through another
//edge, at a time when the four points involved are coplanar. We find those times
//(roots of a cubic), check whether the primitives really touch then, and also
//treat pairs that end closer than 'thickness' as colliding.
//
//Every collision is stored in the same form: four particles i[k] with weights
//w[k] such that the separation along the normal n is dot(n, sum_k w[k]*x[i[k]]).
//  vertex p - triangle (a,b,c), closest point u*a + v*b + s*c:  w = { 1, -u, -v, -s }
//  edge (p1,p2) - edge (q1,q2), closest points at params a, b:  w = { -(1-a), -a, 1-b, b }
//n is oriented so that the separation was positive at the start of the substep.
//The computations use doubles, since the cubic is sensitive to rounding.

typedef glm::dvec3 dvec3;

struct Collision {
	int i[4];		//particles
	double w[4];	//weights, see above
	dvec3 n;		//contact normal, pointing to the side the pair started on
};

//Spatial hash for the broad phase. Every triangle (and every edge) is entered into
//all cells its swept bounding box overlaps; the cells are mapped to table entries
//and sorted with a counting sort, so the entries of one cell are stored together:
//cell_items[cell_start[h] .. cell_start[h+1]-1].
struct SpatialHash {
	vector<int> cell_start, cell_items;
	size_t Size() const { return cell_start.size() - 1; }
};
SpatialHash tri_hash, edge_hash;
vector<int> tri_stamp, edge_stamp;	//avoids testing the same pair twice
vector<int> cand_vt, cand_ee;		//candidate pairs (two ints each), found once per substep
vector<glm::vec3> tri_lo, tri_hi, edge_lo, edge_hi;	//boxes of the primitives
//The candidates are found once per frame and reused in all substeps. Every particle
//gets a box it is expected to stay in until the end of the frame (part_lo/part_hi);
//if a particle leaves its box, the candidates are rebuilt.
vector<glm::vec3> part_lo, part_hi;
bool candidates_valid = false;
vector<char> moved;		//particles moved by the last resolve pass; only their pairs need retesting
vector<char> frozen;				//particles reset to their start position by the fail-safe

//Substep boxes: where each particle moves in the current substep, enlarged by the
//thickness. The candidates above are found with boxes that cover the whole frame,
//so most of them are far apart in any one substep; a pair whose substep boxes do
//not overlap cannot collide in this substep, and the narrow phase skips it.
vector<glm::vec3> sub_lo, sub_hi;

//statistics (window title) and the debug view (d)
int debug_view = 0;				//0 off, 1 hash grid cells, 2 particle boxes, 3 candidate pairs
const char* debug_view_names[4] = { "off", "hash grid cells", "particle boxes", "candidate pairs" };
int num_rebuilds = 0;			//candidate rebuilds in the last frame
int num_tested = 0;				//candidates that passed the substep box test (first pass of the last substep)
double broad_ms = 0, narrow_ms = 0;	//time spent in the broad and the narrow phase in the last frame
vector<char> tested_vt, tested_ee;	//which candidates passed the substep box test (debug view)

inline double NowMs() {
	LARGE_INTEGER t;
	QueryPerformanceCounter(&t);
	return t.QuadPart * 1000.0 / frequency.QuadPart;
}

inline dvec3 D(const glm::vec3& v) { return dvec3(v.x, v.y, v.z); }

inline int HashCell(int xi, int yi, int zi, size_t tableSize) {
	unsigned int h = ((unsigned int)xi * 92837111u) ^ ((unsigned int)yi * 689287499u) ^ ((unsigned int)zi * 283923481u);
	return (int)(h % (unsigned int)tableSize);
}

//box around the boxes of the given particles
void UnionBox(const int* ids, int count, glm::vec3& lo, glm::vec3& hi) {
	lo = part_lo[ids[0]];
	hi = part_hi[ids[0]];
	for(int k=1;k<count;k++) {
		lo = glm::min(lo, part_lo[ids[k]]);
		hi = glm::max(hi, part_hi[ids[k]]);
	}
}

inline bool BoxesOverlap(const glm::vec3& alo, const glm::vec3& ahi, const glm::vec3& blo, const glm::vec3& bhi) {
	return alo.x <= bhi.x && blo.x <= ahi.x && alo.y <= bhi.y && blo.y <= ahi.y && alo.z <= bhi.z && blo.z <= ahi.z;
}

inline void CellRange(const glm::vec3& lo, const glm::vec3& hi, float cell, int r[6]) {
	r[0] = (int)floor(lo.x/cell); r[1] = (int)floor(hi.x/cell);
	r[2] = (int)floor(lo.y/cell); r[3] = (int)floor(hi.y/cell);
	r[4] = (int)floor(lo.z/cell); r[5] = (int)floor(hi.z/cell);
}

//builds the hash from the boxes lo[k], hi[k]
void BuildHash(SpatialHash& hash, const vector<glm::vec3>& lo, const vector<glm::vec3>& hi, float cell) {
	size_t tableSize = 2*lo.size() + 1;
	hash.cell_start.assign(tableSize + 1, 0);
	int r[6];
	//count the entries per table slot
	size_t total = 0;
	for(size_t k=0;k<lo.size();k++) {
		CellRange(lo[k], hi[k], cell, r);
		for(int z=r[4];z<=r[5];z++) for(int y=r[2];y<=r[3];y++) for(int x=r[0];x<=r[1];x++) {
			hash.cell_start[HashCell(x,y,z,tableSize)]++;
			total++;
		}
	}
	//running sum: cell_start[h] becomes the end of slot h
	int sum = 0;
	for(size_t h=0;h<tableSize;h++) {
		sum += hash.cell_start[h];
		hash.cell_start[h] = sum;
	}
	hash.cell_start[tableSize] = sum;
	//fill in; afterwards cell_start[h] is the start of slot h
	hash.cell_items.resize(total);
	for(size_t k=0;k<lo.size();k++) {
		CellRange(lo[k], hi[k], cell, r);
		for(int z=r[4];z<=r[5];z++) for(int y=r[2];y<=r[3];y++) for(int x=r[0];x<=r[1];x++) {
			int h = HashCell(x,y,z,tableSize);
			hash.cell_items[--hash.cell_start[h]] = (int)k;
		}
	}
}

//true if every particle is inside its box at the start and at the end of the substep
bool InsideBoxes() {
	for(size_t i=0;i<total_points;i++) {
		const glm::vec3 &a = X[i], &b = tmp_X[i], &lo = part_lo[i], &hi = part_hi[i];
		if(a.x < lo.x || a.y < lo.y || a.z < lo.z || a.x > hi.x || a.y > hi.y || a.z > hi.z) return false;
		if(b.x < lo.x || b.y < lo.y || b.z < lo.z || b.x > hi.x || b.y > hi.y || b.z > hi.z) return false;
	}
	return true;
}

//Collects every vertex-triangle and edge-edge pair whose boxes overlap. Each
//particle's box covers where it is now, where it is predicted to go, and where it
//may get to in 'time' seconds at 1.5 times its current speed. The boxes are enlarged
//by the thickness plus a margin, because resolving collisions also moves particles.
void FindCandidates(float time) {
	double start_ms = NowMs();
	num_rebuilds++;
	const float cell = 2.0f * spacing;
	const float margin = thickness + 0.25f * spacing;
	const size_t numTris = indices.size()/3, numEdges = edges.size()/2;

	part_lo.resize(total_points); part_hi.resize(total_points);
	for(size_t i=0;i<total_points;i++) {
		float reach = min(1.5f * glm::length(V[i]) * time, 3.0f * spacing) + margin;
		part_lo[i] = glm::min(X[i], tmp_X[i]) - glm::vec3(reach);
		part_hi[i] = glm::max(X[i], tmp_X[i]) + glm::vec3(reach);
	}

	tri_lo.resize(numTris); tri_hi.resize(numTris);
	edge_lo.resize(numEdges); edge_hi.resize(numEdges);
	for(size_t t=0;t<numTris;t++) {
		int ids[3] = { indices[3*t], indices[3*t+1], indices[3*t+2] };
		UnionBox(ids, 3, tri_lo[t], tri_hi[t]);
	}
	for(size_t e=0;e<numEdges;e++)
		UnionBox(&edges[2*e], 2, edge_lo[e], edge_hi[e]);
	BuildHash(tri_hash, tri_lo, tri_hi, cell);
	BuildHash(edge_hash, edge_lo, edge_hi, cell);

	tri_stamp.assign(numTris, -1);
	edge_stamp.assign(numEdges, -1);
	cand_vt.clear();
	cand_ee.clear();
	int r[6];

	//vertex - triangle
	for(size_t p=0;p<total_points;p++) {
		int id = (int)p;
		const glm::vec3 &lo = part_lo[p], &hi = part_hi[p];
		CellRange(lo, hi, cell, r);
		for(int z=r[4];z<=r[5];z++) for(int y=r[2];y<=r[3];y++) for(int x=r[0];x<=r[1];x++) {
			int h = HashCell(x,y,z,tri_hash.Size());
			for(int k=tri_hash.cell_start[h]; k<tri_hash.cell_start[h+1]; k++) {
				int t = tri_hash.cell_items[k];
				if(tri_stamp[t] == id) continue;
				tri_stamp[t] = id;
				if(!BoxesOverlap(lo, hi, tri_lo[t], tri_hi[t])) continue;
				if(id == indices[3*t] || id == indices[3*t+1] || id == indices[3*t+2]) continue;	//the vertex belongs to the triangle
				cand_vt.push_back(id);
				cand_vt.push_back(t);
			}
		}
	}

	//edge - edge
	for(size_t e=0;e<numEdges;e++) {
		int a = edges[2*e], b = edges[2*e+1];
		CellRange(edge_lo[e], edge_hi[e], cell, r);
		for(int z=r[4];z<=r[5];z++) for(int y=r[2];y<=r[3];y++) for(int x=r[0];x<=r[1];x++) {
			int h = HashCell(x,y,z,edge_hash.Size());
			for(int k=edge_hash.cell_start[h]; k<edge_hash.cell_start[h+1]; k++) {
				int f = edge_hash.cell_items[k];
				if(f <= (int)e || edge_stamp[f] == (int)e) continue;
				edge_stamp[f] = (int)e;
				if(!BoxesOverlap(edge_lo[e], edge_hi[e], edge_lo[f], edge_hi[f])) continue;
				int c = edges[2*f], d = edges[2*f+1];
				if(a == c || a == d || b == c || b == d) continue;	//edges sharing a vertex
				cand_ee.push_back((int)e);
				cand_ee.push_back(f);
			}
		}
	}
	candidates_valid = true;
	broad_ms += NowMs() - start_ms;
}

//roots in [0,1] of c3 t^3 + c2 t^2 + c1 t + c0, in increasing order
int CubicRoots(double c3, double c2, double c1, double c0, double roots[3]) {
	double scale = max(max(fabs(c3), fabs(c2)), max(fabs(c1), fabs(c0)));
	if(scale < 1e-30) {		//the four points stay coplanar: test a few times instead
		roots[0] = 0; roots[1] = 0.5; roots[2] = 1;
		return 3;
	}
	c3 /= scale; c2 /= scale; c1 /= scale; c0 /= scale;

	//quick rejection: on [0,1] the cubic lies within the convex hull of its
	//Bernstein coefficients, so if they all have the same sign there is no root.
	//This rejects most pairs before any root finding.
	double b0 = c0, b1 = c0 + c1/3, b2 = c0 + (2*c1 + c2)/3, b3 = c0 + c1 + c2 + c3;
	if((b0 > 0 && b1 > 0 && b2 > 0 && b3 > 0) || (b0 < 0 && b1 < 0 && b2 < 0 && b3 < 0))
		return 0;

	//split [0,1] at the extrema of the cubic, so that each piece is monotonic
	double ts[4] = { 0, 1, 1, 1 };
	int nt = 1;
	double A = 3*c3, B = 2*c2, C = c1;	//derivative
	if(fabs(A) > 1e-12) {
		double disc = B*B - 4*A*C;
		if(disc >= 0) {
			double s = sqrt(disc);
			double r1 = (-B - s)/(2*A), r2 = (-B + s)/(2*A);
			if(r1 > r2) swap(r1, r2);
			if(r1 > 0 && r1 < 1) ts[nt++] = r1;
			if(r2 > 0 && r2 < 1) ts[nt++] = r2;
		}
	} else if(fabs(B) > 1e-12) {
		double r = -C/B;
		if(r > 0 && r < 1) ts[nt++] = r;
	}
	ts[nt++] = 1;

	int count = 0;
	for(int k=0;k+1<nt;k++) {
		double lo = ts[k], hi = ts[k+1];
		double flo = ((c3*lo + c2)*lo + c1)*lo + c0;
		double fhi = ((c3*hi + c2)*hi + c1)*hi + c0;
		if(flo == 0) { if(count == 0 || roots[count-1] != lo) roots[count++] = lo; continue; }
		if(flo*fhi > 0) continue;
		for(int it=0;it<50;it++) {	//bisection
			double mid = 0.5*(lo+hi);
			double fm = ((c3*mid + c2)*mid + c1)*mid + c0;
			if(flo*fm <= 0) { hi = mid; } else { lo = mid; flo = fm; }
		}
		roots[count++] = 0.5*(lo+hi);
	}
	return count;
}

//coefficients of dot(cross(b-a, c-a), d-a) as a cubic in t, for linear motions
void CoplanarityCubic(const dvec3& a0, const dvec3& va, const dvec3& b0, const dvec3& vb,
					  const dvec3& c0, const dvec3& vc, const dvec3& d0, const dvec3& vd, double coef[4]) {
	dvec3 B0 = b0-a0, Bv = vb-va, C0 = c0-a0, Cv = vc-va, D0 = d0-a0, Dv = vd-va;
	dvec3 X0 = glm::cross(B0, C0);
	dvec3 X1 = glm::cross(B0, Cv) + glm::cross(Bv, C0);
	dvec3 X2 = glm::cross(Bv, Cv);
	coef[0] = glm::dot(X0, D0);
	coef[1] = glm::dot(X1, D0) + glm::dot(X0, Dv);
	coef[2] = glm::dot(X2, D0) + glm::dot(X1, Dv);
	coef[3] = glm::dot(X2, Dv);
}

//closest point on triangle (a,b,c) to p (Ericson, "Real-Time Collision Detection");
//returns the barycentric weights of a, b, c
dvec3 ClosestOnTriangle(const dvec3& p, const dvec3& a, const dvec3& b, const dvec3& c) {
	dvec3 ab = b-a, ac = c-a, ap = p-a;
	double d1 = glm::dot(ab,ap), d2 = glm::dot(ac,ap);
	if(d1 <= 0 && d2 <= 0) return dvec3(1,0,0);
	dvec3 bp = p-b;
	double d3 = glm::dot(ab,bp), d4 = glm::dot(ac,bp);
	if(d3 >= 0 && d4 <= d3) return dvec3(0,1,0);
	double vc = d1*d4 - d3*d2;
	if(vc <= 0 && d1 >= 0 && d3 <= 0) { double v = d1/(d1-d3); return dvec3(1-v, v, 0); }
	dvec3 cp = p-c;
	double d5 = glm::dot(ab,cp), d6 = glm::dot(ac,cp);
	if(d6 >= 0 && d5 <= d6) return dvec3(0,0,1);
	double vb = d5*d2 - d1*d6;
	if(vb <= 0 && d2 >= 0 && d6 <= 0) { double w = d2/(d2-d6); return dvec3(1-w, 0, w); }
	double va = d3*d6 - d5*d4;
	if(va <= 0 && (d4-d3) >= 0 && (d5-d6) >= 0) { double w = (d4-d3)/((d4-d3)+(d5-d6)); return dvec3(0, 1-w, w); }
	double denom = 1.0/(va+vb+vc);
	double v = vb*denom, w = vc*denom;
	return dvec3(1-v-w, v, w);
}

//closest points of segments p1-p2 and q1-q2 (Ericson); returns the parameters
void ClosestOnSegments(const dvec3& p1, const dvec3& p2, const dvec3& q1, const dvec3& q2, double& s, double& t) {
	dvec3 d1 = p2-p1, d2 = q2-q1, r = p1-q1;
	double a = glm::dot(d1,d1), e = glm::dot(d2,d2), f = glm::dot(d2,r);
	if(a <= 1e-20 && e <= 1e-20) { s = t = 0; return; }
	if(a <= 1e-20) { s = 0; t = glm::clamp(f/e, 0.0, 1.0); return; }
	double c = glm::dot(d1,r);
	if(e <= 1e-20) { t = 0; s = glm::clamp(-c/a, 0.0, 1.0); return; }
	double b = glm::dot(d1,d2), denom = a*e - b*b;
	s = (denom > 1e-20) ? glm::clamp((b*f - c*e)/denom, 0.0, 1.0) : 0.0;
	t = (b*s + f)/e;
	if(t < 0) { t = 0; s = glm::clamp(-c/a, 0.0, 1.0); }
	else if(t > 1) { t = 1; s = glm::clamp((b-c)/a, 0.0, 1.0); }
}

//fills in the normal from the contact configuration and orients it with the start positions
void OrientCollision(Collision& c, const dvec3& contact_dir, const dvec3& fallback) {
	double len = glm::length(contact_dir);
	dvec3 n = (len > 1e-12) ? contact_dir/len : fallback;
	double fl = glm::length(n);
	if(fl < 1e-12) n = dvec3(0,1,0); else n /= fl;
	//separation at the start of the substep, with the same weights
	dvec3 s0(0);
	for(int k=0;k<4;k++) s0 += c.w[k] * D(X[c.i[k]]);
	if(glm::dot(n, s0) < 0) n = -n;
	c.n = n;
}

//vertex p against triangle t; proximity: also report pairs ending closer than the thickness
bool TestVertexTriangle(int p, int t, bool proximity, Collision& c) {
	int a = indices[3*t], b = indices[3*t+1], cc = indices[3*t+2];
	dvec3 p0 = D(X[p]), a0 = D(X[a]), b0 = D(X[b]), c0 = D(X[cc]);
	dvec3 p1 = D(tmp_X[p]), a1 = D(tmp_X[a]), b1 = D(tmp_X[b]), c1 = D(tmp_X[cc]);
	c.i[0] = p; c.i[1] = a; c.i[2] = b; c.i[3] = cc;

	//the end positions are close enough for proximity only if their boxes overlap
	bool near_end = proximity &&
		p1.x > min(min(a1.x,b1.x),c1.x) - thickness && p1.x < max(max(a1.x,b1.x),c1.x) + thickness &&
		p1.y > min(min(a1.y,b1.y),c1.y) - thickness && p1.y < max(max(a1.y,b1.y),c1.y) + thickness &&
		p1.z > min(min(a1.z,b1.z),c1.z) - thickness && p1.z < max(max(a1.z,b1.z),c1.z) + thickness;
	if(near_end) {
		dvec3 bc = ClosestOnTriangle(p1, a1, b1, c1);
		dvec3 q = bc.x*a1 + bc.y*b1 + bc.z*c1;
		if(glm::length(p1 - q) < thickness) {
			c.w[0] = 1; c.w[1] = -bc.x; c.w[2] = -bc.y; c.w[3] = -bc.z;
			OrientCollision(c, p1 - q, glm::cross(b1-a1, c1-a1));
			return true;
		}
	}

	double coef[4], roots[3];
	CoplanarityCubic(a0, a1-a0, b0, b1-b0, c0, c1-c0, p0, p1-p0, coef);
	int n = CubicRoots(coef[3], coef[2], coef[1], coef[0], roots);
	for(int k=0;k<n;k++) {
		double tt = roots[k];
		dvec3 pt = p0 + tt*(p1-p0), at = a0 + tt*(a1-a0), bt = b0 + tt*(b1-b0), ct = c0 + tt*(c1-c0);
		dvec3 bc = ClosestOnTriangle(pt, at, bt, ct);
		dvec3 q = bc.x*at + bc.y*bt + bc.z*ct;
		if(glm::length(pt - q) < 1e-6 + 1e-3*thickness) {
			c.w[0] = 1; c.w[1] = -bc.x; c.w[2] = -bc.y; c.w[3] = -bc.z;
			OrientCollision(c, dvec3(0), glm::cross(bt-at, ct-at));	//touching: use the triangle normal
			return true;
		}
	}

	//When the motion is tiny and the four points are nearly coplanar, the cubic is
	//dominated by rounding and its roots cannot be trusted. As a backup, compare the
	//side of the triangle the vertex is on at the start and at the end: if it
	//changed while the vertex was close to the triangle and over it, it crossed.
	dvec3 n0 = glm::cross(b0-a0, c0-a0), n1 = glm::cross(b1-a1, c1-a1);
	double l0 = glm::length(n0), l1 = glm::length(n1);
	if(l0 > 1e-20 && l1 > 1e-20) {
		double s0 = glm::dot(n0/l0, p0-a0), s1 = glm::dot(n1/l1, p1-a1);
		if(s0*s1 <= 0 && fabs(s0) < thickness && fabs(s1) < thickness) {
			dvec3 bc0 = ClosestOnTriangle(p0, a0, b0, c0), bc1 = ClosestOnTriangle(p1, a1, b1, c1);
			dvec3 q0 = bc0.x*a0 + bc0.y*b0 + bc0.z*c0, q1 = bc1.x*a1 + bc1.y*b1 + bc1.z*c1;
			//over the triangle: the closest point is (almost) straight below the vertex
			bool over0 = glm::length(p0-q0) < fabs(s0) + 1e-3*thickness;
			bool over1 = glm::length(p1-q1) < fabs(s1) + 1e-3*thickness;
			if(over0 || over1) {
				dvec3 bc = over1 ? bc1 : bc0;
				c.w[0] = 1; c.w[1] = -bc.x; c.w[2] = -bc.y; c.w[3] = -bc.z;
				OrientCollision(c, dvec3(0), n1);
				return true;
			}
		}
	}
	return false;
}

//edge e against edge f
bool TestEdgeEdge(int e, int f, bool proximity, Collision& c) {
	int pa = edges[2*e], pb = edges[2*e+1], qa = edges[2*f], qb = edges[2*f+1];
	dvec3 p10 = D(X[pa]), p20 = D(X[pb]), q10 = D(X[qa]), q20 = D(X[qb]);
	dvec3 p11 = D(tmp_X[pa]), p21 = D(tmp_X[pb]), q11 = D(tmp_X[qa]), q21 = D(tmp_X[qb]);
	c.i[0] = pa; c.i[1] = pb; c.i[2] = qa; c.i[3] = qb;

	bool near_end = proximity &&
		min(p11.x,p21.x) < max(q11.x,q21.x) + thickness && min(q11.x,q21.x) < max(p11.x,p21.x) + thickness &&
		min(p11.y,p21.y) < max(q11.y,q21.y) + thickness && min(q11.y,q21.y) < max(p11.y,p21.y) + thickness &&
		min(p11.z,p21.z) < max(q11.z,q21.z) + thickness && min(q11.z,q21.z) < max(p11.z,p21.z) + thickness;
	if(near_end) {
		double s, t;
		ClosestOnSegments(p11, p21, q11, q21, s, t);
		dvec3 P = p11 + s*(p21-p11), Q = q11 + t*(q21-q11);
		if(glm::length(Q - P) < thickness) {
			c.w[0] = -(1-s); c.w[1] = -s; c.w[2] = 1-t; c.w[3] = t;
			OrientCollision(c, Q - P, glm::cross(p21-p11, q21-q11));
			return true;
		}
	}

	double coef[4], roots[3];
	CoplanarityCubic(p10, p11-p10, p20, p21-p20, q10, q11-q10, q20, q21-q20, coef);
	int n = CubicRoots(coef[3], coef[2], coef[1], coef[0], roots);
	for(int k=0;k<n;k++) {
		double tt = roots[k];
		dvec3 p1t = p10 + tt*(p11-p10), p2t = p20 + tt*(p21-p20), q1t = q10 + tt*(q11-q10), q2t = q20 + tt*(q21-q20);
		double s, t;
		ClosestOnSegments(p1t, p2t, q1t, q2t, s, t);
		dvec3 P = p1t + s*(p2t-p1t), Q = q1t + t*(q2t-q1t);
		if(glm::length(Q - P) < 1e-6 + 1e-3*thickness) {
			c.w[0] = -(1-s); c.w[1] = -s; c.w[2] = 1-t; c.w[3] = t;
			OrientCollision(c, dvec3(0), glm::cross(p2t-p1t, q2t-q1t));
			return true;
		}
	}

	//backup for nearly coplanar motion, as for vertex-triangle: the side of edge f
	//that edge e is on (sign of the volume they span) changed while the closest
	//points were close and inside both edges
	dvec3 m0 = glm::cross(p20-p10, q20-q10), m1 = glm::cross(p21-p11, q21-q11);
	double k0 = glm::length(m0), k1 = glm::length(m1);
	if(k0 > 1e-20 && k1 > 1e-20) {
		double s0 = glm::dot(m0/k0, q10-p10), s1 = glm::dot(m1/k1, q11-p11);
		if(s0*s1 <= 0 && fabs(s0) < thickness && fabs(s1) < thickness) {
			double a0p, b0p, a1p, b1p;
			ClosestOnSegments(p10, p20, q10, q20, a0p, b0p);
			ClosestOnSegments(p11, p21, q11, q21, a1p, b1p);
			bool inner0 = a0p > 0 && a0p < 1 && b0p > 0 && b0p < 1;
			bool inner1 = a1p > 0 && a1p < 1 && b1p > 0 && b1p < 1;
			if(inner0 || inner1) {
				double s = inner1 ? a1p : a0p, t = inner1 ? b1p : b0p;
				c.w[0] = -(1-s); c.w[1] = -s; c.w[2] = 1-t; c.w[3] = t;
				OrientCollision(c, dvec3(0), m1);
				return true;
			}
		}
	}
	return false;
}

//the substep boxes, from the current start and end positions
void UpdateSubstepBoxes() {
	sub_lo.resize(total_points);
	sub_hi.resize(total_points);
	const glm::vec3 pad(thickness);
	for(size_t i=0;i<total_points;i++) {
		sub_lo[i] = glm::min(X[i], tmp_X[i]) - pad;
		sub_hi[i] = glm::max(X[i], tmp_X[i]) + pad;
	}
}

//true if the substep boxes of particles a[0..na-1] and b[0..nb-1] overlap. Every
//test of the narrow phase needs the two primitives to come within the thickness
//of each other at some time in the substep, which is impossible if these boxes
//(each enlarged by the thickness) are apart.
bool SubstepBoxesOverlap(const int* a, int na, const int* b, int nb) {
	glm::vec3 alo = sub_lo[a[0]], ahi = sub_hi[a[0]], blo = sub_lo[b[0]], bhi = sub_hi[b[0]];
	for(int k=1;k<na;k++) { alo = glm::min(alo, sub_lo[a[k]]); ahi = glm::max(ahi, sub_hi[a[k]]); }
	for(int k=1;k<nb;k++) { blo = glm::min(blo, sub_lo[b[k]]); bhi = glm::max(bhi, sub_hi[b[k]]); }
	return BoxesOverlap(alo, ahi, blo, bhi);
}

//runs the narrow phase on the candidates; with only_moved, just on the pairs
//that include a particle marked in 'moved' (the others have not changed)
void DetectCollisions(bool proximity, bool only_moved, vector<Collision>& out) {
	double start_ms = NowMs();
	out.clear();
	UpdateSubstepBoxes();
	bool record = debug_view == 3 && !only_moved;
	if(record) {
		tested_vt.assign(cand_vt.size()/2, 0);
		tested_ee.assign(cand_ee.size()/2, 0);
	}
	int tested = 0;
	Collision c;
	for(size_t k=0;k<cand_vt.size();k+=2) {
		int p = cand_vt[k], t = cand_vt[k+1];
		const int tri[3] = { indices[3*t], indices[3*t+1], indices[3*t+2] };
		if(only_moved && !moved[p] && !moved[tri[0]] && !moved[tri[1]] && !moved[tri[2]])
			continue;
		if(!SubstepBoxesOverlap(&p, 1, tri, 3))
			continue;
		tested++;
		if(record) tested_vt[k/2] = 1;
		if(TestVertexTriangle(p, t, proximity, c))
			out.push_back(c);
	}
	for(size_t k=0;k<cand_ee.size();k+=2) {
		int e = cand_ee[k], f = cand_ee[k+1];
		if(only_moved && !moved[edges[2*e]] && !moved[edges[2*e+1]] && !moved[edges[2*f]] && !moved[edges[2*f+1]])
			continue;
		if(!SubstepBoxesOverlap(&edges[2*e], 2, &edges[2*f], 2))
			continue;
		tested++;
		if(record) tested_ee[k/2] = 1;
		if(TestEdgeEdge(e, f, proximity, c))
			out.push_back(c);
	}
	if(!only_moved)
		num_tested = tested;
	narrow_ms += NowMs() - start_ms;
}

//moves the end positions so that the pair ends 'thickness' apart along n, on
//the side it started on. Like a PBD constraint, each particle moves in
//proportion to its weight and inverse mass.
void ResolveCollision(const Collision& c) {
	double sep = 0, denom = 0, invm[4];
	for(int k=0;k<4;k++) {
		invm[k] = W[c.i[k]];
		sep += c.w[k] * glm::dot(c.n, D(tmp_X[c.i[k]]));
		denom += c.w[k]*c.w[k] * invm[k];
	}
	//aim slightly beyond the thickness, so that the pair is not reported again
	//just because of rounding
	double delta = 1.01*thickness - sep;
	if(delta <= 0 || denom <= 1e-12)
		return;
	double s = delta / denom;
	for(int k=0;k<4;k++) {
		double f = s * c.w[k] * invm[k];
		if(f == 0) continue;
		//a particle with a small weight would have to move very far if the others
		//cannot move; limit the step and leave the rest to the next pass
		//(or to the fail-safe)
		const double max_corr = 0.5*spacing;
		if(f > max_corr) f = max_corr; else if(f < -max_corr) f = -max_corr;
		dvec3 corr = f * c.n;
		glm::vec3& x = tmp_X[c.i[k]];
		//never push a particle into the ground: the ground collision of the next
		//substep would push it back up, possibly through the layer above it
		if(x.y + corr.y < 0)
			corr.y = -x.y;
		x += glm::vec3((float)corr.x, (float)corr.y, (float)corr.z);
		moved[c.i[k]] = 1;
	}
}

//Self-collision for one substep. X must be free of intersections.
//remaining_time: time until the end of the frame, for the candidate boxes
void HandleSelfCollisions(float remaining_time) {
	vector<Collision> collisions;
	num_contacts = 0;
	num_frozen = 0;

	//1. resolve: push colliding pairs apart, a few passes. After the first pass only
	//the pairs touching a particle that was moved need to be tested again.
	moved.assign(total_points, 0);
	for(int pass=0; pass<CCD_ITERATIONS; pass++) {
		bool rebuilt = false;
		if(!candidates_valid || !InsideBoxes()) {
			FindCandidates(remaining_time);
			rebuilt = true;
		}
		DetectCollisions(true, pass > 0 && !rebuilt, collisions);
		if(pass == 0)
			num_contacts = (int)collisions.size();
		if(collisions.empty())
			return;
		moved.assign(total_points, 0);
		for(size_t k=0;k<collisions.size();k++)
			ResolveCollision(collisions[k]);
	}

	//2. fail-safe: whatever still passes through the cloth is put back at its start
	//position, which is collision free. Freezing can create new collisions with
	//moving neighbours, so repeat until nothing crosses any more. This always
	//ends: at worst everything involved is back at the start of the substep.
	frozen.assign(total_points, 0);
	bool first = true;
	for(;;) {
		bool rebuilt = false;
		if(!InsideBoxes()) {
			FindCandidates(remaining_time);
			rebuilt = true;
		}
		DetectCollisions(false, !first && !rebuilt, collisions);
		first = false;
		moved.assign(total_points, 0);
		bool changed = false;
		for(size_t k=0;k<collisions.size();k++) {
			for(int m=0;m<4;m++) {
				int id = collisions[k].i[m];
				if(!frozen[id]) {
					frozen[id] = 1;
					moved[id] = 1;
					tmp_X[id] = X[id];
					num_frozen++;
					changed = true;
				}
			}
		}
		if(!changed)
			break;
	}
}

void StepPhysics(float dt ) {
	float h = dt / SUBSTEPS;
	candidates_valid = false;	//find new candidates once per frame
	num_rebuilds = 0;
	broad_ms = narrow_ms = 0;
	for(int s=0;s<SUBSTEPS;s++) {
		ComputeForces();
		IntegrateExplicitWithDamping(h);
		if(scene == 2) {	//the hanging cylinder: predicted height under gravity
			cylinder_start_y = cylinder_center.y;
			cylinder_velocity += gravity.y * h;
			cylinder_center.y += cylinder_velocity * h;
		}
		UpdateInternalConstraints(h);
		if(scene == 1 || scene == 4)
			EllipsoidCollision();
		else if(scene == 2)
			CylinderCollision(h);
		else if(scene == 3)
			SphereCollision(h);
		if(bSelfCollision)
			HandleSelfCollisions(h * (SUBSTEPS - s));
		else
			num_contacts = num_frozen = 0;
		Integrate(h);
		if(scene == 2) {
			cylinder_angle += CylinderSpin(scene_time) * h;
			if(cylinder_center.y < CYLINDER_RADIUS) {	//resting on the ground
				cylinder_center.y = CYLINDER_RADIUS;
			}
			cylinder_velocity = (cylinder_center.y - cylinder_start_y) / h;	//as for the particles
		}
		if(scene == 3)
			sphere_angle += SphereSpin(scene_time) * h;
		scene_time += h;
	}
}
//==== PHYSICS END ====


//---------------------------------------------------------------------------
// Interaction and rendering
//---------------------------------------------------------------------------
float selected_W = 0;	//inverse mass of the dragged particle, restored on release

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
			if( glm::distance(X[i],pt)<0.5f*spacing) {
				selected_index = (int)i;
				//hold the particle while it is dragged: with zero inverse mass the
				//solver moves its neighbours instead of pulling it back
				selected_W = W[i];
				W[i] = 0;
				drag_target = X[i];
				mouse_constraint.p1 = (int)i;
				mouse_position = X[i];
				UpdateBendingWeights();
				printf("Intersected at %d\n",(int)i);
				break;
			}
		}
	}

	if(button == GLUT_MIDDLE_BUTTON)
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
			tz *= (1 + (y - oldY)/60.0f);
		else if (state == 2) {
			tx -= (x - oldX) / 50.0f;
			ty += (y - oldY) / 50.0f;
		}
		else
		{
			rY += (x - oldX)/5.0f;
			rX += (y - oldY)/5.0f;
		}
	} else {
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
		case '1':
			InitScene(1);
			SetCamera(1);
			printf("Scene 1: hanging cloth (press r to release it)\n");
			break;
		case '2':
			InitScene(2);
			SetCamera(2);
			printf("Scene 2: ribbon around a cylinder\n");
			break;
		case '3':
			InitScene(3);
			SetCamera(3);
			printf("Scene 3: cloth on a rotating sphere\n");
			break;
		case '4':
			InitScene(4);
			SetCamera(4);
			printf("Scene 4: falling ribbon\n");
			break;
		case '5':
			InitScene(5);
			SetCamera(5);
			printf("Scene 5: twisting ribbon\n");
			break;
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
		case 'd': case 'D':
			debug_view = (debug_view + 1) % 4;
			printf("Debug view: %s\n", debug_view_names[debug_view]);
			break;
		case ' ':
			InitScene(scene);
			printf("Scene reset\n");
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

//---------------------------------------------------------------------------
// Debug view of the broad phase (d)
//---------------------------------------------------------------------------
//the twelve edges of a box, inside glBegin(GL_LINES)
void BoxLines(const glm::vec3& lo, const glm::vec3& hi) {
	const glm::vec3 c[8] = {
		glm::vec3(lo.x,lo.y,lo.z), glm::vec3(hi.x,lo.y,lo.z), glm::vec3(hi.x,hi.y,lo.z), glm::vec3(lo.x,hi.y,lo.z),
		glm::vec3(lo.x,lo.y,hi.z), glm::vec3(hi.x,lo.y,hi.z), glm::vec3(hi.x,hi.y,hi.z), glm::vec3(lo.x,hi.y,hi.z) };
	const int e[24] = { 0,1, 1,2, 2,3, 3,0, 4,5, 5,6, 6,7, 7,4, 0,4, 1,5, 2,6, 3,7 };
	for(int k=0;k<24;k++)
		glVertex3fv(&c[e[k]].x);
}

//1: the grid cells of the triangle hash that hold at least one triangle box,
//   blue (one triangle) to red (the most crowded cell). The hash maps these cells
//   to a table of 2*triangles+1 slots; this shows the cells, not the slots.
//2: every particle's box for the frame (yellow): start, predicted end and the
//   reach for the rest of the frame. Their overlaps decide the candidates.
//3: the candidate pairs: vertex to triangle centre, and edge centre to edge
//   centre. Bright (orange, magenta): passed the substep box test and went to the
//   narrow phase; dark: skipped by it.
void DrawBroadPhaseDebug() {
	if(debug_view == 0 || !bSelfCollision || part_lo.size() != total_points || tri_lo.empty())
		return;
	glDisable(GL_DEPTH_TEST);	//see the structure through the cloth
	glBegin(GL_LINES);
	if(debug_view == 1) {
		const float cell = 2.0f * spacing;
		unordered_map<long long, int> cells;	//cell -> number of triangle boxes in it
		int r[6];
		for(size_t t=0;t<tri_lo.size();t++) {
			CellRange(tri_lo[t], tri_hi[t], cell, r);
			for(int z=r[4];z<=r[5];z++) for(int y=r[2];y<=r[3];y++) for(int x=r[0];x<=r[1];x++)
				cells[((long long)(x + 1048576) << 42) | ((long long)(y + 1048576) << 21) | (long long)(z + 1048576)]++;
		}
		int most = 1;
		for(const auto& c : cells) most = max(most, c.second);
		for(const auto& c : cells) {
			int x = (int)((c.first >> 42) & 2097151) - 1048576;
			int y = (int)((c.first >> 21) & 2097151) - 1048576;
			int z = (int)(c.first & 2097151) - 1048576;
			float f = (float)(c.second - 1) / max(1, most - 1);
			glColor3f(f, 0.2f, 1.0f - f);
			glm::vec3 lo(x*cell, y*cell, z*cell);
			BoxLines(lo, lo + glm::vec3(cell));
		}
	} else if(debug_view == 2) {
		glColor3f(0.8f, 0.8f, 0.0f);
		for(size_t i=0;i<total_points;i++)
			BoxLines(part_lo[i], part_hi[i]);
	} else if(debug_view == 3) {
		bool have = tested_vt.size() == cand_vt.size()/2 && tested_ee.size() == cand_ee.size()/2;
		for(size_t k=0;k<cand_vt.size();k+=2) {
			int p = cand_vt[k], t = cand_vt[k+1];
			glm::vec3 centre = (X[indices[3*t]] + X[indices[3*t+1]] + X[indices[3*t+2]]) / 3.0f;
			if(have && tested_vt[k/2]) glColor3f(1.0f, 0.5f, 0.0f); else glColor3f(0.3f, 0.2f, 0.1f);
			glVertex3fv(&X[p].x);
			glVertex3fv(&centre.x);
		}
		for(size_t k=0;k<cand_ee.size();k+=2) {
			int e = cand_ee[k], f = cand_ee[k+1];
			glm::vec3 a = 0.5f*(X[edges[2*e]] + X[edges[2*e+1]]), b = 0.5f*(X[edges[2*f]] + X[edges[2*f+1]]);
			if(have && tested_ee[k/2]) glColor3f(1.0f, 0.0f, 1.0f); else glColor3f(0.25f, 0.1f, 0.25f);
			glVertex3fv(&a.x);
			glVertex3fv(&b.x);
		}
	}
	glEnd();
	glEnable(GL_DEPTH_TEST);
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

	startTime = (float)glutGet(GLUT_ELAPSED_TIME);
	currentTime = startTime;

	// get ticks per second
	QueryPerformanceFrequency(&frequency);

	// start timer
	QueryPerformanceCounter(&t1);

	glEnable(GL_DEPTH_TEST);

	InitScene(1);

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

	glPointSize(8);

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

	sprintf_s(info, "FPS: %3.2f, Frame time: %3.1f ms | CCD: %s (c), contacts: %d, frozen: %d | broad: %d rebuild(s) %.1f ms, candidates %d, tested %d | narrow: %.1f ms | debug (d): %s",
			  fps, frameTimeQP, bSelfCollision ? "on" : "off", num_contacts, num_frozen,
			  num_rebuilds, broad_ms, (int)(cand_vt.size() + cand_ee.size())/2, num_tested, narrow_ms, debug_view_names[debug_view]);
	{	//scene progress
		size_t len = strlen(info);
		if(scene == 2)
			snprintf(info + len, sizeof(info) - len, " | cylinder: %.1f turns", cylinder_angle / (2.0f * 3.14159265f));
		else if(scene == 3)
			snprintf(info + len, sizeof(info) - len, " | sphere: %.1f rad/s", SphereSpin(scene_time));
		else if(scene == 5)
			snprintf(info + len, sizeof(info) - len, " | %.1f turns", min(scene_time, TWIST_DURATION) * 2.0f * TWIST_TURNS_PER_SECOND);
	}
	glutSetWindowTitle(info);

	glClear(GL_COLOR_BUFFER_BIT| GL_DEPTH_BUFFER_BIT);
	glLoadIdentity();

	//headlight: a directional light along the view direction, set before the view transform
	GLfloat light_dir[] = {0.0f, 0.0f, 1.0f, 0.0f};
	glLightfv(GL_LIGHT0, GL_POSITION, light_dir);

	//set viewing transformation
	glTranslatef(tx,ty,tz);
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

	//draw the collider of the scene
	glColor3f(0,1,0);
	glPushMatrix();
	if(scene == 1 || scene == 4) {
		glMultMatrixf(glm::value_ptr(ellipsoid));
		glutWireSphere(fRadius, iSlices, iStacks);
	} else if(scene == 2) {
		glTranslatef(cylinder_center.x, cylinder_center.y, cylinder_center.z);
		glRotatef(cylinder_angle * 180.0f / 3.14159265f, 0, 1, 0);
		glTranslatef(0.0f, 0.0f, -0.5f*CYLINDER_LENGTH);
		glutWireCylinder(CYLINDER_RADIUS, CYLINDER_LENGTH, 24, 4);	//along +z from its base
	} else if(scene == 3) {
		glTranslatef(SPHERE_CENTER.x, SPHERE_CENTER.y, SPHERE_CENTER.z);
		glRotatef(sphere_angle * 180.0f / 3.14159265f, 0, 1, 0);	//so the spin is visible
		glutWireSphere(SPHERE_RADIUS, 24, 16);
	}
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
		glColor3f(1,0,0);
		glBegin(GL_POINTS);
			glVertex3f(p.x,p.y,p.z);
		glEnd();
	}

	DrawBroadPhaseDebug();

	//draw the mouse line: from the dragged particle to the mouse position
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
	edges.clear();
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
	glutCreateWindow("GLUT Cloth Demo [Position based Dynamics with continuous collision detection]");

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
