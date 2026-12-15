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

//A simple cloth using explicit Euler integration based on the SIGGRAPH course notes
//"Realtime Physics" http://www.matthiasmueller.info/realtimephysics/coursenotes.pdf.
//This code is intended for beginners  so that they may understand what is required
//to implement a simple cloth simulation.
//
//This code is under BSD license. If you make some improvements,
//or are using this in your research, do let me know and I would appreciate
//if you acknowledge this in your code.
//
//Controls:
//left click on any empty region to rotate, middle click to zoom
//left click and drag any point to drag it.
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
#include <glm/glm.hpp>
#include <glm/gtc/matrix_transform.hpp> //for matrices
#include <glm/gtc/type_ptr.hpp>
#include "cloth_glm.h"	//the cloth data of core/, seen as glm vectors


#pragma comment(lib, "glew32.lib")

using namespace std;
const int width = 1024, height = 1024;

int numX = 20, numY=20;
const size_t total_points = (numX+1)*(numY+1);
float fullsize = 4.0f;
float halfsize = fullsize/2.0f;

float winZ = 0;

float timeStep =  1/60.0f;
float currentTime = 0;
double accumulator = timeStep;
int selected_index = -1;
const int SUBSTEPS = 48;	//48 for ExplicitEuler variants, 24 for SemiImplicit and Verlet. With masses from
							//the fabric weight, edge particles carry half and corners a quarter of the mass
							//of an interior particle, so they vibrate faster and need these small steps.

struct Spring {
	int p1, p2;
	float rest_length;
	float Ks, Kd;
	int type;
};

//Mouse spring: dragging a free particle pulls it towards the mouse with a damped
//spring, so the cloth reacts to the pull instead of the particle being moved
//directly. The two pinned corners are still moved directly.
const float MOUSE_KS = 200.0f;			//stiffness (N/m)
const float MOUSE_KD = -1.0f;			//damping along the spring (negative = damping, as Kd elsewhere)
const float MAX_MOUSE_FORCE = 100.0f;	//limit (N): a huge pull on one particle makes the integration blow up;
										//explicit Euler jitters at larger forces (the whole cloth weighs about 31 N)
Spring mouse_constraint;				//p1: particle pulled by the mouse spring, -1: none
glm::vec3 mouse_position;				//mouse end of the spring

//force of the mouse spring on a particle at x with velocity v
glm::vec3 MouseSpringForce(const glm::vec3& x, const glm::vec3& v) {
	glm::vec3 d = x - mouse_position;
	float len = glm::length(d);
	if (len < 1e-6f)
		return glm::vec3(0);
	glm::vec3 dir = d / len;
	float stretch = len;
	if (stretch > MAX_MOUSE_FORCE / MOUSE_KS)
		stretch = MAX_MOUSE_FORCE / MOUSE_KS;	//(not min(): windows.h defines it as a macro)
	return (-MOUSE_KS * stretch + MOUSE_KD * glm::dot(v, dir)) * dir;
}

vector<Spring> springs;

//The cloth, from core/: particles (positions, velocities and masses as a
//structure of arrays), edges, triangles, bending pairs and pinned particles.
opencloth::Cloth cloth;
opencloth::Vec3Array forces;
opencloth::Vec3Span X, V, F;		//positions, velocities and forces as glm vectors (InitGL)
vector<float>& M = cloth.particles.mass;		//mass of each particle (kg), from FABRIC_GSM
vector<float>& W = cloth.particles.inv_mass;	//inverse mass, 0 for the two pinned corners

int oldX=0, oldY=0;
float rX=15, rY=0;
float tx = 0, ty = 0, tz = -23;
int state =1 ; 
const int GRID_SIZE=10;

const int STRUCTURAL_SPRING = 0;
const int SHEAR_SPRING = 1;
const int BEND_SPRING = 2;
int spring_count=0;

const float DEFAULT_DAMPING = -1.25f;	//air drag per kg of cloth (1/s): like the mass, it grows with the
									//area a particle covers, so every particle slows down at the same rate
float	KsStruct = 500.0f, KdStruct = -1.0f;	//Kd: -1 ExplicitEuler, -0.25 SemiImplicit/Verlet, -2 ImplicitEuler
float	KsShear = 500.0f, KdShear = -1.0f;
float	KsBend = 600.0f, KdBend = -1.0f;
glm::vec3 gravity = glm::vec3(0.0f, -9.81f, 0.0f);	//an acceleration (m/s^2)
//Fabric weight. Real fabric is specified in gsm (grams per square metre): about
//100 for silk or shirting, 150 for a T-shirt, 200 for medium cotton and 300 or
//more for canvas or denim.
//The masses are lumped (opencloth::MakeGrid): every quad of the grid gives a
//quarter of its mass to each of its four corners. An interior particle so carries
//the mass of one quad, an edge particle half of that and a corner particle a
//quarter, and together they weigh exactly as much as the whole cloth.
const float FABRIC_GSM = 200.0f;

GLint viewport[4];
GLdouble MV[16];
GLdouble P[16];

glm::vec3 Up=glm::vec3(0,1,0), Right, viewDir;

LARGE_INTEGER frequency;        // ticks per second
LARGE_INTEGER t1, t2;           // ticks
double frameTimeQP=0;
float frameTime =0 ;

float startTime =0, fps=0;
int totalFrames=0;


char info[MAX_PATH]={0};

glm::mat4 ellipsoid, inverse_ellipsoid;
int iStacks = 30;
int iSlices = 30;
float fRadius = 1;

// Resolve constraint in object space
glm::vec3 center = glm::vec3(0,0,0); //object space center of ellipsoid
float radius = 1;					 //object space radius of ellipsoid

void StepPhysics(float dt);

void AddSpring(int a, int b, float rest_length, float ks, float kd, int type) {
	Spring spring;
	spring.p1=a;
	spring.p2=b;
	spring.Ks=ks;
	spring.Kd=kd;
	spring.type = type;
	spring.rest_length = rest_length;
	springs.push_back(spring);
}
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
		size_t i=0;
		for(i=0;i<total_points;i++) {
			if( glm::distance(X.get(i),pt)<0.1) {
				selected_index = i;
				printf("Intersected at %d\n",i);
				if (W[i] > 0) {
					mouse_constraint.p1 = i;
					mouse_constraint.p2 = -1;

					mouse_position.x = (float)objX;
					mouse_position.y = (float)objY;
					mouse_position.z = (float)objZ;
				}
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
	} else {
		if (mouse_constraint.p1 == -1) {
			float delta = 1500 / abs(tz);
			float valX = (x - oldX) / delta;
			float valY = (oldY - y) / delta;
			if (abs(valX) > abs(valY))
				glutSetCursor(GLUT_CURSOR_LEFT_RIGHT);
			else
				glutSetCursor(GLUT_CURSOR_UP_DOWN); 

			V[selected_index] = glm::vec3(0);
			X[selected_index].x += Right[0] * valX;
			float newValue = X[selected_index].y + Up[1] * valY;
			if (newValue > 0)
				X[selected_index].y = newValue;
			X[selected_index].z += Right[2] * valX + Up[2] * valY;
		}	
		else {
			float delta = 1500 / abs(tz);
			float valX = (x - oldX) / delta;
			float valY = (oldY - y) / delta;
			if (abs(valX) > abs(valY))
				glutSetCursor(GLUT_CURSOR_LEFT_RIGHT);
			else
				glutSetCursor(GLUT_CURSOR_UP_DOWN);
		
			double objX = 0, objY = 0, objZ = 0;
			int window_y = (viewport[3] - y);
			gluUnProject(x, window_y, winZ, MV, P, viewport, &objX, &objY, &objZ);
			mouse_position.x = (float)objX;
			mouse_position.y = (float)objY;
			mouse_position.z = (float)objZ;
			if (mouse_position.y < 0)
				mouse_position.y = 0;	//do not pull the cloth into the floor
		}
	}
	oldX = x;
	oldY = y;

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

void InitGL() {
	mouse_constraint.p1 = -1;
	mouse_constraint.p2 = -1;
	mouse_constraint.type = STRUCTURAL_SPRING;  
	mouse_constraint.Ks = MOUSE_KS;
	mouse_constraint.Kd = MOUSE_KD;
	mouse_constraint.rest_length = 0.0f;

	startTime = (float)glutGet(GLUT_ELAPSED_TIME);
	currentTime = startTime;

	// get ticks per second
    QueryPerformanceFrequency(&frequency);

    // start timer
    QueryPerformanceCounter(&t1);

	glEnable(GL_DEPTH_TEST);

	//the cloth: a fullsize x fullsize grid of numX x numY quads, horizontal at
	//height fullsize+1, held at its two corners on the z = 0 side
	opencloth::GridDesc grid;
	grid.nx = numX; grid.ny = numY;
	grid.size_u = fullsize; grid.size_v = fullsize;
	grid.origin[0] = -halfsize; grid.origin[1] = fullsize + 1; grid.origin[2] = 0;	//u along x, v along z
	grid.gsm = FABRIC_GSM;
	cloth = opencloth::MakeGrid(grid);
	cloth.Pin(0);
	cloth.Pin(numX);
	forces.resize(total_points);
	X = opencloth::Positions(cloth.particles);
	V = opencloth::Velocities(cloth.particles);
	F = opencloth::View(forces);

	glPolygonMode(GL_FRONT_AND_BACK, GL_LINE); 
	glPointSize(5); 
	DisableVSync();

	//springs: structural and shear along the cloth's edges, bend springs between
	//particles two apart
	for (size_t e = 0; e < cloth.num_edges(); e++) {
		const bool shear = (cloth.edge_kind[e] == opencloth::EdgeKind::Shear);
		AddSpring(cloth.edges[2*e], cloth.edges[2*e+1], cloth.edge_rest[e],
			shear ? KsShear : KsStruct, shear ? KdShear : KdStruct, shear ? SHEAR_SPRING : STRUCTURAL_SPRING);
	}
	for (size_t b = 0; b < cloth.num_bending(); b++)
		AddSpring(cloth.bending[3*b], cloth.bending[3*b+1], cloth.bending_rest[b], KsBend, KdBend, BEND_SPRING);

	//create a basic ellipsoid object
	ellipsoid = glm::translate(glm::mat4(1),glm::vec3(0,2,0));
	ellipsoid = glm::rotate(ellipsoid, 45.0f ,glm::vec3(1,0,0));
	ellipsoid = glm::scale(ellipsoid, glm::vec3(fRadius,fRadius,fRadius/2));
	inverse_ellipsoid = glm::inverse(ellipsoid);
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

	sprintf_s(info, "FPS: %3.2f, Frame time (GLUT): %3.4f msecs, Frame time (QP): %3.3f", fps, frameTime, frameTimeQP);
	glutSetWindowTitle(info);

	glClear(GL_COLOR_BUFFER_BIT| GL_DEPTH_BUFFER_BIT);
	glLoadIdentity();

	//set viewing transformation
	glTranslatef(tx, ty, tz);
	glRotatef(rX,1,0,0);
	glRotatef(rY,0,1,0);

	glGetDoublev(GL_MODELVIEW_MATRIX, MV);
	viewDir.x = (float)-MV[2];
	viewDir.y = (float)-MV[6];
	viewDir.z = (float)-MV[10];
	Right = glm::cross(viewDir, Up);

	//draw grid
	DrawGrid();

	//draw ellipsoid
	glColor3f(0,1,0);
	glPushMatrix();
		glMultMatrixf(glm::value_ptr(ellipsoid));
			glutWireSphere(fRadius, iSlices, iStacks);
	glPopMatrix();

	//draw polygons
	glColor3f(1,1,1);
	glBegin(GL_TRIANGLES);
	for(i=0;i<cloth.triangles.size();i+=3) {
		glm::vec3 p1 = X[cloth.triangles[i]];
		glm::vec3 p2 = X[cloth.triangles[i+1]];
		glm::vec3 p3 = X[cloth.triangles[i+2]];
		glVertex3f(p1.x,p1.y,p1.z);
		glVertex3f(p2.x,p2.y,p2.z);
		glVertex3f(p3.x,p3.y,p3.z);
	}
	glEnd();

	//draw points
	glBegin(GL_POINTS);
	for(i=0;i<total_points;i++) {
		glm::vec3 p = X[i];
		int is = (i==selected_index);
		glColor3f((float)!is,(float)is,(float)is);
		glVertex3f(p.x,p.y,p.z);
	}
	glEnd();

	//draw mouse line
	if (mouse_constraint.p1 != -1) {
		glBegin(GL_LINES);
		glColor3f(0, 1, 1);
		glVertex3f(X.x[mouse_constraint.p1], X.y[mouse_constraint.p1], X.z[mouse_constraint.p1]);
		glVertex3f(mouse_position.x, mouse_position.y, mouse_position.z);
		glEnd();
	}

	glutSwapBuffers();
}

void OnShutdown() {
	springs.clear();
}

void ComputeForces() {
	size_t i=0;
	for(i=0;i<total_points;i++) {
		F[i] = glm::vec3(0);

		//add gravity force only for non-fixed points
		if(W[i] > 0)
			F[i] += gravity * M[i];

		//add force due to damping of velocity
		F[i] += DEFAULT_DAMPING*M[i]*V[i];
	}

	//add spring forces
	for(i=0;i<springs.size();i++) {
		int i1 = springs[i].p1;
		int i2 = springs[i].p2;
		glm::vec3 deltaP = X[i1] - X[i2];
		glm::vec3 deltaV = V[i1] - V[i2];
		float dist = glm::length(deltaP);

		float leftTerm = -springs[i].Ks * (dist - springs[i].rest_length);
		float rightTerm = springs[i].Kd * (glm::dot(deltaV, deltaP) / dist);
		glm::vec3 springForce = (leftTerm + rightTerm) * glm::normalize(deltaP);

		if (W[i1] > 0)
			F[i1] += springForce;
		if (W[i2] > 0)
			F[i2] -= springForce;
	}

	//mouse spring: pulls the selected vertex towards the mouse position
	if (mouse_constraint.p1 != -1)
		F[mouse_constraint.p1] += MouseSpringForce(X[mouse_constraint.p1], V[mouse_constraint.p1]);
}


void IntegrateEuler(float deltaTime) {
	size_t i=0;

	for(i=0;i<total_points;i++) {
		glm::vec3 oldV = V[i];
		V[i] += (F[i]*(deltaTime/M[i]));
		X[i]  += deltaTime*oldV;

		if(X[i].y <0) {
			X[i].y = 0;
		}
	}
}

// Midpoint (RK2): evaluate forces at the half-step state, then take the
// full step from the ORIGINAL state using the midpoint derivatives.
void IntegrateMidpointEuler(float deltaTime) {
	
	float halfDeltaT = deltaTime/2.0f;

	size_t i=0;
	opencloth::Vec3Array X0a = opencloth::Snapshot(X), V0a = opencloth::Snapshot(V);
	opencloth::Vec3Span X0 = opencloth::View(X0a), V0 = opencloth::View(V0a);

	for( i=0;i<total_points;i++) {
		X[i] = X0[i] + halfDeltaT * V0[i];
		V[i] = V0[i] + F[i]*(halfDeltaT/M[i]);
	}

	ComputeForces();

	for(i=0;i<total_points;i++) {
		glm::vec3 vMid = V[i];
		V[i] = V0[i] + F[i] * (deltaTime / M[i]);
		X[i] = X0[i] + deltaTime * vMid;

		if(X[i].y <0) {
			X[i].y = 0;
		}
	}
}

// Classic 4th-order Runge-Kutta. Each stage moves the state to its
// evaluation point, recomputes forces there, and the stages are combined
// with weights 1/6, 1/3, 1/3, 1/6.
void IntegrateRK4(float deltaTime) {

	size_t i=0;

	opencloth::Vec3Array X0a = opencloth::Snapshot(X), V0a = opencloth::Snapshot(V);
	opencloth::Vec3Span X0 = opencloth::View(X0a), V0 = opencloth::View(V0a);
	vector<glm::vec3> kx[4], kv[4];
	const float c[3] = { 0.5f, 0.5f, 1.0f };
	 

	for (int s = 0; s < 4; s++) {
		if (s > 0) {
			for (i = 0; i < total_points; i++) {
				X[i] = X0[i] + (c[s - 1] * deltaTime) * kx[s - 1][i];
				V[i] = V0[i] + (c[s - 1] * deltaTime) * kv[s - 1][i];
			}
			ComputeForces();
		}
		kx[s].resize(total_points);
		kv[s].resize(total_points);
		for (i = 0; i < total_points; i++) {
			kx[s][i] = V[i];
			kv[s][i] = F[i] / M[i];
		}
	}

	for (i = 0; i < total_points; i++) {
		X[i] = X0[i] + (deltaTime / 6.0f) * (kx[0][i] + 2.0f * kx[1][i] + 2.0f * kx[2][i] + kx[3][i]);
		V[i] = V0[i] + (deltaTime / 6.0f) * (kv[0][i] + 2.0f * kv[1][i] + 2.0f * kv[2][i] + kv[3][i]);
		if (X[i].y < 0) {
			X[i].y = 0;
		}
	}
}


// Provot's strain limiting: if a spring is stretched beyond the allowed
// length, move its end points back together (a position correction) and
// change their velocities by the same amount per unit time so that the
// velocity stays consistent with the corrected positions.
void ApplyProvotDynamicInverse(float dt) {

	for(size_t i=0;i<springs.size();i++) {
		//check the current lengths of all springs
		glm::vec3 p1 = X[springs[i].p1];
		glm::vec3 p2 = X[springs[i].p2];
		glm::vec3 deltaP = p1-p2;
		float dist = glm::length(deltaP);
		float maxLength = springs[i].rest_length * 1.1f;
		if (dist > maxLength) {
			dist -= maxLength;
			dist /= 2.0f;
			deltaP = glm::normalize(deltaP);
			deltaP *= dist;
			if (W[springs[i].p1] == 0) { 
				X[springs[i].p2] += 2.0f * deltaP;
				V[springs[i].p2] += 2.0f * deltaP / dt;
			}
			else if (W[springs[i].p2] == 0) { 
				X[springs[i].p1] -= 2.0f * deltaP;
				V[springs[i].p1] -= 2.0f * deltaP / dt;
			}
			else { 
				X[springs[i].p1] -= deltaP;
				V[springs[i].p1] -= deltaP / dt;
				X[springs[i].p2] += deltaP;
				V[springs[i].p2] += deltaP / dt;			
			}
		}
	}
}
void EllipsoidCollision() {
	for(size_t i=0;i<total_points;i++) {
		glm::vec4 X_0 = (inverse_ellipsoid*glm::vec4(X.get(i),1));
		glm::vec3 delta0 = glm::vec3(X_0.x, X_0.y, X_0.z) - center;
		float distance = glm::length(delta0);
		if (distance < 1.0f) {
			delta0 = (radius - distance) * delta0 / distance;

			// Transform the delta back to original space
			glm::vec3 delta = glm::vec3(ellipsoid * glm::vec4(delta0, 0.0f));
			X[i] +=  delta ;
			V[i] = glm::vec3(0);
		} 
	}
}

void OnIdle() {

	/*
	//Semi-fixed time stepping
	if ( frameTime > 0.0 )
    {
        const float deltaTime = min( frameTime, timeStep );
        StepPhysics(deltaTime );
        frameTime -= deltaTime;
    }
	*/

	//Fixed time stepping + rendering at different fps
	while ( accumulator >= timeStep )
    {
        StepPhysics(timeStep );
        accumulator -= timeStep;
    }

	glutPostRedisplay();
}

void StepPhysics(float dt ) {
	float h = dt / SUBSTEPS;
	for (int s = 0; s < SUBSTEPS; s++) {
		ComputeForces();

		//for Explicit/Midpoint Euler
		IntegrateEuler(h);

		//for mid-point Euler
		//IntegrateMidpointEuler(h);

		//for RK4
		//IntegrateRK4(h);

		EllipsoidCollision();
		ApplyProvotDynamicInverse(h);
	}
}

int main(int argc, char** argv) {
	
	glutInit(&argc, argv);
	glutInitDisplayMode(GLUT_DOUBLE | GLUT_RGBA | GLUT_DEPTH);
	glutInitWindowSize(width, height);
	glutCreateWindow("GLUT Cloth Demo [Explicit Euler Integration]");

	glutDisplayFunc(OnRender);
	glutReshapeFunc(OnReshape);
	glutIdleFunc(OnIdle);

	glutMouseFunc(OnMouseDown);
	glutMotionFunc(OnMouseMove);

	glutCloseFunc(OnShutdown);

	glewInit();
	InitGL();

	glutMainLoop();
}
