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

//A simple cloth using implicit Euler integration based on the SIGGRAPH course notes
//"Realtime Physics" http://www.matthiasmueller.info/realtimephysics/coursenotes.pdf
//using GLUT,GLEW and GLM libraries. This code is intended for beginners
//so that they may understand what is required to implement implicit integration
//based cloth simulation.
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

#pragma comment(lib, "glew32.lib")

using namespace std;
const int width = 1024, height = 1024;

int numX = 20, numY=20;
const size_t total_points = (numX+1)*(numY+1);
float fullsize = 4.0f;
float halfsize = fullsize/2.0f;

char info[MAX_PATH]={0};

int selected_index = -1;

//Mouse spring: dragging a free particle pulls it towards the mouse with a damped
//spring, so the cloth reacts to the pull instead of the particle being moved
//directly. The two pinned corners are still moved directly.
const float MOUSE_KS = 200.0f;			//stiffness (N/m)
const float MOUSE_KD = -1.0f;			//damping along the spring (negative = damping, as Kd elsewhere)
const float MAX_MOUSE_FORCE = 100.0f;	//limit (N): a huge pull on one particle makes the integration blow up
int mouse_index = -1;					//particle pulled by the mouse spring, -1: none
glm::vec3 mouse_position;				//mouse end of the spring
float mouse_depth = 0;					//window depth of the picked point; the mouse end moves in that plane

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

struct Spring {
	int p1, p2;
	float rest_length;
	float Ks, Kd;
	int type;
};

const float EPS = 0.001f;
const float EPS2 = EPS*EPS;
const int i_max = 10;

glm::mat4 ellipsoid, inverse_ellipsoid;
int iStacks = 30;
int iSlices = 30;
float fRadius = 1;

// Resolve constraint in object space
glm::vec3 center = glm::vec3(0,0,0); //object space center of ellipsoid
float radius = 1;					 //object space radius of ellipsoid


void StepPhysics(float dt);

template<class T>
class LargeVector {
private:
	vector<T> v;

public:

	LargeVector() {

	}
	LargeVector(const LargeVector& other) {
		v.resize(other.v.size());
		memcpy(&v[0], &(other.v[0]), sizeof(other.v[0])*other.v.size());
	}
	void resize(const int size) {
		v.resize(size);
	}
	void clear(bool isIdentity=false) {
		memset(&v[0], 0, sizeof(T)*v.size());
		if(isIdentity) {
			for(size_t i=0;i<v.size();i++) {
				v[i] = T(1);
			}
		}
	}
	size_t size() {
		return v.size();
	}


	T& operator[](int index) {
		return v[index];
	}
	friend LargeVector<glm::vec3> operator*(const LargeVector<glm::mat3> other, const LargeVector<glm::vec3> f );
	friend LargeVector<glm::vec3> operator*(const float f, const LargeVector<glm::vec3> other);
	friend LargeVector<glm::vec3> operator-(const LargeVector<glm::vec3> Va, const LargeVector<glm::vec3> Vb );
	//friend LargeVector<T> operator+(const LargeVector<T> Va, const LargeVector<T> Vb );
	friend LargeVector<glm::vec3> operator+(const LargeVector<glm::vec3> Va, const LargeVector<glm::vec3> Vb );

	friend LargeVector<glm::mat3> operator*(const float f, const LargeVector<glm::mat3> other);
	friend LargeVector<glm::mat3> operator-(const LargeVector<glm::mat3> Va, const LargeVector<glm::mat3> Vb );
	//friend LargeVector<glm::mat3> operator+(const LargeVector<glm::mat3> Va, const LargeVector<glm::mat3> Vb );


	friend LargeVector<glm::vec3> operator/(const float f, const LargeVector<glm::vec3> v );
	friend float dot(const LargeVector<glm::vec3> Va, const LargeVector<glm::vec3> Vb );
};

LargeVector<glm::vec3> operator*(const LargeVector<glm::mat3> other, const LargeVector<glm::vec3> v ) {
	LargeVector<glm::vec3> tmp(v);
	for(size_t i=0;i<v.v.size();i++) {
		tmp.v[i] = other.v[i] * v.v[i];
	}
	return tmp;
}

LargeVector<glm::vec3> operator*(const float f, const LargeVector<glm::vec3> other) {
	LargeVector<glm::vec3> tmp(other);
	for(size_t i=0;i<other.v.size();i++) {
		tmp.v[i] = other.v[i]*f;
	}
	return tmp;
}
LargeVector<glm::mat3> operator*(const float f, const LargeVector<glm::mat3> other) {
	LargeVector<glm::mat3> tmp(other);
	for(size_t i=0;i<other.v.size();i++) {
		tmp.v[i] = other.v[i]*f;
	}
	return tmp;
}
LargeVector<glm::vec3> operator-(const LargeVector<glm::vec3> Va, const LargeVector<glm::vec3> Vb ) {
	LargeVector<glm::vec3> tmp(Va);
	for(size_t i=0;i<Va.v.size();i++) {
		tmp.v[i] = Va.v[i] - Vb.v[i];
	}
	return tmp;
}
LargeVector<glm::mat3> operator-(const LargeVector<glm::mat3> Va, const LargeVector<glm::mat3> Vb ) {
	LargeVector<glm::mat3> tmp(Va);
	for(size_t i=0;i<Va.v.size();i++) {
		tmp.v[i] = Va.v[i] - Vb.v[i];
	}
	return tmp;
}

LargeVector<glm::vec3> operator+(const LargeVector<glm::vec3> Va, const LargeVector<glm::vec3> Vb ) {
	LargeVector<glm::vec3> tmp(Va);
	for(size_t i=0;i<Va.v.size();i++) {
		tmp.v[i] = Va.v[i] + Vb.v[i];
	}
	return tmp;
}

LargeVector<glm::vec3> operator/(const float f, const LargeVector<glm::vec3> v ) {
	LargeVector<glm::vec3> tmp(v);
	for(size_t i=0;i<v.v.size();i++) {
		tmp.v[i] = v.v[i] / f;
	}
	return tmp;
}


float dot(const LargeVector<glm::vec3> Va, const LargeVector<glm::vec3> Vb ) {
	float sum = 0;
	for(size_t i=0;i<Va.v.size();i++) {
		sum += glm::dot(Va.v[i],Vb.v[i]);
	}
	return sum;
} 

vector<GLushort> indices;
vector<Spring> springs;

LargeVector<glm::vec3> X;
LargeVector<glm::vec3> V;
LargeVector<glm::vec3> F;

LargeVector<glm::mat3> df_dx; //  df/dp
LargeVector<glm::vec3> dc_dp; //  df/dp

vector<glm::vec3> deltaP2; 

glm::mat3 I=glm::mat3(1);//identity matrix


vector<float> C; //for implicit integration
vector<float> C_Dot; //for implicit integration


int oldX=0, oldY=0;
float rX=15, rY=0;
int state =1 ;
float dist=-23;
const int GRID_SIZE=10;

const int STRUCTURAL_SPRING = 0;
const int SHEAR_SPRING = 1;
const int BEND_SPRING = 2;
int spring_count=0;


const float DEFAULT_DAMPING =  -0.0125f;
float	KsStruct = 500.f,KdStruct = -2.f;
float	KsShear = 500.f,KdShear = -2.f;
float	KsBend = 600.f,KdBend = -2.f;
glm::vec3 gravity=glm::vec3(0.0f,-9.81f,0.0f);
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

float timeStep =  1/60.0f;
float currentTime = 0;
double accumulator = timeStep;

LARGE_INTEGER frequency;        // ticks per second
LARGE_INTEGER t1, t2;           // ticks
double frameTimeQP=0;
float frameTime =0 ;


GLint viewport[4];
GLdouble MV[16];
GLdouble P[16];

glm::vec3 Up=glm::vec3(0,1,0), Right, viewDir;
float startTime =0, fps=0;
int totalFrames=0;



void AddSpring(int a, int b, float ks, float kd, int type) {
	Spring spring;
	spring.p1=a;
	spring.p2=b;
	spring.Ks=ks;
	spring.Kd=kd;
	spring.type = type;
	glm::vec3 deltaP = X[a]-X[b];
	spring.rest_length = sqrt(glm::dot(deltaP, deltaP));
	springs.push_back(spring);
}
void OnMouseDown(int button, int s, int x, int y)
{
	if (s == GLUT_DOWN)
	{
		oldX = x;
		oldY = y;
		int window_y = (height - y);
		float norm_y = float(window_y)/float(height/2.0);
		int window_x = x ;
		float norm_x = float(window_x)/float(width/2.0);

		float winZ=0;
		glReadPixels( x, height-y, 1, 1, GL_DEPTH_COMPONENT, GL_FLOAT, &winZ );
		if(winZ==1)
			winZ=0;
		double objX=0, objY=0, objZ=0;
		gluUnProject(window_x,window_y, winZ,  MV,  P, viewport, &objX, &objY, &objZ);
		glm::vec3 pt(objX,objY, objZ);
		size_t i=0;
		for(i=0;i<total_points;i++) {
			if( glm::distance(X[i],pt)<0.1) {
				selected_index = i;
				if (i != 0 && i != numX) {	//free particle: pull it with the mouse spring
					mouse_index = (int)i;
					mouse_position = X[i];
					mouse_depth = winZ;
				}
				printf("Intersected at %d\n",i);
				break;
			}
		}
	}

	if(button == GLUT_MIDDLE_BUTTON)
		state = 0;
	else
		state = 1;

	if(s==GLUT_UP) {
		selected_index= -1;
		mouse_index = -1;
		glutSetCursor(GLUT_CURSOR_INHERIT);
	}
}

void OnMouseMove(int x, int y)
{
	if(selected_index == -1) {
		if (state == 0)
			dist *= (1 + (y - oldY)/60.0f);
		else
		{
			rY += (x - oldX)/5.0f;
			rX += (y - oldY)/5.0f;
		}
	} else if (mouse_index != -1) {
		//move only the mouse end of the spring, in the plane of the picked point;
		//the spring force then moves the particle
		double objX = 0, objY = 0, objZ = 0;
		gluUnProject(x, viewport[3] - y, mouse_depth, MV, P, viewport, &objX, &objY, &objZ);
		mouse_position = glm::vec3((float)objX, (float)objY, (float)objZ);
		if (mouse_position.y < 0)
			mouse_position.y = 0;	//do not pull the cloth into the ground
	} else {
		float delta = 1500/abs(dist);
		float valX = (x - oldX)/delta;
		float valY = (oldY - y)/delta;
		if(abs(valX)>abs(valY))
			glutSetCursor(GLUT_CURSOR_LEFT_RIGHT);
		else
			glutSetCursor(GLUT_CURSOR_UP_DOWN);

		V[selected_index] = glm::vec3(0);
		X[selected_index].x += Right[0]*valX ;
		float newValue = X[selected_index].y+Up[1]*valY;
		if(newValue>0)
			X[selected_index].y = newValue;
		X[selected_index].z += Right[2]*valX + Up[2]*valY;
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
	startTime = (float)glutGet(GLUT_ELAPSED_TIME);
	currentTime = startTime;

	// get ticks per second
    QueryPerformanceFrequency(&frequency);

    // start timer
    QueryPerformanceCounter(&t1);



	glEnable(GL_DEPTH_TEST);
	int i=0, j=0, count=0;
	int l1=0, l2=0;
	int v = numY+1;
	int u = numX+1;

	indices.resize( numX*numY*2*3);

	X.resize(total_points);
	V.resize(total_points);
	F.resize(total_points);
	ComputeMasses();
	 
	//fill in positions
	for( j=0;j<=numY;j++) {
		for( i=0;i<=numX;i++) {
			X[count++] = glm::vec3( ((float(i)/(u-1)) *2-1)* halfsize, fullsize+1, ((float(j)/(v-1) )* fullsize));
		}
	}

	//fill in velocities

	memset(&(V[0].x),0,total_points*sizeof(glm::vec3));

	//fill in indices
	GLushort* id=&indices[0];
	for (i = 0; i < numY; i++) {
		for (j = 0; j < numX; j++) {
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

	glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);
	//glPolygonMode(GL_BACK, GL_LINE);
	glPointSize(5);

	DisableVSync();

	//setup springs
	// Horizontal
	for (l1 = 0; l1 < v; l1++)	// v
		for (l2 = 0; l2 < (u - 1); l2++) {
			AddSpring((l1 * u) + l2,(l1 * u) + l2 + 1,KsStruct,KdStruct,STRUCTURAL_SPRING);
		}

	// Vertical
	for (l1 = 0; l1 < (u); l1++)
		for (l2 = 0; l2 < (v - 1); l2++) {
			AddSpring((l2 * u) + l1,((l2 + 1) * u) + l1,KsStruct,KdStruct,STRUCTURAL_SPRING);
		}


	// Shearing Springs
	for (l1 = 0; l1 < (v - 1); l1++)
		for (l2 = 0; l2 < (u - 1); l2++) {
			AddSpring((l1 * u) + l2,((l1 + 1) * u) + l2 + 1,KsShear,KdShear,SHEAR_SPRING);
			AddSpring(((l1 + 1) * u) + l2,(l1 * u) + l2 + 1,KsShear,KdShear,SHEAR_SPRING);
		}


	// Bend Springs
	for (l1 = 0; l1 < (v); l1++) {
		for (l2 = 0; l2 < (u - 2); l2++) {
			AddSpring((l1 * u) + l2,(l1 * u) + l2 + 2,KsBend,KdBend,BEND_SPRING);
		}
		AddSpring((l1 * u) + (u - 3),(l1 * u) + (u - 1),KsBend,KdBend,BEND_SPRING);
	}
	for (l1 = 0; l1 < (u); l1++) {
		for (l2 = 0; l2 < (v - 2); l2++) {
			AddSpring((l2 * u) + l1,((l2 + 2) * u) + l1,KsBend,KdBend,BEND_SPRING);
		}
		AddSpring(((v - 3) * u) + l1,((v - 1) * u) + l1,KsBend,KdBend,BEND_SPRING);
	} 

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
	//accumulator += frameTime;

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
	glTranslatef(0,0,dist);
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
	for(i=0;i<indices.size();i+=3) {
		glm::vec3 p1 = X[indices[i]];
		glm::vec3 p2 = X[indices[i+1]];
		glm::vec3 p3 = X[indices[i+2]];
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

	//draw the mouse spring
	if (mouse_index != -1) {
		glBegin(GL_LINES);
		glColor3f(0, 1, 1);
		glVertex3f(X[mouse_index].x, X[mouse_index].y, X[mouse_index].z);
		glVertex3f(mouse_position.x, mouse_position.y, mouse_position.z);
		glEnd();
	}

	glutSwapBuffers();
}

void OnShutdown() {
	X.clear();
	V.clear();  
	F.clear();
	springs.clear();
	indices.clear();
}

void ComputeForces() {
	size_t i=0;

	for(i=0;i<total_points;i++) {
		F[i] = glm::vec3(0);

		//add gravity force
		if(i!=0 && i!=( numX)	)
			F[i] += gravity*M[i]; 
	}

	for(i=0;i<springs.size();i++) {
		glm::vec3 p1 = X[springs[i].p1];
		glm::vec3 p2 = X[springs[i].p2];
		glm::vec3 v1 = V[springs[i].p1];
		glm::vec3 v2 = V[springs[i].p2];
		glm::vec3 deltaP = p1-p2;
		glm::vec3 deltaV = v1-v2;
		float dist = glm::length(deltaP); 
	
		float leftTerm = -springs[i].Ks * (dist-springs[i].rest_length);
		float rightTerm = springs[i].Kd * (glm::dot(deltaV, deltaP)/dist);
		glm::vec3 springForce = (leftTerm + rightTerm)*glm::normalize(deltaP);

		if(springs[i].p1 != 0 && springs[i].p1 != numX)
			F[springs[i].p1] += springForce;
		if(springs[i].p2 != 0 && springs[i].p2 != numX )
			F[springs[i].p2] -= springForce;
	}

	//mouse spring
	if (mouse_index != -1)
		F[mouse_index] += MouseSpringForce(X[mouse_index], V[mouse_index]);
}

// Implicit (backward) Euler, velocity form, linearised once per step:
//   (M - h*D - h^2*K) v_new = M*v + h*f - h*D*v
// K = df/dx and D = df/dv. Every spring (a,b) contributes a 3x3 block J that is
// added to the diagonal blocks (a,a) and (b,b) and subtracted from the
// off-diagonal blocks (a,b) and (b,a), so A is a sparse block matrix with one
// row per PARTICLE (not per spring). A is applied matrix-free in MultiplyA.
vector<glm::mat3> Kx_s, Kv_s;	//per spring: df_a/dx_a and df_a/dv_a
vector<glm::mat3> A_diag;		//per particle: diagonal 3x3 blocks of A
vector<glm::vec3> cg_b, cg_r, cg_d, cg_q, cg_x;
const int cg_max_iterations = 50;

inline bool IsFixedPoint(size_t i) { return i == 0 || i == (size_t)numX; }

inline float Dot(const vector<glm::vec3>& a, const vector<glm::vec3>& b) {
	float sum = 0;
	for (size_t i = 0; i < a.size(); i++) sum += glm::dot(a[i], b[i]);
	return sum;
}

// y = A*x, with the rows (and so the motion) of the fixed points filtered out
void MultiplyA(float h, const vector<glm::vec3>& x, vector<glm::vec3>& y) {
	for (size_t i = 0; i < total_points; i++)
		y[i] = A_diag[i] * x[i];
	for (size_t s = 0; s < springs.size(); s++) {
		int a = springs[s].p1, b = springs[s].p2;
		glm::mat3 off = h * Kv_s[s] + h * h * Kx_s[s];	//block (a,b) = block (b,a) of A
		y[a] += off * x[b];
		y[b] += off * x[a];
	}
	for (size_t i = 0; i < total_points; i++)
		if (IsFixedPoint(i)) y[i] = glm::vec3(0);
}

//Jacobians of MouseSpringForce: Kx = df/dx, Kv = df/dv
void MouseSpringJacobians(const glm::vec3& x, glm::mat3& Kx, glm::mat3& Kv) {
	glm::vec3 d = x - mouse_position;
	float len = glm::length(d);
	if (len < 1e-6f) {
		Kx = glm::mat3(-MOUSE_KS);	//-Ks * identity
		Kv = glm::mat3(0.0f);
		return;
	}
	glm::vec3 dir = d / len;
	glm::mat3 nnT = glm::outerProduct(dir, dir);
	if (len * MOUSE_KS <= MAX_MOUSE_FORCE)
		Kx = glm::mat3(-MOUSE_KS);	//zero rest length: -Ks * identity
	else	//limited force: constant magnitude, only its direction changes
		Kx = -(MAX_MOUSE_FORCE / len) * (glm::mat3(1.0f) - nnT);
	Kv = MOUSE_KD * nnT;
}

void IntegrateImplicit(float deltaTime) {
	const float h = deltaTime;
	const size_t n = total_points;
	const size_t ns = springs.size();
	Kx_s.resize(ns); Kv_s.resize(ns);
	A_diag.resize(n);
	cg_b.resize(n); cg_r.resize(n); cg_d.resize(n); cg_q.resize(n); cg_x.resize(n);

	//per-spring Jacobians
	for (size_t s = 0; s < ns; s++) {
		glm::vec3 d = X[springs[s].p1] - X[springs[s].p2];
		float l = glm::length(d);
		if (l < 1e-6f) { Kx_s[s] = glm::mat3(0.0f); Kv_s[s] = glm::mat3(0.0f); continue; }
		glm::vec3 nrm = d / l;
		glm::mat3 nnT = glm::outerProduct(nrm, nrm);
		float t = 1.0f - springs[s].rest_length / l;
		if (t < 0.0f) t = 0.0f;	//drop this term under compression so A stays positive definite
		Kx_s[s] = -springs[s].Ks * (nnT + t * (I - nnT));
		Kv_s[s] = springs[s].Kd * nnT;	//Kd is negative in this code, so this damps
	}

	//assemble the diagonal of A and the right hand side b = M*v + h*f - h*D*v
	for (size_t i = 0; i < n; i++)
	{
		A_diag[i] = glm::mat3(1.0f) * M[i];
		cg_b[i] = M[i] * V[i] + h * F[i];
	}
	for (size_t s = 0; s < ns; s++) {
		int a = springs[s].p1, b = springs[s].p2;
		glm::mat3 blk = h * Kv_s[s] + h * h * Kx_s[s];
		A_diag[a] -= blk;
		A_diag[b] -= blk;
		glm::vec3 Dv = Kv_s[s] * (V[a] - V[b]);
		cg_b[a] -= h * Dv;
		cg_b[b] += h * Dv;
	}
	//the mouse spring is treated implicitly like the cloth springs; the mouse end
	//is not a particle, so it only adds to the diagonal block of its particle
	if (mouse_index != -1) {
		glm::mat3 Kx, Kv;
		MouseSpringJacobians(X[mouse_index], Kx, Kv);
		A_diag[mouse_index] -= h * Kv + h * h * Kx;
		cg_b[mouse_index] -= h * (Kv * V[mouse_index]);
	}
	for (size_t i = 0; i < n; i++)
		if (IsFixedPoint(i)) cg_b[i] = glm::vec3(0);

	//conjugate gradient, starting from the current velocity
	for (size_t i = 0; i < n; i++)
		cg_x[i] = IsFixedPoint(i) ? glm::vec3(0) : V[i];
	MultiplyA(h, cg_x, cg_q);
	for (size_t i = 0; i < n; i++) {
		cg_r[i] = cg_b[i] - cg_q[i];
		cg_d[i] = cg_r[i]; 
	}
	float delta_new = Dot(cg_r, cg_r);
	const float delta0 = Dot(cg_b, cg_b);
	for (int it = 0; it < cg_max_iterations && delta_new > EPS2 * delta0; it++) {
		MultiplyA(h, cg_d, cg_q);
		float alpha = delta_new / Dot(cg_d, cg_q);
		for (size_t i = 0; i < n; i++) { 
			cg_x[i] += alpha * cg_d[i]; cg_r[i] -= alpha * cg_q[i]; }
		float delta_old = delta_new;
		delta_new = Dot(cg_r, cg_r);
		float beta = delta_new / delta_old;
		for (size_t i = 0; i < n; i++) 
			cg_d[i] = cg_r[i] + beta * cg_d[i];
	}

	for (size_t i = 0; i < n; i++) {
		V[i] = cg_x[i];
		X[i] += h * V[i];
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

	for (size_t i = 0; i < springs.size(); i++) {
		//check the current lengths of all springs
		glm::vec3 p1 = X[springs[i].p1];
		glm::vec3 p2 = X[springs[i].p2];
		glm::vec3 deltaP = p1 - p2;
		float dist = glm::length(deltaP);
		float maxLength = springs[i].rest_length * 1.1f;
		if (dist > maxLength) {
			dist -= maxLength;
			dist /= 2.0f;
			deltaP = glm::normalize(deltaP);
			deltaP *= dist;
			if (springs[i].p1 == 0 || springs[i].p1 == numX) {
				X[springs[i].p2] += 2.0f * deltaP;
				V[springs[i].p2] += 2.0f * deltaP / dt;
			}
			else if (springs[i].p2 == 0 || springs[i].p2 == numX) {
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
		glm::vec4 X_0 = (inverse_ellipsoid*glm::vec4(X[i],1));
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
	ComputeForces();
		IntegrateImplicit(dt);
		EllipsoidCollision();
	ApplyProvotDynamicInverse(dt);
}

int main(int argc, char** argv) {
	
	glutInit(&argc, argv);
	glutInitDisplayMode(GLUT_DOUBLE | GLUT_RGBA | GLUT_DEPTH);
	glutInitWindowSize(width, height);
	glutCreateWindow("GLUT Cloth Demo [Implicit Euler Integration]");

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
