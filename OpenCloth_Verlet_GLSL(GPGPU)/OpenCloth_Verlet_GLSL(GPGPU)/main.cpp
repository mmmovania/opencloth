
//A simple cloth using Verlet integration based on the SIGGRAPH course notes
//"Realtime Physics" http://www.matthiasmueller.info/realtimephysics/coursenotes.pdf
//using GLUT,GLEW and GLM libraries. This code is intended for beginners 
//so that they may understand what is required to do Verlet integration
//based cloth simulation. There are two modes in this code:
// 1) CPU mode whereby the Verlet integration is carried out on the CPU as in an 
//    earlier code.
// 2) GPU mode whereby the Verlet integration is carried out on the GPU using the GPGPU
//    approach with GLSL as given in this (http://wwwcg.in.tum.de/Research/data/Publications/simpra05.pdf) 
//    paper. We adopt the point centric approach. Refer to the original paper for details.
//
//This code is under BSD license. If you make some improvements,
//or are using this in your research, do let me know and I would appreciate
//if you acknowledge this in your code.
//
//Controls:
//   Spacebar to toggle btw the two modes i.e. CPU and GPU
//   left click on any empty region to rotate, middle click to zoom 
//   left click and drag any point to drag it.
//
//Author: Movania Muhammad Mobeen 
//Email : mova0002@e.ntu.edu.sg 

#include <GL/glew.h>
#ifdef _WIN32
#include <GL/wglew.h>
#endif
#include "portable.h"	//timer and the few other Windows functions on Linux and macOS
#include <GL/freeglut.h>
#include "GLSLShader.h"
#include <vector>
#include <glm/glm.hpp>
#include <glm/gtc/matrix_transform.hpp> //for matrices
#include <glm/gtc/type_ptr.hpp>
#include "cloth_glm.h"	//the cloth data of core/, seen as glm vectors

#include <cassert>

using namespace std;  
#pragma comment(lib, "glew32.lib")

#define CHECK_GL_ERRORS assert(glGetError()==GL_NO_ERROR);

const int width = 1024, height = 1024;

int numX = 63, numY=63;
const size_t total_points = (numX+1)*(numY+1);
int sizeX = 4, 
	sizeY = 4;
float hsize = sizeX/2.0f;

int selected_index = -1;

//Mouse spring: dragging a free particle pulls it towards the mouse with a damped
//spring, so the cloth reacts to the pull instead of the particle being moved
//directly. The two pinned corners are still moved directly. In the GPU modes the
//spring force is added by the shader / kernel, which get the mouse position each frame.
const float MOUSE_KS = 200.0f;			//stiffness (N/m)
const float MOUSE_KD = -0.1f;			//damping along the spring (negative = damping); low, since a
										//corner particle of this fine grid weighs only 0.2 g
const float MAX_MOUSE_FORCE = 300.0f;	//limit (N): a huge pull on one particle makes the integration blow up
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

enum Mode {CPU, GPU};

struct Spring {
	int p1, p2;
	float rest_length;
	float Ks, Kd;
	int type;
};

Mode current_mode = GPU;
vector<Spring> springs;

//The cloth, from core/: particles (positions and masses as a structure of
//arrays), edges, triangles, bending pairs and pinned particles. The CPU mode
//works on it directly; the GPU mode gets the positions packed as RGBA floats
//(PackPositions) and keeps its own copy in textures.
opencloth::Cloth cloth;
opencloth::Vec3Array X_last_data, F_data;
opencloth::Vec3Span X, X_last, F;	//as glm vectors (InitGL)
vector<float>& W = cloth.particles.inv_mass;	//inverse mass, 0 for the two pinned corners

int oldX=0, oldY=0;
float rX=15, rY=0;
int state =1 ;
float dist=-23;
const int GRID_SIZE=10;

const int STRUCTURAL_SPRING = 0;
const int SHEAR_SPRING = 1;
const int BEND_SPRING = 2;
int spring_count=0;

char info[MAX_PATH]={0};

const float DEFAULT_DAMPING = -1.25f;	//air drag per kg of cloth (1/s): like the mass, it grows with the
									//area a particle covers, so every particle slows down at the same rate
float	KsStruct = 500.0f, KdStruct = -0.05f;	//same stiffness (N/m) as the CPU demos; the damping is
float	KsShear = 500.0f, KdShear = -0.05f;		//lower because the particles of this finer grid are
float	KsBend = 600.0f, KdBend = -0.05f;		//much lighter (0.8 g), and explicit damping this strong
													//on so little mass would need even smaller steps
glm::vec3 gravity = glm::vec3(0.0f, -9.81f, 0.0f);	//an acceleration (m/s^2)
//Fabric weight. Real fabric is specified in gsm (grams per square metre): about
//100 for silk or shirting, 150 for a T-shirt, 200 for medium cotton and 300 or
//more for canvas or denim.
const float FABRIC_GSM = 200.0f;
//mass of an interior particle (kg): the fabric weight times the area of one quad.
//With lumped masses, particles on an edge carry half of it and the corners a
//quarter (see ParticleMass); the shader and the kernels work it out the same way.
const float mass = FABRIC_GSM / 1000.0f * ((float)sizeX / numX) * ((float)sizeY / numY);

//lumped mass of particle i (kg)
float ParticleMass(int i) {
	int ix = i % (numX + 1), iy = i / (numX + 1);
	float m = mass;
	if (ix == 0 || ix == numX) m *= 0.5f;
	if (iy == 0 || iy == numY) m *= 0.5f;
	return m;
}

float timeStep =  1.0f/60.0f;
//Verlet is only conditionally stable, so every 1/60 s step is split into
//SUBSTEPS smaller steps. The CPU path and the GLSL path use the same substep,
//so both modes move at the same (real time) speed.
const int SUBSTEPS = 48;	//the particles of this 64x64 grid are light (0.8 g, corners 0.2 g),
							//so Verlet needs these small steps to stay stable
float currentTime = 0;
double accumulator = timeStep;

GLint viewport[4];
GLdouble MV[16];
GLdouble P[16];

glm::vec3 Up=glm::vec3(0,1,0), Right, viewDir;

LARGE_INTEGER frequency;        // ticks per second
LARGE_INTEGER t1, t2;           // ticks
double frameTimeQP=0;
float frameTime =0 ;
int texture_size_x=0;
int texture_size_y=0;

float startTime =0, fps=0 ;
int totalFrames=0;

glm::mat4 ellipsoid, inverse_ellipsoid;
int iStacks = 30;
int iSlices = 30;
float fRadius = 1;

// Resolve constraint in object space
glm::vec3 center = glm::vec3(0,0,0); //object space center of ellipsoid
float radius = 1;					 //object space radius of ellipsoid


GLSLShader verletShader, renderShader, strainShader;
GLuint fboID[2];
GLuint attachID[4];
int readID=0, writeID = 1;

//GPU strain limiting: Jacobi passes after every Verlet pass. The summed
//corrections are halved, because adding them at full strength overshoots
//and the cloth explodes.
const int   STRAIN_ITERATIONS = 2;
const float STRAIN_RELAX = 1.0f;	//the full averaged correction (see shaders/strain.fs)

GLuint vboID;
GLenum mrt[] = { GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1};


size_t i=0;
GLfloat vRed[4]={1,0,0,1};
GLfloat vWhite[4]={1,1,1,1};

//positions as RGBA floats (w = 1), the layout of the GPU's textures and VBO
vector<glm::vec4> PackPositions(const opencloth::Vec3Span& P) {
	vector<glm::vec4> packed(P.size());
	for (size_t k = 0; k < P.size(); k++)
		packed[k] = glm::vec4(P.x[k], P.y[k], P.z[k], 1.0f);
	return packed;
}

void InitFBO() { 
	const vector<glm::vec4> packed[2] = { PackPositions(X), PackPositions(X_last) };	//current and previous positions
	glGenTextures(4, attachID);
	glGenFramebuffers(2, fboID);
	
	for(int j=0;j<2;j++) {
		glBindFramebuffer(GL_DRAW_FRAMEBUFFER, fboID[j]);	
		printf("FBO %d has textures: ", j);
		for(int i=0;i<2;i++) {
			glBindTexture(GL_TEXTURE_2D, attachID[i+2*j]);
			
			glPixelStorei(GL_UNPACK_ALIGNMENT,1);	//not needed here since our data is 32 bits aligned but added here 
													//for consistency
			glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
			glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
			glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP);
			glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP);
			glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA32F, texture_size_x, texture_size_y, 0, GL_RGBA, GL_FLOAT, &packed[i][0].x);
			
			glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, mrt[i],	GL_TEXTURE_2D, attachID[i+2*j], 0);			 
			printf(" %d ", i+ 2*j);
		}
		printf("attached\n");
	}
	 
	 
	GLenum status = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER);
	if (status == GL_FRAMEBUFFER_COMPLETE ) {
		printf("FBO setup succeeded.");
	} else {
		printf("Problem with FBO setup.");
	}
	
	glBindFramebuffer(GL_DRAW_FRAMEBUFFER, 0);
	CHECK_GL_ERRORS
}

void StepPhysics(float dt );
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
		if(current_mode == CPU) {
			for(i=0;i<total_points;i++) {			 
				if( glm::distance(X.get(i),pt)<0.1) {
					selected_index = i;
					if (W[i] > 0) {	//free particle: pull it with the mouse spring
						mouse_index = (int)i;
						mouse_position = glm::vec3(X[i].x, X[i].y, X[i].z);
						mouse_depth = winZ;
					}
					printf("Intersected at %d\n",i);
					break;
				}
			}
		} else {
			glBindBuffer(GL_ARRAY_BUFFER, vboID);
			glm::vec4* ptr = (glm::vec4*)glMapBuffer(GL_ARRAY_BUFFER, GL_READ_ONLY);
			// if the pointer is valid(mapped), update VBO
			if(ptr) {
				for(i=0;i<total_points;i++) {
					if( glm::distance(glm::vec3(ptr[i].x, ptr[i].y, ptr[i].z),pt)<0.1) {
						selected_index = i;
						if (W[i] > 0) {	//free particle: pull it with the mouse spring
							mouse_index = (int)i;
							mouse_position = glm::vec3(ptr[i].x, ptr[i].y, ptr[i].z);
							mouse_depth = winZ;
						}
						printf("Intersected at %d\n",i);
						break;
					}
				}
				glUnmapBuffer(GL_ARRAY_BUFFER); // unmap it after use
			}	
			glBindBuffer(GL_ARRAY_BUFFER, 0);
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

		if(current_mode==CPU) {
			X[selected_index].x += Right[0]*valX ;
			float newValue = X[selected_index].y+Up[1]*valY;
			if(newValue>0)
				X[selected_index].y = newValue;
			X[selected_index].z += Right[2]*valX + Up[2]*valY;		
			X_last[selected_index] = X[selected_index];
		} else { 
			//the VBO holds the latest GPU positions; RenderGPU leaves no buffer
			//bound, so bind it here (mapping with nothing bound returns NULL)
			glBindBuffer(GL_ARRAY_BUFFER, vboID);
			glm::vec4* ptr = (glm::vec4*)glMapBuffer(GL_ARRAY_BUFFER, GL_READ_ONLY);
			glm::vec4 newVal;
			bool mapped = (ptr != NULL);
			if (mapped) {
				newVal = ptr[selected_index];	//copy before unmapping, ptr is invalid afterwards
				glUnmapBuffer(GL_ARRAY_BUFFER);
			}
			glBindBuffer(GL_ARRAY_BUFFER, 0);

			if (mapped) {
				newVal.x += Right[0] * valX;
				float newValue = newVal.y + Up[1] * valY;
				if (newValue > 0)
					newVal.y = newValue;
				newVal.z += Right[2] * valX + Up[2] * valY;
				newVal.w = 1;

				//write the new position into both the current and the previous
				//position textures, so the dragged point has zero velocity
				int xoff = selected_index % texture_size_x;
				int yoff = selected_index / texture_size_x;

				glBindTexture(GL_TEXTURE_2D, attachID[2 * readID]);
				glTexSubImage2D(GL_TEXTURE_2D, 0, xoff, yoff, 1, 1, GL_RGBA, GL_FLOAT, &newVal[0]);

				glBindTexture(GL_TEXTURE_2D, attachID[2 * readID + 1]);
				glTexSubImage2D(GL_TEXTURE_2D, 0, xoff, yoff, 1, 1, GL_RGBA, GL_FLOAT, &newVal[0]);
				glBindTexture(GL_TEXTURE_2D, 0);
			}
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

void InitVBO(){
	const int size = texture_size_x*texture_size_y*4*sizeof(float);
	glGenBuffers(1, &vboID);
	glBindBuffer(GL_ARRAY_BUFFER, vboID);
	const vector<glm::vec4> packed = PackPositions(X);
	glBufferData(GL_ARRAY_BUFFER, size, &packed[0].x, GL_DYNAMIC_DRAW);	//start with the initial positions
	glBindBuffer(GL_ARRAY_BUFFER, 0);
}

GLuint t_query;
GLuint64 elapsed_time;
float delta_time=0;

void InitGL() { 
	texture_size_x =  numX+1;
	texture_size_y =  numY+1;
	CHECK_GL_ERRORS

	glGenQueries(1, &t_query);

	renderShader.LoadFromFile(GL_VERTEX_SHADER, "shaders/render.vs");
	renderShader.LoadFromFile(GL_FRAGMENT_SHADER, "shaders/render.fs");
	renderShader.CreateAndLinkProgram();
	renderShader.Use();
		renderShader.AddUniform("color"); 
		renderShader.AddUniform("selected_index"); 
	renderShader.UnUse(); 
	CHECK_GL_ERRORS

	verletShader.LoadFromFile(GL_VERTEX_SHADER, "shaders/verlet.vs");
	verletShader.LoadFromFile(GL_FRAGMENT_SHADER, "shaders/verlet.fs");
	verletShader.CreateAndLinkProgram();
	verletShader.Use();		 		 	
		verletShader.AddUniform("X");				glUniform1i(verletShader("X"),0);		//current position sampler
		verletShader.AddUniform("X_last");			glUniform1i(verletShader("X_last"),1);	//previous position sampler
		verletShader.AddUniform("DEFAULT_DAMPING");	glUniform1f(verletShader("DEFAULT_DAMPING"),DEFAULT_DAMPING);
		verletShader.AddUniform("mass");			glUniform1f(verletShader("mass"),mass);
		verletShader.AddUniform("gravity");			glUniform3fv(verletShader("gravity"),1,&gravity.x);
		verletShader.AddUniform("dt");				glUniform1f(verletShader("dt"),timeStep/SUBSTEPS);
		verletShader.AddUniform("texsize_x");		glUniform1f(verletShader("texsize_x"),float(texture_size_x));
		verletShader.AddUniform("texsize_y");		glUniform1f(verletShader("texsize_y"),float(texture_size_y));
		verletShader.AddUniform("KsStruct");		glUniform1f(verletShader("KsStruct"),KsStruct);
		verletShader.AddUniform("KdStruct");		glUniform1f(verletShader("KdStruct"),KdStruct);
		verletShader.AddUniform("KsShear");			glUniform1f(verletShader("KsShear"),KsShear);
		verletShader.AddUniform("KdShear");			glUniform1f(verletShader("KdShear"),KdShear);
		verletShader.AddUniform("KsBend");			glUniform1f(verletShader("KsBend"),KsBend);
		verletShader.AddUniform("KdBend");			glUniform1f(verletShader("KdBend"),KdBend);		
		verletShader.AddUniform("inv_cloth_size");	glUniform2f(verletShader("inv_cloth_size"),float(sizeX)/numX,float(sizeY)/numY);		
		verletShader.AddUniform("step");			glUniform2f(verletShader("step"),1.0f/(texture_size_x-1.0f),1.0f/(texture_size_y-1.0f));
		verletShader.AddUniform("ellipsoid_xform");	glUniformMatrix4fv(verletShader("ellipsoid_xform"), 1, GL_FALSE, glm::value_ptr(ellipsoid));			
		verletShader.AddUniform("inv_ellipsoid");	glUniformMatrix4fv(verletShader("inv_ellipsoid"), 1, GL_FALSE, glm::value_ptr(inverse_ellipsoid));			
		verletShader.AddUniform("ellipsoid");		glUniform4f(verletShader("ellipsoid"),center.x, center.y, center.z, radius);
		verletShader.AddUniform("mouse");			glUniform4f(verletShader("mouse"), 0, 0, 0, -1);	//(position, index of the dragged particle or -1)
		verletShader.AddUniform("mouse_spring");	glUniform3f(verletShader("mouse_spring"), MOUSE_KS, MOUSE_KD, MAX_MOUSE_FORCE);
	verletShader.UnUse();

	strainShader.LoadFromFile(GL_VERTEX_SHADER, "shaders/verlet.vs");	//same full screen pass vertex shader
	strainShader.LoadFromFile(GL_FRAGMENT_SHADER, "shaders/strain.fs");
	strainShader.CreateAndLinkProgram();
	strainShader.Use();
		strainShader.AddUniform("X");				glUniform1i(strainShader("X"), 0);
		strainShader.AddUniform("X_last");			glUniform1i(strainShader("X_last"), 1);
		strainShader.AddUniform("texsize_x");		glUniform1f(strainShader("texsize_x"), float(texture_size_x));
		strainShader.AddUniform("texsize_y");		glUniform1f(strainShader("texsize_y"), float(texture_size_y));
		strainShader.AddUniform("inv_cloth_size");	glUniform2f(strainShader("inv_cloth_size"), float(sizeX) / numX, float(sizeY) / numY);
		strainShader.AddUniform("step");			glUniform2f(strainShader("step"), 1.0f / (texture_size_x - 1.0f), 1.0f / (texture_size_y - 1.0f));
		strainShader.AddUniform("relax");			glUniform1f(strainShader("relax"), STRAIN_RELAX);
	strainShader.UnUse();
	CHECK_GL_ERRORS

	startTime = (float)glutGet(GLUT_ELAPSED_TIME);
	// get ticks per second
    QueryPerformanceFrequency(&frequency);

    // start timer
    QueryPerformanceCounter(&t1);

	glEnable(GL_DEPTH_TEST);
	//the cloth: a sizeX x sizeY grid of numX x numY quads, horizontal at height
	//sizeX+1, held at its two corners on the z = 0 side. Its masses are those of
	//ParticleMass, which the shaders use too.
	opencloth::GridDesc grid;
	grid.nx = numX; grid.ny = numY;
	grid.size_u = (float)sizeX; grid.size_v = (float)sizeY;
	grid.origin[0] = -hsize; grid.origin[1] = sizeX + 1.0f; grid.origin[2] = 0;	//u along x, v along z
	grid.gsm = FABRIC_GSM;
	cloth = opencloth::MakeGrid(grid);
	for (size_t k = 0; k < total_points; k++)
		cloth.particles.set_mass(k, ParticleMass((int)k));
	cloth.Pin(0);
	cloth.Pin(numX);
	X_last_data.resize(total_points);
	F_data.resize(total_points);
	X = opencloth::Positions(cloth.particles);
	X_last = opencloth::View(X_last_data);
	F = opencloth::View(F_data);
	opencloth::Copy(X_last, X);		//at rest

	glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);
	//glPolygonMode(GL_BACK, GL_LINE);
	glPointSize(5);

	DisableVSync();

	//springs for the CPU mode: structural and shear along the cloth's edges, bend
	//springs between particles two apart (the shaders find their neighbours by
	//texture offsets)
	for (size_t e = 0; e < cloth.num_edges(); e++) {
		const bool shear = (cloth.edge_kind[e] == opencloth::EdgeKind::Shear);
		AddSpring(cloth.edges[2*e], cloth.edges[2*e+1], cloth.edge_rest[e],
			shear ? KsShear : KsStruct, shear ? KdShear : KdStruct, shear ? SHEAR_SPRING : STRUCTURAL_SPRING);
	}
	for (size_t b = 0; b < cloth.num_bending(); b++)
		AddSpring(cloth.bending[3*b], cloth.bending[3*b+1], cloth.bending_rest[b], KsBend, KdBend, BEND_SPRING);

	InitFBO();
	InitVBO(); 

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

void SetOrthographicProjection()
{	
	glMatrixMode(GL_PROJECTION);
	glPushMatrix();
	glLoadIdentity();
	gluOrtho2D(0, 1, 0, 1);
	glMatrixMode(GL_MODELVIEW);
	glPushMatrix();
	glLoadIdentity();
}

void ResetPerspectiveProjection() 
{
	glMatrixMode(GL_PROJECTION);
	glPopMatrix();
	glMatrixMode(GL_MODELVIEW);
	glPopMatrix();
}

void DrawFullScreenQuad() {
	glBegin(GL_QUADS);
		glVertex2f(0,0);
		glVertex2f(1,0);
		glVertex2f(1,1);
		glVertex2f(0,1);
	glEnd();
}

//one full screen GPGPU pass: reads the textures of fboID[readID],
//writes the textures of fboID[writeID], then swaps the two
void GPGPUPass(GLSLShader& shader) {
	glBindFramebuffer(GL_DRAW_FRAMEBUFFER, fboID[writeID]);
	glDrawBuffers(2, mrt);
	glActiveTexture(GL_TEXTURE0);
	glBindTexture(GL_TEXTURE_2D, attachID[2 * readID]);
	glActiveTexture(GL_TEXTURE1);
	glBindTexture(GL_TEXTURE_2D, attachID[2 * readID + 1]);
	glClear(GL_COLOR_BUFFER_BIT);
	
	shader.Use();
		DrawFullScreenQuad();
	shader.UnUse();
	
	glActiveTexture(GL_TEXTURE0);

	int tmp = readID;
	readID = writeID;
	writeID = tmp;
}

void RenderGPU(int numSteps) {
	SetOrthographicProjection();
	glViewport(0,0,texture_size_x, texture_size_y);
	CHECK_GL_ERRORS
	
	glBeginQuery(GL_TIME_ELAPSED,t_query);
	glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);

	//the ellipsoid matrices are computed at the end of InitGL, after the other
	//uniforms were set, so upload them here
	verletShader.Use();
		glUniformMatrix4fv(verletShader("ellipsoid_xform"), 1, GL_FALSE, glm::value_ptr(ellipsoid));
		glUniformMatrix4fv(verletShader("inv_ellipsoid"), 1, GL_FALSE, glm::value_ptr(inverse_ellipsoid));
	verletShader.UnUse();

	//mouse spring: the Verlet shader adds its force to particle mouse.w (-1: none)
	verletShader.Use();
		glUniform4f(verletShader("mouse"), mouse_position.x, mouse_position.y, mouse_position.z, (float)mouse_index);
	verletShader.UnUse();
	//per substep: one Verlet pass, then the strain limiting passes
	for (int i = 0; i < numSteps * SUBSTEPS; i++) {
		GPGPUPass(verletShader);
		for (int k = 0; k < STRAIN_ITERATIONS; k++)
			GPGPUPass(strainShader);
	}
	
	//glFlush();
	//glFinish();
				
	CHECK_GL_ERRORS						
	ResetPerspectiveProjection();

	//read back the results into the VBO
	glBindFramebuffer(GL_READ_FRAMEBUFFER, fboID[readID]);

	glReadBuffer(GL_COLOR_ATTACHMENT0); 			
	glBindBuffer(GL_PIXEL_PACK_BUFFER, vboID); 			
	glReadPixels(0, 0, texture_size_x, texture_size_y, GL_RGBA, GL_FLOAT, 0); 
	//glFlush();
	//glFinish();
	glEndQuery(GL_TIME_ELAPSED);

	// get the query result
	glGetQueryObjectui64v(t_query, GL_QUERY_RESULT, &elapsed_time);
	delta_time = elapsed_time / 1000000.0f;
	CHECK_GL_ERRORS

	glReadBuffer(GL_NONE); 
	glBindBuffer(GL_PIXEL_PACK_BUFFER, 0);

	//reset default framebuffer
	glBindFramebuffer( GL_FRAMEBUFFER, 0 );
    glReadBuffer(GL_BACK);
    glDrawBuffer(GL_BACK); 
	
	//restore the rendering modes and viewport
	glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);
	glViewport(0,0,width, height);

	CHECK_GL_ERRORS
 
	renderShader.Use();
		glBindBuffer(GL_ARRAY_BUFFER, vboID);
		glVertexPointer(4, GL_FLOAT, 0,0);
		glEnableClientState(GL_VERTEX_ARRAY);
			//draw plygons
			glUniform4fv(renderShader("color"),1,vWhite);
			glDrawElements(GL_TRIANGLES, (GLsizei)cloth.triangles.size(), GL_UNSIGNED_INT, cloth.triangles.data());

			//draw points			
			glUniform4fv(renderShader("color"),1,vRed);
			glUniform1i(renderShader("selected_index"), selected_index);
			glDrawArrays(GL_POINTS,0, total_points);
			glUniform1i(renderShader("selected_index"), -1);
		glDisableClientState(GL_VERTEX_ARRAY);
		glBindBuffer(GL_ARRAY_BUFFER, 0);
	renderShader.UnUse();
 
}
void RenderCPU(int numSteps) {
	 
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
	for (int s = 0; s < numSteps; s++)
		StepPhysics(timeStep);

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
 
}
void OnRender() {		
	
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

	//how many fixed time steps this frame has to take (used by both modes)
	int numSteps = 0;
	while (accumulator >= timeStep) {
		numSteps++;
		accumulator -= timeStep;
	}

	++totalFrames;
	if((newTime-startTime)>1000)
	{		
		float elapsedTime = (newTime-startTime);
		fps = (totalFrames/ elapsedTime)*1000 ;
		sprintf_s(info, "FPS: %3.2f, Mode: %s, Frame time (GLUT): %3.4f msecs, Frame time (QP): %3.3f - dt: %3.3f", fps,(current_mode==CPU?"CPU":"GPU"), frameTime, frameTimeQP, delta_time);
		startTime = newTime;
		totalFrames=0;
	}

	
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
	
	switch(current_mode) {
		case CPU:
			RenderCPU(numSteps);
		break;

		case GPU:
			RenderGPU(numSteps);
		break;
	} 	
	//draw the mouse spring
	if (mouse_index != -1) {
		glm::vec4 p(X.get(mouse_index), 1.0f);
		if (!(current_mode == CPU)) {	//GPU modes: the latest position is in the VBO
			glBindBuffer(GL_ARRAY_BUFFER, vboID);
			glGetBufferSubData(GL_ARRAY_BUFFER, mouse_index * sizeof(glm::vec4), sizeof(glm::vec4), &p.x);
			glBindBuffer(GL_ARRAY_BUFFER, 0);
		}
		glBegin(GL_LINES);
		glColor3f(0, 1, 1);
		glVertex3f(p.x, p.y, p.z);
		glVertex3f(mouse_position.x, mouse_position.y, mouse_position.z);
		glEnd();
	}

	glutSwapBuffers();
}

void OnShutdown() {
	springs.clear();

	glDeleteBuffers(1, &vboID);
	glDeleteFramebuffers(2, fboID);
	glDeleteTextures(4, attachID);
	
	glDeleteQueries(1, &t_query);

	renderShader.DeleteProgram();
	verletShader.DeleteProgram();
	strainShader.DeleteProgram();
}



void IntegrateVerlet(float deltaTime) {
	float deltaTime2 = (deltaTime*deltaTime);
	size_t i=0; 
	
	for(i=0;i<total_points;i++) {		
		glm::vec3 buffer = X[i];
		 
		X[i] = X[i] + (X[i] - X_last[i]) + deltaTime2*F.get(i)/ParticleMass(i);
		  
		X_last[i] = buffer;

		if(X[i].y <0) {
			X[i].y = 0; 
		}
	}
}

inline glm::vec3 GetVerletVelocity(glm::vec3 x_i, glm::vec3 xi_last, float dt ) {
	return  (x_i - xi_last) / dt;
}
void ComputeForces(float dt) {
	size_t i=0;
	 
	for(i=0;i<total_points;i++) {
		F[i] = glm::vec3(0);
		glm::vec3 V = GetVerletVelocity(X[i], X_last[i], dt);
		float m = ParticleMass(i);
		//add gravity force
		if(W[i] > 0)
			F[i] += gravity*m;
		//add force due to damping of velocity
		F[i] += DEFAULT_DAMPING*m*V;
	}	 

	 
	for(i=0;i<springs.size();i++) {
		glm::vec3 p1 = X[springs[i].p1];
		glm::vec3 p1Last = X_last[springs[i].p1];
		glm::vec3 p2 = X[springs[i].p2];
		glm::vec3 p2Last = X_last[springs[i].p2];

		glm::vec3 v1 = GetVerletVelocity(p1, p1Last, dt);
		glm::vec3 v2 = GetVerletVelocity(p2, p2Last, dt);
		
		glm::vec3 deltaP = p1-p2;
		glm::vec3 deltaV = v1-v2;
		float dist = glm::length(deltaP);
		
		float leftTerm = -springs[i].Ks * (dist-springs[i].rest_length);
		float rightTerm = springs[i].Kd * (glm::dot(deltaV, deltaP)/dist);		
		glm::vec3 springForce = (leftTerm + rightTerm)*glm::normalize(deltaP);
			 
		if(W[springs[i].p1] > 0)
			F[springs[i].p1] += springForce; 
		if(W[springs[i].p2] > 0)
			F[springs[i].p2] -= springForce;
	}

	//mouse spring
	if (mouse_index != -1)
		F[mouse_index] += MouseSpringForce(X.get(mouse_index), GetVerletVelocity(X.get(mouse_index), X_last.get(mouse_index), dt));
}
 
// Provot's strain limiting: if a spring is stretched beyond the allowed
// length, move its end points back together. X_last moves with X, so the
// velocity (X - X_last)/dt stays as it was: moving X alone turns every
// correction into a velocity kick, which made the cloth vibrate wherever it
// stayed stretched (a dragged point, a moved pinned corner). The GPU modes do
// the same (shaders/strain.fs).
void ApplyProvotDynamicInverse(float dt) {

	for (size_t i = 0; i < springs.size(); i++) {
		//check the current lengths of all springs
		glm::vec3 p1 = X[springs[i].p1];
		glm::vec3 p2 = X[springs[i].p2];
		glm::vec3 deltaP = p1 - p2;
		float dist = glm::length(deltaP);
		float maxLength = springs[i].rest_length;
		if (dist > maxLength) {
			dist -= maxLength;
			dist /= 2.0f;
			deltaP = glm::normalize(deltaP);
			deltaP *= dist;
			if (W[springs[i].p1] == 0) {
				X[springs[i].p2] += 2.0f * deltaP;
				X_last[springs[i].p2] += 2.0f * deltaP;	//keep the velocity
			}
			else if (W[springs[i].p2] == 0) {
				X[springs[i].p1] -= 2.0f * deltaP;
				X_last[springs[i].p1] -= 2.0f * deltaP;	//keep the velocity
			}
			else {
				X[springs[i].p1] -= deltaP;
				X_last[springs[i].p1] -= deltaP;	//keep the velocity
				X[springs[i].p2] += deltaP;
				X_last[springs[i].p2] += deltaP;	//keep the velocity
			}
		}
	}
}
void EllipsoidCollision() {
	for(size_t i=0;i<total_points;i++) {
		glm::vec4 X_0 = (inverse_ellipsoid*glm::vec4(X.get(i), 1.0f));
		glm::vec3 delta0 = glm::vec3(X_0.x, X_0.y, X_0.z) - center;
		float distance = glm::length(delta0);
		if (distance < 1.0f) {
			delta0 = (radius - distance) * delta0 / distance;

			// Transform the delta back to original space
			glm::vec3 delta = glm::vec3(ellipsoid * glm::vec4(delta0, 0.0f));
			X[i] +=  delta;
			X_last[i] = X[i];
		} 
	}
}

void OnIdle() {		
	glutPostRedisplay();	
}

void StepPhysics(float dt ) {
	float h = dt / SUBSTEPS;
	for (int s = 0; s < SUBSTEPS; s++) {
		ComputeForces(h);
		IntegrateVerlet(h);
		EllipsoidCollision();
		ApplyProvotDynamicInverse(h);
	}
}

//The CPU mode keeps the cloth in X / X_last, the GPU mode in the textures of
//fboID[readID] (current and previous positions), with a copy of the current
//ones in vboID for drawing. Switching modes carries the cloth over, so the new
//mode continues from where the old one stopped.

//GPU -> CPU: the GPU's current and previous positions into X / X_last
void ReadGPUState() {
	vector<glm::vec4> packed(texture_size_x * texture_size_y);
	glBindTexture(GL_TEXTURE_2D, attachID[2 * readID]);
	glGetTexImage(GL_TEXTURE_2D, 0, GL_RGBA, GL_FLOAT, &packed[0].x);
	for (size_t k = 0; k < total_points; k++)
		X.set(k, glm::vec3(packed[k].x, packed[k].y, packed[k].z));
	glBindTexture(GL_TEXTURE_2D, attachID[2 * readID + 1]);
	glGetTexImage(GL_TEXTURE_2D, 0, GL_RGBA, GL_FLOAT, &packed[0].x);
	for (size_t k = 0; k < total_points; k++)
		X_last.set(k, glm::vec3(packed[k].x, packed[k].y, packed[k].z));
	glBindTexture(GL_TEXTURE_2D, 0);
}

//CPU -> GPU: X / X_last into the textures the next GPU pass reads, and X into
//the VBO, in case the next frame takes no step
void WriteGPUState() {
	const vector<glm::vec4> x = PackPositions(X), x_last = PackPositions(X_last);
	glBindTexture(GL_TEXTURE_2D, attachID[2 * readID]);
	glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, texture_size_x, texture_size_y, GL_RGBA, GL_FLOAT, &x[0].x);
	glBindTexture(GL_TEXTURE_2D, attachID[2 * readID + 1]);
	glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, texture_size_x, texture_size_y, GL_RGBA, GL_FLOAT, &x_last[0].x);
	glBindTexture(GL_TEXTURE_2D, 0);
	glBindBuffer(GL_ARRAY_BUFFER, vboID);
	glBufferSubData(GL_ARRAY_BUFFER, 0, total_points * sizeof(glm::vec4), &x[0].x);
	glBindBuffer(GL_ARRAY_BUFFER, 0);
}

void OnKey(unsigned char key, int , int) {
	switch(key) {
		case ' ':
			//carry the cloth over, so the other mode continues from where this one stopped
			if (current_mode == GPU)
				ReadGPUState();
			else
				WriteGPUState();
			current_mode = (current_mode==CPU)?GPU:CPU;
			printf("Current mode: %s\n", current_mode == CPU ? "CPU" : "GPU");
		break;
	}
	glutPostRedisplay();
}
int main(int argc, char** argv) {
	 
	glutInit(&argc, argv);
	glutInitDisplayMode(GLUT_DOUBLE | GLUT_RGBA | GLUT_DEPTH);
	glutInitWindowSize(width, height);
	glutCreateWindow("GLUT Cloth Demo [GLSL based Verlet Integration using GPGPU approach]");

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
