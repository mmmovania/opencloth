
//A simple cloth using Verlet integration based on the SIGGRAPH course notes
//"Realtime Physics" http://www.matthiasmueller.info/realtimephysics/coursenotes.pdf
//using GLUT,GLEW and GLM libraries. This code is intended for beginners
//so that they may understand what is required to do Verlet integration
//based cloth simulation. There are five modes in this code:
// 1) CPU mode whereby the Verlet integration is carried out on the CPU as in an
//    earlier code.
// 2) CPU optimzied mode whereby the Verlet integration is carried out on CPU with OpenMP
// based optimizations to speedup the calculations.
// 3) GPU mode whereby the Verlet integration is carried out on the GPU using the GPGPU
//    approach with GLSL as given in this (http://wwwcg.in.tum.de/Research/data/Publications/simpra05.pdf)
//    paper. We adopt the point centric approach. Refer to the original paper for details.
// 4) GPU mode with CUDA and
// 5) GPU mode with OpenCL
//
//This code is under BSD license. If you make some improvements,
//or are using this in your research, do let me know and I would appreciate
//if you acknowledge this in your code.
//
//Controls:
//   Spacebar to toggle btw the five modes i.e. GPU_GLSL, GPU_CUDA, GPU_OPENCL, CPU and CPU optimized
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
#include <omp.h>
#include <cuda_runtime.h>
#include "cuda_compat.h"	//replaces the legacy cutil_inline.h
#include "cloth_params.h"
#include <cuda_gl_interop.h>

using namespace std;

#pragma comment(lib, "glew32.lib")
#pragma comment(lib, "cudart_static.lib")
#pragma comment(lib, "opencl.lib")

#define CHECK_GL_ERRORS assert(glGetError()==GL_NO_ERROR);

const int width = 1024, height = 1024;

int numX = 63, numY=63;
const int total_points = (numX+1)*(numY+1);
int sizeX = 4,
	sizeY = 4;
float halfsize = sizeX/2.0f;

int selected_index = -1;

//Mouse spring: dragging a free particle pulls it towards the mouse with a damped
//spring, so the cloth reacts to the pull instead of the particle being moved
//directly. The two pinned corners are still moved directly. In the GPU modes the
//spring force is added by the shader / kernel, which get the mouse position each frame.
const float MOUSE_KS = 200.0f;			//stiffness (N/m)
const float MOUSE_KD = -0.1f;			//damping along the spring (negative = damping); low, since a
										//corner particle of this fine grid weighs only 0.2 g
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

enum Mode {CPU,CPU_OPT, GPU_GLSL, GPU_CUDA, GPU_OPENCL, TOTAL_MODES};
string modes[TOTAL_MODES] = {"CPU","CPU Optimized", "GPU/GLSL", "GPU/CUDA", "GPU/OPENCL"};
struct Spring {
	int p1, p2;
	float rest_length;
	float Ks, Kd;
	int type;
};

Mode current_mode = GPU_GLSL;
vector<Spring> springs;

//The cloth, from core/: particles (positions and masses as a structure of
//arrays), edges, triangles, bending pairs and pinned particles. The CPU modes
//work on it directly; the GPU modes get the positions packed as RGBA floats
//(PackState) and keep their own copies on the GPU.
opencloth::Cloth cloth;
opencloth::Vec3Array X_last_data, F_data;
opencloth::Vec3Span X, X_last, F;	//as glm vectors (InitGL)
vector<float>& W = cloth.particles.inv_mass;	//inverse mass, 0 for the two pinned corners
vector<glm::vec4> gpu_X, gpu_X_last;	//X and X_last packed as RGBA floats (w = 1), the GPU layout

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
//SUBSTEPS smaller steps. All five modes use the same substep, so they all
//move at the same (real time) speed.
const int SUBSTEPS = 48;	//the particles of this 64x64 grid are light (0.8 g, corners 0.2 g),
							//so Verlet needs these small steps to stay stable

//the ellipsoid the cloth falls on, same as in the GLSL GPGPU demo. In its own
//object space it is the unit sphere, so a point collides when the inverse
//transform puts it inside radius 1.
float fRadius = 1;
int iStacks = 30;
int iSlices = 30;
glm::mat4 MakeEllipsoid() {
	glm::mat4 e = glm::translate(glm::mat4(1), glm::vec3(0, 2, 0));
	e = glm::rotate(e, 45.0f, glm::vec3(1, 0, 0));
	return glm::scale(e, glm::vec3(fRadius, fRadius, fRadius / 2));
}
glm::mat4 ellipsoid = MakeEllipsoid();
glm::mat4 inverse_ellipsoid = glm::inverse(ellipsoid);


//the constants above in one struct, passed to the CUDA and OpenCL kernels
ClothParams MakeClothParams() {
	ClothParams p;
	p.ksStruct = KsStruct;	p.kdStruct = KdStruct;
	p.ksShear  = KsShear;	p.kdShear  = KdShear;
	p.ksBend   = KsBend;	p.kdBend   = KdBend;
	p.gx = gravity.x;	p.gy = gravity.y;	p.gz = gravity.z;
	p.damp = DEFAULT_DAMPING;
	p.mass = mass;
	p.dt   = timeStep / SUBSTEPS;
	p.mouse[0] = mouse_position.x; p.mouse[1] = mouse_position.y; p.mouse[2] = mouse_position.z;
	p.mouse[3] = (float)mouse_index;	//-1: no particle is dragged
	p.mouseSpring[0] = MOUSE_KS; p.mouseSpring[1] = MOUSE_KD; p.mouseSpring[2] = MAX_MOUSE_FORCE; p.mouseSpring[3] = 0;
	for (int k = 0; k < 16; k++) {
		p.ellipsoid[k] = glm::value_ptr(ellipsoid)[k];
		p.invEllipsoid[k] = glm::value_ptr(inverse_ellipsoid)[k];
	}
	return p;
}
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

GLuint clothVAOID, clothVBOVerticesID, clothVBOIndicesID;

GLSLShader verletShader, renderShader, strainShader;

//GPU strain limiting: Jacobi passes after every Verlet pass/launch. The summed
//corrections are halved, because adding them at full strength overshoots
//and the cloth explodes.
const int   STRAIN_ITERATIONS = 2;
const float STRAIN_RELAX = 1.0f;	//the full averaged correction (see shaders/strain.fs)

GLuint fboID[2];
GLuint attachID[4];
int readID=0, writeID = 1;
GLuint vboID;
GLenum mrt[] = { GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1};


size_t i=0;
GLfloat vRed[4]={1,0,0,1};
GLfloat vWhite[4]={1,1,1,1};

cudaGraphicsResource* cuda_vbo_resource;


//X and X_last into gpu_X and gpu_X_last (w = 1)
void PackState() {
	gpu_X.resize(total_points);
	gpu_X_last.resize(total_points);
	for (int k = 0; k < total_points; k++) {
		gpu_X[k] = glm::vec4(X.x[k], X.y[k], X.z[k], 1.0f);
		gpu_X_last[k] = glm::vec4(X_last.x[k], X_last.y[k], X_last.z[k], 1.0f);
	}
}

//gpu_X and gpu_X_last back into X and X_last
void UnpackState() {
	for (int k = 0; k < total_points; k++) {
		X.set(k, glm::vec3(gpu_X[k].x, gpu_X[k].y, gpu_X[k].z));
		X_last.set(k, glm::vec3(gpu_X_last[k].x, gpu_X_last[k].y, gpu_X_last[k].z));
	}
}


void InitCUDA(const unsigned int );
void UploadCUDA(float * positions, float * positions_old, const int size);
void VerletCUDA(float4 * pos_vbo, int2 texsize, float2 step, const ClothParams & params, float2 inv_cloth_size);
void ShutdownCUDA();
void SetPointCUDA(int index, const float* pos);
void GetStateCUDA(float* positions, float* positions_old, const int size);
void SetStateCUDA(const float* positions, const float* positions_old, const int size);
void StrainCUDA(float4* pos_vbo, int2 texsize, float2 inv_cloth_size, float relax);

void InitOpenCL(const unsigned int size, int texture_size_x, int texture_size_y,float stepX, float stepY, const ClothParams & params, float inv_cloth_sizeX, float inv_cloth_sizeY);
void ShutdownOpenCL();
void UploadOpenCL(float * positions, float * positions_old, const int size);
void VerletOpenCL(int texsizeX, int texsizeY);
void ReadBuffer(float* pData, int size);
void SetPointOpenCL(int index, const float* pos);
void GetStateOpenCL(float* positions, float* positions_old, const int size);
void SetStateOpenCL(const float* positions, const float* positions_old, const int size);
void StrainOpenCL(int texsizeX, int texsizeY, float relax);
void SetMouseOpenCL(const float* mouse);

void InitFBO() {
	PackState();
	float* dataX[2] = { &gpu_X[0].x, &gpu_X_last[0].x };	//current and previous positions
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
			glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA32F, texture_size_x, texture_size_y, 0, GL_RGBA, GL_FLOAT, dataX[i]); // NULL = Empty texture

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
		int i=0;
		if(current_mode == CPU || current_mode == CPU_OPT) {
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
			//the GPU modes leave their latest positions in vboID, but no buffer
			//stays bound, so bind it here (mapping with nothing bound returns NULL)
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

		if(current_mode==CPU || current_mode==CPU_OPT) {
			X[selected_index].x += Right[0]*valX ;
			float newValue = X[selected_index].y+Up[1]*valY;
			if(newValue>0)
				X[selected_index].y = newValue;
			X[selected_index].z += Right[2]*valX + Up[2]*valY;
			X_last[selected_index] = X[selected_index];
		} else {
			//the VBO holds the latest GPU positions; bind it before mapping
			//(mapping with nothing bound returns NULL)
			glBindBuffer(GL_ARRAY_BUFFER, vboID);
			glm::vec4* ptr = (glm::vec4*)glMapBuffer(GL_ARRAY_BUFFER, GL_READ_ONLY);
			glm::vec4 newVal;
			bool mapped = (ptr != NULL);
			if(mapped) {
				newVal = ptr[selected_index];	//copy before unmapping, ptr is invalid afterwards
				glUnmapBuffer(GL_ARRAY_BUFFER);
			}
			glBindBuffer(GL_ARRAY_BUFFER, 0);

			if(mapped) {
				newVal.x += Right[0]*valX ;
				float newValue = newVal.y+Up[1]*valY;
				if(newValue>0)
					newVal.y = newValue;
				newVal.z += Right[2]*valX + Up[2]*valY;
				newVal.w = 1;

				//write the new position into both the current and the previous
				//positions of the active mode, so the dragged point has zero velocity
				if(current_mode == GPU_GLSL) {
					int xoff = selected_index%texture_size_x;
					int yoff = selected_index/texture_size_x;

					glBindTexture(GL_TEXTURE_2D, attachID[2*readID]);
					glTexSubImage2D(GL_TEXTURE_2D,0,xoff,yoff,1,1, GL_RGBA, GL_FLOAT, &newVal[0]);

					glBindTexture(GL_TEXTURE_2D, attachID[2*readID+1]);
					glTexSubImage2D(GL_TEXTURE_2D,0,xoff,yoff,1,1, GL_RGBA, GL_FLOAT, &newVal[0]);
					glBindTexture(GL_TEXTURE_2D, 0);
				} else if(current_mode == GPU_CUDA) {
					SetPointCUDA(selected_index, &newVal[0]);
				} else if(current_mode == GPU_OPENCL) {
					SetPointOpenCL(selected_index, &newVal[0]);
				}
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
	PackState();
	glBufferData(GL_ARRAY_BUFFER, size, &gpu_X[0].x, GL_DYNAMIC_DRAW);	//start with the initial positions
	glBindBuffer(GL_ARRAY_BUFFER, 0);
}

void InitClothVAO() {
	glGenVertexArrays(1, &clothVAOID);
	glGenBuffers (1, &clothVBOVerticesID);
	glGenBuffers (1, &clothVBOIndicesID);
	glBindVertexArray(clothVAOID);
		glBindBuffer (GL_ARRAY_BUFFER, clothVBOVerticesID);
		PackState();
		glBufferData (GL_ARRAY_BUFFER, sizeof(float)*4*gpu_X.size(), &gpu_X[0].x, GL_STATIC_DRAW);
		glEnableVertexAttribArray(0);
		glVertexAttribPointer (0, 4, GL_FLOAT, GL_FALSE,0,0);

		CHECK_GL_ERRORS

		glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, clothVBOIndicesID);
		glBufferData(GL_ELEMENT_ARRAY_BUFFER, sizeof(GLuint)*cloth.triangles.size(), cloth.triangles.data(), GL_STATIC_DRAW);


	glBindVertexArray(0);
}

void DrawCloth()
{
	glBindVertexArray(clothVAOID);
		glDrawElements(GL_TRIANGLES, (GLsizei)cloth.triangles.size(), GL_UNSIGNED_INT, 0);
	glBindVertexArray(0);
}

void DrawClothPoints()
{
	glBindVertexArray(clothVAOID);
		//draw the masses last
		glDrawArrays(GL_POINTS, 0, total_points);
	glBindVertexArray(0);
}

void InitGL() {

	texture_size_x =  numX+1;
	texture_size_y =  numY+1;
	CHECK_GL_ERRORS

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
		verletShader.AddUniform("ellipsoid");		glUniform4f(verletShader("ellipsoid"), 0, 0, 0, 1);	//unit sphere in object space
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
	//ParticleMass, which the shader and the kernels use too.
	opencloth::GridDesc grid;
	grid.nx = numX; grid.ny = numY;
	grid.size_u = (float)sizeX; grid.size_v = (float)sizeY;
	grid.origin[0] = -halfsize; grid.origin[1] = sizeX + 1.0f; grid.origin[2] = 0;	//u along x, v along z
	grid.gsm = FABRIC_GSM;
	cloth = opencloth::MakeGrid(grid);
	for (int k = 0; k < total_points; k++)
		cloth.particles.set_mass(k, ParticleMass(k));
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

	//springs for the CPU modes: structural and shear along the cloth's edges, bend
	//springs between particles two apart (the shader and the kernels find their
	//neighbours by grid offsets)
	for (size_t e = 0; e < cloth.num_edges(); e++) {
		const bool shear = (cloth.edge_kind[e] == opencloth::EdgeKind::Shear);
		AddSpring(cloth.edges[2*e], cloth.edges[2*e+1], cloth.edge_rest[e],
			shear ? KsShear : KsStruct, shear ? KdShear : KdStruct, shear ? SHEAR_SPRING : STRUCTURAL_SPRING);
	}
	for (size_t b = 0; b < cloth.num_bending(); b++)
		AddSpring(cloth.bending[3*b], cloth.bending[3*b+1], cloth.bending_rest[b], KsBend, KdBend, BEND_SPRING);

	InitFBO();
	InitVBO();
	InitClothVAO();

	cutilSafeCall(cudaSetDevice(0));	// cudaGLSetGLDevice/cutGetMaxGflopsDeviceId are gone; the first GPU is used

	InitCUDA(total_points);
	//register vbo
	cutilSafeCall(cudaGraphicsGLRegisterBuffer(&cuda_vbo_resource,	vboID,	cudaGraphicsMapFlagsWriteDiscard));

	float invCX = float(sizeX)/numX;
	float invCY = float(sizeY)/numY;
	float stepX = 1.0f/(texture_size_x-1.0f);
	float stepY = 1.0f/(texture_size_y-1.0f);

	InitOpenCL(total_points,texture_size_x, texture_size_y, stepX, stepY, MakeClothParams(), invCX, invCY);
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

void RenderBuffer() {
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
		glBindBuffer(GL_ARRAY_BUFFER, 0);	//freeglut's wire sphere needs no buffer bound
	renderShader.UnUse();
}
void RenderGPU_OpenCL(int numSteps){
	//mouse spring: the kernel adds its force to particle mouse[3] (-1: none)
	float mouse[4] = { mouse_position.x, mouse_position.y, mouse_position.z, (float)mouse_index };
	SetMouseOpenCL(mouse);
	//one kernel launch per substep, SUBSTEPS launches per fixed time step
	for (int s = 0; s < numSteps * SUBSTEPS; s++) {
		UploadOpenCL(&gpu_X[0].x, &gpu_X_last[0].x, total_points);	//(swaps the kernel's buffers; the data is not read)
		VerletOpenCL(texture_size_x, texture_size_y);
		for (int k = 0; k < STRAIN_ITERATIONS; k++)
			StrainOpenCL(texture_size_x, texture_size_y, STRAIN_RELAX);
	}

	static unsigned int size = texture_size_x  * texture_size_y * 4 * sizeof(float);

	if (numSteps > 0) {	//nothing new to read back on a frame without a step
		glBindBuffer(GL_ARRAY_BUFFER, vboID);
		float* ptr = (float*)glMapBuffer(GL_ARRAY_BUFFER, GL_WRITE_ONLY);
			ReadBuffer(ptr, size);
		glUnmapBuffer(GL_ARRAY_BUFFER);
		glBindBuffer(GL_ARRAY_BUFFER, 0);
	}

	RenderBuffer();

}
void RenderGPU_CUDA(int numSteps) {
	float4 * pos;
	size_t num_bytes;
    static float2 step = make_float2(1.0f/(texture_size_x-1.0f),1.0f/(texture_size_y-1.0f));
	static float2 inv_cloth_size = make_float2(float(sizeX)/numX,float(sizeY)/numY);
	ClothParams params = MakeClothParams();	//every frame: it carries the mouse position
	if (numSteps > 0) {
		cutilSafeCall(cudaGraphicsMapResources(1, &cuda_vbo_resource, 0));
		cutilSafeCall(cudaGraphicsResourceGetMappedPointer((void **)&pos, &num_bytes, cuda_vbo_resource));
			//one kernel launch per substep, SUBSTEPS launches per fixed time step
			for (int s = 0; s < numSteps * SUBSTEPS; s++) {
				UploadCUDA(&gpu_X[0].x, &gpu_X_last[0].x, total_points);	//(swaps the kernel's buffers; the data is not read)
				VerletCUDA(pos, make_int2(texture_size_x, texture_size_y), step, params, inv_cloth_size);
				for (int k = 0; k < STRAIN_ITERATIONS; k++)
					StrainCUDA(pos, make_int2(texture_size_x, texture_size_y), inv_cloth_size, STRAIN_RELAX);
			}
		cutilSafeCall(cudaGraphicsUnmapResources(1, &cuda_vbo_resource, 0));
	}
	RenderBuffer();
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


void RenderGPU_GLSL(int numSteps) {
	SetOrthographicProjection();
	glViewport(0,0,texture_size_x, texture_size_y);
	CHECK_GL_ERRORS
	glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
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
	CHECK_GL_ERRORS
	glFlush();

	CHECK_GL_ERRORS
	ResetPerspectiveProjection();

	//read back the results into the VBO
	glBindFramebuffer(GL_READ_FRAMEBUFFER, fboID[readID]);

	glReadBuffer(GL_COLOR_ATTACHMENT0);
	glBindBuffer(GL_PIXEL_PACK_BUFFER, vboID);
	glReadPixels(0, 0, texture_size_x, texture_size_y, GL_RGBA, GL_FLOAT, 0);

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

	RenderBuffer();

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

	//Update positions
	glBindVertexArray(clothVAOID);
	glBindBuffer(GL_ARRAY_BUFFER,clothVBOVerticesID);
	GLfloat* pData = (GLfloat*)glMapBuffer(GL_ARRAY_BUFFER, GL_READ_WRITE);
	PackState();
	memcpy(pData, &gpu_X[0].x, gpu_X.size()*sizeof(glm::vec4));
	glUnmapBuffer(GL_ARRAY_BUFFER);
	glBindBuffer(GL_ARRAY_BUFFER, 0);	//unbinding the VAO does not unbind GL_ARRAY_BUFFER


 	//draw polygons
	glColor3f(1,1,1);
	/*glBegin(GL_TRIANGLES);
	for(i=0;i<cloth.triangles.size();i+=3) {
		glm::vec3 p1 = X[cloth.triangles[i]];
		glm::vec3 p2 = X[cloth.triangles[i+1]];
		glm::vec3 p3 = X[cloth.triangles[i+2]];
		glVertex3f(p1.x,p1.y,p1.z);
		glVertex3f(p2.x,p2.y,p2.z);
		glVertex3f(p3.x,p3.y,p3.z);
	}
	glEnd();*/
	DrawCloth();

	glColor3f(1,0,0);
	//draw points
	/*glBegin(GL_POINTS);
	for(i=0;i<total_points;i++) {
		glm::vec3 p = X[i];
		int is = (i==selected_index);
		glColor3f((float)!is,(float)is,(float)is);
		glVertex3f(p.x,p.y,p.z);
	}
	glEnd();*/
	DrawClothPoints();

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

	//how many fixed time steps this frame has to take (used by every mode)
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
		startTime = newTime;
		totalFrames=0;
		sprintf_s(info, "FPS: %3.2f, Mode: %s, Frame time (GLUT): %3.4f msecs, Frame time (QP): %3.3f", fps,modes[current_mode].c_str(), frameTime, frameTimeQP);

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
	glColor3f(0, 1, 0);
	glPushMatrix();
		glMultMatrixf(glm::value_ptr(ellipsoid));
		glutWireSphere(fRadius, iSlices, iStacks);
	glPopMatrix();

	switch(current_mode) {
		case CPU:
		case CPU_OPT:
			RenderCPU(numSteps);
		break;

		case GPU_GLSL:
			RenderGPU_GLSL(numSteps);
		break;

		case GPU_CUDA:
			RenderGPU_CUDA(numSteps);
		break;

		case GPU_OPENCL:
			RenderGPU_OpenCL(numSteps);
		break;
	}
	//draw the mouse spring
	if (mouse_index != -1) {
		glm::vec4 p(X.get(mouse_index), 1.0f);
		if (!(current_mode == CPU || current_mode == CPU_OPT)) {	//GPU modes: the latest position is in the VBO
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
	ShutdownCUDA();
	ShutdownOpenCL();

	springs.clear();

	glDeleteBuffers(1, &vboID);
	glDeleteFramebuffers(2, fboID);
	glDeleteTextures(4, attachID);

	glDeleteVertexArrays(1, &clothVAOID);
	glDeleteBuffers (1, &clothVBOVerticesID);
	glDeleteBuffers (1, &clothVBOIndicesID);

	renderShader.DeleteProgram();
	verletShader.DeleteProgram();
	strainShader.DeleteProgram();
}




inline glm::vec3 GetVerletVelocity(glm::vec3 x_i, glm::vec3 xi_last, float dt ) {
	return  (x_i - xi_last) / dt;
}
void ComputeForcesOptimized(float dt) {
	int i=0;

	#pragma omp parallel for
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

	#pragma omp parallel for
	for(i=0;i<(int)springs.size();i++) {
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

void IntegrateVerletOptimized(float deltaTime) {
	#pragma omp parallel for
	for(int i=0;i<total_points;i++) {
		glm::vec3 buffer = X[i];

		X[i] = X[i] + (X[i] - X_last[i]) + (deltaTime*deltaTime/ParticleMass(i))*F.get(i);

		X_last[i] = buffer;

		if(X[i].y <0) {
			X[i].y = 0;
		}
	}
}

void ComputeForces(float dt) {
	int i=0;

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


	for(i=0;i<(int)springs.size();i++) {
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
void IntegrateVerlet(float deltaTime) {
	float deltaTime2 = (deltaTime*deltaTime);
	int i=0;

	for(i=0;i<total_points;i++) {
		glm::vec3 buffer = X[i];

		X[i] = X[i] + (X[i] - X_last[i]) + deltaTime2*F.get(i)/ParticleMass(i);

		X_last[i] = buffer;

		if(X[i].y <0) {
			X[i].y = 0;
		}
	}
}

// Provot's strain limiting: if a spring is stretched beyond the allowed
// length, move its end points back together. X_last moves with X, so the
// velocity (X - X_last)/dt stays as it was: moving X alone turns every
// correction into a velocity kick, which made the cloth vibrate wherever it
// stayed stretched (a dragged point, a moved pinned corner). The GPU modes do
// the same (shaders/strain.fs, verlet_kernel.cu, verlet_kernel.cl).
void ApplyProvotDynamicInverse() {
	for(size_t i=0;i<springs.size();i++) {
		//check the current lengths of all springs
		glm::vec3 p1 = X[springs[i].p1];
		glm::vec3 p2 = X[springs[i].p2];
		glm::vec3 deltaP = p1-p2;
		float dist = glm::length(deltaP);
		if(dist>springs[i].rest_length) {
			dist -= (springs[i].rest_length);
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

void OnIdle() {
	glutPostRedisplay();
}

void EllipsoidCollision() {
	for (size_t i = 0; i < total_points; i++) {
		glm::vec4 X_0 = (inverse_ellipsoid * glm::vec4(X.get(i), 1.0f));
		glm::vec3 delta0 = glm::vec3(X_0.x, X_0.y, X_0.z);
		float distance = glm::length(delta0);
		if (distance < 1.0f) {
			delta0 = (1.0f - distance) * delta0 / distance;
			// Transform the delta back to original space
			glm::vec3 delta = glm::vec3(ellipsoid * glm::vec4(delta0, 0.0f));
			X[i] += delta;
			X_last[i] = X[i];	//zero velocity, otherwise the point keeps popping out
		}
	}
}

void StepPhysics(float dt ) {
	float h = dt / SUBSTEPS;
	for (int s = 0; s < SUBSTEPS; s++) {
		if (current_mode == CPU_OPT) {
			ComputeForcesOptimized(h);
			IntegrateVerletOptimized(h);
		}
		else {
			ComputeForces(h);
			IntegrateVerlet(h);
		}
		EllipsoidCollision();
		ApplyProvotDynamicInverse();
	}
}

//Each mode keeps the cloth in its own buffers: X / X_last on the CPU, two pairs
//of textures for GLSL, and device buffers for CUDA and OpenCL. In every GPU
//mode the newest state is in the buffers with index readID.

//copy the current cloth state of mode m into X / X_last
void GetModeState(Mode m) {
	PackState();	//gpu_X / gpu_X_last as the GPU modes read and write them
	switch(m) {
		case CPU:
		case CPU_OPT:
			break;	//already in X / X_last

		case GPU_GLSL:
			glBindTexture(GL_TEXTURE_2D, attachID[2*readID]);
			glGetTexImage(GL_TEXTURE_2D, 0, GL_RGBA, GL_FLOAT, &gpu_X[0].x);
			glBindTexture(GL_TEXTURE_2D, attachID[2*readID+1]);
			glGetTexImage(GL_TEXTURE_2D, 0, GL_RGBA, GL_FLOAT, &gpu_X_last[0].x);
			glBindTexture(GL_TEXTURE_2D, 0);
			break;

		case GPU_CUDA:
			GetStateCUDA(&gpu_X[0].x, &gpu_X_last[0].x, total_points);
			break;

		case GPU_OPENCL:
			GetStateOpenCL(&gpu_X[0].x, &gpu_X_last[0].x, total_points);
			break;
	}
	if (m != CPU && m != CPU_OPT)
		UnpackState();	//the backends' w (the GLSL shader writes 0 into X_last.w) is not kept
}

//upload X / X_last into the buffers mode m reads next
void SetModeState(Mode m) {
	PackState();
	switch(m) {
		case CPU:
		case CPU_OPT:
			break;	//RenderCPU uses X / X_last directly

		case GPU_GLSL:
			glBindTexture(GL_TEXTURE_2D, attachID[2*readID]);
			glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, texture_size_x, texture_size_y, GL_RGBA, GL_FLOAT, &gpu_X[0].x);
			glBindTexture(GL_TEXTURE_2D, attachID[2*readID+1]);
			glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, texture_size_x, texture_size_y, GL_RGBA, GL_FLOAT, &gpu_X_last[0].x);
			glBindTexture(GL_TEXTURE_2D, 0);
			break;

		case GPU_CUDA:
			SetStateCUDA(&gpu_X[0].x, &gpu_X_last[0].x, total_points);
			break;

		case GPU_OPENCL:
			SetStateOpenCL(&gpu_X[0].x, &gpu_X_last[0].x, total_points);
			break;
	}

	//the GPU modes draw from vboID; fill it now in case the next frame takes no step
	if(m != CPU && m != CPU_OPT) {
		glBindBuffer(GL_ARRAY_BUFFER, vboID);
		glBufferSubData(GL_ARRAY_BUFFER, 0, total_points * sizeof(glm::vec4), &gpu_X[0].x);
		glBindBuffer(GL_ARRAY_BUFFER, 0);
	}
}

void OnKey(unsigned char key, int , int) {
	switch(key) {
		case ' ': {
			//carry the cloth over, so the next mode continues from where this one stopped
			Mode next = (Mode)((current_mode+1)% TOTAL_MODES);
			GetModeState(current_mode);
			SetModeState(next);
			current_mode = next;
		}
		break;
	}
	printf("Current mode: %s\n", modes[current_mode].c_str());
	glutPostRedisplay();
}
int main(int argc, char** argv) {

	glutInit(&argc, argv);
	glutInitDisplayMode(GLUT_DOUBLE | GLUT_RGBA | GLUT_DEPTH);
	glutInitWindowSize(width, height);
	glutCreateWindow("GLUT Cloth Demo [Comparing Verlet Integration on CPU, GLSL, CUDA and OpenCL]");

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
