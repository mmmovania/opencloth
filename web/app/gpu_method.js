// Last modified: 23 December 2026
// gpu_method.js: cloth simulated in fragment shaders, two methods on the
// same plumbing (gpuMethod below: the textures, drawing, picking, the timer):
//  - GpuPbd, "GPU PBD (GLSL)": after Simon Green, "Stupid OpenGL Shader
//    Tricks", NVIDIA, Game Developers Conference 2003, which runs Thomas
//    Jakobsen's position-based Verlet ("Advanced Character Physics", GDC 2001)
//    on the GPU. CPU version: core.JacobiVerlet.
//  - GpuImplicit, "GPU Implicit Euler (GLSL)": implicit Euler for the
//    springs with the GPU conjugate gradients of Rodriguez-Navarro and Susin,
//    "Non structured meshes for Cloth GPU simulation using FEM", VRIPHYS 2006.
//    CPU version: core.GridImplicitEuler. At the end.
//  - GpuMassSpring, "GPU Mass Spring Verlet (GLSL)": mass-spring forces and
//    position Verlet, after the 0.1 demo OpenCloth_Verlet_GLSL(GPGPU). CPU
//    version: core.GridSpringVerlet. Below.
// The C++ app and demos have the same in demos/common/gpu_cloth.h.
//
// GPU PBD:
// The particles live in float textures, one texel per particle, (quads + 1)^2
// texels. Every pass draws one full-screen quad whose fragment shader computes
// a texel of the result into another texture (ping-pong):
//   1. integrate: Verlet, x' = x + damping (x - x_prev) + g h^2
//   2. constraints, 'iterations' passes: each particle moves towards the rest
//      lengths of its structural, shear and bending neighbours (Jacobi: from
//      the positions of the last pass), and the mouse; then the ground and the
//      ellipsoid push it out
//   3. normals, from the neighbours' positions (central differences)
//   4. drawing: the mesh's vertex shader reads its position and normal from
//      the textures, so the positions never go back to the CPU (the paper's
//      "render to vertex array" needed an NVIDIA extension in 2003)
// The positions are read back only to pick a particle with the mouse, and to
// draw the mouse spring while dragging. core.JacobiVerlet computes the same on
// the CPU (core.js); check(steps) compares the two.
import * as THREE from 'three';
import { ClothMethod, GpuVerletReference, GpuSpringReference, GpuImplicitReference } from './methods.js';

// ---------------------------------------------------------------- the shaders (GLSL ES 3.0)
// three.js adds the version line and its uniforms (projectionMatrix, ...);
// each fragment shader declares its output, fragColor.
const QUAD_VERTEX = /* glsl */ `
void main() { gl_Position = vec4(position.xy, 0.0, 1.0); }`;

// 1. integrate
const INTEGRATE = /* glsl */ `
layout(location = 0) out highp vec4 fragColor;
uniform highp sampler2D xTex, prevTex, pinTex;
uniform vec3 gravity;
uniform float damping, h;
uniform ivec2 dragTexel;		// the dragged particle, or (-1, -1)
uniform vec3 dragTarget;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(xTex, c, 0).xyz;
	vec3 xPrev = texelFetch(prevTex, c, 0).xyz;
	if (texelFetch(pinTex, c, 0).r < 0.5)
		x += damping * (x - xPrev) + gravity * (h * h);
	else if (c == dragTexel)
		x = dragTarget;			// a pinned particle follows the mouse
	fragColor = vec4(x, 1.0);
}`;

// 2. one constraint pass (Jacobi), then the colliders
const CONSTRAINTS = /* glsl */ `
layout(location = 0) out highp vec4 fragColor;
uniform highp sampler2D xTex, pinTex;
uniform int side;				// particles per side
uniform vec3 rest;				// rest lengths: structural, shear, bending
uniform vec3 stiffness;
uniform vec3 enabled;			// 1: on
uniform float relaxation, mouseStiffness;
uniform ivec2 dragTexel;
uniform vec3 dragTarget;
uniform bool ellipsoidOn;
uniform mat4 ellipsoidTransform, ellipsoidInverse;
uniform float radius;			// of the ellipsoid in its sphere space (1 + margin)

// neighbours on the grid: (di, dj, kind); kind 0 structural, 1 shear, 2 bending
const ivec3 NEIGHBOURS[12] = ivec3[12](
	ivec3(1, 0, 0), ivec3(0, -1, 0), ivec3(-1, 0, 0), ivec3(0, 1, 0),
	ivec3(1, -1, 1), ivec3(-1, -1, 1), ivec3(-1, 1, 1), ivec3(1, 1, 1),
	ivec3(2, 0, 2), ivec3(0, -2, 2), ivec3(-2, 0, 2), ivec3(0, 2, 2));

void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(xTex, c, 0).xyz;
	if (texelFetch(pinTex, c, 0).r < 0.5) {
		vec3 sum = vec3(0.0);
		float count = 0.0;
		for (int k = 0; k < 12; k++) {
			ivec2 n = c + NEIGHBOURS[k].xy;
			int kind = NEIGHBOURS[k].z;
			if (enabled[kind] < 0.5 || any(lessThan(n, ivec2(0))) || any(greaterThanEqual(n, ivec2(side))))
				continue;
			// the distance constraint: half the error each, all of it if the
			// neighbour is pinned
			vec3 d = texelFetch(xTex, n, 0).xyz - x;
			float l = length(d);
			count += 1.0;
			if (l == 0.0)
				continue;
			float share = texelFetch(pinTex, n, 0).r > 0.5 ? 1.0 : 0.5;
			sum += (stiffness[kind] * (l - rest[kind]) / l * share) * d;
		}
		if (c == dragTexel) {
			sum += mouseStiffness * (dragTarget - x);
			count += 1.0;
		}
		if (count > 0.0)
			x += (relaxation / count) * sum;
	}
	// the ground, then the ellipsoid: pushed out in its sphere space
	x.y = max(x.y, 0.0);
	if (ellipsoidOn) {
		vec3 local = (ellipsoidInverse * vec4(x, 1.0)).xyz;
		float dist = length(local);
		if (dist < radius && dist > 0.0)
			x += (ellipsoidTransform * vec4(local * ((radius - dist) / dist), 0.0)).xyz;
	}
	fragColor = vec4(x, 1.0);
}`;

// 3. normals from the neighbours (one-sided at the border)
const NORMALS = /* glsl */ `
layout(location = 0) out highp vec4 fragColor;
uniform highp sampler2D xTex;
uniform int side;
vec3 X(ivec2 c) { return texelFetch(xTex, clamp(c, ivec2(0), ivec2(side - 1)), 0).xyz; }
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 du = X(c + ivec2(1, 0)) - X(c - ivec2(1, 0));
	vec3 dv = X(c + ivec2(0, 1)) - X(c - ivec2(0, 1));
	fragColor = vec4(normalize(cross(dv, du)), 0.0);
}`;

// GPU Mass Spring Verlet. The state is one render target with two textures,
// the positions and the previous positions (multiple render targets); a
// substep is two passes from one target into the other:
//   1. forces and Verlet: each particle sums gravity, air drag, its 12 springs
//      (from the positions and velocities (x - x_prev) / h of the last
//      substep) and the mouse spring, and moves to 2 x - x_prev + f/m h^2;
//      the old x is the new x_prev
//   2. strain limiting (x_prev moves with x), then the ground and the
//      ellipsoid push it out; the velocity loses its part into the surface and
//      'friction' of the rest
const SPRING_VERLET = /* glsl */ `
layout(location = 0) out highp vec4 fragColor;
layout(location = 1) out highp vec4 fragPrev;
uniform highp sampler2D xTex, prevTex, pinTex;	// pinTex: r pinned, g mass
uniform int side;
uniform vec3 rest, ks, kd;		// structural, shear, bending; kd negative = damping
uniform vec3 gravity;
uniform float damping, h;		// air drag per kg (1/s), the substep
uniform vec3 mouse;				// the mouse spring: ks, kd, max force
uniform ivec2 dragTexel;
uniform vec3 dragTarget;
const ivec3 NEIGHBOURS[12] = ivec3[12](
	ivec3(1, 0, 0), ivec3(0, -1, 0), ivec3(-1, 0, 0), ivec3(0, 1, 0),
	ivec3(1, -1, 1), ivec3(-1, -1, 1), ivec3(-1, 1, 1), ivec3(1, 1, 1),
	ivec3(2, 0, 2), ivec3(0, -2, 2), ivec3(-2, 0, 2), ivec3(0, 2, 2));
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(xTex, c, 0).xyz;
	vec3 xPrev = texelFetch(prevTex, c, 0).xyz;
	vec2 pin = texelFetch(pinTex, c, 0).rg;
	vec3 next = x;
	if (pin.r < 0.5) {
		float m = pin.g;
		vec3 v = (x - xPrev) / h;
		vec3 f = m * (gravity + damping * v);
		for (int k = 0; k < 12; k++) {
			ivec2 n = c + NEIGHBOURS[k].xy;
			int kind = NEIGHBOURS[k].z;
			if (any(lessThan(n, ivec2(0))) || any(greaterThanEqual(n, ivec2(side))))
				continue;
			vec3 xj = texelFetch(xTex, n, 0).xyz;
			vec3 vj = (xj - texelFetch(prevTex, n, 0).xyz) / h;
			vec3 d = x - xj;
			float l = length(d);
			if (l == 0.0)
				continue;
			float s = -ks[kind] * (l - rest[kind]) + kd[kind] * (dot(v - vj, d) / l);
			f += (s / l) * d;
		}
		if (c == dragTexel) {		// the mouse spring, its force limited
			vec3 d = x - dragTarget;
			float l = length(d);
			if (l > 1e-6) {
				vec3 dir = d / l;
				f += (-mouse.x * min(l, mouse.z / mouse.x) + mouse.y * dot(v, dir)) * dir;
			}
		}
		next = x + (x - xPrev) + f * (h * h / m);
	} else if (c == dragTexel) {
		next = dragTarget;		// a pinned particle follows the mouse
	}
	fragColor = vec4(next, 1.0);
	fragPrev = vec4(x, 1.0);
}`;

const STRAIN_LIMIT = /* glsl */ `
layout(location = 0) out highp vec4 fragColor;
layout(location = 1) out highp vec4 fragPrev;
uniform highp sampler2D xTex, prevTex, pinTex;
uniform int side;
uniform vec3 rest;
uniform float maxStretch;		// 0: no strain limiting
uniform float friction;
uniform bool ellipsoidOn;
uniform mat4 ellipsoidTransform, ellipsoidInverse;
uniform float radius;
const ivec3 NEIGHBOURS[8] = ivec3[8](
	ivec3(1, 0, 0), ivec3(0, -1, 0), ivec3(-1, 0, 0), ivec3(0, 1, 0),
	ivec3(1, -1, 1), ivec3(-1, -1, 1), ivec3(-1, 1, 1), ivec3(1, 1, 1));
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(xTex, c, 0).xyz;
	vec3 xPrev = texelFetch(prevTex, c, 0).xyz;
	if (maxStretch > 0.0 && texelFetch(pinTex, c, 0).r < 0.5) {
		vec3 correction = vec3(0.0);
		float stretched = 0.0;
		for (int k = 0; k < 8; k++) {
			ivec2 n = c + NEIGHBOURS[k].xy;
			if (any(lessThan(n, ivec2(0))) || any(greaterThanEqual(n, ivec2(side))))
				continue;
			vec3 d = texelFetch(xTex, n, 0).xyz - x;
			float l = length(d), limit = maxStretch * rest[NEIGHBOURS[k].z];
			if (l > limit) {
				float share = texelFetch(pinTex, n, 0).r > 0.5 ? 1.0 : 0.5;
				correction += (share * (l - limit) / l) * d;
				stretched += 1.0;
			}
		}
		if (stretched > 0.0) {
			x += correction / stretched;
			xPrev += correction / stretched;
		}
	}
	// the ground, then the ellipsoid
	vec3 pushed = x;
	pushed.y = max(pushed.y, 0.0);
	if (ellipsoidOn) {
		vec3 local = (ellipsoidInverse * vec4(pushed, 1.0)).xyz;
		float dist = length(local);
		if (dist < radius && dist > 0.0)
			pushed += (ellipsoidTransform * vec4(local * ((radius - dist) / dist), 0.0)).xyz;
	}
	vec3 push = pushed - x;
	if (dot(push, push) > 0.0) {
		vec3 n = normalize(push), v = x - xPrev;
		float vn = dot(v, n);
		vec3 kept = (1.0 - friction) * (v - vn * n) + max(vn, 0.0) * n;
		xPrev = pushed - kept;
	}
	fragColor = vec4(pushed, 1.0);
	fragPrev = vec4(xPrev, 1.0);
}`;

// GPU Implicit Euler (demos/common/gpu_implicit.h has the same for OpenGL 3.3).
// The state is one render target of two textures, positions and velocities;
// a substep is: b; u = A v and the start of the conjugate gradients (x, r, p
// into three textures); the reduction of r.r and b.b; 'iterations' times
// u = A p, the reduction of r.r, p.u, r.u and u.u together (2 x 2 texels a
// pass, down to one texel) and the update of x, r and p in one pass; then
// x' = x + h v' with the colliders, and the passes of strain limiting.
const SPRINGS = /* glsl */ `
const ivec3 NEIGHBOURS[12] = ivec3[12](
	ivec3(1, 0, 0), ivec3(0, -1, 0), ivec3(-1, 0, 0), ivec3(0, 1, 0),
	ivec3(1, -1, 1), ivec3(-1, -1, 1), ivec3(-1, 1, 1), ivec3(1, 1, 1),
	ivec3(2, 0, 2), ivec3(0, -2, 2), ivec3(-2, 0, 2), ivec3(0, 2, 2));
bool outside(ivec2 n, int side) { return any(lessThan(n, ivec2(0))) || any(greaterThanEqual(n, ivec2(side))); }
// (h df/dv + h^2 df/dx) w of a spring along d
vec3 blockTimes(vec3 d, float rest, float ks, float kd, float h, vec3 w) {
	float l = length(d);
	if (l < 1e-6) return vec3(0.0);
	vec3 n = d / l;
	float t = max(1.0 - rest / l, 0.0);
	vec3 along = dot(n, w) * n;
	return (h * kd - h * h * ks) * along - (h * h * ks * t) * (w - along);
}
// the same for the mouse spring (ks, kd, max force) towards target
vec3 mouseBlockTimes(vec3 mouse, vec3 x, vec3 target, float h, vec3 w) {
	vec3 d = x - target;
	float len = length(d);
	if (len < 1e-6) return (-h * h * mouse.x) * w;
	vec3 n = d / len;
	vec3 along = dot(n, w) * n;
	vec3 kx = len * mouse.x <= mouse.z ? -mouse.x * w : -(mouse.z / len) * (w - along);
	return h * mouse.y * along + h * h * kx;
}`;

// b = M v + h f - h (df/dv) v
const IMPLICIT_B = /* glsl */ `
layout(location = 0) out highp vec4 fragColor;
uniform highp sampler2D xTex, vTex, pinTex;
uniform int side;
uniform vec3 rest, ks, kd, gravity, mouse;
uniform float damping, h;
uniform ivec2 dragTexel;
uniform vec3 dragTarget;
${SPRINGS}
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec2 pin = texelFetch(pinTex, c, 0).rg;
	if (pin.r > 0.5) { fragColor = vec4(0.0); return; }
	vec3 x = texelFetch(xTex, c, 0).xyz, v = texelFetch(vTex, c, 0).xyz;
	float m = pin.g;
	vec3 f = m * (gravity + damping * v), dv = vec3(0.0);
	for (int k = 0; k < 12; k++) {
		ivec2 n = c + NEIGHBOURS[k].xy;
		int kind = NEIGHBOURS[k].z;
		if (outside(n, side)) continue;
		vec3 d = x - texelFetch(xTex, n, 0).xyz, w = v - texelFetch(vTex, n, 0).xyz;
		float l = length(d);
		if (l < 1e-6) continue;
		vec3 nrm = d / l;
		f += (-ks[kind] * (l - rest[kind]) + kd[kind] * dot(w, nrm)) * nrm;
		dv += (kd[kind] * dot(nrm, w)) * nrm;
	}
	if (c == dragTexel) {
		vec3 d = x - dragTarget;
		float len = length(d);
		if (len >= 1e-6) {
			vec3 dir = d / len;
			f += (-mouse.x * min(len, mouse.z / mouse.x) + mouse.y * dot(v, dir)) * dir;
			dv += (mouse.y * dot(dir, v)) * dir;
		}
	}
	fragColor = vec4(m * v + h * f - h * dv, 0.0);
}`;

// u = A w
const MULTIPLY_A = /* glsl */ `
layout(location = 0) out highp vec4 fragColor;
uniform highp sampler2D xTex, wTex, pinTex;
uniform int side;
uniform vec3 rest, ks, kd, mouse;
uniform float h;
uniform ivec2 dragTexel;
uniform vec3 dragTarget;
${SPRINGS}
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec2 pin = texelFetch(pinTex, c, 0).rg;
	if (pin.r > 0.5) { fragColor = vec4(0.0); return; }
	vec3 x = texelFetch(xTex, c, 0).xyz, w = texelFetch(wTex, c, 0).xyz;
	vec3 sum = pin.g * w;
	for (int k = 0; k < 12; k++) {
		ivec2 n = c + NEIGHBOURS[k].xy;
		int kind = NEIGHBOURS[k].z;
		if (outside(n, side)) continue;
		sum -= blockTimes(x - texelFetch(xTex, n, 0).xyz, rest[kind], ks[kind], kd[kind], h, w - texelFetch(wTex, n, 0).xyz);
	}
	if (c == dragTexel) sum -= mouseBlockTimes(mouse, x, dragTarget, h, w);
	fragColor = vec4(sum, 0.0);
}`;

// the start: x = v (0 if pinned), r = b - A v, p = r
const CG_START = /* glsl */ `
layout(location = 0) out highp vec4 xOut;
layout(location = 1) out highp vec4 rOut;
layout(location = 2) out highp vec4 pOut;
uniform highp sampler2D bTex, uTex, vTex, pinTex;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	bool pinned = texelFetch(pinTex, c, 0).r > 0.5;
	vec3 r = texelFetch(bTex, c, 0).xyz - texelFetch(uTex, c, 0).xyz;
	xOut = vec4(pinned ? vec3(0.0) : texelFetch(vTex, c, 0).xyz, 0.0);
	rOut = vec4(r, 0.0);
	pOut = vec4(r, 0.0);
}`;

// the first reduction: mode 0 (r.r, p.u, r.u, u.u), mode 1 (r.r, p.p, 0, 0) with b as p
const REDUCE_FIRST = /* glsl */ `
layout(location = 0) out highp vec4 fragColor;
uniform highp sampler2D rTex, pTex, uTex;
uniform int size, mode;
void main() {
	ivec2 c = 2 * ivec2(gl_FragCoord.xy);
	vec4 sum = vec4(0.0);
	for (int j = 0; j < 2; j++)
		for (int i = 0; i < 2; i++) {
			ivec2 t = c + ivec2(i, j);
			if (t.x >= size || t.y >= size) continue;
			vec3 r = texelFetch(rTex, t, 0).xyz, p = texelFetch(pTex, t, 0).xyz;
			if (mode == 1) sum += vec4(dot(r, r), dot(p, p), 0.0, 0.0);
			else {
				vec3 u = texelFetch(uTex, t, 0).xyz;
				sum += vec4(dot(r, r), dot(p, u), dot(r, u), dot(u, u));
			}
		}
	fragColor = sum;
}`;
const REDUCE = /* glsl */ `
layout(location = 0) out highp vec4 fragColor;
uniform highp sampler2D src;
uniform int size;
void main() {
	ivec2 c = 2 * ivec2(gl_FragCoord.xy);
	vec4 sum = vec4(0.0);
	for (int j = 0; j < 2; j++)
		for (int i = 0; i < 2; i++) {
			ivec2 t = c + ivec2(i, j);
			if (t.x < size && t.y < size) sum += texelFetch(src, t, 0);
		}
	fragColor = sum;
}`;

// the update of x, r and p (the paper's equations 16 to 19); no change once converged
const CG_UPDATE = /* glsl */ `
layout(location = 0) out highp vec4 xOut;
layout(location = 1) out highp vec4 rOut;
layout(location = 2) out highp vec4 pOut;
uniform highp sampler2D xTex, rTex, pTex, uTex, sums, norms;
uniform float tol2;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(xTex, c, 0).xyz, r = texelFetch(rTex, c, 0).xyz, p = texelFetch(pTex, c, 0).xyz;
	vec4 s = texelFetch(sums, ivec2(0), 0);
	float bb = texelFetch(norms, ivec2(0), 0).y;
	if (s.x > tol2 * bb && s.y > 0.0) {
		vec3 u = texelFetch(uTex, c, 0).xyz;
		float alpha = s.x / s.y;
		float beta = (s.x - 2.0 * alpha * s.z + alpha * alpha * s.w) / s.x;
		x += alpha * p;
		r -= alpha * u;
		p = r + beta * p;
	}
	xOut = vec4(x, 0.0);
	rOut = vec4(r, 0.0);
	pOut = vec4(p, 0.0);
}`;

// x' = x + h v', then the ground and the ellipsoid
const IMPLICIT_INTEGRATE = /* glsl */ `
layout(location = 0) out highp vec4 xOut;
layout(location = 1) out highp vec4 vOut;
uniform highp sampler2D xTex, vTex, pinTex;
uniform float h, friction;
uniform ivec2 dragTexel;
uniform vec3 dragTarget;
uniform bool ellipsoidOn;
uniform mat4 ellipsoidTransform, ellipsoidInverse;
uniform float radius;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(xTex, c, 0).xyz, v = texelFetch(vTex, c, 0).xyz;
	if (texelFetch(pinTex, c, 0).r > 0.5) {
		v = vec3(0.0);
		if (c == dragTexel) x = dragTarget;
	} else {
		x += h * v;
	}
	vec3 pushed = x;
	pushed.y = max(pushed.y, 0.0);
	if (ellipsoidOn) {
		vec3 local = (ellipsoidInverse * vec4(pushed, 1.0)).xyz;
		float dist = length(local);
		if (dist < radius && dist > 0.0)
			pushed += (ellipsoidTransform * vec4(local * ((radius - dist) / dist), 0.0)).xyz;
	}
	vec3 push = pushed - x;
	if (dot(push, push) > 0.0) {
		vec3 n = normalize(push);
		float vn = dot(v, n);
		v = (1.0 - friction) * (v - vn * n) + max(vn, 0.0) * n;
	}
	xOut = vec4(pushed, 1.0);
	vOut = vec4(v, 0.0);
}`;

// one pass of strain limiting; the velocity changes by the correction / h
const IMPLICIT_STRAIN = /* glsl */ `
layout(location = 0) out highp vec4 xOut;
layout(location = 1) out highp vec4 vOut;
uniform highp sampler2D xTex, vTex, pinTex;
uniform int side;
uniform vec3 rest;
uniform float maxStretch, h;
const ivec3 NEIGHBOURS[8] = ivec3[8](
	ivec3(1, 0, 0), ivec3(0, -1, 0), ivec3(-1, 0, 0), ivec3(0, 1, 0),
	ivec3(1, -1, 1), ivec3(-1, -1, 1), ivec3(-1, 1, 1), ivec3(1, 1, 1));
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(xTex, c, 0).xyz, v = texelFetch(vTex, c, 0).xyz;
	if (texelFetch(pinTex, c, 0).r < 0.5) {
		vec3 correction = vec3(0.0);
		float stretched = 0.0;
		for (int k = 0; k < 8; k++) {
			ivec2 n = c + NEIGHBOURS[k].xy;
			if (any(lessThan(n, ivec2(0))) || any(greaterThanEqual(n, ivec2(side)))) continue;
			vec3 d = texelFetch(xTex, n, 0).xyz - x;
			float l = length(d), limit = maxStretch * rest[NEIGHBOURS[k].z];
			if (l > limit) {
				float share = texelFetch(pinTex, n, 0).r > 0.5 ? 1.0 : 0.5;
				correction += (share * (l - limit) / l) * d;
				stretched += 1.0;
			}
		}
		if (stretched > 0.0) {
			x += correction / stretched;
			v += correction / (stretched * h);
		}
	}
	xOut = vec4(x, 1.0);
	vOut = vec4(v, 0.0);
}`;

// the start of a state target: the positions, and velocities 0
const INIT_XV = /* glsl */ `
layout(location = 0) out highp vec4 xOut;
layout(location = 1) out highp vec4 vOut;
uniform highp sampler2D src;
void main() { xOut = texelFetch(src, ivec2(gl_FragCoord.xy), 0); vOut = vec4(0.0); }`;

// copies a texture (the initial state); into both textures of a state target
const COPY2 = /* glsl */ `
layout(location = 0) out highp vec4 fragColor;
layout(location = 1) out highp vec4 fragPrev;
uniform highp sampler2D src;
void main() { fragColor = fragPrev = texelFetch(src, ivec2(gl_FragCoord.xy), 0); }`;

// copies a texture (the initial state)
const COPY = /* glsl */ `
layout(location = 0) out highp vec4 fragColor;
uniform highp sampler2D src;
void main() { fragColor = texelFetch(src, ivec2(gl_FragCoord.xy), 0); }`;

// 4. drawing: positions and normals from the textures
const MESH_VERTEX = /* glsl */ `
uniform highp sampler2D xTex, normalTex;
uniform float pointSize;
attribute vec2 texel;
varying vec3 vNormal;
void main() {
	ivec2 c = ivec2(texel);
	vNormal = texelFetch(normalTex, c, 0).xyz;
	gl_Position = projectionMatrix * viewMatrix * vec4(texelFetch(xTex, c, 0).xyz, 1.0);
	gl_PointSize = pointSize;
}`;
// lit from above and in front, both sides (a cloth has no inside)
const LIT = /* glsl */ `
layout(location = 0) out highp vec4 fragColor;
uniform vec3 color;
varying vec3 vNormal;
void main() {
	float diffuse = abs(dot(normalize(vNormal), normalize(vec3(0.3, 1.0, 0.6))));
	fragColor = vec4(color * (0.35 + 0.65 * diffuse), 1.0);
}`;
const FLAT = /* glsl */ `
layout(location = 0) out highp vec4 fragColor;
uniform vec3 color;
void main() { fragColor = vec4(color, 1.0); }`;

// ---------------------------------------------------------------- what both share
// The plumbing of a GPU method on top of its CPU reference class (which has the
// parameters, the UI and the mouse): the full-screen passes, the float
// textures, drawing from them, picking and the GPU timer. A subclass has
// this.current (the render target, and the index of its texture, with the
// positions), createState(start, pins) and gpuStep(dt).
const gpuMethod = (Reference) => class extends Reference {
	constructor(renderer) {
		super();
		this.renderer = renderer;
		this.gpu = { time: 'measuring' };		// GPU time of a step (ms), when the browser tells it
		// the full-screen quad of the passes
		this.quad = new THREE.Mesh(new THREE.PlaneGeometry(2, 2));
		this.quad.frustumCulled = false;
		this.quadScene = new THREE.Scene();
		this.quadScene.add(this.quad);
		this.quadCamera = new THREE.Camera();
		this.passes = {};
		this.group = new THREE.Group();
		const gl = renderer.getContext();
		this.timer = gl.getExtension('EXT_disjoint_timer_query_webgl2');
		if (!this.timer) this.gpu.time = 'not available here';
	}
	// a pass: the full-screen quad with a fragment shader
	pass(fragmentShader, uniforms) {
		return new THREE.ShaderMaterial({ glslVersion: THREE.GLSL3, vertexShader: QUAD_VERTEX, fragmentShader, uniforms, depthTest: false, depthWrite: false });
	}
	// a side x side float render target (count: its textures)
	target(count = 1, size = this.side) {
		return new THREE.WebGLRenderTarget(size, size, {
			type: THREE.FloatType, format: THREE.RGBAFormat, minFilter: THREE.NearestFilter, magFilter: THREE.NearestFilter,
			depthBuffer: false, generateMipmaps: false, count });
	}
	positionTexture() { return this.current.target.textures[this.current.index]; }

	// the textures window (gpu_debug.js): texture 'index' of render target
	// 'target', read back as w * h RGBA floats
	readTarget(target, index = 0) {
		const w = target.width, h = target.height, out = new Float32Array(4 * w * h);
		this.renderer.readRenderTargetPixels(target, 0, 0, w, h, out, undefined, index);
		return out;
	}
	shownTexture(name, target, index, channels, note) {
		return { name, w: target.width, h: target.height, channels, note, read: () => this.readTarget(target, index) };
	}
	// the positions, the normals and the pins; a solver adds its own
	debugTextures() {
		const s = this.side, pins = this.pinTexture;
		return [
			this.shownTexture('positions', this.current.target, this.current.index, 3, 'xyz (m) of particle j * side + i at texel (i, j)'),
			...this.solverTextures(),
			this.shownTexture('normals', this.normalTarget, 0, 3, 'unit, for drawing'),
			{ name: 'pins and masses', w: s, h: s, channels: 2, note: 'r: 1 pinned; g: mass (kg)', read: () => Float32Array.from(pins.image.data) },
		];
	}
	solverTextures() { return []; }

	initSolver() {
		super.initSolver();			// the CPU solver's rest lengths, for the uniforms
		const p = this.particles;
		this.side = ClothMethod.scene.quads + 1;
		for (const t of this.targets || []) t.dispose();
		this.targets = [];
		if (this.normalTarget) this.normalTarget.dispose();
		this.normalTarget = this.target();
		// the initial positions; the pinned particles (r = 1) and the masses (g), as data textures
		const data = new Float32Array(4 * p.n), pins = new Float32Array(4 * p.n);
		for (let i = 0; i < p.n; i++) {
			data.set([p.x[i], p.y[i], p.z[i], 1], 4 * i);
			pins[4 * i] = p.invMass[i] === 0 ? 1 : 0;
			pins[4 * i + 1] = p.mass[i];
		}
		const dataTexture = (array) => {
			const t = new THREE.DataTexture(array, this.side, this.side, THREE.RGBAFormat, THREE.FloatType);
			t.needsUpdate = true;
			return t;
		};
		if (this.pinTexture) this.pinTexture.dispose();
		this.pinTexture = dataTexture(pins);
		const start = dataTexture(data);
		this.createState(start);
		start.dispose();
		this.computeNormals();
		this.buildMesh();
		this.readBack();
	}

	// draws the full-screen quad with a pass into a target
	run(material, target) {
		const r = this.renderer, before = r.getRenderTarget();
		this.quad.material = material;
		r.setRenderTarget(target);
		r.render(this.quadScene, this.quadCamera);
		r.setRenderTarget(before);
	}

	computeNormals() {
		const n = this.passes.normals.uniforms;
		n.xTex.value = this.positionTexture();
		n.side.value = this.side;
		this.run(this.passes.normals, this.normalTarget);
	}

	step(dt) {
		this.syncSolver();
		const query = this.beginTimer();
		this.gpuStep(dt);
		this.computeNormals();
		this.endTimer(query);
	}
	// the dragged particle's texel, or (-1, -1)
	dragTexel(drag) { return drag.index === -1 ? [-1, -1] : [drag.index % this.side, Math.floor(drag.index / this.side)]; }
	// the scene's ellipsoid into a pass's uniforms
	ellipsoidUniforms(U) {
		const sc = ClothMethod.scene;
		U.ellipsoidOn.value = sc.ellipsoid;
		U.ellipsoidTransform.value.fromArray(this.ellipsoid.transform);
		U.ellipsoidInverse.value.fromArray(this.ellipsoid.inverse);
		U.radius.value = 1 + sc.margin;
	}

	largestStretch() { return -1; }		// the particles are on the GPU: no stretch measured (#60)

	// ---------------------------------------------------------------- GPU time
	// the GPU time of the last measured step (ms), 0 until one is measured, -1
	// where the browser has no timer (then the app times step() on the CPU)
	gpuStepMs() {
		if (!this.timer) return -1;
		const t = Number(this.gpu.time);
		return Number.isFinite(t) ? t : 0;
	}
	// a timer query around a step, now and then; read a few frames later
	beginTimer() {
		if (!this.timer || this.pendingQuery) return null;
		const gl = this.renderer.getContext(), q = gl.createQuery();
		gl.beginQuery(this.timer.TIME_ELAPSED_EXT, q);
		return q;
	}
	endTimer(q) {
		const gl = this.renderer.getContext();
		if (q) { gl.endQuery(this.timer.TIME_ELAPSED_EXT); this.pendingQuery = q; return; }
		if (!this.pendingQuery || !gl.getQueryParameter(this.pendingQuery, gl.QUERY_RESULT_AVAILABLE)) return;
		if (!gl.getParameter(this.timer.GPU_DISJOINT_EXT))
			this.gpu.time = (gl.getQueryParameter(this.pendingQuery, gl.QUERY_RESULT) / 1e6).toFixed(3);
		gl.deleteQuery(this.pendingQuery);
		this.pendingQuery = null;
	}

	// ---------------------------------------------------------------- reading back
	// the positions into the CPU copy (this.particles), for picking
	readBack() {
		const p = this.particles, buffer = new Float32Array(4 * p.n), c = this.current;
		this.renderer.readRenderTargetPixels(c.target, 0, 0, this.side, this.side, buffer, undefined, c.index);
		for (let i = 0; i < p.n; i++) { p.x[i] = buffer[4 * i]; p.y[i] = buffer[4 * i + 1]; p.z[i] = buffer[4 * i + 2]; }
	}
	// one particle's position
	position(i) {
		const b = new Float32Array(4), c = this.current;
		this.renderer.readRenderTargetPixels(c.target, i % this.side, Math.floor(i / this.side), 1, 1, b, undefined, c.index);
		return [b[0], b[1], b[2]];
	}

	onMouse(type, origin, dir) {
		if (type === 'press') this.readBack();		// pick from the current positions
		return super.onMouse(type, origin, dir);
	}

	// ---------------------------------------------------------------- drawing
	buildMesh() {
		this.group.clear();
		const cloth = this.cloth, side = this.side, texels = new Float32Array(2 * side * side);
		for (let i = 0; i < side * side; i++) { texels[2 * i] = i % side; texels[2 * i + 1] = Math.floor(i / side); }
		const geometry = (index) => {
			const g = new THREE.BufferGeometry();
			// the vertex shader needs a position attribute only for three.js; the
			// positions come from the texture
			g.setAttribute('position', new THREE.BufferAttribute(new Float32Array(3 * side * side), 3));
			g.setAttribute('texel', new THREE.BufferAttribute(texels, 2));
			if (index) g.setIndex(new THREE.BufferAttribute(index, 1));
			return g;
		};
		const material = (fragmentShader, color, extra = {}) => new THREE.ShaderMaterial({
			glslVersion: THREE.GLSL3, vertexShader: MESH_VERTEX, fragmentShader, side: THREE.DoubleSide,
			// the colour as sRGB, written out as it is (no colour management in these shaders)
			uniforms: { xTex: { value: null }, normalTex: { value: null }, pointSize: { value: 4 },
				color: { value: new THREE.Vector3((color >> 16) / 255, ((color >> 8) & 255) / 255, (color & 255) / 255) } },
			...extra });
		this.surface = new THREE.Mesh(geometry(cloth.triangles), material(LIT, 0xd97340,
			{ polygonOffset: true, polygonOffsetFactor: 1, polygonOffsetUnits: 1 }));
		this.edges = new THREE.LineSegments(geometry(cloth.edges), material(FLAT, 0x26263a));
		this.points = new THREE.Points(geometry(null), material(FLAT, 0xffffff));
		for (const o of [this.surface, this.edges, this.points]) {
			o.frustumCulled = false;		// the geometry's own positions are all zero
			this.group.add(o);
		}
	}

	render(view) {
		for (const o of [this.surface, this.edges, this.points]) {
			o.material.uniforms.xTex.value = this.positionTexture();
			o.material.uniforms.normalTex.value = this.normalTarget.texture;
		}
		const dragging = this.drag !== -1;
		view.drawGpu(this, dragging ? this.position(this.drag) : null);
	}

	drawUI(folder) {
		super.drawUI(folder);
		folder.add(this.gpu, 'time').name('GPU time per step (ms)').listen().disable();
	}

	// ---------------------------------------------------------------- checking
	// Runs 'steps' steps (no mouse) on the GPU and on the CPU (the reference
	// class, with the same settings) from the same start and returns the
	// largest distance between them (m). Restarts the simulation. In the
	// browser's console: openclothApp.checkGpu()
	check(steps = 120) {
		const ref = this.makeReference();
		this.init(); ref.init();
		this.drag = ref.drag = -1;
		for (let k = 0; k < steps; k++) { this.step(1 / 60); ref.step(1 / 60); }
		this.readBack();
		const p = this.particles, q = ref.particles;
		let worst = 0;
		for (let i = 0; i < p.n; i++) worst = Math.max(worst, Math.hypot(p.x[i] - q.x[i], p.y[i] - q.y[i], p.z[i] - q.z[i]));
		return { steps, particles: p.n, maxDifference: worst };
	}
};

// ---------------------------------------------------------------- GPU PBD
export class GpuPbd extends gpuMethod(GpuVerletReference) {
	constructor(renderer) {
		super(renderer);
		const u = (value) => ({ value });
		this.passes = {
			integrate: this.pass(INTEGRATE, { xTex: u(null), prevTex: u(null), pinTex: u(null), gravity: u(new THREE.Vector3()),
				damping: u(0), h: u(0), dragTexel: u(new THREE.Vector2(-1, -1)), dragTarget: u(new THREE.Vector3()) }),
			constraints: this.pass(CONSTRAINTS, { xTex: u(null), pinTex: u(null), side: u(0), rest: u(new THREE.Vector3()),
				stiffness: u(new THREE.Vector3()), enabled: u(new THREE.Vector3()), relaxation: u(1), mouseStiffness: u(0),
				dragTexel: u(new THREE.Vector2(-1, -1)), dragTarget: u(new THREE.Vector3()), ellipsoidOn: u(true),
				ellipsoidTransform: u(new THREE.Matrix4()), ellipsoidInverse: u(new THREE.Matrix4()), radius: u(1) }),
			normals: this.pass(NORMALS, { xTex: u(null), side: u(0) }),
			copy: this.pass(COPY, { src: u(null) }),
		};
	}
	get name() { return 'GPU PBD (GLSL)'; }
	get description() {
		return 'Position-based Verlet in GLSL fragment shaders (Green, "Stupid OpenGL Shader Tricks", GDC 2003; after Jakobsen, GDC 2001): ' +
			'float textures, one pass to integrate, one per constraint iteration.';
	}

	solverTextures() { return [this.shownTexture('previous positions', this.prev, 0, 3, 'xyz (m) a substep ago (Verlet\'s velocity)')]; }

	// three textures in turn: the previous, the current and the next positions
	createState(start) {
		this.targets = [this.target(), this.target(), this.target()];
		[this.prev, this.cur, this.spare] = this.targets;
		this.passes.copy.uniforms.src.value = start;
		this.run(this.passes.copy, this.prev);
		this.run(this.passes.copy, this.cur);
		this.current = { target: this.cur, index: 0 };
	}

	gpuStep(dt) {
		const j = this.solver, drag = this.dragState(), h = dt / this.substeps, texel = this.dragTexel(drag);
		const I = this.passes.integrate.uniforms, C = this.passes.constraints.uniforms;
		I.gravity.value.fromArray(j.gravity);
		I.damping.value = j.damping;
		I.h.value = h;
		I.pinTex.value = C.pinTex.value = this.pinTexture;
		for (const U of [I, C]) {
			U.dragTexel.value.set(texel[0], texel[1]);
			U.dragTarget.value.fromArray(drag.target);
		}
		C.side.value = this.side;
		C.rest.value.fromArray(j.rest);
		C.stiffness.value.fromArray(j.stiffness);
		C.enabled.value.fromArray(j.enabled.map((on) => (on ? 1 : 0)));
		C.relaxation.value = j.relaxation;
		C.mouseStiffness.value = j.mouseStiffness;
		this.ellipsoidUniforms(C);
		for (let s = 0; s < this.substeps; s++) {
			// 1. integrate into the spare texture; the current one becomes the previous
			I.xTex.value = this.cur.texture;
			I.prevTex.value = this.prev.texture;
			this.run(this.passes.integrate, this.spare);
			[this.prev, this.cur, this.spare] = [this.cur, this.spare, this.prev];
			// 2. the constraint passes, ping-pong between the current and the spare texture
			for (let k = 0; k < j.iterations; k++) {
				C.xTex.value = this.cur.texture;
				this.run(this.passes.constraints, this.spare);
				[this.cur, this.spare] = [this.spare, this.cur];
			}
		}
		this.current = { target: this.cur, index: 0 };
	}

	makeReference() {
		const ref = new GpuVerletReference();
		ref.substeps = this.substeps;
		Object.assign(ref.neighbours, this.neighbours);
		for (const key of ['iterations', 'relaxation', 'damping', 'mouseStiffness'])
			ref.solver[key] = this.solver[key];
		ref.solver.stiffness = this.solver.stiffness.slice();
		ref.solver.gravity = this.solver.gravity.slice();
		return ref;
	}
}

// ---------------------------------------------------------------- GPU Mass Spring Verlet
export class GpuMassSpring extends gpuMethod(GpuSpringReference) {
	constructor(renderer) {
		super(renderer);
		const u = (value) => ({ value });
		const V3 = () => u(new THREE.Vector3());
		this.passes = {
			springs: this.pass(SPRING_VERLET, { xTex: u(null), prevTex: u(null), pinTex: u(null), side: u(0), rest: V3(), ks: V3(), kd: V3(),
				gravity: V3(), damping: u(0), h: u(0), mouse: V3(), dragTexel: u(new THREE.Vector2(-1, -1)), dragTarget: V3() }),
			strain: this.pass(STRAIN_LIMIT, { xTex: u(null), prevTex: u(null), pinTex: u(null), side: u(0), rest: V3(),
				maxStretch: u(0), friction: u(0), ellipsoidOn: u(true),
				ellipsoidTransform: u(new THREE.Matrix4()), ellipsoidInverse: u(new THREE.Matrix4()), radius: u(1) }),
			normals: this.pass(NORMALS, { xTex: u(null), side: u(0) }),
			copy: this.pass(COPY2, { src: u(null) }),
		};
	}
	get name() { return 'GPU Mass Spring Verlet (GLSL)'; }
	get description() {
		return 'Mass-spring cloth and position Verlet in GLSL fragment shaders (the 0.1 demo OpenCloth_Verlet_GLSL(GPGPU)): ' +
			'one pass for the forces and Verlet, one for strain limiting and contact, each writing two textures.';
	}

	solverTextures() { return [this.shownTexture('previous positions', this.state, 1, 3, 'xyz (m) a substep ago (Verlet\'s velocity)')]; }

	// two render targets of two textures each (positions, previous positions)
	createState(start) {
		this.targets = [this.target(2), this.target(2)];
		[this.state, this.spare] = this.targets;
		this.passes.copy.uniforms.src.value = start;
		this.run(this.passes.copy, this.state);
		this.current = { target: this.state, index: 0 };
	}

	gpuStep(dt) {
		const j = this.solver, drag = this.dragState(), substeps = this.effectiveSubsteps(), h = dt / substeps, texel = this.dragTexel(drag);
		const V = this.passes.springs.uniforms, L = this.passes.strain.uniforms;
		V.pinTex.value = L.pinTex.value = this.pinTexture;
		V.side.value = L.side.value = this.side;
		V.rest.value.fromArray(j.rest);
		L.rest.value.fromArray(j.rest);
		V.ks.value.fromArray(j.ks);
		V.kd.value.fromArray(j.kd);
		V.gravity.value.fromArray(j.gravity);
		V.damping.value = j.damping;
		V.h.value = h;
		V.mouse.value.set(j.mouse.ks, j.mouse.kd, j.mouse.maxForce);
		V.dragTexel.value.set(texel[0], texel[1]);
		V.dragTarget.value.fromArray(drag.target);
		L.maxStretch.value = j.strainLimit ? j.maxStretch : 0;
		L.friction.value = j.friction;
		this.ellipsoidUniforms(L);
		for (let s = 0; s < substeps; s++) {
			for (const [pass, U] of [[this.passes.springs, V], [this.passes.strain, L]]) {
				U.xTex.value = this.state.textures[0];
				U.prevTex.value = this.state.textures[1];
				this.run(pass, this.spare);
				[this.state, this.spare] = [this.spare, this.state];
			}
		}
		this.current = { target: this.state, index: 0 };
	}

	// without the ellipsoid: the slide over it is chaotic (on the CPU alone,
	// moving one particle by 10 um puts the cloth 17 cm elsewhere 150 steps
	// later); float and double stay about as close as the CPU in float and in
	// double do, 1.5 mm after 30 steps, about 2 cm after 120 as the cloth lands
	check(steps = 120) {
		const sc = ClothMethod.scene, ellipsoid = sc.ellipsoid;
		sc.ellipsoid = false;
		try { return super.check(steps); } finally { sc.ellipsoid = ellipsoid; this.init(); }
	}

	makeReference() {
		const ref = new GpuSpringReference();
		for (const key of ['substeps', 'autoSubsteps', 'strainLimit', 'maxStretch'])
			ref[key] = this[key];
		Object.assign(ref.stiffness, this.stiffness);
		ref.forces = { gravity: this.forces.gravity.slice(), damping: this.forces.damping };
		Object.assign(ref.mouseSpring, this.mouseSpring);
		return ref;
	}
}

// ---------------------------------------------------------------- GPU Implicit Euler
export class GpuImplicit extends gpuMethod(GpuImplicitReference) {
	constructor(renderer) {
		super(renderer);
		const u = (value) => ({ value });
		const V3 = () => u(new THREE.Vector3());
		const springs = () => ({ side: u(0), rest: V3(), ks: V3(), kd: V3(), mouse: V3(), h: u(0),
			dragTexel: u(new THREE.Vector2(-1, -1)), dragTarget: V3(), pinTex: u(null), xTex: u(null) });
		this.passes = {
			b: this.pass(IMPLICIT_B, { ...springs(), vTex: u(null), gravity: V3(), damping: u(0) }),
			multiply: this.pass(MULTIPLY_A, { ...springs(), wTex: u(null) }),
			start: this.pass(CG_START, { bTex: u(null), uTex: u(null), vTex: u(null), pinTex: u(null) }),
			reduceFirst: this.pass(REDUCE_FIRST, { rTex: u(null), pTex: u(null), uTex: u(null), size: u(0), mode: u(0) }),
			reduce: this.pass(REDUCE, { src: u(null), size: u(0) }),
			update: this.pass(CG_UPDATE, { xTex: u(null), rTex: u(null), pTex: u(null), uTex: u(null), sums: u(null), norms: u(null), tol2: u(0) }),
			integrate: this.pass(IMPLICIT_INTEGRATE, { xTex: u(null), vTex: u(null), pinTex: u(null), h: u(0), friction: u(0),
				dragTexel: u(new THREE.Vector2(-1, -1)), dragTarget: V3(), ellipsoidOn: u(true),
				ellipsoidTransform: u(new THREE.Matrix4()), ellipsoidInverse: u(new THREE.Matrix4()), radius: u(1) }),
			strain: this.pass(IMPLICIT_STRAIN, { xTex: u(null), vTex: u(null), pinTex: u(null), side: u(0), rest: V3(), maxStretch: u(1.1), h: u(0) }),
			normals: this.pass(NORMALS, { xTex: u(null), side: u(0) }),
			copy: this.pass(INIT_XV, { src: u(null) }),
		};
	}
	get name() { return 'GPU Implicit Euler (GLSL)'; }
	get description() {
		return 'Mass-spring cloth, backward Euler in GLSL fragment shaders, conjugate gradients on the GPU (Rodriguez-Navarro and Susin, VRIPHYS 2006): ' +
			'per iteration one pass for A p, one reduction of four dot products, one update into three textures.';
	}

	solverTextures() {
		const k = this.solver.iterations % 2;		// the last iteration's x, r, p
		return [
			this.shownTexture('velocities', this.current.target, 1, 3, 'v (m/s) at the end of the last substep'),
			this.shownTexture('b', this.b, 0, 3, 'the right-hand side M v + h f - h df/dv v'),
			this.shownTexture('A p', this.u, 0, 3, 'the last product of the matrix'),
			this.shownTexture('CG x', this.cg[k], 0, 3, 'the new velocities being solved for'),
			this.shownTexture('CG r', this.cg[k], 1, 3, 'the residual b - A x'),
			this.shownTexture('CG p', this.cg[k], 2, 3, 'the search direction'),
		];
	}

	// the state (positions, velocities) twice, b, u, the solver's x, r, p
	// twice, and the reduction down to one texel
	createState(start) {
		this.state = this.target(2); this.spare = this.target(2);
		this.b = this.target(); this.u = this.target();
		this.cg = [this.target(3), this.target(3)];
		this.levels = []; this.sizes = [];
		for (let s = this.side; s > 1;) {
			s = Math.ceil(s / 2);
			this.sizes.push(s);
			this.levels.push(this.target(1, s));
		}
		this.norms = this.target(1, 1);
		this.targets = [this.state, this.spare, this.b, this.u, ...this.cg, ...this.levels, this.norms];
		this.passes.copy.uniforms.src.value = start;
		this.run(this.passes.copy, this.state);
		this.current = { target: this.state, index: 0 };
	}

	// r, p, u (mode 0) or r, b (mode 1) reduced to one texel, the last level into 'last' if given
	reduceTo(mode, r, p, u, last) {
		const F = this.passes.reduceFirst.uniforms, R = this.passes.reduce.uniforms, n = this.levels.length;
		F.rTex.value = r; F.pTex.value = p; F.uTex.value = u || p; F.size.value = this.side; F.mode.value = mode;
		this.run(this.passes.reduceFirst, n === 1 && last ? last : this.levels[0]);
		for (let k = 1; k < n; k++) {
			R.src.value = this.levels[k - 1].texture;
			R.size.value = this.sizes[k - 1];
			this.run(this.passes.reduce, k === n - 1 && last ? last : this.levels[k]);
		}
	}

	gpuStep(dt) {
		const j = this.solver, drag = this.dragState(), h = dt / this.substeps, texel = this.dragTexel(drag), P = this.passes;
		for (const U of [P.b.uniforms, P.multiply.uniforms]) {
			U.side.value = this.side;
			U.rest.value.fromArray(j.rest);
			U.ks.value.fromArray(j.ks);
			U.kd.value.fromArray(j.kd);
			U.mouse.value.set(j.mouse.ks, j.mouse.kd, j.mouse.maxForce);
			U.h.value = h;
			U.dragTexel.value.set(texel[0], texel[1]);
			U.dragTarget.value.fromArray(drag.target);
			U.pinTex.value = this.pinTexture;
		}
		P.b.uniforms.gravity.value.fromArray(j.gravity);
		P.b.uniforms.damping.value = j.damping;
		P.start.uniforms.pinTex.value = this.pinTexture;
		P.update.uniforms.tol2.value = j.tolerance * j.tolerance;
		P.update.uniforms.norms.value = this.norms.texture;
		P.update.uniforms.sums.value = this.levels[this.levels.length - 1].texture;
		const I = P.integrate.uniforms, S = P.strain.uniforms;
		I.pinTex.value = S.pinTex.value = this.pinTexture;
		I.h.value = S.h.value = h;
		I.friction.value = j.friction;
		I.dragTexel.value.set(texel[0], texel[1]);
		I.dragTarget.value.fromArray(drag.target);
		this.ellipsoidUniforms(I);
		S.side.value = this.side;
		S.rest.value.fromArray(j.rest);
		S.maxStretch.value = j.maxStretch;

		for (let s = 0; s < this.substeps; s++) {
			const x = this.state.textures[0], v = this.state.textures[1];
			P.b.uniforms.xTex.value = x; P.b.uniforms.vTex.value = v;
			this.run(P.b, this.b);
			const M = P.multiply.uniforms;
			M.xTex.value = x; M.wTex.value = v;
			this.run(P.multiply, this.u);
			let k = 0;
			P.start.uniforms.bTex.value = this.b.texture; P.start.uniforms.uTex.value = this.u.texture; P.start.uniforms.vTex.value = v;
			this.run(P.start, this.cg[k]);
			this.reduceTo(1, this.cg[k].textures[1], this.b.texture, null, this.norms);
			for (let it = 0; it < j.iterations; it++) {
				const cg = this.cg[k].textures;
				M.wTex.value = cg[2];
				this.run(P.multiply, this.u);
				this.reduceTo(0, cg[1], cg[2], this.u.texture, null);
				const U = P.update.uniforms;
				U.xTex.value = cg[0]; U.rTex.value = cg[1]; U.pTex.value = cg[2]; U.uTex.value = this.u.texture;
				this.run(P.update, this.cg[1 - k]);
				k = 1 - k;
			}
			I.xTex.value = x; I.vTex.value = this.cg[k].textures[0];
			this.run(P.integrate, this.spare);
			[this.state, this.spare] = [this.spare, this.state];
			for (let pass = 0; j.strainLimit && pass < j.strainPasses; pass++) {
				S.xTex.value = this.state.textures[0]; S.vTex.value = this.state.textures[1];
				this.run(P.strain, this.spare);
				[this.state, this.spare] = [this.spare, this.state];
			}
		}
		this.current = { target: this.state, index: 0 };
	}

	makeReference() {
		const ref = new GpuImplicitReference();
		for (const key of ['substeps', 'strainLimit', 'maxStretch']) ref[key] = this[key];
		for (const key of ['iterations', 'tolerance', 'strainPasses']) ref.solver[key] = this.solver[key];
		Object.assign(ref.stiffness, this.stiffness);
		ref.forces = { gravity: this.forces.gravity.slice(), damping: this.forces.damping };
		Object.assign(ref.mouseSpring, this.mouseSpring);
		return ref;
	}
}
