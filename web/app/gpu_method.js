// Last modified: 16 December 2026
// gpu_method.js: cloth simulated in fragment shaders, after Simon Green,
// "Stupid OpenGL Shader Tricks", NVIDIA, Game Developers Conference 2003,
// which runs Thomas Jakobsen's position-based Verlet ("Advanced Character
// Physics", GDC 2001) on the GPU.
//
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
import { ClothMethod, GpuVerletReference } from './methods.js';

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

// ---------------------------------------------------------------- the method
export class GpuVerlet extends GpuVerletReference {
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
		const pass = (fragmentShader, uniforms) =>
			new THREE.ShaderMaterial({ glslVersion: THREE.GLSL3, vertexShader: QUAD_VERTEX, fragmentShader, uniforms, depthTest: false, depthWrite: false });
		const u = (value) => ({ value });
		this.passes = {
			integrate: pass(INTEGRATE, { xTex: u(null), prevTex: u(null), pinTex: u(null), gravity: u(new THREE.Vector3()),
				damping: u(0), h: u(0), dragTexel: u(new THREE.Vector2(-1, -1)), dragTarget: u(new THREE.Vector3()) }),
			constraints: pass(CONSTRAINTS, { xTex: u(null), pinTex: u(null), side: u(0), rest: u(new THREE.Vector3()),
				stiffness: u(new THREE.Vector3()), enabled: u(new THREE.Vector3()), relaxation: u(1), mouseStiffness: u(0),
				dragTexel: u(new THREE.Vector2(-1, -1)), dragTarget: u(new THREE.Vector3()), ellipsoidOn: u(true),
				ellipsoidTransform: u(new THREE.Matrix4()), ellipsoidInverse: u(new THREE.Matrix4()), radius: u(1) }),
			normals: pass(NORMALS, { xTex: u(null), side: u(0) }),
			copy: pass(COPY, { src: u(null) }),
		};
		this.group = new THREE.Group();
		const gl = renderer.getContext();
		this.timer = gl.getExtension('EXT_disjoint_timer_query_webgl2');
		if (!this.timer) this.gpu.time = 'not available here';
	}
	get name() { return 'GPU Verlet (GLSL)'; }
	get description() {
		return 'Position-based Verlet in GLSL fragment shaders (Green, "Stupid OpenGL Shader Tricks", GDC 2003; after Jakobsen, GDC 2001): ' +
			'float textures, one pass to integrate, one per constraint iteration.';
	}

	initSolver() {
		super.initSolver();			// the CPU solver's rest lengths, for the uniforms
		const sc = ClothMethod.scene, p = this.particles, side = sc.quads + 1;
		this.side = side;
		// three textures in turn: the previous, the current and the next positions
		for (const t of this.targets || []) t.dispose();
		const target = () => new THREE.WebGLRenderTarget(side, side, {
			type: THREE.FloatType, format: THREE.RGBAFormat, minFilter: THREE.NearestFilter, magFilter: THREE.NearestFilter,
			depthBuffer: false, generateMipmaps: false });
		this.targets = [target(), target(), target()];
		if (this.normalTarget) this.normalTarget.dispose();
		this.normalTarget = target();
		this.prev = this.targets[0]; this.cur = this.targets[1]; this.spare = this.targets[2];
		// the initial positions and the pinned particles (r = 1), as data textures
		const data = new Float32Array(4 * p.n), pins = new Float32Array(4 * p.n);
		for (let i = 0; i < p.n; i++) {
			data.set([p.x[i], p.y[i], p.z[i], 1], 4 * i);
			pins[4 * i] = p.invMass[i] === 0 ? 1 : 0;
		}
		const dataTexture = (array) => {
			const t = new THREE.DataTexture(array, side, side, THREE.RGBAFormat, THREE.FloatType);
			t.needsUpdate = true;
			return t;
		};
		if (this.pinTexture) this.pinTexture.dispose();
		this.pinTexture = dataTexture(pins);
		const start = dataTexture(data);
		this.passes.copy.uniforms.src.value = start;
		this.run(this.passes.copy, this.prev);
		this.run(this.passes.copy, this.cur);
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
		n.xTex.value = this.cur.texture;
		n.side.value = this.side;
		this.run(this.passes.normals, this.normalTarget);
	}

	step(dt) {
		this.syncSolver();
		const j = this.solver, sc = ClothMethod.scene, drag = this.dragState(), h = dt / this.substeps;
		const texel = drag.index === -1 ? [-1, -1] : [drag.index % this.side, Math.floor(drag.index / this.side)];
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
		C.ellipsoidOn.value = sc.ellipsoid;
		C.ellipsoidTransform.value.fromArray(this.ellipsoid.transform);
		C.ellipsoidInverse.value.fromArray(this.ellipsoid.inverse);
		C.radius.value = 1 + sc.margin;

		const query = this.beginTimer();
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
		// 3. the normals for drawing
		this.computeNormals();
		this.endTimer(query);
	}

	// ---------------------------------------------------------------- GPU time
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
		const p = this.particles, buffer = new Float32Array(4 * p.n);
		this.renderer.readRenderTargetPixels(this.cur, 0, 0, this.side, this.side, buffer);
		for (let i = 0; i < p.n; i++) { p.x[i] = buffer[4 * i]; p.y[i] = buffer[4 * i + 1]; p.z[i] = buffer[4 * i + 2]; }
	}
	// one particle's position
	position(i) {
		const b = new Float32Array(4);
		this.renderer.readRenderTargetPixels(this.cur, i % this.side, Math.floor(i / this.side), 1, 1, b);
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
			o.material.uniforms.xTex.value = this.cur.texture;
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
	// Runs 'steps' steps (no mouse) on the GPU and on the CPU (core.JacobiVerlet)
	// from the same start and returns the largest distance between them (m).
	// Restarts the simulation. In the browser's console: openclothApp.checkGpu()
	check(steps = 120) {
		const ref = new GpuVerletReference();
		ref.substeps = this.substeps;
		Object.assign(ref.neighbours, this.neighbours);
		for (const key of ['iterations', 'relaxation', 'damping', 'mouseStiffness'])
			ref.solver[key] = this.solver[key];
		ref.solver.stiffness = this.solver.stiffness.slice();
		ref.solver.gravity = this.solver.gravity.slice();
		this.init(); ref.init();
		this.drag = ref.drag = -1;
		for (let k = 0; k < steps; k++) { this.step(1 / 60); ref.step(1 / 60); }
		this.readBack();
		const p = this.particles, q = ref.particles;
		let worst = 0;
		for (let i = 0; i < p.n; i++) worst = Math.max(worst, Math.hypot(p.x[i] - q.x[i], p.y[i] - q.y[i], p.z[i] - q.z[i]));
		return { steps, particles: p.n, maxDifference: worst };
	}
}
