// Last modified: 2 January 2027
// gpu_method.js: cloth simulated in fragment shaders, two methods on the
// same plumbing (gpuMethod below: the textures, drawing, picking, the timer):
//  - GpuPbd, "GPU PBD (GLSL)": after Simon Green, "Stupid OpenGL Shader
//    Tricks", NVIDIA, Game Developers Conference 2003, which runs Thomas
//    Jakobsen's position-based Verlet ("Advanced Character Physics", GDC 2001)
//    on the GPU. CPU version: core.JacobiVerlet.
//  - GpuExplicitEuler, GpuSemiImplicitEuler, GpuMidpoint, GpuRK4, "GPU
//    Explicit Euler (GLSL)", "GPU Semi-implicit Euler (GLSL)", "GPU Midpoint
//    (GLSL)" and "GPU RK4 (GLSL)" (#77): the mass-spring cloth with explicit
//    or semi-implicit Euler, one pass a substep, or midpoint or RK4, one pass
//    a stage. CPU version: core.GridExplicitEuler.
//  - GpuImex, "GPU IMEX (GLSL)" (#77): implicit-explicit (Desbrun, Schröder
//    and Barr, GI 1999), the filter by conjugate gradients. CPU version:
//    core.GridImex. At the end.
//  - GpuXpbd, "GPU XPBD (GLSL)" (#78): extended position based dynamics
//    (Macklin, Mueller and Chentanez, MIG 2016) on the grid's springs, the
//    springs in 12 groups that share no particle (or Jacobi). CPU version:
//    core.GridXpbd. At the end.
//  - GpuSbd, "GPU SBD (GLSL)" (#78): strain based dynamics (Mueller et
//    al. 2014) on the grid's triangles, 8 groups of triangles and 6 of
//    bending triples that share no particle (or Jacobi). CPU version:
//    core.GridSbd. At the end.
//  - GpuPd, "GPU PD (GLSL)" (#80): projective dynamics (Bouaziz et al.
//    2014), each iteration the local projections and one Jacobi sweep of the
//    global step in one pass, with Chebyshev acceleration (Wang 2015). CPU
//    version: core.GridPd. At the end.
//  - GpuVbd, "GPU VBD (GLSL)" (#79): vertex block descent (Chen et al.
//    2024), the particles in five colours, one pass a colour. CPU version:
//    core.GridVbd. At the end.
//  - GpuImplicit, "GPU Implicit Euler (GLSL)": implicit Euler for the
//    springs with the GPU conjugate gradients of Rodriguez-Navarro and Susin,
//    "Non structured meshes for Cloth GPU simulation using FEM", VRIPHYS 2006.
//    CPU version: core.GridImplicitEuler. At the end.
//  - GpuMassSpring, "GPU Mass Spring Verlet (GLSL)": mass-spring forces and
//    position Verlet, after the 0.1 demo OpenCloth_Verlet_GLSL(GPGPU). CPU
//    version: core.GridSpringVerlet. Below.
// The C++ app and demos run the same: the passes' fragment shaders are the
// files of shaders/ in the repository, written once for both and turned into
// gpu_shaders.js here (and demos/common/gpu_shaders.h there) by
// tools/embed_shaders.py. This file keeps only what is three.js's own: the
// full-screen quad and the cloth's drawing.
//
// GPU PBD:
// The particles live in float textures, one texel per particle, (quads + 1)^2
// texels. Every pass draws one full-screen quad whose fragment shader computes
// a texel of the result into another texture (ping-pong):
//   1. integrate: Verlet, x' = x + damping (x - x_prev) + g h^2
//   2. constraints, 'iterations' passes: each particle moves towards the rest
//      lengths of its structural, shear and bending neighbours (Jacobi: from
//      the positions of the last pass), and the mouse; then the obstacles
//      push it out (gpu_obstacles.js), w adding up the pushes; in a contact
//      scene a friction pass after them
//   3. normals, from the neighbours' positions (central differences)
//   4. drawing: the mesh's vertex shader reads its position and normal from
//      the textures, so the positions never go back to the CPU (the paper's
//      "render to vertex array" needed an NVIDIA extension in 2003)
// The positions are read back only to pick a particle with the mouse, and to
// draw the mouse spring while dragging. core.JacobiVerlet computes the same on
// the CPU (core.js); check(steps) compares the two.
import { gpuProfile, shaderName } from './profile.js';
import * as THREE from 'three';
import { ClothMethod, GpuVerletReference, GpuSpringReference, GpuImplicitReference, GpuExplicitReference, GpuSemiImplicitReference, GpuMidpointReference,
	GpuRK4Reference, GpuImexReference, GpuXpbdReference, GpuSbdReference, GpuPdReference, GpuVbdReference, GpuMeshlessFemReference, GpuMeshlessClothReference } from './methods.js';
import * as S from './gpu_shaders.js';
import { GRID_SPRING_DIRECTIONS, GridPd, gridTriangleRests, lameFromYoung } from './core.js';
// index lists' items a texel row (shaders/common/lists.glsl's kItemsWidth)
const ITEMS_WIDTH = 256;
import { obstacleUniforms, setObstacles, funnelField } from './gpu_obstacles.js';
import { OGC_EDGE_SLACK, OGC_STANDOFF, OGC_EXPLICIT_CAP, OGC_EXPLICIT_DAMPING } from './collision.js';

// the uniforms of shaders/collision/hash.glsl and of the box hash (box_hash.glsl, boxes.glsl)
const hashUniforms = () => ({ hash_cell: { value: 1 }, hash_size: { value: 1 }, hash_pairs: { value: null }, hash_starts: { value: null }, hash_x: { value: null },
	box_a: { value: null }, box_b: { value: null }, box_margin: { value: 0 },
	bvh_pairs: { value: null }, bvh_nodes: { value: null }, bvh_table: { value: null }, bvh_boxes: { value: null }, bvh_count: { value: 1 } });
// the self-collision's passes made for the linear BVH (#40): collision/bvh.glsl in self_contacts.glsl
const BVH = '#define BVH\n';
// the GPU self-collision's broad phase (ClothMethod.collision.gpuBroadPhase): the linear BVH, or the box hash
const useBvh = () => ClothMethod.collision.gpuBroadPhase === 1;
// the contact model (ClothMethod.collision.ogc): Offset Geometric Contact's
// sets (#96; OGC defined in self_contacts.glsl, collision/ogc.glsl), or the
// proximity tests; and the variant key of the passes: +1 the BVH, +2 OGC
const OGC = '#define OGC\n';
const variantKey = () => (useBvh() ? 1 : 0) + (ClothMethod.collision.ogc ? 2 : 0);
const contactModelUI = (folder, energy = false) => {		// energy: VBD's and AVBD's in-solver contacts (XPBD's constraints have no setting)
	folder.add(ClothMethod.collision, 'ogc').name('contact model: OGC (#96)');
	if (energy) folder.add(ClothMethod.collision, 'ogcStiffness', 100, 1e6, 100).name('contact energy k (N/m)');		// VBD, AVBD: OGC's energy in the solve
	folder.add(ClothMethod.collision, 'showOgcContacts').name("show OGC's contacts");		// OGC's views (ClothMethod.ogcViews)
	folder.add(ClothMethod.collision, 'showOgcBounds').name('show the bounds');
};
// the setting in a GPU method's panel
const broadPhaseUI = (folder) => folder.add(ClothMethod.collision, 'gpuBroadPhase', { 'box hash': 0, 'linear BVH (Karras 2012)': 1 }).name('broad phase');
// the displacement bounds (#95) and CCD (#92) in both modes' settings: CCD
// and its resolve passes (the CPU methods' settings) act with the bounds off
// and the proximity tests
const boundsUI = (folder) => {
	const c = ClothMethod.collision;
	folder.add(c, 'gpuBounds').name('displacement bounds (OGC, #95)');
	folder.add(c, 'ccd').name('CCD with the bounds off (#92)');
	folder.add(c, 'passes', 1, 20, 1).name('CCD passes');
	folder.add(c, 'impactZones').name('impact zones (#93)');
	folder.add(c, 'untangle').name('untangle (#94)');
};
// shaders/collision/self_contacts.glsl's contact lists here: a pass draws 4
// outputs (WebGL2 promises 4), each particle's number of contacts then up
// to 15 codes, and the second search (SECOND_LIST, #91) the next 16; both
// copied into the 8 layers of a texture array (makeLists; the desktop's 16
// layers, 63 codes)
const LIST_TEXTURES = '#define LIST_LAYERS 4\n';
const SECOND_LIST = '#define SECOND_LIST\n';
// those of shaders/collision/self_contacts.glsl's passes
const selfUniforms = () => ({ ...hashUniforms(), x_tex: { value: null }, pin_tex: { value: null }, gather_tex: { value: null }, start_tex: { value: null },
	thickness: { value: 0.01 }, reach: { value: 0.01 }, evaluate_now: { value: 0 }, now_tex: { value: null }, from_tex: { value: null }, grid: { value: [1, 1] },
	lists: { value: null }, ogc_edge_slack: { value: 0 } });

// ---------------------------------------------------------------- the shaders: drawing (GLSL ES 3.0)
// three.js adds the version line and its uniforms (projectionMatrix, ...);
// each fragment shader declares its output, fragColor.
const QUAD_VERTEX = /* glsl */ `
void main() { gl_Position = vec4(position.xy, 0.0, 1.0); }`;

// 4. drawing: positions and normals from the textures
const MESH_VERTEX = /* glsl */ `
uniform highp sampler2D x_tex, normal_tex;
uniform float pointSize;
uniform int rows;				// a layer's (contact scene 5's three layers one above the other)
attribute vec2 texel;
varying vec3 vNormal;
flat varying int vLayer;
void main() {
	ivec2 c = ivec2(texel);
	vNormal = texelFetch(normal_tex, c, 0).xyz;
	vLayer = c.y / rows;
	gl_Position = projectionMatrix * viewMatrix * vec4(texelFetch(x_tex, c, 0).xyz, 1.0);
	gl_PointSize = pointSize;
}`;
// lit from above and in front, both sides (a cloth has no inside)
const LIT = /* glsl */ `
layout(location = 0) out highp vec4 fragColor;
uniform vec3 color;
uniform int layers;
varying vec3 vNormal;
flat varying int vLayer;
// several layers each their own colour, as the CPU methods' (main.js), so that one through another shows
const vec3 kShades[3] = vec3[3](vec3(0.86, 0.32, 0.3), vec3(0.3, 0.55, 0.86), vec3(0.93, 0.72, 0.25));
void main() {
	float diffuse = abs(dot(normalize(vNormal), normalize(vec3(0.3, 1.0, 0.6))));
	vec3 base = layers > 1 ? kShades[vLayer % 3] : color;
	fragColor = vec4(base * (0.35 + 0.65 * diffuse), 1.0);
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
		this.materials = [];		// every pass's, for precompile()
		this.group = new THREE.Group();
		const gl = renderer.getContext();
		this.timer = gl.getExtension('EXT_disjoint_timer_query_webgl2');
		if (!this.timer) this.gpu.time = 'not available here';
	}
	// a pass: the full-screen quad with a fragment shader
	// (its fragment shader is one of shaders/, through gpu_shaders.js; three.js
	// puts the version and the precision of floats and ints first, this the
	// samplers')
	// A pass that includes collision/obstacles.glsl gets its uniforms too.
	pass(fragmentShader, uniforms) {
		if (fragmentShader.includes('vec3 push_out(') || fragmentShader.includes('bool held_at(')) uniforms = { held_tex: { value: null }, ...uniforms, ...obstacleUniforms() };
		fragmentShader = 'precision highp sampler2D;\nprecision highp sampler3D;\n' + fragmentShader;
		const material = new THREE.ShaderMaterial({ glslVersion: THREE.GLSL3, vertexShader: QUAD_VERTEX, fragmentShader, uniforms, depthTest: false, depthWrite: false });
		material.name = shaderName(fragmentShader);		// the Statistics panel's row (profile.js)
		this.materials.push(material);
		return material;
	}
	// every pass's shader (and the cloth's drawing) compiled, without waiting
	// for them where the browser compiles on threads of its own
	// (KHR_parallel_shader_compile): a promise, made once. three.js compiles a
	// shader at its first draw otherwise, so a method's first steps waited for
	// all its passes. The passes are compiled as they are drawn, into a float
	// render target (three.js's programs depend on it).
	precompile() {
		if (!this.compiling) {
			const scene = new THREE.Scene(), target = this.target(1, 1, 1), was = this.renderer.getRenderTarget();
			for (const m of this.materials) {
				const mesh = new THREE.Mesh(this.quad.geometry, m);
				mesh.frustumCulled = false;
				scene.add(mesh);
			}
			this.renderer.setRenderTarget(target);
			const passes = this.renderer.compileAsync(scene, this.quadCamera);
			this.renderer.setRenderTarget(was);
			const drawing = this.renderer.compileAsync(this.group, this.quadCamera);
			this.compiling = Promise.all([passes, drawing]).finally(() => target.dispose()).then(() => { this.compiled = true; });
		}
		return this.compiling;
	}
	// a float render target, the cloth's width x height (count: its textures)
	target(count = 1, w = this.width, h = this.height) {
		return new THREE.WebGLRenderTarget(w, h, {
			type: THREE.FloatType, format: THREE.RGBAFormat, minFilter: THREE.NearestFilter, magFilter: THREE.NearestFilter,
			depthBuffer: false, generateMipmaps: false, count });
	}
	positionTexture() { return this.current.target.textures[this.current.index]; }
	// sums over the cloth's textures down to one texel, for the methods with a
	// linear system or a global quantity (GPU Implicit Euler, GPU IMEX;
	// shaders/linear_algebra/, demos/common/gpu_reduce.h in C++). makeReduction()
	// in createState() makes the levels (each half the last's width and
	// height, down to 1 x 1) and returns their targets; reduceTo() sums.
	makeReduction() {
		const u = (value) => ({ value });
		if (!this.reducePasses) this.reducePasses = {
			reduceFirst: this.pass(S.LINEAR_ALGEBRA_REDUCE_FIRST, { r_tex: u(null), p_tex: u(null), u_tex: u(null), size: u([1, 1]), mode: u(0) }),
			reduce: this.pass(S.LINEAR_ALGEBRA_REDUCE, { src: u(null), size: u([1, 1]) }),
			reduceRows: this.pass(S.LINEAR_ALGEBRA_REDUCE_ROWS, { r_tex: u(null), p_tex: u(null), u_tex: u(null), size: u([1, 1]), mode: u(0) }),
			sumRows: this.pass(S.LINEAR_ALGEBRA_SUM_ROWS, { src: u(null), rows: u(1) }),
		};
		this.levels = []; this.sizes = [];
		for (let w = this.width, h = this.height; w > 1 || h > 1;) {
			w = Math.ceil(w / 2);
			h = Math.ceil(h / 2);
			this.sizes.push([w, h]);
			this.levels.push(this.target(1, w, h));
		}
		this.rowSums = this.target(1, 1, this.height);
		return [...this.levels, this.rowSums];
	}
	reductionResult() { return this.levels[this.levels.length - 1].texture; }
	// mode 0: the dot products (r.r, p.u, r.u, u.u); 1: (r.r, b.b, 0, 0) with b
	// as p; 2: the sum of r's texels. Down to one texel, the last level into
	// 'last' if given: in two passes (the rows, then their sums) up to 16384
	// particles, in log2 passes of 2 x 2 texels for larger cloths
	reduceTo(mode, r, p, u, last) {
		const P = this.reducePasses;
		p = p || r;
		if (this.width * this.height <= 16384) {
			const W = P.reduceRows.uniforms, X = P.sumRows.uniforms;
			W.r_tex.value = r; W.p_tex.value = p; W.u_tex.value = u || p; W.size.value = [this.width, this.height]; W.mode.value = mode;
			this.run(P.reduceRows, this.rowSums);
			X.src.value = this.rowSums.texture; X.rows.value = this.height;
			this.run(P.sumRows, last || this.levels[this.levels.length - 1]);
			return;
		}
		const F = P.reduceFirst.uniforms, R = P.reduce.uniforms, n = this.levels.length;
		F.r_tex.value = r; F.p_tex.value = p; F.u_tex.value = u || p; F.size.value = [this.width, this.height]; F.mode.value = mode;
		this.run(P.reduceFirst, n === 1 && last ? last : this.levels[0]);
		for (let k = 1; k < n; k++) {
			R.src.value = this.levels[k - 1].texture;
			R.size.value = this.sizes[k - 1];
			this.run(P.reduce, k === n - 1 && last ? last : this.levels[k]);
		}
	}
	// the self-collision's box hash (#76; gpu_blocks.h BoxHash): makeBoxHash()
	// in createState() makes its targets (the pairs twice, for the sort, 48 a
	// particle; each key's first) and returns them; buildBoxHash() enters the
	// boxes of the positions in textures a and b (b may be a) grown by
	// 'margin' into cells of side 'cell', and returns the hash's uniforms
	// (collision/box_hash.glsl, boxes.glsl) and its passes
	makeBoxHash() {
		const u = (value) => ({ value });
		if (!this.boxPasses) this.boxPasses = {
			keys: this.pass(S.COLLISION_BOX_KEYS, { ...hashUniforms(), grid: u([1, 1]), particles: u(0), pairs_w: u(1) }),
			bitonic: this.pass(S.BLOCKS_BITONIC, { pairs: u(null), k: u(0), j: u(0) }),
			lowerBound: this.pass(S.BLOCKS_LOWER_BOUND, { sorted: u(null), count: u(0), table_w: u(1) }),
		};
		const sideFor = (n) => { let k = 1; while (k * k < n) k <<= 1; return k; };
		const side = sideFor(48 * this.width * this.height), table = sideFor(3 * side * side + 1);
		this.boxPairs = [this.target(1, side, side), this.target(1, side, side)];
		this.boxStarts = this.target(1, table, table);
		return [...this.boxPairs, this.boxStarts];
	}
	buildBoxHash(a, b, margin, cell) {
		const P = this.boxPasses, side = this.boxPairs[0].width, slots = side * side;
		Object.assign(P.keys.uniforms, { box_a: { value: a }, box_b: { value: b }, box_margin: { value: margin }, grid: { value: [this.width, this.rows] },
			particles: { value: this.width * this.height }, pairs_w: { value: side }, hash_cell: { value: cell }, hash_size: { value: slots } });
		this.run(P.keys, this.boxPairs[0]);
		const passes = 2 + this.sortPairs(this.boxPairs);
		Object.assign(P.lowerBound.uniforms, { sorted: { value: this.boxPairs[0].texture }, count: { value: slots }, table_w: { value: this.boxStarts.width } });
		this.run(P.lowerBound, this.boxStarts);
		return { uniforms: { hash_pairs: { value: this.boxPairs[0].texture }, hash_starts: { value: this.boxStarts.texture }, box_a: { value: a }, box_b: { value: b },
			box_margin: { value: margin }, hash_cell: { value: cell }, hash_size: { value: slots }, grid: { value: [this.width, this.rows] } }, passes };
	}

	// sorts the (key, value) pairs of targets[0] (a power of two texels) by
	// key, then value, by the bitonic sort, ping-ponging with targets[1]
	// (the sorted ones end in targets[0]); returns the passes
	sortPairs(targets) {
		const P = this.boxPasses, B = P.bitonic.uniforms, n = targets[0].width * targets[0].height;
		let passes = 0;
		for (let k = 2; k <= n; k <<= 1)
			for (let j = k >> 1; j > 0; j >>= 1) {
				B.pairs.value = targets[0].texture; B.k.value = k; B.j.value = j;
				this.run(P.bitonic, targets[1]);
				targets.reverse();
				passes++;
			}
		return passes;
	}
	// the self-collision's linear BVH (#40; gpu_blocks.h BoxBvh), made the
	// first time it is chosen (after makeBoxHash, whose sort it shares):
	// buildBoxBvh() builds it over the boxes of the positions in a and b
	// grown by 'margin', the codes in cells of 'quantum'; refitBoxBvh() gives
	// the same tree the boxes of new positions; both return its uniforms
	// (collision/bvh.glsl, boxes.glsl) and passes. makeBoxBvh() returns a
	// tree's targets: this.bvh the broad phase's, VelocitySelf another for
	// the bounds (both take the tree T, this.bvh unless given)
	makeBoxBvh() {
		const u = (value) => ({ value });
		const boxes = () => ({ box_a: u(null), box_b: u(null), box_margin: u(0), grid: u([1, 1]), bvh_pairs: u(null), bvh_nodes: u(null),
			bvh_table: u(null), bvh_boxes: u(null), bvh_count: u(1), out_w: u(1) });
		if (!this.bvhPasses) this.bvhPasses = {
			keys: this.pass(S.COLLISION_BVH_KEYS, { ...boxes(), particles: u(0), pairs_w: u(1), bvh_quantum: u(1) }),
			nodes: this.pass(S.COLLISION_BVH_NODES, boxes()),
			table: this.pass(S.COLLISION_BVH_TABLE, { ...boxes(), level: u(0) }),
			boxes: this.pass(S.COLLISION_BVH_BOXES, boxes()),
		};
		const sideFor = (n) => { let k = 1; while (k * k < n) k <<= 1; return k; };
		const leaves = 6 * this.width * this.height;
		let levels = 1;
		while ((1 << levels) <= leaves) levels++;
		const side = sideFor(leaves), boxSide = sideFor(2 * leaves), tableSide = sideFor(2 * leaves * levels);
		const T = { leaves, levels, pairs: [this.target(1, side, side), this.target(1, side, side)], nodes: this.target(1, side, side),
			boxes: this.target(1, boxSide, boxSide), table: [this.target(1, tableSide, tableSide), this.target(1, tableSide, tableSide)], final: 0 };
		this.targets.push(...T.pairs, T.nodes, T.boxes, ...T.table);
		return T;
	}
	buildBoxBvh(a, b, margin, quantum, T = this.bvh || (this.bvh = this.makeBoxBvh())) {
		const P = this.bvhPasses, grid = [this.width, this.rows];
		Object.assign(P.keys.uniforms, { box_a: { value: a }, box_b: { value: b }, box_margin: { value: margin }, grid: { value: grid },
			particles: { value: this.width * this.height }, pairs_w: { value: T.pairs[0].width }, bvh_quantum: { value: quantum } });
		this.run(P.keys, T.pairs[0]);
		const sorted = this.sortPairs(T.pairs);
		Object.assign(P.nodes.uniforms, { bvh_pairs: { value: T.pairs[0].texture }, bvh_count: { value: T.leaves }, out_w: { value: T.nodes.width } });
		this.run(P.nodes, T.nodes);
		const refit = this.refitBoxBvh(a, b, margin, T);
		return { uniforms: refit.uniforms, passes: 2 + sorted + refit.passes };
	}
	refitBoxBvh(a, b, margin, T = this.bvh) {
		const P = this.bvhPasses, grid = [this.width, this.rows];
		for (let k = 0; k < T.levels; k++) {
			Object.assign(P.table.uniforms, { box_a: { value: a }, box_b: { value: b }, box_margin: { value: margin }, grid: { value: grid },
				bvh_pairs: { value: T.pairs[0].texture }, bvh_table: { value: T.table[(k + 1) % 2].texture }, bvh_count: { value: T.leaves },
				level: { value: k }, out_w: { value: T.table[0].width } });
			this.run(P.table, T.table[k % 2]);
		}
		T.final = (T.levels - 1) % 2;
		Object.assign(P.boxes.uniforms, { bvh_nodes: { value: T.nodes.texture }, bvh_table: { value: T.table[T.final].texture },
			bvh_count: { value: T.leaves }, out_w: { value: T.boxes.width } });
		this.run(P.boxes, T.boxes);
		return { uniforms: { bvh_pairs: { value: T.pairs[0].texture }, bvh_nodes: { value: T.nodes.texture }, bvh_table: { value: T.table[T.final].texture },
			bvh_boxes: { value: T.boxes.texture }, bvh_count: { value: T.leaves }, box_a: { value: a }, box_b: { value: b }, box_margin: { value: margin },
			grid: { value: grid } }, passes: T.levels + 1 };
	}
	// the self-collision's contact lists (#91; gpu_self_collision.h's lists,
	// SearchMore): the search's 4 outputs and the second search's, each drawn
	// into a target of 4 textures, then copied into the layers of one texture
	// array, which the passes after read (three.js draws into no array's
	// layers at once)
	makeLists() {
		const w = this.width, h = this.height;
		const array = new THREE.DataArrayTexture(new Float32Array(4 * w * h * 8), w, h, 8);
		Object.assign(array, { type: THREE.FloatType, format: THREE.RGBAFormat, minFilter: THREE.NearestFilter, magFilter: THREE.NearestFilter,
			generateMipmaps: false, needsUpdate: true });
		return { first: this.target(4), more: this.target(4), array };
	}
	// the search 'search' into L's first layers, then the second search
	// 'more' (its uniforms as the search's) into the next
	searchLists(L, search, more) {
		this.run(search, L.first);
		this.copyLayers(L.first, L.array, 0);
		Object.assign(more.uniforms, search.uniforms, { lists: { value: L.array } });
		this.run(more, L.more);
		this.copyLayers(L.more, L.array, 4);
	}
	// the textures of render target 'target' into the layers of 'array' from
	// 'layer' on, by blitting (WebGL2 itself; three.js's state reset after)
	copyLayers(target, array, layer) {
		const r = this.renderer, gl = r.getContext(), w = target.width, h = target.height;
		if (!r.properties.get(array).__webglTexture) r.initTexture(array);
		if (!this.copyFramebuffer) this.copyFramebuffer = gl.createFramebuffer();
		gl.bindFramebuffer(gl.READ_FRAMEBUFFER, r.properties.get(target).__webglFramebuffer);
		gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER, this.copyFramebuffer);
		const texture = r.properties.get(array).__webglTexture;
		for (let k = 0; k < target.textures.length; k++) {
			gl.readBuffer(gl.COLOR_ATTACHMENT0 + k);
			gl.framebufferTextureLayer(gl.DRAW_FRAMEBUFFER, gl.COLOR_ATTACHMENT0, texture, 0, layer + k);
			gl.drawBuffers([gl.COLOR_ATTACHMENT0]);
			gl.blitFramebuffer(0, 0, w, h, 0, 0, w, h, gl.COLOR_BUFFER_BIT, gl.NEAREST);
		}
		gl.readBuffer(gl.COLOR_ATTACHMENT0);
		gl.bindFramebuffer(gl.READ_FRAMEBUFFER, null);
		gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER, null);
		r.resetState();
	}
	// the self-collision's broad phase of the boxes from the positions in a to
	// those in b, grown by 'margin': the box hash (cells 'cell' wide), or the
	// linear BVH (codes in cells of 'quantum'), built at the frame's first
	// (refit false) and refitted after
	buildBroadPhase(a, b, margin, cell, quantum, refit) {
		if (!useBvh()) return this.buildBoxHash(a, b, margin, cell);
		return refit && this.bvh ? this.refitBoxBvh(a, b, margin) : this.buildBoxBvh(a, b, margin, quantum);
	}

	// the current positions into this.particles (for the springs' rates, followRates)
	readPositions() {
		if (!this.current) return;
		const x = this.readTarget(this.current.target, this.current.index), p = this.particles;
		for (let i = 0; i < p.n; i++) { p.x[i] = x[4 * i]; p.y[i] = x[4 * i + 1]; p.z[i] = x[4 * i + 2]; }
	}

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
		const w = this.width, h = this.height, pins = this.pinTexture, held = this.heldTexture;
		return [
			this.shownTexture('positions', this.current.target, this.current.index, 3, 'xyz (m) of particle j * columns + i at texel (i, j); w: the pushes out of the obstacles (GPU PBD)'),
			...this.solverTextures(),
			this.shownTexture('normals', this.normalTarget, 0, 3, 'unit, for drawing'),
			{ name: 'pins and masses', w, h, channels: 2, note: 'r: 1 pinned; g: mass (kg)', read: () => Float32Array.from(pins.image.data) },
			{ name: 'held', w, h, channels: 4, note: 'a held particle\'s start (w 1): the twisted ribbon\'s ends', read: () => Float32Array.from(held.image.data) },
		];
	}
	solverTextures() { return []; }

	initSolver() {
		super.initSolver();			// the CPU solver's rest lengths, for the uniforms
		const p = this.particles;
		// the textures: 'width' particles a row (the grid's columns), 'height'
		// rows; each layer 'rows' of them (contact scene 5's three cloths one
		// above the other; the ribbon a rectangle)
		// A body that is not a grid (#81: bodyColumns, the soft body's
		// particles) fills its texels row by row, the last row padded with
		// pinned texels of mass 0, its normals from its surface triangles
		const s = this.inContactScene() ? this.contactScene : null;
		this.width = this.bodyColumns || (s ? s.columns : ClothMethod.scene.quads + 1);
		this.height = Math.ceil(p.n / this.width);
		this.rows = this.bodyColumns ? this.height : s ? s.rows : ClothMethod.scene.quads + 1;
		for (const t of this.targets || []) t.dispose();
		this.targets = [];
		this.bvh = null;		// its targets were among them
		if (this.normalTarget) this.normalTarget.dispose();
		this.normalTarget = this.target();
		// the initial positions; the pinned particles (r = 1) and the masses (g), as data textures
		const texels = this.width * this.height;
		const data = new Float32Array(4 * texels), pins = new Float32Array(4 * texels), held = new Float32Array(4 * texels);
		for (let i = p.n; i < texels; i++) pins[4 * i] = 1;		// the padding: pinned, mass 0
		if (this.bodyColumns) {		// each particle's surface triangles (the next and the previous corner), for its normals
			const lists = Array.from({ length: p.n }, () => []), t3 = this.cloth.triangles;
			for (let t = 0; t + 2 < t3.length; t += 3)
				for (let k = 0; k < 3; k++) lists[t3[t + k]].push([t3[t + (k + 1) % 3], t3[t + (k + 2) % 3], 0, 0]);
			for (const t of Object.values(this.surfaceLists || {})) t.dispose();
			this.surfaceLists = this.indexLists(lists);
			if (!this.meshNormals) this.meshNormals = this.pass(S.COMMON_MESH_NORMALS, { x_tex: { value: null }, heads_tex: { value: null },
				items_tex: { value: null }, grid: { value: [1, 1] } });
		}
		for (let i = 0; i < p.n; i++) {
			data.set([p.x[i], p.y[i], p.z[i], 1], 4 * i);
			pins[4 * i] = p.invMass[i] === 0 ? 1 : 0;
			pins[4 * i + 1] = p.mass[i];
		}
		// the held particles' starts (w 1), moved by collision/held.glsl
		if (s) s.held.forEach((i, k) => held.set([...s.heldStart[k], 1], 4 * i));
		const dataTexture = (array) => {
			const t = new THREE.DataTexture(array, this.width, this.height, THREE.RGBAFormat, THREE.FloatType);
			t.needsUpdate = true;
			return t;
		};
		if (this.pinTexture) this.pinTexture.dispose();
		this.pinTexture = dataTexture(pins);
		if (this.heldTexture) this.heldTexture.dispose();
		this.heldTexture = dataTexture(held);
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
		const timed = gpuProfile.begin(r.getContext());		// its GPU time, while the Statistics panel's table is open
		r.render(this.quadScene, this.quadCamera);
		if (timed) gpuProfile.end(material.name || 'pass');
		r.setRenderTarget(before);
	}

	// index lists (#81, shaders/common/lists.glsl): one list per particle of
	// 4-number items ([index, a, b, c]); heads at each particle's texel (first
	// item, count), items one after another, item k at (k % 256, k / 256):
	// two data textures (demos/common/gpu_cloth.h's IndexLists); the heads
	// w x h (the particles' texture's unless given)
	indexLists(lists, w = this.width, h = this.height) {
		const heads = new Float32Array(4 * w * h), items = [];
		lists.forEach((list, i) => {
			if (i >= w * h) return;
			heads[4 * i] = items.length / 4;
			heads[4 * i + 1] = list.length;
			for (const it of list) items.push(it[0], it[1], it[2], it[3]);
		});
		const rows = Math.max(1, Math.ceil(items.length / 4 / ITEMS_WIDTH)), data = new Float32Array(4 * ITEMS_WIDTH * rows);
		data.set(items);
		const texture = (array, tw, th) => {
			const t = new THREE.DataTexture(array, tw, th, THREE.RGBAFormat, THREE.FloatType);
			t.needsUpdate = true;
			return t;
		};
		return { heads: texture(heads, w, h), items: texture(data, ITEMS_WIDTH, rows) };
	}

	computeNormals() {
		if (this.bodyColumns) {		// a body: from its surface triangles (common/mesh_normals.frag)
			const m = this.meshNormals.uniforms;
			m.x_tex.value = this.positionTexture();
			m.heads_tex.value = this.surfaceLists.heads;
			m.items_tex.value = this.surfaceLists.items;
			m.grid.value = [this.width, this.height];
			this.run(this.meshNormals, this.normalTarget);
			return;
		}
		const n = this.passes.normals.uniforms;
		n.x_tex.value = this.positionTexture();
		n.grid.value = [this.width, this.rows];
		this.run(this.passes.normals, this.normalTarget);
	}

	step(dt) {
		if (this.inContactScene()) { this.sceneTime = this.nextTime; this.nextTime += dt; }
		this.followRates?.();		// the springs' rates at the positions read back every few steps
		this.syncSolver();
		const query = this.beginTimer();
		checkTangled(this, dt / Math.max(1, this.substeps || 1));		// (#94: untangled instead of collided while tangled)
		this.gpuStep(dt);
		this.computeNormals();
		this.endTimer(query);
	}
	// the dragged particle's texel, or (-1, -1)
	dragTexel(drag) { return drag.index === -1 ? [-1, -1] : [drag.index % this.width, Math.floor(drag.index / this.width)]; }
	// every contact scene (#76: the ribbon's rectangle, its held ends, the
	// layers' three grids); without self-collision yet the cloth can pass
	// through itself
	canRunContactScenes() { return true; }
	// what the GPU collides with (gpu_obstacles.js): in the 0.1 scene the ground
	// and the ellipsoid (radius 0: none), with 'friction' (the 0.1 demos'
	// model); in a contact scene the ground, the spinning sphere or the funnel
	// (a distance field), kept 'offset' off, with Coulomb's friction (the
	// sphere's surface moving at the middle of the step)
	sceneObstacles(dt, friction = 0) {
		const sc = ClothMethod.scene;
		if (!this.inContactScene())
			return { ground: true, ellipsoid: sc.ellipsoid ? this.ellipsoid : null, radius: 1 + sc.margin, friction };
		const s = this.contactScene;
		return {
			ground: true, groundY: 0, offset: s.offset, coulomb: true, friction: s.friction, groundFriction: s.groundFriction,
			sphere: s.sphere ? { centre: s.centre, radius: s.radius, spin: s.sphereSpin(this.sceneTime + dt / 2) } : null,
			field: s.funnel ? funnelField(s) : null,
			held: { axisPoint: s.axisPoint, axis: s.axis, twist: s.twist, squeeze: s.squeeze }, time: this.sceneTime,
		};
	}

	largestStretch() { return -1; }		// the particles are on the GPU: no stretch measured (#60)

	// ---------------------------------------------------------------- GPU time
	// the GPU time of the last measured step (ms), 0 until one is measured, -1
	// where the browser has no timer (then the app times step() on the CPU)
	gpuStepMs() {
		if (!this.timer) return -1;
		if (gpuProfile.on(this.renderer.getContext()) && gpuProfile.stepMs > 0) return gpuProfile.stepMs;		// the passes' sum meanwhile
		const t = Number(this.gpu.time);
		return Number.isFinite(t) ? t : 0;
	}
	// a timer query around a step, now and then; read a few frames later
	beginTimer() {
		if (!this.timer || this.pendingQuery || gpuProfile.on(this.renderer.getContext())) return null;		// not while the passes are timed: queries cannot nest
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
		const p = this.particles, buffer = new Float32Array(4 * this.width * this.height), c = this.current;
		this.renderer.readRenderTargetPixels(c.target, 0, 0, this.width, this.height, buffer, undefined, c.index);
		for (let i = 0; i < p.n; i++) { p.x[i] = buffer[4 * i]; p.y[i] = buffer[4 * i + 1]; p.z[i] = buffer[4 * i + 2]; }
	}
	// one particle's position
	position(i) {
		const b = new Float32Array(4), c = this.current;
		this.renderer.readRenderTargetPixels(c.target, i % this.width, Math.floor(i / this.width), 1, 1, b, undefined, c.index);
		return [b[0], b[1], b[2]];
	}

	onMouse(type, origin, dir) {
		if (type === 'press') this.readBack();		// pick from the current positions
		return super.onMouse(type, origin, dir);
	}

	// ---------------------------------------------------------------- drawing
	buildMesh() {
		this.group.clear();
		const cloth = this.cloth, w = this.width, n = this.width * this.height, texels = new Float32Array(2 * n);
		for (let i = 0; i < n; i++) { texels[2 * i] = i % w; texels[2 * i + 1] = Math.floor(i / w); }
		const geometry = (index) => {
			const g = new THREE.BufferGeometry();
			// the vertex shader needs a position attribute only for three.js; the
			// positions come from the texture
			g.setAttribute('position', new THREE.BufferAttribute(new Float32Array(3 * n), 3));
			g.setAttribute('texel', new THREE.BufferAttribute(texels, 2));
			if (index) g.setIndex(new THREE.BufferAttribute(index, 1));
			return g;
		};
		const material = (fragmentShader, color, extra = {}) => new THREE.ShaderMaterial({
			glslVersion: THREE.GLSL3, vertexShader: MESH_VERTEX, fragmentShader, side: THREE.DoubleSide,
			// the colour as sRGB, written out as it is (no colour management in these shaders)
			uniforms: { x_tex: { value: null }, normal_tex: { value: null }, pointSize: { value: 4 }, rows: { value: 1 }, layers: { value: 1 },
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
			o.material.uniforms.x_tex.value = this.positionTexture();
			o.material.uniforms.normal_tex.value = this.normalTarget.texture;
			o.material.uniforms.rows.value = this.rows;
			o.material.uniforms.layers.value = Math.round(this.height / this.rows);
		}
		const dragging = this.drag !== -1;
		view.drawGpu(this, dragging ? this.position(this.drag) : null);
		const ogc = this.ogcViews();		// OGC's views, from the positions read back
		if (view.drawDebug && (ogc.lines.length || ogc.points.length)) view.drawDebug(ogc);
	}

	drawUI(folder) {
		super.drawUI(folder);
		if (this.vself) {		// the force-based methods' self-collision (VelocitySelf)
			const c = ClothMethod.collision;
			folder.add(c, 'self').name('self-collision (#76)');
			folder.add(c, 'thickness', 0.002, 0.03, 0.001).name('thickness (m)');
			folder.add(c, 'selfFriction', 0, 1, 0.01).name('friction between layers');
			contactModelUI(folder, !!this.implicitContacts);		// GPU Implicit Euler, Corotated FEM, Meshless Cloth: OGC's energy in the step (#96)
			folder.add(c, 'regather', 1, 32, 1).name('gather again every (substeps)');
			broadPhaseUI(folder);
			boundsUI(folder);
		}
		folder.add(this.gpu, 'time').name('GPU time per step (ms)').listen().disable();
	}
	// the force-based methods' self-collision for this step (dt in substeps of
	// h; verlet: the state's second texture is the previous positions), or null
	velocitySelf(dt, h, verlet) {
		if (!this.vself || !this.vself.lists || !ClothMethod.collision.self) return null;
		this.vself.frame(dt, h, verlet);
		return this.vself;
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

// self_bound.frag's uniforms (#95), and its query radii (#91; gpu_self_collision.h
// adaptive_bounds, BoundRadius): each particle's from its move to 'before'
// times 'scale', at least floor_move; the others' boxes grown by half the
// thickness (the broad phase's margin), its own by the rest
const BOUND_FLOOR_SPEED = 2;		// m/s: a particle at rest may still start this fast
// the position-based passes with SELF_CONTACTS (#96, ogc_constraint.glsl, as GPU XPBD's): the lists, bounds and start
function constraintSelfUniforms() {
	const u = (value) => ({ value });
	return { start_tex: u(null), lists: u(null), bound_tex: u(null), thickness: u(0.01), reach: u(0.01), evaluate_now: u(0), ogc_friction: u(0),
		max_move: u(1), bounded: u(0) };
}
// the explicit methods' passes with SELF_CONTACTS (#96, OGC_FORCE): the lists and OGC's force's uniforms
function selfForceUniforms() {
	const u = (value) => ({ value });
	return { lists: u(null), thickness: u(0.01), reach: u(0.01), evaluate_now: u(0), ogc_k: u(1e4), ogc_friction: u(0), ogc_eps: u(1e-4), ogc_cap: u(0.5), ogc_damping: u(0.5) };
}
function boundUniforms() {
	const u = (value) => ({ value });
	return { ...selfUniforms(), gamma: u(0.45), standoff: u(0), motion_tex: u(null), adaptive: u(1), motion_scale: u(2), floor_move: u(0) };
}
function boundRadius(before, scale, floorMove) {
	return { motion_tex: { value: before }, adaptive: { value: 1 }, motion_scale: { value: scale }, floor_move: { value: floorMove } };
}

// untangling (#94; gpu_self_collision.h Tangled and Untangle), with
// collision.untangle: every UNTANGLE.every steps (every step while tangled)
// checkTangled counts the edge-triangle crossings where the particles are
// (untangle.frag with COUNT, read back); while any, the step's
// self-collision is replaced by UNTANGLE.rounds passes a substep of
// intersection contour minimization (untangleRounds: the broad phase where
// the particles are, untangle.frag), each crossing moving its edge and
// triangle apart by UNTANGLE.step times the spacing a pass, and OGC's
// contacts in the solvers are left out (this.untangling)
const UNTANGLE = { rounds: 4, every: 10, step: 0.1 }, UNTANGLE_DEFINE = '#define UNTANGLE\n', COUNT = '#define COUNT\n';
function untanglePass(m, count, velocity) {
	const key = (useBvh() ? 1 : 0) + (count ? 2 : 0) + (velocity ? 4 : 0);
	m.untanglePasses = m.untanglePasses || {};
	if (!m.untanglePasses[key]) {
		const u = (value) => ({ value });
		m.untanglePasses[key] = m.pass(LIST_TEXTURES + UNTANGLE_DEFINE + (count ? COUNT : '') + (velocity ? VELOCITY : '') + (key & 1 ? BVH : '') +
			S.COLLISION_UNTANGLE, { ...selfUniforms(), pin_tex: u(null), step: u(0), v_tex: u(null), h: u(0), verlet: u(0) });
	}
	return m.untanglePasses[key];
}
// the method's self-collision's spacing and thickness, or null without one
function untangleSizes(m) {
	if (m.vself) return m.vself.lists ? { spacing: m.vself.spacing, thickness: m.vself.thickness() } : null;
	return m.lists && m.selfSpacing ? { spacing: m.selfSpacing, thickness: m.selfThickness() } : null;
}
// the broad phase of the boxes where the particles are (texture x) and pass P ready
function untangleSearch(m, P, x, h, sizes) {
	const { spacing, thickness } = sizes, cell = 1.5 * Math.SQRT2 * spacing + 2 * thickness;
	const built = m.buildBroadPhase(x, x, thickness, cell, 0.5 * spacing, false);
	Object.assign(P.uniforms, built.uniforms, { gather_tex: { value: x }, start_tex: { value: x }, pin_tex: { value: m.pinTexture },
		thickness: { value: thickness }, reach: { value: thickness }, evaluate_now: { value: 0 }, grid: { value: [m.width, m.rows] } });
	P.uniforms.step.value = UNTANGLE.step * spacing;
	P.uniforms.h.value = h;
	return built.passes;
}
function checkTangled(m, h) {
	const c = ClothMethod.collision, sizes = untangleSizes(m);
	if (!c.self || !c.untangle || !sizes) return (m.untangling = false);
	m.untangleFrames = (m.untangleFrames || 0) + 1;
	if (!m.untangling && (m.untangleFrames - 1) % UNTANGLE.every !== 0) return false;
	const P = untanglePass(m, true, false), x = m.positionTexture();
	untangleSearch(m, P, x, h, sizes);
	if (!m.untangleTarget) { m.untangleTarget = m.target(); m.targets.push(m.untangleTarget); }
	m.run(P, m.untangleTarget);
	const out = new Float32Array(4 * m.width * m.height);
	m.renderer.readRenderTargetPixels(m.untangleTarget, 0, 0, m.width, m.height, out);
	let sum = 0;
	for (let k = 3; k < out.length; k += 4) sum += out[k];
	m.untangleCrossings = Math.round(sum / 5);		// each crossing counted by its edge's 2 particles and its triangle's 3
	return (m.untangling = m.untangleCrossings > 0);
}
// a substep of untangling: x() the positions now (v() the velocities), out()
// the target written, swap() after each pass; returns the passes run
function untangleRounds(m, { h, velocity = false, verlet = false, x, v, out, swap }) {
	const sizes = untangleSizes(m), P = untanglePass(m, false, velocity);
	let passes = 0;
	for (let round = 0; round < UNTANGLE.rounds; round++) {
		passes += untangleSearch(m, P, x(), h, sizes) + 1;
		if (velocity) { P.uniforms.v_tex.value = v(); P.uniforms.verlet.value = verlet ? 1 : 0; }
		m.run(P, out());
		swap();
	}
	return passes;
}

// continuous collision detection (#92; gpu_self_collision.h's Ccd): with
// CCD on, the displacement bounds off and the proximity tests (the bounds
// keep the cloth from passing through itself already), collision.passes
// passes of self_ccd.frag after a substep's self-collision: the broad phase
// of the paths from the substep's start built again, each pair tested along
// its path (collision/ccd.glsl) and pushed apart, each particle at most half
// the spacing a pass. 'velocity': the force-based methods' state (x, v), the
// moves added to v (Verlet's (x, prev): kept)
const CCD = '#define CCD\n', VELOCITY = '#define VELOCITY\n';
const ccdOn = () => { const c = ClothMethod.collision; return c.self && c.ccd && !c.gpuBounds && !c.ogc; };
function ccdPass(m, velocity) {
	const key = (useBvh() ? 1 : 0) + (velocity ? 2 : 0);
	m.ccdPasses = m.ccdPasses || {};
	if (!m.ccdPasses[key]) {
		const u = (value) => ({ value });
		m.ccdPasses[key] = m.pass(LIST_TEXTURES + CCD + (key & 1 ? BVH : '') + (velocity ? VELOCITY : '') + S.COLLISION_SELF_CCD,
			{ ...selfUniforms(), max_correction: u(0.05), v_tex: u(null), h: u(0), verlet: u(0), ccd_proximity: u(1) });
	}
	return m.ccdPasses[key];
}
// the rigid impact zones and the fail-safe after the CCD passes (#93;
// gpu_self_collision.h's Zones), with collision.impactZones: zoneRounds
// rounds of the search for the pairs still passing through each other
// (self_gather.frag with CCD, ccd_proximity 0), the zones' labels
// (labelPasses of zone_label.frag), their sums (points drawn into their
// roots' texels with additive blending: zone_sum.vert, which needs
// EXT_float_blend; without it, the fail-safe alone) and the rigid motion
// (zone_move.frag); then failsafeRounds searches, each putting back to its
// start every free particle still crossing (zone_failsafe.frag)
const ZONES = { zoneRounds: 2, labelPasses: 8, failsafeRounds: 2 };		// (each round a broad phase, a search and its passes, every substep)
function zonePasses(m, velocity) {
	const key = (useBvh() ? 1 : 0) + (velocity ? 2 : 0), b = key & 1 ? BVH : '';
	m.zonePassSets = m.zonePassSets || {};
	if (!m.zonePassSets[key]) {
		const u = (value) => ({ value }), V = velocity ? VELOCITY : '';
		const zone = () => ({ ...selfUniforms(), ccd_proximity: u(0) });
		m.zonePassSets[key] = {
			search: m.pass(LIST_TEXTURES + CCD + b + S.COLLISION_SELF_GATHER, zone()),
			more: m.pass(LIST_TEXTURES + SECOND_LIST + CCD + b + S.COLLISION_SELF_GATHER, zone()),
			label: m.pass(LIST_TEXTURES + CCD + b + S.COLLISION_ZONE_LABEL, { ...zone(), label_tex: u(null), init: u(0) }),
			move: m.pass(V + S.COLLISION_ZONE_MOVE, { x_tex: u(null), start_tex: u(null), pin_tex: u(null), label_tex: u(null), sum0_tex: u(null),
				sum1_tex: u(null), sum2_tex: u(null), sum3_tex: u(null), sum4_tex: u(null), v_tex: u(null), h: u(0), verlet: u(0) }),
			failsafe: m.pass(LIST_TEXTURES + CCD + b + V + S.COLLISION_ZONE_FAILSAFE, { ...zone(), v_tex: u(null), h: u(0), verlet: u(0) }),
		};
	}
	return m.zonePassSets[key];
}
// the labels, the sums and the points that draw them, made once for m
function zoneState(m) {
	if (m.zones) return m.zones;
	const u = (value) => ({ value }), n = m.width * m.height;
	const canBlend = !!m.renderer.getContext().getExtension('EXT_float_blend');
	const material = new THREE.ShaderMaterial({ glslVersion: THREE.GLSL3, vertexShader: 'precision highp sampler2D;\n' + S.COLLISION_ZONE_SUM_VERTEX,
		fragmentShader: S.COLLISION_ZONE_SUM_FRAGMENT, uniforms: { label_tex: u(null), x_tex: u(null), start_tex: u(null), pin_tex: u(null), part: u(0) },
		depthTest: false, depthWrite: false, transparent: true, blending: THREE.CustomBlending, blendEquation: THREE.AddEquation,
		blendSrc: THREE.OneFactor, blendDst: THREE.OneFactor, blendSrcAlpha: THREE.OneFactor, blendDstAlpha: THREE.OneFactor });
	const geometry = new THREE.BufferGeometry();
	geometry.setAttribute('position', new THREE.BufferAttribute(new Float32Array(3 * n), 3));		// (three.js wants one; the shader uses gl_VertexID)
	const points = new THREE.Points(geometry, material);
	points.frustumCulled = false;
	const scene = new THREE.Scene();
	scene.add(points);
	m.zones = { canBlend, labels: [m.target(), m.target()], sums: [m.target(3), m.target(3)], scene, material };
	m.targets.push(...m.zones.labels, ...m.zones.sums);
	return m.zones;
}
function selfZones(m, { start, h, spacing, thickness, maxSpeed, velocity, verlet, lists, x, v, out, swap }) {
	const c = ClothMethod.collision, P = zonePasses(m, velocity), Z = zoneState(m), most = 0.5 * spacing;
	let passes = 0;
	// the search for the pairs passing through each other on their paths from start to x() into the lists
	const searchCrossings = () => {
		const cell = 1.5 * Math.SQRT2 * spacing + 2 * (thickness + maxSpeed * h + (1 + c.passes) * most);
		const built = m.buildBroadPhase(start, x(), thickness, cell, 0.5 * spacing, true);
		for (const pass of [P.search, P.label, P.failsafe])
			Object.assign(pass.uniforms, built.uniforms, { gather_tex: { value: x() }, start_tex: { value: start }, pin_tex: { value: m.pinTexture },
				thickness: { value: thickness }, reach: { value: thickness }, evaluate_now: { value: 0 }, grid: { value: [m.width, m.rows] } });
		m.searchLists(lists, P.search, P.more);
		P.label.uniforms.lists.value = P.failsafe.uniforms.lists.value = lists.array;
		passes += built.passes + 2;
	};
	if (c.impactZones && Z.canBlend) {
		const L = P.label.uniforms, M = P.move.uniforms, r = m.renderer;
		let l = 0;
		Object.assign(L, { gather_tex: { value: x() }, start_tex: { value: start }, label_tex: { value: Z.labels[1].texture }, lists: { value: lists.array } });
		L.init.value = 1;
		m.run(P.label, Z.labels[0]);
		L.init.value = 0;
		for (let round = 0; round < ZONES.zoneRounds; round++) {
			searchCrossings();
			for (let k = 0; k < ZONES.labelPasses; k++) {
				L.label_tex.value = Z.labels[l].texture;
				m.run(P.label, Z.labels[1 - l]);
				l = 1 - l;
			}
			// the sums: each particle a point into its zone's texel, added by blending
			const U = Z.material.uniforms, before = r.getRenderTarget(), colour = r.getClearColor(new THREE.Color()), alpha = r.getClearAlpha();
			Object.assign(U, { label_tex: { value: Z.labels[l].texture }, x_tex: { value: x() }, start_tex: { value: start }, pin_tex: { value: m.pinTexture } });
			r.setClearColor(0x000000, 0);
			for (let part = 0; part < 2; part++) {
				U.part.value = part;
				r.setRenderTarget(Z.sums[part]);
				r.clear(true, false, false);
				r.render(Z.scene, m.quadCamera);
			}
			r.setClearColor(colour, alpha);
			r.setRenderTarget(before);
			// each zone moved rigidly
			Object.assign(M, { x_tex: { value: x() }, start_tex: { value: start }, pin_tex: { value: m.pinTexture }, label_tex: { value: Z.labels[l].texture } });
			[M.sum0_tex.value, M.sum1_tex.value, M.sum2_tex.value] = Z.sums[0].textures;
			[M.sum3_tex.value, M.sum4_tex.value] = Z.sums[1].textures;
			if (velocity) { M.v_tex.value = v(); M.h.value = h; M.verlet.value = verlet ? 1 : 0; }
			m.run(P.move, out());
			swap();
			passes += ZONES.labelPasses + 3;
		}
	}
	// the fail-safe: a free particle still crossing back to its start
	for (let round = 0; round < ZONES.failsafeRounds; round++) {
		searchCrossings();
		const F = P.failsafe.uniforms;
		if (velocity) { F.v_tex.value = v(); F.h.value = h; F.verlet.value = verlet ? 1 : 0; }
		m.run(P.failsafe, out());
		swap();
		passes++;
	}
	return passes;
}
// on m: x() the positions' texture now (v() the velocities', velocity mode),
// out() the target written, swap() after each pass; start the substep's
// start; lists: the contact lists the zones' searches use; returns the
// passes run
function selfCcd(m, { start, h, spacing, thickness, maxSpeed, o, velocity = false, verlet = false, lists, x, v, out, swap }) {
	const P = ccdPass(m, velocity), U = P.uniforms, most = 0.5 * spacing;
	let passes = 0;
	for (let pass = 0; pass < ClothMethod.collision.passes; pass++) {
		// the cells as wide as the widest box: the path at most maxSpeed h and what the pushes and the passes before moved
		const cell = 1.5 * Math.SQRT2 * spacing + 2 * (thickness + maxSpeed * h + (1 + pass) * most);
		const built = m.buildBroadPhase(start, x(), thickness, cell, 0.5 * spacing, true);
		Object.assign(U, built.uniforms, { gather_tex: { value: x() }, start_tex: { value: start }, pin_tex: { value: m.pinTexture },
			thickness: { value: thickness }, reach: { value: thickness }, evaluate_now: { value: 0 }, grid: { value: [m.width, m.rows] } });
		U.max_correction.value = most;
		if (velocity) { U.v_tex.value = v(); U.h.value = h; U.verlet.value = verlet ? 1 : 0; }
		if (o) setObstacles(U, o);
		m.run(P, out());
		swap();
		passes += built.passes + 1;
	}
	return passes + selfZones(m, { start, h, spacing, thickness, maxSpeed, velocity, verlet, lists, x, v, out, swap });
}

// ---------------------------------------------------------------- the self-collision on the positions
// What GPU PBD and GPU XPBD share (#76; gpu_self_collision.h, the C++ app's
// GpuPositionMethod): the self-collision as the CPU's position-based methods'
// collision pass keeps the layers apart, after the solver in each substep,
// with their settings (on in the contact scenes): in each substep the
// displacement limit, the box hash of the substep's paths, then the pushes
// apart and the friction between the layers. A subclass has this.prev (the
// substep's start), this.cur and this.spare, calls selfPasses() in its
// constructor, makeSelf() in createState(), selfBegin(h) at the step's start
// (substeps of h) and selfSubstep(o) after its iterations.
const positionSelf = (Base) => class extends Base {
	selfPassesOf() {
		const u = (value) => ({ value });
		return { ...this.selfSearchPasses(''), selfLimit: this.pass(S.COLLISION_SELF_LIMIT, { x_tex: u(null), prev_tex: u(null), pin_tex: u(null), bound_tex: u(null), max_move: u(0), bounded: u(0) }) };
	}
	// the search, the pushes and the friction, for the box hash ('') or the
	// BVH (BVH), with the proximity tests or (ogc) OGC's sets; the bounds
	// with every distance, either way
	selfSearchPasses(variant, ogc = false) {
		const u = (value) => ({ value }), o = ogc ? OGC : '';
		return {
			selfSearch: this.pass(LIST_TEXTURES + variant + o + S.COLLISION_SELF_GATHER, selfUniforms()),
			selfMore: this.pass(LIST_TEXTURES + SECOND_LIST + variant + o + S.COLLISION_SELF_GATHER, selfUniforms()),
			selfPush: this.pass(LIST_TEXTURES + variant + o + S.COLLISION_SELF_PUSH, { ...selfUniforms(), max_correction: u(0.1) }),
			selfFriction: this.pass(LIST_TEXTURES + variant + o + S.COLLISION_SELF_FRICTION, { ...selfUniforms(), friction: u(0.3) }),
			selfBound: this.pass(LIST_TEXTURES + variant + S.COLLISION_SELF_BOUND, boundUniforms()),
		};
	}
	// those of the broad phase and contact model chosen (each set made the first time)
	selfSearchSet() {
		const key = variantKey();
		if (key === 0) return this.passes;
		this.selfVariants = this.selfVariants || {};
		return this.selfVariants[key] || (this.selfVariants[key] = this.selfSearchPasses(key & 1 ? BVH : '', (key & 2) !== 0));
	}
	// the self-collision's settings: the CPU methods' collision settings
	drawUI(folder) {
		super.drawUI(folder);
		const c = ClothMethod.collision;
		folder.add(c, 'self').name('self-collision (#76)');
		folder.add(c, 'thickness', 0.002, 0.03, 0.001).name('thickness (m)');
		folder.add(c, 'iterations', 1, 10, 1).name('pushes apart');
		folder.add(c, 'selfFriction', 0, 1, 0.01).name('friction between layers');
		contactModelUI(folder, !!this.takesContactEnergy);		// GPU VBD, AVBD (OGC's energy) and PD (projective terms): their stiffness
		broadPhaseUI(folder);
		boundsUI(folder);
	}
	// the box hash's pairs (twice, for the sort; 48 a particle) and each
	// key's first, the positions where the pairs are gathered and the
	// search's lists; returns the targets
	makeSelf() {
		this.gather = this.target();
		this.bound = this.target();		// each particle's displacement bound (#95; r)
		this.lists = this.makeLists();		// the searches': each particle's number of contacts, then up to 31 codes
		const p = this.particles;
		this.selfSpacing = Math.hypot(p.x[1] - p.x[0], p.y[1] - p.y[0], p.z[1] - p.z[0]);		// along a row
		this.selfPasses = 0;
		return [this.gather, this.bound, this.lists.first, this.lists.more, this.lists.array, ...this.makeBoxHash()];
	}

	// the thickness used: at most 0.2 of the spacing (CollisionPass.thickness's cap)
	selfThickness() { return Math.min(ClothMethod.collision.thickness, 0.2 * this.selfSpacing); }
	// at the step's start (substeps of h): the passes counted from here
	selfBegin(h) {
		this.selfH = h;
		this.selfBuilt = false;		// the BVH: built at the first substep, refitted after
		this.selfMaxSpeed = 10;		// the displacement limit (m/s; gpu_self_collision.h max_speed)
		this.selfPasses = 0;
		if (this.untangling) return;		// (#94: no bounds while untangling)
		if (ClothMethod.collision.gpuBounds) this.selfBounds(this.positionTexture(), this.prev ? this.prev.texture : this.positionTexture());
	}
	// each particle's displacement bound for the next substep, at the
	// positions in texture x (where it is now; 'before': at the substep's
	// start) (gpu_self_collision.h Bounds; #95, Offset Geometric Contact):
	// the broad phase of the boxes there grown by half the thickness, then
	// self_bound.frag (gamma times the distance to the nearest primitive the
	// particle is not part of, within its query radius: #91, from its move,
	// at most r_q = the thickness + maxSpeed h / gamma)
	selfBounds(x, before) {
		const B = this.selfSearchSet().selfBound, gamma = 0.45, t = this.selfThickness();
		const query = t + this.selfMaxSpeed * this.selfH / gamma, cell = 1.5 * Math.SQRT2 * this.selfSpacing + 2 * query;
		const { uniforms, passes } = this.buildBroadPhase(x, x, 0.5 * t, cell, 0.5 * this.selfSpacing, this.selfBuilt);
		this.selfBuilt = true;
		Object.assign(B.uniforms, uniforms, { gather_tex: { value: x }, start_tex: { value: x },
			thickness: { value: t }, reach: { value: query }, evaluate_now: { value: 0 }, gamma: { value: gamma },
			standoff: { value: OGC_STANDOFF * t } },		// pieces never nearer (#96)
			boundRadius(before, 2, BOUND_FLOOR_SPEED * this.selfH));		// the substep's move twice
		this.run(B, this.bound);
		this.selfPasses += 1 + passes;
	}
	// the displacement limit (self_limit.frag): the current positions within
	// maxSpeed h, and with the bounds within each particle's bound, of the
	// substep's start
	selfLimit(h) {
		const L = this.passes.selfLimit;
		Object.assign(L.uniforms, { x_tex: { value: this.cur.texture }, prev_tex: { value: this.prev.texture }, pin_tex: { value: this.pinTexture },
			bound_tex: { value: this.bound.texture }, max_move: { value: this.selfMaxSpeed * h }, bounded: { value: ClothMethod.collision.gpuBounds ? 1 : 0 } });
		this.run(L, this.spare);
		[this.cur, this.spare] = [this.spare, this.cur];
	}

	// VBD and AVBD with OGC's contact model (#96; gpu_self_collision.h
	// EnergyBegin, EnergyBind, EnergyEnd): the self-contacts as OGC's energy in
	// the solve (vbd/solve.frag with SELF_CONTACTS). selfEnergyBegin(y): the
	// pairs within twice the thickness on the paths from the substep's start
	// to y (kept within the bounds or maxSpeed h), by the proximity tests,
	// into the lists. selfEnergyUniforms(U): a solve pass's lists and the
	// energy's uniforms. selfEnergyEnd(): the bounds kept, the next found.
	selfEnergyBegin(y) {
		const c = ClothMethod.collision, h = this.selfH, L = this.passes.selfLimit;
		Object.assign(L.uniforms, { x_tex: { value: y }, prev_tex: { value: this.prev.texture }, pin_tex: { value: this.pinTexture },
			bound_tex: { value: this.bound.texture }, max_move: { value: this.selfMaxSpeed * h }, bounded: { value: c.gpuBounds ? 1 : 0 } });
		this.run(L, this.gather);
		const t = this.selfThickness(), reach = 2 * t, cell = 1.5 * Math.SQRT2 * this.selfSpacing + 2 * (reach + this.selfMaxSpeed * h);
		const { uniforms, passes } = this.buildBroadPhase(this.prev.texture, this.gather.texture, reach, cell, 0.5 * this.selfSpacing, this.selfBuilt);
		this.selfBuilt = true;
		// OGC's sets, two edges kept within OGC_EDGE_SLACK of the thickness (#91): the pairs that may become OGC's within the substep
		const key = (useBvh() ? 1 : 0) | 2;
		this.selfVariants = this.selfVariants || {};
		const P = this.selfVariants[key] || (this.selfVariants[key] = this.selfSearchPasses(key & 1 ? BVH : '', true));
		Object.assign(P.selfSearch.uniforms, uniforms, { gather_tex: { value: this.gather.texture }, start_tex: { value: this.prev.texture },
			thickness: { value: t }, reach: { value: reach }, evaluate_now: { value: 0 }, ogc_edge_slack: { value: OGC_EDGE_SLACK * t } });
		this.searchLists(this.lists, P.selfSearch, P.selfMore);
		P.selfSearch.uniforms.ogc_edge_slack.value = 0;		// the same passes search for the pushes with the exact sets
		this.selfPasses += 3 + passes;
	}
	selfEnergyUniforms(U) {
		const c = ClothMethod.collision;
		Object.assign(U, { lists: { value: this.lists.array }, thickness: { value: this.selfThickness() }, reach: { value: this.selfThickness() },
			evaluate_now: { value: 0 }, ogc_k: { value: c.ogcStiffness }, ogc_friction: { value: c.selfFriction }, ogc_eps: { value: 0.01 * this.selfH } });
	}
	// XPBD with OGC's contact model (#96; gpu_self_collision.h ConstraintBind):
	// the self-contacts as hard constraints in its iterations (xpbd/spring.glsl
	// with SELF_CONTACTS), the lists from selfEnergyBegin: an iteration's last
	// pass's lists, bounds and uniforms; selfEnergyEnd() after the iterations
	selfConstraintUniforms(U) {
		const c = ClothMethod.collision;
		Object.assign(U, { lists: { value: this.lists.array }, bound_tex: { value: this.bound.texture }, thickness: { value: this.selfThickness() },
			reach: { value: this.selfThickness() }, evaluate_now: { value: 0 }, ogc_friction: { value: c.selfFriction },
			max_move: { value: this.selfMaxSpeed * this.selfH }, bounded: { value: c.gpuBounds ? 1 : 0 } });
	}
	selfEnergyEnd() {
		this.selfLimit(this.selfH);
		if (ClothMethod.collision.gpuBounds) this.selfBounds(this.cur.texture, this.prev.texture);
		this.selfPasses += 2;
	}

	// after a substep's solver, on the current positions (the previous ones:
	// the substep's start): the displacement limit (self_limit.frag), the box
	// hash of the cloth's vertices, triangles and edges with boxes over their
	// paths in the substep, grown by the thickness (the cells as wide as a
	// triangle's box: a quad's diagonal stretched up to 50 %, the thickness and
	// the path, at most maxSpeed h), the search, the pushes apart, the
	// obstacles 'o' kept after each, then the friction between the layers
	// (CollisionPass.apply, step 2)
	selfSubstep(o) {
		if (this.untangling) {		// (#94) untangled instead
			this.selfPasses += untangleRounds(this, { h: this.selfH, x: () => this.cur.texture, out: () => this.spare,
				swap: () => { [this.cur, this.spare] = [this.spare, this.cur]; } });
			return;
		}
		const P = { ...this.passes, ...this.selfSearchSet() }, c = ClothMethod.collision, h = this.selfH;
		this.selfLimit(h);
		P.copy.uniforms.src.value = this.cur.texture;
		this.run(P.copy, this.gather);
		const t = this.selfThickness(), cell = 1.5 * Math.SQRT2 * this.selfSpacing + 2 * (t + this.selfMaxSpeed * h);
		const { uniforms, passes } = this.buildBroadPhase(this.prev.texture, this.gather.texture, t, cell, 0.5 * this.selfSpacing, this.selfBuilt);
		this.selfBuilt = true;
		for (const U of [P.selfSearch.uniforms, P.selfPush.uniforms, P.selfFriction.uniforms])
			Object.assign(U, uniforms, { gather_tex: { value: this.gather.texture }, pin_tex: { value: this.pinTexture },
				thickness: { value: t }, reach: { value: t }, evaluate_now: { value: 0 } });
		P.selfFriction.uniforms.friction.value = c.selfFriction;
		// the search, once: each particle's contacts as codes in the lists (two searches, #91)
		P.selfSearch.uniforms.start_tex.value = this.prev.texture;
		this.searchLists(this.lists, P.selfSearch, P.selfMore);
		for (const U of [P.selfPush.uniforms, P.selfFriction.uniforms]) U.lists.value = this.lists.array;
		setObstacles(P.selfPush.uniforms, o);
		for (let k = 0; k < c.iterations; k++) {
			Object.assign(P.selfPush.uniforms, { x_tex: { value: this.cur.texture }, start_tex: { value: this.prev.texture } });
			this.run(P.selfPush, this.spare);
			[this.cur, this.spare] = [this.spare, this.cur];
		}
		if (c.selfFriction > 0) {
			Object.assign(P.selfFriction.uniforms, { x_tex: { value: this.cur.texture }, start_tex: { value: this.prev.texture } });
			this.run(P.selfFriction, this.spare);
			[this.cur, this.spare] = [this.spare, this.cur];
		}
		this.selfPasses += 5 + passes + c.iterations + (c.selfFriction > 0 ? 1 : 0);
		if (ccdOn())		// CCD (#92), with the bounds off
			this.selfPasses += selfCcd(this, { start: this.prev.texture, h, spacing: this.selfSpacing, thickness: t, maxSpeed: this.selfMaxSpeed, o, lists: this.lists,
				x: () => this.cur.texture, out: () => this.spare, swap: () => { [this.cur, this.spare] = [this.spare, this.cur]; } });
		if (c.gpuBounds) {		// the pushes kept within the bounds too, then the next substep's
			this.selfLimit(h);
			this.selfBounds(this.cur.texture, this.prev.texture);
			this.selfPasses++;
		}
	}
};

// ---------------------------------------------------------------- GPU PBD
export class GpuPbd extends positionSelf(gpuMethod(GpuVerletReference)) {
	constructor(renderer) {
		super(renderer);
		const u = (value) => ({ value });
		const constraints = () => ({ x_tex: u(null), pin_tex: u(null), grid: u([1, 1]), rest: u(new THREE.Vector3()),
			stiffness: u(new THREE.Vector3()), enabled: u(new THREE.Vector3()), relaxation: u(1), mouse_stiffness: u(0),
			drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: u(new THREE.Vector3()) });
		this.passes = {
			integrate: this.pass(S.PBD_INTEGRATE, { x_tex: u(null), prev_tex: u(null), pin_tex: u(null), gravity: u(new THREE.Vector3()),
				damping: u(0), h: u(0), drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: u(new THREE.Vector3()) }),
			constraints: this.pass(S.PBD_CONSTRAINTS, constraints()),
			// with SELF_CONTACTS (#96, OGC's contact model): the self-contacts as hard constraints in every pass, as GPU XPBD's
			constraintsSelf: this.pass(LIST_TEXTURES + '#define SELF_CONTACTS\n' + S.PBD_CONSTRAINTS, { ...constraints(), ...constraintSelfUniforms() }),
			friction: this.pass(S.PBD_FRICTION, { x_tex: u(null), prev_tex: u(null), pin_tex: u(null), h: u(0), slack: u(0) }),
			normals: this.pass(S.COMMON_NORMALS, { x_tex: u(null), grid: u([1, 1]) }),
			copy: this.pass(S.COMMON_COPY, { src: u(null) }),
			...this.selfPassesOf(),
		};
	}
	get name() { return 'GPU PBD (GLSL)'; }
	get description() {
		return 'Position-based Verlet in GLSL fragment shaders (Green, "Stupid OpenGL Shader Tricks", GDC 2003; after Jakobsen, GDC 2001): ' +
			'float textures, one pass to integrate, one per constraint iteration.';
	}

	solverTextures() { return [this.shownTexture('previous positions', this.prev, 0, 3, 'xyz (m) a substep ago (Verlet\'s velocity)')]; }

	// three textures in turn: the previous, the current and the next
	// positions; the self-collision's
	createState(start) {
		this.targets = [this.target(), this.target(), this.target()];
		[this.prev, this.cur, this.spare] = this.targets;
		this.passes.copy.uniforms.src.value = start;
		this.run(this.passes.copy, this.prev);
		this.run(this.passes.copy, this.cur);
		this.current = { target: this.cur, index: 0 };
		this.targets.push(...this.makeSelf());
	}
	gpuStep(dt) {
		const j = this.solver, drag = this.dragState(), h = dt / this.substeps, texel = this.dragTexel(drag);
		// with OGC's contact model the self-contacts as hard constraints in the passes (#96): the SELF_CONTACTS pass
		const self = ClothMethod.collision.self, inSolver = self && ClothMethod.collision.ogc && !this.untangling;
		const PC = inSolver ? this.passes.constraintsSelf : this.passes.constraints;
		const I = this.passes.integrate.uniforms, C = PC.uniforms, F = this.passes.friction.uniforms;
		// in a contact scene the cloth is softer (shear and bending scaled as
		// the CPU methods' springs) and not damped (#38)
		const o = this.sceneObstacles(dt);
		I.gravity.value.fromArray(j.gravity);
		I.damping.value = this.inContactScene() ? 1 : j.damping;
		I.h.value = h;
		I.pin_tex.value = C.pin_tex.value = this.pinTexture;
		for (const U of [I, C]) {
			U.drag_texel.value.set(texel[0], texel[1]);
			U.drag_target.value.fromArray(drag.target);
		}
		C.grid.value = [this.width, this.rows];
		C.rest.value.fromArray(j.rest);
		C.stiffness.value.fromArray([j.stiffness[0], this.sceneShear(j.stiffness[1]), this.sceneBending(j.stiffness[2])]);
		C.enabled.value.fromArray(j.enabled.map((on) => (on ? 1 : 0)));
		C.relaxation.value = j.relaxation;
		C.mouse_stiffness.value = j.mouseStiffness;
		setObstacles(C, o);
		setObstacles(I, o);
		I.held_tex.value = this.heldTexture;
		// in a contact scene, Coulomb's friction after the constraint passes
		const rub = o.coulomb && o.friction > 0;
		if (rub) {
			setObstacles(F, o);
			F.pin_tex.value = this.pinTexture;
			F.h.value = h;
			F.slack.value = 1e-4 + 0.05 * o.offset;
		}
		// the self-collision (#76) as the CPU methods' collision pass keeps the
		// layers apart, after the solver in each substep, with their settings
		// (on in the contact scenes), as the C++ app's
		if (self) this.selfBegin(h);
		for (let s = 0; s < this.substeps; s++) {
			// 1. integrate into the spare texture; the current one becomes the
			// previous; the held particles where they are at the substep's end
			I.held_time.value = (o.time || 0) + (s + 1) * h;
			I.x_tex.value = this.cur.texture;
			I.prev_tex.value = this.prev.texture;
			this.run(this.passes.integrate, this.spare);
			[this.prev, this.cur, this.spare] = [this.cur, this.spare, this.prev];
			if (inSolver) {		// the self-contacts' pairs, within reach of the prediction
				this.selfEnergyBegin(this.cur.texture);
				this.selfConstraintUniforms(C);
				C.start_tex.value = this.prev.texture;
			}
			// 2. the constraint passes, ping-pong between the current and the spare texture
			for (let k = 0; k < j.iterations; k++) {
				C.x_tex.value = this.cur.texture;
				this.run(PC, this.spare);
				[this.cur, this.spare] = [this.spare, this.cur];
			}
			if (inSolver) this.selfEnergyEnd();		// in the solver: the bounds
			else if (self) this.selfSubstep(o);
			if (rub) {
				F.x_tex.value = this.cur.texture;
				F.prev_tex.value = this.prev.texture;
				this.run(this.passes.friction, this.spare);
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
		const springs = () => ({ x_tex: u(null), prev_tex: u(null), pin_tex: u(null), grid: u([1, 1]), rest: V3(), ks: V3(), kd: V3(),
			gravity: V3(), damping: u(0), h: u(0), mouse: V3(), drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: V3() });
		this.passes = {
			springs: this.pass(S.MASS_SPRING_VERLET, springs()),
			// with SELF_CONTACTS (#96, OGC's contact model): the forces with the self-contacts, capped for the explicit step
			springsSelf: this.pass(LIST_TEXTURES + '#define SELF_CONTACTS\n' + S.MASS_SPRING_VERLET, { ...springs(), ...selfForceUniforms() }),
			strain: this.pass(S.MASS_SPRING_STRAIN_LIMIT, { x_tex: u(null), prev_tex: u(null), pin_tex: u(null), grid: u([1, 1]), rest: V3(),
				max_stretch: u(0), h: u(0) }),
			normals: this.pass(S.COMMON_NORMALS, { x_tex: u(null), grid: u([1, 1]) }),
			copy: this.pass(S.COMMON_COPY2, { src: u(null) }),
		};
		this.vself = new VelocitySelf(this);		// the self-collision on the velocities
		this.implicitContacts = true;		// with OGC's contact model, the self-contacts as forces (#96)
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
		this.targets.push(...this.vself.create());
		this.passes.copy.uniforms.src.value = start;
		this.run(this.passes.copy, this.state);
		this.current = { target: this.state, index: 0 };
	}

	gpuStep(dt) {
		const j = this.solver, drag = this.dragState(), substeps = this.effectiveSubsteps(), h = dt / substeps, texel = this.dragTexel(drag);
		// with OGC's contact model the self-contacts as forces in the pass (#96): the SELF_CONTACTS pass, no sweeps
		const inSolver = ClothMethod.collision.self && ClothMethod.collision.ogc && !this.untangling && !!this.vself.lists;
		const PV = inSolver ? this.passes.springsSelf : this.passes.springs, V = PV.uniforms, L = this.passes.strain.uniforms;
		V.pin_tex.value = L.pin_tex.value = this.pinTexture;
		V.grid.value = L.grid.value = [this.width, this.rows];
		V.rest.value.fromArray(j.rest);
		L.rest.value.fromArray(j.rest);
		V.ks.value.fromArray(j.ks);
		V.kd.value.fromArray(j.kd);
		V.gravity.value.fromArray(j.gravity);
		V.damping.value = j.damping;
		V.h.value = h;
		V.mouse.value.set(j.mouse.ks, j.mouse.kd, j.mouse.maxForce);
		V.drag_texel.value.set(texel[0], texel[1]);
		V.drag_target.value.fromArray(drag.target);
		L.max_stretch.value = j.strainLimit ? j.maxStretch : 0;
		L.h.value = h;
		const o = this.sceneObstacles(dt, j.friction);
		setObstacles(L, o);
		setObstacles(V, o);
		V.held_tex.value = this.heldTexture;
		const vs = inSolver ? null : this.velocitySelf(dt, h, true);		// the self-collision on the velocities, or null
		if (inSolver) this.vself.inSolverFrame(h);
		for (let s = 0; s < substeps; s++) {
			vs?.begin();
			if (inSolver) {		// the self-contacts' pairs ahead, into the forces
				this.vself.inSolverBegin(true);
				this.vself.inSolverUniforms(V);
			}
			V.held_time.value = (o.time || 0) + (s + 1) * h;		// the held particles at the substep's end
			for (const [pass, U] of [[PV, V], [this.passes.strain, L]]) {
				U.x_tex.value = this.state.textures[0];
				U.prev_tex.value = this.state.textures[1];
				this.run(pass, this.spare);
				[this.state, this.spare] = [this.spare, this.state];
			}
			vs?.end();
			if (inSolver) this.vself.inSolverEnd(true);		// the bounds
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

// ---------------------------------------------------------------- the force-based methods' self-collision
// On the velocities, as gpu_self_collision.h's velocity mode and the CPU's
// force-based methods (CollisionPass gatherAhead, applyVelocities; Bridson,
// Fedkiw and Anderson 2002): at the frame's start (frame) and every
// collision.regather substeps (begin) the pairs gathered ahead, where the
// velocities and gravity take the particles (collision/self_ahead.frag, the
// box hash of the paths, self_gather.frag within twice the thickness); after
// each substep (end) 4 sweeps of self_velocity.frag over those pairs where
// they are now, the last keeping the particles to maxSpeed (the displacement
// limit; with CCD on and the bounds off, CCD after them, selfCcd). The method's state: a target of (x, v), or (x, prev) for
// Verlet; create() in its createState() gives the targets.
class VelocitySelf {
	constructor(m) {
		this.m = m;
		const u = (value) => ({ value });
		this.passes = {
			ahead: m.pass(S.COLLISION_SELF_AHEAD, { x_tex: u(null), v_tex: u(null), prev_tex: u(null), span: u(0), h: u(0), verlet: u(0), max_speed: u(10) }),
			search: m.pass(LIST_TEXTURES + S.COLLISION_SELF_GATHER, selfUniforms()),
			more: m.pass(LIST_TEXTURES + SECOND_LIST + S.COLLISION_SELF_GATHER, selfUniforms()),
			sweep: m.pass(LIST_TEXTURES + S.COLLISION_SELF_VELOCITY, { ...selfUniforms(), v_tex: u(null), prev_tex: u(null), h: u(0), friction: u(0.3),
				separation_time: u(0.02), verlet_first: u(0), verlet_last: u(0), max_speed: u(10), limit: u(0), bound_tex: u(null), bounded: u(0) }),
			copy: m.pass(S.COMMON_COPY, { src: u(null) }),
		};
		this.gamma = 0.45;		// OGC's bounds (#95): a particle moves at most gamma of its distance to the nearest primitive
		this.sweeps = 4;		// CollisionPass velocitySweeps
		this.maxSpeed = 10;		// the displacement limit (m/s; the last sweep)
		this.passCount = 0;
		this.lists = null;
	}
	create() {
		const m = this.m, p = m.particles;
		this.spacing = Math.hypot(p.x[1] - p.x[0], p.y[1] - p.y[0], p.z[1] - p.z[0]);		// along a row
		this.ahead = m.target(2);		// where the pairs start, where they are gathered
		this.lists = m.makeLists();		// the searches': each particle's number of contacts, then up to 31 codes
		this.from = m.target();			// the substep's start
		this.work = [m.target(2), m.target(2)];		// Verlet's sweeps: (x, v)
		this.bound = m.target();		// each particle's displacement bound (#95; r)
		this.boundBvh = null;			// the bounds' BVH, made the first time
		return [this.ahead, this.lists.first, this.lists.more, this.lists.array, this.from, ...this.work, this.bound, ...m.makeBoxHash()];
	}
	thickness() { return Math.min(ClothMethod.collision.thickness, 0.2 * this.spacing); }
	// the frame's first gather looks as far ahead as the others (twice the
	// substeps to the next), not the whole frame, so the cells stay small
	frame(dt, h, verlet) {
		Object.assign(this, { dt, h, verlet, count: 0, passCount: 0, built: false, boundBuilt: false });
		if (this.m.untangling) return;		// (#94: untangled instead, in end())
		this.gather(ClothMethod.collision.regather > 0 ? 2 * this.every() * h : dt);
	}
	// the substeps between gathers: collision.regather, at least eight times a frame
	every() {
		const perFrame = Math.round(this.dt / this.h);
		return Math.min(ClothMethod.collision.regather, Math.max(1, Math.floor(perFrame / 8)));
	}
	// where the pairs start and where they are 'span' seconds ahead, their box
	// hash (boxes over the paths grown by twice the thickness; the cell allows
	// paths maxSpeed x span long, as the last sweep keeps them), the search
	// the search and the sweeps of the broad phase and contact model chosen
	// (each set made the first time)
	searchSet() { return this.variantSet(variantKey()); }
	variantSet(key) {
		if (key === 0) return this.passes;
		this.variants = this.variants || {};
		if (!this.variants[key]) {
			const u = (value) => ({ value }), v = (key & 1 ? BVH : '') + (key & 2 ? OGC : '');
			this.variants[key] = {
				search: this.m.pass(LIST_TEXTURES + v + S.COLLISION_SELF_GATHER, selfUniforms()),
				more: this.m.pass(LIST_TEXTURES + SECOND_LIST + v + S.COLLISION_SELF_GATHER, selfUniforms()),
				sweep: this.m.pass(LIST_TEXTURES + v + S.COLLISION_SELF_VELOCITY, { ...selfUniforms(), v_tex: u(null), prev_tex: u(null), h: u(0), friction: u(0.3),
					separation_time: u(0.02), verlet_first: u(0), verlet_last: u(0), max_speed: u(10), limit: u(0), bound_tex: u(null), bounded: u(0) }),
			};
		}
		return this.variants[key];
	}
	gather(span) {
		const m = this.m, P = { ...this.passes, ...this.searchSet() }, A = P.ahead.uniforms;
		A.x_tex.value = m.state.textures[0]; A.v_tex.value = m.state.textures[1]; A.prev_tex.value = m.state.textures[1];
		A.span.value = span; A.h.value = this.h; A.verlet.value = this.verlet ? 1 : 0; A.max_speed.value = this.maxSpeed;
		m.run(P.ahead, this.ahead);
		const t = this.thickness(), reach = 2 * t;
		const cell = 1.5 * Math.SQRT2 * this.spacing + 2 * (reach + this.maxSpeed * span);
		const [start, ahead] = this.ahead.textures;
		const { uniforms, passes } = m.buildBroadPhase(start, ahead, reach, cell, 0.5 * this.spacing, this.built);
		this.built = true;
		const common = { gather_tex: { value: ahead }, start_tex: { value: start }, thickness: { value: t }, reach: { value: reach }, pin_tex: { value: m.pinTexture } };
		Object.assign(P.search.uniforms, uniforms, common, { evaluate_now: { value: 0 } });
		m.searchLists(this.lists, P.search, P.more);
		Object.assign(P.sweep.uniforms, uniforms, common, { evaluate_now: { value: 1 }, from_tex: { value: this.from.texture } });
		P.sweep.uniforms.lists.value = this.lists.array;
		this.passCount += passes + 3;
		if (ClothMethod.collision.gpuBounds) this.gatherBounds(start, ahead, span);
	}
	// the bounds where the particles are at a gather ('x'), for what they move
	// until the next ('span' covers it; 'ahead': the path ahead): each
	// particle's query radius from that path, at most the thickness +
	// maxSpeed span / gamma (#91); through a BVH of their own (the broad phase's
	// boxes follow the paths ahead, which the sweeps' searches need), built
	// at the frame's first gather and refitted at the others
	gatherBounds(x, ahead, span) {
		const m = this.m, t = this.thickness(), query = t + this.maxSpeed * span / this.gamma;
		if (!this.boundBvh) {
			const u = (value) => ({ value });
			this.boundPass = m.pass(LIST_TEXTURES + BVH + S.COLLISION_SELF_BOUND, boundUniforms());
			this.boundBvh = m.makeBoxBvh();
		}
		const { uniforms, passes } = this.boundBuilt ? m.refitBoxBvh(x, x, 0.5 * t, this.boundBvh) : m.buildBoxBvh(x, x, 0.5 * t, 0.5 * this.spacing, this.boundBvh);
		this.boundBuilt = true;
		Object.assign(this.boundPass.uniforms, uniforms, { gather_tex: { value: x }, start_tex: { value: x }, pin_tex: { value: m.pinTexture },
			thickness: { value: t }, reach: { value: query }, evaluate_now: { value: 0 }, gamma: { value: this.gamma },
			standoff: { value: OGC_STANDOFF * t } },		// pieces never nearer (#96)
			boundRadius(ahead, 1, BOUND_FLOOR_SPEED * 0.5 * span));		// the path ahead: twice the interval to the next gather
		m.run(this.boundPass, this.bound);
		this.passCount += passes + 1;
	}
	// GPU Implicit Euler, Corotated FEM and Meshless Cloth with OGC's contact
	// model (#96; gpu_self_collision.h's ImplicitBegin, EnergyBind,
	// ImplicitEnd): the self-contacts as OGC's energy in their implicit step
	// (b.frag and multiply.frag with SELF_CONTACTS). inSolverFrame(h) at the
	// frame's start; inSolverBegin() at a substep's: where the velocities and
	// gravity take the particles in h (self_ahead.frag), the in-solver search
	// (OGC's sets with the edge slack, #91) and the bounds from those paths;
	// inSolverUniforms(U) for b's and A's passes; inSolverEnd() after the
	// substep: the state (x, v) within the bounds from its start, a particle
	// cut back moving at the velocity of the move it is left (self_limit.frag
	// with VELOCITY)
	// The explicit methods take the same, as forces (OGC_FORCE; ogc_cap in the
	// uniforms); GPU Mass Spring Verlet with 'verlet' (its state's second
	// texture the previous positions: its velocity (x - prev) / h, and one cut
	// back has its previous position where the substep started).
	inSolverFrame(h) { Object.assign(this, { h, passCount: 0, built: false, boundBuilt: false }); }
	inSolverBegin(verlet = false) {
		const m = this.m, c = ClothMethod.collision, key = (useBvh() ? 1 : 0) | 2, A = this.passes.ahead.uniforms;
		A.x_tex.value = m.state.textures[0]; A.v_tex.value = m.state.textures[1]; A.prev_tex.value = m.state.textures[1];
		A.span.value = this.h; A.h.value = this.h; A.verlet.value = verlet ? 1 : 0; A.max_speed.value = this.maxSpeed;
		m.run(this.passes.ahead, this.ahead);
		const P = this.variantSet(key), t = this.thickness(), reach = 2 * t;
		const cell = 1.5 * Math.SQRT2 * this.spacing + 2 * (reach + this.maxSpeed * this.h);
		const [start, ahead] = this.ahead.textures;
		const { uniforms, passes } = m.buildBroadPhase(start, ahead, reach, cell, 0.5 * this.spacing, this.built);
		this.built = true;
		Object.assign(P.search.uniforms, uniforms, { gather_tex: { value: ahead }, start_tex: { value: start }, thickness: { value: t }, reach: { value: reach },
			pin_tex: { value: m.pinTexture }, evaluate_now: { value: 0 }, ogc_edge_slack: { value: OGC_EDGE_SLACK * t } });
		m.searchLists(this.lists, P.search, P.more);
		P.search.uniforms.ogc_edge_slack.value = 0;		// the same passes search for the sweeps with the exact sets
		this.passCount += passes + 3;
		if (c.gpuBounds) this.gatherBounds(start, ahead, this.h);
	}
	inSolverUniforms(U) {
		const c = ClothMethod.collision;
		Object.assign(U, { lists: { value: this.lists.array }, thickness: { value: this.thickness() }, reach: { value: this.thickness() }, evaluate_now: { value: 0 },
			ogc_k: { value: c.ogcStiffness }, ogc_friction: { value: c.selfFriction }, ogc_eps: { value: 0.01 * this.h },
			ogc_cap: { value: OGC_EXPLICIT_CAP }, ogc_damping: { value: OGC_EXPLICIT_DAMPING } });		// the explicit methods' (OGC_FORCE)
	}
	inSolverEnd(verlet = false) {
		const m = this.m;
		if (!this.limitVelocity) {
			const u = (value) => ({ value });
			this.limitVelocity = m.pass('#define VELOCITY\n' + S.COLLISION_SELF_LIMIT, { x_tex: u(null), v_tex: u(null), prev_tex: u(null), pin_tex: u(null),
				bound_tex: u(null), max_move: u(1), bounded: u(0), h: u(0), verlet: u(0) });
		}
		const L = this.limitVelocity.uniforms;
		L.x_tex.value = m.state.textures[0]; L.v_tex.value = m.state.textures[1]; L.prev_tex.value = this.ahead.textures[0];
		L.pin_tex.value = m.pinTexture; L.bound_tex.value = this.bound.texture; L.max_move.value = this.maxSpeed * this.h;
		L.bounded.value = ClothMethod.collision.gpuBounds ? 1 : 0; L.h.value = this.h; L.verlet.value = verlet ? 1 : 0;
		m.run(this.limitVelocity, m.spare);
		[m.state, m.spare] = [m.spare, m.state];
		this.passCount++;
	}
	// at a substep's start: its positions, and the pairs gathered again when it is time
	begin() {
		if (this.m.untangling) return;
		const m = this.m, c = ClothMethod.collision;
		this.passes.copy.uniforms.src.value = m.state.textures[0];
		m.run(this.passes.copy, this.from);
		const every = this.every();
		if (c.regather > 0 && ++this.count % every === 0) this.gather(2 * every * this.h);
		this.passCount++;
	}
	// after a substep: the sweeps on the state (x, v); Verlet's in the work
	// targets, the last back into the state with its previous positions
	end() {
		if (this.m.untangling) {		// (#94) untangled instead of the sweeps
			const m = this.m;
			this.passCount += untangleRounds(m, { h: this.h, velocity: true, verlet: this.verlet, x: () => m.state.textures[0], v: () => m.state.textures[1],
				out: () => m.spare, swap: () => { [m.state, m.spare] = [m.spare, m.state]; } });
			return;
		}
		const m = this.m, sweep = this.searchSet().sweep, U = sweep.uniforms;
		U.h.value = this.h;
		U.friction.value = ClothMethod.collision.selfFriction;
		U.max_speed.value = this.maxSpeed;
		U.bound_tex.value = this.bound.texture;		// the last sweep within the bounds (#95)
		U.bounded.value = ClothMethod.collision.gpuBounds ? 1 : 0;
		const prev = m.state.textures[1];
		let src = m.state;
		for (let k = 0; k < this.sweeps; k++) {
			const last = k === this.sweeps - 1;
			U.now_tex.value = src.textures[0];
			U.v_tex.value = src.textures[1];
			U.prev_tex.value = prev;
			U.verlet_first.value = this.verlet && k === 0 ? 1 : 0;
			U.verlet_last.value = this.verlet && last ? 1 : 0;
			U.limit.value = last ? 1 : 0;		// the displacement limit
			const out = !this.verlet || last ? m.spare : this.work[k % 2];
			m.run(sweep, out);
			if (!this.verlet) [m.state, m.spare] = [m.spare, m.state];
			src = this.verlet ? out : m.state;
		}
		if (this.verlet) [m.state, m.spare] = [m.spare, m.state];
		this.passCount += this.sweeps;
		if (ccdOn())		// CCD (#92), with the bounds off: the paths from the substep's start
			this.passCount += selfCcd(m, { start: this.from.texture, h: this.h, spacing: this.spacing, thickness: this.thickness(), maxSpeed: this.maxSpeed,
				velocity: true, verlet: this.verlet, lists: this.lists, x: () => m.state.textures[0], v: () => m.state.textures[1], out: () => m.spare,
				swap: () => { [m.state, m.spare] = [m.spare, m.state]; } });
	}
}

// ---------------------------------------------------------------- GPU Explicit and Semi-implicit Euler, Midpoint, RK4
// The mass-spring cloth with explicit (forward) or semi-implicit (symplectic)
// Euler, midpoint (RK2) or Runge-Kutta (RK4) (#77), as
// demos/common/gpu_explicit.h: per substep one pass for the forces, the
// velocities, the positions and the obstacles
// (shaders/explicit_euler/step.frag; midpoint and RK4: one pass of
// explicit_euler/stage.frag a stage, into the next state to evaluate and the
// running sum, the last into the new state), then the strain-limiting passes
// of GPU Implicit Euler; the state (positions, velocities) two textures of a
// target. core.GridExplicitEuler computes the same on the CPU.
const gpuExplicit = (Reference) => class extends gpuMethod(Reference) {
	constructor(renderer) {
		super(renderer);
		const u = (value) => ({ value });
		const V3 = () => u(new THREE.Vector3());
		const springs = () => ({ x_tex: u(null), v_tex: u(null), pin_tex: u(null), grid: u([1, 1]), rest: V3(), ks: V3(), kd: V3(),
			gravity: V3(), damping: u(0), h: u(0), mouse: V3(), drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: V3() });
		const stage = () => ({ x0_tex: u(null), v0_tex: u(null), sx_tex: u(null), sv_tex: u(null), ch: u(0), w: u(0), read_sum: u(0), last: u(0) });
		this.passes = {
			step: this.pass(S.EXPLICIT_EULER_STEP, { ...springs(), semi_implicit: u(0) }),
			stage: this.pass(S.EXPLICIT_EULER_STAGE, { ...springs(), ...stage() }),
			// with SELF_CONTACTS (#96, OGC's contact model): the forces with the self-contacts, capped for the explicit step
			stepSelf: this.pass(LIST_TEXTURES + '#define SELF_CONTACTS\n' + S.EXPLICIT_EULER_STEP, { ...springs(), semi_implicit: u(0), ...selfForceUniforms() }),
			stageSelf: this.pass(LIST_TEXTURES + '#define SELF_CONTACTS\n' + S.EXPLICIT_EULER_STAGE, { ...springs(), ...stage(), ...selfForceUniforms() }),
			strain: this.pass(S.IMPLICIT_EULER_STRAIN_LIMIT, { x_tex: u(null), v_tex: u(null), pin_tex: u(null), grid: u([1, 1]), rest: V3(), max_stretch: u(1.1), h: u(0) }),
			normals: this.pass(S.COMMON_NORMALS, { x_tex: u(null), grid: u([1, 1]) }),
			copy: this.pass(S.IMPLICIT_EULER_INIT, { src: u(null) }),
		};
		this.vself = new VelocitySelf(this);		// the self-collision on the velocities
		this.implicitContacts = true;		// with OGC's contact model, the self-contacts as forces (#96)
	}
	get name() { return `GPU ${this.integratorName} (GLSL)`; }
	get description() {
		const i = this.solver.integrator;
		if (i === 'midpoint' || i === 'rk4')
			return `Mass-spring cloth, ${i === 'rk4' ? 'classic Runge-Kutta (RK4)' : 'midpoint (RK2)'} in GLSL fragment shaders: ` +
				`one pass for each of its ${i === 'rk4' ? 4 : 2} stages, one for strain limiting.`;
		return `Mass-spring cloth, ${i === 'semi' ? 'semi-implicit (symplectic)' : 'explicit (forward)'} Euler in GLSL fragment shaders: ` +
			'one pass for the forces, the velocities and the positions, one for strain limiting, each writing two textures.';
	}

	solverTextures() { return [this.shownTexture('velocities', this.state, 1, 3, 'v (m/s) at the end of the last substep')]; }

	// two render targets of two textures each (positions, velocities from 0);
	// midpoint: one more for the state its second stage evaluates; RK4: two
	// of four (that state and the running sum), ping-pong
	createState(start) {
		this.targets = [this.target(2), this.target(2)];
		[this.state, this.spare] = this.targets;
		const i = this.solver.integrator;
		this.stages = i === 'rk4' ? [this.target(4), this.target(4)] : i === 'midpoint' ? [this.target(2)] : [];
		this.targets.push(...this.stages);
		this.targets.push(...this.vself.create());
		this.passes.copy.uniforms.src.value = start;
		this.run(this.passes.copy, this.state);
		this.current = { target: this.state, index: 0 };
	}

	gpuStep(dt) {
		const j = this.solver, drag = this.dragState(), substeps = this.effectiveSubsteps(), h = dt / substeps, texel = this.dragTexel(drag);
		const staged = j.integrator === 'midpoint' || j.integrator === 'rk4', rk4 = j.integrator === 'rk4', P = this.passes;
		// with OGC's contact model the self-contacts as forces in the passes (#96): the SELF_CONTACTS passes, no sweeps
		const inSolver = ClothMethod.collision.self && ClothMethod.collision.ogc && !this.untangling && !!this.vself.lists;
		const PS = staged ? (inSolver ? P.stageSelf : P.stage) : (inSolver ? P.stepSelf : P.step), V = PS.uniforms, L = P.strain.uniforms;
		V.pin_tex.value = L.pin_tex.value = this.pinTexture;
		V.grid.value = L.grid.value = [this.width, this.rows];
		V.rest.value.fromArray(j.rest);
		L.rest.value.fromArray(j.rest);
		V.ks.value.fromArray(j.ks);
		V.kd.value.fromArray(j.kd);
		V.gravity.value.fromArray(j.gravity);
		V.damping.value = j.damping;
		V.h.value = L.h.value = h;
		if (!staged) V.semi_implicit.value = j.integrator === 'semi' ? 1 : 0;
		V.mouse.value.set(j.mouse.ks, j.mouse.kd, j.mouse.maxForce);
		V.drag_texel.value.set(texel[0], texel[1]);
		V.drag_target.value.fromArray(drag.target);
		L.max_stretch.value = j.maxStretch;
		const o = this.sceneObstacles(dt, j.friction);
		setObstacles(V, o);
		V.held_tex.value = this.heldTexture;
		// the stages (stage.frag): the next state at x0 + ch k, the sum + w k
		// (RK4) or the new state x0 + w k (midpoint's second stage)
		const count = rk4 ? 4 : 2, ch = [h / 2, h / 2, h, 0], w = rk4 ? [h / 6, h / 3, h / 3, h / 6] : [0, h];
		const vs = inSolver ? null : this.velocitySelf(dt, h, false);		// the self-collision on the velocities, or null
		if (inSolver) this.vself.inSolverFrame(h);
		for (let s = 0; s < substeps; s++) {
			vs?.begin();
			if (inSolver) {		// the self-contacts' pairs ahead, into the forces
				this.vself.inSolverBegin();
				this.vself.inSolverUniforms(V);
			}
			V.held_time.value = (o.time || 0) + (s + 1) * h;		// the held particles at the substep's end
			if (!staged) {
				V.x_tex.value = this.state.textures[0]; V.v_tex.value = this.state.textures[1];
				this.run(PS, this.spare);
			} else {
				const [x0, v0] = this.state.textures;
				V.x0_tex.value = x0; V.v0_tex.value = v0;
				for (let k = 0; k < count; k++) {
					const last = k === count - 1, input = this.stages[(k + 1) % this.stages.length];		// what the last stage wrote
					V.x_tex.value = k === 0 ? x0 : input.textures[0];
					V.v_tex.value = k === 0 ? v0 : input.textures[1];
					V.sx_tex.value = rk4 && k > 0 ? input.textures[2] : this.pinTexture;		// unread without a sum
					V.sv_tex.value = rk4 && k > 0 ? input.textures[3] : this.pinTexture;
					V.ch.value = ch[k]; V.w.value = w[k];
					V.read_sum.value = rk4 && k > 0 ? 1 : 0;
					V.last.value = last ? 1 : 0;
					this.run(PS, last ? this.spare : this.stages[k % this.stages.length]);
				}
			}
			[this.state, this.spare] = [this.spare, this.state];
			for (let pass = 0; j.strainLimit && pass < j.strainPasses; pass++) {
				L.x_tex.value = this.state.textures[0]; L.v_tex.value = this.state.textures[1];
				this.run(this.passes.strain, this.spare);
				[this.state, this.spare] = [this.spare, this.state];
			}
			vs?.end();
			if (inSolver) this.vself.inSolverEnd();		// the bounds
		}
		this.current = { target: this.state, index: 0 };
	}

	makeReference() {
		const ref = new GpuExplicitReference(this.solver.integrator);
		for (const key of ['substeps', 'autoSubsteps', 'strainLimit', 'maxStretch']) ref[key] = this[key];
		ref.solver.strainPasses = this.solver.strainPasses;
		Object.assign(ref.stiffness, this.stiffness);
		ref.forces = { gravity: this.forces.gravity.slice(), damping: this.forces.damping };
		Object.assign(ref.mouseSpring, this.mouseSpring);
		return ref;
	}
};
export class GpuExplicitEuler extends gpuExplicit(GpuExplicitReference) {}
export class GpuSemiImplicitEuler extends gpuExplicit(GpuSemiImplicitReference) {}
export class GpuMidpoint extends gpuExplicit(GpuMidpointReference) {}
export class GpuRK4 extends gpuExplicit(GpuRK4Reference) {}

// ---------------------------------------------------------------- GPU implicit solves
// What GPU Implicit Euler and the methods on its passes share
// (demos/common/gpu_implicit.h): the conjugate gradients' start and update,
// the integration with the obstacles and the copy of the start state; the
// state (x, v) twice, b, u, the solver's x, r, p twice and the reduction
// down to one texel (into m.targets); then the start state copied in.
function implicitSolverPasses(m) {
	const u = (value) => ({ value });
	return {
		start: m.pass(S.LINEAR_ALGEBRA_CG_START, { b_tex: u(null), u_tex: u(null), v_tex: u(null), pin_tex: u(null) }),
		update: m.pass(S.LINEAR_ALGEBRA_CG_UPDATE, { x_tex: u(null), r_tex: u(null), p_tex: u(null), u_tex: u(null), sums: u(null), norms: u(null), tol2: u(0) }),
		integrate: m.pass(S.IMPLICIT_EULER_INTEGRATE, { x_tex: u(null), v_tex: u(null), pin_tex: u(null), h: u(0),
			drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: u(new THREE.Vector3()) }),
		copy: m.pass(S.IMPLICIT_EULER_INIT, { src: u(null) }),
	};
}
function implicitSolverState(m) {
	m.state = m.target(2); m.spare = m.target(2);
	m.b = m.target(); m.u = m.target();
	m.cg = [m.target(3), m.target(3)];
	m.norms = m.target(1, 1, 1);
	m.targets = [m.state, m.spare, m.b, m.u, ...m.cg, m.norms, ...m.makeReduction()];
}
function implicitSolverStart(m, start) {
	m.passes.copy.uniforms.src.value = start;
	m.run(m.passes.copy, m.state);
	m.current = { target: m.state, index: 0 };
}

// ---------------------------------------------------------------- GPU Implicit Euler
// With 'fem' (GpuCorotatedFem, #52), GPU Corotated FEM as
// demos/common/gpu_implicit.h: fem/rotation.frag finds each triangle's
// rotation once a substep (one render target of four textures), and b.frag
// and multiply.frag compiled with FEM add the corotated membranes
// (fem/membrane.glsl) from the rest shape's textures (core.gridTriangleRests);
// the bending springs alone, no strain limiting. On the soft body (#81,
// GpuCorotatedFem with the scene's soft body) the body's tetrahedra instead,
// as gpu_implicit.h's CreateTets: the particles a texel each (bodyColumns),
// the tetrahedra a texel each too (their corners, Dm^-1's columns with the
// volume), fem/tet_rotation.frag each one's rotation (a tet-sized target of
// three textures), b.frag and multiply.frag compiled with TETS, each particle
// gathering its tetrahedra from an index list (core.ListCorotatedFem is the
// same on the CPU).
export class GpuImplicit extends gpuMethod(GpuImplicitReference) {
	constructor(renderer, fem = false, esic = false) {
		super(renderer);
		this.useFem(fem);
		this.useEsic(esic);
		const u = (value) => ({ value });
		const V3 = () => u(new THREE.Vector3());
		const springs = () => ({ grid: u([1, 1]), rest: V3(), ks: V3(), kd: V3(), mouse: V3(), h: u(0),
			drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: V3(), pin_tex: u(null), x_tex: u(null) });
		this.passes = {
			b: this.pass(S.IMPLICIT_EULER_B, { ...springs(), v_tex: u(null), gravity: V3(), damping: u(0) }),
			multiply: this.pass(S.IMPLICIT_EULER_MULTIPLY, { ...springs(), w_tex: u(null) }),
			...implicitSolverPasses(this),
			strain: this.pass(S.IMPLICIT_EULER_STRAIN_LIMIT, { x_tex: u(null), v_tex: u(null), pin_tex: u(null), grid: u([1, 1]), rest: V3(), max_stretch: u(1.1), h: u(0) }),
			normals: this.pass(S.COMMON_NORMALS, { x_tex: u(null), grid: u([1, 1]) }),
		};
		// with SELF_CONTACTS (#96, OGC's contact model): b and A with the self-contacts (the lists, OGC's energy; v_tex for A's friction)
		const inSolver = () => ({ lists: u(null), thickness: u(0.01), reach: u(0.01), evaluate_now: u(0), ogc_k: u(1e4), ogc_friction: u(0), ogc_eps: u(1e-4) });
		const SELF = LIST_TEXTURES + '#define SELF_CONTACTS\n';
		this.passes.bSelf = this.pass(SELF + S.IMPLICIT_EULER_B, { ...springs(), v_tex: u(null), gravity: V3(), damping: u(0), ...inSolver() });
		this.passes.multiplySelf = this.pass(SELF + S.IMPLICIT_EULER_MULTIPLY, { ...springs(), w_tex: u(null), v_tex: u(null), ...inSolver() });
		if (fem) {		// the membranes' textures and Lame parameters; the product's damping (alpha, beta)
			const membranes = () => ({ tri0_tex: u(null), tri1_tex: u(null), area_tex: u(null), rot00_tex: u(null), rot01_tex: u(null),
				rot10_tex: u(null), rot11_tex: u(null), lame: u(new THREE.Vector2()) });
			const P = this.passes;
			P.b = this.pass('#define FEM\n' + S.IMPLICIT_EULER_B, { ...springs(), v_tex: u(null), gravity: V3(), damping: u(0), ...membranes() });
			P.multiply = this.pass('#define FEM\n' + S.IMPLICIT_EULER_MULTIPLY, { ...springs(), w_tex: u(null), ...membranes(), damping: u(new THREE.Vector2()) });
			P.bSelf = this.pass(SELF + '#define FEM\n' + S.IMPLICIT_EULER_B, { ...springs(), v_tex: u(null), gravity: V3(), damping: u(0), ...membranes(), ...inSolver() });
			P.multiplySelf = this.pass(SELF + '#define FEM\n' + S.IMPLICIT_EULER_MULTIPLY, { ...springs(), w_tex: u(null), v_tex: u(null), ...membranes(),
				damping: u(new THREE.Vector2()), ...inSolver() });
			P.rotation = this.pass(S.FEM_ROTATION, { x_tex: u(null), tri0_tex: u(null), tri1_tex: u(null), grid: u([1, 1]) });
			// the soft body's: its tetrahedra's textures, Lame parameters and lists
			const tets = () => ({ rest_tex: u(null), tets_heads_tex: u(null), tets_items_tex: u(null), tet_tex: u(null), dm0_tex: u(null), dm1_tex: u(null),
				dm2_tex: u(null), rot0_tex: u(null), rot1_tex: u(null), rot2_tex: u(null), lame: u(new THREE.Vector2()) });
			P.bTets = this.pass('#define TETS\n' + S.IMPLICIT_EULER_B, { ...springs(), v_tex: u(null), gravity: V3(), damping: u(0), ...tets() });
			P.multiplyTets = this.pass('#define TETS\n' + S.IMPLICIT_EULER_MULTIPLY, { ...springs(), w_tex: u(null), ...tets(), damping: u(new THREE.Vector2()) });
			P.tetRotation = this.pass(S.FEM_TET_ROTATION, { x_tex: u(null), tet_tex: u(null), dm0_tex: u(null), dm1_tex: u(null), dm2_tex: u(null),
				grid: u([1, 1]), tet_count: u(0) });
		}
		if (esic) {		// GPU ESIC's passes (demos/common/gpu_implicit.h's CreateEsic)
			const P = this.passes, edges = () => ({ grid: u([1, 1]), L: u(0), x_tex: u(null) });
			P.predict = this.pass(S.ESIC_PREDICT, { x_tex: u(null), v_tex: u(null), pin_tex: u(null), h: u(0),
				drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: V3() });
			P.constraints = this.pass(S.ESIC_CONSTRAINTS, edges());
			P.gather = this.pass(S.ESIC_GATHER, { ...edges(), w_tex: u(null), pin_tex: u(null), apply: u(0) });
			P.edgeMultiply = this.pass(S.ESIC_MULTIPLY, { ...edges(), g_tex: u(null), w_tex: u(null), pin_tex: u(null), regularization: u(0) });
			P.velocity = this.pass(S.ESIC_VELOCITY, { x_tex: u(null), xj_tex: u(null), pin_tex: u(null), h: u(0) });
		}
		this.vself = new VelocitySelf(this);		// the self-collision on the velocities
		this.implicitContacts = true;		// with OGC's contact model, the self-contacts in the implicit step (#96)
	}
	get name() { return this.solver.fem ? 'GPU Corotated FEM (GLSL)' : this.solver.esic ? 'GPU ESIC (GLSL)' : 'GPU Implicit Euler (GLSL)'; }
	// the soft body: a texel a particle, row by row (gpuMethod's initSolver)
	get bodyColumns() { return this.softBody() ? 16 : 0; }
	get description() {
		if (this.solver.esic)
			return 'Inextensible cloth by fast projection (Goldenthal et al., SIGGRAPH 2007) in GLSL fragment shaders: the structural edges constraints, the ' +
				'soft springs in GPU Implicit Euler\'s step, then Newton projections, each (dC W dC^T) y = C by matrix-free conjugate gradients (two passes a ' +
				'product: W dC^T p at the particles, dC of it at the edges).';
		if (this.solver.fem)
			return 'Corotated linear finite elements in GLSL fragment shaders, on the GPU implicit Euler of Rodriguez-Navarro and Susin (VRIPHYS 2006): ' +
				'the cloth\'s triangles as membranes (Etzmuss et al. 2003) or the soft body\'s tetrahedra (Mueller et al. 2002; each particle gathers its ' +
				'tetrahedra from an index texture); each element\'s rotation once a step, conjugate gradients on the GPU.';
		return 'Mass-spring cloth, backward Euler in GLSL fragment shaders, conjugate gradients on the GPU (Rodriguez-Navarro and Susin, VRIPHYS 2006): ' +
			'per iteration one pass for A p, one reduction of four dot products, one update into three textures.';
	}

	solverTextures() {
		const k = (this.softBody() ? this.body.iterations : this.solver.iterations) % 2;		// the last iteration's x, r, p
		const tets = this.softBody() ? [
			this.shownTexture('R (column 0)', this.tetRot, 0, 3, 'each tetrahedron\'s rotation, its first column'),
		] : [];
		return [...tets,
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
		implicitSolverState(this);
		if (this.softBody()) {		// the tetrahedra (a texel each), the rest positions, the lists; the rotations
			const t = this.twin, w = this.width, nt = t.numTets, rows = Math.max(1, Math.ceil(nt / w)), n = this.width * this.height;
			const corners = new Float32Array(4 * w * rows), dm = [0, 1, 2].map(() => new Float32Array(4 * w * rows)), rest = new Float32Array(4 * n);
			for (let k = 0; k < nt; k++) {
				for (let q = 0; q < 4; q++) corners[4 * k + q] = t.corners[4 * k + q];
				for (let q = 0; q < 3; q++) dm[q].set([t.dmInv[k][q], t.dmInv[k][3 + q], t.dmInv[k][6 + q], q === 0 ? t.volume[k] : 0], 4 * k);		// column q
			}
			for (let i = 0; i < this.particles.n; i++) rest.set([t.rest.x[i], t.rest.y[i], t.rest.z[i], 0], 4 * i);
			for (const x of this.tetTextures || []) x.dispose();
			const texture = (array, h) => {
				const x = new THREE.DataTexture(array, w, h, THREE.RGBAFormat, THREE.FloatType);
				x.needsUpdate = true;
				return x;
			};
			this.tetLists = this.indexLists(t.lists.map((l) => l.map((it) => [it.tet, it.corner, 0, 0])));
			this.tetTextures = [texture(corners, rows), ...dm.map((d) => texture(d, rows)), texture(rest, this.height), this.tetLists.heads, this.tetLists.items];
			this.tetRot = this.target(3, w, rows);
			this.tetRows = rows;
			this.targets.push(this.tetRot);
		} else this.targets.push(...this.vself.create());
		if (this.solver.esic) {		// GPU ESIC: the projected positions (ping-pong), W dC^T w, zeros
			this.xp = [this.target(), this.target()];
			this.esicG = this.target();
			this.zero = this.target();
			this.targets.push(...this.xp, this.esicG, this.zero);
		}
		if (this.solver.fem && !this.softBody()) {		// the rest shape (the cloth as it is made) and the rotations
			const n = this.width * this.height, layers = this.rows > 0 ? this.height / this.rows : 1;
			const g = gridTriangleRests(this.particles, this.width, this.rows, layers), t0 = new Float32Array(4 * n), t1 = new Float32Array(4 * n), a = new Float32Array(4 * n);
			for (let k = 0; k < n && k < this.particles.n; k++) {
				for (let c = 0; c < 4; c++) { t0[4 * k + c] = g.tri[8 * k + c]; t1[4 * k + c] = g.tri[8 * k + 4 + c]; }
				a[4 * k] = g.area[2 * k]; a[4 * k + 1] = g.area[2 * k + 1];
			}
			for (const t of this.restTextures || []) t.dispose();
			this.restTextures = [t0, t1, a].map((arr) => {
				const t = new THREE.DataTexture(arr, this.width, this.height, THREE.RGBAFormat, THREE.FloatType);
				t.needsUpdate = true;
				return t;
			});
			this.rot = this.target(4);
			this.targets.push(this.rot);
		}
		implicitSolverStart(this, start);
	}

	gpuStep(dt) {
		if (this.softBody()) { this.bodyStep(dt); return; }
		const j = this.solver, drag = this.dragState(), h = dt / this.substeps, texel = this.dragTexel(drag), P = this.passes;
		// with OGC's contact model the self-contacts in the implicit step (#96): the SELF_CONTACTS passes, no sweeps
		const inSolver = ClothMethod.collision.self && ClothMethod.collision.ogc && !this.untangling && !!this.vself.lists;
		const PB = inSolver ? P.bSelf : P.b, PM = inSolver ? P.multiplySelf : P.multiply;
		for (const U of [PB.uniforms, PM.uniforms]) {
			U.grid.value = [this.width, this.rows];
			U.rest.value.fromArray(j.rest);
			U.ks.value.set(j.ksOf(0), j.ksOf(1), j.ksOf(2));		// (GPU ESIC: no structural springs; 'fem' sets them again below)
			U.kd.value.set(j.kdOf(0), j.kdOf(1), j.kdOf(2));
			U.mouse.value.set(j.mouse.ks, j.mouse.kd, j.mouse.maxForce);
			U.h.value = h;
			U.drag_texel.value.set(texel[0], texel[1]);
			U.drag_target.value.fromArray(drag.target);
			U.pin_tex.value = this.pinTexture;
		}
		PB.uniforms.gravity.value.fromArray(j.gravity);
		PB.uniforms.damping.value = j.damping;
		const fem = j.fem;
		if (fem) {
			const lame = lameFromYoung(j.young, j.poisson, true);
			for (const U of [PB.uniforms, PM.uniforms]) {
				U.ks.value.set(j.ksOf(0), j.ksOf(1), j.ksOf(2));
				U.kd.value.set(j.kdOf(0), j.kdOf(1), j.kdOf(2));
				U.lame.value.set(lame.mu, lame.lambda);
				[U.tri0_tex.value, U.tri1_tex.value, U.area_tex.value] = this.restTextures;
				[U.rot00_tex.value, U.rot01_tex.value, U.rot10_tex.value, U.rot11_tex.value] = this.rot.textures;
			}
			PM.uniforms.damping.value.set(j.massDamping, j.stiffnessDamping);
			const R = P.rotation.uniforms;
			R.grid.value = [this.width, this.rows];
			[R.tri0_tex.value, R.tri1_tex.value] = this.restTextures;
		}
		P.start.uniforms.pin_tex.value = this.pinTexture;
		P.update.uniforms.tol2.value = j.tolerance * j.tolerance;
		P.update.uniforms.norms.value = this.norms.texture;
		P.update.uniforms.sums.value = this.reductionResult();
		const I = P.integrate.uniforms, S = P.strain.uniforms;
		I.pin_tex.value = S.pin_tex.value = this.pinTexture;
		I.h.value = S.h.value = h;
		I.drag_texel.value.set(texel[0], texel[1]);
		I.drag_target.value.fromArray(drag.target);
		const o = this.sceneObstacles(dt, j.friction);
		setObstacles(I, o);
		I.held_tex.value = this.heldTexture;
		S.grid.value = [this.width, this.rows];
		S.rest.value.fromArray(j.rest);
		S.max_stretch.value = j.maxStretch;

		const vs = inSolver ? null : this.velocitySelf(dt, h, false);		// the self-collision on the velocities, or null
		if (inSolver) this.vself.inSolverFrame(h);
		for (let s = 0; s < this.substeps; s++) {
			vs?.begin();
			if (inSolver) {		// the self-contacts' pairs ahead, into b's and A's passes
				this.vself.inSolverBegin();
				this.vself.inSolverUniforms(PB.uniforms);
				this.vself.inSolverUniforms(PM.uniforms);
			}
			const x = this.state.textures[0], v = this.state.textures[1];
			if (inSolver) PM.uniforms.v_tex.value = v;
			if (fem) {		// the triangles' rotations
				P.rotation.uniforms.x_tex.value = x;
				this.run(P.rotation, this.rot);
			}
			PB.uniforms.x_tex.value = x; PB.uniforms.v_tex.value = v;
			this.run(PB, this.b);
			const M = PM.uniforms;
			M.x_tex.value = x; M.w_tex.value = v;
			this.run(PM, this.u);
			let k = 0;
			P.start.uniforms.b_tex.value = this.b.texture; P.start.uniforms.u_tex.value = this.u.texture; P.start.uniforms.v_tex.value = v;
			this.run(P.start, this.cg[k]);
			this.reduceTo(1, this.cg[k].textures[1], this.b.texture, null, this.norms);
			for (let it = 0; it < j.iterations; it++) {
				const cg = this.cg[k].textures;
				M.w_tex.value = cg[2];
				this.run(PM, this.u);
				this.reduceTo(0, cg[1], cg[2], this.u.texture, null);
				const U = P.update.uniforms;
				U.x_tex.value = cg[0]; U.r_tex.value = cg[1]; U.p_tex.value = cg[2]; U.u_tex.value = this.u.texture;
				this.run(P.update, this.cg[1 - k]);
				k = 1 - k;
			}
			let vNew = this.cg[k].textures[0];
			if (j.esic) vNew = this.esicProject(x, vNew, h, texel, drag);		// GPU ESIC: v = (x_j - x) / h
			I.x_tex.value = x; I.v_tex.value = vNew;
			I.held_time.value = (o.time || 0) + (s + 1) * h;		// the held particles at the substep's end
			this.run(P.integrate, this.spare);
			[this.state, this.spare] = [this.spare, this.state];
			for (let pass = 0; j.strainLimit && !fem && !j.esic && pass < j.strainPasses; pass++) {
				S.x_tex.value = this.state.textures[0]; S.v_tex.value = this.state.textures[1];
				this.run(P.strain, this.spare);
				[this.state, this.spare] = [this.spare, this.state];
			}
			vs?.end();
			if (inSolver) this.vself.inSolverEnd();		// the bounds
		}
		this.current = { target: this.state, index: 0 };
	}

	// GPU ESIC (as gpu_implicit.h's Run): x_0 = x + h v~ (v the soft springs'
	// step), 'newtonIterations' projections, each C, the conjugate gradients
	// on (dC W dC^T) y = C from 0 (each product gather.frag and
	// multiply.frag), x_j+1 = x_j - W dC^T y; the velocities (x_j - x) / h
	// into b, which it returns
	esicProject(x, v, h, texel, drag) {
		const j = this.solver, P = this.passes, L = j.esicLength(), U = P.update.uniforms;
		for (const p of [P.constraints, P.gather, P.edgeMultiply]) { p.uniforms.grid.value = [this.width, this.rows]; p.uniforms.L.value = L; }
		const Pr = P.predict.uniforms;
		Pr.x_tex.value = x; Pr.v_tex.value = v; Pr.pin_tex.value = this.pinTexture; Pr.h.value = h;
		Pr.drag_texel.value.set(texel[0], texel[1]); Pr.drag_target.value.fromArray(drag.target);
		this.run(P.predict, this.xp[0]);
		let xk = 0;
		U.tol2.value = j.projectionTolerance * j.projectionTolerance;
		const G = P.gather.uniforms, M = P.edgeMultiply.uniforms, St = P.start.uniforms;
		G.pin_tex.value = this.pinTexture;
		for (let it = 0; it < j.newtonIterations; it++) {
			const xj = this.xp[xk].texture;
			P.constraints.uniforms.x_tex.value = xj;
			this.run(P.constraints, this.b);
			let e = 0;		// from y = 0: r = C, p = C
			St.b_tex.value = this.b.texture; St.u_tex.value = this.zero.texture; St.v_tex.value = this.zero.texture; St.pin_tex.value = this.zero.texture;
			this.run(P.start, this.cg[e]);
			this.reduceTo(1, this.cg[e].textures[1], this.b.texture, null, this.norms);
			G.x_tex.value = xj; M.x_tex.value = xj; M.g_tex.value = this.esicG.texture; M.pin_tex.value = this.pinTexture; M.regularization.value = j.esicRegularization;
			for (let c = 0; c < j.projectionIterations; c++) {
				const cg = this.cg[e].textures;
				G.apply.value = 0; G.w_tex.value = cg[2]; M.w_tex.value = cg[2];
				this.run(P.gather, this.esicG);
				this.run(P.edgeMultiply, this.u);
				this.reduceTo(0, cg[1], cg[2], this.u.texture, null);
				U.x_tex.value = cg[0]; U.r_tex.value = cg[1]; U.p_tex.value = cg[2]; U.u_tex.value = this.u.texture;
				this.run(P.update, this.cg[1 - e]);
				e = 1 - e;
			}
			G.apply.value = 1; G.w_tex.value = this.cg[e].textures[0];
			this.run(P.gather, this.xp[1 - xk]);
			xk = 1 - xk;
		}
		U.tol2.value = j.tolerance * j.tolerance;
		St.pin_tex.value = this.pinTexture;
		const V = P.velocity.uniforms;
		V.x_tex.value = x; V.xj_tex.value = this.xp[xk].texture; V.pin_tex.value = this.pinTexture; V.h.value = h;
		this.run(P.velocity, this.b);
		return this.b.texture;
	}

	// the soft body's step: the tetrahedra's rotations, then b, the conjugate
	// gradients and the positions as gpuStep's, with the TETS passes
	bodyStep(dt) {
		this.syncSolver();
		const t = this.twin, P = this.passes, R = P.tetRotation.uniforms;
		const lame = lameFromYoung(t.young, t.poisson), [tet, dm0, dm1, dm2, rest, heads, items] = this.tetTextures;
		R.grid.value = [this.width, this.rows];
		R.tet_count.value = t.numTets;
		R.tet_tex.value = tet; R.dm0_tex.value = dm0; R.dm1_tex.value = dm1; R.dm2_tex.value = dm2;
		this.matrixFreeStep(dt, {
			B: P.bTets, M: P.multiplyTets, substeps: this.body.substeps, iterations: t.iterations, tolerance: t.tolerance, friction: t.friction,
			massDamping: t.massDamping, stiffnessDamping: t.stiffnessDamping, mouse: t.mouse, gravity: this.forces.gravity,
			bind: (U) => {
				U.lame.value.set(lame.mu, lame.lambda);
				U.rest_tex.value = rest; U.tets_heads_tex.value = heads; U.tets_items_tex.value = items; U.tet_tex.value = tet;
				U.dm0_tex.value = dm0; U.dm1_tex.value = dm1; U.dm2_tex.value = dm2;
				[U.rot0_tex.value, U.rot1_tex.value, U.rot2_tex.value] = this.tetRot.textures;
			},
			rotate: (x) => { R.x_tex.value = x; this.run(P.tetRotation, this.tetRot); },
		});
	}
	// a step of the matrix-free variants (TETS, CELLS) of b.frag and
	// multiply.frag (c.B, c.M): each substep c.rotate(x), b, the conjugate
	// gradients, the positions and the obstacles; c.bind(U) sets each pass's
	// own uniforms (once a step, and again before each substep if c.rebind);
	// c.self: GPU self-collision on the velocities; c.gravity (m/s^2)
	// c.BSelf, c.MSelf: those passes with SELF_CONTACTS, for the self-contacts
	// in the step with OGC's contact model (#96; then no sweeps)
	matrixFreeStep(dt, c) {
		const drag = this.dragState(), h = dt / c.substeps, texel = this.dragTexel(drag), P = this.passes;
		const inSolver = !!(c.self && c.BSelf && ClothMethod.collision.self && ClothMethod.collision.ogc && !this.untangling && this.vself && this.vself.lists);
		const PB = inSolver ? c.BSelf : c.B, PM = inSolver ? c.MSelf : c.M;
		const B = PB.uniforms, M = PM.uniforms;
		for (const U of [B, M]) {
			U.grid.value = [this.width, this.rows];
			U.mouse.value.set(c.mouse.ks, c.mouse.kd, c.mouse.maxForce);
			U.h.value = h;
			U.drag_texel.value.set(texel[0], texel[1]);
			U.drag_target.value.fromArray(drag.target);
			U.pin_tex.value = this.pinTexture;
			c.bind(U);
		}
		B.gravity.value.fromArray(c.gravity);
		B.damping.value = 0;
		M.damping.value.set(c.massDamping, c.stiffnessDamping);
		P.start.uniforms.pin_tex.value = this.pinTexture;
		P.update.uniforms.tol2.value = c.tolerance * c.tolerance;
		P.update.uniforms.norms.value = this.norms.texture;
		P.update.uniforms.sums.value = this.reductionResult();
		const I = P.integrate.uniforms;
		I.pin_tex.value = this.pinTexture;
		I.h.value = h;
		I.drag_texel.value.set(texel[0], texel[1]);
		I.drag_target.value.fromArray(drag.target);
		const o = this.sceneObstacles(dt, c.friction);
		setObstacles(I, o);
		I.held_tex.value = this.heldTexture;
		const vs = c.self && !inSolver ? this.velocitySelf(dt, h, false) : null;		// the self-collision on the velocities, or null
		if (inSolver) this.vself.inSolverFrame(h);
		for (let s = 0; s < c.substeps; s++) {
			vs?.begin();
			if (inSolver) {		// the self-contacts' pairs ahead, into b's and A's passes
				this.vself.inSolverBegin();
				this.vself.inSolverUniforms(B);
				this.vself.inSolverUniforms(M);
			}
			const x = this.state.textures[0], v = this.state.textures[1];
			if (inSolver) M.v_tex.value = v;
			c.rotate(x);
			if (c.rebind) for (const U of [B, M]) c.bind(U);
			B.x_tex.value = x; B.v_tex.value = v;
			this.run(PB, this.b);
			M.x_tex.value = x; M.w_tex.value = v;
			this.run(PM, this.u);
			let k = 0;
			P.start.uniforms.b_tex.value = this.b.texture; P.start.uniforms.u_tex.value = this.u.texture; P.start.uniforms.v_tex.value = v;
			this.run(P.start, this.cg[k]);
			this.reduceTo(1, this.cg[k].textures[1], this.b.texture, null, this.norms);
			for (let it = 0; it < c.iterations; it++) {
				const cg = this.cg[k].textures;
				M.w_tex.value = cg[2];
				this.run(PM, this.u);
				this.reduceTo(0, cg[1], cg[2], this.u.texture, null);
				const U = P.update.uniforms;
				U.x_tex.value = cg[0]; U.r_tex.value = cg[1]; U.p_tex.value = cg[2]; U.u_tex.value = this.u.texture;
				this.run(P.update, this.cg[1 - k]);
				k = 1 - k;
			}
			I.x_tex.value = x; I.v_tex.value = this.cg[k].textures[0];
			I.held_time.value = (o.time || 0) + (s + 1) * h;
			this.run(P.integrate, this.spare);
			[this.state, this.spare] = [this.spare, this.state];
			vs?.end();
			if (inSolver) this.vself.inSolverEnd();		// the bounds
		}
		this.current = { target: this.state, index: 0 };
	}

	makeReference() {
		const ref = new GpuImplicitReference();
		ref.useFem(this.solver.fem);
		ref.useEsic(this.solver.esic);
		Object.assign(ref.body, this.body);
		for (const key of ['substeps', 'strainLimit', 'maxStretch']) ref[key] = this[key];
		for (const key of ['iterations', 'tolerance', 'strainPasses', 'young', 'poisson', 'massDamping', 'stiffnessDamping', 'esicStrain', 'newtonIterations',
			'projectionIterations', 'projectionTolerance', 'esicRegularization']) ref.solver[key] = this.solver[key];
		Object.assign(ref.stiffness, this.stiffness);
		ref.forces = { gravity: this.forces.gravity.slice(), damping: this.forces.damping };
		Object.assign(ref.mouseSpring, this.mouseSpring);
		return ref;
	}
}

// GPU Corotated FEM (#52): GpuImplicit with 'fem'
export class GpuCorotatedFem extends GpuImplicit {
	constructor(renderer) { super(renderer, true); }
}
// GPU ESIC (#99): GpuImplicit with 'esic', inextensible cloth by fast projection
export class GpuEsic extends GpuImplicit {
	constructor(renderer) { super(renderer, false, true); }
}

// ---------------------------------------------------------------- GPU IMEX
// Implicit-explicit integration (#77), as demos/common/gpu_imex.h: per
// substep the forces (shaders/imex/forces.frag), the springs' damping in 12
// passes (imex/damping.frag), the filter A y = f by GPU Implicit Euler's
// conjugate gradients with imex/multiply.frag, the corrector's sums
// (imex/moments.frag, the reductions) and rotation (imex/rotation.frag), then
// imex/integrate.frag and strain limiting. core.GridImex computes the same
// on the CPU.
export class GpuImex extends gpuMethod(GpuImexReference) {
	constructor(renderer) {
		super(renderer);
		const u = (value) => ({ value });
		const V3 = () => u(new THREE.Vector3());
		const integrateUniforms = () => ({ x_tex: u(null), v_tex: u(null), y_tex: u(null), pin_tex: u(null), rot_tex: u(null), h: u(0),
			correct: u(1), drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: V3() });
		this.passes = {
			forces: this.pass(S.IMEX_FORCES, { x_tex: u(null), v_tex: u(null), pin_tex: u(null), grid: u([1, 1]), rest: V3(), ks: V3(), kd: V3(),
				gravity: V3(), damping: u(0), mouse: V3(), drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: V3() }),
			damping: this.pass(S.IMEX_DAMPING, { x_tex: u(null), v_tex: u(null), pin_tex: u(null), grid: u([1, 1]), dir: u(new THREE.Vector3()),
				group: u(0), k: u(0), h: u(0) }),
			multiply: this.pass(S.IMEX_MULTIPLY, { w_tex: u(null), pin_tex: u(null), grid: u([1, 1]), ks: V3(), h: u(0) }),
			start: this.pass(S.LINEAR_ALGEBRA_CG_START, { b_tex: u(null), u_tex: u(null), v_tex: u(null), pin_tex: u(null) }),
			update: this.pass(S.LINEAR_ALGEBRA_CG_UPDATE, { x_tex: u(null), r_tex: u(null), p_tex: u(null), u_tex: u(null), sums: u(null), norms: u(null), tol2: u(0) }),
			moments: this.pass(S.IMEX_MOMENTS, { x_tex: u(null), y_tex: u(null), b_tex: u(null), pin_tex: u(null), mass_tex: u(null), h: u(0),
				pivot_mode: u(0), pivot: u(new THREE.Vector3()) }),
			rotation: this.pass(S.IMEX_ROTATION, { mass_tex: u(null), l_tex: u(null), diag_tex: u(null), off_tex: u(null),
				pivot_mode: u(0), pivot: u(new THREE.Vector3()), axis: u(new THREE.Vector3()) }),
			integrate: this.pass(S.IMEX_INTEGRATE, integrateUniforms()),
			// with SELF_CONTACTS (#96, OGC's contact model): the self-contacts before x, each particle's own block
			integrateSelf: this.pass(LIST_TEXTURES + '#define SELF_CONTACTS\n' + S.IMEX_INTEGRATE, { ...integrateUniforms(), lists: u(null), thickness: u(0.01),
				reach: u(0.01), evaluate_now: u(0), ogc_k: u(1e4), ogc_friction: u(0), ogc_eps: u(1e-4) }),
			strain: this.pass(S.IMPLICIT_EULER_STRAIN_LIMIT, { x_tex: u(null), v_tex: u(null), pin_tex: u(null), grid: u([1, 1]), rest: V3(), max_stretch: u(1.1), h: u(0) }),
			normals: this.pass(S.COMMON_NORMALS, { x_tex: u(null), grid: u([1, 1]) }),
			copy: this.pass(S.IMPLICIT_EULER_INIT, { src: u(null) }),
		};
		this.vself = new VelocitySelf(this);		// the self-collision on the velocities
		this.implicitContacts = true;		// with OGC's contact model, the self-contacts in the step (#96)
	}
	get name() { return 'GPU IMEX (GLSL)'; }
	get description() {
		return 'Mass-spring cloth, implicit-explicit (Desbrun, Schröder and Barr 1999) in GLSL fragment shaders: the forces filtered through ' +
			'M + h² L by conjugate gradients, the springs\' damping exactly in 12 passes, the rotation the filter adds removed.';
	}

	solverTextures() {
		return [
			this.shownTexture('velocities', this.current.target, 1, 3, 'v (m/s) at the end of the last substep'),
			this.shownTexture('f', this.b, 0, 3, 'the forces, the filter\'s right-hand side'),
			this.shownTexture('y', this.cg[this.last], 0, 3, 'the filtered force per kg, A y = f'),
		];
	}

	// the state (positions, velocities) twice, two velocity textures, f and
	// m x (two textures), u, the solver's y, r, p twice, the corrector's
	// moments (three textures) and its 1 x 1 sums, the rotation (2 x 1), the reduction
	createState(start) {
		this.state = this.target(2); this.spare = this.target(2);
		this.vel = [this.target(), this.target()];		// the damping passes' velocities
		this.forcesOut = this.target(2); this.b = this.forcesOut;		// f, (m x, m)
		this.u = this.target();
		this.cg = [this.target(3), this.target(3)];
		this.moments = this.target(3);
		this.sums = { mass: this.target(1, 1, 1), l: this.target(1, 1, 1), diag: this.target(1, 1, 1), off: this.target(1, 1, 1) };
		this.norms = this.target(1, 1, 1);
		this.rot = this.target(1, 2, 1);
		this.last = 0;
		this.targets = [this.state, this.spare, ...this.vel, this.forcesOut, this.u, ...this.cg, this.moments, ...Object.values(this.sums), this.norms, this.rot,
			...this.makeReduction()];
		this.targets.push(...this.vself.create());
		this.passes.copy.uniforms.src.value = start;
		this.run(this.passes.copy, this.state);
		this.current = { target: this.state, index: 0 };
	}

	gpuStep(dt) {
		const j = this.solver, drag = this.dragState(), h = dt / this.substeps, texel = this.dragTexel(drag), P = this.passes;
		const F = P.forces.uniforms, D = P.damping.uniforms, M = P.multiply.uniforms, L = P.strain.uniforms;
		// with OGC's contact model the self-contacts in the step (#96): the SELF_CONTACTS integration, no sweeps
		const inSolver = ClothMethod.collision.self && ClothMethod.collision.ogc && !this.untangling && !!this.vself.lists, PI = inSolver ? P.integrateSelf : P.integrate, I = PI.uniforms;
		const kdf = j.implicitDamping ? 0 : 1;		// with implicit damping, not in f
		F.pin_tex.value = D.pin_tex.value = M.pin_tex.value = I.pin_tex.value = L.pin_tex.value = this.pinTexture;
		F.grid.value = D.grid.value = M.grid.value = L.grid.value = [this.width, this.rows];
		F.rest.value.fromArray(j.rest);
		L.rest.value.fromArray(j.rest);
		F.ks.value.fromArray(j.ks);
		M.ks.value.fromArray(j.ks);
		F.kd.value.set(kdf * j.kd[0], kdf * j.kd[1], kdf * j.kd[2]);
		F.gravity.value.fromArray(j.gravity);
		F.damping.value = j.damping;
		F.mouse.value.set(j.mouse.ks, j.mouse.kd, j.mouse.maxForce);
		F.drag_texel.value.set(texel[0], texel[1]);
		F.drag_target.value.fromArray(drag.target);
		D.h.value = M.h.value = I.h.value = L.h.value = P.moments.uniforms.h.value = h;
		P.start.uniforms.pin_tex.value = this.pinTexture;
		P.update.uniforms.tol2.value = j.tolerance * j.tolerance;
		P.update.uniforms.norms.value = this.norms.texture;
		P.update.uniforms.sums.value = this.reductionResult();
		I.correct.value = j.correctRotation ? 1 : 0;
		I.drag_texel.value.set(texel[0], texel[1]);
		I.drag_target.value.fromArray(drag.target);
		I.rot_tex.value = this.rot.texture;
		const o = this.sceneObstacles(dt, j.friction);
		setObstacles(I, o);
		I.held_tex.value = this.heldTexture;
		L.max_stretch.value = j.maxStretch;
		const Mo = P.moments.uniforms, R = P.rotation.uniforms;
		const held = j.pivot();		// the corrector about the held particles (GridImex.pivot)
		Mo.pivot_mode.value = R.pivot_mode.value = held.mode;
		Mo.pivot.value.fromArray(held.point); R.pivot.value.fromArray(held.point); R.axis.value.fromArray(held.axis);
		R.mass_tex.value = Mo.mass_tex.value = this.sums.mass.texture;
		R.l_tex.value = this.sums.l.texture; R.diag_tex.value = this.sums.diag.texture; R.off_tex.value = this.sums.off.texture;

		const vs = inSolver ? null : this.velocitySelf(dt, h, false);		// the self-collision on the velocities, or null
		if (inSolver) this.vself.inSolverFrame(h);
		for (let s = 0; s < this.substeps; s++) {
			vs?.begin();
			if (inSolver) {		// the self-contacts' pairs ahead, into the integration
				this.vself.inSolverBegin();
				this.vself.inSolverUniforms(I);
			}
			const x = this.state.textures[0];
			let v = this.state.textures[1];
			// 1. the forces (and m x, m)
			F.x_tex.value = x; F.v_tex.value = v;
			this.run(P.forces, this.forcesOut);
			// 2. the springs' damping, group by group (ping-pong between vel[0] and vel[1])
			let next = 0;
			for (let dir = 0; j.implicitDamping && dir < 6; dir++) {
				const [di, dj, kind] = GRID_SPRING_DIRECTIONS[dir], k = -j.kd[kind];
				if (k <= 0) continue;
				for (let group = 0; group < 2; group++) {
					D.x_tex.value = x; D.v_tex.value = v; D.dir.value.set(di, dj, kind); D.group.value = group; D.k.value = k;
					this.run(P.damping, this.vel[next]);
					v = this.vel[next].texture;
					next = 1 - next;
				}
			}
			// 3. A y = f from the last y
			let k = this.last;
			M.w_tex.value = this.cg[k].textures[0];
			this.run(P.multiply, this.u);
			const St = P.start.uniforms;
			St.b_tex.value = this.b.textures[0]; St.u_tex.value = this.u.texture; St.v_tex.value = this.cg[k].textures[0];
			this.run(P.start, this.cg[1 - k]);
			k = 1 - k;
			this.reduceTo(1, this.cg[k].textures[1], this.b.textures[0], null, this.norms);
			for (let it = 0; it < j.iterations; it++) {
				const cg = this.cg[k].textures;
				M.w_tex.value = cg[2];
				this.run(P.multiply, this.u);
				this.reduceTo(0, cg[1], cg[2], this.u.texture, null);
				const U = P.update.uniforms;
				U.x_tex.value = cg[0]; U.r_tex.value = cg[1]; U.p_tex.value = cg[2]; U.u_tex.value = this.u.texture;
				this.run(P.update, this.cg[1 - k]);
				k = 1 - k;
			}
			this.last = k;
			const y = this.cg[k].textures[0];
			// 4. the corrector's rotation
			if (j.correctRotation) {
				this.reduceTo(2, this.b.textures[1], null, null, this.sums.mass);
				Mo.x_tex.value = x; Mo.y_tex.value = y; Mo.b_tex.value = this.b.textures[0]; Mo.pin_tex.value = this.pinTexture;
				this.run(P.moments, this.moments);
				this.reduceTo(2, this.moments.textures[0], null, null, this.sums.l);
				this.reduceTo(2, this.moments.textures[1], null, null, this.sums.diag);
				this.reduceTo(2, this.moments.textures[2], null, null, this.sums.off);
				this.run(P.rotation, this.rot);
			}
			// 5. velocities, positions, the obstacles
			I.x_tex.value = x; I.v_tex.value = v; I.y_tex.value = y;
			I.held_time.value = (o.time || 0) + (s + 1) * h;		// the held particles at the substep's end
			this.run(PI, this.spare);
			[this.state, this.spare] = [this.spare, this.state];
			for (let pass = 0; j.strainLimit && pass < j.strainPasses; pass++) {
				L.x_tex.value = this.state.textures[0]; L.v_tex.value = this.state.textures[1];
				this.run(P.strain, this.spare);
				[this.state, this.spare] = [this.spare, this.state];
			}
			vs?.end();
			if (inSolver) this.vself.inSolverEnd();		// the bounds
		}
		this.current = { target: this.state, index: 0 };
	}

	makeReference() {
		const ref = new GpuImexReference();
		for (const key of ['substeps', 'strainLimit', 'maxStretch']) ref[key] = this[key];
		for (const key of ['iterations', 'tolerance', 'strainPasses', 'correctRotation', 'rotationAboutHeld', 'implicitDamping']) ref.solver[key] = this.solver[key];
		Object.assign(ref.stiffness, this.stiffness);
		ref.forces = { gravity: this.forces.gravity.slice(), damping: this.forces.damping };
		Object.assign(ref.mouseSpring, this.mouseSpring);
		return ref;
	}
}

// ---------------------------------------------------------------- GPU XPBD
// Extended position based dynamics (Macklin, Mueller and Chentanez, MIG 2016;
// "Small Steps", Macklin et al., SCA 2019) on the grid's springs (#78), as
// demos/common/gpu_xpbd.h: pbd/integrate.frag predicts (damping h / hLast),
// then 'iterations' times 12 passes of xpbd/group.frag (one group of springs
// that share no particle a pass) or one of xpbd/jacobi.frag, the last of an
// iteration adding the mouse and the obstacles; GPU PBD's self-collision and
// friction after. A pass writes the positions and the multipliers it changes
// in one render target, so here the positions move between the targets:
// two of (positions, lambda 0), two of (positions, lambda 1), two of
// (positions, lambda 0, lambda 1) for Jacobi, and plain ones for the
// prediction, the substep's start and the self-collision (three.js draws a
// pass into one render target's textures only, so the start is a copy, and
// the positions are copied into a plain target before the self-collision or
// the friction; the C++ app attaches any textures and copies nothing).
// CPU version: core.GridXpbd.
export class GpuXpbd extends positionSelf(gpuMethod(GpuXpbdReference)) {
	constructor(renderer) {
		super(renderer);
		const u = (value) => ({ value });
		const V3 = () => u(new THREE.Vector3());
		const spring = () => ({ x_tex: u(null), start_tex: u(null), pin_tex: u(null), grid: u([1, 1]), rest: V3(), alpha: V3(), gamma: V3(), on: V3(),
			mouse: u(new THREE.Vector2()), drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: V3() });
		const inSolver = () => ({ lists: u(null), bound_tex: u(null), thickness: u(0.01), reach: u(0.01), evaluate_now: u(0), ogc_friction: u(0),
			max_move: u(1), bounded: u(0) });
		this.passes = {
			integrate: this.pass(S.PBD_INTEGRATE, { x_tex: u(null), prev_tex: u(null), pin_tex: u(null), gravity: V3(),
				damping: u(1), h: u(0), drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: V3() }),
			group: this.pass(S.XPBD_GROUP, { ...spring(), lambda_tex: u(null), d: u(0), group: u(0), last: u(false) }),
			jacobi: this.pass(S.XPBD_JACOBI, { ...spring(), lambda0_tex: u(null), lambda1_tex: u(null), relaxation: u(0.25) }),
			// with SELF_CONTACTS (#96, OGC's contact model): the self-contacts as constraints in each iteration's last pass
			groupSelf: this.pass(LIST_TEXTURES + '#define SELF_CONTACTS\n' + S.XPBD_GROUP, { ...spring(), ...inSolver(), lambda_tex: u(null), d: u(0), group: u(0), last: u(false) }),
			jacobiSelf: this.pass(LIST_TEXTURES + '#define SELF_CONTACTS\n' + S.XPBD_JACOBI, { ...spring(), ...inSolver(), lambda0_tex: u(null), lambda1_tex: u(null), relaxation: u(0.25) }),
			friction: this.pass(S.PBD_FRICTION, { x_tex: u(null), prev_tex: u(null), pin_tex: u(null), h: u(0), slack: u(0) }),
			normals: this.pass(S.COMMON_NORMALS, { x_tex: u(null), grid: u([1, 1]) }),
			copy: this.pass(S.COMMON_COPY, { src: u(null) }),
			...this.selfPassesOf(),
		};
		this.passCount = 0;
	}
	get name() { return 'GPU XPBD (GLSL)'; }
	get description() {
		return 'Extended position based dynamics (Macklin et al. 2016) in GLSL fragment shaders: the grid\'s springs as constraints with compliance 1/k, ' +
			'their multipliers in textures, 12 groups of springs that share no particle a pass each (or Jacobi).';
	}
	drawUI(folder) {
		super.drawUI(folder);
		folder.add(this, 'passCount').name('passes a step').listen().disable();
	}

	solverTextures() {
		const t = this.lambdaAt;
		return [
			this.shownTexture('previous positions', this.prev, 0, 3, 'xyz (m) at the substep\'s start (Verlet\'s velocity)'),
			...(t ? [this.shownTexture('lambda 0', t[0].target, t[0].index, 4, 'the multipliers of the springs a particle starts: directions (1,0), (0,1), (1,1), (1,-1)'),
				this.shownTexture('lambda 1', t[1].target, t[1].index, 3, 'directions (2,0), (0,2); z: the mouse\'s (the dragged particle)')] : []),
		];
	}

	createState(start) {
		this.prev = this.target();					// the substep's start (x_n)
		this.plain = [this.target(), this.target()];		// the prediction; the self-collision's and the friction's ping-pong
		this.pair = [[this.target(2), this.target(2)], [this.target(2), this.target(2)]];	// (x, lambda t), twice for each t
		this.trio = [this.target(3), this.target(3)];		// Jacobi's (x, lambda 0, lambda 1)
		this.targets = [this.prev, ...this.plain, ...this.pair[0], ...this.pair[1], ...this.trio];
		this.passes.copy.uniforms.src.value = start;
		this.run(this.passes.copy, this.prev);
		this.run(this.passes.copy, this.plain[0]);
		this.current = { target: this.plain[0], index: 0 };
		this.lastH = 0;
		this.lambdaAt = null;
		this.targets.push(...this.makeSelf());
	}

	// a target cleared to 0 (all its textures)
	clearTarget(target) {
		const r = this.renderer, before = r.getRenderTarget(), color = r.getClearColor(new THREE.Color()), alpha = r.getClearAlpha();
		r.setClearColor(0x000000, 0);
		r.setRenderTarget(target);
		r.clear(true, false, false);
		r.setRenderTarget(before);
		r.setClearColor(color, alpha);
	}

	gpuStep(dt) {
		const j = this.solver, drag = this.dragState(), h = dt / this.substeps, texel = this.dragTexel(drag), P = this.passes;
		const I = P.integrate.uniforms, F = P.friction.uniforms;
		const o = this.sceneObstacles(dt);
		I.gravity.value.fromArray(j.gravity);
		I.damping.value = this.lastH > 0 ? h / this.lastH : 1;		// Verlet's velocity of the last substep's h
		I.h.value = h;
		I.pin_tex.value = F.pin_tex.value = this.pinTexture;
		I.drag_texel.value.set(texel[0], texel[1]);
		I.drag_target.value.fromArray(drag.target);
		setObstacles(I, o);
		I.held_tex.value = this.heldTexture;
		const on = j.ks.map((k) => (k > 0 ? 1 : 0));
		// with OGC's contact model the self-contacts as constraints in the iterations (#96): the SELF_CONTACTS passes
		const self = ClothMethod.collision.self, inSolver = self && ClothMethod.collision.ogc && !this.untangling;
		const PG = inSolver ? P.groupSelf : P.group, PJ = inSolver ? P.jacobiSelf : P.jacobi;
		const solver = j.jacobi ? PJ.uniforms : PG.uniforms;
		solver.pin_tex.value = this.pinTexture;
		solver.start_tex.value = this.prev.texture;
		solver.grid.value = [this.width, this.rows];
		solver.rest.value.fromArray(j.rest);
		solver.alpha.value.fromArray(on.map((k, i) => (k ? j.alpha(i, h) : 0)));
		solver.gamma.value.fromArray(on.map((k, i) => (k ? j.gamma(i, h) : 0)));
		solver.on.value.fromArray(on);
		solver.mouse.value.set(j.mouse.ks > 0 ? 1 / (j.mouse.ks * h * h) : 0, j.mouse.maxForce * h * h);
		solver.drag_texel.value.set(texel[0], texel[1]);
		solver.drag_target.value.fromArray(drag.target);
		setObstacles(solver, o);
		if (j.jacobi) solver.relaxation.value = j.relaxation;
		const rub = o.coulomb && o.friction > 0;
		if (rub) {
			setObstacles(F, o);
			F.h.value = h;
			F.slack.value = 1e-4 + 0.05 * o.offset;
		}
		// the group passes run: those of the kinds with stiffness, and always
		// the last (direction 5, group 1), which adds the mouse and the obstacles
		const groups = [];
		for (let dir = 0; dir < 6; dir++)
			for (let k = 0; k < 2; k++)
				if (on[GRID_SPRING_DIRECTIONS[dir][2]] || (dir === 5 && k === 1)) groups.push([dir, k]);
		if (self) this.selfBegin(h);
		let x = this.current;		// { target, index } of the positions
		this.passCount = 0;
		for (let s = 0; s < this.substeps; s++) {
			// 1. the prediction into a plain target, then the start copied (x_n)
			I.held_time.value = (o.time || 0) + (s + 1) * h;
			I.x_tex.value = x.target.textures[x.index];
			I.prev_tex.value = this.prev.texture;
			const predicted = this.plain[x.target === this.plain[0] ? 1 : 0];
			this.run(P.integrate, predicted);
			P.copy.uniforms.src.value = x.target.textures[x.index];
			this.run(P.copy, this.prev);
			x = { target: predicted, index: 0 };
			this.passCount += 2;
			if (inSolver) {		// the self-contacts' pairs, within reach of the prediction
				this.selfEnergyBegin(predicted.texture);
				this.selfConstraintUniforms(solver);
			}
			// 2. the iterations; the multipliers start at 0
			if (j.jacobi) {
				let live = 0;
				this.clearTarget(this.trio[live]);
				for (let it = 0; it < j.iterations; it++) {
					const J = PJ.uniforms, from = this.trio[live];
					J.x_tex.value = x.target.textures[x.index];
					J.lambda0_tex.value = from.textures[1];
					J.lambda1_tex.value = from.textures[2];
					live = 1 - live;
					this.run(PJ, this.trio[live]);
					x = { target: this.trio[live], index: 0 };
				}
				this.passCount += j.iterations;
				this.lambdaAt = [{ target: this.trio[live], index: 1 }, { target: this.trio[live], index: 2 }];
			} else {
				const live = [0, 0], G = PG.uniforms;
				this.clearTarget(this.pair[0][0]);
				this.clearTarget(this.pair[1][0]);
				for (let it = 0; it < j.iterations; it++)
					groups.forEach(([dir, k], n) => {
						const t = dir < 4 ? 0 : 1;
						G.x_tex.value = x.target.textures[x.index];
						G.lambda_tex.value = this.pair[t][live[t]].textures[1];
						G.d.value = dir; G.group.value = k; G.last.value = n === groups.length - 1;
						live[t] = 1 - live[t];
						this.run(PG, this.pair[t][live[t]]);
						x = { target: this.pair[t][live[t]], index: 0 };
					});
				this.passCount += j.iterations * groups.length;
				this.lambdaAt = [{ target: this.pair[0][live[0]], index: 1 }, { target: this.pair[1][live[1]], index: 1 }];
			}
			// 3. the self-collision, then the friction, on the plain targets
			if (self || rub) {
				P.copy.uniforms.src.value = x.target.textures[x.index];
				this.run(P.copy, this.plain[0]);
				this.cur = this.plain[0];
				this.spare = this.plain[1];
				this.passCount++;
				if (inSolver) this.selfEnergyEnd();		// in the solver: the bounds
				else if (self) this.selfSubstep(o);
				if (rub) {
					F.x_tex.value = this.cur.texture;
					F.prev_tex.value = this.prev.texture;
					this.run(P.friction, this.spare);
					[this.cur, this.spare] = [this.spare, this.cur];
					this.passCount++;
				}
				x = { target: this.cur, index: 0 };
			}
		}
		this.lastH = h;
		this.current = x;
	}

	makeReference() {
		const ref = new GpuXpbdReference();
		ref.substeps = this.substeps;
		Object.assign(ref.stiffness, this.stiffness);
		Object.assign(ref.mouseSpring, this.mouseSpring);
		for (const key of ['iterations', 'jacobi', 'relaxation']) ref.solver[key] = this.solver[key];
		ref.solver.gravity = this.solver.gravity.slice();
		return ref;
	}
}

// ---------------------------------------------------------------- GPU SBD
// Strain based dynamics (Mueller, Chentanez, Kim and Macklin, SCA 2014) on
// the grid's triangles (#78), as demos/common/gpu_sbd.h: pbd/integrate.frag
// predicts (PBD's velocity damping times h / hLast), then 'iterations' times
// 8 passes of sbd/triangles.frag (one group of triangles that share no
// particle a pass) and 6 of sbd/bending.frag (one group of bending triples),
// or one of sbd/jacobi.frag, the last of an iteration adding the mouse and
// the obstacles; GPU PBD's self-collision and friction after. Every pass
// writes the positions alone, so the targets are GPU PBD's three. The rest
// shape (each quad's triangles' Q^-1, each triple's rest distance) is three
// data textures from core.GridSbd, the CPU version.
export class GpuSbd extends positionSelf(gpuMethod(GpuSbdReference)) {
	constructor(renderer) {
		super(renderer);
		const u = (value) => ({ value });
		const V3 = () => u(new THREE.Vector3());
		const strain = () => ({ x_tex: u(null), pin_tex: u(null), grid: u([1, 1]), k_stretch: u(new THREE.Vector2()), k_shear: u(0), k_area: u(0),
			k_bend: u(0), mouse_stiffness: u(0), modified_stretch: u(true), normalized_shear: u(true), drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: V3() });
		this.passes = {
			integrate: this.pass(S.PBD_INTEGRATE, { x_tex: u(null), prev_tex: u(null), pin_tex: u(null), gravity: V3(),
				damping: u(1), h: u(0), drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: V3() }),
			triangles: this.pass(S.SBD_TRIANGLES, { ...strain(), tri_tex: u(null), parity: u([0, 0]), t: u(0) }),
			bending: this.pass(S.SBD_BENDING, { ...strain(), rest_tex: u(null), axis: u(0), phase: u(0), last: u(false) }),
			jacobi: this.pass(S.SBD_JACOBI, { ...strain(), tri0_tex: u(null), tri1_tex: u(null), rest_tex: u(null), relaxation: u(1) }),
			// with SELF_CONTACTS (#96, OGC's contact model): the self-contacts as hard constraints at each iteration's end, as GPU XPBD's
			bendingSelf: this.pass(LIST_TEXTURES + '#define SELF_CONTACTS\n' + S.SBD_BENDING,
				{ ...strain(), rest_tex: u(null), axis: u(0), phase: u(0), last: u(false), ...constraintSelfUniforms() }),
			jacobiSelf: this.pass(LIST_TEXTURES + '#define SELF_CONTACTS\n' + S.SBD_JACOBI,
				{ ...strain(), tri0_tex: u(null), tri1_tex: u(null), rest_tex: u(null), relaxation: u(1), ...constraintSelfUniforms() }),
			friction: this.pass(S.PBD_FRICTION, { x_tex: u(null), prev_tex: u(null), pin_tex: u(null), h: u(0), slack: u(0) }),
			normals: this.pass(S.COMMON_NORMALS, { x_tex: u(null), grid: u([1, 1]) }),
			copy: this.pass(S.COMMON_COPY, { src: u(null) }),
			...this.selfPassesOf(),
		};
		this.passCount = 0;
	}
	get name() { return 'GPU SBD (GLSL)'; }
	get description() {
		return 'Strain based dynamics (Mueller et al. 2014) in GLSL fragment shaders: each triangle\'s stretch along the warp and the weft, shear and area, ' +
			'8 groups of triangles that share no particle a pass each, PBD\'s bending in 6 (or Jacobi).';
	}
	drawUI(folder) {
		super.drawUI(folder);
		folder.add(this, 'passCount').name('passes a step').listen().disable();
	}

	solverTextures() {
		const data = (name, t, channels, note) => ({ name, w: this.width, h: this.height, channels, note, read: () => Float32Array.from(t.image.data) });
		return [
			this.shownTexture('previous positions', this.prev, 0, 3, 'xyz (m) at the substep\'s start (Verlet\'s velocity)'),
			data('triangle 0', this.restTextures[0], 4, 'Q^-1 of the quad\'s first triangle at its first corner: c0.x, c0.y, c1.x, c1.y'),
			data('triangle 1', this.restTextures[1], 4, 'the same for its second triangle'),
			data('bending rest', this.restTextures[2], 2, 'a triple\'s rest distance at its start: x along a row, y along a column'),
		];
	}

	// GPU PBD's three position targets; the rest shape's data textures; the self-collision's
	createState(start) {
		this.targets = [this.target(), this.target(), this.target()];
		[this.prev, this.cur, this.spare] = this.targets;
		this.passes.copy.uniforms.src.value = start;
		this.run(this.passes.copy, this.prev);
		this.run(this.passes.copy, this.cur);
		this.current = { target: this.cur, index: 0 };
		const n = this.width * this.height, g = this.solver, t0 = new Float32Array(4 * n), t1 = new Float32Array(4 * n), r = new Float32Array(4 * n);
		for (let k = 0; k < n; k++) {
			for (let c = 0; c < 4; c++) { t0[4 * k + c] = g.tri[8 * k + c]; t1[4 * k + c] = g.tri[8 * k + 4 + c]; }
			r[4 * k] = g.bendRest[2 * k];
			r[4 * k + 1] = g.bendRest[2 * k + 1];
		}
		for (const t of this.restTextures || []) t.dispose();
		this.restTextures = [t0, t1, r].map((a) => {
			const t = new THREE.DataTexture(a, this.width, this.height, THREE.RGBAFormat, THREE.FloatType);
			t.needsUpdate = true;
			return t;
		});
		this.lastH = 0;
		this.targets.push(...this.makeSelf());
	}

	gpuStep(dt) {
		const g = this.solver, drag = this.dragState(), h = dt / this.substeps, texel = this.dragTexel(drag), P = this.passes;
		// with OGC's contact model the self-contacts as hard constraints at each iteration's end (#96): the SELF_CONTACTS passes
		const self = ClothMethod.collision.self, inSolver = self && ClothMethod.collision.ogc && !this.untangling;
		const PB = inSolver ? P.bendingSelf : P.bending, PJ = inSolver ? P.jacobiSelf : P.jacobi;
		const I = P.integrate.uniforms, F = P.friction.uniforms;
		const o = this.sceneObstacles(dt);
		I.gravity.value.fromArray(g.gravity);
		I.damping.value = Math.pow(g.velocityDamping, h / g.dampingStep) * (this.lastH > 0 ? h / this.lastH : 1);
		I.h.value = h;
		I.pin_tex.value = F.pin_tex.value = this.pinTexture;
		I.drag_texel.value.set(texel[0], texel[1]);
		I.drag_target.value.fromArray(drag.target);
		setObstacles(I, o);
		I.held_tex.value = this.heldTexture;
		const [tri0, tri1, rest] = this.restTextures;
		for (const U of g.jacobi ? [PJ.uniforms] : [P.triangles.uniforms, PB.uniforms]) {
			U.pin_tex.value = this.pinTexture;
			U.grid.value = [this.width, this.rows];
			U.k_stretch.value.set(g.kStretch(0), g.kStretch(1));
			U.k_shear.value = g.kShear();
			U.k_area.value = g.kArea();
			U.k_bend.value = g.kBend();
			U.mouse_stiffness.value = g.kMouse();
			U.modified_stretch.value = g.modifiedStretch;
			U.normalized_shear.value = g.normalizedShear;
			U.drag_texel.value.set(texel[0], texel[1]);
			U.drag_target.value.fromArray(drag.target);
			setObstacles(U, o);
		}
		Object.assign(PJ.uniforms, { tri0_tex: { value: tri0 }, tri1_tex: { value: tri1 }, rest_tex: { value: rest }, relaxation: { value: g.relaxation } });
		PB.uniforms.rest_tex.value = rest;
		const rub = o.coulomb && o.friction > 0;
		if (rub) {
			setObstacles(F, o);
			F.h.value = h;
			F.slack.value = 1e-4 + 0.05 * o.offset;
		}
		const firstBending = g.kBend() > 0 ? 0 : 5;		// the last always: the mouse and the obstacles
		const step = (material) => {
			material.uniforms.x_tex.value = this.cur.texture;
			this.run(material, this.spare);
			[this.cur, this.spare] = [this.spare, this.cur];
			this.passCount++;
		};
		if (self) this.selfBegin(h);
		this.passCount = 0;
		for (let s = 0; s < this.substeps; s++) {
			// 1. the prediction; the current positions become the previous
			I.held_time.value = (o.time || 0) + (s + 1) * h;
			I.x_tex.value = this.cur.texture;
			I.prev_tex.value = this.prev.texture;
			this.run(P.integrate, this.spare);
			[this.prev, this.cur, this.spare] = [this.cur, this.spare, this.prev];
			this.passCount++;
			if (inSolver) {		// the self-contacts' pairs, within reach of the prediction
				const U = (g.jacobi ? PJ : PB).uniforms;
				this.selfEnergyBegin(this.cur.texture);
				this.selfConstraintUniforms(U);
				U.start_tex.value = this.prev.texture;
			}
			// 2. the iterations
			for (let it = 0; it < g.iterations; it++) {
				if (g.jacobi) { step(PJ); continue; }
				const T = P.triangles.uniforms, B = PB.uniforms;
				for (let k = 0; k < 8; k++) {
					T.parity.value = [(k >> 1) % 2, k >> 2];
					T.t.value = k % 2;
					T.tri_tex.value = k % 2 === 0 ? tri0 : tri1;
					step(P.triangles);
				}
				for (let k = firstBending; k < 6; k++) {
					B.axis.value = k < 3 ? 1 : 0;		// along the columns first, as MakeGrid's triples
					B.phase.value = k % 3;
					B.last.value = k === 5;
					step(PB);
				}
			}
			// 3. the self-collision (in the solver: the bounds), then the friction
			if (inSolver) this.selfEnergyEnd();
			else if (self) this.selfSubstep(o);
			if (rub) {
				F.prev_tex.value = this.prev.texture;
				step(P.friction);
			}
		}
		this.lastH = h;
		this.current = { target: this.cur, index: 0 };
	}

	makeReference() {
		const ref = new GpuSbdReference();
		ref.substeps = this.substeps;
		ref.k = { ...(this.k || this.solver.k) };
		for (const key of ['iterations', 'jacobi', 'relaxation', 'velocityDamping', 'mouseStiffness', 'modifiedStretch', 'normalizedShear'])
			ref.solver[key] = this.solver[key];
		ref.solver.gravity = this.solver.gravity.slice();
		return ref;
	}
}

// ---------------------------------------------------------------- GPU PD
// Projective dynamics (Liu et al. 2013; Bouaziz et al. 2014) with the global
// step by one Jacobi sweep an iteration and Chebyshev acceleration (Wang
// 2015) (#80), as demos/common/gpu_pd.h: pbd/integrate.frag gives y (damping
// h / hLast, the mouse as a force), then 'iterations' passes of
// pd/iterate.frag, x^(k+1) from x^k and x^(k-1) (x^0 = x^-1 = y), the last
// adding the obstacles; GPU PBD's self-collision and friction after. Every
// pass writes the positions alone: the targets are the substep's start
// (prev), y, and three for Chebyshev's iterates. The rest shape (each quad's
// triangles' Dm^-1 and areas) is three data textures from core.GridPd, the
// CPU version.
export class GpuPd extends positionSelf(gpuMethod(GpuPdReference)) {
	constructor(renderer) {
		super(renderer);
		const u = (value) => ({ value });
		const V3 = () => u(new THREE.Vector3());
		const iterateUniforms = () => ({ x_tex: u(null), before_tex: u(null), y_tex: u(null), pin_tex: u(null), tri0_tex: u(null),
			tri1_tex: u(null), area_tex: u(null), grid: u([1, 1]), rest: V3(), spring_w: V3(), triangle_w: u(0), h: u(0), omega: u(1), last: u(false) });
		this.passes = {
			integrate: this.pass(S.PBD_INTEGRATE, { x_tex: u(null), prev_tex: u(null), pin_tex: u(null), gravity: V3(),
				damping: u(1), h: u(0), drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: V3(), mouse_spring: V3() }),
			iterate: this.pass(S.PD_ITERATE, iterateUniforms()),
			// with SELF_CONTACTS (#96, OGC's contact model): the self-contacts as projective terms in each iteration
			iterateSelf: this.pass(LIST_TEXTURES + '#define SELF_CONTACTS\n' + S.PD_ITERATE, { ...iterateUniforms(), start_tex: u(null), lists: u(null),
				bound_tex: u(null), thickness: u(0.01), reach: u(0.01), evaluate_now: u(0), ogc_friction: u(0), ogc_k: u(1e4), ogc_eps: u(1e-4),
				max_move: u(1), bounded: u(0) }),
			friction: this.pass(S.PBD_FRICTION, { x_tex: u(null), prev_tex: u(null), pin_tex: u(null), h: u(0), slack: u(0) }),
			normals: this.pass(S.COMMON_NORMALS, { x_tex: u(null), grid: u([1, 1]) }),
			copy: this.pass(S.COMMON_COPY, { src: u(null) }),
			...this.selfPassesOf(),
		};
		this.passCount = 0;
		this.rhoUsed = 0;
		this.takesContactEnergy = true;		// the contacts' stiffness setting: PD's projective terms (#96)
	}
	get name() { return 'GPU PD (GLSL)'; }
	get description() {
		return 'Projective dynamics (Bouaziz et al. 2014) in GLSL fragment shaders: each iteration the local projections and one Jacobi sweep of the global step in one pass, ' +
			'with Chebyshev acceleration (Wang 2015).';
	}
	drawUI(folder) {
		super.drawUI(folder);
		folder.add(this, 'rhoUsed').name('rho used').listen().disable();
		folder.add(this, 'passCount').name('passes a step').listen().disable();
	}

	solverTextures() {
		const data = (name, t, channels, note) => ({ name, w: this.width, h: this.height, channels, note, read: () => Float32Array.from(t.image.data) });
		return [
			this.shownTexture('previous positions', this.prev, 0, 3, 'xyz (m) at the substep\'s start (Verlet\'s velocity)'),
			this.shownTexture('y', this.yTarget, 0, 3, 'the inertial positions: x + h v + h² (g + f_mouse / m)'),
			data('triangle 0', this.restTextures[0], 4, 'Dm^-1 of the quad\'s first triangle at its first corner: [0][0], [0][1], [1][0], [1][1]'),
			data('triangle 1', this.restTextures[1], 4, 'the same for its second triangle'),
			data('areas', this.restTextures[2], 2, 'the quad\'s triangles\' areas (m²): x the first, y the second'),
		];
	}

	// the substep's start and the current positions (GPU PBD's), y, two more
	// for Chebyshev's iterates; the rest shape's data textures; the self-collision's
	createState(start) {
		this.targets = [this.target(), this.target(), this.target(), this.target(), this.target()];
		[this.prev, this.cur, this.spare, this.extra, this.yTarget] = this.targets;
		this.passes.copy.uniforms.src.value = start;
		this.run(this.passes.copy, this.prev);
		this.run(this.passes.copy, this.cur);
		this.current = { target: this.cur, index: 0 };
		const n = this.width * this.height, g = this.solver, t0 = new Float32Array(4 * n), t1 = new Float32Array(4 * n), a = new Float32Array(4 * n);
		for (let k = 0; k < n; k++) {
			for (let c = 0; c < 4; c++) { t0[4 * k + c] = g.tri[8 * k + c]; t1[4 * k + c] = g.tri[8 * k + 4 + c]; }
			a[4 * k] = g.area[2 * k];
			a[4 * k + 1] = g.area[2 * k + 1];
		}
		for (const t of this.restTextures || []) t.dispose();
		this.restTextures = [t0, t1, a].map((arr) => {
			const t = new THREE.DataTexture(arr, this.width, this.height, THREE.RGBAFormat, THREE.FloatType);
			t.needsUpdate = true;
			return t;
		});
		this.lastH = 0;
		this.targets.push(...this.makeSelf());
	}

	gpuStep(dt) {
		const g = this.solver, drag = this.dragState(), h = dt / this.substeps, texel = this.dragTexel(drag), P = this.passes;
		// with OGC's contact model the self-contacts as projective terms in the iterations (#96): the SELF_CONTACTS pass
		const self = ClothMethod.collision.self, inSolver = self && ClothMethod.collision.ogc && !this.untangling, PI = inSolver ? P.iterateSelf : P.iterate;
		const I = P.integrate.uniforms, T = PI.uniforms, F = P.friction.uniforms;
		const o = this.sceneObstacles(dt);
		I.gravity.value.fromArray(g.gravity);
		I.damping.value = this.lastH > 0 ? h / this.lastH : 1;		// Verlet's velocity of the last substep's h
		I.h.value = h;
		I.pin_tex.value = F.pin_tex.value = T.pin_tex.value = this.pinTexture;
		I.drag_texel.value.set(texel[0], texel[1]);
		I.drag_target.value.fromArray(drag.target);
		I.mouse_spring.value.set(g.mouse.ks, g.mouse.kd, g.mouse.maxForce);
		setObstacles(I, o);
		I.held_tex.value = this.heldTexture;
		[T.tri0_tex.value, T.tri1_tex.value, T.area_tex.value] = this.restTextures;
		T.y_tex.value = this.yTarget.texture;
		T.grid.value = [this.width, this.rows];
		T.rest.value.fromArray(g.rest);
		T.spring_w.value.set(g.springWeight(0), g.springWeight(1), g.springWeight(2));
		T.triangle_w.value = g.triangleWeight();
		T.h.value = h;
		setObstacles(T, o);
		const rub = o.coulomb && o.friction > 0;
		if (rub) {
			setObstacles(F, o);
			F.h.value = h;
			F.slack.value = 1e-4 + 0.05 * o.offset;
		}
		// Chebyshev's omega for each iteration (the same every substep)
		const rho = this.rhoUsed = g.radius(this.particles, h), iterations = Math.max(1, g.iterations), omegas = [];
		for (let it = 0, w = 1; it < iterations; it++) omegas.push(w = GridPd.omega(it, g.chebyshevDelay, rho, w));
		if (self) this.selfBegin(h);
		this.passCount = 0;
		for (let s = 0; s < this.substeps; s++) {
			// 1. y; the current positions become the previous
			I.held_time.value = (o.time || 0) + (s + 1) * h;
			I.x_tex.value = this.cur.texture;
			I.prev_tex.value = this.prev.texture;
			this.run(P.integrate, this.yTarget);
			[this.prev, this.cur] = [this.cur, this.prev];
			this.passCount++;
			if (inSolver) {		// the self-contacts' pairs, within reach of y
				this.selfEnergyBegin(this.yTarget.texture);
				this.selfConstraintUniforms(T);
				Object.assign(T, { start_tex: { value: this.prev.texture }, ogc_k: { value: ClothMethod.collision.ogcStiffness }, ogc_eps: { value: 0.01 * h } });
			}
			// 2. the iterations, the iterates in cur, spare and extra in turn
			const ring = [this.cur, this.spare, this.extra];
			let now = this.yTarget.texture, before = now, out = 0;
			for (let it = 0; it < iterations; it++) {
				T.x_tex.value = now;
				T.before_tex.value = before;
				T.omega.value = omegas[it];
				T.last.value = it + 1 === iterations;
				this.run(PI, ring[out]);
				before = now;
				now = ring[out].texture;
				out = (out + 1) % 3;
				this.passCount++;
			}
			const last = ring[(out + 2) % 3];
			[this.cur, this.spare, this.extra] = [last, ...ring.filter((t) => t !== last)];
			// 3. the self-collision, then the friction
			if (inSolver) this.selfEnergyEnd();		// in the solver: the bounds
			else if (self) this.selfSubstep(o);
			if (rub) {
				F.x_tex.value = this.cur.texture;
				F.prev_tex.value = this.prev.texture;
				this.run(P.friction, this.spare);
				[this.cur, this.spare] = [this.spare, this.cur];
				this.passCount++;
			}
		}
		this.lastH = h;
		this.current = { target: this.cur, index: 0 };
	}

	makeReference() {
		const ref = new GpuPdReference();
		ref.substeps = this.substeps;
		Object.assign(ref.stiffness, this.stiffness);
		Object.assign(ref.strain, this.strain);
		Object.assign(ref.solver.mouse, this.solver.mouse);
		ref.chebyshev = this.chebyshev;
		ref.rhoSet = this.rhoSet;
		for (const key of ['material', 'iterations', 'chebyshevDelay']) ref.solver[key] = this.solver[key];
		ref.solver.gravity = this.solver.gravity.slice();
		return ref;
	}
}

// ---------------------------------------------------------------- GPU VBD
// Vertex block descent (Chen et al. 2024) (#79), as demos/common/gpu_vbd.h:
// pbd/integrate.frag gives y (damping h / hLast), the initial guess;
// vbd/contacts.frag each particle's contact at y (three outputs: one render
// target of three textures); then 'iterations' times 5 passes of
// vbd/solve.frag, one a colour ((i + 2 j) mod 5), each particle of the colour
// a Newton step on its 3 x 3 block, the very last pass pushing every particle
// out; GPU PBD's self-collision after (the friction was the solve's). The
// StVK membrane's rest shape is three data textures from core.GridVbd, the
// CPU version. With 'augmented' (GpuAvbd), GPU AVBD (Giles, Diaz and Yuksel
// 2025): vbd/avbd.glsl's state in two sets of render targets that take turns
// (the springs' four textures, the contacts' two), warm started after the
// contacts and updated after each iteration by vbd/avbd_springs.frag and
// avbd_contacts.frag; the solve is vbd/solve.frag compiled with AVBD, and the
// push out a pass of its own after the iterations (the VBD solve of no
// colour), as demos/common/gpu_vbd.h.
export class GpuVbd extends positionSelf(gpuMethod(GpuVbdReference)) {
	constructor(renderer, augmented = false) {
		super(renderer);
		this.useAugmented(augmented);
		this.takesContactEnergy = true;		// the self-contacts as OGC's energy in the solve, with that contact model (#96)
		const u = (value) => ({ value });
		const V3 = () => u(new THREE.Vector3());
		const solveUniforms = () => ({ x_tex: u(null), start_tex: u(null), y_tex: u(null), pin_tex: u(null), contact0_tex: u(null),
			contact1_tex: u(null), contact2_tex: u(null), tri0_tex: u(null), tri1_tex: u(null), grid: u([1, 1]), rest: V3(),
			spring_ks: V3(), spring_beta: V3(), triangles: u(false), triangle_beta: u(0), lame: u(new THREE.Vector2()), h: u(0),
			contact_k: u(0), friction_eps: u(0), mouse: u(new THREE.Vector2()), colour: u(0), last: u(false),
			drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: V3(),
			// with SELF_CONTACTS (#96): the lists and OGC's energy
			lists: u(null), thickness: u(0.01), reach: u(0.01), evaluate_now: u(0), ogc_k: u(1e4), ogc_friction: u(0), ogc_eps: u(1e-4) });
		this.solveUniforms = solveUniforms;
		this.passes = {
			integrate: this.pass(S.PBD_INTEGRATE, { x_tex: u(null), prev_tex: u(null), pin_tex: u(null), gravity: V3(),
				damping: u(1), h: u(0), drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: V3(), mouse_spring: V3() }),
			contacts: this.pass(S.VBD_CONTACTS, { y_tex: u(null) }),
			solve: this.pass(S.VBD_SOLVE, solveUniforms()),
			normals: this.pass(S.COMMON_NORMALS, { x_tex: u(null), grid: u([1, 1]) }),
			copy: this.pass(S.COMMON_COPY, { src: u(null) }),
			...this.selfPassesOf(),
		};
		if (augmented) {		// AVBD's: its solve (16 textures, no obstacles) and its state's two passes
			const P = this.passes;
			const avbd = () => ({ avbd: u(new THREE.Vector4()), k_max: u(0), h: u(0) });
			const state = { spring0_tex: u(null), spring1_tex: u(null), spring2_tex: u(null), spring3_tex: u(null), state0_tex: u(null), state1_tex: u(null) };
			P.solveAvbd = this.pass('#define AVBD\n' + S.VBD_SOLVE, { ...solveUniforms(), ...avbd(), hard: u(true), ...state });
			this.avbdUniforms = () => ({ ...solveUniforms(), ...avbd(), hard: u(true), ...state });
			P.avbdSprings = this.pass(S.VBD_AVBD_SPRINGS, { x_tex: u(null), pin_tex: u(null), spring0_tex: u(null), spring1_tex: u(null),
				spring2_tex: u(null), spring3_tex: u(null), grid: u([1, 1]), rest: V3(), spring_ks: V3(), hard: u(true), warm: u(false), ...avbd() });
			P.avbdContacts = this.pass(S.VBD_AVBD_CONTACTS, { x_tex: u(null), start_tex: u(null), pin_tex: u(null), contact0_tex: u(null),
				contact1_tex: u(null), contact2_tex: u(null), state0_tex: u(null), state1_tex: u(null), warm: u(false), ...avbd() });
		}
		this.passCount = 0;
	}
	get name() { return this.solver.augmented ? 'GPU AVBD (GLSL)' : 'GPU VBD (GLSL)'; }
	get description() {
		if (this.solver.augmented)
			return 'Augmented vertex block descent (Giles et al. 2025) in GLSL fragment shaders: VBD\'s five colours with an augmented Lagrangian, hard ' +
				'(inextensible) springs, ramped stiffness and hard contacts with Coulomb friction, its state in textures.';
		return 'Vertex block descent (Chen et al. 2024) in GLSL fragment shaders: each particle a Newton step on its 3 x 3 block, the particles in five colours ' +
			'(i + 2j mod 5), one pass a colour; penalty contacts with friction.';
	}
	drawUI(folder) {
		super.drawUI(folder);
		folder.add(this, 'passCount').name('passes a step').listen().disable();
	}

	solverTextures() {
		const data = (name, t, channels, note) => ({ name, w: this.width, h: this.height, channels, note, read: () => Float32Array.from(t.image.data) });
		return [
			this.shownTexture('previous positions', this.prev, 0, 3, 'xyz (m) at the substep\'s start (x_t; Verlet\'s velocity)'),
			this.shownTexture('y', this.yTarget, 0, 3, 'the inertial positions x + h v + h² g, the initial guess'),
			this.shownTexture('contact target', this.contactTarget, 0, 4, 'y pushed out of the obstacles; w 1: a contact'),
			this.shownTexture('contact normal', this.contactTarget, 1, 4, 'along the push; w the friction'),
			data('triangle 0', this.restTextures[0], 4, 'Dm^-1 of the quad\'s first triangle at its first corner'),
			data('areas', this.restTextures[2], 2, 'the quad\'s triangles\' areas (m²; the solve finds them from Dm^-1)'),
		];
	}

	// the substep's start and the current positions (GPU PBD's), y, the
	// contacts (three textures); the rest shape's data textures; the self-collision's
	createState(start) {
		this.targets = [this.target(), this.target(), this.target(), this.target(), this.target(3)];
		[this.prev, this.cur, this.spare, this.yTarget, this.contactTarget] = this.targets;
		this.passes.copy.uniforms.src.value = start;
		this.run(this.passes.copy, this.prev);
		this.run(this.passes.copy, this.cur);
		this.current = { target: this.cur, index: 0 };
		const n = this.width * this.height, g = this.solver, t0 = new Float32Array(4 * n), t1 = new Float32Array(4 * n), a = new Float32Array(4 * n);
		for (let k = 0; k < n; k++) {
			// a triangle that is not there (area 0) all zeros, as the solve tells it
			for (let c = 0; c < 4; c++) { t0[4 * k + c] = g.area[2 * k] > 0 ? g.tri[8 * k + c] : 0; t1[4 * k + c] = g.area[2 * k + 1] > 0 ? g.tri[8 * k + 4 + c] : 0; }
			a[4 * k] = g.area[2 * k];
			a[4 * k + 1] = g.area[2 * k + 1];
		}
		for (const t of this.restTextures || []) t.dispose();
		this.restTextures = [t0, t1, a].map((arr) => {
			const t = new THREE.DataTexture(arr, this.width, this.height, THREE.RGBAFormat, THREE.FloatType);
			t.needsUpdate = true;
			return t;
		});
		this.lastH = 0;
		if (this.solver.augmented) {		// AVBD's state, two sets in turn (WebGL clears new targets to 0)
			this.springState = [this.target(4), this.target(4)];
			this.contactState = [this.target(2), this.target(2)];
			this.targets.push(...this.springState, ...this.contactState);
		}
		this.targets.push(...this.makeSelf());
	}

	gpuStep(dt) {
		const g = this.solver, drag = this.dragState(), h = dt / this.substeps, texel = this.dragTexel(drag), P = this.passes;
		const I = P.integrate.uniforms, C = P.contacts.uniforms, V = P.solve.uniforms;
		const o = this.sceneObstacles(dt);
		I.gravity.value.fromArray(g.gravity);
		I.damping.value = this.lastH > 0 ? h / this.lastH : 1;		// Verlet's velocity of the last substep's h
		I.h.value = h;
		I.pin_tex.value = V.pin_tex.value = this.pinTexture;
		I.drag_texel.value.set(texel[0], texel[1]);
		I.drag_target.value.fromArray(drag.target);
		I.mouse_spring.value.set(0, 0, 0);		// the mouse is the solve's
		setObstacles(I, o);
		I.held_tex.value = this.heldTexture;
		setObstacles(C, o);
		C.y_tex.value = this.yTarget.texture;
		[V.tri0_tex.value, V.tri1_tex.value] = this.restTextures;
		[V.contact0_tex.value, V.contact1_tex.value, V.contact2_tex.value] = this.contactTarget.textures;
		V.y_tex.value = this.yTarget.texture;
		V.grid.value = [this.width, this.rows];
		V.rest.value.fromArray(this.solver.rest);
		V.spring_ks.value.set(g.springKs(0), g.springKs(1), g.springKs(2));
		V.spring_beta.value.set(g.springBeta(0), g.springBeta(1), g.springBeta(2));
		V.triangles.value = g.material === 1;
		V.triangle_beta.value = g.triangleBeta;
		V.lame.value.set(g.lame.mu, g.lame.lambda);
		V.h.value = h;
		V.contact_k.value = g.contactStiffness;
		V.friction_eps.value = g.frictionEpsilon;
		V.mouse.value.set(g.mouse.ks, g.mouse.maxForce);
		V.drag_texel.value.set(texel[0], texel[1]);
		V.drag_target.value.fromArray(drag.target);
		setObstacles(V, o);
		const iterations = Math.max(1, g.iterations), aug = g.augmented;
		let state = 0;		// AVBD: the state set now
		if (aug) {
			const A = P.solveAvbd.uniforms, Sp = P.avbdSprings.uniforms, Ct = P.avbdContacts.uniforms, a = g.avbd;
			for (const key of Object.keys(A)) if (key in V && !key.endsWith('_tex')) A[key].value = V[key].value;
			for (const U of [A, Sp, Ct]) { U.avbd.value.set(a.alpha, a.beta, a.gamma, a.kStart); U.k_max.value = a.kMax; U.h.value = h; }
			A.hard.value = Sp.hard.value = g.hard;
			A.tri0_tex.value = V.tri0_tex.value; A.tri1_tex.value = V.tri1_tex.value;
			A.y_tex.value = V.y_tex.value; A.pin_tex.value = Sp.pin_tex.value = Ct.pin_tex.value = this.pinTexture;
			[A.contact0_tex.value, A.contact1_tex.value, A.contact2_tex.value] = this.contactTarget.textures;
			[Ct.contact0_tex.value, Ct.contact1_tex.value, Ct.contact2_tex.value] = this.contactTarget.textures;
			Sp.grid.value = V.grid.value;
			Sp.rest.value.copy(V.rest.value);
			Sp.spring_ks.value.copy(V.spring_ks.value);
		}
		// AVBD: the state's warm start (warm) or dual step, from the positions x
		const statePasses = (warm, x) => {
			const Sp = P.avbdSprings.uniforms, Ct = P.avbdContacts.uniforms, sp = this.springState[state].textures, cs = this.contactState[state].textures;
			Sp.warm.value = Ct.warm.value = warm;
			Sp.x_tex.value = Ct.x_tex.value = x;
			[Sp.spring0_tex.value, Sp.spring1_tex.value, Sp.spring2_tex.value, Sp.spring3_tex.value] = sp;
			[Ct.state0_tex.value, Ct.state1_tex.value] = cs;
			Ct.start_tex.value = this.prev.texture;
			this.run(P.avbdSprings, this.springState[1 - state]);
			this.run(P.avbdContacts, this.contactState[1 - state]);
			state = 1 - state;
			this.passCount += 2;
		};
		if (ClothMethod.collision.self) this.selfBegin(h);
		// the self-contacts as OGC's energy in the solve, with that contact model (#96): the colours' passes
		// with SELF_CONTACTS (made the first time; their uniforms the plain ones', each step)
		const energy = ClothMethod.collision.self && ClothMethod.collision.ogc && !this.untangling;
		if (energy) {
			if (!P.solveSelf) P.solveSelf = this.pass(LIST_TEXTURES + '#define SELF_CONTACTS\n' + S.VBD_SOLVE, this.solveUniforms());
			if (aug && !P.solveAvbdSelf) P.solveAvbdSelf = this.pass(LIST_TEXTURES + '#define AVBD\n#define SELF_CONTACTS\n' + S.VBD_SOLVE, this.avbdUniforms());
			for (const [plain, self] of [[P.solve, P.solveSelf], [P.solveAvbd, P.solveAvbdSelf]])
				if (plain && self) for (const key of Object.keys(plain.uniforms)) self.uniforms[key].value = plain.uniforms[key].value;
			for (const M of [P.solveSelf, P.solveAvbdSelf]) if (M) this.selfEnergyUniforms(M.uniforms);
		}
		this.passCount = 0;
		for (let s = 0; s < this.substeps; s++) {
			// 1. y; the current positions become the previous (x_t)
			I.held_time.value = (o.time || 0) + (s + 1) * h;
			I.x_tex.value = this.cur.texture;
			I.prev_tex.value = this.prev.texture;
			this.run(P.integrate, this.yTarget);
			[this.prev, this.cur] = [this.cur, this.prev];
			// 2. the contacts at y
			this.run(P.contacts, this.contactTarget);
			this.passCount += 2;
			if (energy) this.selfEnergyBegin(this.yTarget.texture);		// the self-contacts' pairs, within reach of y
			if (aug) statePasses(true, this.prev.texture);		// AVBD's warm start, at x_t
			// 3. the colours: the first pass from y into cur, then cur and spare in turn
			let now = this.yTarget.texture;
			// a solve pass of 'colour' (5: none, the push out alone, AVBD's after its iterations)
			const solvePass = (colour, last, first) => {
				const avbdPass = aug && colour < 5;
				const M = avbdPass ? (energy ? P.solveAvbdSelf : P.solveAvbd) : (energy && colour < 5 ? P.solveSelf : P.solve), U = M.uniforms;
				U.x_tex.value = now;
				U.start_tex.value = this.prev.texture;
				U.colour.value = colour;
				if (avbdPass) {
					[U.spring0_tex.value, U.spring1_tex.value, U.spring2_tex.value, U.spring3_tex.value] = this.springState[state].textures;
					[U.state0_tex.value, U.state1_tex.value] = this.contactState[state].textures;
				} else U.last.value = last;
				this.run(M, first ? this.cur : this.spare);
				if (!first) [this.cur, this.spare] = [this.spare, this.cur];
				now = this.cur.texture;
				this.passCount++;
			};
			for (let it = 0; it < iterations; it++) {
				for (let colour = 0; colour < 5; colour++) solvePass(colour, !aug && it + 1 === iterations && colour === 4, it === 0 && colour === 0);
				if (aug) statePasses(false, now);		// AVBD's dual step
			}
			if (aug) solvePass(5, true, false);		// the push out
			// 4. the self-collision (with the energy: the bounds)
			if (energy) this.selfEnergyEnd();
			else if (ClothMethod.collision.self) this.selfSubstep(o);
		}
		this.lastH = h;
		this.current = { target: this.cur, index: 0 };
	}

	makeReference() {
		const ref = new GpuVbdReference();
		ref.useAugmented(this.solver.augmented);
		ref.substeps = this.substeps;
		ref.solver.hard = this.solver.hard;
		Object.assign(ref.solver.avbd, this.solver.avbd);
		Object.assign(ref.stiffness, this.stiffness);
		Object.assign(ref.strain, this.strain);
		Object.assign(ref.solver.mouse, this.solver.mouse);
		for (const key of ['material', 'iterations', 'triangleBeta', 'contactStiffness', 'frictionEpsilon', 'projectHessians']) ref.solver[key] = this.solver[key];
		ref.solver.gravity = this.solver.gravity.slice();
		return ref;
	}
}

// GPU AVBD (#79): GpuVbd with 'augmented' (Giles, Diaz and Yuksel 2025)
export class GpuAvbd extends GpuVbd {
	constructor(renderer) { super(renderer, true); }
}

// ---------------------------------------------------------------- GPU Meshless FEM
// Meshless finite elements (Mueller et al. 2004) on the soft body (#81), as
// demos/common/gpu_meshless.h: the first GPU method that is not on a grid
// (bodyColumns: the particles a texel each, row by row). Each phyxel's
// neighbours and each particle's holders (the phyxels it is a neighbour of)
// are index lists with the moving least squares' vectors in their items
// (from core.ListMeshlessFem, the CPU version). A substep is leapfrog:
// meshless/stress.frag (each phyxel's F, three outputs) and forces.frag
// (each particle gathers its forces: a0), move.frag (x'), the two again (a1),
// velocity.frag (v' and the obstacles: x, v, one render target of two).
export class GpuMeshlessFem extends gpuMethod(GpuMeshlessFemReference) {
	constructor(renderer) {
		super(renderer);
		this.bodyColumns = 16;
		const u = (value) => ({ value });
		const V3 = () => u(new THREE.Vector3());
		const lists = () => ({ heads_tex: u(null), items_tex: u(null), grid: u([1, 1]) });
		this.passes = {
			stress: this.pass(S.MESHLESS_STRESS, { x_tex: u(null), rest_tex: u(null), material: V3(), ...lists() }),
			forces: this.pass(S.MESHLESS_FORCES, { x_tex: u(null), v_tex: u(null), pin_tex: u(null), f0_tex: u(null), f1_tex: u(null), f2_tex: u(null),
				di_tex: u(null), gravity: V3(), damping: u(new THREE.Vector2()), mouse: V3(), drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: V3(), ...lists() }),
			move: this.pass(S.MESHLESS_MOVE, { x_tex: u(null), v_tex: u(null), a_tex: u(null), pin_tex: u(null), h: u(0) }),
			velocity: this.pass(S.MESHLESS_VELOCITY, { x_tex: u(null), v_tex: u(null), a0_tex: u(null), a1_tex: u(null), pin_tex: u(null), h: u(0) }),
			copy: this.pass(S.IMPLICIT_EULER_INIT, { src: u(null) }),
		};
		this.passCount = 0;
	}
	get name() { return 'GPU Meshless FEM (GLSL)'; }
	get description() {
		return 'Meshless finite elements (Mueller et al. 2004) in GLSL fragment shaders: the soft body\'s phyxels a texel each, their neighbours in index textures, ' +
			'each particle gathering its forces; leapfrog steps. Solids only.';
	}
	drawUI(folder) {
		super.drawUI(folder);
		folder.add(this, 'passCount').name('passes a step').listen().disable();
	}
	solverTextures() {
		return [
			this.shownTexture('velocities', this.state, 1, 3, 'v (m/s) at the end of the last substep'),
			this.shownTexture('a0', this.a0, 0, 3, 'the accelerations at the substep\'s start (m/s²)'),
			this.shownTexture('F (column 0)', this.f, 0, 3, 'each phyxel\'s -2 V J sigma - V kv (det J - 1) cof J, its first column'),
		];
	}
	// the state (x, v) twice, x' after the move, the phyxels' F (three), a0 and
	// a1; the rest data and the two index lists as data textures
	createState(start) {
		this.state = this.target(2); this.spare = this.target(2);
		this.moved = this.target(); this.f = this.target(3); this.a0 = this.target(); this.a1 = this.target();
		this.targets = [this.state, this.spare, this.moved, this.f, this.a0, this.a1];
		const t = this.twin, n = this.width * this.height, rest = new Float32Array(4 * n), di = new Float32Array(4 * n);
		for (let i = 0; i < this.particles.n; i++) {
			rest.set([t.rest.x[i], t.rest.y[i], t.rest.z[i], t.volume[i]], 4 * i);
			di.set([t.di[i][0], t.di[i][1], t.di[i][2], 0], 4 * i);
		}
		for (const x of this.dataTextures || []) x.dispose();
		const texture = (array) => {
			const x = new THREE.DataTexture(array, this.width, this.height, THREE.RGBAFormat, THREE.FloatType);
			x.needsUpdate = true;
			return x;
		};
		const items = (list) => list.map((l) => l.map((it) => [it.index, it.d[0], it.d[1], it.d[2]]));
		this.neighbourLists = this.indexLists(items(t.neighbours));
		this.holderLists = this.indexLists(items(t.holders));
		this.restTexture = texture(rest);
		this.diTexture = texture(di);
		this.dataTextures = [this.restTexture, this.diTexture, this.neighbourLists.heads, this.neighbourLists.items, this.holderLists.heads, this.holderLists.items];
		this.passes.copy.uniforms.src.value = start;
		this.run(this.passes.copy, this.state);
		this.current = { target: this.state, index: 0 };
	}
	gpuStep(dt) {
		const substeps = this.effectiveSubsteps(), h = dt / substeps, P = this.passes, t = this.twin;
		const drag = { index: this.mouseIndex(), target: this.dragTarget || [0, 0, 0] }, texel = this.dragTexel(drag);
		const S1 = P.stress.uniforms, F = P.forces.uniforms, M = P.move.uniforms, V = P.velocity.uniforms;
		for (const U of [S1, F]) U.grid.value = [this.width, this.height];
		S1.material.value.set(t.young, t.poisson, t.volumeStiffness);
		S1.rest_tex.value = this.restTexture;
		S1.heads_tex.value = this.neighbourLists.heads; S1.items_tex.value = this.neighbourLists.items;
		F.heads_tex.value = this.holderLists.heads; F.items_tex.value = this.holderLists.items;
		F.gravity.value.set(0, this.gravity, 0);
		F.damping.value.set(t.damping, t.massDamping);
		F.mouse.value.set(this.mouseSpring.ks, this.mouseSpring.kd, this.mouseSpring.maxForce);
		F.drag_texel.value.set(texel[0], texel[1]);
		F.drag_target.value.fromArray(drag.target);
		[F.f0_tex.value, F.f1_tex.value, F.f2_tex.value] = this.f.textures;
		F.di_tex.value = this.diTexture;
		F.pin_tex.value = M.pin_tex.value = V.pin_tex.value = this.pinTexture;
		M.h.value = V.h.value = h;
		setObstacles(V, this.sceneObstacles(dt, t.friction));
		this.passCount = 0;
		// passes 1 and 2: the accelerations into 'a' at the positions x, velocities v
		const accelerations = (x, v, a) => {
			S1.x_tex.value = x;
			this.run(P.stress, this.f);
			F.x_tex.value = x; F.v_tex.value = v;
			this.run(P.forces, a);
			this.passCount += 2;
		};
		for (let s = 0; s < substeps; s++) {
			const x = this.state.textures[0], v = this.state.textures[1];
			accelerations(x, v, this.a0);
			M.x_tex.value = x; M.v_tex.value = v; M.a_tex.value = this.a0.texture;
			this.run(P.move, this.moved);
			accelerations(this.moved.texture, v, this.a1);
			V.x_tex.value = this.moved.texture; V.v_tex.value = v; V.a0_tex.value = this.a0.texture; V.a1_tex.value = this.a1.texture;
			this.run(P.velocity, this.spare);
			[this.state, this.spare] = [this.spare, this.state];
			this.passCount += 2;
		}
		this.current = { target: this.state, index: 0 };
	}
	makeReference() {
		const ref = new GpuMeshlessFemReference();
		Object.assign(ref.material, this.material);
		Object.assign(ref.mouseSpring, this.mouseSpring);
		ref.gravity = this.gravity;
		ref.autoSubsteps = this.autoSubsteps;
		return ref;
	}
}

// ---------------------------------------------------------------- GPU Meshless Cloth
// The meshless Kirchhoff-Love shell (Yuan et al. 2009, #90) on GPU Implicit
// Euler's passes, as demos/common/gpu_implicit.h's CreateCells: the shape
// functions and each node's cell stiffness from core.MeshlessCloth (built
// once on the CPU), each node's support and each particle's cells as index
// lists, the cells' K in three textures of block rows 2048 wide;
// meshless_cloth/rotation.frag each node's rotation (ping-pong: it starts
// from the last), meshless_cloth/assemble.frag the matrix's blocks
// A_JQ = sum R K R^T once a substep, b.frag and multiply.frag compiled with
// CELLS, b's forces gathered from each particle's cells and the products
// from its blocks (meshless_cloth/cells.glsl);
// core.MeshlessCloth.stepGpu is the same on the CPU.
const BLOCKS_WIDTH = 2048;		// meshless_cloth/cells.glsl's kBlocksWidth
export class GpuMeshlessCloth extends gpuMethod(GpuMeshlessClothReference) {
	constructor(renderer) {
		super(renderer);
		const u = (value) => ({ value });
		const V3 = () => u(new THREE.Vector3());
		const cells = () => ({ grid: u([1, 1]), mouse: V3(), h: u(0), drag_texel: u(new THREE.Vector2(-1, -1)), drag_target: V3(), pin_tex: u(null),
			x_tex: u(null), rest_tex: u(null), cells_heads_tex: u(null), cells_items_tex: u(null), support_heads_tex: u(null), support_items_tex: u(null),
			k0_tex: u(null), k1_tex: u(null), k2_tex: u(null), rot0_tex: u(null), rot1_tex: u(null), rot2_tex: u(null),
			pairs_heads_tex: u(null), pairs_items_tex: u(null), a0_tex: u(null), a1_tex: u(null), a2_tex: u(null) });
		const inSolver = () => ({ lists: u(null), thickness: u(0.01), reach: u(0.01), evaluate_now: u(0), ogc_k: u(1e4), ogc_friction: u(0), ogc_eps: u(1e-4) });
		this.passes = {
			...implicitSolverPasses(this),
			normals: this.pass(S.COMMON_NORMALS, { x_tex: u(null), grid: u([1, 1]) }),
			bCells: this.pass('#define CELLS\n' + S.IMPLICIT_EULER_B, { ...cells(), v_tex: u(null), gravity: V3(), damping: u(0) }),
			multiplyCells: this.pass('#define CELLS\n' + S.IMPLICIT_EULER_MULTIPLY, { ...cells(), w_tex: u(null), damping: u(new THREE.Vector2()) }),
			// with SELF_CONTACTS (#96, OGC's contact model): the self-contacts in the step (A's samplers: the blocks, the lists and v_tex)
			bCellsSelf: this.pass(LIST_TEXTURES + '#define SELF_CONTACTS\n#define CELLS\n' + S.IMPLICIT_EULER_B, { ...cells(), v_tex: u(null), gravity: V3(), damping: u(0),
				...inSolver() }),
			multiplyCellsSelf: this.pass(LIST_TEXTURES + '#define SELF_CONTACTS\n#define CELLS\n' + S.IMPLICIT_EULER_MULTIPLY, { ...cells(), w_tex: u(null), v_tex: u(null),
				damping: u(new THREE.Vector2()), ...inSolver() }),
			assemble: this.pass(S.MESHLESS_CLOTH_ASSEMBLE, { grid: u([1, 1]), entry_heads_tex: u(null), entry_items_tex: u(null),
				k0_tex: u(null), k1_tex: u(null), k2_tex: u(null), rot0_tex: u(null), rot1_tex: u(null), rot2_tex: u(null) }),
			cellRotation: this.pass(S.MESHLESS_CLOTH_ROTATION, { x_tex: u(null), grid: u([1, 1]), support_heads_tex: u(null), support_items_tex: u(null),
				frame0_tex: u(null), frame1_tex: u(null), frame2_tex: u(null), rot0_tex: u(null), rot1_tex: u(null), rot2_tex: u(null) }),
		};
		this.vself = new VelocitySelf(this);		// the self-collision on the velocities
		this.implicitContacts = true;		// with OGC's contact model, the self-contacts in the implicit step (#96)
	}
	get name() { return 'GPU Meshless Cloth (GLSL)'; }
	get description() {
		return 'Meshless cloth (Yuan et al. 2009) in GLSL fragment shaders: a Kirchhoff-Love shell with radial basis shape functions in the cloth\'s (u, v) ' +
			'plane, each node\'s rotation a pass, the matrix\'s blocks R K R^T added up once a substep from index textures, on GPU Implicit Euler\'s conjugate gradients.';
	}
	canRunContactScenes() { return true; }
	// 16 substeps of 25 iterations in a contact scene, as GPU Implicit Euler
	initSolver() {
		const was = !!this.substepsInScene;
		super.initSolver();
		if (was !== !!this.substepsInScene) this.material.iterations = this.substepsInScene ? 25 : 50;
	}
	drawUI(folder) {
		super.drawUI(folder);
		folder.add(this.material, 'iterations', 1, 400, 1).name('CG iterations (always all)');
	}
	solverTextures() {
		return [
			this.shownTexture('velocities', this.current.target, 1, 3, 'v (m/s) at the end of the last substep'),
			this.shownTexture('b', this.b, 0, 3, 'the right-hand side M v + h f - h df/dv v'),
			this.shownTexture('R (column 0)', this.rotTargets[this.rotK], 0, 3, 'each node\'s rotation (Higham\'s iteration), its first column'),
		];
	}
	createState(start) {
		implicitSolverState(this);
		this.targets.push(...this.vself.create());
		const t = this.solver, n = this.particles.n, w = this.width, texels = w * this.height;
		const rest = new Float32Array(4 * texels), frames = [0, 1, 2].map(() => new Float32Array(4 * texels)), id = [0, 1, 2].map(() => new Float32Array(4 * texels));
		const base = new Int32Array(n);
		let blocks = 0;
		for (let i = 0; i < n; i++) { base[i] = blocks; blocks += t.supportOf[i].length ** 2; }
		const support = [], held = [];
		for (let i = 0; i < n; i++) {
			rest.set([t.rest.x[i], t.rest.y[i], t.rest.z[i], 0], 4 * i);
			const f = t.restFrameInv[i];		// row-major: column q is f[q], f[3 + q], f[6 + q]
			for (let q = 0; q < 3; q++) { frames[q].set([f[q], f[3 + q], f[6 + q], 0], 4 * i); id[q][4 * i + q] = 1; }
			const s = t.supportOf[i], g = t.grad[i];
			support.push(Array.from(s, (j, a) => [j, g[2 * a], g[2 * a + 1], 0]));
			held.push(t.cellsOf[i].map(({ cell, place }) => [cell, place, base[cell] + place * t.supportOf[cell].length, 0]));
		}
		const rows = Math.max(1, Math.ceil(blocks / BLOCKS_WIDTH)), k = [0, 1, 2].map(() => new Float32Array(4 * BLOCKS_WIDTH * rows));
		for (let i = 0; i < n; i++) {
			const kc = t.cellK[i];
			for (let b = 0; b < kc.length / 9; b++)
				for (let q = 0; q < 3; q++) k[q].set([kc[9 * b + 3 * q], kc[9 * b + 3 * q + 1], kc[9 * b + 3 * q + 2], 0], 4 * (base[i] + b));
		}
		for (const x of this.cellTextures || []) x.dispose();
		const texture = (array, tw, th) => {
			const x = new THREE.DataTexture(array, tw, th, THREE.RGBAFormat, THREE.FloatType);
			x.needsUpdate = true;
			return x;
		};
		this.supportLists = this.indexLists(support);
		this.cellLists = this.indexLists(held);
		// the assembled matrix's blocks A_JQ (meshless_cloth/assemble.frag): one for
		// each pair of particles sharing a cell, in each particle's pairs list
		// [Q, block], each block's cells in entry lists [I, K^I_aq's block]
		const pairs = Array.from({ length: n }, () => []), entries = [], entryOf = Array.from({ length: n }, () => new Map());
		for (let i = 0; i < n; i++) {
			const sup = t.supportOf[i], ns = sup.length;
			for (let a = 0; a < ns; a++)
				for (let q = 0; q < ns; q++) {
					let e = entryOf[sup[a]].get(sup[q]);
					if (e === undefined) {
						e = entries.length;
						entryOf[sup[a]].set(sup[q], e);
						pairs[sup[a]].push([sup[q], e, 0, 0]);
						entries.push([]);
					}
					entries[e].push([i, base[i] + a * ns + q, 0, 0]);
				}
		}
		const aRows = Math.max(1, Math.ceil(entries.length / BLOCKS_WIDTH));
		this.pairLists = this.indexLists(pairs);
		this.entryLists = this.indexLists(entries, BLOCKS_WIDTH, aRows);
		this.aTarget = this.target(3, BLOCKS_WIDTH, aRows);
		this.targets.push(this.aTarget);
		this.restTexture = texture(rest, w, this.height);
		this.frameTextures = frames.map((a) => texture(a, w, this.height));
		this.kTextures = k.map((a) => texture(a, BLOCKS_WIDTH, rows));
		this.rotStart = id.map((a) => texture(a, w, this.height));		// the identity, before the first rotation pass
		this.cellTextures = [this.restTexture, ...this.frameTextures, ...this.kTextures, ...this.rotStart, this.supportLists.heads, this.supportLists.items,
			this.cellLists.heads, this.cellLists.items, this.pairLists.heads, this.pairLists.items, this.entryLists.heads, this.entryLists.items];
		this.rotTargets = [this.target(3), this.target(3)];
		this.targets.push(...this.rotTargets);
		this.rotK = 0;
		this.rotNow = this.rotStart;
		implicitSolverStart(this, start);
	}
	gpuStep(dt) {
		this.syncSolver();
		const m = this.material, P = this.passes, R = P.cellRotation.uniforms;
		R.grid.value = [this.width, this.rows];
		R.support_heads_tex.value = this.supportLists.heads; R.support_items_tex.value = this.supportLists.items;
		[R.frame0_tex.value, R.frame1_tex.value, R.frame2_tex.value] = this.frameTextures;
		const A = P.assemble.uniforms;
		A.grid.value = [this.width, this.rows];
		A.entry_heads_tex.value = this.entryLists.heads; A.entry_items_tex.value = this.entryLists.items;
		[A.k0_tex.value, A.k1_tex.value, A.k2_tex.value] = this.kTextures;
		this.matrixFreeStep(dt, {
			B: P.bCells, M: P.multiplyCells, BSelf: P.bCellsSelf, MSelf: P.multiplyCellsSelf, substeps: m.substeps, iterations: m.iterations, tolerance: this.solver.tolerance, friction: this.solver.friction,
			massDamping: m.massDamping, stiffnessDamping: m.stiffnessDamping, mouse: this.mouseSpring, gravity: [0, this.gravity, 0], self: true, rebind: true,
			bind: (U) => {
				U.rest_tex.value = this.restTexture;
				U.cells_heads_tex.value = this.cellLists.heads; U.cells_items_tex.value = this.cellLists.items;
				U.support_heads_tex.value = this.supportLists.heads; U.support_items_tex.value = this.supportLists.items;
				[U.k0_tex.value, U.k1_tex.value, U.k2_tex.value] = this.kTextures;
				[U.rot0_tex.value, U.rot1_tex.value, U.rot2_tex.value] = this.rotNow;
				U.pairs_heads_tex.value = this.pairLists.heads; U.pairs_items_tex.value = this.pairLists.items;
				[U.a0_tex.value, U.a1_tex.value, U.a2_tex.value] = this.aTarget.textures;
			},
			rotate: (x) => {
				R.x_tex.value = x;
				[R.rot0_tex.value, R.rot1_tex.value, R.rot2_tex.value] = this.rotNow;
				this.rotK = 1 - this.rotK;
				this.run(P.cellRotation, this.rotTargets[this.rotK]);
				this.rotNow = this.rotTargets[this.rotK].textures;
				// the blocks A_JQ = sum R K R^T for this substep's products
				[A.rot0_tex.value, A.rot1_tex.value, A.rot2_tex.value] = this.rotNow;
				this.run(P.assemble, this.aTarget);
			},
		});
	}
	makeReference() {
		const ref = new GpuMeshlessClothReference();
		Object.assign(ref.material, this.material);
		Object.assign(ref.mouseSpring, this.mouseSpring);
		ref.gravity = this.gravity;
		return ref;
	}
}
GpuMeshlessCloth.prototype.matrixFreeStep = GpuImplicit.prototype.matrixFreeStep;		// GPU Implicit Euler's substeps

// ---------------------------------------------------------------- compiling shaders
// a notice over the page while a GPU method's shaders compile (precompile()):
// compilingNotice('...') shows it, compilingNotice(null) hides it
let noticeBox = null;
export function compilingNotice(text) {
	if (!noticeBox) noticeBox = document.getElementById('compiling');		// the page's own, shown from its first paint
	if (!noticeBox) {
		noticeBox = document.createElement('div');
		Object.assign(noticeBox.style, { position: 'fixed', left: '50%', top: '50%', transform: 'translate(-50%, -50%)', padding: '10px 16px',
			background: 'rgba(20, 22, 28, 0.85)', color: '#ddd', font: '14px sans-serif', borderRadius: '6px', pointerEvents: 'none', zIndex: 10 });
		document.body.appendChild(noticeBox);
	}
	noticeBox.textContent = text || '';
	noticeBox.style.display = text ? 'block' : 'none';
}
// two frames, so that a notice shown now is on the screen before a compile that may block
export const afterPaint = () => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
