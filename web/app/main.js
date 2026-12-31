// Last modified: 31 December 2026
// main.js: the OpenCloth web app, the browser version of the C++ app (app/ in
// the repository): one page with every method. Pick one, change its
// parameters, pause, step or reset it, drag the cloth, and compare how long
// the methods take. three.js draws, lil-gui is the panel, the timing plots
// are drawn on a canvas. The methods are in methods.js, the solvers in core.js,
// the collision code (contacts, broad phase, CCD, self-collision) in collision.js.
// Explicit and semi-implicit Euler show their stability (the circle test and the
// regions) in a panel of plots. Implicit Euler also shows its force derivatives (the springs coloured, and
// heatmaps of df/dx and df/dv) and its stability (the circle test) in a panel
// of plots. The GPU methods (gpu_method.js) simulate the cloth in fragment
// shaders and draws it from its textures (drawGpu).
//
// Mouse: left drag on the cloth pulls a particle (a pinned corner follows the
// mouse), left drag elsewhere turns the camera, right or middle drag moves it,
// the wheel zooms. Keys: Space pauses, S steps when paused, R resets.
// URL: ?method=N starts with method N (0 = the first); ?scene=N with contact
// benchmark scene N (1 to 5; 0 the 0.1 demos'); ?shape=N with still shape N
// (0 none, 1 the table, 2 the torus); ?body=1 with the soft body; ?wind=S
// with the wind on at S m/s; ?gputextures=1 with the GPU textures window open.
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import GUI from 'three/addons/libs/lil-gui.module.min.js';
import { FixedTimeStep, countIntersections } from './core.js';
import { ClothMethod, makeMethods, sceneShapes } from './methods.js';
import { GpuPbd, GpuMassSpring, GpuImplicit, GpuExplicitEuler, GpuSemiImplicitEuler, GpuMidpoint, GpuRK4, GpuImex, GpuXpbd, GpuSbd, GpuPd, GpuVbd, GpuAvbd, GpuCorotatedFem, GpuEsic, GpuMeshlessFem, GpuMeshlessCloth, compilingNotice, afterPaint } from './gpu_method.js';
import { TexturesWindow } from './gpu_debug.js';
import { profile, gpuProfile } from './profile.js';

// the viridis colour map of the C++ app (ImPlot's), t in 0..1 -> [r, g, b] in 0..1
const VIRIDIS = [[68, 1, 84], [72, 36, 117], [65, 68, 135], [53, 95, 141], [42, 120, 142], [33, 145, 140],
	[34, 168, 132], [68, 191, 112], [122, 209, 81], [189, 223, 38], [253, 231, 37]];
function viridis(t) {
	const x = Math.min(1, Math.max(0, t)) * (VIRIDIS.length - 1), i = Math.min(VIRIDIS.length - 2, Math.floor(x)), f = x - i;
	return VIRIDIS[i].map((c, k) => (c + f * (VIRIDIS[i + 1][k] - c)) / 255);
}
const css = (rgb) => `rgb(${rgb.map((c) => Math.round(c * 255)).join(',')})`;

// ---------------------------------------------------------------- renderer, camera, scene
const renderer = new THREE.WebGLRenderer({ antialias: true });
// three.js checks each shader for errors as it links it, which waits for the
// compile; only with ?debug
renderer.debug.checkShaderErrors = new URLSearchParams(window.location.search).has('debug');
renderer.setPixelRatio(window.devicePixelRatio);
renderer.setSize(window.innerWidth, window.innerHeight);
document.body.appendChild(renderer.domElement);

const scene = new THREE.Scene();
scene.background = new THREE.Color(0x2e333d);
scene.add(new THREE.HemisphereLight(0xffffff, 0x404040, 1.2));
const sun = new THREE.DirectionalLight(0xffffff, 2.0);
sun.position.set(3, 10, 6);
scene.add(sun);

// the orbit camera of the C++ app: target, yaw, pitch and distance
const camera = new THREE.PerspectiveCamera(45, window.innerWidth / window.innerHeight, 0.1, 1000);
const target = new THREE.Vector3(0, 2.2, 0.8);
{
	const yaw = THREE.MathUtils.degToRad(55), pitch = THREE.MathUtils.degToRad(18), distance = 10;
	camera.position.set(
		target.x + distance * Math.sin(yaw) * Math.cos(pitch),
		target.y + distance * Math.sin(pitch),
		target.z + distance * Math.cos(yaw) * Math.cos(pitch));
}
const controls = new OrbitControls(camera, renderer.domElement);
controls.target.copy(target);
controls.mouseButtons = { LEFT: THREE.MOUSE.ROTATE, MIDDLE: THREE.MOUSE.PAN, RIGHT: THREE.MOUSE.PAN };
controls.update();

// the ground: a grid of 1 m squares
scene.add(new THREE.GridHelper(20, 20, 0x737373, 0x737373));

// ---------------------------------------------------------------- the view: what a method draws into
// Built for one cloth topology; rebuilt when the particle count changes.
class View {
	constructor() {
		this.group = new THREE.Group();
		scene.add(this.group);
		this.display = { surface: true, edges: true, particles: false, 'GPU textures': false };
		this.ellipsoid = new THREE.Mesh(new THREE.SphereGeometry(1, 30, 30),
			new THREE.MeshStandardMaterial({ color: 0x8c8c99, roughness: 0.8 }));
		this.ellipsoid.matrixAutoUpdate = false;
		scene.add(this.ellipsoid);
		// the still shapes (#30): the table flat, the torus smooth
		const shapes = sceneShapes(), material = new THREE.MeshStandardMaterial({ color: 0x9e9a94, roughness: 0.8, side: THREE.DoubleSide });
		this.shapes = [shapes.tableMesh, shapes.torusMesh].map((m, k) => {
			const g = new THREE.BufferGeometry();
			g.setAttribute('position', new THREE.Float32BufferAttribute(m.vertices.flat(), 3));
			g.setIndex(m.triangles);
			const geometry = k === 0 ? g.toNonIndexed() : g;
			geometry.computeVertexNormals();
			const mesh = new THREE.Mesh(geometry, material);
			mesh.visible = false;
			scene.add(mesh);
			return mesh;
		});
		// the contact scenes' sphere (with eight meridians turning with it) and funnel
		this.sphere = new THREE.Mesh(new THREE.SphereGeometry(1, 40, 30), new THREE.MeshStandardMaterial({ color: 0x8c8c99, roughness: 0.8 }));
		this.meridians = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0x4d4d59 }));
		this.funnel = null;
		for (const o of [this.sphere, this.meridians]) { o.visible = false; o.frustumCulled = false; scene.add(o); }
		// the collision pass's debug drawing (drawDebug())
		this.debugLines = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ vertexColors: true, depthTest: false }));
		this.debugPoints = new THREE.Points(new THREE.BufferGeometry(), new THREE.PointsMaterial({ vertexColors: true, size: 7, sizeAttenuation: false, depthTest: false }));
		for (const o of [this.debugLines, this.debugPoints]) { o.visible = false; o.frustumCulled = false; o.renderOrder = 1; scene.add(o); }
		// the wind's arrow (drawArrow())
		this.arrow = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0x66ccff }));
		this.arrow.frustumCulled = false;
		this.arrow.visible = false;
		scene.add(this.arrow);
		this.n = -1;
	}

	// an arrow from 'from' along 'v' with a head of four strokes; after drawCloth()
	drawArrow(from, v) {
		const to = from.map((c, k) => c + v[k]), len = Math.hypot(...v), points = [...from, ...to];
		if (len > 1e-3) {
			const d = v.map((c) => c / len), cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
			let side = cross(d, Math.abs(d[1]) < 0.9 ? [0, 1, 0] : [1, 0, 0]);
			const sl = Math.hypot(...side);
			side = side.map((c) => c / sl);
			const up = cross(side, d);
			for (const e of [side, side.map((c) => -c), up, up.map((c) => -c)]) points.push(...to, ...to.map((c, k) => c - 0.15 * d[k] + 0.08 * e[k]));
		}
		this.arrow.geometry.dispose();
		this.arrow.geometry = new THREE.BufferGeometry();
		this.arrow.geometry.setAttribute('position', new THREE.Float32BufferAttribute(points, 3));
		this.arrow.visible = true;
	}

	build(cloth, layers = 1) {
		this.group.clear();
		const p = cloth.particles;
		this.n = p.n;
		this.built = cloth;
		this.position = new THREE.BufferAttribute(new Float32Array(3 * p.n), 3);
		this.position.setUsage(THREE.DynamicDrawUsage);

		const surface = new THREE.BufferGeometry();
		surface.setAttribute('position', this.position);
		surface.setIndex(new THREE.BufferAttribute(cloth.triangles, 1));
		// scene 5's layers each their own colour (red, blue, yellow), so that one
		// through another shows; they are equal grids, one after another
		this.layered = layers > 1;
		if (this.layered) {
			const shades = [[0.86, 0.32, 0.3], [0.3, 0.55, 0.86], [0.93, 0.72, 0.25]], per = p.n / layers, colors = new Float32Array(3 * p.n);
			const linear = (c) => (c <= 0.04045 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4);
			for (let i = 0; i < p.n; i++) shades[Math.floor(i / per) % 3].forEach((c, k) => { colors[3 * i + k] = linear(c); });
			surface.setAttribute('color', new THREE.BufferAttribute(colors, 3));
		}
		this.surfaceGeometry = surface;
		this.surface = new THREE.Mesh(surface, new THREE.MeshStandardMaterial({
			color: 0xd97340, side: THREE.DoubleSide, roughness: 0.9, vertexColors: this.layered,
			polygonOffset: true, polygonOffsetFactor: 1, polygonOffsetUnits: 1,	// the edges are drawn over it
		}));

		const edges = new THREE.BufferGeometry();
		edges.setAttribute('position', this.position);
		edges.setIndex(new THREE.BufferAttribute(cloth.surfaceEdges || cloth.edges, 1));	// a soft body's surface edges only
		this.edges = new THREE.LineSegments(edges, new THREE.LineBasicMaterial({ color: 0x26263a }));

		const points = new THREE.BufferGeometry();
		points.setAttribute('position', this.position);
		this.points = new THREE.Points(points, new THREE.PointsMaterial({ color: 0xffffff, size: 4, sizeAttenuation: false }));

		// the dragged particle and the mouse spring
		this.dragLine = new THREE.Line(new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(), new THREE.Vector3()]),
			new THREE.LineBasicMaterial({ color: 0x00ffff }));
		this.dragPoint = new THREE.Points(new THREE.BufferGeometry().setFromPoints([new THREE.Vector3()]),
			new THREE.PointsMaterial({ color: 0x00ffff, size: 8, sizeAttenuation: false }));
		// springs in colours (implicit Euler's derivatives), drawn instead of the edges
		this.springLines = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ vertexColors: true }));
		// lines a method adds (the BVH's boxes)
		this.extraLines = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0xffffff }));
		// a method's elements, each in its colour (corotated FEM's debug view), their edges and rotation frames
		this.elementMesh = new THREE.Mesh(new THREE.BufferGeometry(), new THREE.MeshStandardMaterial({
			vertexColors: true, side: THREE.DoubleSide, roughness: 0.9, flatShading: true,
			polygonOffset: true, polygonOffsetFactor: 1, polygonOffsetUnits: 1 }));
		this.elementEdges = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0x1f1f29 }));
		this.elementFrames = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ vertexColors: true }));
		for (const o of [this.surface, this.edges, this.points, this.dragLine, this.dragPoint, this.springLines, this.extraLines,
			this.elementMesh, this.elementEdges, this.elementFrames]) {
			o.frustumCulled = false;
			this.group.add(o);
		}
	}

	// called by ClothMethod.render(); contact: { scene, time } in a contact scene (contact_scenes.js), else null
	drawCloth(cloth, ellipsoidTransform, drag, dragTarget, contact = null) {
		const p = cloth.particles;
		this.group.visible = true;
		if (this.gpuGroup) this.gpuGroup.visible = false;
		if (p.n !== this.n || cloth !== this.built) this.build(cloth, contact ? contact.scene.layers : 1);
		const a = this.position.array;
		for (let i = 0; i < p.n; i++) { a[3 * i] = p.x[i]; a[3 * i + 1] = p.y[i]; a[3 * i + 2] = p.z[i]; }
		this.position.needsUpdate = true;
		this.surface.visible = this.display.surface;
		this.edges.visible = this.display.edges;
		this.points.visible = this.display.particles;
		this.springLines.visible = false;				// drawSpringColors() shows them
		this.extraLines.visible = false;				// drawLines() shows them
		this.arrow.visible = false;						// drawArrow() shows it
		this.elementMesh.visible = this.elementEdges.visible = this.elementFrames.visible = false;	// drawElements() shows them
		if (this.gpuDrag) this.gpuDrag.visible = false;
		this.debugLines.visible = this.debugPoints.visible = false;		// drawDebug() shows them
		this.surface.material.color.setHex(this.layered ? 0xffffff : 0xd97340);
		if (this.display.surface) this.surfaceGeometry.computeVertexNormals();

		this.ellipsoid.visible = ClothMethod.scene.ellipsoid && !contact;
		this.ellipsoid.matrix.fromArray(ellipsoidTransform);
		this.shapes.forEach((m, k) => { m.visible = !contact && ClothMethod.scene.shape === sceneShapes().names[k + 1]; });
		this.drawContactScene(contact);

		const dragging = drag !== -1;
		this.dragLine.visible = this.dragPoint.visible = dragging;
		if (dragging) {
			const line = this.dragLine.geometry.attributes.position;
			line.setXYZ(0, p.x[drag], p.y[drag], p.z[drag]);
			line.setXYZ(1, dragTarget[0], dragTarget[1], dragTarget[2]);
			line.needsUpdate = true;
			const pt = this.dragPoint.geometry.attributes.position;
			pt.setXYZ(0, p.x[drag], p.y[drag], p.z[drag]);
			pt.needsUpdate = true;
		}
	}

	// a contact scene's obstacles: the sphere, turned as far as it has spun, and the funnel
	drawContactScene(contact) {
		const s = contact && contact.scene;
		this.sphere.visible = this.meridians.visible = !!(s && s.sphere);
		if (this.funnel) this.funnel.visible = false;
		if (!s) return;
		if (s.sphere) {
			this.sphere.position.set(...s.centre);
			this.sphere.scale.setScalar(s.radius);
			const turn = s.sphereAngle(contact.time), lift = 1.003 * s.radius, c = s.centre, pts = [];
			for (let m = 0; m < 8; m++) {
				const a = turn + (m * Math.PI) / 4;
				for (let k = 0; k < 24; k++)
					for (let e = 0; e < 2; e++) {
						const t = ((k + e) * Math.PI) / 24;
						pts.push(c[0] + lift * Math.sin(t) * Math.cos(a), c[1] + lift * Math.cos(t), c[2] - lift * Math.sin(t) * Math.sin(a));
					}
			}
			this.meridians.geometry.dispose();
			this.meridians.geometry = new THREE.BufferGeometry();
			this.meridians.geometry.setAttribute('position', new THREE.Float32BufferAttribute(pts, 3));
		}
		if (s.funnel) {
			if (!this.funnel || this.funnelOf !== s.funnel) {
				if (this.funnel) scene.remove(this.funnel);
				const g = new THREE.BufferGeometry();
				g.setAttribute('position', new THREE.Float32BufferAttribute(s.funnel.vertices.flat(), 3));
				g.setIndex(s.funnel.triangles);
				g.computeVertexNormals();
				this.funnel = new THREE.Mesh(g, new THREE.MeshStandardMaterial({ color: 0x9e9a94, roughness: 0.8, side: THREE.DoubleSide, transparent: true, opacity: 0.85 }));
				this.funnelOf = s.funnel;
				scene.add(this.funnel);
			}
			this.funnel.visible = true;
		}
	}

	// the collision pass's debug drawing (ClothMethod.collisionDebug()): { lines:
	// [{ points, color }], points: [{ points, color }] }, over everything. After drawCloth().
	drawDebug(data) {
		const linear = (c) => (c <= 0.04045 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4);
		const fill = (object, groups) => {
			const pos = [], col = [];
			for (const g of groups) {
				const c = g.color.map(linear);
				for (let k = 0; k < g.points.length; k += 3) { pos.push(g.points[k], g.points[k + 1], g.points[k + 2]); col.push(...c); }
			}
			object.geometry.dispose();
			object.geometry = new THREE.BufferGeometry();
			object.geometry.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3));
			object.geometry.setAttribute('color', new THREE.Float32BufferAttribute(col, 3));
			object.visible = pos.length > 0;
		};
		fill(this.debugLines, data.lines);
		fill(this.debugPoints, data.points);
	}

	// a method that draws its own cloth (the GPU methods: from their textures), with
	// the dragged particle at dragPosition (or null)
	drawGpu(method, dragPosition) {
		this.group.visible = false;
		this.arrow.visible = false;
		this.debugLines.visible = this.debugPoints.visible = false;
		const contact = method.inContactScene() ? { scene: method.contactScene, time: method.sceneTime } : null;
		this.drawContactScene(contact);
		if (this.gpuGroup !== method.group) {
			if (this.gpuGroup) scene.remove(this.gpuGroup);
			this.gpuGroup = method.group;
			scene.add(this.gpuGroup);
		}
		this.gpuGroup.visible = true;
		method.surface.visible = this.display.surface;
		method.edges.visible = this.display.edges;
		method.points.visible = this.display.particles;
		this.ellipsoid.visible = ClothMethod.scene.ellipsoid && !contact;
		this.ellipsoid.matrix.fromArray(method.ellipsoid.transform);
		this.shapes.forEach((m) => { m.visible = false; });		// the GPU methods: not the still shapes
		// the mouse spring, outside the hidden group
		if (!this.gpuDrag) {
			this.gpuDrag = new THREE.Line(new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(), new THREE.Vector3()]),
				new THREE.LineBasicMaterial({ color: 0x00ffff }));
			this.gpuDrag.frustumCulled = false;
			scene.add(this.gpuDrag);
		}
		this.gpuDrag.visible = !!dragPosition;
		if (dragPosition) {
			const line = this.gpuDrag.geometry.attributes.position;
			line.setXYZ(0, ...dragPosition);
			line.setXYZ(1, ...method.dragTarget);
			line.needsUpdate = true;
		}
	}

	// line segments { points: [x, y, z, ...], color: [r, g, b] } over the cloth,
	// or null: none. After drawCloth().
	drawLines(lines) {
		if (!lines || !lines.points.length) return;
		const count = lines.points.length / 3;
		let geometry = this.extraLines.geometry;
		if (!geometry.attributes.position || geometry.attributes.position.array.length < 3 * count) {
			geometry.dispose();
			geometry = new THREE.BufferGeometry();
			geometry.setAttribute('position', new THREE.BufferAttribute(new Float32Array(3 * count), 3).setUsage(THREE.DynamicDrawUsage));
			this.extraLines.geometry = geometry;
		}
		geometry.attributes.position.array.set(lines.points);
		geometry.attributes.position.needsUpdate = true;
		geometry.setDrawRange(0, count);
		this.extraLines.material.color.setRGB(...lines.color, THREE.SRGBColorSpace);
		this.extraLines.visible = true;
	}

	// a method's elements instead of the surface and the edges (corotated FEM's
	// debug view): { triangles: xyz per vertex, values: one per vertex (null:
	// all orange; Infinity: magenta, an element inside out), lo, hi, edges:
	// line points, frames: { points, colors } or null }, in the viridis colours
	// from lo to hi, or in colors (r, g, b per vertex) if given (VBD's
	// vertex colours). After drawCloth().
	drawElements(data) {
		if (!data) return;
		const linear = (c) => (c <= 0.04045 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4);
		const n = data.triangles.length / 3, colors = data.colors || new Float32Array(3 * n), span = data.hi - data.lo;
		for (let k = 0; k < n && !data.colors; k++) {
			const v = data.values ? data.values[k] : null;
			const c = v === null ? [0.85, 0.45, 0.25] : v === Infinity ? [1, 0, 1] : viridis(span > 0 ? (v - data.lo) / span : 0.5);
			colors[3 * k] = c[0]; colors[3 * k + 1] = c[1]; colors[3 * k + 2] = c[2];
		}
		data.colors = colors;
		const set = (object, attributes) => {
			const g = new THREE.BufferGeometry();
			for (const [name, array] of Object.entries(attributes)) g.setAttribute(name, new THREE.BufferAttribute(array, 3));
			object.geometry.dispose();
			object.geometry = g;
			object.visible = true;
		};
		set(this.elementMesh, { position: data.triangles, color: data.colors.map(linear) });
		this.elementMesh.geometry.computeVertexNormals();
		if (this.display.edges) set(this.elementEdges, { position: data.edges });
		if (data.frames) set(this.elementFrames, { position: data.frames.points, color: data.frames.colors.map(linear) });
		this.surface.visible = this.edges.visible = false;
	}

	// springs in the colours of their values (methods.js: springColors()), over
	// a grey surface and instead of the edges; null: none. After drawCloth().
	drawSpringColors(data) {
		if (!data) return;
		const count = data.values.length;
		let geometry = this.springLines.geometry;
		if (!geometry.attributes.position || geometry.attributes.position.count !== 2 * count) {
			geometry.dispose();
			geometry = new THREE.BufferGeometry();
			geometry.setAttribute('position', new THREE.BufferAttribute(new Float32Array(6 * count), 3).setUsage(THREE.DynamicDrawUsage));
			geometry.setAttribute('color', new THREE.BufferAttribute(new Float32Array(6 * count), 3).setUsage(THREE.DynamicDrawUsage));
			this.springLines.geometry = geometry;
		}
		const x = this.position.array, pos = geometry.attributes.position.array, col = geometry.attributes.color.array;
		const span = data.hi - data.lo;
		// three.js takes vertex colours in linear sRGB
		const linear = (c) => (c <= 0.04045 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4);
		for (let s = 0; s < count; s++) {
			const c = viridis(span > 0 ? (data.values[s] - data.lo) / span : 0.5).map(linear);
			for (let e = 0; e < 2; e++) {
				const i = e ? data.b[s] : data.a[s], o = 6 * s + 3 * e;
				pos[o] = x[3 * i]; pos[o + 1] = x[3 * i + 1]; pos[o + 2] = x[3 * i + 2];
				col[o] = c[0]; col[o + 1] = c[1]; col[o + 2] = c[2];
			}
		}
		geometry.attributes.position.needsUpdate = geometry.attributes.color.needsUpdate = true;
		this.springLines.visible = true;
		this.edges.visible = false;
		this.surface.material.color.setHex(0x595961);
	}
}
const view = new View();

// ---------------------------------------------------------------- the app
class Timing {
	constructor() { this.clear(); }
	clear() {
		this.frameMs = new Float32Array(Timing.history);	// ring buffer
		this.stretch = new Float32Array(Timing.history);	// the same frames: the largest stretch (%)
		this.head = 0; this.frames = 0; this.totalMs = 0; this.steps = 0;
		this.totalStretch = 0; this.mostStretch = 0; this.stretchFrames = 0;
	}
	// stretch < 0: not known (a GPU method)
	add(ms, steps, stretch = -1) {
		this.frameMs[this.head] = ms;
		this.stretch[this.head] = Math.max(stretch, 0);
		if (stretch >= 0) { this.totalStretch += stretch; this.mostStretch = Math.max(this.mostStretch, stretch); this.stretchFrames++; }
		this.head = (this.head + 1) % Timing.history;
		this.frames = Math.min(this.frames + 1, Timing.history);
		this.totalMs += ms; this.steps += steps;
	}
	meanPerStep() { return this.steps ? this.totalMs / this.steps : 0; }
	last() { return this.frames ? this.frameMs[(this.head + Timing.history - 1) % Timing.history] : 0; }
	lastStretch() { return this.frames ? this.stretch[(this.head + Timing.history - 1) % Timing.history] : 0; }
	meanStretch() { return this.stretchFrames ? this.totalStretch / this.stretchFrames : 0; }
	// the recorded frames of frameMs or stretch, oldest first
	values(ring = this.frameMs) {
		const out = [];
		const start = this.frames === Timing.history ? this.head : 0;
		for (let k = 0; k < this.frames; k++) out.push(ring[(start + k) % Timing.history]);
		return out;
	}
}
Timing.history = 600;	// frames in the plot (10 s at 60 frames per second)

const app = {
	methods: [...makeMethods(), new GpuPbd(renderer), new GpuMassSpring(renderer), new GpuImplicit(renderer), new GpuExplicitEuler(renderer), new GpuSemiImplicitEuler(renderer),
		new GpuMidpoint(renderer), new GpuRK4(renderer), new GpuImex(renderer), new GpuXpbd(renderer), new GpuSbd(renderer), new GpuPd(renderer), new GpuVbd(renderer), new GpuAvbd(renderer), new GpuCorotatedFem(renderer), new GpuMeshlessFem(renderer), new GpuMeshlessCloth(renderer), new GpuEsic(renderer)],
	current: 0,
	stepper: new FixedTimeStep(1 / 60, 5),
	paused: false,
	stepOnce: false,
	steps: 0,
	get method() { return this.methods[this.current]; },
	waiting: false,			// for the method's shaders (prepareShaders()): no steps
	timeFirstStep: false,	// the console line after a GPU method's shaders
	shadersLeft: 0,			// the GPU methods' shaders compiled in the background (precompileAll())
};
app.timing = app.methods.map(() => new Timing());

function reset() {
	app.method.init();
	app.stepper.reset();
	app.steps = 0;
	app.crossings = -1; app.mostCrossings = 0;
	dragging = false;
	controls.enabled = true;
	takeView();
	// entering a contact scene turns on self-collision and CCD: the panel shows it
	if (typeof gui !== 'undefined') { showSceneControls(); gui.controllersRecursive().forEach((c) => c.updateDisplay()); }
}

// the camera of a scene just entered (a contact scene's own view, or the 0.1 scene's)
function takeView() {
	const v = app.method.takeView ? app.method.takeView() : null;
	if (!v) return;
	const t = v === 'plain' ? [0, 2.2, 0.8] : v.target, yaw = THREE.MathUtils.degToRad(v === 'plain' ? 55 : v.yaw);
	const pitch = THREE.MathUtils.degToRad(v === 'plain' ? 18 : v.pitch), distance = v === 'plain' ? 10 : v.distance;
	controls.target.set(...t);
	camera.position.set(t[0] + distance * Math.sin(yaw) * Math.cos(pitch), t[1] + distance * Math.sin(pitch), t[2] + distance * Math.cos(yaw) * Math.cos(pitch));
	controls.update();
}

// a GPU method's shaders compiled before its first steps (precompile()), with
// a notice while they compile; the steps wait
async function prepareShaders(m) {
	if (!m.precompile || m.compiled) { compilingNotice(null); return; }		// (the page's notice from its first paint too)
	app.waiting = true;
	compilingNotice(`Compiling shaders for ${m.name}…`);
	const start = performance.now();
	await afterPaint();
	await m.precompile();
	console.log(`${m.name}: shaders compiled in ${(performance.now() - start).toFixed(0)} ms`);
	if (app.method !== m) return;		// another method was chosen meanwhile
	app.waiting = false;
	compilingNotice(null);
	app.timeFirstStep = true;
	app.stepper.reset();		// the compile is not simulated time
}
// then every GPU method's shaders, one method after another, where the
// browser compiles on threads of its own (elsewhere each would block the page)
async function precompileAll() {
	if (!renderer.extensions.has('KHR_parallel_shader_compile')) return;
	const left = app.methods.filter((m) => m.precompile && !m.compiled);
	app.shadersLeft = left.length;
	for (const m of left) {
		await m.precompile();
		app.shadersLeft--;
		await afterPaint();
	}
}

function select(i) {
	if (i === app.current) return;
	app.current = i;
	app.waiting = false;
	app.totalMean = 0;
	compilingNotice(null);
	reset();
	prepareShaders(app.method);
	buildSolverUI();
	showIntegrators(app.method.circleShown);
	textures.setMethod(app.method);
}

// runs the fixed steps for a frame and times them
function simulate(seconds) {
	if (app.waiting) return;
	if (!app.paused) app.stepper.addTime(seconds);
	const start = performance.now();
	let n = 0;
	while (app.stepper.takeStep()) { app.method.step(app.stepper.step); n++; }
	if (app.stepOnce) { app.method.step(app.stepper.step); n++; app.stepOnce = false; }
	if (app.timeFirstStep && n > 0) {		// a GPU method's first steps after its shaders, waited for
		renderer.getContext().finish();
		console.log(`${app.method.name}: first ${n} step${n > 1 ? 's' : ''} in ${(performance.now() - start).toFixed(1)} ms`);
		app.timeFirstStep = false;
	}
	if (n > 0) {
		// a GPU method's own GPU time where the browser reports it (gpuStepMs():
		// 0 until measured); its step() only sends commands to the GPU
		const gpu = app.method.gpuStepMs ? app.method.gpuStepMs() : -1;
		const stretch = app.method.largestStretch ? app.method.largestStretch() : -1;
		if (gpu < 0) app.timing[app.current].add(performance.now() - start, n, stretch < 0 ? -1 : stretch * 100);
		else if (gpu > 0) app.timing[app.current].add(gpu * n, n);
		app.steps += n;
		app.physicsFrames += n;
	}
	if (n > 0) {		// a frame without steps (drawn faster than 60 Hz) keeps the last one's
		app.frameSteps = n;
		app.frameCpuMs = performance.now() - start;		// the CPU's time for the frame's steps (a GPU method's: sending its commands)
	}
	profile.frameEnd(n);
	if (n > 0) {		// the Statistics table's Total, its mean over about 60 frames
		const gpu = app.method.gpuStepMs ? app.method.gpuStepMs() : -1, total = gpu > 0 ? gpu * n : app.frameCpuMs;
		app.totalMean = app.totalMean > 0 ? app.totalMean + (total - app.totalMean) / 60 : total;
	}
}

// ---------------------------------------------------------------- the panel
const gui = new GUI({ title: 'OpenCloth' });
gui.domElement.classList.add('panel');
const names = app.methods.map((m) => m.name);
const ui = {
	method: names[0],
	run: () => { app.paused = !app.paused; runButton.name(app.paused ? 'Run' : 'Pause'); },
	step: () => { if (app.paused) app.stepOnce = true; },
	reset,
};
const methodControl = gui.add(ui, 'method', names).onChange((name) => select(names.indexOf(name)));
// the CPU and the GPU methods in two labelled groups. lil-gui keeps the
// options' positions as indices into names, and an optgroup holds options
// without being one, so the indices still match (a disabled separator option
// would shift them)
{
	const menu = methodControl.$select, options = [...menu.options];
	const groups = [['CPU', (m) => !m.gpuStepMs], ['GPU (GLSL)', (m) => !!m.gpuStepMs]];
	for (const [label, member] of groups) {
		const group = document.createElement('optgroup');
		group.label = label;
		app.methods.forEach((m, k) => { if (member(m)) group.appendChild(options[k]); });
		menu.appendChild(group);
	}
	methodControl.updateDisplay();
}
const description = document.createElement('div');
description.className = 'description';
gui.$children.appendChild(description);
const runButton = gui.add(ui, 'run').name('Pause');
gui.add(ui, 'step').name('Step (when paused)');
gui.add(ui, 'reset').name('Reset');
const statsLine = document.createElement('div');
statsLine.className = 'description';
gui.$children.appendChild(statsLine);
// the cloth's crossings of itself, live (the C++ app's CountCrossings): the
// edge-triangle pairs that cross (core.countIntersections), every
// crossingsEvery frames while self-collision is on (a GPU method's positions
// read back for it), and the most since the reset
const crossingsLine = document.createElement('div');
crossingsLine.className = 'description';
crossingsLine.title = 'Edge-triangle pairs of the cloth that cross: 0 for a cloth that never passes through itself.';
gui.$children.appendChild(crossingsLine);
const crossingsEvery = 10;
app.crossings = -1; app.mostCrossings = 0;
function countCrossings() {
	const m = app.method;
	if (!ClothMethod.collision.self || !m.cloth || !m.cloth.triangles || app.waiting) { app.crossings = -1; return; }
	m.readBack?.();
	app.crossings = countIntersections(m.cloth, m.particles);
	app.mostCrossings = Math.max(app.mostCrossings, app.crossings);
}

const sceneFolder = gui.addFolder('Scene');
const sc = ClothMethod.scene;
// the scene: the 0.1 demos', or a contact benchmark scene (#64), the same for
// every CPU method but meshless FEM, to compare their contact handling
const setupNames = Object.fromEntries(ClothMethod.setups.map((name, k) => [name, k]));
sceneFolder.add(sc, 'setup', setupNames).name('scene').onChange(reset);
const showBody = () => showSceneControls();
const bodyControl = sceneFolder.add(sc, 'body', ['cloth', 'soft body (tetrahedra)']).onChange(() => { showBody(); reset(); });
const quadsControl = sceneFolder.add(sc, 'quads', 4, 60, 1).name('quads per side').onFinishChange(reset);
const gsmControl = sceneFolder.add(sc, 'gsm', 50, 500, 1).name('fabric (g/m²)').onFinishChange(reset);
const densityControl = sceneFolder.add(sc, 'density', 2, 200, 1).name('density (kg/m³)').onFinishChange(reset);
const demoControls = [
	sceneFolder.add(sc, 'ellipsoid').onChange(reset),
	sceneFolder.add(sc, 'shape', sceneShapes().names).name('still shape').onChange(reset),
	sceneFolder.add(sc, 'contact', ['slide', 'stop (0.1 demos)']).name('ellipsoid contact'),
	sceneFolder.add(sc, 'friction', 0, 1, 0.01).name('contact friction'),
	sceneFolder.add(sc, 'margin', 0, 0.2, 0.005).name('collision margin'),
];
const note = document.createElement('div');
note.className = 'note';
sceneFolder.$children.appendChild(note);
const ABOUT = [
	'',
	'A 2 m cloth falls onto a sphere of 0.5 m radius and settles in folds round it.',
	'A 2 m cloth falls onto a sphere of 0.5 m radius resting on the ground, which spins up after 1.5 s: the sphere\'s friction (0.8) winds the cloth round it while the ground\'s (0.3) holds back the hem lying on it.',
	'A ribbon 1 m long and 25 cm wide, held at its ends, which turn opposite ways where they are (half a turn each in 8 s): it narrows in the middle and folds onto itself.',
	'A 1 m cloth falls flat into a funnel, nothing held: it slides down the wall, takes the funnel\'s shape and crumples through its 50 cm neck.',
	'Three 2 m cloths, each turned 15 degrees from the one below, fall onto the sphere of scene 2, which spins up after 1.5 s; the layers drag on each other and on the ground.',
];
// the 0.1 scene's controls, or a contact scene's quads, fabric and description
function showSceneControls() {
	const m = app.method, inScene = !!(m.inContactScene && m.inContactScene() && m.contactScene), soft = sc.body !== 'cloth';
	bodyControl.show(!inScene);
	quadsControl.show(inScene || !soft); gsmControl.show(inScene || !soft); densityControl.show(!inScene && soft);
	for (const c of demoControls) c.show(!inScene);
	if (inScene) {
		const s = m.contactScene;
		note.textContent = `${ABOUT[sc.setup]} ${s.duration} s; friction ${s.friction}, the ground's ${s.ground.friction}; obstacles kept ${s.offset * 100} cm off. ` +
			`Entering these scenes turns on self-collision and CCD (Collision, below). The cloth is softer here: every method's bending ×${s.bendScale}, its shear ×${s.shearScale} (the sliders keep their values).`;
	} else
		note.textContent = (sc.setup > 0 ? 'This method runs the 0.1 scene only. ' : '') +
			'The body, quads, fabric, density, the ellipsoid and the shape restart the simulation. The soft body is a beam of 450 tetrahedra (the mass-spring methods and PBD use their edges); the GPU methods simulate the cloth only, meshless FEM the soft body only. The margin keeps the cloth a fraction of the radius off the ellipsoid (and that many metres off the shape); "stop" with margin 0 is the 0.1 demos\' contact. The GPU methods collide with the ellipsoid and the ground, not the shape.';
}

// the wind (#59), shared by the methods; it does not restart them
const wind = ClothMethod.wind, windFolder = gui.addFolder('Wind').close();
windFolder.add(wind, 'on').name('wind');
windFolder.add(wind, 'speed', 0, 20, 0.1).name('speed (m/s)');
windFolder.add(wind, 'direction', -180, 180, 1).name('direction (°)');
windFolder.add(wind, 'gusts', 0, 10, 0.1).name('gusts (m/s rms)');
windFolder.add(wind, 'gustTime', 0.1, 5, 0.1).name('gust time (s)');
windFolder.add(wind, 'normalDrag', 0, 2, 0.01).name('pressure drag Cₙ');
windFolder.add(wind, 'tangentialDrag', 0, 0.2, 0.001).name('skin friction Cₜ');
windFolder.add(wind, 'arrow');
const windNote = document.createElement('div');
windNote.className = 'note';
windNote.textContent = 'Direction about the vertical: 0° blows along +z, off the held edge; 90° along +x. The force on each triangle: ½ ρ A (Cₙ |uₙ| uₙ + Cₜ |uₜ| uₜ), u the air\'s velocity relative to it. The GPU methods have no wind yet.';
windFolder.$children.appendChild(windNote);

const displayFolder = gui.addFolder('Display').close();
displayFolder.add(view.display, 'surface');
displayFolder.add(view.display, 'edges');
displayFolder.add(view.display, 'particles');
// the GPU methods' float textures, coloured (gpu_debug.js)
const textures = new TexturesWindow();
const texturesController = displayFolder.add(view.display, 'GPU textures').onChange((on) => {
	if (on) { textures.setMethod(app.method); textures.show(); } else textures.hide();
});
textures.onClose = () => { view.display['GPU textures'] = false; texturesController.updateDisplay(); };

// the collision pass (methods.js ClothMethod.collision), shared by the CPU
// cloth methods; built again with the method (the force-based ones have
// "gather every")
let collisionFolder = null;
function buildCollisionUI() {
	if (collisionFolder) { collisionFolder.destroy(); collisionFolder = null; }
	const m = app.method;
	if (!m.collides || !m.canCollide() || m.softBody()) return;
	const c = ClothMethod.collision, f = (collisionFolder = gui.addFolder('Collision'));
	const shown = [];
	const show = () => { for (const [ctrl, when] of shown) ctrl.show(when()); };
	f.add(c, 'self').name('self-collision').onChange(show);
	f.add(c, 'ccd').name('CCD').onChange(show);
	const how = document.createElement('div');
	how.className = 'note';
	how.textContent = m.positionBased() ? 'Every substep, on the solver\'s end positions.'
		: 'In each substep, impulses on the velocities stop close pairs (Bridson et al. 2002); once a step, CCD on the step\'s motion.';
	f.$children.appendChild(how);
	const any = () => c.self || c.ccd;
	shown.push([f.add(c, 'thickness', 0.001, 0.05, 0.001).name('thickness (m)'), any]);
	shown.push([f.add(c, 'selfFriction', 0, 1, 0.01).name('friction between layers'), () => c.self]);
	shown.push([f.add(c, 'ogc').name('contact model: OGC (#96)'), () => c.self]);
	shown.push([f.add(c, 'ogcStiffness', 100, 1e6, 100).name('contact energy k (VBD, AVBD, PD, implicit)'), () => c.self && c.ogc]);
	shown.push([f.add(c, 'showOgcContacts').name("show OGC's contacts"), () => c.self && c.ogc]);		// OGC's views (ClothMethod.ogcViews)
	shown.push([f.add(c, 'showOgcBounds').name('show the bounds'), () => c.self && c.ogc]);
	shown.push([f.add(c, 'iterations', 1, 20, 1).name('push iterations'), () => c.self]);
	if (!m.positionBased()) shown.push([f.add(c, 'regather', 1, 64, 1).name('gather every (substeps)'), () => c.self]);
	shown.push([f.add(c, 'passes', 1, 20, 1).name('resolve passes'), () => c.ccd]);
	shown.push([f.add(c, 'impactZones').name('impact zones'), () => c.ccd]);
	if (m.positionBased()) shown.push([f.add(c, 'predictive').name('predictive contacts'), () => c.ccd]);
	shown.push([f.add(c, 'untangle'), () => c.ccd]);
	shown.push([f.add(c, 'broadPhase', ['BVH (refitted)', 'spatial hash']).name('broad phase').onChange(() => m.initCollisionPass()), any]);
	shown.push([f.add(c, 'showPairs').name('show close pairs'), any]);
	shown.push([f.add(c, 'showZones').name('show zones'), any]);
	shown.push([f.add(c, 'showUntangle').name('show untangling'), any]);
	shown.push([f.add(c, 'showBvh').name('show BVH'), any]);
	shown.push([f.add(c, 'bvhLevel', 0, 16, 1).name('BVH level'), any]);
	show();
	const stats = document.createElement('div');
	stats.className = 'note';
	f.$children.appendChild(stats);
	const update = () => {
		if (!stats.isConnected) return;
		const st = m.passStats;
		stats.textContent = !any() ? 'Self-collision keeps the layers apart with friction between them; CCD checks the motion so the cloth never passes through itself. ' +
			'Show: yellow the close pairs, each impact zone in its colour, the untangling\'s cut edges red, the regions through orange, the particles moved back white.'
			: st ? `obstacles ${st.obstacles}, close pairs ${st.gathered}; CCD contacts ${st.ccd.contacts}, passes ${st.ccd.passes}, in ${st.ccd.zones} zones ${st.ccd.zoneParticles}, put back ${st.ccd.frozen}` +
				(st.untangle.intersections ? `; tangled: ${st.untangle.intersections} crossings, ${st.untangle.regions} regions through, ${st.untangle.moved} moved back` : '') +
				`; ${m.passMs.toFixed(2)} ms per step` : '';
		setTimeout(update, 250);
	};
	update();
}

let solverFolder = null, methodDisplayFolder = null;
function buildSolverUI() {
	buildCollisionUI();
	showSceneControls();
	app.method.rebuildUI = buildSolverUI;
	if (solverFolder) solverFolder.destroy();
	if (methodDisplayFolder) { methodDisplayFolder.destroy(); methodDisplayFolder = null; }
	// a method's own display settings (corotated FEM's elements), under Display
	if (app.method.drawDisplayUI) {
		methodDisplayFolder = displayFolder.addFolder(app.method.displayTitle || 'Method');
		app.method.drawDisplayUI(methodDisplayFolder);
	}
	solverFolder = gui.addFolder('Solver');
	app.method.drawUI(solverFolder);
	description.textContent = app.method.description;
	ui.method = app.method.name;
	gui.controllersRecursive().forEach((c) => c.updateDisplay());
	helpFolder.domElement.parentElement.appendChild(helpFolder.domElement);	// keep Help last
}

const helpFolder = gui.addFolder('Help').close();
const help = document.createElement('div');
help.className = 'note';
help.innerHTML =
	'Left drag on the cloth: pull a particle (a pinned corner follows the mouse).<br>' +
	'Left drag elsewhere: turn the camera. Right or middle drag: move it. Wheel: zoom.<br>' +
	'Space: pause or run. S: one step when paused. R: reset.<br>' +
	'The simulation advances in fixed steps of 1/60 s; a slow frame catches up by at most 5 steps.';
helpFolder.$children.appendChild(help);

// ---------------------------------------------------------------- the Statistics tab
// the Timing panel's Statistics tab, as the C++ app's: the device, the frames, the CPU and GPU
// times, the particles, the solver's time per frame and, while its table is
// open, the time of each of the method's stages (profile.js)
app.renderFrames = 0; app.physicsFrames = 0; app.frameSteps = 0; app.frameCpuMs = 0; app.frameRate = 0; app.totalMean = 0;
const statsPanel = document.getElementById('stats');
const statsInfo = document.getElementById('stats-info');
const statsPlot = document.getElementById('stats-plot');
const statsRows = document.getElementById('stats-rows');
const statsNote = document.getElementById('stats-note');
const kernelsBlock = statsPanel.querySelector('.kernels');
const deviceName = (() => {
	const gl = renderer.getContext(), info = gl.getExtension('WEBGL_debug_renderer_info');
	return String(gl.getParameter(info ? info.UNMASKED_RENDERER_WEBGL : gl.RENDERER));
})();
// a heading that folds its block, remembered in this browser
function foldable(block, title, key, onOpen) {
	const fold = (collapsed) => {
		block.classList.toggle('collapsed', collapsed);
		title.setAttribute('aria-expanded', String(!collapsed));
		try { localStorage.setItem(key, collapsed ? '1' : '0'); } catch (e) { /* not kept */ }
		onOpen();
	};
	let start = false;
	try { start = localStorage.getItem(key) === '1'; } catch (e) { /* open */ }
	block.classList.toggle('collapsed', start);
	title.setAttribute('aria-expanded', String(!start));
	title.addEventListener('click', () => fold(!block.classList.contains('collapsed')));
	title.addEventListener('keydown', (e) => {
		if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); fold(!block.classList.contains('collapsed')); }
	});
}
foldable(kernelsBlock, kernelsBlock.querySelector('h4'), 'opencloth.kernels.collapsed', () => drawStatistics());
// the stages are timed only while their table shows
function statsShown() { return !statsPanel.hidden && !document.getElementById('timing').classList.contains('collapsed'); }
function kernelsShown() { return statsShown() && !kernelsBlock.classList.contains('collapsed'); }

function drawStatistics() {
	const shown = kernelsShown();
	if (profile.enabled !== shown) profile.enable(shown);
	if (!statsShown()) return;
	const t = app.timing[app.current], gl = renderer.getContext();
	const gpu = app.method.gpuStepMs ? app.method.gpuStepMs() : -1;
	const gpuFrame = gpu > 0 ? gpu * app.frameSteps : -1;
	const rows = [
		['Device:', deviceName],
		['Render Frame:', String(app.renderFrames)],
		['Physics Frame:', String(app.physicsFrames)],
		['Render FrameRate:', `${app.frameRate.toFixed(0)} FPS`],
		['CPU time:', `${app.frameCpuMs.toFixed(2)} ms`],
		['GPU time:', !app.method.gpuStepMs ? '– (a CPU method)' : gpu < 0 ? '– (no GPU timer in this browser)' : `${Math.max(gpuFrame, 0).toFixed(2)} ms`],
		['Num Particles:', String(app.method.numParticles())],
	];
	statsInfo.replaceChildren(...rows.map(([name, value]) => {
		const tr = document.createElement('tr');
		for (const text of [name, value]) { const td = document.createElement('td'); td.textContent = text; tr.appendChild(td); }
		return tr;
	}));
	// the solver's time per frame, its mean per step and that as a rate in the title
	{
		const { g, w, h } = setupCanvas(statsPlot), values = t.values(), perStep = t.meanPerStep();
		const ymax = niceMax(Math.max(1e-3, ...values) * 1.1), left = 36, bottom = 6;
		drawAxes(g, w, h, left, bottom, ymax, '');
		const title = `Solver: ${perStep.toFixed(2)} ms (${(perStep > 0 ? 1000 / perStep : 0).toFixed(2)} FPS)`;
		g.fillStyle = '#ddd';
		g.fillText(title, (w - g.measureText(title).width) / 2, 12);
		if (values.length > 1) {
			g.strokeStyle = '#d9d9d9'; g.lineWidth = 1.5; g.beginPath();
			values.forEach((v, k) => {
				const x = left + ((w - 6 - left) * k) / (Timing.history - 1), y = 18 + (h - 18 - bottom) * (1 - v / ymax);
				if (k === 0) g.moveTo(x, y); else g.lineTo(x, y);
			});
			g.stroke();
		}
	}
	if (kernelsBlock.classList.contains('collapsed')) return;
	// the stages: the two slowest top-level ones in orange, their sum, the total
	const stages = profile.last, total = gpuFrame > 0 ? gpuFrame : app.frameCpuMs;
	let sum = 0, sumMean = 0;
	const top = stages.filter((s) => s.depth === 0);
	for (const s of top) { sum += s.ms; sumMean += s.mean; }
	const hot = new Set([...top].filter((s) => s.ms > 0).sort((a, b) => b.ms - a.ms).slice(0, 2));
	const notes = [];
	if (app.method.gpuStepMs && !gpuProfile.available(gl)) notes.push('This browser has no GPU timer (EXT_disjoint_timer_query_webgl2): the GPU passes are not timed; the CPU stages are.');
	if (!stages.length) notes.push(app.paused ? 'Paused: run or step to time the stages.' : 'Timing the stages from the next frames.');
	statsNote.textContent = notes.join(' ');
	statsNote.style.display = notes.length ? '' : 'none';
	const line = (name, ms, mean, cls = '') => {
		const tr = document.createElement('tr');
		if (cls) tr.className = cls;
		for (const text of [name, `${ms.toFixed(2)} ms`, `${mean.toFixed(2)} ms`, `${(total > 0 ? (100 * ms) / total : 0).toFixed(2)} %`]) {
			const td = document.createElement('td'); td.textContent = text; tr.appendChild(td);
		}
		return tr;
	};
	const out = stages.map((s) => {
		const tr = line(s.name, s.ms, s.mean, hot.has(s) ? 'hot' : '');
		tr.firstChild.style.paddingLeft = `${4 + 12 * s.depth}px`;
		return tr;
	});
	if (stages.length) out.push(line('KernelSum', sum, sumMean, 'sum'), line('Total', total, app.totalMean));
	statsRows.replaceChildren(...out);
}

// ---------------------------------------------------------------- the timing panel
const timingPanel = document.getElementById('timing');
const timingText = document.getElementById('timing-text');
const plot = document.getElementById('timing-plot');
const bars = document.getElementById('timing-bars');
document.getElementById('timing-clear').addEventListener('click', () => app.timing.forEach((t) => t.clear()));
// the title folds the panel away, as lil-gui's title does the main panel;
// remembered in this browser (storage can be missing or refuse: then it opens)
{
	const title = timingPanel.querySelector('h3');
	const fold = (collapsed) => {
		timingPanel.classList.toggle('collapsed', collapsed);
		title.setAttribute('aria-expanded', String(!collapsed));
		try { localStorage.setItem('opencloth.timing.collapsed', collapsed ? '1' : '0'); } catch (e) { /* not kept */ }
		if (!collapsed) { if (measure === 'stats') drawStatistics(); else drawTiming(); }
	};
	let start = false;
	try { start = localStorage.getItem('opencloth.timing.collapsed') === '1'; } catch (e) { /* open */ }
	timingPanel.classList.toggle('collapsed', start);
	title.setAttribute('aria-expanded', String(!start));
	title.addEventListener('click', () => fold(!timingPanel.classList.contains('collapsed')));
	title.addEventListener('keydown', (e) => {
		if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); fold(!timingPanel.classList.contains('collapsed')); }
	});
}
// two tabs, as the C++ app's: the time per frame, or the largest stretch of a
// warp or weft edge after each frame (#60)
let measure = 'time';
for (const b of timingPanel.querySelectorAll('.tabs button[data-measure]'))
	b.addEventListener('click', () => {
		measure = b.dataset.measure;
		timingPanel.querySelectorAll('.tabs button[data-measure]').forEach((o) => o.classList.toggle('active', o === b));
		// the Statistics tab in place of the plots
		statsPanel.hidden = measure !== 'stats';
		document.getElementById('timing-view').hidden = measure === 'stats';
		if (measure === 'stats') drawStatistics(); else drawTiming();
	});
const colours = ['#4cc2ff', '#ffb347', '#7bd88f', '#ff6b9a', '#c792ea', '#f78c6c', '#f0dc5a', '#78dce6'];

function setupCanvas(canvas) {
	const r = window.devicePixelRatio || 1, w = canvas.clientWidth, h = canvas.clientHeight;
	if (canvas.width !== Math.round(w * r)) { canvas.width = Math.round(w * r); canvas.height = Math.round(h * r); }
	const g = canvas.getContext('2d');
	g.setTransform(r, 0, 0, r, 0, 0);
	g.clearRect(0, 0, w, h);
	g.font = '11px sans-serif';
	return { g, w, h };
}

// nice upper limit for an axis: 1, 2 or 5 times a power of ten
function niceMax(v) {
	if (!(v > 0)) return 1;
	const e = Math.pow(10, Math.floor(Math.log10(v))), m = v / e;
	return (m <= 1 ? 1 : m <= 2 ? 2 : m <= 5 ? 5 : 10) * e;
}

function drawAxes(g, w, h, left, bottom, ymax, title) {
	g.strokeStyle = '#555'; g.fillStyle = '#bbb'; g.lineWidth = 1;
	for (let k = 0; k <= 5; k++) {		// ymax is 1, 2 or 5 times a power of ten: fifths are round
		const y = 18 + ((h - 18 - bottom) * (5 - k)) / 5;
		g.beginPath(); g.moveTo(left, y + 0.5); g.lineTo(w - 6, y + 0.5); g.stroke();
		g.fillText(String(Number(((ymax * k) / 5).toPrecision(3))), 4, y + 4);
	}
	g.fillStyle = '#ddd';
	g.fillText(title, left, 12);
}

function drawTiming() {
	const t = app.timing[app.current], stretching = measure === 'stretch';
	if (stretching) {
		timingText.textContent = app.method.largestStretch && app.method.largestStretch() < 0
			? `${app.method.name} keeps its particles on the GPU: no stretch measured.`
			: `${app.method.name}: largest warp or weft stretch ${t.lastStretch().toFixed(2)} % (mean ${t.meanStretch().toFixed(2)} %, most ${t.mostStretch.toFixed(2)} %); (length − rest) / rest of the most stretched structural edge, after each frame`;
	} else {
		const gpuTime = app.method.gpuStepMs && app.method.gpuStepMs() >= 0 ? ', GPU time' : '';
		timingText.textContent = `${app.method.name}: ${t.meanPerStep().toFixed(2)} ms per 1/60 s step (mean${gpuTime}), ${t.last().toFixed(2)} ms last frame`;
	}

	// the current method, frame by frame
	{
		const { g, w, h } = setupCanvas(plot), left = 40, bottom = 6;
		const values = t.values(stretching ? t.stretch : t.frameMs), ymax = niceMax(Math.max(...values, 0) * 1.1);
		drawAxes(g, w, h, left, bottom, ymax, stretching ? 'Largest stretch per frame (%)' : 'Simulation time per frame (ms)');
		const x = (k) => left + ((w - 6 - left) * k) / (Timing.history - 1);
		const y = (v) => 18 + (h - 18 - bottom) * (1 - v / ymax);
		if (values.length > 1) {
			const c = colours[app.current % colours.length];
			g.beginPath();
			g.moveTo(x(0), y(0));
			values.forEach((v, k) => g.lineTo(x(k), y(v)));
			g.lineTo(x(values.length - 1), y(0));
			g.closePath();
			g.fillStyle = c + '40';
			g.fill();
			g.beginPath();
			values.forEach((v, k) => (k ? g.lineTo(x(k), y(v)) : g.moveTo(x(k), y(v))));
			g.strokeStyle = c; g.lineWidth = 1.5;
			g.stroke();
		}
	}

	// every method side by side, a horizontal bar each with its value (none
	// for those that have not run yet), as the C++ app: a row of 15 px a
	// method (the text's height and a gap), the canvas as tall as they need
	// (the panel scrolls), the names right-aligned in a column of their own
	{
		const rowHeight = 15, tall = 18 + 16 + rowHeight * app.methods.length + 'px';
		if (bars.style.height !== tall) bars.style.height = tall;
		const { g, w, h } = setupCanvas(bars), top = 18, bottom = 16;
		const means = app.timing.map((tm) => (stretching ? tm.meanStretch() : tm.meanPerStep())), xmax = niceMax(Math.max(...means) * 1.1);
		const names = app.methods.map((m) => m.name.replace(/ \(.*\)$/, ''));
		const left = 8 + Math.max(...names.map((n) => g.measureText(n).width)), right = w - 8 - g.measureText('000.00 %').width;
		const row = (h - top - bottom) / means.length, x = (v) => left + 6 + ((right - left - 6) * v) / xmax;
		g.fillStyle = '#ddd';
		g.fillText(stretching ? 'Mean largest stretch (%)' : 'Mean time per step (ms)', 4, 12);
		g.strokeStyle = '#444'; g.lineWidth = 1;
		g.fillStyle = '#999';
		g.textAlign = 'center';
		for (let k = 0; k <= 5; k++) {		// xmax is 1, 2 or 5 times a power of ten: fifths are round
			const xx = Math.round(x((xmax * k) / 5)) + 0.5;
			g.beginPath(); g.moveTo(xx, top); g.lineTo(xx, h - bottom); g.stroke();
			g.fillText(String(Number(((xmax * k) / 5).toPrecision(3))), xx, h - 4);
		}
		means.forEach((m, k) => {
			const y = top + row * k, bh = Math.max(2, Math.min(row - 3, 10));
			g.textAlign = 'right';
			g.fillStyle = k === app.current ? '#fff' : '#bbb';
			g.fillText(names[k], left, y + row / 2 + 4);
			if (!(m > 0)) return;
			g.fillStyle = colours[k % colours.length];
			g.fillRect(x(0), y + (row - bh) / 2, x(m) - x(0), bh);
			g.textAlign = 'left';
			g.fillStyle = '#ddd';
			g.fillText(m.toFixed(2) + (stretching ? ' %' : ''), x(m) + 4, y + row / 2 + 4);
		});
		g.textAlign = 'left';
	}
}

// ---------------------------------------------------------------- implicit Euler's plots
// The colour scale of the coloured springs, df/dx and df/dv as heatmaps, and
// the circle test of the method's stability, for a method with derivatives.
const plotsPanel = document.getElementById('plots');
const plotTabs = { matrices: document.getElementById('tab-matrices'), stability: document.getElementById('tab-stability') };
let plotTab = 'matrices';
for (const b of plotsPanel.querySelectorAll('.tabs button[data-tab]')) {
	b.addEventListener('click', () => {
		plotTab = b.dataset.tab;
		plotsPanel.querySelectorAll('.tabs button[data-tab]').forEach((o) => o.classList.toggle('active', o === b));
		for (const [name, el] of Object.entries(plotTabs)) el.hidden = name !== plotTab;
		drawPlots();
	});
}
plotsPanel.querySelector('.close').addEventListener('click', () => {
	const flags = plotFlags(app.method);
	if (flags) flags.plots = false;
	gui.controllersRecursive().forEach((c) => c.updateDisplay());
});

// the colour bar under "Derivatives" in the panel, lo to hi
function drawColorScale(canvas, data) {
	if (!canvas || canvas.offsetParent === null) return;
	const { g, w } = setupCanvas(canvas);
	if (!data) { g.fillStyle = '#888'; g.fillText('Run or step to see the colours.', 0, 12); return; }
	for (let k = 0; k < 64; k++) { g.fillStyle = css(viridis((k + 0.5) / 64)); g.fillRect((w * k) / 64, 0, w / 64 + 1, 12); }
	g.fillStyle = '#ccc';
	g.fillText(Number(data.lo.toPrecision(4)).toString(), 0, 26);
	g.textAlign = 'right';
	g.fillText(`${Number(data.hi.toPrecision(4))} ${data.unit}`, w, 26);
	g.textAlign = 'left';
}

// a heatmap (methods.js: heatmap()) with its colour bar; row 0 at the top
const heatmaps = { x: null, v: null };
function drawHeatmap(canvas, map, title) {
	const { g, w, h } = setupCanvas(canvas);
	g.fillStyle = '#ddd';
	g.fillText(title, 6, 12);
	if (!map) return;
	const size = Math.min(w - 70, h - 24), x0 = 6, y0 = 18;
	const image = new ImageData(map.m, map.m);
	for (let c = 0; c < map.m * map.m; c++) {
		const rgb = viridis(map.max > 0 ? map.cells[c] / map.max : 0);
		image.data.set([rgb[0] * 255, rgb[1] * 255, rgb[2] * 255, 255], 4 * c);
	}
	const off = new OffscreenCanvas(map.m, map.m);
	off.getContext('2d').putImageData(image, 0, 0);
	g.imageSmoothingEnabled = false;
	g.drawImage(off, x0, y0, size, size);
	// the colour bar, 0 to the largest block
	const bx = x0 + size + 10;
	for (let k = 0; k < 64; k++) { g.fillStyle = css(viridis(1 - (k + 0.5) / 64)); g.fillRect(bx, y0 + (size * k) / 64, 14, size / 64 + 1); }
	g.fillStyle = '#bbb';
	for (let k = 0; k <= 4; k++) g.fillText(String(Number(((map.max * (4 - k)) / 4).toPrecision(3))), bx + 18, y0 + (size * k) / 4 + 4);
	canvas.layout = { x0, y0, size };
}
function hover(event, canvas, which, unit) {
	const map = heatmaps[which], l = canvas.layout;
	if (!map || !l) return;
	const r = canvas.getBoundingClientRect();
	const col = Math.floor(((event.clientX - r.left - l.x0) / l.size) * map.m), row = Math.floor(((event.clientY - r.top - l.y0) / l.size) * map.m);
	if (row < 0 || col < 0 || row >= map.m || col >= map.m) return;
	const range = (k) => (map.bin === 1 ? `${k}` : `${k * map.bin}–${Math.min(map.n, (k + 1) * map.bin) - 1}`);
	document.getElementById('plots-hover').textContent =
		`df/d${which}, particles ${range(row)}, ${range(col)}: |block| = ${Number(map.cells[row * map.m + col].toPrecision(4))} ${unit}`;
}
const mapX = document.getElementById('map-x'), mapV = document.getElementById('map-v');
mapX.addEventListener('mousemove', (e) => hover(e, mapX, 'x', 'N/m'));
mapV.addEventListener('mousemove', (e) => hover(e, mapV, 'v', 'N s/m'));

// The circle test: x' = w (-y, x), as z' = i w z. One step multiplies z by
// the method's amplification factor R(i h w), here for z = i h w purely
// imaginary; |R| > 1 spirals out, |R| < 1 spirals in, |R| = 1 is a circle.
const INTEGRATORS = [
	{ name: 'explicit Euler', color: '#e6331f', R: (w) => [1, w] },
	{ name: 'implicit Euler', color: '#4dbfff', R: (w) => [1 / (1 + w * w), w / (1 + w * w)] },
	{ name: 'midpoint (RK2)', color: '#f29933', R: (w) => [1 - (w * w) / 2, w] },
	{ name: 'Runge-Kutta (RK4)', color: '#80d973', R: (w) => [1 - (w * w) / 2 + (w ** 4) / 24, w - (w ** 3) / 6] },
	// no R: it steps y with the old x, then x with the new y (step), a matrix of
	// trace 2 - (h w)^2 and determinant 1, so |mu| = 1 up to h w = 2 (growth)
	{ name: 'semi-implicit Euler', color: '#c792ea', step: (w, x, y) => { y += w * x; return [x - w * y, y]; },
		growth: (w) => { const t = 2 - w * w; return Math.abs(t) <= 2 ? 1 : (Math.abs(t) + Math.sqrt(t * t - 4)) / 2; } },
];
const SEMI_IMPLICIT = 4;
const circle = { hw: 0.3, steps: 40, shown: [true, true, false, false, false] };
const hwInput = document.getElementById('hw'), stepsInput = document.getElementById('circle-steps');
hwInput.value = Math.log10(circle.hw);
stepsInput.value = circle.steps;
hwInput.addEventListener('input', () => { circle.hw = 10 ** Number(hwInput.value); drawPlots(); });
stepsInput.addEventListener('input', () => { circle.steps = Number(stepsInput.value); drawPlots(); });
document.getElementById('hw-cloth').addEventListener('click', () => {
	circle.hw = app.method.clothHw();
	hwInput.value = Math.log10(circle.hw);
	drawPlots();
});
const methodsBox = document.getElementById('circle-methods');
const amplification = INTEGRATORS.map((m, k) => {
	const label = document.createElement('label');
	const box = document.createElement('input');
	box.type = 'checkbox';
	box.checked = circle.shown[k];
	box.addEventListener('change', () => { circle.shown[k] = box.checked; drawPlots(); });
	const r = document.createElement('span');
	r.className = 'r';
	label.append(box, ` ${m.name} `, r);
	methodsBox.appendChild(label);
	r.box = box;
	return r;
});
// a method may choose the integrators shown when it is selected (circleShown)
function showIntegrators(shown) {
	if (!shown) return;
	circle.shown = [...shown];
	amplification.forEach((r, k) => { r.box.checked = circle.shown[k]; });
}

// The plane of z = h lambda, the stability regions |R(z)| <= 1: each
// method's boundary |R| = 1 is the z with R(z) = e^(i phi), phi all round.
// Explicit Euler, implicit Euler and the midpoint method solve it in closed
// form, RK4 (a quartic) with Durand-Kerner iterations (stability_plot.h).
// Semi-implicit Euler has no R: its region is that of a mode pair a +- ib,
// inside the circle (a - 2)^2 + b^2 = 8 and left of the imaginary axis.
const cmul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
const cdiv = (a, b) => { const d = b[0] * b[0] + b[1] * b[1]; return [(a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d]; };
const csqrt = ([re, im]) => { const r = Math.hypot(re, im), x = Math.sqrt((r + re) / 2); return [x, im < 0 ? -Math.sqrt((r - re) / 2) : Math.sqrt((r - re) / 2)]; };
const boundaries = INTEGRATORS.map((m, k) => {
	const pts = [];
	if (k === SEMI_IMPLICIT) {
		const r = Math.sqrt(8), phi0 = Math.acos(-2 / r);		// where the circle meets a = 0
		for (let s = 0; s <= 360; s++) { const phi = phi0 + (2 * (Math.PI - phi0) * s) / 360; pts.push([2 + r * Math.cos(phi), r * Math.sin(phi)]); }
		for (let s = 0; s <= 60; s++) pts.push([0, -2 + (4 * s) / 60]);
		return pts;
	}
	let roots = [[0.4, 0.9], [-0.65, 0.72], [-2.2, 0.3], [-1.0, -2.8]];
	for (let s = 0; s < 360; s++) {
		const e = [Math.cos((2 * Math.PI * s) / 360), Math.sin((2 * Math.PI * s) / 360)];
		if (k === 0) pts.push([e[0] - 1, e[1]]);
		else if (k === 1) { const q = cdiv([1, 0], e); pts.push([1 - q[0], -q[1]]); }
		else if (k === 2) { const r = csqrt([2 * e[0] - 1, 2 * e[1]]); pts.push([-1 + r[0], r[1]], [-1 - r[0], -r[1]]); }
		else {
			// z^4 + 4 z^3 + 12 z^2 + 24 z + 24 (1 - e) = 0, the roots carried over from the last phi
			const p = (v) => {
				let q = [v[0] + 4, v[1]];
				q = cmul(q, v); q[0] += 12;
				q = cmul(q, v); q[0] += 24;
				q = cmul(q, v);
				return [q[0] + 24 * (1 - e[0]), q[1] - 24 * e[1]];
			};
			for (let it = 0; it < 50; it++)
				for (let a = 0; a < 4; a++) {
					let d = [1, 0];
					for (let b = 0; b < 4; b++) if (b !== a) d = cmul(d, [roots[a][0] - roots[b][0], roots[a][1] - roots[b][1]]);
					const step = cdiv(p(roots[a]), d);
					roots[a] = [roots[a][0] - step[0], roots[a][1] - step[1]];
				}
			pts.push(...roots.map((r) => [...r]));
		}
	}
	return pts;
});

// the regions, the circle test's point i h w (yellow) and the cloth's
// stiffest mode at one substep (white squares, from the method)
function drawRegions() {
	const canvas = document.getElementById('regions');
	const { g, w, h } = setupCanvas(canvas);
	const modes = app.method.stabilityModes ? app.method.stabilityModes() : [];
	let left = -3.2, half = 2.2;
	const right = 1.2;
	for (const [re, im] of modes) { left = Math.min(left, re * 1.15 - 0.2); half = Math.max(half, Math.abs(im) * 1.15); }
	half = Math.max(half, circle.hw * 1.15);
	const legend = 130, px = 34, py = 18, pw = w - px - legend - 8, ph = h - py - 26;
	half = Math.max(half, ((right - left) * ph) / (2 * pw));		// equal scales, filling the plot's height
	const scale = Math.min(pw / (right - left), ph / (2 * half));
	const ox = px + (pw - scale * (right - left)) / 2, oy = py + (ph - scale * 2 * half) / 2;
	const X = (x) => ox + (x - left) * scale, Y = (y) => oy + (half - y) * scale;
	const x1 = X(right), y1 = Y(-half);
	g.fillStyle = '#ddd'; g.textAlign = 'center';
	g.fillText('regions of stability: h λ', (ox + x1) / 2, 12);
	g.save();
	g.beginPath(); g.rect(ox, oy, x1 - ox, y1 - oy); g.clip();
	g.fillStyle = '#202020'; g.fillRect(ox, oy, x1 - ox, y1 - oy);
	// a grid at "nice" steps
	const tick = [0.5, 1, 2, 5, 10, 20, 50, 100].find((t) => (right - left) / t <= 8) || 200;
	g.strokeStyle = '#3a3a3a'; g.lineWidth = 1;
	g.beginPath();
	for (let t = Math.ceil(left / tick) * tick; t <= right; t += tick) { g.moveTo(X(t), oy); g.lineTo(X(t), y1); }
	for (let t = Math.ceil(-half / tick) * tick; t <= half; t += tick) { g.moveTo(ox, Y(t)); g.lineTo(x1, Y(t)); }
	g.stroke();
	g.strokeStyle = '#777';
	g.beginPath(); g.moveTo(X(0), oy); g.lineTo(X(0), y1); g.moveTo(ox, Y(0)); g.lineTo(x1, Y(0)); g.stroke();
	INTEGRATORS.forEach((m, k) => {
		if (!circle.shown[k]) return;
		g.fillStyle = m.color;
		for (const [x, y] of boundaries[k]) g.fillRect(X(x) - 1, Y(y) - 1, 2, 2);
	});
	const diamond = (x, y, r) => { g.beginPath(); g.moveTo(x, y - r); g.lineTo(x + r, y); g.lineTo(x, y + r); g.lineTo(x - r, y); g.closePath(); g.fill(); };
	g.fillStyle = '#fff233'; diamond(X(0), Y(circle.hw), 7);
	g.fillStyle = '#fff';
	for (const [re, im] of modes) g.fillRect(X(re) - 5, Y(im) - 5, 10, 10);
	g.restore();
	// axes and legend
	g.fillStyle = '#bbb';
	for (let t = Math.ceil(left / tick) * tick; t <= right; t += tick) g.fillText(String(Number(t.toPrecision(3))), X(t), y1 + 13);
	g.fillText('Re', (ox + x1) / 2, y1 + 25);
	g.textAlign = 'right';
	for (let t = Math.ceil(-half / tick) * tick; t <= half; t += tick) g.fillText(String(Number(t.toPrecision(3))), ox - 4, Y(t) + 4);
	g.textAlign = 'left';
	const items = INTEGRATORS.map((m, k) => (circle.shown[k] ? [m.color, m.name] : null)).filter(Boolean);
	items.push(['#fff233', 'circle test']);
	if (modes.length) items.push(['#ffffff', 'cloth (stiffest)']);
	items.forEach(([color, name], k) => {
		g.fillStyle = color; g.fillRect(x1 + 10, oy + 2 + 16 * k, 10, 10);
		g.fillStyle = '#ddd'; g.fillText(name, x1 + 26, oy + 11 + 16 * k);
	});
	document.getElementById('stability-text').textContent = app.method.stabilityText ? app.method.stabilityText() : '';
}

function drawCircleTest() {
	document.getElementById('hw-value').textContent = circle.hw.toFixed(3);
	document.getElementById('steps-value').textContent = circle.steps;
	document.getElementById('hw-cloth').title = `A structural spring of this cloth, one substep: h ω = ${app.method.clothHw().toFixed(3)}`;
	INTEGRATORS.forEach((m, k) => {
		amplification[k].textContent = m.R ? `|R| = ${Math.hypot(...m.R(circle.hw)).toFixed(4)}` : `|μ| = ${m.growth(circle.hw).toFixed(4)}`;
	});

	const canvas = document.getElementById('circle');
	const { g, w, h } = setupCanvas(canvas);
	const size = Math.min(w - 36, h - 20), cx = 30 + size / 2, cy = 5 + size / 2, scale = size / 4.4;	// -2.2 to 2.2
	const X = (x) => cx + x * scale, Y = (y) => cy - y * scale;
	g.save();
	g.beginPath(); g.rect(30, 5, size, size); g.clip();
	g.fillStyle = '#202020'; g.fillRect(30, 5, size, size);
	g.strokeStyle = '#3a3a3a'; g.lineWidth = 1;
	for (let t = -2; t <= 2; t += 0.5) {
		g.beginPath(); g.moveTo(X(t), 5); g.lineTo(X(t), 5 + size); g.moveTo(30, Y(t)); g.lineTo(30 + size, Y(t)); g.stroke();
	}
	// the exact solutions: circles round the origin
	g.strokeStyle = 'rgba(255, 242, 51, 0.6)';
	for (let r = 1; r <= 10; r++) { g.beginPath(); g.arc(cx, cy, 0.2 * r * scale, 0, 2 * Math.PI); g.stroke(); }
	// each method from (1, 0); an unstable one stops far outside the plot
	INTEGRATORS.forEach((m, k) => {
		if (!circle.shown[k]) return;
		const [rr, ri] = m.R ? m.R(circle.hw) : [0, 0];
		let x = 1, y = 0;
		const pts = [[x, y]];
		for (let i = 0; i < circle.steps && Math.hypot(x, y) < 1e6; i++) {
			[x, y] = m.R ? [x * rr - y * ri, x * ri + y * rr] : m.step(circle.hw, x, y);
			pts.push([x, y]);
		}
		g.strokeStyle = g.fillStyle = m.color; g.lineWidth = 2;
		g.beginPath();
		pts.forEach(([px, py], i) => (i ? g.lineTo(X(px), Y(py)) : g.moveTo(X(px), Y(py))));
		g.stroke();
		for (const [px, py] of pts) { g.beginPath(); g.arc(X(px), Y(py), 2.5, 0, 2 * Math.PI); g.fill(); }
	});
	g.restore();
	// axes and legend
	g.fillStyle = '#bbb';
	for (let t = -2; t <= 2; t += 1) { g.fillText(String(t), X(t) - 4, 5 + size + 13); g.fillText(String(t), 8, Y(t) + 4); }
	g.fillStyle = '#ddd';
	g.fillText('circle test: λ = i ω', 36, 18);
}

// the method's plots flags: implicit Euler's derivatives (both tabs) or
// explicit Euler's stability (the Stability tab only)
const plotFlags = (m) => m.derivatives || m.stability;

function drawPlots() {
	const m = app.method, d = m.derivatives, flags = plotFlags(m);
	drawColorScale(m.scaleCanvas, d && d.colorBy !== 'off' ? m.springColors() : null);
	plotsPanel.hidden = !(flags && flags.plots);
	if (plotsPanel.hidden) return;
	// the matrices tab only for a method with derivatives
	plotsPanel.querySelector('button[data-tab=matrices]').hidden = !d;
	if (!d && plotTab === 'matrices') plotsPanel.querySelector('button[data-tab=stability]').click();
	if (plotTab === 'matrices') {
		heatmaps.x = m.heatmap('x');
		heatmaps.v = m.heatmap('v');
		document.getElementById('plots-bins').textContent = heatmaps.x
			? (heatmaps.x.bin > 1 ? `${heatmaps.x.n} particles, ${heatmaps.x.bin} to a cell.` : '')
			: 'Run or step the simulation to see the matrices.';
		drawHeatmap(mapX, heatmaps.x, 'df/dx (N/m)');
		drawHeatmap(mapV, heatmaps.v, 'df/dv (N s/m)');
	} else {
		drawCircleTest();
		drawRegions();
	}
}

// ---------------------------------------------------------------- mouse and keys
const raycaster = new THREE.Raycaster();
const pointer = new THREE.Vector2();
let dragging = false;

function ray(event) {
	const r = renderer.domElement.getBoundingClientRect();
	pointer.set(((event.clientX - r.left) / r.width) * 2 - 1, -((event.clientY - r.top) / r.height) * 2 + 1);
	raycaster.setFromCamera(pointer, camera);
	const o = raycaster.ray.origin, d = raycaster.ray.direction;
	return [[o.x, o.y, o.z], [d.x, d.y, d.z]];
}

renderer.domElement.addEventListener('pointerdown', (event) => {
	if (event.button !== 0) return;
	const [o, d] = ray(event);
	if (!app.method.onMouse('press', o, d)) return;		// empty space: OrbitControls turns the camera
	dragging = true;
	controls.enabled = false;		// this drag belongs to the cloth
	renderer.domElement.setPointerCapture(event.pointerId);
}, { capture: true });	// before OrbitControls' own handler

renderer.domElement.addEventListener('pointermove', (event) => {
	if (!dragging) return;
	const [o, d] = ray(event);
	app.method.onMouse('move', o, d);
});

renderer.domElement.addEventListener('pointerup', (event) => {
	if (!dragging) return;
	const [o, d] = ray(event);
	app.method.onMouse('release', o, d);
	dragging = false;
	controls.enabled = true;
});

window.addEventListener('keydown', (event) => {
	if (event.target instanceof HTMLInputElement || event.target instanceof HTMLSelectElement) return;
	if (event.code === 'Space') { ui.run(); event.preventDefault(); }
	else if (event.code === 'KeyS') ui.step();
	else if (event.code === 'KeyR') reset();
});

window.addEventListener('resize', () => {
	camera.aspect = window.innerWidth / window.innerHeight;
	camera.updateProjectionMatrix();
	renderer.setSize(window.innerWidth, window.innerHeight);
});

// ---------------------------------------------------------------- start
const requested = Number(new URLSearchParams(window.location.search).get('method'));
if (Number.isInteger(requested) && requested >= 0 && requested < app.methods.length) app.current = requested;
if (new URLSearchParams(window.location.search).get('body') === '1') { sc.body = 'soft body (tetrahedra)'; showBody(); gui.controllersRecursive().forEach((c) => c.updateDisplay()); }
const windSpeed = Number(new URLSearchParams(window.location.search).get('wind'));
if (windSpeed > 0) { wind.on = true; wind.speed = windSpeed; gui.controllersRecursive().forEach((c) => c.updateDisplay()); }
if (new URLSearchParams(window.location.search).get('broadphase') === 'hash') ClothMethod.collision.gpuBroadPhase = 0;		// the GPU self-collision's box hash instead of the linear BVH (#40)
if (new URLSearchParams(window.location.search).get('contact') === 'proximity') ClothMethod.collision.ogc = false;		// the proximity tests instead of OGC's sets (#96)
{		// OGC's views: show=contacts, bounds or both
	const show = new URLSearchParams(window.location.search).get('show');
	if (show === 'contacts' || show === 'both') ClothMethod.collision.showOgcContacts = true;
	if (show === 'bounds' || show === 'both') ClothMethod.collision.showOgcBounds = true;
}
if (new URLSearchParams(window.location.search).get('bounds') === 'off') ClothMethod.collision.gpuBounds = false;		// the GPU self-collision without the displacement bounds (#95)
const setup = Number(new URLSearchParams(window.location.search).get('scene'));
if (setup >= 1 && setup <= 5) { sc.setup = setup; gui.controllersRecursive().forEach((c) => c.updateDisplay()); }
const shape = Number(new URLSearchParams(window.location.search).get('shape'));
if (shape >= 1 && shape <= 2) { ClothMethod.scene.shape = sceneShapes().names[shape]; gui.controllersRecursive().forEach((c) => c.updateDisplay()); }
app.method.init();
prepareShaders(app.method).then(precompileAll);
takeView();
if (new URLSearchParams(window.location.search).get('gputextures') === '1') { view.display['GPU textures'] = true; texturesController.updateDisplay(); textures.setMethod(app.method); textures.show(); }
buildSolverUI();
showIntegrators(app.method.circleShown);

const timer = new THREE.Timer();
timer.connect(document);		// pauses the clock while the tab is hidden
let frame = 0;
renderer.setAnimationLoop((timestamp) => {
	timer.update(timestamp);
	const delta = timer.getDelta();
	if (delta > 0) app.frameRate = app.frameRate ? app.frameRate + (1 / delta - app.frameRate) * 0.05 : 1 / delta;
	simulate(delta);
	app.renderFrames++;
	statsLine.textContent = `${app.method.numParticles()} particles, ${(app.steps * app.stepper.step).toFixed(2)} s simulated` +
		(app.shadersLeft > 0 ? ` · compiling the GPU methods' shaders: ${app.shadersLeft} left` : '');
	if (frame % crossingsEvery === 0) {
		countCrossings();
		crossingsLine.style.display = app.crossings < 0 ? 'none' : '';
		crossingsLine.style.color = app.crossings > 0 ? '#ff664d' : app.mostCrossings > 0 ? '#ffcc4d' : '#7fe07f';
		crossingsLine.textContent = `Self-crossings: ${app.crossings} now, ${app.mostCrossings} at most since the reset`;
	}
	app.method.render(view);
	controls.update();
	renderer.render(scene, camera);
	if (frame % 4 === 0 && plot.offsetParent !== null) drawTiming();	// the plots at 15 Hz are plenty; none while folded
	if (frame % 4 === 1) {		// the Timing panel below the implicit Euler plots while they show; its Statistics tab
		const plots = document.getElementById('plots'), side = document.getElementById('side');
		const top = plots.hidden ? 10 : plots.offsetHeight + 20;
		side.style.top = `${top}px`;
		side.style.maxHeight = `calc(100vh - ${top + 10}px)`;
		drawStatistics();
	}
	if (frame++ % 4 === 2) drawPlots();
	textures.update();
});

// for testing: the app's state, and the GPU methods against their CPU versions:
// checkGpu(steps) for GPU PBD, checkGpu(steps, 'springs') for GPU Mass Spring
// Verlet, checkGpu(steps, 'implicit') for GPU Implicit Euler, 'explicit',
// 'semi', 'midpoint', 'rk4', 'imex', 'xpbd', 'sbd', 'pd', 'vbd', 'avbd', 'fem' and
// 'meshless' for GPU Explicit Euler, Semi-implicit Euler, Midpoint, RK4, IMEX, XPBD,
// SBD, PD, VBD, AVBD, Corotated FEM and Meshless FEM; 'tets' for GPU Corotated FEM
// on the soft body's tetrahedra (it switches the scene to the soft body), 'mcloth' for GPU Meshless Cloth
window.openclothApp = app;
app.checkGpu = (steps, which = 'pbd') => {
	if (which === 'tets') ClothMethod.scene.body = 'soft body (tetrahedra)';
	const gpu = app.methods.find((m) => m instanceof ({ springs: GpuMassSpring, implicit: GpuImplicit, explicit: GpuExplicitEuler, semi: GpuSemiImplicitEuler,
		midpoint: GpuMidpoint, rk4: GpuRK4, imex: GpuImex, xpbd: GpuXpbd, sbd: GpuSbd, pd: GpuPd, vbd: GpuVbd, avbd: GpuAvbd, fem: GpuCorotatedFem, tets: GpuCorotatedFem, esic: GpuEsic,
		meshless: GpuMeshlessFem, mcloth: GpuMeshlessCloth }[which] || GpuPbd));
	select(app.methods.indexOf(gpu));
	return gpu.check(steps);
};
