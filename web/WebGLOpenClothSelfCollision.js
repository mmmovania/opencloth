// Last modified: 30 December 2026
// WebGLOpenClothSelfCollision.js: the C++ demo demos/self_collision on a web
// page (#50): PBD with self-collision, the cloth never passing through
// itself, in ten scenes. The simulation is app/self_collision_scenes.js on
// app/collision.js (the core's collision code in JavaScript); this file draws
// it with three.js and handles the mouse, the keys and a small panel.
//   1-9, 0   the scenes (0: the tenth; also ?scene=N in the address)
//   B        the BVH over the triangles; V its level (the boxes of one level
//            of the tree, from the root to the leaves)
//   R        restarts the scene; Space pauses
//   mouse    drag the cloth with the left button, drag empty space to rotate,
//            right button to pan, wheel to zoom
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import GUI from 'three/addons/libs/lil-gui.module.min.js';
import { FixedTimeStep, pickOnRay } from './app/core.js';
import { appendBoxLines, BvhBroadPhase } from './app/collision.js';
import { SCENES, SelfCollisionDemo, sceneSettings } from './app/self_collision_scenes.js';

// ---------------------------------------------------------------- renderer, camera, scene
const renderer = new THREE.WebGLRenderer({ antialias: true });
renderer.setPixelRatio(window.devicePixelRatio);
renderer.setSize(window.innerWidth, window.innerHeight);
document.body.appendChild(renderer.domElement);

const scene = new THREE.Scene();
scene.background = new THREE.Color(0x2e333d);
scene.add(new THREE.HemisphereLight(0xffffff, 0x404040, 1.2));
const sun = new THREE.DirectionalLight(0xffffff, 2.0);
sun.position.set(3, 10, 6);
scene.add(sun);
const fill = new THREE.DirectionalLight(0xffffff, 0.6);		// lights the undersides too
fill.position.set(-4, -2, -5);
scene.add(fill);
scene.add(new THREE.GridHelper(20, 20, 0x737373, 0x737373));		// 1 m squares

const camera = new THREE.PerspectiveCamera(45, window.innerWidth / window.innerHeight, 0.05, 1000);
const controls = new OrbitControls(camera, renderer.domElement);
controls.mouseButtons = { LEFT: THREE.MOUSE.ROTATE, MIDDLE: THREE.MOUSE.PAN, RIGHT: THREE.MOUSE.PAN };
// the C++ demo's view: yaw and pitch in degrees about the target
function setView(target, distance, yawDeg, pitchDeg) {
	const yaw = THREE.MathUtils.degToRad(yawDeg), pitch = THREE.MathUtils.degToRad(pitchDeg);
	controls.target.set(...target);
	camera.position.set(target[0] + distance * Math.sin(yaw) * Math.cos(pitch), target[1] + distance * Math.sin(pitch),
		target[2] + distance * Math.cos(yaw) * Math.cos(pitch));
	controls.update();
}

// three.js takes vertex colours in linear sRGB
const linear = (c) => (c <= 0.04045 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4);

// stripes on a geometry, round its local y axis, so that it can be seen turning
function stripe(geometry, light = 0.75, dark = 0.55, count = 8) {
	const pos = geometry.attributes.position, col = new Float32Array(3 * pos.count);
	for (let k = 0; k < pos.count; k++) {
		const a = Math.atan2(pos.getZ(k), pos.getX(k)) + Math.PI;
		const shade = Math.floor((a / (2 * Math.PI)) * 2 * count) % 2 ? light : dark;
		col[3 * k] = col[3 * k + 1] = linear(shade);
		col[3 * k + 2] = linear(Math.min(1, shade + 0.04));
	}
	geometry.setAttribute('color', new THREE.BufferAttribute(col, 3));
	return geometry;
}
const solidMaterial = new THREE.MeshStandardMaterial({ vertexColors: true, roughness: 0.7 });

// ---------------------------------------------------------------- what a scene draws
const world = new THREE.Group();
scene.add(world);
let demo = null, drawn = null;

function build(d) {
	world.clear();
	const s = d.scene, p = s.cloth.particles;
	const position = new THREE.BufferAttribute(new Float32Array(3 * p.n), 3).setUsage(THREE.DynamicDrawUsage);
	const geometry = new THREE.BufferGeometry();
	geometry.setAttribute('position', position);
	geometry.setAttribute('color', new THREE.BufferAttribute(Float32Array.from(s.colors, linear), 3));
	geometry.setIndex(new THREE.BufferAttribute(s.cloth.triangles, 1));
	const out = { position, geometry, rollers: [] };
	const front = new THREE.Mesh(geometry, new THREE.MeshStandardMaterial({ vertexColors: true, roughness: 0.9, side: s.twoTone ? THREE.FrontSide : THREE.DoubleSide }));
	world.add(front);
	if (s.twoTone)		// the back in its own colour (the ribbons)
		world.add(new THREE.Mesh(geometry, new THREE.MeshStandardMaterial({ color: new THREE.Color().setRGB(...s.back, THREE.SRGBColorSpace), roughness: 0.9, side: THREE.BackSide })));
	if (s.obstacle === 2) {
		out.sphere = new THREE.Mesh(stripe(new THREE.SphereGeometry(s.radius, 40, 20)), solidMaterial);
		out.sphere.position.set(...s.centre);
		world.add(out.sphere);
	} else if (s.obstacle === 1) {
		const e = new THREE.Mesh(new THREE.SphereGeometry(1, 30, 30), new THREE.MeshStandardMaterial({ color: 0x8c8c99, roughness: 0.8 }));
		e.matrixAutoUpdate = false;
		e.matrix.fromArray(s.ellipsoid.transform);
		world.add(e);
	}
	if (s.shape) {		// the table drawn flat (sharp box edges), the torus smooth
		const g = new THREE.BufferGeometry();
		g.setAttribute('position', new THREE.Float32BufferAttribute(s.shape.vertices.flat(), 3));
		g.setIndex(s.shape.triangles);
		const shape = s.meshCollider ? g.toNonIndexed() : g;
		shape.computeVertexNormals();
		world.add(new THREE.Mesh(shape, new THREE.MeshStandardMaterial({ color: new THREE.Color().setRGB(0.62, 0.6, 0.58, THREE.SRGBColorSpace), roughness: 0.8, side: THREE.DoubleSide })));
	}
	for (const r of s.rollers) {
		const length = Math.hypot(r.b[0] - r.a[0], r.b[1] - r.a[1], r.b[2] - r.a[2]);
		const mesh = new THREE.Mesh(stripe(new THREE.CapsuleGeometry(r.radius, length, 8, 24), 0.78, 0.62, 4), solidMaterial);
		world.add(mesh);
		out.rollers.push(mesh);
	}
	out.bvh = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0x66ccee }));
	out.bvh.frustumCulled = false;
	world.add(out.bvh);
	out.mouse = new THREE.Line(new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(), new THREE.Vector3()]),
		new THREE.LineBasicMaterial({ color: 0x00ffff }));
	out.mouse.frustumCulled = false;
	world.add(out.mouse);
	front.frustumCulled = false;
	return out;
}

const yAxis = new THREE.Vector3(0, 1, 0), axis = new THREE.Vector3();
function draw() {
	const s = demo.scene, p = s.cloth.particles, a = drawn.position.array;
	for (let i = 0; i < p.n; i++) { a[3 * i] = p.x[i]; a[3 * i + 1] = p.y[i]; a[3 * i + 2] = p.z[i]; }
	drawn.position.needsUpdate = true;
	drawn.geometry.computeVertexNormals();
	drawn.geometry.computeBoundingSphere();
	if (drawn.sphere) drawn.sphere.rotation.y = s.angleAt ? s.angleAt(demo.time) : s.spin * demo.time;
	s.rollers.forEach((r, k) => {
		const m = drawn.rollers[k];
		m.position.set((r.a[0] + r.b[0]) / 2, (r.a[1] + r.b[1]) / 2, (r.a[2] + r.b[2]) / 2);
		m.quaternion.setFromUnitVectors(yAxis, axis.set(r.b[0] - r.a[0], r.b[1] - r.a[1], r.b[2] - r.a[2]).normalize());
	});
	// one level of the BVH over the triangles
	const broad = demo.self.broadPhase, tree = broad.triangles;
	drawn.bvh.visible = state.showBvh && broad instanceof BvhBroadPhase && tree.numNodes > 0;
	if (drawn.bvh.visible) {
		const level = Math.min(state.bvhLevel, tree.depth), lines = [];
		tree.forEachNode((B, o, depth, leaf) => { if (depth === level || (leaf && depth < level)) appendBoxLines(B, o, lines); });
		drawn.bvh.geometry.dispose();
		drawn.bvh.geometry = new THREE.BufferGeometry().setAttribute('position', new THREE.Float32BufferAttribute(lines, 3));
	}
	drawn.mouse.visible = drag !== -1;
	if (drag !== -1) {
		const line = drawn.mouse.geometry.attributes.position;
		line.setXYZ(0, p.x[drag], p.y[drag], p.z[drag]);
		line.setXYZ(1, ...dragTarget);
		line.needsUpdate = true;
	}
}

// ---------------------------------------------------------------- the panel
const stepper = new FixedTimeStep(1 / 60, 1);		// a slow frame: slow motion rather than ever more steps
const state = {
	scene: SCENES[0], paused: false, showBvh: false, bvhLevel: 3,
	pause() { this.paused = !this.paused; },
	restart() { select(SCENES.indexOf(this.scene) + 1); },
};
const gui = new GUI({ title: 'OpenCloth: PBD with self-collision' });
gui.add(state, 'scene', SCENES).name('scene (1-9, 0)').onChange((name) => select(SCENES.indexOf(name) + 1));
gui.add(state, 'pause').name('Pause (Space)');
gui.add(state, 'restart').name('Restart (R)');
gui.add(state, 'showBvh').name('show BVH (B)').listen();
gui.add(state, 'bvhLevel', 0, 16, 1).name('BVH level (V)').listen();
gui.add(sceneSettings, 'tight', 0.01, 0.1, 0.005).name('scene 6: tight at (stretch)');		// the ribbon this much longer: the turning stops
const note = document.createElement('div');
note.className = 'note';
gui.$children.appendChild(note);

function select(number) {
	demo = new SelfCollisionDemo(number);
	state.scene = SCENES[number - 1];
	gui.controllersRecursive()[0].updateDisplay();
	drawn = build(demo);
	const s = demo.scene;
	setView(s.target, s.distance, s.yaw, s.pitch);
	drag = -1;
	stepper.reset();
	frames = 0; stepMs = 0; resolveMs = 0;
	note.textContent = `${s.cloth.particles.n} particles`;
}

// ---------------------------------------------------------------- mouse and keys
const raycaster = new THREE.Raycaster(), pointer = new THREE.Vector2();
let drag = -1, dragDepth = 0, dragTarget = [0, 0, 0];
function ray(event) {
	const r = renderer.domElement.getBoundingClientRect();
	pointer.set(((event.clientX - r.left) / r.width) * 2 - 1, -((event.clientY - r.top) / r.height) * 2 + 1);
	raycaster.setFromCamera(pointer, camera);
	const o = raycaster.ray.origin, d = raycaster.ray.direction;
	return [[o.x, o.y, o.z], [d.x, d.y, d.z]];
}
renderer.domElement.addEventListener('pointerdown', (event) => {
	if (event.button !== 0) return;
	const [o, d] = ray(event), p = demo.scene.cloth.particles;
	const hit = pickOnRay(p, o, d, 0.05 * camera.position.distanceTo(controls.target) / 3);
	if (!hit || p.invMass[hit.index] <= 0) return;		// empty space (or a held particle): the camera turns
	drag = hit.index;
	dragDepth = hit.depth;
	dragTarget = o.map((v, k) => v + dragDepth * d[k]);
	controls.enabled = false;
	renderer.domElement.setPointerCapture(event.pointerId);
}, { capture: true });	// before OrbitControls' own handler
renderer.domElement.addEventListener('pointermove', (event) => {
	if (drag === -1) return;
	const [o, d] = ray(event);
	dragTarget = o.map((v, k) => v + dragDepth * d[k]);
});
renderer.domElement.addEventListener('pointerup', () => {
	if (drag === -1) return;
	drag = -1;
	controls.enabled = true;
});
window.addEventListener('keydown', (event) => {
	if (event.target instanceof HTMLInputElement || event.target instanceof HTMLSelectElement) return;
	const digit = event.key.length === 1 ? Number(event.key) : NaN;
	if (Number.isInteger(digit)) select(digit === 0 ? 10 : digit);
	else if (event.code === 'Space') { state.pause(); event.preventDefault(); }
	else if (event.code === 'KeyR') state.restart();
	else if (event.code === 'KeyB') state.showBvh = !state.showBvh;
	else if (event.code === 'KeyV') state.bvhLevel = (state.bvhLevel + 1) % 16;
});
window.addEventListener('resize', () => {
	camera.aspect = window.innerWidth / window.innerHeight;
	camera.updateProjectionMatrix();
	renderer.setSize(window.innerWidth, window.innerHeight);
});

// ---------------------------------------------------------------- the loop
let frames = 0, stepMs = 0, resolveMs = 0;
const requested = Number(new URLSearchParams(window.location.search).get('scene'));
select(Number.isInteger(requested) && requested >= 1 && requested <= SCENES.length ? requested : 1);
const timer = new THREE.Timer();
timer.connect(document);		// pauses the clock while the tab is hidden
renderer.setAnimationLoop((timestamp) => {
	timer.update(timestamp);
	if (!state.paused) stepper.addTime(timer.getDelta());
	demo.mouse.index = drag;
	demo.mouse.target = dragTarget;
	while (stepper.takeStep()) {
		demo.step(stepper.step);
		frames++; stepMs += demo.stepMs; resolveMs += demo.resolveMs;
	}
	if (frames >= 30) {
		const p = demo.scene.cloth.particles, st = demo.stats;
		note.textContent = `${p.n} particles, ${demo.time.toFixed(1)} s · step ${(stepMs / frames).toFixed(1)} ms (resolve ${(resolveMs / frames).toFixed(1)}) · ` +
			`pairs ${demo.self.gathered.length} + ${st.contacts} · put back ${st.frozen}` + (demo.scene.status ? ` · ${demo.scene.status}` : '');
		frames = 0; stepMs = 0; resolveMs = 0;
	}
	draw();
	controls.update();
	renderer.render(scene, camera);
});

// for testing: the demo, and select(n) for scene n
window.openclothSelfCollision = { get demo() { return demo; }, select, state };
