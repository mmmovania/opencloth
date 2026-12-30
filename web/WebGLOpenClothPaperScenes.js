// Last modified: 30 December 2026
// WebGLOpenClothPaperScenes.js: the scenes after the methods' papers'
// figures (#97) on a web page, as the C++ demos show them (the core's
// opencloth/paper_scenes.h; here app/paper_scenes.js), in two views: as the
// paper's figure (the default: ESIC's fabric with the piece's label printed
// on it, Provot's grey mesh with its warp and weft drawn) or each piece
// coloured by its stretch, blue (none) through cream to red (the scene's
// colour scale); its label and largest stretch above it.
//   ?scene=esic            ESIC figure 1 (the default): 10 %, 1 %, 0.1 % patches
//   ?scene=provot-sheets   Provot figures 2 and 4: sheets hanging by two corners
//   ?scene=provot-flags    Provot figure 6: an elastic and a semi-rigid flag
//   ?scene=xpbd            XPBD figure 6: PBD and XPBD at 20 to 160 iterations
//   ?integrator=explicit|semi-implicit|verlet   the Provot scenes' (explicit)
//   ?view=stretch          the stretch colours
//   V             switches the view; R restarts the scene; Space pauses
//   mouse         drag a piece of cloth with the left button, drag empty
//                 space to rotate, right button to pan, wheel to zoom
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import GUI from 'three/addons/libs/lil-gui.module.min.js';
import { FixedTimeStep, pickOnRay } from './app/core.js';
import { PAPER_SCENES, maxStructuralStretch, particleStretch } from './app/paper_scenes.js';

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
const fill = new THREE.DirectionalLight(0xffffff, 0.6);		// lights the backs too
fill.position.set(-4, -2, -5);
scene.add(fill);
scene.add(new THREE.GridHelper(20, 20, 0x737373, 0x737373));		// 1 m squares

const camera = new THREE.PerspectiveCamera(45, window.innerWidth / window.innerHeight, 0.05, 1000);
const controls = new OrbitControls(camera, renderer.domElement);
controls.mouseButtons = { LEFT: THREE.MOUSE.ROTATE, MIDDLE: THREE.MOUSE.PAN, RIGHT: THREE.MOUSE.PAN };
// the C++ demos' view (Viewer::SetView): yaw and pitch in degrees about the target
function setView(target, distance, yawDeg, pitchDeg) {
	const yaw = THREE.MathUtils.degToRad(yawDeg), pitch = THREE.MathUtils.degToRad(pitchDeg);
	controls.target.set(...target);
	camera.position.set(target[0] + distance * Math.sin(yaw) * Math.cos(pitch), target[1] + distance * Math.sin(pitch),
		target[2] + distance * Math.cos(yaw) * Math.cos(pitch));
	controls.update();
}

// the stretch colours of demos/common/paper_scene_view.h, in linear sRGB for three.js
const linear = (c) => (c <= 0.04045 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4);
const BLUE = [0x1d, 0x2b, 0xd8].map((c) => c / 255), CREAM = [0xe8, 0xe4, 0xdc].map((c) => c / 255), RED = [0xe0, 0x33, 0x1f].map((c) => c / 255);
function stretchColor(t, out, o) {
	t = Math.min(Math.max(t, 0), 1);
	const a = t < 0.5 ? BLUE : CREAM, b = t < 0.5 ? CREAM : RED, u = t < 0.5 ? 2 * t : 2 * t - 1;
	for (let c = 0; c < 3; c++) out[o + c] = linear(a[c] + (b[c] - a[c]) * u);
}

// the fabric of ESIC's figure 1 (as demos/common/paper_scene_view.h's
// FabricTexture and the OpenCloth fast projection page): dark blue, rows of
// "inextensibility of cloth" in light blue, the label large in yellow
function fabricTexture(label) {
	const size = 1024, canvas = document.createElement('canvas');
	canvas.width = canvas.height = size;
	const g = canvas.getContext('2d');
	g.fillStyle = '#223463';
	g.fillRect(0, 0, size, size);
	g.fillStyle = '#a9d3f5';
	g.font = 'bold 46px Arial, sans-serif';
	g.textBaseline = 'middle';
	for (let r = 0; r < 8; r++) {
		const y = 60 + r * 128, off = r % 2 ? -160 : 0;
		for (let x = off; x < size; x += 560) g.fillText('inextensibility of cloth', x + 10, y);
	}
	g.fillStyle = '#f2c230';
	g.textAlign = 'center';
	g.font = `${label.length > 3 ? 300 : 380}px Georgia, 'Times New Roman', serif`;
	g.fillText(label, size / 2, size / 2 + 20);
	const t = new THREE.CanvasTexture(canvas);
	t.colorSpace = THREE.SRGBColorSpace;
	t.flipY = false;		// v = 0 at the top, as the scenes' uvs
	t.anisotropy = renderer.capabilities.getMaxAnisotropy();
	return t;
}

// ---------------------------------------------------------------- what a scene draws
const world = new THREE.Group();
scene.add(world);
let paper = null, drawn = [];

function build() {
	world.clear();
	for (const d of drawn) { d.label.remove(); d.geometry.dispose(); d.material.dispose(); d.texture?.dispose(); d.weave?.geometry.dispose(); }
	drawn = paper.pieces.map((cloth, k) => {
		const p = cloth.particles;
		const position = new THREE.BufferAttribute(new Float32Array(3 * p.n), 3).setUsage(THREE.DynamicDrawUsage);
		const color = new THREE.BufferAttribute(new Float32Array(3 * p.n), 3).setUsage(THREE.DynamicDrawUsage);
		const geometry = new THREE.BufferGeometry();
		geometry.setAttribute('position', position);
		geometry.setAttribute('color', color);
		if (paper.uvs[k]) geometry.setAttribute('uv', new THREE.BufferAttribute(paper.uvs[k], 2));
		geometry.setIndex(new THREE.BufferAttribute(cloth.triangles, 1));
		const texture = paper.uvs[k] ? fabricTexture(paper.labels[k].replace(/ /g, '')) : null;
		// pushed back a little, so that the warp and weft drawn on it show
		const material = new THREE.MeshStandardMaterial({ vertexColors: true, roughness: 0.9, side: THREE.DoubleSide,
			polygonOffset: true, polygonOffsetFactor: 1, polygonOffsetUnits: 1 });
		const mesh = new THREE.Mesh(geometry, material);
		mesh.frustumCulled = false;
		world.add(mesh);
		let weave = null;		// a piece without a fabric: its structural edges, as Provot's figures draw them
		if (!texture) {
			const pairs = [];
			for (let e = 0; e < cloth.edgeKind.length; e++) if (cloth.edgeKind[e] === 0) pairs.push(cloth.edges[2 * e], cloth.edges[2 * e + 1]);
			const g = new THREE.BufferGeometry();
			g.setAttribute('position', position);
			g.setIndex(pairs);
			weave = new THREE.LineSegments(g, new THREE.LineBasicMaterial({ color: 0x40454f }));
			weave.frustumCulled = false;
			world.add(weave);
		}
		const pins = new THREE.Points(new THREE.BufferGeometry(), new THREE.PointsMaterial({ color: 0xe0331f, size: 0.05 }));
		pins.frustumCulled = false;
		world.add(pins);
		const label = document.createElement('div');
		label.className = 'label';
		document.body.appendChild(label);
		return { cloth, position, color, geometry, material, texture, weave, pins, label, stretch: new Float32Array(p.n), name: paper.labels[k] };
	});
	if (paper.lines.length) {		// the flags' poles
		const g = new THREE.BufferGeometry().setAttribute('position', new THREE.Float32BufferAttribute(paper.lines.flat(), 3));
		world.add(new THREE.LineSegments(g, new THREE.LineBasicMaterial({ color: 0x8c8c94 })));
	}
	document.getElementById('legend-max').textContent = `${Math.round(paper.colorScale * 100)} % stretch`;
}

const top = new THREE.Vector3(), legend = document.querySelector('.legend');
function draw() {
	for (const d of drawn) {
		const p = d.cloth.particles, a = d.position.array, c = d.color.array;
		const fabric = !state.stretch && d.texture;
		if (d.material.map !== (fabric ? d.texture : null)) { d.material.map = fabric ? d.texture : null; d.material.needsUpdate = true; }
		particleStretch(d.cloth, d.stretch);
		let highest = -Infinity;
		for (let i = 0; i < p.n; i++) {
			a[3 * i] = p.x[i]; a[3 * i + 1] = p.y[i]; a[3 * i + 2] = p.z[i];
			if (fabric) c[3 * i] = c[3 * i + 1] = c[3 * i + 2] = 1;
			else if (!state.stretch) { c[3 * i] = c[3 * i + 1] = 0.64; c[3 * i + 2] = 0.68; }		// Provot's grey (linear)
			else stretchColor(d.stretch[i] / paper.colorScale, c, 3 * i);
			highest = Math.max(highest, p.y[i]);
		}
		if (d.weave) d.weave.visible = !state.stretch;
		d.position.needsUpdate = true;
		d.color.needsUpdate = true;
		d.geometry.computeVertexNormals();
		d.pins.geometry.setAttribute('position', new THREE.Float32BufferAttribute(d.cloth.pinned.flatMap((i) => [p.x[i], p.y[i], p.z[i]]), 3));
		// the label above the middle of the piece's held particles
		const held = d.cloth.pinned;
		top.set(held.reduce((s, i) => s + p.x[i], 0) / held.length, highest + 0.12, held.reduce((s, i) => s + p.z[i], 0) / held.length).project(camera);
		d.label.style.left = `${((top.x + 1) / 2) * window.innerWidth}px`;
		d.label.style.top = `${((1 - top.y) / 2) * window.innerHeight}px`;
		d.label.style.display = top.z < 1 ? '' : 'none';
		d.label.textContent = paper.sag ? `${d.name}: ${paper.sag(drawn.indexOf(d)).toFixed(2)} m`		// XPBD's figure: the sag
			: `${d.name}${/^[\d.]+ %$/.test(d.name) ? ' allowed' : ''} · ${(maxStructuralStretch(d.cloth) * 100).toFixed(paper.colorScale < 0.05 ? 2 : 1)} %`;
	}
}

// ---------------------------------------------------------------- the panel
const ids = Object.keys(PAPER_SCENES);
const stepper = new FixedTimeStep(1 / 60, 1);		// a slow frame: slow motion rather than ever more steps (the 0.1 % patch costs most)
const query = new URLSearchParams(window.location.search);
const state = {
	scene: PAPER_SCENES.esic.name, paused: false, stretch: query.get('view') === 'stretch',
	integrator: ['explicit', 'semi-implicit', 'verlet'].includes(query.get('integrator')) ? query.get('integrator') : 'explicit',
	pause() { this.paused = !this.paused; },
	restart() { select(ids.find((id) => PAPER_SCENES[id].name === this.scene)); },
};
const gui = new GUI({ title: 'OpenCloth: scenes from the papers' });
gui.add(state, 'scene', ids.map((id) => PAPER_SCENES[id].name)).name('scene').onChange(() => state.restart());
const integratorControl = gui.add(state, 'integrator', { 'explicit Euler (Provot)': 'explicit', 'semi-implicit Euler': 'semi-implicit', Verlet: 'verlet' })
	.name('integrator').onChange(() => state.restart());
gui.add(state, 'stretch').name('stretch colours (V)').listen();
gui.add(state, 'pause').name('Pause (Space)');
gui.add(state, 'restart').name('Restart (R)');
const note = document.createElement('div');
note.className = 'note';
gui.$children.appendChild(note);

function select(id) {
	const entry = PAPER_SCENES[id];
	paper = entry.make(state.integrator);
	integratorControl.show(!!entry.integrators);
	state.scene = entry.name;
	gui.controllersRecursive()[0].updateDisplay();
	build();
	setView(paper.lookAt, paper.distance, paper.yaw, paper.pitch);
	drag = null;
	controls.enabled = true;
	stepper.reset();
	note.textContent = `After ${entry.reference}.`;
}

// ---------------------------------------------------------------- mouse and keys
const raycaster = new THREE.Raycaster(), pointer = new THREE.Vector2();
let drag = null;		// { piece, index, depth }
function ray(event) {
	const r = renderer.domElement.getBoundingClientRect();
	pointer.set(((event.clientX - r.left) / r.width) * 2 - 1, -((event.clientY - r.top) / r.height) * 2 + 1);
	raycaster.setFromCamera(pointer, camera);
	const o = raycaster.ray.origin, d = raycaster.ray.direction;
	return [[o.x, o.y, o.z], [d.x, d.y, d.z]];
}
const along = (o, d, t) => o.map((v, k) => v + t * d[k]);
renderer.domElement.addEventListener('pointerdown', (event) => {
	if (event.button !== 0) return;
	const [o, d] = ray(event), radius = 0.04 * camera.position.distanceTo(controls.target) / 3;
	let best = null;
	paper.pieces.forEach((cloth, piece) => {
		const hit = pickOnRay(cloth.particles, o, d, radius);
		if (hit && (!best || hit.depth < best.depth)) best = { piece, index: hit.index, depth: hit.depth };
	});
	if (!best) return;		// empty space: the camera turns
	drag = best;
	paper.grab(drag.piece, drag.index, along(o, d, drag.depth));
	controls.enabled = false;
	renderer.domElement.setPointerCapture(event.pointerId);
}, { capture: true });	// before OrbitControls' own handler
renderer.domElement.addEventListener('pointermove', (event) => {
	if (!drag) return;
	const [o, d] = ray(event);
	paper.grab(drag.piece, drag.index, along(o, d, drag.depth));
});
renderer.domElement.addEventListener('pointerup', () => {
	if (!drag) return;
	drag = null;
	paper.release();
	controls.enabled = true;
});
window.addEventListener('keydown', (event) => {
	if (event.target instanceof HTMLInputElement || event.target instanceof HTMLSelectElement) return;
	if (event.code === 'Space') { state.pause(); event.preventDefault(); }
	else if (event.code === 'KeyR') state.restart();
	else if (event.code === 'KeyV') state.stretch = !state.stretch;
});
window.addEventListener('resize', () => {
	camera.aspect = window.innerWidth / window.innerHeight;
	camera.updateProjectionMatrix();
	renderer.setSize(window.innerWidth, window.innerHeight);
});

// ---------------------------------------------------------------- the loop
const requested = query.get('scene');
select(requested in PAPER_SCENES ? requested : 'esic');
const timer = new THREE.Timer();
timer.connect(document);		// pauses the clock while the tab is hidden
renderer.setAnimationLoop((timestamp) => {
	timer.update(timestamp);
	if (!state.paused) stepper.addTime(timer.getDelta());
	while (stepper.takeStep()) paper.step(stepper.step);
	draw();
	legend.style.display = state.stretch ? '' : 'none';
	controls.update();
	renderer.render(scene, camera);
});

// for testing: the scene, and select(id)
window.openclothPaperScenes = { get paper() { return paper; }, select, state };
