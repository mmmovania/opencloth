// Last modified: 26 December 2026
// WebGLOpenClothGPU.js: the GPU demos on their own pages, cloth in GLSL
// fragment shaders. Loaded as WebGLOpenClothGPU.js it is GPU PBD
// (WebGLOpenClothGPU.html): the cloth of Simon Green, "Stupid OpenGL Shader
// Tricks" (NVIDIA, Game Developers Conference 2003), Thomas Jakobsen's
// position-based Verlet ("Advanced Character Physics", GDC 2001) with
// structural, shear and bending constraints. Loaded as
// WebGLOpenClothGPU.js?springs it is GPU Mass Spring Verlet
// (WebGLOpenClothGPUMassSpring.html), after the 0.1 demo
// OpenCloth_Verlet_GLSL(GPGPU). Loaded as WebGLOpenClothGPU.js?implicit it is
// GPU Implicit Euler (WebGLOpenClothGPUImplicit.html), after Rodriguez-Navarro
// and Susin, "Non structured meshes for Cloth GPU simulation using FEM",
// VRIPHYS 2006. Loaded as WebGLOpenClothGPU.js?explicit, ?semi, ?midpoint
// or ?rk4 it is GPU Explicit Euler, GPU Semi-implicit Euler, GPU Midpoint or
// GPU RK4 (WebGLOpenClothGPUExplicit.html, WebGLOpenClothGPUSemiImplicit.html,
// WebGLOpenClothGPUMidpoint.html, WebGLOpenClothGPURK4.html), the 0.1 demos
// OpenCloth_ExplicitEuler (its three integrators) and OpenCloth_SemiImplicit
// on the GPU. Loaded as WebGLOpenClothGPU.js?imex it is GPU IMEX
// (WebGLOpenClothGPUIMEX.html), the 0.1 demo OpenCloth_IMEX on the GPU; as
// WebGLOpenClothGPU.js?xpbd GPU XPBD (WebGLOpenClothGPUXPBD.html), the demo
// OpenCloth_Demo_xpbd on the GPU; as WebGLOpenClothGPU.js?sbd GPU SBD
// (WebGLOpenClothGPUSBD.html), the demo OpenCloth_Demo_sbd on the GPU; as
// WebGLOpenClothGPU.js?pd GPU PD (WebGLOpenClothGPUPD.html), the demo
// OpenCloth_Demo_pd on the GPU; as WebGLOpenClothGPU.js?vbd GPU VBD
// (WebGLOpenClothGPUVBD.html), the demo OpenCloth_Demo_vbd on the GPU; as
// WebGLOpenClothGPU.js?avbd GPU AVBD (WebGLOpenClothGPUAVBD.html), the demo
// OpenCloth_Demo_avbd on the GPU; as WebGLOpenClothGPU.js?fem GPU Corotated FEM
// (WebGLOpenClothGPUFEM.html), the cloth of the Corotated FEM method on the GPU; as
// WebGLOpenClothGPU.js?meshless GPU Meshless FEM (WebGLOpenClothGPUMeshless.html), the
// soft body of the Meshless FEM method on the GPU (#81); as
// WebGLOpenClothGPU.js?fem&tets GPU Corotated FEM on the soft body's tetrahedra
// (WebGLOpenClothGPUFEMTets.html), the Corotated FEM method's beam on the GPU (#81); as
// WebGLOpenClothGPU.js?mcloth GPU Meshless Cloth (WebGLOpenClothGPUMeshlessCloth.html), the
// Meshless Cloth method's shell on the GPU (#90). The solvers are the web app's
// (app/gpu_method.js), so these pages and the app's GPU methods are the same
// simulations; this file only sets up the scene, the mouse and a small panel.
// openclothGpu.check(300) in the console compares the GPU with its CPU version
// (app/core.js).
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import GUI from 'three/addons/libs/lil-gui.module.min.js';
import { FixedTimeStep } from './app/core.js';
import { ClothMethod } from './app/methods.js';
import { GpuPbd, GpuMassSpring, GpuImplicit, GpuExplicitEuler, GpuSemiImplicitEuler, GpuMidpoint, GpuRK4, GpuImex, GpuXpbd, GpuSbd, GpuPd, GpuVbd, GpuAvbd, GpuCorotatedFem, GpuMeshlessFem, GpuMeshlessCloth, compilingNotice, afterPaint } from './app/gpu_method.js';

// ---------------------------------------------------------------- renderer, camera, scene
const renderer = new THREE.WebGLRenderer({ antialias: true });
renderer.debug.checkShaderErrors = new URLSearchParams(window.location.search).has('debug');		// the check waits for each compile (the page's ?debug)
renderer.setPixelRatio(window.devicePixelRatio);
renderer.setSize(window.innerWidth, window.innerHeight);
document.body.appendChild(renderer.domElement);

const scene = new THREE.Scene();
scene.background = new THREE.Color(0x2e333d);
scene.add(new THREE.HemisphereLight(0xffffff, 0x404040, 1.2));
const sun = new THREE.DirectionalLight(0xffffff, 2.0);
sun.position.set(3, 10, 6);
scene.add(sun);
scene.add(new THREE.GridHelper(20, 20, 0x737373, 0x737373));		// 1 m squares

// the apps' orbit camera
const camera = new THREE.PerspectiveCamera(45, window.innerWidth / window.innerHeight, 0.1, 1000);
const target = new THREE.Vector3(0, 2.2, 0.8);
const yaw = THREE.MathUtils.degToRad(55), pitch = THREE.MathUtils.degToRad(18);
camera.position.set(target.x + 10 * Math.sin(yaw) * Math.cos(pitch), target.y + 10 * Math.sin(pitch),
	target.z + 10 * Math.cos(yaw) * Math.cos(pitch));
const controls = new OrbitControls(camera, renderer.domElement);
controls.target.copy(target);
controls.mouseButtons = { LEFT: THREE.MOUSE.ROTATE, MIDDLE: THREE.MOUSE.PAN, RIGHT: THREE.MOUSE.PAN };
controls.update();

// ---------------------------------------------------------------- what the method draws into
// the method's render() calls view.drawGpu(): its own mesh (drawn from its
// textures), the ellipsoid and the mouse spring
const view = {
	display: { surface: true, edges: true, particles: false },
	ellipsoid: new THREE.Mesh(new THREE.SphereGeometry(1, 30, 30), new THREE.MeshStandardMaterial({ color: 0x8c8c99, roughness: 0.8 })),
	mouseLine: new THREE.Line(new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(), new THREE.Vector3()]),
		new THREE.LineBasicMaterial({ color: 0x00ffff })),
	drawGpu(method, dragPosition) {
		if (method.group.parent !== scene) scene.add(method.group);
		method.surface.visible = this.display.surface;
		method.edges.visible = this.display.edges;
		method.points.visible = this.display.particles;
		this.ellipsoid.visible = ClothMethod.scene.ellipsoid;
		this.ellipsoid.matrix.fromArray(method.ellipsoid.transform);
		this.mouseLine.visible = !!dragPosition;
		if (dragPosition) {
			const line = this.mouseLine.geometry.attributes.position;
			line.setXYZ(0, ...dragPosition);
			line.setXYZ(1, ...method.dragTarget);
			line.needsUpdate = true;
		}
	},
};
view.ellipsoid.matrixAutoUpdate = false;
view.mouseLine.frustumCulled = false;
scene.add(view.ellipsoid, view.mouseLine);

// ---------------------------------------------------------------- the simulation
const params = new URL(import.meta.url).searchParams;
const springs = ['springs', 'implicit', 'explicit', 'semi', 'midpoint', 'rk4', 'imex'].some((k) => params.has(k));		// a method with masses
const cloth = params.has('implicit') ? new GpuImplicit(renderer) : params.has('explicit') ? new GpuExplicitEuler(renderer)
	: params.has('semi') ? new GpuSemiImplicitEuler(renderer) : params.has('midpoint') ? new GpuMidpoint(renderer)
	: params.has('rk4') ? new GpuRK4(renderer) : params.has('imex') ? new GpuImex(renderer) : params.has('xpbd') ? new GpuXpbd(renderer) : params.has('sbd') ? new GpuSbd(renderer) : params.has('pd') ? new GpuPd(renderer) : params.has('vbd') ? new GpuVbd(renderer) : params.has('avbd') ? new GpuAvbd(renderer) : params.has('fem') ? new GpuCorotatedFem(renderer) : params.has('meshless') ? new GpuMeshlessFem(renderer) : params.has('mcloth') ? new GpuMeshlessCloth(renderer)
	: params.has('springs') ? new GpuMassSpring(renderer) : new GpuPbd(renderer);
const body = params.has('meshless') || params.has('tets');		// the soft body
if (params.has('tets')) ClothMethod.scene.body = 'soft body (tetrahedra)';
cloth.init();
const stepper = new FixedTimeStep(1 / 60, 5);
// the shaders compiled before the first steps, with a notice meanwhile
let compiling = true, timeFirstStep = false;
compilingNotice(`Compiling shaders for ${cloth.name}…`);
{
	const start = performance.now();
	afterPaint().then(() => cloth.precompile()).then(() => {
		console.log(`${cloth.name}: shaders compiled in ${(performance.now() - start).toFixed(0)} ms`);
		compiling = false;
		timeFirstStep = true;
		compilingNotice(null);
		stepper.reset();
	});
}
const state = {
	paused: false,
	reset: () => { cloth.init(); stepper.reset(); },
	pause: () => { state.paused = !state.paused; pauseButton.name(state.paused ? 'Run' : 'Pause'); },
};

// ---------------------------------------------------------------- the panel
const gui = new GUI({ title: cloth.name });
const pauseButton = gui.add(state, 'pause').name('Pause');
gui.add(state, 'reset').name('Reset');
const sceneFolder = gui.addFolder('Scene');
if (body) sceneFolder.add(ClothMethod.scene, 'density', 5, 200, 1).name('density (kg/m³)').onFinishChange(state.reset);		// the soft body
else sceneFolder.add(ClothMethod.scene, 'quads', 4, 60, 1).name('quads per side').onFinishChange(state.reset);
sceneFolder.add(ClothMethod.scene, 'ellipsoid').onChange(state.reset);
if (!body && (springs || params.has('xpbd') || params.has('pd') || params.has('vbd') || params.has('avbd') || params.has('fem') || params.has('mcloth')))		// the methods with masses (XPBD's compliance is in m/N, PD's and VBD's ks in N/m)
	sceneFolder.add(ClothMethod.scene, 'gsm', 50, 1000, 1).name('fabric (g/m²)').onFinishChange(state.reset);
if (springs) {		// and the mass-spring methods' contact friction
	sceneFolder.add(ClothMethod.scene, 'contact', ['slide', 'stop (0.1 demos)']).name('ellipsoid contact');
	sceneFolder.add(ClothMethod.scene, 'friction', 0, 1, 0.01).name('contact friction');
}
sceneFolder.add(ClothMethod.scene, 'margin', 0, 0.2, 0.005).name('collision margin');
const displayFolder = gui.addFolder('Display').close();
displayFolder.add(view.display, 'surface');
displayFolder.add(view.display, 'edges');
displayFolder.add(view.display, 'particles');
cloth.drawUI(gui.addFolder('Solver'));

// ---------------------------------------------------------------- mouse and keys
const raycaster = new THREE.Raycaster(), pointer = new THREE.Vector2();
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
	if (!cloth.onMouse('press', ...ray(event))) return;		// empty space: the camera turns
	dragging = true;
	controls.enabled = false;
	renderer.domElement.setPointerCapture(event.pointerId);
}, { capture: true });	// before OrbitControls' own handler
renderer.domElement.addEventListener('pointermove', (event) => { if (dragging) cloth.onMouse('move', ...ray(event)); });
renderer.domElement.addEventListener('pointerup', (event) => {
	if (!dragging) return;
	cloth.onMouse('release', ...ray(event));
	dragging = false;
	controls.enabled = true;
});
window.addEventListener('keydown', (event) => {
	if (event.target instanceof HTMLInputElement) return;
	if (event.code === 'Space') { state.pause(); event.preventDefault(); }
	else if (event.code === 'KeyR') state.reset();
});
window.addEventListener('resize', () => {
	camera.aspect = window.innerWidth / window.innerHeight;
	camera.updateProjectionMatrix();
	renderer.setSize(window.innerWidth, window.innerHeight);
});

// ---------------------------------------------------------------- the loop
const timer = new THREE.Timer();
timer.connect(document);		// pauses the clock while the tab is hidden
renderer.setAnimationLoop((timestamp) => {
	timer.update(timestamp);
	if (!state.paused && !compiling) stepper.addTime(timer.getDelta());
	const start = performance.now();
	let n = 0;
	while (stepper.takeStep()) { cloth.step(stepper.step); n++; }
	if (timeFirstStep && n > 0) {
		renderer.getContext().finish();
		console.log(`${cloth.name}: first ${n} step${n > 1 ? 's' : ''} in ${(performance.now() - start).toFixed(1)} ms`);
		timeFirstStep = false;
	}
	cloth.render(view);
	controls.update();
	renderer.render(scene, camera);
});

// for testing: openclothGpu.check(steps) compares the GPU with the CPU
window.openclothGpu = cloth;
