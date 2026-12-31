// Last modified: 31 December 2026
// WebGLOpenClothPaperScenes.js: the scenes after the methods' papers'
// figures (#97) on a web page, as the C++ demos show them (the core's
// opencloth/paper_scenes.h; here app/paper_scenes.js), in two views: as the
// paper's figure (the default: ESIC's fabric with the piece's label printed
// on it, Provot's grey mesh with its warp and weft drawn, XPBD's panels,
// Baraff and Witkin's fabrics and solids on navy) or each piece
// coloured by its stretch, blue (none) through cream to red (the scene's
// colour scale); its label and largest stretch above it.
//   ?scene=esic            ESIC figure 1 (the default): 10 %, 1 %, 0.1 % patches
//   ?scene=provot-sheets   Provot figures 2 and 4: sheets hanging by two corners
//   ?scene=provot-flags    Provot figure 6: an elastic and a semi-rigid flag
//   ?scene=xpbd            XPBD figure 6: PBD and XPBD at 20 to 160 iterations
//   ?scene=baraff-table    Baraff and Witkin figure 1: a cloth onto a round table
//   ?scene=baraff-cylinder Baraff and Witkin figure 2: a sheet onto a cylinder
//   ?scene=imex            IMEX figure 7: hanging postures, soft to stiff springs
//   ?scene=sbd             SBD figure 3: x-stretch, y-stretch and shear varied
//   ?scene=pd-iterations   PD figure 4: PBD and PD at 4, 20, 40, 80 iterations
//   ?scene=pd-meshes       PD figure 5: one surface on four meshes
//   ?scene=vbd-ribbons     VBD figure 2: two ribbons twisted together, three turns
//   ?scene=avbd-flag       AVBD figure 5: a flag, VBD at 20 iterations, AVBD at 5 and 20
//   ?scene=meshless-sleeve the meshless cloth paper's sleeve, twisted
//   ?flagtexture=URL       a picture of your own on AVBD's flags (the emblem otherwise)
//   ?integrator=explicit|semi-implicit|verlet   the Provot scenes' (explicit)
//   ?resolution=21|32|64   XPBD's figure's particles along a side (21; N the next)
//   ?scene=ogc-layers      OGC figure 10: layers dropped onto a cylinder (?layers=10|20|50)
//   ?scene=ipc-twist       IPC figure 14: a mat twisted by its ends (?resolution=16|40: the twist's seconds)
//   ?scene=meshless-poisson Meshless FEM figure 6: the effect of Poisson's ratio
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
const background = new THREE.Color(0x2e333d);
scene.background = background;
// the usual look: a sky light, a sun, a fill light from behind, the grid
const usual = new THREE.Group();
usual.add(new THREE.HemisphereLight(0xffffff, 0x404040, 1.2));
const sun = new THREE.DirectionalLight(0xffffff, 2.0);
sun.position.set(3, 10, 6);
usual.add(sun);
const fill = new THREE.DirectionalLight(0xffffff, 0.6);		// lights the backs too
fill.position.set(-4, -2, -5);
usual.add(fill);
usual.add(new THREE.GridHelper(20, 20, 0x737373, 0x737373));		// 1 m squares
scene.add(usual);
// XPBD's figure 6's look (panelColumns > 0): black, a dim sky light, a
// spotlight above and in front of the panel's cloth with soft shadows, a
// checkered floor; moved to each panel's cloth before it is drawn
renderer.shadowMap.enabled = true;
renderer.shadowMap.type = THREE.PCFSoftShadowMap;
const figure = new THREE.Group();
figure.add(new THREE.HemisphereLight(0xffffff, 0x202020, 0.12));		// dim: the floor dark beyond the spot
const spot = new THREE.SpotLight(0xffffff, 5, 0, 0.36, 0.5, 0);		// the cloth and about a metre of floor about it
spot.castShadow = true;
spot.shadow.mapSize.set(1024, 1024);
spot.shadow.bias = -0.0005;
figure.add(spot, spot.target);
const key = new THREE.DirectionalLight(0xffffff, 0.5);		// a little more on the cloth's front
key.position.set(0.5, 1, 2);
figure.add(key);
{
	const size = 128, canvas = document.createElement('canvas');		// two by two 0.5 m squares
	canvas.width = canvas.height = size;
	const g = canvas.getContext('2d');
	g.fillStyle = '#f7f7f7'; g.fillRect(0, 0, size, size);
	g.fillStyle = '#cccccc'; g.fillRect(0, 0, size / 2, size / 2); g.fillRect(size / 2, size / 2, size / 2, size / 2);
	const checker = new THREE.CanvasTexture(canvas);
	checker.colorSpace = THREE.SRGBColorSpace;
	checker.wrapS = checker.wrapT = THREE.RepeatWrapping;
	checker.repeat.set(80, 12);
	checker.anisotropy = renderer.capabilities.getMaxAnisotropy();
	const floor = new THREE.Mesh(new THREE.PlaneGeometry(80, 12), new THREE.MeshStandardMaterial({ map: checker, roughness: 0.95 }));
	floor.rotation.x = -Math.PI / 2;
	floor.receiveShadow = true;
	figure.add(floor);
}
scene.add(figure);
const panelCamera = new THREE.PerspectiveCamera(45, 1, 0.05, 200);
// Desbrun et al.'s figure 7's look (panelWireframe): white, a sky light for
// the stretch colours, the springs drawn as black lines (build)
// PD's figures' looks (panelLook 'sky' or 'studio'): a sky light, a sun
// casting soft shadows (the studio's), a plain floor, a light blue or pale
// grey background (renderPanels)
const plain = new THREE.Group();
plain.add(new THREE.HemisphereLight(0xffffff, 0x8a8f96, 1.3));
const plainSun = new THREE.DirectionalLight(0xffffff, 1.6);
plainSun.castShadow = true;
plainSun.shadow.mapSize.set(1024, 1024);
Object.assign(plainSun.shadow.camera, { left: -1.5, right: 1.5, top: 1.5, bottom: -1.5, near: 0.1, far: 20 });
plainSun.shadow.bias = -0.0005;
plain.add(plainSun, plainSun.target);
const plainFloor = new THREE.Mesh(new THREE.PlaneGeometry(200, 200), new THREE.MeshStandardMaterial({ color: 0xf0f0f0, roughness: 0.95 }));
plainFloor.rotation.x = -Math.PI / 2;
plainFloor.receiveShadow = true;
plain.add(plainFloor);
scene.add(plain);
// AVBD's figure 5's look (panelLook 'flag'): the sky's lights over a blue checkered floor
const flagFloor = new THREE.Mesh(new THREE.PlaneGeometry(16, 16), new THREE.MeshStandardMaterial({ roughness: 0.95 }));
{
	const t = new THREE.CanvasTexture(skyFloorTexture());
	t.colorSpace = THREE.SRGBColorSpace;
	flagFloor.material.map = t;
}
flagFloor.rotation.x = -Math.PI / 2;		// one under each panel's pole (build)
const wire = new THREE.Group();
wire.add(new THREE.HemisphereLight(0xffffff, 0x808080, 2.0));
scene.add(wire);
// Baraff and Witkin's and SBD's figures' look (backdrop): the backdrop's
// colour, a sky light and a sun, the solids; no floor, no labels
const backdrop = new THREE.Group();
backdrop.add(new THREE.HemisphereLight(0xffffff, 0x303040, 1.0));
{
	const light = new THREE.DirectionalLight(0xffffff, 2.2);
	light.position.set(2, 6, 4);
	backdrop.add(light);
}
scene.add(backdrop);
// OGC's figure 10's floor in the backdrop (backdropFloor): half-metre squares, two greys, fading
// into the backdrop's colour (paper_scene_view.h's GreyFloorTexture)
function greyFloorTexture(back, size = 512) {
	const canvas = document.createElement('canvas');
	canvas.width = canvas.height = size;
	const g = canvas.getContext('2d'), image = g.createImageData(size, size);
	for (let y = 0; y < size; y++)
		for (let x = 0; x < size; x++) {
			const u = ((x + 0.5) / size) * 16 - 8, v = ((y + 0.5) / size) * 16 - 8, light = ((Math.floor(2 * u) + Math.floor(2 * v)) & 1) !== 0;
			const t = Math.min(Math.max((Math.hypot(u, v) - 3) / 5, 0), 1), fade = t * t * (3 - 2 * t), check = light ? 0.86 : 0.58, o = 4 * (y * size + x);
			for (let k = 0; k < 3; k++) image.data[o + k] = Math.min(check + (back[k] - check) * fade, 1) * 255;
			image.data[o + 3] = 255;
		}
	g.putImageData(image, 0, 0);
	return canvas;
}
const backdropFloor = new THREE.Mesh(new THREE.PlaneGeometry(16, 16), new THREE.MeshStandardMaterial({ roughness: 0.95 }));
backdropFloor.rotation.x = -Math.PI / 2;
backdropFloor.visible = false;
backdrop.add(backdropFloor);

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

// Baraff and Witkin's figure 1's fabric (paper_scene_view.h's TilesTexture):
// 5 x 5 light tiles with a grey rim, four blue drops in a ring in each
function tilesTexture(size = 1024) {
	const canvas = document.createElement('canvas');
	canvas.width = canvas.height = size;
	const g = canvas.getContext('2d'), image = g.createImageData(size, size), rgb = image.data, tile = size / 5;
	for (let y = 0; y < size; y++)
		for (let x = 0; x < size; x++) {
			const u = ((x + 0.5) % tile) / tile, v = ((y + 0.5) % tile) / tile, edge = Math.min(u, 1 - u, v, 1 - v);
			let c = [0.80, 0.80, 0.82];
			if (edge > 0.06) c = [0.93, 0.93, 0.94];
			else if (edge > 0.035) c = [0.70, 0.70, 0.72];
			for (let k = 0; k < 4; k++) {
				const cx = 0.5 + (k & 1 ? 0.09 : -0.09), cy = 0.5 + (k & 2 ? 0.10 : -0.10), d = Math.hypot(u - cx, v - cy);
				if (d < 0.085) {
					const t = d / 0.085, shade = t > 0.8 ? 0.35 : 0.75 - 0.3 * t;
					c = [0.25 * shade + 0.05, 0.25 * shade + 0.08, 0.55 + 0.4 * shade];
					if (t < 0.35 && u - cx < 0 && v - cy < 0) c = [0.65, 0.7, 0.95];
				}
			}
			const o = 4 * (y * size + x);
			for (let k = 0; k < 3; k++) rgb[o + k] = Math.floor(Math.min(c[k], 1) * 255);
			rgb[o + 3] = 255;
		}
	g.putImageData(image, 0, 0);
	return canvas;
}
// their figure 2's (SpeckleTexture): 2 x 2 pixel dots of four blue-greys, by
// the same xorshift32 as the C++
function speckleTexture(size = 512) {
	const canvas = document.createElement('canvas');
	canvas.width = canvas.height = size;
	const g = canvas.getContext('2d'), image = g.createImageData(size, size), rgb = image.data;
	const colors = [[0x3a, 0x40, 0x70], [0x7c, 0x84, 0xa8], [0xb0, 0xb6, 0xcc], [0x5a, 0x60, 0x8c]];
	let state = 12345;
	for (let y = 0; y < size; y += 2)
		for (let x = 0; x < size; x += 2) {
			state ^= state << 13; state >>>= 0; state ^= state >>> 17; state ^= state << 5; state >>>= 0;
			const c = colors[state % 4];
			for (let dy = 0; dy < 2; dy++)
				for (let dx = 0; dx < 2; dx++) {
					const o = 4 * ((y + dy) * size + x + dx);
					rgb[o] = c[0]; rgb[o + 1] = c[1]; rgb[o + 2] = c[2]; rgb[o + 3] = 255;
				}
		}
	g.putImageData(image, 0, 0);
	return canvas;
}
// AVBD's flag's emblem (paper_scene_view.h's EmblemTexture, an original
// design): on white, a red ring at the right and a blue wave across
function emblemTexture(size = 512) {
	const canvas = document.createElement('canvas');
	canvas.width = canvas.height = size;
	const g = canvas.getContext('2d'), image = g.createImageData(size, size), aspect = 1.5 / 0.9;
	for (let y = 0; y < size; y++)
		for (let x = 0; x < size; x++) {
			const u = (x + 0.5) / size, v = (y + 0.5) / size;
			let c = [0.97, 0.97, 0.96];
			const rx = (u - 0.62) * aspect, ry = v - 0.5, dr = Math.abs(Math.hypot(rx, ry) - 0.27);
			if (dr < 0.07) { const t = dr / 0.07, sh = 1 - 0.35 * t * t; c = [0.80 * sh, 0.10 * sh, 0.18 * sh]; }
			if (u > 0.12 && u < 0.9) {
				const wave = 0.5 + 0.16 * Math.sin(2 * Math.PI * 1.3 * (u - 0.12)), dw = Math.abs(v - wave);
				const taper = Math.min((u - 0.12) / 0.08, (0.9 - u) / 0.08, 1);
				if (dw < 0.06 * taper) { const t = dw / (0.06 * taper), sh = 1 - 0.35 * t * t; c = [0.18 * sh, 0.40 * sh, 0.82 * sh]; }
			}
			const o = 4 * (y * size + x);
			for (let k = 0; k < 3; k++) image.data[o + k] = Math.min(c[k], 1) * 255;
			image.data[o + 3] = 255;
		}
	g.putImageData(image, 0, 0);
	return canvas;
}
// AVBD's figure's floor (paper_scene_view.h's SkyFloorTexture): 16 m of 1 m
// squares, blue grey and pale blue, fading into the sky towards the edges
function skyFloorTexture(size = 512) {
	const canvas = document.createElement('canvas');
	canvas.width = canvas.height = size;
	const g = canvas.getContext('2d'), image = g.createImageData(size, size), sky = [0.70, 0.78, 0.95];
	for (let y = 0; y < size; y++)
		for (let x = 0; x < size; x++) {
			const u = ((x + 0.5) / size) * 16 - 8, v = ((y + 0.5) / size) * 16 - 8, light = ((Math.floor(u) + Math.floor(v)) & 1) !== 0;
			const t = Math.min(Math.max((Math.hypot(u, v) - 3) / 5, 0), 1), fade = t * t * (3 - 2 * t);
			const check = light ? [0.86, 0.88, 0.97] : [0.52, 0.56, 0.78], o = 4 * (y * size + x);
			for (let k = 0; k < 3; k++) image.data[o + k] = Math.min(check[k] + (sky[k] - check[k]) * fade, 1) * 255;
			image.data[o + 3] = 255;
		}
	g.putImageData(image, 0, 0);
	return canvas;
}
// the meshless sleeve's tartan (paper_scene_view.h's TartanTexture): one
// repeat of the sett, warp and weft alike, crossing in a 2/2 twill
function tartanTexture(size = 512) {
	const colours = [[0.80, 0.62, 0.36], [0.55, 0.36, 0.18], [0.93, 0.86, 0.70], [0.36, 0.42, 0.55], [0.70, 0.30, 0.16]];
	const bands = [[0, 12], [1, 6], [2, 2], [1, 6], [0, 4], [3, 1], [0, 4], [4, 1]];		// half the sett, mirrored
	const colour = (t) => {
		let x = (t % 1) * 72;
		if (x >= 36) x = 72 - x;
		for (const [c, w] of bands) { if (x < w) return colours[c]; x -= w; }
		return colours[0];
	};
	const canvas = document.createElement('canvas');
	canvas.width = canvas.height = size;
	const g = canvas.getContext('2d'), image = g.createImageData(size, size);
	for (let y = 0; y < size; y++)
		for (let x = 0; x < size; x++) {
			const a = colour((x + 0.5) / size), b = colour((y + 0.5) / size), warpOnTop = ((Math.floor(x / 2) + Math.floor(y / 2)) % 4) < 2;
			const top = warpOnTop ? a : b, shade = warpOnTop ? 1 : 0.92, o = 4 * (y * size + x);
			for (let c = 0; c < 3; c++) image.data[o + c] = Math.min(0.6 * top[c] * shade + 0.2 * (a[c] + b[c]), 1) * 255;
			image.data[o + 3] = 255;
		}
	g.putImageData(image, 0, 0);
	return canvas;
}
// ?flagtexture=URL: a picture of your own on AVBD's flags in place of the emblem
const flagTextureUrl = new URLSearchParams(window.location.search).get('flagtexture');
// a piece's texture by the scene's fabric
function pieceTexture(k) {
	if (paper.fabric === 'esic') return fabricTexture(paper.labels[k].replace(/ /g, ''));
	if (paper.fabric === 'tartan') {		// repeated over the sleeve
		const t = new THREE.CanvasTexture(tartanTexture());
		t.colorSpace = THREE.SRGBColorSpace;
		t.wrapS = t.wrapT = THREE.RepeatWrapping;
		t.anisotropy = renderer.capabilities.getMaxAnisotropy();
		return t;
	}
	if (paper.fabric === 'emblem') {
		const t = flagTextureUrl ? new THREE.TextureLoader().load(flagTextureUrl) : new THREE.CanvasTexture(emblemTexture());
		t.colorSpace = THREE.SRGBColorSpace;
		t.flipY = false;
		t.anisotropy = renderer.capabilities.getMaxAnisotropy();
		return t;
	}
	const t = new THREE.CanvasTexture(paper.fabric === 'tiles' ? tilesTexture() : speckleTexture());
	t.colorSpace = THREE.SRGBColorSpace;
	t.flipY = false;
	t.anisotropy = renderer.capabilities.getMaxAnisotropy();
	return t;
}
// an upright cylinder with a rounded edge (PaperScene's solids), revolved
// from its profile as paper_scene_view.h's SolidMesh
function solidMesh(c) {
	const profile = [new THREE.Vector2(0, 0)], r = Math.max(c.rounding, 1e-4);
	for (let k = 0; k <= 6; k++) { const a = -Math.PI / 2 + (Math.PI / 2) * k / 6; profile.push(new THREE.Vector2(c.radius - r + r * Math.cos(a), r + r * Math.sin(a))); }
	for (let k = 0; k <= 6; k++) { const a = (Math.PI / 2) * k / 6; profile.push(new THREE.Vector2(c.radius - r + r * Math.cos(a), c.height - r + r * Math.sin(a))); }
	profile.push(new THREE.Vector2(0, c.height));
	const mesh = new THREE.Mesh(new THREE.LatheGeometry(profile, 64),
		new THREE.MeshStandardMaterial({ color: new THREE.Color().setRGB(...c.color.map(linear), THREE.LinearSRGBColorSpace), roughness: 0.6, side: THREE.DoubleSide }));
	mesh.position.set(...c.base);
	if (c.lying) mesh.rotation.x = Math.PI / 2;		// its axis along +z (OGC's cylinder): the lathe's y turned onto z
	return mesh;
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
		const texture = paper.uvs[k] ? pieceTexture(k) : null;
		// pushed back a little, so that the warp and weft drawn on it show
		const material = new THREE.MeshStandardMaterial({ vertexColors: true, roughness: 0.9, side: THREE.DoubleSide,
			polygonOffset: true, polygonOffsetFactor: 1, polygonOffsetUnits: 1 });
		const mesh = new THREE.Mesh(geometry, material);
		mesh.frustumCulled = false;
		mesh.castShadow = true;
		world.add(mesh);
		let weave = null;		// a piece without a fabric: its structural edges, as Provot's figures draw them
		if (paper.panelWireframe) {		// Desbrun et al.'s figure 7: all its springs, black
			const g = new THREE.BufferGeometry();
			g.setAttribute('position', position);
			g.setIndex(Array.from(cloth.edges));
			weave = new THREE.LineSegments(g, new THREE.LineBasicMaterial({ color: 0x000000 }));
			weave.frustumCulled = false;
			world.add(weave);
		} else if (!texture && paper.warpAndWeft) {
			const pairs = [];
			for (let e = 0; e < cloth.edgeKind.length; e++) if (cloth.edgeKind[e] === 0) pairs.push(cloth.edges[2 * e], cloth.edges[2 * e + 1]);
			const g = new THREE.BufferGeometry();
			g.setAttribute('position', position);
			g.setIndex(pairs);
			weave = new THREE.LineSegments(g, new THREE.LineBasicMaterial({ color: paper.backdrop ? 0x1e0000 : 0x40454f }));		// SBD's figure: dark edges on red
			weave.frustumCulled = false;
			world.add(weave);
		}
		const pins = new THREE.Points(new THREE.BufferGeometry(), new THREE.PointsMaterial({ color: 0xe0331f, size: 0.05 }));
		pins.frustumCulled = false;
		pins.visible = !paper.panelColumns && !paper.backdrop;		// the figures show none
		world.add(pins);
		const label = document.createElement('div');
		label.className = 'label';
		document.body.appendChild(label);
		return { cloth, position, color, geometry, material, texture, weave, pins, label, stretch: new Float32Array(p.n), name: paper.labels[k] };
	});
	sceneLines = null;
	if (paper.lines.length) {		// the flags' poles, SBD's handles (moved in draw)
		const g = new THREE.BufferGeometry().setAttribute('position', new THREE.Float32BufferAttribute(paper.lines.flat(), 3).setUsage(THREE.DynamicDrawUsage));
		const color = new THREE.Color().setRGB(...paper.lineColor.map(linear), THREE.LinearSRGBColorSpace);
		sceneLines = new THREE.LineSegments(g, new THREE.LineBasicMaterial({ color }));
		sceneLines.frustumCulled = false;
		world.add(sceneLines);
	}
	for (const r of paper.rods) {		// the bars
		const a = new THREE.Vector3(...r.a), b = new THREE.Vector3(...r.b), rod = new THREE.Mesh(
			new THREE.CylinderGeometry(r.radius, r.radius, a.distanceTo(b), 24),
			paper.panelLook === 'flag' ? new THREE.MeshStandardMaterial({ color: 0x202226, roughness: 0.5 })		// AVBD's pole, dark
				: new THREE.MeshStandardMaterial({ color: 0xd8d8dc, metalness: 0.5, roughness: 0.25 }));
		rod.position.copy(a).add(b).multiplyScalar(0.5);
		rod.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), b.clone().sub(a).normalize());
		rod.castShadow = true;
		world.add(rod);
	}
	for (const c of paper.solids) world.add(solidMesh(c));
	const panels = paper.panelColumns > 0;
	usual.visible = !panels && !paper.backdrop;
	const plainLook = panels && !paper.panelWireframe && ['sky', 'studio', 'flag'].includes(paper.panelLook);
	plainFloor.visible = paper.panelLook !== 'flag';
	if (paper.panelLook === 'flag')
		for (const c of paper.panelCentres) { const f = flagFloor.clone(); f.position.set(c[0], 0, c[2]); world.add(f); }
	figure.visible = panels && !paper.panelWireframe && !plainLook;
	wire.visible = paper.panelWireframe;
	plain.visible = plainLook;
	plainSun.castShadow = paper.panelLook === 'studio';		// the sky's figure shows no shadows
	for (const d of drawn) d.label.classList.toggle('dark', plainLook || !!paper.panelWireframe);
	for (const f of frames) f.remove();
	frames = paper.panelWireframe ? paper.pieces.map(() => {		// the figure's black frames
		const f = document.createElement('div');
		f.className = 'frame';
		document.body.appendChild(f);
		return f;
	}) : [];
	backdrop.visible = paper.backdrop;
	backdropFloor.visible = !!paper.backdropFloor;
	if (paper.backdropFloor && !backdropFloor.material.map) {
		const t = new THREE.CanvasTexture(greyFloorTexture(paper.backdropColor));
		t.colorSpace = THREE.SRGBColorSpace;
		backdropFloor.material.map = t;
		backdropFloor.material.needsUpdate = true;
	}
	scene.background = paper.backdrop ? new THREE.Color().setRGB(...paper.backdropColor.map(linear), THREE.LinearSRGBColorSpace) : background;
	for (const d of drawn) if (paper.backdrop) d.label.style.display = 'none';
	for (const h of headers) h.remove();
	headers = [];
	if (panels && !paper.panelWireframe && paper.panelLook !== 'studio' && paper.panelLook !== 'flag') {		// the columns' iterations, the rows' methods
		const rows = Math.ceil(paper.pieces.length / paper.panelColumns);
		for (let c = 0; c < paper.panelColumns; c++) headers.push(header(paper.labels[c].replace(/^\S+ /, '') + ' iterations'));
		for (let r = 0; r < rows; r++) headers.push(header(paper.labels[r * paper.panelColumns].replace(/ .*/, '')));
	}
	document.getElementById('legend-max').textContent = `${Math.round(paper.colorScale * 100)} % stretch`;
}

let headers = [], frames = [], sceneLines = null;
function header(text) {
	const h = document.createElement('div');
	h.className = 'header';
	h.textContent = text;
	document.body.appendChild(h);
	return h;
}
// the panels' rectangles in CSS pixels ({ x, y, w, h } from the top left),
// the grid centred with room for the headings and the sags
function panelRects() {
	const cols = paper.panelColumns, rows = Math.ceil(paper.pieces.length / cols), gap = 6;
	const left = 64, top = 44, right = 360, bottom = 64;		// the panel of controls on the right
	const W = window.innerWidth - left - right, H = window.innerHeight - top - bottom;
	const cw = Math.min(W / cols, (H / rows) * paper.panelAspect), ch = cw / paper.panelAspect;
	const x0 = left + (W - cw * cols) / 2, y0 = top + (H - ch * rows) / 2, out = [];
	for (let k = 0; k < paper.pieces.length; k++) {
		const c = k % cols, r = Math.floor(k / cols);
		out.push({ x: x0 + c * cw + gap / 2, y: y0 + r * ch + gap / 2, w: cw - gap, h: ch - gap });
	}
	return out;
}
// the middle of piece k's held particles plus the scene's panelTarget: what its panel looks at
function panelTarget(k) {
	const cloth = paper.pieces[k], p = cloth.particles, held = cloth.pinned, t = paper.panelTarget;
	if (paper.panelCentres[k]) return new THREE.Vector3(...paper.panelCentres[k]).add(new THREE.Vector3(...t));		// the scene's (AVBD's pole foot)
	return new THREE.Vector3(held.reduce((s, i) => s + p.x[i], 0) / held.length + t[0], held.reduce((s, i) => s + p.y[i], 0) / held.length + t[1],
		held.reduce((s, i) => s + p.z[i], 0) / held.length + t[2]);
}
// panel k's camera: the orbit's offset from its target, about the panel's own
function aimPanel(k, rect) {
	const t = panelTarget(k);
	panelCamera.position.copy(t).add(camera.position.clone().sub(controls.target));
	panelCamera.up.set(0, 1, 0);
	panelCamera.lookAt(t);
	panelCamera.aspect = rect.w / rect.h;
	panelCamera.updateProjectionMatrix();
	return t;
}
function renderPanels() {
	const rects = panelRects(), H = window.innerHeight;
	renderer.setScissorTest(false);
	renderer.setClearColor(0xf7f7f7, 1);
	renderer.clear();
	renderer.setScissorTest(true);
	scene.background = new THREE.Color(paper.panelWireframe ? 0xffffff : paper.panelLook === 'sky' ? 0x8cb5de : paper.panelLook === 'studio' ? 0xe6e8ea
		: paper.panelLook === 'flag' ? 0xb3c7f2 : 0x060606);
	rects.forEach((r, k) => {
		const t = aimPanel(k, r);
		plainSun.position.set(t.x - 1.2, t.y + 3, t.z + 1.0);		// from above, left and in front: the shadow falls to the right and back
		plainSun.target.position.set(t.x, 0, t.z);
		plainSun.target.updateMatrixWorld();
		spot.position.set(t.x + 0.3, 4.4, t.z + 2.2);
		spot.target.position.set(t.x, 0.5, t.z);
		spot.target.updateMatrixWorld();
		renderer.setViewport(r.x, H - r.y - r.h, r.w, r.h);
		renderer.setScissor(r.x, H - r.y - r.h, r.w, r.h);
		renderer.render(scene, panelCamera);
	});
	renderer.setScissorTest(false);
	renderer.setViewport(0, 0, window.innerWidth, H);
	scene.background = background;		// (panels have no backdrop)
	// the headings, and each cloth's sag under its panel
	const cols = paper.panelColumns;
	headers.forEach((h, i) => {
		if (i < cols) { const r = rects[i]; h.style.left = `${r.x + r.w / 2}px`; h.style.top = `${r.y - 26}px`; h.style.transform = 'translateX(-50%)'; }
		else { const r = rects[(i - cols) * cols]; h.style.left = `${r.x - 10}px`; h.style.top = `${r.y + r.h / 2}px`; h.style.transform = 'translate(-100%, -50%)'; }
	});
	frames.forEach((f, k) => {
		const r = rects[k];
		Object.assign(f.style, { left: `${r.x}px`, top: `${r.y}px`, width: `${r.w}px`, height: `${r.h}px` });
	});
	if (paper.panelWireframe || ['sky', 'studio', 'flag'].includes(paper.panelLook)) {		// the label at the top of its panel
		drawn.forEach((d, k) => {
			const r = rects[k];
			Object.assign(d.label.style, { left: `${r.x + r.w / 2}px`, top: `${r.y + 8}px`, transform: 'translateX(-50%)', display: '' });
		});
		return;
	}
	drawn.forEach((d, k) => {		// above the cloth's rod, in its panel
		const r = rects[k], p = d.cloth.particles, held = d.cloth.pinned;
		aimPanel(k, r);
		top.set(held.reduce((a, i) => a + p.x[i], 0) / held.length, held.reduce((a, i) => a + p.y[i], 0) / held.length + 0.12,
			held.reduce((a, i) => a + p.z[i], 0) / held.length).project(panelCamera);
		d.label.style.left = `${r.x + ((top.x + 1) / 2) * r.w}px`;
		d.label.style.top = `${Math.max(r.y + 24, r.y + ((1 - top.y) / 2) * r.h)}px`;
		d.label.style.transform = '';
		d.label.style.display = top.z < 1 ? '' : 'none';
	});
}

const top = new THREE.Vector3(), legend = document.querySelector('.legend');
function draw() {
	if (sceneLines) {
		const a = sceneLines.geometry.attributes.position;
		paper.lines.forEach((v, i) => a.setXYZ(i, v[0], v[1], v[2]));
		a.needsUpdate = true;
	}
	const clothColors = paper.pieces.map((_, k) => (paper.pieceColors[k] || paper.clothColor).map(linear));
	for (const d of drawn) {
		const clothLinear = clothColors[drawn.indexOf(d)];
		const p = d.cloth.particles, a = d.position.array, c = d.color.array;
		const fabric = !state.stretch && d.texture;
		if (d.material.map !== (fabric ? d.texture : null)) { d.material.map = fabric ? d.texture : null; d.material.needsUpdate = true; }
		particleStretch(d.cloth, d.stretch);
		let highest = -Infinity;
		for (let i = 0; i < p.n; i++) {
			a[3 * i] = p.x[i]; a[3 * i + 1] = p.y[i]; a[3 * i + 2] = p.z[i];
			if (fabric) c[3 * i] = c[3 * i + 1] = c[3 * i + 2] = 1;
			else if (!state.stretch) { c[3 * i] = clothLinear[0]; c[3 * i + 1] = clothLinear[1]; c[3 * i + 2] = clothLinear[2]; }		// the figure's colour
			else stretchColor(d.stretch[i] / paper.colorScale, c, 3 * i);
			highest = Math.max(highest, p.y[i]);
		}
		if (d.weave) d.weave.visible = !state.stretch;
		if (paper.panelWireframe) d.material.visible = state.stretch;		// the figure: the springs alone
		d.position.needsUpdate = true;
		d.color.needsUpdate = true;
		d.geometry.computeVertexNormals();
		d.pins.geometry.setAttribute('position', new THREE.Float32BufferAttribute(d.cloth.pinned.flatMap((i) => [p.x[i], p.y[i], p.z[i]]), 3));
		d.label.textContent = paper.panelLabels[drawn.indexOf(d)] ? paper.panelLabels[drawn.indexOf(d)]		// the scene's (AVBD's figure)
			: paper.sag ? `${d.name}: ${paper.sag(drawn.indexOf(d)).toFixed(2)} m`		// XPBD's figure: the sag
			: `${d.name}${/^[\d.]+ %$/.test(d.name) ? ' allowed' : ''} · ${(maxStructuralStretch(d.cloth) * 100).toFixed(paper.colorScale < 0.05 ? 2 : 1)} %`;
		if (paper.panelColumns) continue;		// under its panel (renderPanels)
		if (paper.backdrop) { d.label.style.display = 'none'; continue; }		// the figure has none
		// the label above the middle of the piece's held particles
		d.label.style.transform = '';
		const held = d.cloth.pinned;
		top.set(held.reduce((s, i) => s + p.x[i], 0) / held.length, highest + 0.12, held.reduce((s, i) => s + p.z[i], 0) / held.length).project(camera);
		d.label.style.left = `${((top.x + 1) / 2) * window.innerWidth}px`;
		d.label.style.top = `${((1 - top.y) / 2) * window.innerHeight}px`;
		d.label.style.display = top.z < 1 ? '' : 'none';
	}
}

// ---------------------------------------------------------------- the panel
const ids = Object.keys(PAPER_SCENES);
const stepper = new FixedTimeStep(1 / 60, 1);		// a slow frame: slow motion rather than ever more steps (the 0.1 % patch costs most)
const query = new URLSearchParams(window.location.search);
const state = {
	scene: PAPER_SCENES.esic.name, paused: false, stretch: query.get('view') === 'stretch',
	integrator: ['explicit', 'semi-implicit', 'verlet'].includes(query.get('integrator')) ? query.get('integrator') : 'explicit',
	// XPBD's figure's particles a side, OGC's figure 10's layers (?resolution= or ?layers=; the scene's default if it has no such choice)
	resolution: Number(query.get('resolution') || query.get('layers')) || 0,
	pause() { this.paused = !this.paused; },
	restart() { select(ids.find((id) => PAPER_SCENES[id].name === this.scene)); },
};
const gui = new GUI({ title: 'OpenCloth: scenes from the papers' });
gui.add(state, 'scene', ids.map((id) => PAPER_SCENES[id].name)).name('scene').onChange(() => state.restart());
const integratorControl = gui.add(state, 'integrator', { 'explicit Euler (Provot)': 'explicit', 'semi-implicit Euler': 'semi-implicit', Verlet: 'verlet' })
	.name('integrator').onChange(() => state.restart());
let resolutionControl = gui.add(state, 'resolution', [0]).name('resolution (N)');		// its choices from the scene (select)
gui.add(state, 'stretch').name('stretch colours (V)').listen();
gui.add(state, 'pause').name('Pause (Space)');
gui.add(state, 'restart').name('Restart (R)');
const note = document.createElement('div');
note.className = 'note';
gui.$children.appendChild(note);

function select(id) {
	const entry = PAPER_SCENES[id];
	paper = entry.make(state.integrator, state.resolution);
	integratorControl.show(!!entry.integrators);
	// the scene's choices: '21 x 21' (particles a side) or '10 layers', the last the slowest
	if (paper.resolutions.length) {
		const choices = {};
		paper.resolutions.forEach((r, k) => {
			const label = paper.resolutionUnit ? `${r} ${paper.resolutionUnit}` : `${r} x ${r}`;
			choices[k === paper.resolutions.length - 1 && paper.resolutionUnit !== 's' ? `${label} (slow)` : label] = r;		// (seconds: a slower twist, not a slower frame)
		});
		state.resolution = paper.resolution;
		resolutionControl = resolutionControl.options(choices).name(paper.resolutionUnit === 's' ? 'duration (N)' : paper.resolutionUnit ? `${paper.resolutionUnit} (N)` : 'resolution (N)').onChange(() => state.restart());
	}
	resolutionControl.show(paper.resolutions.length > 0);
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
	if (paper.panelColumns) {		// from the camera of the panel under the mouse
		const x = event.clientX - r.left, y = event.clientY - r.top;
		panelRects().forEach((p, k) => {
			if (x < p.x || x > p.x + p.w || y < p.y || y > p.y + p.h) return;
			aimPanel(k, p);
			pointer.set(((x - p.x) / p.w) * 2 - 1, -((y - p.y) / p.h) * 2 + 1);
			raycaster.setFromCamera(pointer, panelCamera);
		});
	}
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
	else if (event.code === 'KeyN' && paper.resolutions.length) {		// the next resolution the scene offers
		const r = paper.resolutions;
		state.resolution = r[(r.indexOf(paper.resolution) + 1) % r.length];
		resolutionControl.updateDisplay();
		state.restart();
	}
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
	if (paper.panelColumns) renderPanels();
	else renderer.render(scene, camera);
});

// for testing: the scene, and select(id)
window.openclothPaperScenes = { get paper() { return paper; }, select, state };
