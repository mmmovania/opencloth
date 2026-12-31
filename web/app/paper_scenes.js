// Last modified: 31 December 2026
// paper_scenes.js: the scenes after the methods' papers' figures (#97), as the
// core's opencloth/paper_scenes.h: each the comparison the paper makes, side
// by side, on core.js's solvers. One paper at a time; so far:
//   esic   Goldenthal et al. 2007, figure 1: three 1 m square patches, each
//          pinned at two corners 1 m apart, relax under gravity at 10 %, 1 %
//          and 0.1 % permissible strain (fast projection with strainLimit)
//   provot-sheets  Provot 1995, figures 2 and 4: three sheets of 17 x 17
//          particles hanging by two adjacent corners, elastic, 10 % on the
//          structural springs, 10 % on the structural and shear springs
//   provot-flags   Provot 1995, figure 6: an elastic and a semi-rigid (5 %)
//          flag in gusty wind
//   xpbd   Macklin et al. 2016, figure 6: a hanging cloth with 20, 40, 80 and
//          160 iterations a step, PBD above, XPBD below, on the same springs;
//          status() gives how far each hangs below its corners
//   baraff-table     Baraff and Witkin 1998, figure 1: a cloth of 51 x 51
//          particles falls onto a round table, one implicit Euler step a frame
//   baraff-cylinder  their figure 2: a sheet held by two fixed particles
//          swings down onto a cylinder with a rounded edge, which catches it
//          (both drawn as the figures: backdrop, solids, fabric)
//   imex   Desbrun, Schroeder and Barr 1999, figure 7: four cloths hanging
//          by one corner, from soft to stiff springs, one IMEX step a frame,
//          drawn as the figure (panelWireframe)
//   sbd    Mueller et al. 2014, figure 3: three cloths on an irregular
//          Delaunay mesh held by their top corners, the bottom left corner
//          pulled out by a handle, with x-stretch, y-stretch and shear
//          stiffness (high, high, high), (high, high, low), (low, high, high)
//   pd-iterations  Bouaziz et al. 2014, figure 4: a hanging cloth with 4, 20,
//          40 and 80 iterations a step, PBD above (stiffer with more), PD below
//   pd-meshes      their figure 5: a sheet held by two sides sagging into a U
//          on four irregular Delaunay meshes, alike
// The Provot scenes take an integrator: 'explicit' (as the paper),
// 'semi-implicit' or 'verlet'.
// A scene has its pieces of cloth, a label and texture coordinates (uvs: u, v
// per particle, v = 0 at the top) for each, a camera, colorScale (the
// stretch drawn in full red), step(dt) for one step of 1/60 s, status(), and
// grab(piece, index, target) / release() for the mouse (as PaperScene::Grab:
// the particle made grabMassScale times heavier and set moving towards the
// target at up to maxGrabSpeed).
import {
	FastProjectionSolver, makeGrid, pin, makeSprings, makeVecArray, computeForces, velocitiesOf, integrateExplicitEuler,
	integrateSemiImplicitEuler, integrateVerlet, verletVelocities, limitStrain, computeWindForces, defaultWind, Gusts,
	PbdSolver, XpbdSolver, ImplicitEuler, Imex, SbdSolver, makeDelaunaySheet, PdSolver, uniqueTriangleEdges,
	VbdSolver, appendCloth, countIntersections, MeshlessCloth, MeshlessFem, makeTetBlock, semiImplicitStableStep,
} from './core.js';
import { SelfCollision, OgcContactEnergy, OGC_EDGE_SLACK, capsuleContact } from './collision.js';
import { IpcSolver } from './ipc.js';

// a level square sheet held by two corners (opencloth::MakeHangingSheet)
export function makeHangingSheet(corner, size, quads, gsm) {
	const cloth = makeGrid({ nx: quads, ny: quads, sizeU: size, sizeV: size, origin: corner, axisU: [1, 0, 0], axisV: [0, 0, 1], gsm });
	pin(cloth, 0);
	pin(cloth, quads);
	return cloth;
}

// an upright curtain hanging by its two top corners (opencloth::MakeHangingCurtain)
export function makeHangingCurtain(corner, size, quads, gsm) {
	const cloth = makeGrid({ nx: quads, ny: quads, sizeU: size, sizeV: size, origin: corner, axisU: [1, 0, 0], axisV: [0, -1, 0], gsm });
	pin(cloth, 0);
	pin(cloth, quads);
	return cloth;
}

// an upright flag held along its pole (opencloth::MakeFlag)
export function makeFlag(top, width, height, nu, nv, gsm) {
	const cloth = makeGrid({ nx: nu, ny: nv, sizeU: width, sizeV: height, origin: top, axisU: [1, 0, 0], axisV: [0, -1, 0], gsm });
	for (let j = 0; j <= nv; j++) pin(cloth, j * (nu + 1));
	return cloth;
}

// ESIC's figure 1 patch (opencloth::MakeEsicPatch): a 1 m square of quads x
// quads, upright, hanging from the two corners of its top edge, 'gap' m
// apart, about 'top'; every structural edge starts at about l (1 + strain),
// the top row bowed out of the plane to span the gap
export function makeEsicPatch(top, quads, gsm, strain, gap) {
	const n = quads + 1;
	const cloth = makeGrid({ nx: quads, ny: quads, sizeU: 1, sizeV: 1, origin: [top[0] - 0.5, top[1], top[2]], axisU: [1, 0, 0], axisV: [0, -1, 0], gsm });
	const arc = 1 + strain;
	const length = (a) => {
		let s = 0, px = 0, pz = 0;
		for (let k = 1; k <= 400; k++) {
			const t = k / 400, x = t * gap, z = a * Math.sin(Math.PI * t);
			s += Math.hypot(x - px, z - pz);
			px = x; pz = z;
		}
		return s;
	};
	let lo = 0, hi = 1;
	for (let it = 0; it < 50; it++) {
		const mid = (lo + hi) / 2;
		if (length(mid) < arc) lo = mid; else hi = mid;
	}
	const samples = 2000, px = new Float64Array(samples + 1), pz = new Float64Array(samples + 1), cum = new Float64Array(samples + 1);
	for (let k = 0; k <= samples; k++) {
		const t = k / samples;
		px[k] = t * gap;
		pz[k] = lo * Math.sin(Math.PI * t);
		if (k) cum[k] = cum[k - 1] + Math.hypot(px[k] - px[k - 1], pz[k] - pz[k - 1]);
	}
	const p = cloth.particles;
	for (let i = 0; i < n; i++) {
		const target = (i / quads) * cum[samples];
		let k = 0;
		while (k < samples && cum[k] < target) k++;		// the first sample at or past it (lower_bound)
		for (let j = 0; j < n; j++) {
			const q = j * n + i;
			p.x[q] = top[0] - gap / 2 + px[k];
			p.y[q] = top[1] - (j / quads) * arc;
			p.z[q] = top[2] + pz[k];
		}
	}
	pin(cloth, 0);
	pin(cloth, quads);
	return cloth;
}

// (len - rest) / rest of edge e, 0 when shorter
export function edgeStretch(cloth, e) {
	const p = cloth.particles, a = cloth.edges[2 * e], b = cloth.edges[2 * e + 1];
	return Math.max(0, Math.hypot(p.x[a] - p.x[b], p.y[a] - p.y[b], p.z[a] - p.z[b]) / cloth.edgeRest[e] - 1);
}

// the largest stretch of the structural edges, leaving out edges between two pinned particles
export function maxStructuralStretch(cloth) {
	const w = cloth.particles.invMass;
	let m = 0;
	for (let e = 0; e < cloth.edgeKind.length; e++) {
		if (cloth.edgeKind[e] !== 0) continue;
		if (w[cloth.edges[2 * e]] === 0 && w[cloth.edges[2 * e + 1]] === 0) continue;
		m = Math.max(m, edgeStretch(cloth, e));
	}
	return m;
}

// per particle, the largest stretch of its structural edges (for colours)
export function particleStretch(cloth, out) {
	out.fill(0);
	for (let e = 0; e < cloth.edgeKind.length; e++) {
		if (cloth.edgeKind[e] !== 0) continue;
		const s = edgeStretch(cloth, e), a = cloth.edges[2 * e], b = cloth.edges[2 * e + 1];
		if (s > out[a]) out[a] = s;
		if (s > out[b]) out[b] = s;
	}
	return out;
}

class PaperScene {
	constructor() {
		this.pieces = []; this.labels = []; this.uvs = [];
		this.lines = [];		// two points each, to draw with the scene (the flags' poles)
		this.rods = [];			// { a, b, radius }: cylinders to draw (XPBD's figure's bars)
		// how the figure draws its pieces (PaperScene::cloth_color, warp_and_weft)
		this.clothColor = [0.82, 0.82, 0.85];
		this.pieceColors = [];		// a colour per piece in place of clothColor (PaperScene::piece_colors)
		// per panel, where its camera looks (from panelTarget) and its label, when
		// the scene gives them (PaperScene::panel_centres, panel_labels)
		this.panelCentres = [];
		this.panelLabels = [];
		// the particles along a side the scene offers, and the one it has (PaperScene::resolutions);
		// with resolutionUnit, the number is of that ('layers')
		this.resolutions = [];
		this.resolution = 0;
		this.resolutionUnit = '';
		this.backdropFloor = false;		// the backdrop with a floor of grey squares (OGC's figure 10)
		this.warpAndWeft = true;
		// panelColumns > 0: each piece in a panel of its own, as XPBD's figure 6
		// (PaperScene::panel_columns, panel_aspect, panel_target)
		this.panelColumns = 0;
		this.panelWireframe = false;		// as Desbrun et al.'s figure 7: white, framed, the springs as black lines
		this.panelLook = 'spotlight';		// or 'sky' (PD's figure 4) or 'studio' (its figure 5): PaperScene::panel_look
		this.panelAspect = 1.1;
		this.panelTarget = [0, -0.5, 0];
		this.lookAt = [0, 2, 0]; this.distance = 7; this.yaw = 0; this.pitch = 10;
		this.colorScale = 0.1;
		// solids to draw and collide with: { base, radius, height, rounding,
		// color }, upright cylinders with rounded edges (PaperScene::solids);
		// backdrop: one picture in backdropColor from the camera, no floor or
		// labels; fabric: 'esic', 'tiles' or 'speckle' (PaperScene::fabric)
		this.solids = [];
		this.backdrop = false;
		this.backdropColor = [0.11, 0.12, 0.27];
		this.lineColor = [0.55, 0.55, 0.58];		// the lines' (PaperScene::line_color)
		this.fabric = 'esic';
		this.time = 0;
		this.maxGrabSpeed = 1.5;		// m/s
		this.grabbed = null;			// { piece, index, target, invMass }
		this.grabMassScale = 1000;		// the grabbed particle this much heavier
	}
	grab(piece, index, target) {
		const g = this.grabbed;
		if (!g || g.piece !== piece || g.index !== index) {
			this.release();
			const cloth = this.pieces[piece], p = cloth?.particles;
			if (!p || index < 0 || index >= p.n) return;
			this.grabbed = { piece, index, target, invMass: p.invMass[index] };
			if (p.invMass[index] > 0) p.invMass[index] /= this.grabMassScale;		// heavy, not pinned: it gives way where the cloth cannot reach
		}
		this.grabbed.target = target;
	}
	release() {
		const g = this.grabbed;
		if (g) this.pieces[g.piece].particles.invMass[g.index] = g.invMass;
		this.grabbed = null;
	}
	// sets the grabbed particle of piece k moving towards the target for a
	// step of h (a pinned particle is moved there)
	moveGrabbed(k, h) {
		const g = this.grabbed;
		if (!g || g.piece !== k) return;
		const p = this.pieces[k].particles, i = g.index;
		const dx = g.target[0] - p.x[i], dy = g.target[1] - p.y[i], dz = g.target[2] - p.z[i];
		const len = Math.hypot(dx, dy, dz), most = this.maxGrabSpeed * h, s = len > most ? most / len : 1;
		if (p.invMass[i] > 0) { p.vx[i] = s * dx / h; p.vy[i] = s * dy / h; p.vz[i] = s * dz / h; }
		else { p.x[i] += s * dx; p.y[i] += s * dy; p.z[i] += s * dz; }
	}
	status() {
		return this.pieces.map((c, k) => `${this.labels[k]}: ${(maxStructuralStretch(c) * 100).toFixed(1)} %`).join(', ');
	}
}

// ESIC figure 1, set up as the OpenCloth fast projection page: 17 x 17
// particles, 0.25 kg, shear and bending springs of 800 and 150 1/s^2 per unit
// mass, explicit, two steps of 1/120 s a frame; every edge held at l (1 + e)
class EsicPatches extends PaperScene {
	constructor() {
		super();
		const strain = [0.1, 0.01, 0.001], names = ['10 %', '1 %', '0.1 %'], quads = 16, m = 0.25 / ((quads + 1) * (quads + 1));
		const k = { ksStruct: 500, kdStruct: -1, ksShear: 800 * m, kdShear: -4 * m, ksBend: 150 * m, kdBend: -4 * m };
		this.solvers = strain.map((e, c) => {
			const cloth = makeEsicPatch([1.35 * (c - 1), 2.2, 0], quads, 250, e, 1);
			this.pieces.push(cloth);
			this.labels.push(names[c]);
			const uv = new Float32Array(2 * (quads + 1) * (quads + 1));
			for (let j = 0; j <= quads; j++)
				for (let i = 0; i <= quads; i++) { uv[2 * (j * (quads + 1) + i)] = i / quads; uv[2 * (j * (quads + 1) + i) + 1] = j / quads; }
			this.uvs.push(uv);
			const s = new FastProjectionSolver();
			s.addCloth(cloth, k);
			s.implicit = false;
			s.damping = -0.15;
			s.strainLimit = e;
			s.maxIterations = 30;		// the near-taut top rows (case Q3) converge slowly: 8 left the 1 % patch jittering
			return s;
		});
		this.lookAt = [0, 1.5, 0]; this.distance = 4.5;
		this.colorScale = 0.1;
	}
	step(dt) {
		this.solvers.forEach((s, c) => {
			for (let i = 0; i < 2; i++) {
				this.moveGrabbed(c, dt / 2);
				s.step(this.pieces[c].particles, dt / 2);
			}
		});
		this.time += dt;
	}
}

// ---------------------------------------------------------------- Provot
// as paper_scenes.cpp's ProvotScene: soft springs (4 N/m), 20 substeps a
// frame, air drag 0.5 per kg, the limited springs' ends moved back after
// each substep (limitStrain; Verlet: without the velocities)
const PROVOT_STIFFNESS = { ksStruct: 4, ksShear: 4, ksBend: 2, kdStruct: -0.05, kdShear: -0.05, kdBend: -0.05 };
function subset(cloth, springs, shear) {
	const keep = [];
	for (let e = 0; e < cloth.edgeKind.length; e++) if (shear || cloth.edgeKind[e] === 0) keep.push(e);
	const m = keep.length, s = { count: m, a: new Int32Array(m), b: new Int32Array(m), rest: new Float32Array(m), ks: new Float32Array(m), kd: new Float32Array(m) };
	keep.forEach((e, k) => { s.a[k] = springs.a[e]; s.b[k] = springs.b[e]; s.rest[k] = springs.rest[e]; s.ks[k] = springs.ks[e]; s.kd[k] = springs.kd[e]; });
	return s;
}
class ProvotScene extends PaperScene {
	constructor(integrator) {
		super();
		this.integrator = integrator;
		this.data = [];
		this.substeps = 20;
		this.forces = { gravity: [0, -9.81, 0], damping: -0.5, external: null };
	}
	add(cloth, label, maxStretch, shear) {
		const n = cloth.particles.n, springs = makeSprings(cloth, PROVOT_STIFFNESS), xLast = makeVecArray(n);
		xLast.x.set(cloth.particles.x); xLast.y.set(cloth.particles.y); xLast.z.set(cloth.particles.z);
		this.data.push({ springs, limited: subset(cloth, springs, shear), maxStretch, f: makeVecArray(n), v: makeVecArray(n), xLast, wind: null });
		this.pieces.push(cloth);
		this.labels.push(label);
	}
	substep(k, h, wind, air) {
		const d = this.data[k], cloth = this.pieces[k], p = cloth.particles, verlet = this.integrator === 'verlet';
		this.moveGrabbed(k, h);
		if (verlet && this.grabbed && this.grabbed.piece === k) {		// Verlet's velocity is in x - x_last
			const i = this.grabbed.index;
			d.xLast.x[i] = p.x[i] - h * p.vx[i]; d.xLast.y[i] = p.y[i] - h * p.vy[i]; d.xLast.z[i] = p.z[i] - h * p.vz[i];
		}
		if (verlet) verletVelocities(p, d.xLast, h, d.v);
		const v = verlet ? d.v : velocitiesOf(p);
		this.forces.external = wind ? (d.wind = computeWindForces(cloth.triangles, p, verlet ? d.v : null, air, wind, d.wind)) : null;
		computeForces(p, v, d.springs, this.forces, { index: -1 }, d.f);
		if (this.integrator === 'semi-implicit') integrateSemiImplicitEuler(p, d.f, h);
		else if (verlet) integrateVerlet(p, d.xLast, d.f, h);
		else integrateExplicitEuler(p, d.f, h);
		if (d.maxStretch > 0) limitStrain(p, d.limited, h, 1 + d.maxStretch, !verlet);
	}
}
class ProvotSheets extends ProvotScene {
	constructor(integrator) {
		super(integrator);
		['elastic', '10 % structural', '10 % structural and shear'].forEach((name, k) =>
			this.add(makeHangingSheet([-2.25 + 1.75 * k, 2.6, 0], 1, 16, 200), name, k ? 0.1 : 0, k === 2));
		this.lookAt = [0, 1.8, 0]; this.distance = 5.5;
		this.colorScale = 1.0;
	}
	step(dt) {
		const h = dt / this.substeps;
		for (let k = 0; k < this.pieces.length; k++) for (let s = 0; s < this.substeps; s++) this.substep(k, h, null, null);
		this.time += dt;
	}
}
class ProvotFlags extends ProvotScene {
	constructor(integrator) {
		super(integrator);
		['elastic', '5 % structural and shear'].forEach((name, k) =>
			this.add(makeFlag([-2.0 + 2.5 * k, 3.0, 0], 1.5, 1.0, 24, 16, 200), name, k ? 0.05 : 0, true));
		for (let k = 0; k < 2; k++) { const x = -2.0 + 2.5 * k; this.lines.push([x, 3.1, 0], [x, 0, 0]); }
		const a = (20 * Math.PI) / 180;
		this.wind = Object.assign(defaultWind(), { velocity: [10 * Math.cos(a), 0, 10 * Math.sin(a)], gustStrength: 1.5 });
		this.gusts = new Gusts();
		this.lookAt = [0, 2.4, 0]; this.distance = 6; this.yaw = -20;		// facing the flags as the wind holds them
		this.colorScale = 0.5;
	}
	step(dt) {
		const air = this.gusts.advance(this.wind, dt), h = dt / this.substeps;		// the gusts move on once a step
		for (let k = 0; k < this.pieces.length; k++) for (let s = 0; s < this.substeps; s++) this.substep(k, h, this.wind, air);
		this.time += dt;
	}
}

// ---------------------------------------------------------------- XPBD figure 6
// as paper_scenes.cpp's XpbdIterations: one step a frame, 21 x 21 particles
// (or 32 or 64) hanging by their top corners from rods, PBD's constraints
// closing a fixed fraction of their error per iteration whatever the count
// (0.05 at 21, 0.12 at 32, 0.5 at 64: its rows sag alike), XPBD's the
// springs' compliance; soft springs (30 N/m, bending 3 N/m); each cloth in a panel of
// its own, teal, on a checkered floor under a spotlight
const XPBD_HOLD = 1.9, XPBD_SPACING = 4;
class XpbdIterations extends PaperScene {
	// resolution: 21 (the default), 32 or 64 particles a side
	constructor(asked = 21) {
		super();
		const choices = [21, 32, 64], stiffness = [0.05, 0.12, 0.5], found = choices.indexOf(Number(asked)), pick = found >= 0 ? found : 0;
		this.resolutions = choices;
		this.resolution = choices[pick];
		const k = { ksStruct: 30, ksShear: 30, ksBend: 3, kdStruct: -0.015, kdShear: -0.015, kdBend: -0.015 }, iterations = [20, 40, 80, 160];
		this.solvers = [];
		for (let row = 0; row < 2; row++)
			iterations.forEach((n, c) => {
				const x = (4 * row + c - 3.5) * XPBD_SPACING - 0.5;
				const cloth = makeHangingCurtain([x, XPBD_HOLD, 0], 1, this.resolution - 1, 200), springs = makeSprings(cloth, k), p = cloth.particles;
				for (let i = 0; i < p.n; i++)		// 2 mm out of the plane, for the folds to start from
					if (p.invMass[i] > 0) p.z[i] += 0.002 * Math.sin(12.9898 * i) * Math.cos(4.1414 * i);
				let s;
				if (row) { s = new XpbdSolver(); s.iterations = n; s.init(springs); }
				else {
					s = new PbdSolver(); s.iterations = n; s.initSprings(cloth, springs, 1 / 60);
					for (const d of s.distance) d.kPrime = stiffness[pick];		// classic PBD: a fixed stiffness per iteration
				}
				this.solvers.push(s);
				this.pieces.push(cloth);
				this.labels.push(`${row ? 'XPBD' : 'PBD'} ${n}`);
				const r = 0.02;
				this.rods.push({ a: [x - 0.1, XPBD_HOLD + r, 0], b: [x + 1.1, XPBD_HOLD + r, 0], radius: r });
			});
		this.clothColor = [0.24, 0.70, 0.55];		// the figure's teal
		this.warpAndWeft = false;
		this.panelColumns = 4;
		this.panelAspect = 1.1;
		this.panelTarget = [0, -0.62, 0];
		this.distance = 2.4; this.pitch = 12;
		this.colorScale = 0.2;
	}
	step(dt) {
		this.solvers.forEach((s, k) => {
			const p = this.pieces[k].particles;
			this.moveGrabbed(k, dt);
			s.predict(p, dt);
			if (k < 4) s.project(p, { index: -1 }, 0); else s.project(p, { index: -1 }, 0, dt);
			s.finish(p, dt);
		});
		this.time += dt;
	}
	// how far each cloth hangs below its held corners
	sag(k) {
		const y = this.pieces[k].particles.y;
		let low = y[0];
		for (let i = 0; i < y.length; i++) low = Math.min(low, y[i]);
		return XPBD_HOLD - low;
	}
	status() { return this.pieces.map((c, k) => `${this.labels[k]}: ${this.sag(k).toFixed(2)} m`).join(', '); }
}

// ---------------------------------------------------------------- Baraff and Witkin
// how far (x, y, z) is outside the rounded cylinder c (negative inside), and
// the outward normal there (paper_scenes.cpp's SolidDistance)
export function solidDistance(c, x, y, z) {
	const half = c.height / 2, dx = x - c.base[0], dy = y - (c.base[1] + half), dz = z - c.base[2];
	const radial = Math.hypot(dx, dz);
	const out = radial > 1e-9 ? [dx / radial, 0, dz / radial] : [1, 0, 0], up = dy >= 0 ? 1 : -1;
	const qx = radial - (c.radius - c.rounding), qy = Math.abs(dy) - (half - c.rounding);
	if (qx > 0 && qy > 0) {		// at the rounded edge
		const len = Math.hypot(qx, qy);
		return { d: len - c.rounding, n: [out[0] * qx / len, up * qy / len, out[2] * qx / len] };
	}
	return { d: Math.max(qx, qy) - c.rounding, n: qx > qy ? out : [0, up, 0] };
}
// as paper_scenes.cpp's BaraffScene: 51 x 51 particles, 150 g/m^2, springs
// of 500 N/m (bending 20), one implicit Euler step a frame, then three
// rounds of the strain limit (10 %) and the push out of the solids and floor
class BaraffScene extends PaperScene {
	constructor(cylinder) {
		super();
		const quads = 50;
		let cloth;
		if (cylinder) {
			cloth = makeHangingSheet([-0.7, 1.3, -0.55], 1.4, quads, 150);
			this.solids.push({ base: [0.5, 0, -0.15], radius: 0.42, height: 0.3, rounding: 0.04, color: [0.80, 0.80, 0.82] });
			this.fabric = 'speckle';
			this.lookAt = [0.05, 0.6, 0.1]; this.distance = 3.2; this.yaw = -28; this.pitch = 12;
		} else {
			cloth = makeGrid({ quads, size: 1.4, origin: [-0.7, 1.0, -0.7], gsm: 150 });
			this.solids.push({ base: [0, 0, 0], radius: 0.4, height: 0.5, rounding: 0.06, color: [0.45, 0.18, 0.12] });
			this.fabric = 'tiles';
			this.lookAt = [0, 0.62, 0]; this.distance = 2.5; this.yaw = 38; this.pitch = 32;
		}
		const uv = new Float32Array(2 * (quads + 1) * (quads + 1));
		for (let j = 0; j <= quads; j++)
			for (let i = 0; i <= quads; i++) { uv[2 * (j * (quads + 1) + i)] = i / quads; uv[2 * (j * (quads + 1) + i) + 1] = j / quads; }
		this.uvs.push(uv);
		this.springs = makeSprings(cloth, { ksStruct: 500, ksShear: 500, ksBend: 20, kdStruct: -0.5, kdShear: -0.5, kdBend: -0.5 });
		this.f = makeVecArray(cloth.particles.n);
		this.solver = new ImplicitEuler();
		this.solver.maxIterations = 60;		// as the C++: with 200 the cloth on the table's edge stretched more
		this.forces = { gravity: [0, -9.81, 0], damping: -0.2, external: null };		// a little air drag
		this.pieces.push(cloth);
		this.labels.push(cylinder ? 'sheet' : 'table cloth');
		this.backdrop = true;
		this.warpAndWeft = false;
		this.colorScale = 0.1;
	}
	step(dt) {
		const p = this.pieces[0].particles, mouse = { index: -1 };
		this.moveGrabbed(0, dt);
		computeForces(p, velocitiesOf(p), this.springs, this.forces, mouse, this.f);
		this.solver.step(p, this.springs, this.f, mouse, dt);
		for (let round = 0; round < 3; round++) {		// the contacts outside the solve: three rounds, as the C++
			limitStrain(p, this.springs, dt, 1.1);
			this.collide(p);
		}
		this.time += dt;
	}
	// out of the solids and the floor to 15 mm, the velocity into them
	// removed, the sliding slowed (BaraffScene::Collide)
	collide(p) {
		const margin = 0.015, friction = 0.85;		// cloth on wood: it hardly slides
		for (let i = 0; i < p.n; i++) {
			if (!(p.invMass[i] > 0)) continue;
			let x = p.x[i], y = p.y[i], z = p.z[i], vx = p.vx[i], vy = p.vy[i], vz = p.vz[i];
			for (const c of this.solids) {
				const { d, n } = solidDistance(c, x, y, z);
				if (d >= margin) continue;
				x += n[0] * (margin - d); y += n[1] * (margin - d); z += n[2] * (margin - d);
				const vn = vx * n[0] + vy * n[1] + vz * n[2], keep = Math.max(vn, 0);		// the sliding slowed, the velocity into it removed
				vx = (vx - n[0] * vn) * (1 - friction) + n[0] * keep;
				vy = (vy - n[1] * vn) * (1 - friction) + n[1] * keep;
				vz = (vz - n[2] * vn) * (1 - friction) + n[2] * keep;
			}
			if (y < margin) { y = margin; vx *= 1 - friction; vy = Math.max(vy, 0); vz *= 1 - friction; }
			p.x[i] = x; p.y[i] = y; p.z[i] = z; p.vx[i] = vx; p.vy[i] = vy; p.vz[i] = vz;
		}
	}
}

// ---------------------------------------------------------------- IMEX figure 7
// as paper_scenes.cpp's ImexPostures: four 1 m square cloths of 11 x 11
// particles, upright diamonds held by the top corner, a few millimetres out
// of their plane, springs of 10, 30, 100 and 1,000 N/m (bending a tenth);
// one IMEX step of 1/60 s a frame, the corrector about the held corner
// (rotationAboutHeld: about the centre of mass the stiff cloths blew up),
// then four rounds of the strain limit (10 %)
const IMEX_HOLD = 1.8, IMEX_SPACING = 3;
class ImexPostures extends PaperScene {
	constructor() {
		super();
		const s = Math.SQRT1_2;
		this.data = [10, 30, 100, 1000].map((ks, k) => {
			const x = (k - 1.5) * IMEX_SPACING;
			const cloth = makeGrid({ nx: 10, ny: 10, sizeU: 1, sizeV: 1, origin: [x, IMEX_HOLD, 0], axisU: [s, -s, 0], axisV: [-s, -s, 0], gsm: 200 });
			pin(cloth, 0);
			const springs = makeSprings(cloth, { ksStruct: ks, ksShear: ks, ksBend: ks / 10, kdStruct: -0.02, kdShear: -0.02, kdBend: -0.02 });
			const p = cloth.particles;
			for (let i = 1; i < p.n; i++) p.z[i] += 0.004 * Math.sin(12.9898 * i + k) * Math.cos(4.1414 * i + 2 * k);
			const imex = new Imex();
			imex.init(p, springs, 1 / 60);
			this.pieces.push(cloth);
			this.labels.push(`ks ${ks}`);
			return { springs, imex, f: makeVecArray(p.n) };
		});
		this.forces = { gravity: [0, -9.81, 0], damping: -0.1, external: null };
		this.warpAndWeft = false;
		this.panelWireframe = true;
		this.panelColumns = 2;
		this.panelAspect = 0.8;
		this.panelTarget = [0, -0.72, 0];
		this.distance = 2.3; this.yaw = 0; this.pitch = 0;
		this.colorScale = 0.1;
	}
	step(dt) {
		this.data.forEach((d, k) => {
			const p = this.pieces[k].particles;
			this.moveGrabbed(k, dt);
			computeForces(p, velocitiesOf(p), d.springs, this.forces, { index: -1 }, d.f);
			d.imex.step(p, d.f, dt);
			for (let round = 0; round < 4; round++) limitStrain(p, d.springs, dt, 1.1);
		});
		this.time += dt;
	}
}

// ---------------------------------------------------------------- SBD figure 3
// a flat cloth's mean strain from its rest shape (opencloth::MeanSheetStrain):
// the stretch along x and y (1 unstretched) and the shear (|cos| between them)
export function meanSheetStrain(rest, now) {
	const q = rest.particles, p = now.particles, T = rest.triangles, n = T.length / 3, m = { stretchX: 0, stretchY: 0, shear: 0 };
	for (let t = 0; t < n; t++) {
		const a = T[3 * t], b = T[3 * t + 1], c = T[3 * t + 2];
		const q1x = q.x[b] - q.x[a], q1y = q.y[b] - q.y[a], q2x = q.x[c] - q.x[a], q2y = q.y[c] - q.y[a], det = q1x * q2y - q2x * q1y;
		if (!(Math.abs(det) > 1e-12)) continue;
		const e1 = [p.x[b] - p.x[a], p.y[b] - p.y[a], p.z[b] - p.z[a]], e2 = [p.x[c] - p.x[a], p.y[c] - p.y[a], p.z[c] - p.z[a]];
		const fx = e1.map((v, k) => v * (q2y / det) + e2[k] * (-q1y / det)), fy = e1.map((v, k) => v * (-q2x / det) + e2[k] * (q1x / det));
		const lx = Math.hypot(...fx), ly = Math.hypot(...fy);
		m.stretchX += lx; m.stretchY += ly;
		if (lx > 0 && ly > 0) m.shear += Math.abs(fx[0] * fy[0] + fx[1] * fy[1] + fx[2] * fy[2]) / (lx * ly);
	}
	if (n) { m.stretchX /= n; m.stretchY /= n; m.shear /= n; }
	return m;
}
// as paper_scenes.cpp's SbdStrains: three 1 m cloths on the same Delaunay
// mesh, upright one above the other, held by the top corners; the bottom
// left corner's particles within 7 cm moved over the first second to a
// handle out to the left and up; stiffness per substep high 1, low 0.05;
// 8 substeps of SBD a frame, 5 iterations each
const SBD_TOP = 4.2, SBD_ROW = 1.25, SBD_LOW = 0.05, SBD_PULL = [-0.3, 0.4, 0.1], SBD_SUBSTEPS = 8;
class SbdStrains extends PaperScene {
	constructor() {
		super();
		const k = [[1, 1, 1], [1, 1, SBD_LOW], [SBD_LOW, 1, 1]];
		this.data = ['high, high, high', 'high, high, low', 'low, high, high'].map((name, row) => {
			const cloth = makeDelaunaySheet({ origin: [-0.5, SBD_TOP - SBD_ROW * row, 0], axisU: [1, 0, 0], axisV: [0, -1, 0] });
			pin(cloth, 0); pin(cloth, 1);
			const q = cloth.particles, handle = [], rest = [];
			for (let i = 0; i < q.n; i++)
				if (Math.hypot(q.x[i] - q.x[3], q.y[i] - q.y[3], q.z[i] - q.z[3]) < 0.07) { pin(cloth, i); handle.push(i); rest.push([q.x[i], q.y[i], q.z[i]]); }
			const restCloth = { particles: { x: Float32Array.from(q.x), y: Float32Array.from(q.y), z: Float32Array.from(q.z) }, triangles: cloth.triangles };
			const solver = new SbdSolver();
			solver.iterations = 5;
			solver.init(cloth, { stretchU: k[row][0], stretchV: k[row][1], stretchW: 1, shearUV: k[row][2], shearUW: 1, shearVW: 1, area: 0, bend: 0.1 }, [1, 0, 0]);
			this.pieces.push(cloth);
			this.labels.push(name);
			this.lines.push([q.x[3], q.y[3], q.z[3]], [q.x[3], q.y[3], q.z[3]]);
			return { solver, handle, rest, restCloth };
		});
		this.clothColor = [0.92, 0.04, 0.02];		// the figure's red
		this.lineColor = [0.9, 0.25, 0.25];
		this.warpAndWeft = true;		// every edge of the mesh
		this.backdrop = true;
		this.backdropColor = [1, 1, 1];
		this.lookAt = [-0.2, SBD_TOP - SBD_ROW - 0.4, 0]; this.distance = 4.6; this.yaw = -8; this.pitch = 4;
		this.colorScale = 0.3;
	}
	step(dt) {
		const h = dt / SBD_SUBSTEPS;
		for (let s = 0; s < SBD_SUBSTEPS; s++) {
			const t = Math.min(this.time + h * (s + 1), 1), ease = t * t * (3 - 2 * t);
			this.data.forEach((d, row) => {
				const p = this.pieces[row].particles;
				d.handle.forEach((i, j) => { p.x[i] = d.rest[j][0] + SBD_PULL[0] * ease; p.y[i] = d.rest[j][1] + SBD_PULL[1] * ease; p.z[i] = d.rest[j][2] + SBD_PULL[2] * ease; });
				const c = [p.x[3], p.y[3], p.z[3]];
				this.lines[2 * row] = c;
				this.lines[2 * row + 1] = [c[0] - 0.17, c[1] - 0.06, c[2]];
				this.moveGrabbed(row, h);
				d.solver.predict(p, h);
				d.solver.project(p, { index: -1 }, -10);
				d.solver.finish(p, h);
			});
		}
		this.time += dt;
	}
	status() {
		return this.data.map((d, k) => {
			const m = meanSheetStrain(d.restCloth, this.pieces[k]);
			return `${this.labels[k]}: x ${(100 * (m.stretchX - 1)).toFixed(1)} %, shear ${m.shear.toFixed(2)}`;
		}).join('; ');
	}
}

// ---------------------------------------------------------------- PD figures 4 and 5
// how far a piece hangs below the middle height of its held particles
function sagBelowHeld(cloth) {
	const p = cloth.particles;
	let held = 0, low = p.y[0];
	for (const i of cloth.pinned) held += p.y[i];
	if (cloth.pinned.length) held /= cloth.pinned.length;
	for (let i = 0; i < p.n; i++) low = Math.min(low, p.y[i]);
	return held - low;
}
// as paper_scenes.cpp's PdIterations: eight cloths of 41 x 41 particles held
// by their top corners 0.85 m apart, the triangles' edges PBD's constraints
// (k' 1) above and PD's springs (1,000 N/m) below, 4, 20, 40, 80 iterations
const PD_HOLD = 2.6, PD_SPACING = 3;
class PdIterations extends PaperScene {
	constructor() {
		super();
		const iterations = [4, 20, 40, 80];
		this.solvers = [];
		for (let row = 0; row < 2; row++)
			iterations.forEach((n, c) => {
				const x = (4 * row + c - 3.5) * PD_SPACING - 0.5;
				const cloth = makeHangingCurtain([x, PD_HOLD, 0], 1, 40, 200), p = cloth.particles;
				for (const i of cloth.pinned) p.x[i] += p.x[i] < x + 0.5 ? 0.075 : -0.075;
				cloth.edges = uniqueTriangleEdges(cloth.triangles);
				cloth.edgeKind = new Uint8Array(cloth.edges.length / 2);
				cloth.edgeRest = new Float32Array(cloth.edges.length / 2);
				for (let e = 0; e < cloth.edgeRest.length; e++) {
					const a = cloth.edges[2 * e], b = cloth.edges[2 * e + 1];
					cloth.edgeRest[e] = Math.hypot(p.x[a] - p.x[b], p.y[a] - p.y[b], p.z[a] - p.z[b]);
				}
				cloth.bending = new Uint32Array(0); cloth.bendingRest = new Float32Array(0);
				for (let i = 0; i < p.n; i++) if (p.invMass[i] > 0) p.z[i] += 0.002 * Math.sin(12.9898 * i) * Math.cos(4.1414 * i);
				let s;
				if (row === 0) {
					s = new PbdSolver(); s.iterations = n; s.init(cloth, 1, 0);
					for (const d of s.distance) d.kPrime = 1;
				} else {
					s = new PdSolver(); s.iterations = n;
					s.addSprings(makeSprings(cloth, { ksStruct: 1000, ksShear: 1000, ksBend: 0, kdStruct: 0, kdShear: 0, kdBend: 0 }));
				}
				this.solvers.push(s);
				this.pieces.push(cloth);
				this.labels.push(`${row ? 'PD' : 'PBD'} ${n}`);
			});
		this.clothColor = [0.62, 0.65, 0.64];
		this.warpAndWeft = false;
		this.panelLook = 'sky';
		this.panelColumns = 4;
		this.panelAspect = 1.0;
		this.panelTarget = [0, -0.95, 0];
		this.distance = 3.6; this.yaw = 0; this.pitch = 6;
		this.colorScale = 0.2;
	}
	step(dt) {
		this.solvers.forEach((s, k) => {
			const p = this.pieces[k].particles;
			this.moveGrabbed(k, dt);
			if (k < 4) { s.predict(p, dt); s.project(p, { index: -1 }, 0); s.finish(p, dt); }
			else { s.predict(p, dt); s.solve(p); s.finish(p, dt); }
		});
		this.time += dt;
	}
	sag(k) { return sagBelowHeld(this.pieces[k]); }
	status() { return this.pieces.map((c, k) => `${this.labels[k]}: ${this.sag(k).toFixed(2)} m`).join(', '); }
}
// as paper_scenes.cpp's PdMeshes: four 1 m sheets on Delaunay meshes (4 cm,
// 5.5 cm, 7.5 cm; 3.3 cm sides round 20 cm inside), held along x = +-0.5,
// which move in to +-0.3 over the first second; PD's triangles (mu 300 N/m)
const PD_SHEET_HEIGHT = 1.0, PD_SHEET_SPACING = 3;
class PdMeshes extends PaperScene {
	constructor() {
		super();
		const spacing = [1 / 25, 1 / 18, 1 / 13, 1 / 5], sides = [0, 0, 0, 1 / 30];
		this.data = spacing.map((sp, k) => {
			const x0 = (k - 1.5) * PD_SHEET_SPACING, origin = [x0 - 0.5, PD_SHEET_HEIGHT, -0.5];
			const cloth = makeDelaunaySheet({ spacing: sp, boundarySpacing: sides[k], seed: k + 1, origin, axisU: [1, 0, 0], axisV: [0, 0, 1] });
			const p = cloth.particles, held = [], side = [], restX = [];
			for (let i = 0; i < p.n; i++) {
				const u = p.x[i] - origin[0];
				if (u < 1e-6 || u > 1 - 1e-6) { pin(cloth, i); held.push(i); side.push(u < 0.5 ? -1 : 1); restX.push(p.x[i]); }
			}
			const solver = new PdSolver();
			solver.iterations = 10;
			solver.addTriangles(cloth, 300);
			this.pieces.push(cloth);
			this.labels.push(`${p.n} points`);
			return { solver, held, side, restX };
		});
		this.clothColor = [0.86, 0.87, 0.88];
		this.warpAndWeft = true;
		this.panelLook = 'studio';
		this.panelColumns = 2;
		this.panelAspect = 1.3;
		this.panelTarget = [0, -0.3, 0];
		this.distance = 2.4; this.yaw = -18; this.pitch = 28;
		this.colorScale = 0.2;
	}
	step(dt) {
		const t = Math.min(this.time + dt, 1), ease = t * t * (3 - 2 * t);
		this.data.forEach((d, k) => {
			const p = this.pieces[k].particles;
			d.held.forEach((i, j) => { p.x[i] = d.restX[j] - d.side[j] * 0.2 * ease; });
			this.moveGrabbed(k, dt);
			d.solver.predict(p, dt);
			d.solver.solve(p);
			d.solver.finish(p, dt);
		});
		this.time += dt;
	}
	sag(k) { return sagBelowHeld(this.pieces[k]); }
	status() { return this.pieces.map((c, k) => `${this.labels[k]}: ${this.sag(k).toFixed(2)} m`).join(', '); }
}

// VBD's figure 2 with two ribbons for its beams (opencloth's VbdRibbons): both
// ribbons one cloth (their contacts the cloth's with itself), copied into the
// two pieces after each step
const RIBBON = { length: 1, width: 0.15, cross: (10 * Math.PI) / 180, turns: 3, twistTime: 6, squeeze: 0.1, thickness: 0.004, height: 1.2 };
class VbdRibbons extends PaperScene {
	constructor() {
		super();
		const along = 40, across = 6, R = RIBBON;
		this.held = []; this.heldStart = []; this.sizes = [];
		for (let k = 0; k < 2; k++) {
			// level, the pink (k 0) 1 cm above, turned +10 degrees about the vertical, the blue below, -10
			const a = (k === 0 ? 1 : -1) * R.cross, c = Math.cos(a), sn = Math.sin(a), y = R.height + (k === 0 ? 1 : -1) * 0.01;
			const u0 = -R.length / 2, v0 = -R.width / 2;
			const ribbon = makeGrid({ nx: along, ny: across, sizeU: R.length, sizeV: R.width, axisU: [c, 0, -sn], axisV: [-sn, 0, -c],
				origin: [u0 * c - v0 * sn, y, -u0 * sn - v0 * c], gsm: 200 });
			for (let j = 0; j <= across; j++) for (const i of [0, along]) pin(ribbon, j * (along + 1) + i);
			this.sizes.push(ribbon.particles.n);
			this.pieces.push(ribbon);
			this.labels.push(k === 0 ? 'pink' : 'blue');
		}
		const whole = appendCloth(this.pieces[0], this.pieces[1]), p = whole.particles;
		this.whole = whole;
		for (let k = 0; k < 2; k++)
			for (let j = 0; j <= across; j++)
				for (const i of [0, along]) {
					const q = k * this.sizes[0] + j * (along + 1) + i;
					this.held.push(q);
					this.heldStart.push([p.x[q], p.y[q], p.z[q]]);
				}
		// stiff along and across, softer in shear and much softer in bending, so that the twist buckles them into a coil
		this.vbd = new VbdSolver();
		this.vbd.addSprings(makeSprings(whole, { ksStruct: 500, kdStruct: -1, ksShear: 50, kdShear: -0.1, ksBend: 12, kdBend: -0.02 }));
		this.vbd.build(whole.particles.n);
		this.vbd.iterations = 6;
		this.vbd.gravity = [0, 0, 0];		// as the paper's: none
		this.self = new SelfCollision();
		this.self.init(whole);
		this.self.thickness = R.thickness;
		this.self.ogc = true;
		this.energy = new OgcContactEnergy();
		this.energy.radius = R.thickness;
		this.energy.stiffness = 1e4;
		this.energy.friction = 0.5;
		this.crossings = 0; this.frames = 0;
		this.pieceColors = [[0.86, 0.40, 0.74], [0.36, 0.68, 0.80]];		// the figure's pink and blue
		this.warpAndWeft = false;
		this.backdrop = true;
		this.backdropColor = [1, 1, 1];
		this.lookAt = [0, R.height, 0]; this.distance = 1.15; this.yaw = 0; this.pitch = 60;		// from above and in front, as the figure
		this.colorScale = 0.1;
	}
	// 0 to 1 over the twist's time, smoothly started and stopped
	ease(t) { const u = Math.min(Math.max(t / RIBBON.twistTime, 0), 1); return u * u * (3 - 2 * u); }
	// clamp particle k at time t: turned about the x axis through the middle,
	// the left end by +half the turns, the right by -half, and moved in
	heldAt(k, t) {
		const [x, y, z] = this.heldStart[k], side = x < 0 ? 1 : -1, e = this.ease(t), angle = side * Math.PI * RIBBON.turns * e;
		const wy = y - RIBBON.height, wz = z, c = Math.cos(angle), s = Math.sin(angle);
		return [x + side * RIBBON.squeeze * e, RIBBON.height + c * wy - s * wz, c * wz + s * wy];
	}
	turns() { return RIBBON.turns * this.ease(this.time); }
	step(dt) {
		const p = this.whole.particles, substeps = 5, h = dt / substeps, gamma = 0.45, maxSpeed = 1, R = RIBBON;
		for (let s = 0; s < substeps; s++) {
			const start = { x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z) };
			this.vbd.predict(p, h);
			const q = this.vbd.positions;
			this.held.forEach((i, k) => { const x = this.heldAt(k, this.time + (s + 1) * h); q.x[i] = x[0]; q.y[i] = x[1]; q.z[i] = x[2]; });
			// OGC's contacts among the pairs that may touch on the way, and each particle's bound
			this.self.ogcEdgeSlack = OGC_EDGE_SLACK * R.thickness;
			this.self.gather(start, q, R.thickness);
			this.self.ogcEdgeSlack = 0;
			this.energy.frictionEpsilon = 0.01 * h;
			this.energy.build(this.self.mesh, this.self.ogcTopology, this.self.gathered);
			const bounds = this.self.bounds(start, R.thickness + (maxSpeed * h) / gamma, gamma);
			this.vbd.selfContacts = this.energy;
			this.vbd.solve(p, { index: -1 }, h);
			for (let i = 0; i < p.n; i++) {
				if (!(p.invMass[i] > 0)) continue;
				const ex = q.x[i] - start.x[i], ey = q.y[i] - start.y[i], ez = q.z[i] - start.z[i], l = Math.sqrt(ex * ex + ey * ey + ez * ez);
				if (l > bounds[i] && l > 0) { const f = bounds[i] / l; q.x[i] = start.x[i] + ex * f; q.y[i] = start.y[i] + ey * f; q.z[i] = start.z[i] + ez * f; }
			}
			this.vbd.finish(p, h);
		}
		this.time += dt;
		let at = 0;
		this.pieces.forEach((piece, k) => {
			const r = piece.particles;
			for (let i = 0; i < this.sizes[k]; i++, at++) { r.x[i] = p.x[at]; r.y[i] = p.y[at]; r.z[i] = p.z[at]; }
		});
		if (++this.frames % 10 === 1) this.crossings = countIntersections(this.whole, p);
	}
	status() { return `${this.turns().toFixed(2)} turns of twist, ${this.crossings} crossings`; }
	grab() {}		// the clamps move the ribbons, not the mouse
}

// AVBD's figure 5 (opencloth's AvbdFlag): three flags, each held at its top
// and bottom left corners to two points on a pole (drawn, not simulated):
// VBD with 20 iterations (the attachments very stiff springs), AVBD with 5
// and 20 (hard equality constraints), each in 10 substeps a frame
const FLAG = { u: 50, v: 30, top: 3, width: 1.5, height: 0.9, gap: 0.04, pole: 3.1, spacing: 17, attachment: 1e8 };		// spacing: the panels' floors (16 m) apart
class AvbdFlag extends PaperScene {
	constructor() {
		super();
		const names = ['VBD, 20 iterations', 'AVBD, 5 iterations', 'AVBD, 20 iterations'], iterations = [20, 5, 20], F = FLAG;
		this.sims = [];
		for (let k = 0; k < 3; k++) {
			const x0 = (k - 1) * F.spacing;
			const flag = makeFlag([x0 + F.gap, F.top, 0], F.width, F.height, F.u - 1, F.v - 1, 200);
			for (const i of flag.pinned) flag.particles.invMass[i] = 1 / flag.particles.mass[i];
			flag.pinned = [];
			const fp = flag.particles, n0 = fp.n, n = n0 + 2, p = { n };
			for (const key of ['x', 'y', 'z', 'vx', 'vy', 'vz', 'mass', 'invMass']) { p[key] = new Float32Array(n); p[key].set(fp[key]); }
			p.x[n0] = x0; p.y[n0] = F.top; p.x[n0 + 1] = x0; p.y[n0 + 1] = F.top - F.height;		// the attachment points, fixed
			const solver = new VbdSolver(), augmented = k > 0;
			solver.addSprings(makeSprings(flag, { ksStruct: 5000, kdStruct: -0.05, ksShear: 5000, kdShear: -0.05, ksBend: 20, kdBend: -0.05 }));
			const corners = [0, (F.v - 1) * F.u], attachments = [];
			corners.forEach((c, j) => {
				const rest = Math.hypot(p.x[c] - p.x[n0 + j], p.y[c] - p.y[n0 + j], p.z[c] - p.z[n0 + j]);
				attachments.push(solver.springs.length);
				solver.springs.push({ a: c, b: n0 + j, rest, ks: F.attachment, beta: 0, hard: augmented, equality: augmented, k: 0, lambda: 0, c0: 0 });
			});
			solver.augmented = augmented;
			solver.avbd.kStart = 100;		// as opencloth's: the penalties start at 100 m / h^2
			solver.iterations = iterations[k];
			solver.build(n);
			this.sims.push({ p, solver, attachments, substeps: 10, windF: null, most: 0 });
			const uv = new Float32Array(2 * F.u * F.v);
			for (let j = 0; j < F.v; j++) for (let i = 0; i < F.u; i++) { uv[2 * (j * F.u + i)] = i / (F.u - 1); uv[2 * (j * F.u + i) + 1] = j / (F.v - 1); }
			this.uvs.push(uv);
			this.pieces.push(flag);
			this.labels.push(names[k]);
			this.panelCentres.push([x0, 0, 0]);
			this.rods.push({ a: [x0, 0, 0], b: [x0, F.pole, 0], radius: 0.025, panel: k });
		}
		this.wind = Object.assign(defaultWind(), { velocity: [4, 0, -1], gustStrength: 1.5 });
		this.gusts = new Gusts();
		this.fabric = 'emblem';
		this.warpAndWeft = false;
		this.panelLook = 'flag';
		this.panelColumns = 3;
		this.panelAspect = 0.9;
		this.panelTarget = [0.75, 2.2, 0];
		this.distance = 3.6; this.yaw = -25; this.pitch = 8;
		this.colorScale = 0.2;
		this.updateLabels();
	}
	step(dt) {
		const air = this.gusts.advance(this.wind, dt);
		this.sims.forEach((sim, k) => {
			sim.windF = computeWindForces(this.pieces[k].triangles, sim.p, null, air, this.wind, sim.windF);
			const h = dt / sim.substeps;
			for (let s = 0; s < sim.substeps; s++) {
				sim.solver.predict(sim.p, h, sim.windF);
				sim.solver.solve(sim.p, { index: -1 }, h);
				sim.solver.finish(sim.p, h);
			}
			const r = this.pieces[k].particles;
			for (let i = 0; i < r.n; i++) { r.x[i] = sim.p.x[i]; r.y[i] = sim.p.y[i]; r.z[i] = sim.p.z[i]; }
		});
		this.time += dt;
		this.updateLabels();
	}
	// the attachments' largest gap from their rest length (m)
	attachmentGap(k) {
		const sim = this.sims[k], p = sim.p;
		let most = 0;
		for (const a of sim.attachments) {
			const s = sim.solver.springs[a];
			most = Math.max(most, Math.abs(Math.hypot(p.x[s.a] - p.x[s.b], p.y[s.a] - p.y[s.b], p.z[s.a] - p.z[s.b]) - s.rest));
		}
		return most;
	}
	updateLabels() {
		const names = ['VBD, 20 iter.', 'AVBD, 5 iter.', 'AVBD, 20 iter.'];
		this.panelLabels = this.sims.map((sim, k) => {
			sim.most = Math.max(sim.most, this.attachmentGap(k));
			return `${names[k]}: ${(1000 * this.attachmentGap(k)).toFixed(2)} mm`;
		});
	}
	status() {
		return this.sims.map((sim, k) => `${this.labels[k]}: attachments ${(1000 * this.attachmentGap(k)).toFixed(2)} mm (most ${(1000 * sim.most).toFixed(2)}), ` +
			`stretch ${(100 * maxStructuralStretch(this.pieces[k])).toFixed(1)} %`).join(', ');
	}
	grab() {}		// the wind moves the flags, not the mouse
}

// The meshless cloth paper's twisted sleeve (opencloth's MeshlessSleeve): 40 x
// 24 particles round and along (MeshlessCloth with wrapColumns), drawn as a
// grid of one more column (the first again) for the tartan's texture
// coordinates, and again turned 90 degrees about the vertical for the second
// panel, down the axis
const SLEEVE = { around: 40, along: 24, radius: 0.2, height: 1.2, turn: Math.PI, time: 4, spacing: 4 };
class MeshlessSleeve extends PaperScene {
	constructor() {
		super();
		const S = SLEEVE, n = S.around * S.along, spacing = (2 * Math.PI * S.radius) / S.around, length = spacing * (S.along - 1);
		const mass = (0.2 * 2 * Math.PI * S.radius * length) / n;		// 200 g/m^2
		const p = { n };
		for (const k of ['x', 'y', 'z', 'vx', 'vy', 'vz', 'mass', 'invMass']) p[k] = new Float32Array(n);
		this.held = []; this.heldStart = [];
		for (let j = 0; j < S.along; j++)
			for (let i = 0; i < S.around; i++) {
				const k = j * S.around + i, a = (2 * Math.PI * i) / S.around;
				p.x[k] = j * spacing - length / 2; p.y[k] = S.height + S.radius * Math.cos(a); p.z[k] = S.radius * Math.sin(a);
				p.mass[k] = mass; p.invMass[k] = 1 / mass;
				if (j === 0 || j === S.along - 1) { p.invMass[k] = 0; this.held.push(k); this.heldStart.push([p.x[k], p.y[k], p.z[k]]); }
			}
		this.p = p;
		this.solver = new MeshlessCloth();
		Object.assign(this.solver, { wrapColumns: true, young: 2000, thickness: 0.002, massDamping: 1 });
		this.solver.init(p, S.around, S.along, spacing);
		const uv = new Float32Array(2 * (S.around + 1) * S.along);
		for (let j = 0; j < S.along; j++)
			for (let i = 0; i <= S.around; i++) { uv[2 * (j * (S.around + 1) + i)] = (2 * i) / S.around; uv[2 * (j * (S.around + 1) + i) + 1] = (3 * j) / (S.along - 1); }
		['side', 'end on'].forEach((name, k) => {
			this.pieces.push(makeGrid({ nx: S.around, ny: S.along - 1, sizeU: 1, sizeV: 1 }));
			this.uvs.push(uv);
			this.labels.push(name);
			this.panelCentres.push([k * S.spacing, 0, 0]);
		});
		this.draw();
		this.fabric = 'tartan';
		this.warpAndWeft = false;
		this.panelLook = 'studio';
		this.panelColumns = 2;
		this.panelAspect = 1.2;
		this.panelTarget = [0, S.height, 0];
		this.distance = 1.9; this.yaw = 0; this.pitch = 12;
		this.colorScale = 0.2;
	}
	twist() { const u = Math.min(this.time / SLEEVE.time, 1); return (SLEEVE.turn * u * u * (3 - 2 * u) * 180) / Math.PI; }
	step(dt) {
		const S = SLEEVE, p = this.p, u = Math.min((this.time + dt) / S.time, 1), e = u * u * (3 - 2 * u);
		this.held.forEach((k, m) => {		// the rims at the step's end: turned about x, the left +half, the right -half
			const [x, y0, z] = this.heldStart[m], angle = (x < 0 ? 1 : -1) * 0.5 * S.turn * e, c = Math.cos(angle), s = Math.sin(angle), y = y0 - S.height;
			p.x[k] = x; p.y[k] = S.height + c * y - s * z; p.z[k] = c * z + s * y;
		});
		this.solver.step(p, [0, -9.81, 0], { index: -1 }, dt);
		this.time += dt;
		this.draw();
	}
	waist() {
		const S = SLEEVE, p = this.p;
		let least = Infinity;
		for (let j = 0; j < S.along; j++) {
			let cx = 0, cy = 0, cz = 0, r = 0;
			for (let i = 0; i < S.around; i++) { const k = j * S.around + i; cx += p.x[k]; cy += p.y[k]; cz += p.z[k]; }
			cx /= S.around; cy /= S.around; cz /= S.around;
			for (let i = 0; i < S.around; i++) { const k = j * S.around + i; r += Math.hypot(p.x[k] - cx, p.y[k] - cy, p.z[k] - cz); }
			least = Math.min(least, r / S.around);
		}
		return least / S.radius;
	}
	draw() {
		const S = SLEEVE, p = this.p;
		this.pieces.forEach((piece, k) => {
			const d = piece.particles;
			for (let j = 0; j < S.along; j++)
				for (let i = 0; i <= S.around; i++) {
					const from = j * S.around + (i % S.around), to = j * (S.around + 1) + i;
					if (k === 0) { d.x[to] = p.x[from]; d.y[to] = p.y[from]; d.z[to] = p.z[from]; }
					else { d.x[to] = S.spacing - p.z[from]; d.y[to] = p.y[from]; d.z[to] = p.x[from]; }		// turned: the axis towards the camera
				}
		});
		this.panelLabels = this.labels.map((name) => `${name}: ${this.twist().toFixed(0)} degrees`);
	}
	status() { return `rims turned ${this.twist().toFixed(0)} degrees, waist ${(100 * this.waist()).toFixed(0)} % of the radius`; }
	grab() {}		// the rims move the sleeve, not the mouse
}

// OGC's figure 10 (opencloth's OgcLayers): 10 layers of 17 x 17 particles (or
// 20, or 50 of 11 x 11) dropped onto a cylinder lying on the floor, sliding
// off to it; one cloth in the solver, copied into a piece a layer
const LAYERS = { cylinder: 0.3, thickness: 0.004, gap: 0.012, choices: [10, 20, 50], sides: [17, 17, 11],
	colours: [[0.80, 0.10, 0.80], [0.35, 0.50, 0.85], [0.40, 0.85, 0.70], [0.80, 0.20, 0.10], [0.90, 0.70, 0.10], [0.40, 0.85, 0.15], [0.45, 0.20, 0.85]] };
class OgcLayers extends PaperScene {
	constructor(asked = 10) {
		super();
		const L = LAYERS, found = L.choices.indexOf(Number(asked)), pick = found >= 0 ? found : 0, side = L.sides[pick];
		this.resolutions = L.choices; this.resolution = L.choices[pick]; this.resolutionUnit = 'layers';
		let seed = 10;
		const jitter = () => { seed ^= seed << 13; seed >>>= 0; seed ^= seed >>> 17; seed ^= seed << 5; seed >>>= 0; return (seed % 1000) / 1000 - 0.5; };
		this.sizes = [];
		for (let k = 0; k < this.resolution; k++) {
			const layer = makeGrid({ nx: side - 1, ny: side - 1, sizeU: 1, sizeV: 1, axisU: [1, 0, 0], axisV: [0, 0, 1],
				origin: [-0.05 + 0.02 * jitter(), 2 * L.cylinder + 0.04 + k * L.gap, -0.5 + 0.02 * jitter()], gsm: 200 });
			this.sizes.push(layer.particles.n);
			this.pieces.push(layer);
			this.labels.push('layer');
			this.pieceColors.push(L.colours[k % 7]);
		}
		this.whole = this.pieces.slice(1).reduce((w, c) => appendCloth(w, c), this.pieces[0]);		// (10 layers or more)
		this.vbd = new VbdSolver();
		this.vbd.addSprings(makeSprings(this.whole, { ksStruct: 500, kdStruct: -1, ksShear: 50, kdShear: -0.1, ksBend: 12, kdBend: -0.02 }));
		this.vbd.build(this.whole.particles.n);
		this.vbd.iterations = 4;
		this.self = new SelfCollision();
		this.self.init(this.whole);
		this.self.thickness = L.thickness;
		this.self.ogc = true;
		this.energy = new OgcContactEnergy();
		this.energy.radius = L.thickness;
		this.energy.stiffness = 1e4;
		this.energy.friction = 0.3;
		this.cylinder = { a: [0, L.cylinder, -0.8], b: [0, L.cylinder, 0.8], radius: L.cylinder + L.thickness };
		this.solids.push({ base: [0, L.cylinder, -0.8], radius: L.cylinder, height: 1.6, rounding: 0.01, color: [0.93, 0.91, 0.62], lying: true });
		this.crossings = 0; this.frames = 0;
		this.warpAndWeft = false;
		this.backdrop = true;
		this.backdropFloor = true;
		this.backdropColor = [0.92, 0.92, 0.93];
		this.lookAt = [0.3, 0.35, 0]; this.distance = 3.2; this.yaw = 35; this.pitch = 22;
		this.colorScale = 0.1;
	}
	step(dt) {
		const L = LAYERS, p = this.whole.particles, substeps = 5, h = dt / substeps, gamma = 0.45, maxSpeed = 1.5;
		for (let s = 0; s < substeps; s++) {
			const start = { x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z) };
			this.vbd.predict(p, h);
			const y = this.vbd.y;		// where inertia puts them
			this.vbd.contacts = [];
			for (let i = 0; i < p.n; i++) {		// the cylinder and the floor at y, with friction
				const x = [y.x[i], y.y[i], y.z[i]], c = capsuleContact(this.cylinder, i, x, 0.1);
				if (c) this.vbd.contacts.push({ i, n: c.n, target: c.target, friction: 0.1, stop: false, velocity: [0, 0, 0] });
				if (x[1] < L.thickness) this.vbd.contacts.push({ i, n: [0, 1, 0], target: [x[0], L.thickness, x[2]], friction: 0.5, stop: false, velocity: [0, 0, 0] });
			}
			const q = this.vbd.positions;
			this.self.ogcEdgeSlack = OGC_EDGE_SLACK * L.thickness;
			this.self.gather(start, q, L.thickness);
			this.self.ogcEdgeSlack = 0;
			this.energy.frictionEpsilon = 0.01 * h;
			this.energy.build(this.self.mesh, this.self.ogcTopology, this.self.gathered);
			const bounds = this.self.bounds(start, L.thickness + (maxSpeed * h) / gamma, gamma);
			this.vbd.selfContacts = this.energy;
			this.vbd.solve(p, { index: -1 }, h);
			for (let i = 0; i < p.n; i++) {
				if (!(p.invMass[i] > 0)) continue;
				const ex = q.x[i] - start.x[i], ey = q.y[i] - start.y[i], ez = q.z[i] - start.z[i], l = Math.sqrt(ex * ex + ey * ey + ez * ez);
				if (l > bounds[i] && l > 0) { const f = bounds[i] / l; q.x[i] = start.x[i] + ex * f; q.y[i] = start.y[i] + ey * f; q.z[i] = start.z[i] + ez * f; }
			}
			this.vbd.finish(p, h);
		}
		this.time += dt;
		let at = 0;
		this.pieces.forEach((piece, k) => {
			const r = piece.particles;
			for (let i = 0; i < this.sizes[k]; i++, at++) { r.x[i] = p.x[at]; r.y[i] = p.y[at]; r.z[i] = p.z[at]; }
		});
		if (++this.frames % 10 === 1) this.crossings = countIntersections(this.whole, p);
	}
	onTheFloor() { const p = this.whole.particles; let low = 0; for (let i = 0; i < p.n; i++) low += p.y[i] < 0.15 ? 1 : 0; return low / p.n; }
	status() { return `${this.resolution} layers, ${this.crossings} crossings, ${(100 * this.onTheFloor()).toFixed(0)} % on the floor`; }
	grab() {}
}

// IPC's figure 14 (opencloth::IpcTwist): a mat in the air twisted by its
// clamped ends, 8 turns in 16 s (or 40), IpcSolver with its self-contact;
// the first panel keeps the mat from when the clamps reach 2 turns
const TWIST = { width: 1, depth: 0.6, turns: 8, squeeze: 0.3, thickness: 0.002, height: 0.8, spacing: 1.6, frozen: 2, along: 30, across: 18, clampMass: 1000 };
class IpcTwist extends PaperScene {
	constructor(seconds = 16) {
		super();
		const T = TWIST;
		this.resolutions = [16, 40]; this.resolution = Number(seconds) === 40 ? 40 : 16; this.resolutionUnit = 's';
		const grid = () => makeGrid({ nx: T.along, ny: T.across, sizeU: T.width, sizeV: T.depth, axisU: [1, 0, 0], axisV: [0, 0, -1],
			origin: [-T.width / 2, T.height, T.depth / 2], gsm: 200 });
		this.mat = grid();
		this.held = []; this.heldStart = [];
		for (let j = 0; j <= T.across; j++)
			for (const i of [0, T.along]) {
				// the clamps: not pinned but a thousand times heavier, sent each substep
				// towards where they should be, so that the solve moves them with the
				// rest and the barrier keeps the cloth off them
				const q = j * (T.along + 1) + i, r = this.mat.particles;
				r.mass[q] *= T.clampMass; r.invMass[q] /= T.clampMass;
				this.held.push(q);
				this.heldStart.push([r.x[q], r.y[q], r.z[q]]);
			}
		this.ipc = new IpcSolver();
		this.ipc.gravity = [0, 0, 0];		// in the air, as the figure
		this.ipc.thickness = T.thickness;
		this.ipc.dhat = 0.003;
		this.ipc.kappa = 1000;			// as stiff as the springs (the default, from a particle's weight, is far too soft here)
		this.ipc.selfFriction = 0.2;
		this.ipc.tolerance = 1e-2;
		// stiff in stretch, soft in bending, so the twist buckles the mat into coils
		this.ipc.init(this.mat, makeSprings(this.mat, { ksStruct: 500, kdStruct: -1, ksShear: 50, kdShear: -0.1, ksBend: 12, kdBend: -0.02 }));
		['2 turns', '8 turns'].forEach((name, k) => {
			const piece = grid();
			for (let i = 0; i < piece.particles.n; i++) piece.particles.x[i] += k * T.spacing;		// over to its panel
			this.pieces.push(piece);
			this.labels.push(name);
			this.panelCentres.push([k * T.spacing, 0, 0]);
			this.pieceColors.push([0.33, 0.52, 0.85]);		// the figure's flat blue
		});
		this.stats = { newton: 0, minDistance: 0 };
		this.crossings = 0; this.frames = 0;
		this.warpAndWeft = false;
		this.panelLook = 'studio';
		this.panelColumns = 2;
		this.panelAspect = 1.1;
		this.panelTarget = [0, T.height, 0];
		this.distance = 1.4; this.yaw = 0; this.pitch = 20;
		this.colorScale = 0.1;
		this.labelPanels();
	}
	// 0 to 1 over the twist's time, at a steady rate after an eased start
	progress(t) {
		const u = Math.min(Math.max(t / this.resolution, 0), 1), a = 0.1;
		return u < a ? (u * u) / (2 * a * (1 - a / 2)) : (u - a / 2) / (1 - a / 2);
	}
	turns() { return TWIST.turns * this.progress(this.time); }
	// clamp particle k at time t: turned about the x axis through the mat's
	// middle, the left edge by +half the turns, the right by -half, and moved in
	heldAt(k, t) {
		const T = TWIST, x0 = this.heldStart[k], side = x0[0] < 0 ? 1 : -1, e = this.progress(t), angle = side * Math.PI * T.turns * e;
		const wy = x0[1] - T.height, wz = x0[2], c = Math.cos(angle), s = Math.sin(angle);
		return [x0[0] + side * T.squeeze * e, T.height + c * wy - s * wz, c * wz + s * wy];
	}
	step(dt) {
		const p = this.mat.particles, substeps = 2, h = dt / substeps;
		for (let s = 0; s < substeps; s++) {
			const t = this.time + (s + 1) * h;
			this.held.forEach((q, k) => {		// each clamp's velocity to reach its place at the substep's end
				const to = this.heldAt(k, t);
				p.vx[q] = (to[0] - p.x[q]) / h; p.vy[q] = (to[1] - p.y[q]) / h; p.vz[q] = (to[2] - p.z[q]) / h;
			});
			this.stats = this.ipc.step(p, h);
		}
		this.time += dt;
		const copy = (piece, across) => { const r = piece.particles; for (let i = 0; i < p.n; i++) { r.x[i] = p.x[i] + across; r.y[i] = p.y[i]; r.z[i] = p.z[i]; } };
		copy(this.pieces[1], TWIST.spacing);
		if (this.turns() < TWIST.frozen) copy(this.pieces[0], 0);
		if (++this.frames % 10 === 1) this.crossings = countIntersections(this.mat, p);
		this.labelPanels();
	}
	labelPanels() { this.panelLabels = [`${Math.min(this.turns(), TWIST.frozen).toFixed(1)} turns`, `${this.turns().toFixed(1)} turns`]; }
	status() {
		return `${this.turns().toFixed(2)} turns of twist, ${this.crossings} crossings, ${this.stats.newton} Newton iterations, closest ${(1000 * this.stats.minDistance).toFixed(1)} mm`;
	}
	grab() {}
}

// Meshless FEM's figure 6 (opencloth::MeshlessPoisson): two bars of phyxels,
// Poisson's ratio 0 and 0.49, their ends pulled apart to 1.2 times their
// length; the first panel the block at rest
const POISSON = { across: 3, along: 12, neighbours: 20, cell: 0.1, bottom: 0.4, stretch: 1.2, time: 2, spacing: 3 };
class MeshlessPoisson extends PaperScene {
	constructor() {
		super();
		const P = POISSON, half = (P.cell * P.across) / 2;
		const block = () => makeTetBlock({ nx: P.across, ny: P.along, nz: P.across, cell: [P.cell, P.cell, P.cell], origin: [-half, P.bottom, -half] });
		this.index = (i, j, k) => (i * (P.across + 1) + j) * (P.along + 1) + k;		// tetBlockIndex: i along x, j along z, k along y
		this.middle = P.bottom + (P.cell * P.along) / 2;
		this.bodies = []; this.fems = []; this.substeps = [];
		this.held = []; this.heldStart = [];
		[0, 0.49].forEach((ratio, b) => {
			const body = block(), p = body.particles;
			for (let i = 0; i <= P.across; i++)
				for (let j = 0; j <= P.across; j++)
					for (const k of [0, P.along]) {		// the ends, held
						const q = this.index(i, j, k);
						pin(body, q);
						if (b === 0) { this.held.push(q); this.heldStart.push([p.x[q], p.y[q], p.z[q]]); }
					}
			const f = new MeshlessFem();
			f.young = 1e5; f.poisson = ratio;
			f.volumeStiffness = 0;		// Poisson's ratio alone keeps the volume (or not)
			f.damping = 2; f.massDamping = 4;
			f.init(p, 1000, POISSON.neighbours);
			const stable = semiImplicitStableStep(f.rates(p));		// half of it: the bar stiffens as it stretches
			this.substeps.push(Math.max(1, Math.ceil(1 / 60 / (0.5 * stable))));
			this.bodies.push(body); this.fems.push(f);
		});
		['undeformed', 'Poisson 0', 'Poisson 0.49'].forEach((name, k) => {
			const piece = block();
			for (let i = 0; i < piece.particles.n; i++) piece.particles.x[i] += k * P.spacing;
			this.pieces.push(piece);
			this.labels.push(name);
			this.panelCentres.push([k * P.spacing, 0, 0]);
			this.pieceColors.push([0.82, 0.62, 0.42]);
		});
		this.warpAndWeft = false;
		this.panelLook = 'studio';
		this.panelColumns = 3;
		this.panelAspect = 0.6;
		this.panelTarget = [0, this.middle + 0.1, 0];
		this.distance = 3.2; this.yaw = 25; this.pitch = 15;
		this.colorScale = 0.5;
		this.copy();
	}
	ease(t) { const u = Math.min(Math.max(t / POISSON.time, 0), 1); return u * u * (3 - 2 * u); }
	stretch() { return 1 + (POISSON.stretch - 1) * this.ease(this.time); }
	step(dt) {
		this.bodies.forEach((body, b) => {
			const p = body.particles, h = dt / this.substeps[b];
			for (let s = 0; s < this.substeps[b]; s++) {
				const e = this.ease(this.time + (s + 1) * h);
				this.held.forEach((q, k) => {		// the ends moved apart about the middle
					const x0 = this.heldStart[k];
					p.x[q] = x0[0]; p.y[q] = this.middle + (x0[1] - this.middle) * (1 + (POISSON.stretch - 1) * e); p.z[q] = x0[2];
				});
				this.fems[b].step(p, [0, 0, 0], null, h);
			}
		});
		this.time += dt;
		this.copy();
	}
	// bar b's width across its middle over its width at rest
	width(b) {
		const P = POISSON, p = this.bodies[b].particles;
		let lo = Infinity, hi = -Infinity;
		for (let i = 0; i <= P.across; i++)
			for (let j = 0; j <= P.across; j++) { const x = p.x[this.index(i, j, P.along / 2)]; lo = Math.min(lo, x); hi = Math.max(hi, x); }
		return (hi - lo) / (P.cell * P.across);
	}
	// bar b's volume over its volume at rest: the phyxels' mean det J
	volume(b) {
		const states = this.fems[b].phyxelStates(this.bodies[b].particles);
		return states.reduce((sum, s) => sum + s.volumeRatio, 0) / states.length;
	}
	copy() {
		for (let k = 1; k < 3; k++) {
			const from = this.bodies[k - 1].particles, to = this.pieces[k].particles;
			for (let i = 0; i < from.n; i++) { to.x[i] = from.x[i] + k * POISSON.spacing; to.y[i] = from.y[i]; to.z[i] = from.z[i]; }
		}
		this.volumes = [this.volume(0), this.volume(1)];
		this.panelLabels = ['undeformed', `Poisson 0: volume ${(100 * this.volumes[0]).toFixed(0)} %`, `Poisson 0.49: volume ${(100 * this.volumes[1]).toFixed(0)} %`];
	}
	status() {
		return `stretched ${(100 * this.stretch()).toFixed(0)} %; the middle's width: Poisson 0 ${(100 * this.width(0)).toFixed(0)} %, 0.49 ${(100 * this.width(1)).toFixed(0)} %; ` +
			`volume ${(100 * this.volumes[0]).toFixed(0)} %, ${(100 * this.volumes[1]).toFixed(0)} %`;
	}
	grab() {}
}

const PROVOT = 'Provot, Deformation Constraints in a Mass-Spring Model to Describe Rigid Cloth Behavior, Graphics Interface 1995';
const PD = 'Bouaziz, Martin, Liu, Kavan and Pauly, Projective Dynamics: Fusing Constraint Projections for Fast Simulation, SIGGRAPH 2014';
const BARAFF = 'Baraff and Witkin, Large Steps in Cloth Simulation, SIGGRAPH 1998';
export const PAPER_SCENES = {
	esic: { name: 'ESIC figure 1: patches at 10 %, 1 % and 0.1 % strain',
		reference: 'Goldenthal, Harmon, Fattal, Bercovier and Grinspun, Efficient Simulation of Inextensible Cloth, SIGGRAPH 2007',
		make: () => new EsicPatches() },
	'provot-sheets': { name: 'Provot figures 2 and 4: sheets hanging by two corners', reference: PROVOT, integrators: true,
		make: (integrator = 'explicit') => new ProvotSheets(integrator) },
	'provot-flags': { name: 'Provot figure 6: an elastic and a semi-rigid flag', reference: PROVOT, integrators: true,
		make: (integrator = 'explicit') => new ProvotFlags(integrator) },
	xpbd: { name: 'XPBD figure 6: PBD and XPBD at 20, 40, 80 and 160 iterations',
		reference: 'Macklin, Mueller and Chentanez, XPBD: Position-Based Simulation of Compliant Constrained Dynamics, MIG 2016',
		make: (integrator, resolution) => new XpbdIterations(resolution) },
	'baraff-table': { name: 'Baraff and Witkin figure 1: a cloth falling onto a round table', reference: BARAFF,
		make: () => new BaraffScene(false) },
	'baraff-cylinder': { name: 'Baraff and Witkin figure 2: a sheet falling onto a cylinder', reference: BARAFF,
		make: () => new BaraffScene(true) },
	imex: { name: 'IMEX figure 7: hanging postures from soft to stiff springs',
		reference: 'Desbrun, Schroeder and Barr, Interactive Animation of Structured Deformable Objects, Graphics Interface 1999',
		make: () => new ImexPostures() },
	sbd: { name: 'SBD figure 3: x-stretch, y-stretch and shear stiffness varied',
		reference: 'Mueller, Chentanez, Kim and Macklin, Strain Based Dynamics, SCA 2014',
		make: () => new SbdStrains() },
	'pd-iterations': { name: 'PD figure 4: PBD and PD at 4, 20, 40 and 80 iterations', reference: PD,
		make: () => new PdIterations() },
	'pd-meshes': { name: 'PD figure 5: one surface on four meshes', reference: PD,
		make: () => new PdMeshes() },
	'avbd-flag': { name: 'AVBD figure 5: a flag, VBD at 20 iterations, AVBD at 5 and 20',
		reference: 'Giles, Diaz and Yuksel, Augmented Vertex Block Descent, SIGGRAPH 2025',
		make: () => new AvbdFlag() },
	'meshless-sleeve': { name: 'Meshless cloth: a sleeve twisted',
		reference: 'Yuan, Chen and Gagalowicz, Meshless Virtual Cloth, MIRAGE 2009',
		make: () => new MeshlessSleeve() },
	'ogc-layers': { name: 'OGC figure 10: layers dropped onto a cylinder',
		reference: 'Chen, Hsu, Liu, Macklin, Yang and Yuksel, Offset Geometric Contact, SIGGRAPH 2025',
		make: (integrator, resolution) => new OgcLayers(resolution) },
	'ipc-twist': { name: 'IPC figure 14: a mat twisted by its ends',
		reference: 'Li, Ferguson, Schneider, Langlois, Zorin, Panozzo, Jiang and Kaufman, Incremental Potential Contact, SIGGRAPH 2020',
		make: (integrator, resolution) => new IpcTwist(resolution) },
	'meshless-poisson': { name: "Meshless FEM figure 6: the effect of Poisson's ratio",
		reference: 'Mueller, Keiser, Nealen, Pauly, Gross and Alexa, Point Based Animation of Elastic, Plastic and Melting Objects, SCA 2004',
		make: () => new MeshlessPoisson() },
	'vbd-ribbons': { name: 'VBD figure 2: two ribbons twisted together',
		reference: 'Chen, Liu, Yang and Yuksel, Vertex Block Descent, SIGGRAPH 2024',
		make: () => new VbdRibbons() },
};
