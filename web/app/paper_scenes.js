// Last modified: 30 December 2026
// paper_scenes.js: the scenes after the methods' papers' figures (#97), as the
// core's opencloth/paper_scenes.h: each the comparison the paper makes, side
// by side, on core.js's solvers. One paper at a time; so far:
//   esic   Goldenthal et al. 2007, figure 1: three 1 m square patches, each
//          pinned at two corners 1 m apart, relax under gravity at 10 %, 1 %
//          and 0.1 % permissible strain (fast projection with strainLimit)
// A scene has its pieces of cloth, a label and texture coordinates (uvs: u, v
// per particle, v = 0 at the top) for each, a camera, colorScale (the
// stretch drawn in full red), step(dt) for one step of 1/60 s, status(), and
// grab(piece, index, target) / release() for the mouse (as PaperScene::Grab:
// the particle made grabMassScale times heavier and set moving towards the
// target at up to maxGrabSpeed).
import { FastProjectionSolver, makeGrid, pin } from './core.js';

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
		this.lookAt = [0, 2, 0]; this.distance = 7; this.yaw = 0; this.pitch = 10;
		this.colorScale = 0.1;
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

export const PAPER_SCENES = {
	esic: { name: 'ESIC figure 1: patches at 10 %, 1 % and 0.1 % strain',
		reference: 'Goldenthal, Harmon, Fattal, Bercovier and Grinspun, Efficient Simulation of Inextensible Cloth, SIGGRAPH 2007',
		make: () => new EsicPatches() },
};
