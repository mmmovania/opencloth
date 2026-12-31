// Last modified: 31 December 2026
// core.js: a JavaScript port of opencloth_core (core/ in the repository) for
// the OpenCloth web app: the cloth grid, the mass-spring forces, explicit
// Euler / midpoint / RK4, semi-implicit Euler, Verlet, implicit Euler, IMEX,
// corotated FEM, meshless FEM, XPBD, strain based dynamics, vertex block
// descent, projective dynamics, inextensible cloth by fast projection,
// wind, Provot's strain limiting,
// position based dynamics, the ground and ellipsoid colliders, picking along
// the mouse ray and fixed time stepping. No rendering here.
//
// Particles are a structure of arrays, as in the C++ core: p.x, p.y, p.z,
// p.vx, p.vy, p.vz, p.mass and p.invMass are Float32Arrays of p.n values.
// A "vec array" is { x, y, z } of Float32Arrays. Units are SI.

import { profiled, profileMethods } from './profile.js';

// ---------------------------------------------------------------- data

// the length of (x, y, z); Math.hypot is much slower in the inner loops
const len3 = (x, y, z) => Math.sqrt(x * x + y * y + z * z);

export function makeVecArray(n) {
	return { x: new Float32Array(n), y: new Float32Array(n), z: new Float32Array(n) };
}

// The rectangular cloth of the demos (opencloth::MakeGrid): quads x quads,
// size x size metres from origin along x (u) and z (v), lumped masses from the
// fabric weight, structural and shear edges, triangles split along
// alternating diagonals, and bending triples (a, b, middle) two apart. Also
// as opencloth::GridDesc: nx x ny quads, sizeU x sizeV metres along the
// directions axisU and axisV (particle (i, j) is j (nx + 1) + i).
export function makeGrid({ quads = 20, size = 4, origin = [-2, 5, 0], gsm = 200,
	nx = quads, ny = quads, sizeU = size, sizeV = size, axisU = [1, 0, 0], axisV = [0, 0, 1] } = {}) {
	const u = nx + 1, v = ny + 1, n = u * v;
	const idx = (i, j) => j * u + i;
	const p = {
		n,
		x: new Float32Array(n), y: new Float32Array(n), z: new Float32Array(n),
		vx: new Float32Array(n), vy: new Float32Array(n), vz: new Float32Array(n),
		mass: new Float32Array(n), invMass: new Float32Array(n),
	};
	for (let j = 0; j <= ny; j++)
		for (let i = 0; i <= nx; i++) {
			const k = idx(i, j), a = (i / nx) * sizeU, b = (j / ny) * sizeV;
			p.x[k] = origin[0] + a * axisU[0] + b * axisV[0];
			p.y[k] = origin[1] + a * axisU[1] + b * axisV[1];
			p.z[k] = origin[2] + a * axisU[2] + b * axisV[2];
		}
	// every quad gives a quarter of its mass to each corner
	const quadMass = (gsm / 1000) * (sizeU / nx) * (sizeV / ny);
	for (let j = 0; j < ny; j++)
		for (let i = 0; i < nx; i++)
			for (const k of [idx(i, j), idx(i + 1, j), idx(i, j + 1), idx(i + 1, j + 1)]) p.mass[k] += 0.25 * quadMass;
	for (let k = 0; k < n; k++) p.invMass[k] = p.mass[k] > 0 ? 1 / p.mass[k] : 0;

	const edges = [], edgeKind = [];		// 0 structural, 1 shear
	const addEdge = (a, b, kind) => { edges.push(a, b); edgeKind.push(kind); };
	for (let j = 0; j < v; j++) for (let i = 0; i < u - 1; i++) addEdge(idx(i, j), idx(i + 1, j), 0);
	for (let i = 0; i < u; i++) for (let j = 0; j < v - 1; j++) addEdge(idx(i, j), idx(i, j + 1), 0);
	for (let j = 0; j < v - 1; j++)
		for (let i = 0; i < u - 1; i++) {
			addEdge(idx(i, j), idx(i + 1, j + 1), 1);
			addEdge(idx(i, j + 1), idx(i + 1, j), 1);
		}

	const triangles = [];
	for (let j = 0; j < ny; j++)
		for (let i = 0; i < nx; i++) {
			const i0 = idx(i, j), i1 = i0 + 1, i2 = idx(i, j + 1), i3 = i2 + 1;
			if ((i + j) % 2 !== 0) triangles.push(i0, i2, i1, i1, i2, i3);	// split along i1-i2
			else triangles.push(i0, i2, i3, i0, i3, i1);						// split along i0-i3
		}

	const bending = [];
	for (let i = 0; i <= nx; i++) for (let j = 0; j < ny - 1; j++) bending.push(idx(i, j), idx(i, j + 2), idx(i, j + 1));
	for (let i = 0; i < nx - 1; i++) for (let j = 0; j <= ny; j++) bending.push(idx(i, j), idx(i + 2, j), idx(i + 1, j));

	const dist = (a, b) => len3(p.x[a] - p.x[b], p.y[a] - p.y[b], p.z[a] - p.z[b]);
	const edgeRest = edgeKind.map((_, e) => dist(edges[2 * e], edges[2 * e + 1]));
	const bendingRest = [];
	for (let b = 0; b < bending.length; b += 3) bendingRest.push(dist(bending[b], bending[b + 1]));

	return {
		particles: p,
		edges: Uint32Array.from(edges), edgeKind: Uint8Array.from(edgeKind), edgeRest: Float32Array.from(edgeRest),
		triangles: Uint32Array.from(triangles),
		bending: Uint32Array.from(bending), bendingRest: Float32Array.from(bendingRest),
		pinned: [],
	};
}

// a pinned particle has inverse mass 0: forces and constraints leave it alone
export function pin(cloth, i) {
	if (!cloth.pinned.includes(i)) cloth.pinned.push(i);
	cloth.particles.invMass[i] = 0;
}

// the edges' and bending triples' rest lengths from the current positions
// (opencloth::Cloth::ComputeRestLengths)
export function computeRestLengths(cloth) {
	const p = cloth.particles;
	const dist = (a, b) => len3(p.x[a] - p.x[b], p.y[a] - p.y[b], p.z[a] - p.z[b]);
	for (let e = 0; e < cloth.edgeRest.length; e++) cloth.edgeRest[e] = dist(cloth.edges[2 * e], cloth.edges[2 * e + 1]);
	for (let b = 0; b < cloth.bendingRest.length; b++) cloth.bendingRest[b] = dist(cloth.bending[3 * b], cloth.bending[3 * b + 1]);
}

// one cloth of two (opencloth::Cloth::Append): b's particles after a's, its
// indices moved past them; several pieces collide with each other as one
export function appendCloth(a, b) {
	const pa = a.particles, pb = b.particles, off = pa.n;
	const join = (x, y, shift = 0) => { const out = new x.constructor(x.length + y.length); out.set(x); out.set(shift ? y.map((v) => v + shift) : y, x.length); return out; };
	const p = { n: pa.n + pb.n };
	for (const k of ['x', 'y', 'z', 'vx', 'vy', 'vz', 'mass', 'invMass']) p[k] = join(pa[k], pb[k]);
	return {
		particles: p,
		edges: join(a.edges, b.edges, off), edgeKind: join(a.edgeKind, b.edgeKind), edgeRest: join(a.edgeRest, b.edgeRest),
		triangles: join(a.triangles, b.triangles, off),
		bending: join(a.bending, b.bending, off), bendingRest: join(a.bendingRest, b.bendingRest),
		pinned: [...a.pinned, ...b.pinned.map((i) => i + off)],
	};
}

// ---------------------------------------------------------------- mass-spring

// One spring per edge, then one between the ends of each bending triple.
// Stiffness k: { ksStruct, kdStruct, ksShear, kdShear, ksBend, kdBend }
// (kd negative = damping).
export function makeSprings(cloth, k) {
	const ne = cloth.edgeKind.length, nb = cloth.bendingRest.length, m = ne + nb;
	const s = { count: m, a: new Int32Array(m), b: new Int32Array(m), rest: new Float32Array(m), ks: new Float32Array(m), kd: new Float32Array(m) };
	for (let e = 0; e < ne; e++) {
		const shear = cloth.edgeKind[e] === 1;
		s.a[e] = cloth.edges[2 * e]; s.b[e] = cloth.edges[2 * e + 1]; s.rest[e] = cloth.edgeRest[e];
		s.ks[e] = shear ? k.ksShear : k.ksStruct; s.kd[e] = shear ? k.kdShear : k.kdStruct;
	}
	for (let b = 0; b < nb; b++) {
		const i = ne + b;
		s.a[i] = cloth.bending[3 * b]; s.b[i] = cloth.bending[3 * b + 1]; s.rest[i] = cloth.bendingRest[b];
		s.ks[i] = k.ksBend; s.kd[i] = k.kdBend;
	}
	return s;
}

// The springs' largest rates, per kg: power iteration on M^-1 C (damping,
// C from |kd|) and M^-1 K (stiffness, K from ks) along the springs, as
// opencloth::MaxSpringRates. kd is per spring, so as the particles get
// lighter (more quads) the damping rate grows as quads^2: with 48 substeps
// explicit Euler blows up at 37 quads. Returns { damping (1/s), stiffness (1/s^2) }.
// maxSpringRates' fixed start, not orthogonal to the top mode
function fixedStart(n) {
	const v = new Float64Array(3 * n);
	for (let i = 0; i < n; i++) {
		v[3 * i] = ((i * 7919) % 101) / 101 - 0.5;
		v[3 * i + 1] = ((i * 104729) % 97) / 97 - 0.5;
		v[3 * i + 2] = ((i * 1299709) % 89) / 89 - 0.5;
	}
	return v;
}
// 'iterations' power iterations on M^-1 C ('damping') or M^-1 K
// ('stiffness') from v, which ends as the last unit vector; the last norm
function powerIterate(p, springs, which, v, iterations) {
	const n = p.n, w = new Float64Array(3 * n);
	// the springs' unit directions (none for zero length), the same in every iteration
	const dir = new Float64Array(3 * springs.count), hasDir = new Uint8Array(springs.count);
	for (let s = 0; s < springs.count; s++) {
		const a = springs.a[s], b = springs.b[s];
		const dx = p.x[a] - p.x[b], dy = p.y[a] - p.y[b], dz = p.z[a] - p.z[b];
		const l = len3(dx, dy, dz);
		if (l === 0) continue;
		hasDir[s] = 1;
		dir[3 * s] = dx / l; dir[3 * s + 1] = dy / l; dir[3 * s + 2] = dz / l;
	}
	let lambda = 0;
	for (let it = 0; it < iterations; it++) {
		w.fill(0);
		for (let s = 0; s < springs.count; s++) {
			if (!hasDir[s]) continue;
			const dx = dir[3 * s], dy = dir[3 * s + 1], dz = dir[3 * s + 2];
			const a = springs.a[s], b = springs.b[s];
			const c = which === 'damping' ? Math.abs(springs.kd[s]) : springs.ks[s];
			const t = c * (dx * (v[3 * a] - v[3 * b]) + dy * (v[3 * a + 1] - v[3 * b + 1]) + dz * (v[3 * a + 2] - v[3 * b + 2]));
			w[3 * a] += t * dx; w[3 * a + 1] += t * dy; w[3 * a + 2] += t * dz;
			w[3 * b] -= t * dx; w[3 * b + 1] -= t * dy; w[3 * b + 2] -= t * dz;
		}
		let norm = 0;
		for (let i = 0; i < n; i++)
			for (let c = 0; c < 3; c++) { w[3 * i + c] *= p.invMass[i]; norm += w[3 * i + c] ** 2; }
		norm = Math.sqrt(norm);
		if (norm === 0) break;
		lambda = norm;
		for (let i = 0; i < 3 * n; i++) v[i] = w[i] / norm;
	}
	return lambda;
}
export function maxSpringRates(p, springs, iterations = 100) {
	const rates = { damping: 0, stiffness: 0 };
	for (const which of ['damping', 'stiffness']) rates[which] = powerIterate(p, springs, which, fixedStart(p.n), iterations);
	return rates;
}
// An upper bound on those rates however the cloth folds
// (opencloth::SpringRateBound: Gershgorin's circles, each spring's blocks
// |c| d d^T of norm |c|): the largest over the particles i of the sum over
// i's springs to j of |c| (1 / m_i + 1 / sqrt(m_i m_j)). Explicit Euler and
// midpoint take their substeps from it.
export function springRateBound(p, springs) {
	const d = new Float64Array(p.n), k = new Float64Array(p.n);
	for (let s = 0; s < springs.count; s++) {
		const a = springs.a[s], b = springs.b[s], wa = p.invMass[a], wb = p.invMass[b], both = Math.sqrt(wa * wb);
		const kd = Math.abs(springs.kd[s]), ks = Math.abs(springs.ks[s]);
		d[a] += kd * (wa + both); d[b] += kd * (wb + both);
		k[a] += ks * (wa + both); k[b] += ks * (wb + both);
	}
	const rates = { damping: 0, stiffness: 0 };
	for (let i = 0; i < p.n; i++) { rates.damping = Math.max(rates.damping, d[i]); rates.stiffness = Math.max(rates.stiffness, k[i]); }
	return rates;
}

// The springs' largest rates followed as the cloth moves
// (opencloth::SpringRateFollower): when the cloth folds, several springs of a
// particle line up and their rates add along one direction, above what
// maxSpringRates gave at the start. start() is maxSpringRates; tick() once a
// step says when to update(): every 'every' steps, 'iterations' power
// iterations at the current positions from the last top modes plus a tenth
// of the fixed start.
export class SpringRateFollower {
	constructor() { this.every = 4; this.iterations = 10; this.steps = 0; this.modes = null; this.rates = { damping: 0, stiffness: 0 }; }
	start(p, springs) {
		this.steps = 0;
		this.modes = { damping: fixedStart(p.n), stiffness: fixedStart(p.n) };
		for (const which of ['damping', 'stiffness']) this.rates[which] = powerIterate(p, springs, which, this.modes[which], 100);
		return this.rates;
	}
	tick() { return ++this.steps % this.every === 0; }
	update(p, springs) {
		if (!this.modes || this.modes.damping.length !== 3 * p.n) return this.start(p, springs);
		const fixed = fixedStart(p.n);
		let norm = 0;
		for (const x of fixed) norm += x * x;
		const scale = norm > 0 ? 0.1 / Math.sqrt(norm) : 0;
		for (const which of ['damping', 'stiffness']) {
			const v = this.modes[which];
			for (let i = 0; i < v.length; i++) v[i] += scale * fixed[i];
			this.rates[which] = powerIterate(p, springs, which, v, this.iterations);
		}
		return this.rates;
	}
}

// The stiffest mode x'' = -d x' - w^2 x of those rates: lambda^2 + d lambda +
// w^2 = 0, two real roots (overdamped) or a complex pair: [[re, im], [re, im]].
export function stiffestMode(r) {
	const half = r.damping / 2, disc = half * half - r.stiffness;
	if (disc >= 0) return [[-half - Math.sqrt(disc), 0], [-half + Math.sqrt(disc), 0]];
	return [[-half, Math.sqrt(-disc)], [-half, -Math.sqrt(-disc)]];
}

// The largest step explicit Euler is stable at, |1 + h lambda| <= 1:
// 2 / |lambda| for real roots, d / w^2 for a complex pair.
export function explicitStableStep(r) {
	const [[re, im]] = stiffestMode(r);
	if (im === 0) return re < 0 ? 2 / -re : 1e30;
	return r.stiffness > 0 ? r.damping / r.stiffness : 1e30;
}

// The mouse spring (rest length 0, force limited to maxForce) on particle
// mouse.index towards mouse.target; adds the force to f[i].
function addMouseForce(mouse, px, py, pz, vx, vy, vz, f, i) {
	let dx = px - mouse.target[0], dy = py - mouse.target[1], dz = pz - mouse.target[2];
	const len = len3(dx, dy, dz);
	if (len < 1e-6) return;
	dx /= len; dy /= len; dz /= len;
	const stretch = Math.min(len, mouse.maxForce / mouse.ks);
	const s = -mouse.ks * stretch + mouse.kd * (vx * dx + vy * dy + vz * dz);
	f.x[i] += s * dx; f.y[i] += s * dy; f.z[i] += s * dz;
}

// f = gravity (on particles that can move) + air drag + springs + mouse.
// v: the velocities as a vec array (the particles' own: { x: p.vx, ... }).
// forces: { gravity: [x, y, z], damping, external } (damping per kg, negative
// = drag; external: a vec array of more forces in N, e.g. the wind, or null).
// mouse: { index, target: [x, y, z], ks, kd, maxForce } (index -1: none).
export function computeForces(p, v, springs, forces, mouse, f) {
	const g = forces.gravity, d = forces.damping, e = forces.external;
	// the arrays in locals: the loops run a few hundred thousand times a second
	const X = p.x, Y = p.y, Z = p.z, VX = v.x, VY = v.y, VZ = v.z, mass = p.mass, invMass = p.invMass;
	const FX = f.x, FY = f.y, FZ = f.z;
	for (let i = 0; i < p.n; i++) {
		const m = mass[i];
		let fx = 0, fy = 0, fz = 0;
		if (invMass[i] > 0) { fx = g[0] * m; fy = g[1] * m; fz = g[2] * m; }
		if (d !== 0) { fx += d * m * VX[i]; fy += d * m * VY[i]; fz += d * m * VZ[i]; }
		if (e && invMass[i] > 0) { fx += e.x[i]; fy += e.y[i]; fz += e.z[i]; }
		FX[i] = fx; FY[i] = fy; FZ[i] = fz;
	}
	const sa = springs.a, sb = springs.b, ks = springs.ks, kd = springs.kd, rest = springs.rest;
	for (let s = 0; s < springs.count; s++) {
		const a = sa[s], b = sb[s];
		const dx = X[a] - X[b], dy = Y[a] - Y[b], dz = Z[a] - Z[b];
		const dvx = VX[a] - VX[b], dvy = VY[a] - VY[b], dvz = VZ[a] - VZ[b];
		const dist = len3(dx, dy, dz);
		if (dist === 0) continue;
		const left = -ks[s] * (dist - rest[s]);
		const right = kd[s] * ((dvx * dx + dvy * dy + dvz * dz) / dist);
		const k = (left + right) / dist;	// along the unit vector
		const fx = k * dx, fy = k * dy, fz = k * dz;
		if (invMass[a] > 0) { FX[a] += fx; FY[a] += fy; FZ[a] += fz; }
		if (invMass[b] > 0) { FX[b] -= fx; FY[b] -= fy; FZ[b] -= fz; }
	}
	if (mouse.index !== -1) {
		const i = mouse.index;
		addMouseForce(mouse, p.x[i], p.y[i], p.z[i], v.x[i], v.y[i], v.z[i], f, i);
	}
}

export const velocitiesOf = (p) => ({ x: p.vx, y: p.vy, z: p.vz });

// x += dt v_old, v += dt f/m
export function integrateExplicitEuler(p, f, dt) {
	for (let i = 0; i < p.n; i++) {
		const s = dt / p.mass[i];
		p.x[i] += dt * p.vx[i]; p.y[i] += dt * p.vy[i]; p.z[i] += dt * p.vz[i];
		p.vx[i] += f.x[i] * s; p.vy[i] += f.y[i] * s; p.vz[i] += f.z[i] * s;
	}
}

// semi-implicit (symplectic) Euler: v += dt f/m, then x += dt v_new. The same
// steps as position Verlet, written with the velocity (opencloth::IntegrateSemiImplicitEuler).
export function integrateSemiImplicitEuler(p, f, dt) {
	for (let i = 0; i < p.n; i++) {
		const s = dt / p.mass[i];
		p.vx[i] += f.x[i] * s; p.vy[i] += f.y[i] * s; p.vz[i] += f.z[i] * s;
		p.x[i] += dt * p.vx[i]; p.y[i] += dt * p.vy[i]; p.z[i] += dt * p.vz[i];
	}
}

// scratch arrays for midpoint and RK4, reused from substep to substep
const scratch = new Map();
function buffers(name, count, n) {
	let b = scratch.get(name);
	if (!b || b.length !== count || b[0].length !== n) {
		b = Array.from({ length: count }, () => new Float32Array(n));
		scratch.set(name, b);
	}
	return b;
}

// midpoint (RK2): computeForcesFn() refills f for the particles' current state
export function integrateMidpoint(p, f, dt, computeForcesFn) {
	const n = p.n, [x0, y0, z0, vx0, vy0, vz0] = buffers('mid', 6, n);
	x0.set(p.x); y0.set(p.y); z0.set(p.z); vx0.set(p.vx); vy0.set(p.vy); vz0.set(p.vz);
	const half = dt / 2;
	for (let i = 0; i < n; i++) {
		const s = half / p.mass[i];
		p.x[i] = x0[i] + half * vx0[i]; p.y[i] = y0[i] + half * vy0[i]; p.z[i] = z0[i] + half * vz0[i];
		p.vx[i] = vx0[i] + f.x[i] * s; p.vy[i] = vy0[i] + f.y[i] * s; p.vz[i] = vz0[i] + f.z[i] * s;
	}
	computeForcesFn();
	for (let i = 0; i < n; i++) {
		const s = dt / p.mass[i];
		const vx = p.vx[i], vy = p.vy[i], vz = p.vz[i];		// the midpoint velocity
		p.vx[i] = vx0[i] + f.x[i] * s; p.vy[i] = vy0[i] + f.y[i] * s; p.vz[i] = vz0[i] + f.z[i] * s;
		p.x[i] = x0[i] + dt * vx; p.y[i] = y0[i] + dt * vy; p.z[i] = z0[i] + dt * vz;
	}
}

// classic fourth-order Runge-Kutta: k1..k4 for the position (the velocity)
// and the velocity (the acceleration), then their weighted sum
export function integrateRK4(p, f, dt, computeForcesFn) {
	const n = p.n;
	const s0 = buffers('rk4-start', 6, n);				// x, y, z, vx, vy, vz at the start
	const kx = buffers('rk4-kx', 12, n), kv = buffers('rk4-kv', 12, n);	// 4 stages x 3 components
	const P = [p.x, p.y, p.z], V = [p.vx, p.vy, p.vz], F = [f.x, f.y, f.z];
	for (let d = 0; d < 3; d++) { s0[d].set(P[d]); s0[3 + d].set(V[d]); }
	const c = [0.5, 0.5, 1.0];
	for (let s = 0; s < 4; s++) {
		if (s > 0) {
			const h = c[s - 1] * dt;
			for (let d = 0; d < 3; d++) {
				const px = P[d], vx = V[d], x0 = s0[d], v0 = s0[3 + d], kxp = kx[3 * (s - 1) + d], kvp = kv[3 * (s - 1) + d];
				for (let i = 0; i < n; i++) { px[i] = x0[i] + h * kxp[i]; vx[i] = v0[i] + h * kvp[i]; }
			}
			computeForcesFn();
		}
		for (let d = 0; d < 3; d++) {
			const kxs = kx[3 * s + d], kvs = kv[3 * s + d], vd = V[d], fd = F[d];
			for (let i = 0; i < n; i++) { kxs[i] = vd[i]; kvs[i] = fd[i] / p.mass[i]; }
		}
	}
	const w = dt / 6;
	for (let d = 0; d < 3; d++) {
		const x0 = s0[d], v0 = s0[3 + d];
		const a = kx[d], b = kx[3 + d], cc = kx[6 + d], e = kx[9 + d];
		const av = kv[d], bv = kv[3 + d], cv = kv[6 + d], ev = kv[9 + d];
		for (let i = 0; i < n; i++) {
			P[d][i] = x0[i] + w * (a[i] + 2 * b[i] + 2 * cc[i] + e[i]);
			V[d][i] = v0[i] + w * (av[i] + 2 * bv[i] + 2 * cv[i] + ev[i]);
		}
	}
}

// position Verlet: x_new = x + (x - x_last) + dt^2/m f, x_last = x
export function integrateVerlet(p, xLast, f, dt) {
	for (let i = 0; i < p.n; i++) {
		const s = (dt * dt) / p.mass[i];
		const x = p.x[i], y = p.y[i], z = p.z[i];
		p.x[i] = x + (x - xLast.x[i]) + s * f.x[i];
		p.y[i] = y + (y - xLast.y[i]) + s * f.y[i];
		p.z[i] = z + (z - xLast.z[i]) + s * f.z[i];
		xLast.x[i] = x; xLast.y[i] = y; xLast.z[i] = z;
	}
}

// v = (x - x_last) / dt
export function verletVelocities(p, xLast, dt, v) {
	for (let i = 0; i < p.n; i++) {
		v.x[i] = (p.x[i] - xLast.x[i]) / dt;
		v.y[i] = (p.y[i] - xLast.y[i]) / dt;
		v.z[i] = (p.z[i] - xLast.z[i]) / dt;
	}
}

// Backward Euler after Baraff and Witkin, linearised once per step and solved
// for the new velocities with conjugate gradients, matrix-free:
//   (M - h D - h^2 K) v_new = M v + h f - h D v
// K = df/dx and D = df/dv of the springs and the mouse spring, as 3x3 blocks
// (stored row by row, 9 numbers). Fixed particles keep v = 0.
export class ImplicitEuler {
	constructor() {
		this.tolerance = 0.001;		// stops when |r| < tolerance |b|
		this.maxIterations = 50;
		this.iterations = 0;		// used by the last step
		this.selfContacts = null;	// the self-contacts in the solve (#96; collision.OgcContactEnergy): their push in b, their blocks in A
		// After a step: the force derivatives, one 3x3 block (9 values) per
		// spring s between particles a and b, as in the C++ core:
		//   kx = df_a/dx_a = df_b/dx_b = -df_a/dx_b   (N/m)
		//   kv = df_a/dv_a = df_b/dv_b = -df_a/dv_b   (N s/m)
		// For a compressed spring kx keeps only its part along the spring.
		this.kx = null; this.kv = null;
	}

	step(p, springs, f, mouse, h) {
		const n = p.n, ns = springs.count;
		if (!this.kx || this.kx.length !== 9 * ns) {
			this.kx = new Float64Array(9 * ns); this.kv = new Float64Array(9 * ns);
			this.off = new Float64Array(9 * ns);
		}
		if (!this.diag || this.diag.length !== 9 * n) {
			this.diag = new Float64Array(9 * n);
			for (const name of ['b', 'r', 'd', 'q', 'v']) this[name] = new Float64Array(3 * n);
		}
		const { kx, kv, off, diag, b, r, d, q, v } = this;

		// spring Jacobians: K = -ks (n n^T + t (I - n n^T)), t = max(0, 1 - rest/len); D = kd n n^T
		for (let s = 0; s < ns; s++) {
			const a = springs.a[s], c = springs.b[s];
			const dx = p.x[a] - p.x[c], dy = p.y[a] - p.y[c], dz = p.z[a] - p.z[c];
			const len = len3(dx, dy, dz);
			const o = 9 * s;
			if (len < 1e-6) { kx.fill(0, o, o + 9); kv.fill(0, o, o + 9); continue; }
			const n0 = dx / len, n1 = dy / len, n2 = dz / len;
			const t = Math.max(0, 1 - springs.rest[s] / len);	// no term under compression
			const ks = springs.ks[s], kd = springs.kd[s];
			for (let i = 0; i < 3; i++) {
				const ni = i === 0 ? n0 : i === 1 ? n1 : n2;
				for (let j = 0; j < 3; j++) {
					const nn = ni * (j === 0 ? n0 : j === 1 ? n1 : n2), id = i === j ? 1 : 0;
					kx[o + 3 * i + j] = -ks * (nn + t * (id - nn));
					kv[o + 3 * i + j] = kd * nn;
				}
			}
		}

		// diagonal blocks and b = M v + h f - h D v
		for (let i = 0; i < n; i++) {
			const m = p.mass[i], o = 9 * i;
			diag.fill(0, o, o + 9);
			diag[o] = diag[o + 4] = diag[o + 8] = m;
			b[3 * i] = m * p.vx[i] + h * f.x[i];
			b[3 * i + 1] = m * p.vy[i] + h * f.y[i];
			b[3 * i + 2] = m * p.vz[i] + h * f.z[i];
		}
		for (let s = 0; s < ns; s++) {
			const a = springs.a[s], c = springs.b[s], o = 9 * s;
			for (let k = 0; k < 9; k++) {
				const blk = h * kv[o + k] + h * h * kx[o + k];
				off[o + k] = blk;		// block (a,c) = block (c,a), for multiply
				diag[9 * a + k] -= blk;
				diag[9 * c + k] -= blk;
			}
			const dvx = p.vx[a] - p.vx[c], dvy = p.vy[a] - p.vy[c], dvz = p.vz[a] - p.vz[c];
			for (let i = 0; i < 3; i++) {
				const dv = kv[o + 3 * i] * dvx + kv[o + 3 * i + 1] * dvy + kv[o + 3 * i + 2] * dvz;
				b[3 * a + i] -= h * dv;
				b[3 * c + i] += h * dv;
			}
		}
		// the mouse spring, implicit too; its mouse end is not a particle
		if (mouse.index !== -1) {
			const i = mouse.index;
			const dx = p.x[i] - mouse.target[0], dy = p.y[i] - mouse.target[1], dz = p.z[i] - mouse.target[2];
			const len = len3(dx, dy, dz);
			const mx = new Float64Array(9), mv = new Float64Array(9);
			if (len < 1e-6) { mx[0] = mx[4] = mx[8] = -mouse.ks; }
			else {
				const nv = [dx / len, dy / len, dz / len];
				const limited = len * mouse.ks > mouse.maxForce;
				for (let r1 = 0; r1 < 3; r1++)
					for (let c1 = 0; c1 < 3; c1++) {
						const nn = nv[r1] * nv[c1], id = r1 === c1 ? 1 : 0;
						mx[3 * r1 + c1] = limited ? -(mouse.maxForce / len) * (id - nn) : -mouse.ks * id;
						mv[3 * r1 + c1] = mouse.kd * nn;
					}
			}
			for (let k = 0; k < 9; k++) diag[9 * i + k] -= h * mv[k] + h * h * mx[k];
			const vx = p.vx[i], vy = p.vy[i], vz = p.vz[i];
			for (let r1 = 0; r1 < 3; r1++) b[3 * i + r1] -= h * (mv[3 * r1] * vx + mv[3 * r1 + 1] * vy + mv[3 * r1 + 2] * vz);
		}
		// the self-contacts (#96): their push in b, their blocks in A (multiply)
		const terms = this.selfContacts ? this.selfContacts.implicitTerms(p, { x: p.vx, y: p.vy, z: p.vz }, h) : [];
		ogcAddForces(terms, h, p.invMass, b);
		for (let i = 0; i < n; i++) if (p.invMass[i] === 0) b[3 * i] = b[3 * i + 1] = b[3 * i + 2] = 0;

		// conjugate gradients from the current velocities
		const sa = springs.a, sb = springs.b, invMass = p.invMass;
		const multiply = (x, y) => {
			for (let i = 0; i < n; i++) {
				const o = 9 * i, x0 = x[3 * i], x1 = x[3 * i + 1], x2 = x[3 * i + 2];
				y[3 * i] = diag[o] * x0 + diag[o + 1] * x1 + diag[o + 2] * x2;
				y[3 * i + 1] = diag[o + 3] * x0 + diag[o + 4] * x1 + diag[o + 5] * x2;
				y[3 * i + 2] = diag[o + 6] * x0 + diag[o + 7] * x1 + diag[o + 8] * x2;
			}
			for (let s = 0; s < ns; s++) {
				const a = sa[s], c = sb[s], o = 9 * s;
				const xa0 = x[3 * a], xa1 = x[3 * a + 1], xa2 = x[3 * a + 2];
				const xc0 = x[3 * c], xc1 = x[3 * c + 1], xc2 = x[3 * c + 2];
				for (let i = 0; i < 3; i++) {
					const o0 = off[o + 3 * i], o1 = off[o + 3 * i + 1], o2 = off[o + 3 * i + 2];
					let ya = 0, yc = 0;
					ya += o0 * xc0; ya += o1 * xc1; ya += o2 * xc2;
					yc += o0 * xa0; yc += o1 * xa1; yc += o2 * xa2;
					y[3 * a + i] += ya;
					y[3 * c + i] += yc;
				}
			}
			if (terms.length) ogcAddProduct(terms, h * h, invMass, x, y);
			for (let i = 0; i < n; i++) if (invMass[i] === 0) y[3 * i] = y[3 * i + 1] = y[3 * i + 2] = 0;
		};
		const dot = (x, y) => { let sum = 0; for (let i = 0; i < x.length; i++) sum += x[i] * y[i]; return sum; };

		for (let i = 0; i < n; i++) {
			const fixed = p.invMass[i] === 0;
			v[3 * i] = fixed ? 0 : p.vx[i]; v[3 * i + 1] = fixed ? 0 : p.vy[i]; v[3 * i + 2] = fixed ? 0 : p.vz[i];
		}
		multiply(v, q);
		for (let k = 0; k < 3 * n; k++) { r[k] = b[k] - q[k]; d[k] = r[k]; }
		let deltaNew = dot(r, r);
		const delta0 = dot(b, b), tol2 = this.tolerance * this.tolerance;
		let it = 0;
		for (; it < this.maxIterations && deltaNew > tol2 * delta0; it++) {
			multiply(d, q);
			const alpha = deltaNew / dot(d, q);
			for (let k = 0; k < 3 * n; k++) { v[k] += alpha * d[k]; r[k] -= alpha * q[k]; }
			const deltaOld = deltaNew;
			deltaNew = dot(r, r);
			const beta = deltaNew / deltaOld;
			for (let k = 0; k < 3 * n; k++) d[k] = r[k] + beta * d[k];
		}
		this.iterations = it;

		for (let i = 0; i < n; i++) {
			p.vx[i] = v[3 * i]; p.vy[i] = v[3 * i + 1]; p.vz[i] = v[3 * i + 2];
			p.x[i] += h * p.vx[i]; p.y[i] += h * p.vy[i]; p.z[i] += h * p.vz[i];
		}
	}
}

// Provot's strain limiting: a spring longer than maxStretch times its rest
// length has its ends moved back (only the free end when the other is fixed);
// with velocities, they change by the same amount per unit time dt.
export function limitStrain(p, springs, dt, maxStretch = 1.1, velocities = true) {
	const X = p.x, Y = p.y, Z = p.z, invMass = p.invMass, sa = springs.a, sb = springs.b, rest = springs.rest;
	// moves particle i by sign (dx, dy, dz), and its velocity by that over dt
	const move = (i, sign, dx, dy, dz) => {
		X[i] += sign * dx; Y[i] += sign * dy; Z[i] += sign * dz;
		if (velocities) { p.vx[i] += (sign * dx) / dt; p.vy[i] += (sign * dy) / dt; p.vz[i] += (sign * dz) / dt; }
	};
	for (let s = 0; s < springs.count; s++) {
		const a = sa[s], b = sb[s];
		let dx = X[a] - X[b], dy = Y[a] - Y[b], dz = Z[a] - Z[b];
		const dist = len3(dx, dy, dz);
		const maxLength = rest[s] * maxStretch;
		if (!(dist > maxLength)) continue;
		const k = (dist - maxLength) / 2 / dist;	// half the excess, along the spring
		dx *= k; dy *= k; dz *= k;
		if (invMass[a] === 0) move(b, 2, dx, dy, dz);
		else if (invMass[b] === 0) move(a, -2, dx, dy, dz);
		else { move(a, -1, dx, dy, dz); move(b, 1, dx, dy, dz); }
	}
}

// ---------------------------------------------------------------- position based dynamics

// a stiffness k (0..1) per step as the stiffness per iteration that closes
// the same fraction after 'iterations' passes
export function iterationStiffness(k, iterations) {
	return Math.min(1, 1 - Math.pow(1 - k, 1 / iterations));
}

// Mueller et al. 2007, as in the PositionBasedDynamics demo: distance
// constraints on the edges, triangle bending constraints (Kelager et al.) on
// the bending triples, global and centre-of-mass damping. A step is
// predict(), project(), the caller's collisions on 'predicted', finish().
export class PbdSolver {
	constructor() {
		this.gravity = [0, -9.81, 0];
		// the damping is per dampingStep (the demo's step, 1/60 s), so that
		// substeps damp as much over a frame as one step
		this.velocityDamping = 0.98;	// every velocity is scaled by this each dampingStep
		this.kDamp = 0.00125;			// pull towards the rigid motion of the cloth (0..1) each dampingStep
		this.dampingStep = 1 / 60;
		this.iterations = 10;
		this.epsilon = 1e-7;
		// called after each iteration, with the predicted positions as they
		// are: a collision pass's predictive contacts (CollisionPass.constrain, #34)
		this.afterIteration = null;
	}

	init(cloth, kStretch, kBend) {
		const p = cloth.particles;
		this.predicted = { x: p.x.slice(), y: p.y.slice(), z: p.z.slice() };
		this.distance = [];
		for (let e = 0; e < cloth.edgeKind.length; e++)
			this.distance.push({ a: cloth.edges[2 * e], b: cloth.edges[2 * e + 1], rest: cloth.edgeRest[e], kPrime: 0 });
		this.bending = [];
		for (let t = 0; t < cloth.bending.length; t += 3) {
			const a = cloth.bending[t], b = cloth.bending[t + 1], c = cloth.bending[t + 2];
			const cx = (p.x[a] + p.x[b] + p.x[c]) / 3, cy = (p.y[a] + p.y[b] + p.y[c]) / 3, cz = (p.z[a] + p.z[b] + p.z[c]) / 3;
			this.bending.push({
				a, b, c,
				rest: len3(p.x[c] - cx, p.y[c] - cy, p.z[c] - cz),
				w: p.invMass[a] + p.invMass[b] + 2 * p.invMass[c],
				kPrime: 0,
			});
		}
		this.setStiffness(kStretch, kBend);
	}

	// Or the mass-spring methods' and XPBD's springs (makeSprings): a distance
	// constraint on each, no bending constraints, its stiffness from the
	// spring's ks for a step of h (setSpringStiffness), so that PBD's cloth is
	// as stiff as XPBD's on the same springs: one projection closes
	// w / (w + 1 / (ks h^2)) of the error (w: the two inverse masses), what a
	// single XPBD iteration closes, spread over the iterations
	// (opencloth::PbdSolver::InitSprings)
	initSprings(cloth, springs, h) {
		const p = cloth.particles;
		this.predicted = { x: p.x.slice(), y: p.y.slice(), z: p.z.slice() };
		this.distance = [];
		this.bending = [];
		for (let s = 0; s < springs.count; s++)
			this.distance.push({ a: springs.a[s], b: springs.b[s], rest: springs.rest[s], ks: springs.ks[s], kPrime: 0 });
		this.setSpringStiffness(p, h);
	}
	// the springs' constraints' stiffness for a step of h (after a change of
	// the step or of the iterations)
	setSpringStiffness(p, h) {
		for (const c of this.distance) {
			if (!(c.ks > 0)) continue;
			const w = p.invMass[c.a] + p.invMass[c.b], k = w > 0 ? w / (w + 1 / (c.ks * h * h)) : 0;
			c.kPrime = iterationStiffness(k, this.iterations);
		}
	}

	// after a change of a stiffness or of the number of iterations
	setStiffness(kStretch, kBend) {
		const ks = iterationStiffness(kStretch, this.iterations), kb = iterationStiffness(kBend, this.iterations);
		for (const c of this.distance) c.kPrime = ks;
		for (const c of this.bending) c.kPrime = kb;
	}

	predict(p, dt, external = null) {
		const n = p.n, g = this.gravity;
		// the damping over dt as much as over dampingStep, compounded (the same
		// numbers when dt is the step)
		const steps = dt / this.dampingStep;
		const scale = steps === 1 ? this.velocityDamping : Math.pow(this.velocityDamping, steps);
		const pull = steps === 1 ? this.kDamp : 1 - Math.pow(1 - this.kDamp, steps);
		let xcm = [0, 0, 0], vcm = [0, 0, 0], sumM = 0;
		for (let i = 0; i < n; i++) {
			const free = p.invMass[i] > 0, m = p.mass[i];
			p.vx[i] = p.vx[i] * scale + (free ? g[0] * dt : 0);
			p.vy[i] = p.vy[i] * scale + (free ? g[1] * dt : 0);
			p.vz[i] = p.vz[i] * scale + (free ? g[2] * dt : 0);
			if (external && free) { const w = p.invMass[i] * dt; p.vx[i] += external.x[i] * w; p.vy[i] += external.y[i] * w; p.vz[i] += external.z[i] * w; }
			xcm[0] += p.x[i] * m; xcm[1] += p.y[i] * m; xcm[2] += p.z[i] * m;
			vcm[0] += p.vx[i] * m; vcm[1] += p.vy[i] * m; vcm[2] += p.vz[i] * m;
			sumM += m;
		}
		xcm = xcm.map((c) => c / sumM);
		vcm = vcm.map((c) => c / sumM);
		// angular momentum L and inertia I about the centre of mass
		const L = [0, 0, 0], I = [0, 0, 0, 0, 0, 0, 0, 0, 0];
		const r = this.r && this.r.length === 3 * n ? this.r : (this.r = new Float64Array(3 * n));
		for (let i = 0; i < n; i++) {
			const rx = p.x[i] - xcm[0], ry = p.y[i] - xcm[1], rz = p.z[i] - xcm[2], m = p.mass[i];
			r[3 * i] = rx; r[3 * i + 1] = ry; r[3 * i + 2] = rz;
			const vx = m * p.vx[i], vy = m * p.vy[i], vz = m * p.vz[i];
			L[0] += ry * vz - rz * vy; L[1] += rz * vx - rx * vz; L[2] += rx * vy - ry * vx;
			// (r~)(r~)^T m = (|r|^2 I - r r^T) m
			const rr = rx * rx + ry * ry + rz * rz, rv = [rx, ry, rz];
			for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) I[3 * a + b] += ((a === b ? rr : 0) - rv[a] * rv[b]) * m;
		}
		const w = solve3(I, L);		// angular velocity
		for (let i = 0; i < n; i++) {
			const rx = r[3 * i], ry = r[3 * i + 1], rz = r[3 * i + 2];
			// v += pull (vcm + w x r - v)
			p.vx[i] += pull * (vcm[0] + (w[1] * rz - w[2] * ry) - p.vx[i]);
			p.vy[i] += pull * (vcm[1] + (w[2] * rx - w[0] * rz) - p.vy[i]);
			p.vz[i] += pull * (vcm[2] + (w[0] * ry - w[1] * rx) - p.vz[i]);
		}
		const q = this.predicted;
		for (let i = 0; i < n; i++) {
			const fixed = p.invMass[i] <= 0;
			q.x[i] = fixed ? p.x[i] : p.x[i] + p.vx[i] * dt;
			q.y[i] = fixed ? p.y[i] : p.y[i] + p.vy[i] * dt;
			q.z[i] = fixed ? p.z[i] : p.z[i] + p.vz[i] * dt;
		}
	}

	// mouse: { index, target: [x, y, z], kPrime } (index -1: none); ground: height
	project(p, mouse, groundHeight = 0) {
		const q = this.predicted, eps = this.epsilon, W = p.invMass;
		for (let it = 0; it < this.iterations; it++) {
			for (const c of this.distance) {
				const dx = q.x[c.a] - q.x[c.b], dy = q.y[c.a] - q.y[c.b], dz = q.z[c.a] - q.z[c.b];
				const len = len3(dx, dy, dz);
				if (len <= eps) continue;
				const w1 = W[c.a], w2 = W[c.b], sum = w1 + w2;
				if (sum <= eps) continue;
				const k = ((1 / sum) * (len - c.rest) * c.kPrime) / len;
				if (w1 > 0) { q.x[c.a] -= dx * k * w1; q.y[c.a] -= dy * k * w1; q.z[c.a] -= dz * k * w1; }
				if (w2 > 0) { q.x[c.b] += dx * k * w2; q.y[c.b] += dy * k * w2; q.z[c.b] += dz * k * w2; }
			}
			for (const c of this.bending) {
				const cx = (q.x[c.a] + q.x[c.b] + q.x[c.c]) / 3, cy = (q.y[c.a] + q.y[c.b] + q.y[c.c]) / 3, cz = (q.z[c.a] + q.z[c.b] + q.z[c.c]) / 3;
				const dx = q.x[c.c] - cx, dy = q.y[c.c] - cy, dz = q.z[c.c] - cz;
				const dist = len3(dx, dy, dz);
				if (dist < eps) continue;
				const diff = 1 - c.rest / dist;
				const fx = dx * diff, fy = dy * diff, fz = dz * diff;
				const sa = c.kPrime * ((2 * W[c.a]) / c.w), sb = c.kPrime * ((2 * W[c.b]) / c.w), sc = -c.kPrime * ((4 * W[c.c]) / c.w);
				if (W[c.a] > 0) { q.x[c.a] += sa * fx; q.y[c.a] += sa * fy; q.z[c.a] += sa * fz; }
				if (W[c.b] > 0) { q.x[c.b] += sb * fx; q.y[c.b] += sb * fy; q.z[c.b] += sb * fz; }
				if (W[c.c] > 0) { q.x[c.c] += sc * fx; q.y[c.c] += sc * fy; q.z[c.c] += sc * fz; }
			}
			if (mouse.index !== -1 && W[mouse.index] > 0) {
				const i = mouse.index, t = mouse.target;
				const dx = q.x[i] - t[0], dy = q.y[i] - t[1], dz = q.z[i] - t[2];
				const len = len3(dx, dy, dz);
				if (len > eps) {
					const k = mouse.kPrime;		// rest length 0: close the fraction k
					q.x[i] -= dx * k; q.y[i] -= dy * k; q.z[i] -= dz * k;
				}
			}
			collideGround(q, p.n, groundHeight);
			if (this.afterIteration) this.afterIteration();
		}
	}

	finish(p, dt) {
		const q = this.predicted;
		for (let i = 0; i < p.n; i++) {
			p.vx[i] = (q.x[i] - p.x[i]) / dt; p.vy[i] = (q.y[i] - p.y[i]) / dt; p.vz[i] = (q.z[i] - p.z[i]) / dt;
			p.x[i] = q.x[i]; p.y[i] = q.y[i]; p.z[i] = q.z[i];
		}
	}
}

// solves the 3x3 system A x = b (A row by row) by Cramer's rule
function solve3(A, b) {
	const det = (m) => m[0] * (m[4] * m[8] - m[5] * m[7]) - m[1] * (m[3] * m[8] - m[5] * m[6]) + m[2] * (m[3] * m[7] - m[4] * m[6]);
	const D = det(A);
	if (Math.abs(D) < 1e-20) return [0, 0, 0];
	return [0, 1, 2].map((c) => det(A.map((v, k) => (k % 3 === c ? b[Math.floor(k / 3)] : v))) / D);
}

// ---------------------------------------------------------------- colliders

// positions below the ground are put on it
export function collideGround(x, n, height = 0) {
	for (let i = 0; i < n; i++) if (x.y[i] < height) x.y[i] = height;
}

// A sphere of radius 'radius' (1: the ellipsoid itself, a little more: a
// collision margin) seen through a 4x4 transform (column major, as
// THREE.Matrix4.elements) and its inverse: a position inside is pushed out to
// the surface. onHit(i, nx, ny, nz) for each particle moved, with the
// surface's outward unit normal there.
export function collideEllipsoid(transform, inverse, x, n, onHit, radius = 1) {
	const T = transform, M = inverse;
	for (let i = 0; i < n; i++) {
		const px = x.x[i], py = x.y[i], pz = x.z[i];
		const lx = M[0] * px + M[4] * py + M[8] * pz + M[12];
		const ly = M[1] * px + M[5] * py + M[9] * pz + M[13];
		const lz = M[2] * px + M[6] * py + M[10] * pz + M[14];
		const dist = len3(lx, ly, lz);
		if (dist >= radius || dist === 0) continue;
		const k = (radius - dist) / dist;	// push in local space, then back to the world
		const ux = lx * k, uy = ly * k, uz = lz * k;
		x.x[i] += T[0] * ux + T[4] * uy + T[8] * uz;
		x.y[i] += T[1] * ux + T[5] * uy + T[9] * uz;
		x.z[i] += T[2] * ux + T[6] * uy + T[10] * uz;
		// the normal: the local direction through the inverse transpose
		let nx = M[0] * lx + M[1] * ly + M[2] * lz, ny = M[4] * lx + M[5] * ly + M[6] * lz, nz = M[8] * lx + M[9] * ly + M[10] * lz;
		const len = len3(nx, ny, nz);
		nx /= len; ny /= len; nz /= len;
		onHit(i, nx, ny, nz);
	}
}

// The velocity (vx, vy, vz) of a particle in contact with a surface of
// outward normal n: the part into the surface is removed, and the part along
// it is reduced by 'friction' (0: frictionless, 1: it stops). Returns the new
// velocity as [x, y, z].
export function contactVelocity(vx, vy, vz, nx, ny, nz, friction) {
	let vn = vx * nx + vy * ny + vz * nz;
	const tx = vx - vn * nx, ty = vy - vn * ny, tz = vz - vn * nz;	// along the surface
	if (vn < 0) vn = 0;													// into it: removed
	const keep = 1 - friction;
	return [tx * keep + vn * nx, ty * keep + vn * ny, tz * keep + vn * nz];
}

// ---------------------------------------------------------------- Verlet with constraints, Jacobi (GPU)
// Jakobsen's position-based Verlet as fragment shaders compute it (Simon
// Green, "Stupid OpenGL Shader Tricks", GDC 2003): every particle is updated
// on its own from the positions of the last pass (Jacobi), since a fragment
// can only write its own texel. This is the CPU version of gpu_method.js,
// operation for operation, for the tests and to check the GPU against.
//
// A step of h seconds:
//   1. integrate: x' = x + damping (x - x_prev) + g h^2 for a free particle;
//      a pinned particle stays, or follows the mouse when it is dragged
//   2. constraints, 'iterations' times: each free particle moves by the mean
//      of its constraints' corrections, times the relaxation w. A neighbour
//      on the grid (structural, shear and bending, each with its stiffness k)
//      at distance l, rest length r, gives k (l - r)/l (x_j - x_i), halved
//      unless the neighbour is pinned; the mouse gives k_mouse (target - x).
//      Then the ground and the ellipsoid push it out.
// The velocity is (x - x_prev) / h, as in Verlet.

// neighbours on the grid: [di, dj, kind]; kind 0 structural, 1 shear, 2 bending
export const GRID_NEIGHBOURS = [
	[1, 0, 0], [0, -1, 0], [-1, 0, 0], [0, 1, 0],
	[1, -1, 1], [-1, -1, 1], [-1, 1, 1], [1, 1, 1],
	[2, 0, 2], [0, -2, 2], [-2, 0, 2], [0, 2, 2],
];

export class JacobiVerlet {
	constructor() {
		this.damping = 0.99;				// velocity kept per step (the paper's 0.99)
		this.gravity = [0, -9.81, 0];
		this.iterations = 20;
		this.relaxation = 1.5;				// w: scales the mean correction (1 to 2)
		this.stiffness = [1, 1, 0.5];		// structural, shear, bending (0 to 1)
		this.enabled = [true, true, true];	// which neighbours constrain
		this.mouseStiffness = 0.5;
	}

	// a cloth of (quads + 1)^2 particles on a grid of the given spacing (m)
	init(p, quads, spacing) {
		this.side = quads + 1;
		this.rest = [spacing, spacing * Math.SQRT2, 2 * spacing];
		this.prev = { x: p.x.slice(), y: p.y.slice(), z: p.z.slice() };
		this.next = { x: new Float64Array(p.n), y: new Float64Array(p.n), z: new Float64Array(p.n) };
	}

	// one step of h seconds. drag: { index, target } or index -1; collide(x)
	// pushes positions x = { x, y, z } out of the colliders
	step(p, h, drag, collide) {
		const n = p.n, side = this.side, prev = this.prev, next = this.next, g = this.gravity;
		const pinned = (i) => p.invMass[i] === 0;
		// 1. integrate
		for (let i = 0; i < n; i++) {
			let x = p.x[i], y = p.y[i], z = p.z[i];
			if (!pinned(i)) {
				x += this.damping * (x - prev.x[i]) + g[0] * h * h;
				y += this.damping * (y - prev.y[i]) + g[1] * h * h;
				z += this.damping * (z - prev.z[i]) + g[2] * h * h;
			} else if (i === drag.index) {
				[x, y, z] = drag.target;
			}
			prev.x[i] = p.x[i]; prev.y[i] = p.y[i]; prev.z[i] = p.z[i];
			p.x[i] = x; p.y[i] = y; p.z[i] = z;
		}
		// 2. constraints
		for (let it = 0; it < this.iterations; it++) {
			for (let i = 0; i < n; i++) {
				const xi = p.x[i], yi = p.y[i], zi = p.z[i];
				next.x[i] = xi; next.y[i] = yi; next.z[i] = zi;
				if (pinned(i)) continue;
				const ci = i % side, cj = Math.floor(i / side);
				let sx = 0, sy = 0, sz = 0, count = 0;
				for (const [di, dj, kind] of GRID_NEIGHBOURS) {
					const ni = ci + di, nj = cj + dj;
					if (!this.enabled[kind] || ni < 0 || nj < 0 || ni >= side || nj >= side) continue;
					const j = nj * side + ni;
					const dx = p.x[j] - xi, dy = p.y[j] - yi, dz = p.z[j] - zi, l = Math.hypot(dx, dy, dz);
					count++;
					if (l === 0) continue;
					const c = (this.stiffness[kind] * (l - this.rest[kind])) / l * (pinned(j) ? 1 : 0.5);
					sx += c * dx; sy += c * dy; sz += c * dz;
				}
				if (i === drag.index) {
					const t = drag.target, k = this.mouseStiffness;
					sx += k * (t[0] - xi); sy += k * (t[1] - yi); sz += k * (t[2] - zi);
					count++;
				}
				if (count) {
					const w = this.relaxation / count;
					next.x[i] = xi + w * sx; next.y[i] = yi + w * sy; next.z[i] = zi + w * sz;
				}
			}
			collide(next);
			for (let i = 0; i < n; i++) { p.x[i] = next.x[i]; p.y[i] = next.y[i]; p.z[i] = next.z[i]; }
		}
		for (let i = 0; i < n; i++) {
			p.vx[i] = (p.x[i] - prev.x[i]) / h; p.vy[i] = (p.y[i] - prev.y[i]) / h; p.vz[i] = (p.z[i] - prev.z[i]) / h;
		}
	}
}

// ---------------------------------------------------------------- mass-spring Verlet on the grid (GPU)
// Mass-spring cloth with position Verlet as fragment shaders compute it, after
// the 0.1 demo OpenCloth_Verlet_GLSL(GPGPU): every particle sums the forces of
// the springs to its grid neighbours from the positions of the last step and
// moves on its own. The CPU version of gpu_method.js's GpuMassSpring, operation
// for operation (opencloth::GridSpringVerlet in C++). A step of h seconds:
//   1. forces and Verlet: v = (x - x_prev) / h; a free particle gets f =
//      m (g + damping v) + its 12 springs (GRID_NEIGHBOURS; ks, kd as
//      computeForces) + the mouse spring, and moves to 2 x - x_prev + f/m h^2.
//      A pinned particle stays, or follows the mouse when it is dragged.
//   2. strain limiting (one Jacobi pass over the structural and shear
//      neighbours longer than maxStretch times their rest length; x_prev moves
//      with x), then the colliders push it out and the velocity loses its part
//      into the surface and 'friction' of the rest (contactVelocity).
export class GridSpringVerlet {
	constructor() {
		this.ks = [500, 500, 600];			// structural, shear, bending (N/m)
		this.kd = [-0.25, -0.25, -0.25];	// N s/m, negative = damping
		this.gravity = [0, -9.81, 0];
		this.damping = -1.25;				// air drag per kg (1/s)
		this.mouse = { ks: 200, kd: -1, maxForce: 100 };
		this.strainLimit = true;
		this.maxStretch = 1.1;
		this.friction = 0.2;
	}
	init(p, quads, spacing) {
		this.side = quads + 1;
		this.rest = [spacing, spacing * Math.SQRT2, 2 * spacing];
		this.prev = { x: p.x.slice(), y: p.y.slice(), z: p.z.slice() };
		this.next = { x: new Float64Array(p.n), y: new Float64Array(p.n), z: new Float64Array(p.n) };
		this.nextPrev = { x: new Float64Array(p.n), y: new Float64Array(p.n), z: new Float64Array(p.n) };
	}
	// one step of h seconds. drag: { index, target } or index -1; collide(x)
	// pushes positions x = { x, y, z } out of the colliders
	step(p, h, drag, collide) {
		const n = p.n, side = this.side, prev = this.prev, next = this.next, np = this.nextPrev, g = this.gravity;
		const pinned = (i) => p.invMass[i] === 0;
		// 1. forces and Verlet
		for (let i = 0; i < n; i++) {
			let x = p.x[i], y = p.y[i], z = p.z[i];
			if (!pinned(i)) {
				const m = p.mass[i], vx = (x - prev.x[i]) / h, vy = (y - prev.y[i]) / h, vz = (z - prev.z[i]) / h;
				let fx = m * (g[0] + this.damping * vx), fy = m * (g[1] + this.damping * vy), fz = m * (g[2] + this.damping * vz);
				const ci = i % side, cj = Math.floor(i / side);
				for (const [di, dj, kind] of GRID_NEIGHBOURS) {
					const ni = ci + di, nj = cj + dj;
					if (ni < 0 || nj < 0 || ni >= side || nj >= side) continue;
					const j = nj * side + ni;
					const dx = x - p.x[j], dy = y - p.y[j], dz = z - p.z[j], l = Math.hypot(dx, dy, dz);
					if (l === 0) continue;
					const wx = vx - (p.x[j] - prev.x[j]) / h, wy = vy - (p.y[j] - prev.y[j]) / h, wz = vz - (p.z[j] - prev.z[j]) / h;
					const s = -this.ks[kind] * (l - this.rest[kind]) + this.kd[kind] * ((wx * dx + wy * dy + wz * dz) / l);
					fx += (s / l) * dx; fy += (s / l) * dy; fz += (s / l) * dz;
				}
				if (i === drag.index) {
					const f = { x: [0], y: [0], z: [0] };
					addMouseForce({ ...this.mouse, target: drag.target }, x, y, z, vx, vy, vz, f, 0);
					fx += f.x[0]; fy += f.y[0]; fz += f.z[0];
				}
				const s = (h * h) / m;
				x += x - prev.x[i] + fx * s; y += y - prev.y[i] + fy * s; z += z - prev.z[i] + fz * s;
			} else if (i === drag.index) {
				[x, y, z] = drag.target;
			}
			next.x[i] = x; next.y[i] = y; next.z[i] = z;
		}
		for (let i = 0; i < n; i++) {
			prev.x[i] = p.x[i]; prev.y[i] = p.y[i]; prev.z[i] = p.z[i];
			p.x[i] = next.x[i]; p.y[i] = next.y[i]; p.z[i] = next.z[i];
		}
		// 2. strain limiting from the positions of pass 1; x_prev moves with x
		for (let i = 0; i < n; i++) {
			let x = p.x[i], y = p.y[i], z = p.z[i], qx = prev.x[i], qy = prev.y[i], qz = prev.z[i];
			if (this.strainLimit && !pinned(i)) {
				const ci = i % side, cj = Math.floor(i / side);
				let cx = 0, cy = 0, cz = 0, stretched = 0;
				for (let k = 0; k < 8; k++) {
					const [di, dj, kind] = GRID_NEIGHBOURS[k], ni = ci + di, nj = cj + dj;
					if (ni < 0 || nj < 0 || ni >= side || nj >= side) continue;
					const j = nj * side + ni;
					const dx = p.x[j] - x, dy = p.y[j] - y, dz = p.z[j] - z, l = Math.hypot(dx, dy, dz), limit = this.maxStretch * this.rest[kind];
					if (l > limit) {
						const c = ((pinned(j) ? 1 : 0.5) * (l - limit)) / l;
						cx += c * dx; cy += c * dy; cz += c * dz;
						stretched++;
					}
				}
				if (stretched) {
					cx /= stretched; cy /= stretched; cz /= stretched;
					x += cx; y += cy; z += cz; qx += cx; qy += cy; qz += cz;
				}
			}
			next.x[i] = x; next.y[i] = y; next.z[i] = z;
			np.x[i] = qx; np.y[i] = qy; np.z[i] = qz;
		}
		// the colliders: pushed out, the velocity loses its part into the surface
		for (let i = 0; i < n; i++) { p.x[i] = next.x[i]; p.y[i] = next.y[i]; p.z[i] = next.z[i]; }
		collide(p);
		for (let i = 0; i < n; i++) {
			const px = p.x[i] - next.x[i], py = p.y[i] - next.y[i], pz = p.z[i] - next.z[i], len = Math.hypot(px, py, pz);
			if (len > 0) {
				const v = contactVelocity(next.x[i] - np.x[i], next.y[i] - np.y[i], next.z[i] - np.z[i], px / len, py / len, pz / len, this.friction);
				np.x[i] = p.x[i] - v[0]; np.y[i] = p.y[i] - v[1]; np.z[i] = p.z[i] - v[2];
			}
			prev.x[i] = np.x[i]; prev.y[i] = np.y[i]; prev.z[i] = np.z[i];
			p.vx[i] = (p.x[i] - prev.x[i]) / h; p.vy[i] = (p.y[i] - prev.y[i]) / h; p.vz[i] = (p.z[i] - prev.z[i]) / h;
		}
	}
}

// ---------------------------------------------------------------- the end of a grid substep (GPU)
// The end of a substep of the grid methods with velocities (GridImplicitEuler,
// GridExplicitEuler; opencloth::GridEndStep): p holds the moved positions and
// vel (3n) the velocities. collide(p) pushes p out and each pushed velocity
// loses its part into the surface and 'friction' of the rest
// (contactVelocity); then, if strainLimit, 'passes' Jacobi passes of strain
// limiting on the side x side grid (structural and shear springs longer than
// maxStretch times rest: each free particle moves by the mean of half the
// excess of each, all of it towards a pinned neighbour, and its velocity by
// that / h). a and b are scratch (3n).
export function gridEndStep(p, side, rest, h, collide, friction, strainLimit, maxStretch, passes, vel, a, b) {
	const n = p.n;
	for (let i = 0; i < n; i++) { a[3 * i] = p.x[i]; a[3 * i + 1] = p.y[i]; a[3 * i + 2] = p.z[i]; }
	collide(p);
	for (let i = 0; i < n; i++) {
		const k3 = 3 * i, px = p.x[i] - a[k3], py = p.y[i] - a[k3 + 1], pz = p.z[i] - a[k3 + 2], len = Math.hypot(px, py, pz);
		if (len > 0) {
			const v = contactVelocity(vel[k3], vel[k3 + 1], vel[k3 + 2], px / len, py / len, pz / len, friction);
			vel[k3] = v[0]; vel[k3 + 1] = v[1]; vel[k3 + 2] = v[2];
		}
	}
	// strain limiting, Jacobi passes; the velocity changes by the correction / h
	for (let pass = 0; strainLimit && pass < passes; pass++) {
		for (let i = 0; i < n; i++) {
			const k3 = 3 * i;
			let xi = p.x[i], yi = p.y[i], zi = p.z[i];
			let vx = vel[k3], vy = vel[k3 + 1], vz = vel[k3 + 2];
			if (p.invMass[i] !== 0) {
				const ci = i % side, cj = Math.floor(i / side);
				let cx = 0, cy = 0, cz = 0, stretched = 0;
				for (let k = 0; k < 8; k++) {
					const [di, dj, kind] = GRID_NEIGHBOURS[k], ni = ci + di, nj = cj + dj;
					if (ni < 0 || nj < 0 || ni >= side || nj >= side) continue;
					const j = nj * side + ni;
					const dx = p.x[j] - xi, dy = p.y[j] - yi, dz = p.z[j] - zi, l = Math.hypot(dx, dy, dz), limit = maxStretch * rest[kind];
					if (l > limit) {
						const c = ((p.invMass[j] === 0 ? 1 : 0.5) * (l - limit)) / l;
						cx += c * dx; cy += c * dy; cz += c * dz;
						stretched++;
					}
				}
				if (stretched) {
					cx /= stretched; cy /= stretched; cz /= stretched;
					xi += cx; yi += cy; zi += cz;
					vx += cx / h; vy += cy / h; vz += cz / h;
				}
			}
			a[k3] = xi; a[k3 + 1] = yi; a[k3 + 2] = zi;
			b[k3] = vx; b[k3 + 1] = vy; b[k3 + 2] = vz;
		}
		for (let i = 0; i < n; i++) { p.x[i] = a[3 * i]; p.y[i] = a[3 * i + 1]; p.z[i] = a[3 * i + 2]; }
		vel.set(b);
	}
}

// ---------------------------------------------------------------- explicit Euler on the grid (GPU)
// The mass-spring cloth with explicit (forward) Euler, semi-implicit Euler,
// midpoint or RK4 as fragment shaders compute it: the CPU version of
// gpu_method.js's GpuExplicitEuler, GpuSemiImplicitEuler, GpuMidpoint and
// GpuRK4, operation for operation (opencloth::GridExplicitEuler in C++, whose
// header has the steps): each particle's force (gravity, air drag, its 12
// springs, the mouse) from the positions and velocities before the substep,
// v' = v + h f / m, x' = x + h v ('explicit') or x + h v' ('semi'); or the
// stages of integrateMidpoint ('midpoint') or integrateRK4 ('rk4') with those
// forces. A pinned particle stops or follows the mouse; then gridEndStep. The
// velocities are the particles' own (p.vx, ...).
export class GridExplicitEuler {
	constructor() {
		this.ks = [500, 500, 600];
		this.kd = [-1, -1, -1];
		this.gravity = [0, -9.81, 0];
		this.damping = -1.25;
		this.mouse = { ks: 200, kd: -1, maxForce: 100 };
		this.integrator = 'explicit';		// 'semi', 'midpoint', 'rk4'
		this.strainLimit = true;
		this.maxStretch = 1.1;
		this.strainPasses = 1;
		this.friction = 0.2;
	}
	init(p, quads, spacing) {
		this.side = quads + 1;
		this.rest = [spacing, spacing * Math.SQRT2, 2 * spacing];
		const v = () => new Float64Array(3 * p.n);
		this.next = v(); this.vel = v(); this.a = v(); this.b = v();
		this.f = { x: new Float64Array(p.n), y: new Float64Array(p.n), z: new Float64Array(p.n) };
	}
	// the force on free particle i at the positions and velocities of p, into out[k]
	force(p, i, drag, out, k) {
		const side = this.side, g = this.gravity, m = p.mass[i], vx = p.vx[i], vy = p.vy[i], vz = p.vz[i];
		let fx = m * (g[0] + this.damping * vx), fy = m * (g[1] + this.damping * vy), fz = m * (g[2] + this.damping * vz);
		const ci = i % side, cj = Math.floor(i / side);
		for (const [di, dj, kind] of GRID_NEIGHBOURS) {
			const ni = ci + di, nj = cj + dj;
			if (ni < 0 || nj < 0 || ni >= side || nj >= side) continue;
			const j = nj * side + ni;
			const dx = p.x[i] - p.x[j], dy = p.y[i] - p.y[j], dz = p.z[i] - p.z[j], l = Math.hypot(dx, dy, dz);
			if (l === 0) continue;
			const s = -this.ks[kind] * (l - this.rest[kind]) + this.kd[kind] * (((vx - p.vx[j]) * dx + (vy - p.vy[j]) * dy + (vz - p.vz[j]) * dz) / l);
			fx += (s / l) * dx; fy += (s / l) * dy; fz += (s / l) * dz;
		}
		if (i === drag.index) {
			const f = { x: [0], y: [0], z: [0] };
			addMouseForce({ ...this.mouse, target: drag.target }, p.x[i], p.y[i], p.z[i], vx, vy, vz, f, 0);
			fx += f.x[0]; fy += f.y[0]; fz += f.z[0];
		}
		out.x[k] = fx; out.y[k] = fy; out.z[k] = fz;
	}
	// one step of h seconds. drag: { index, target } or index -1; collide(x)
	// pushes positions x = { x, y, z } out of the colliders
	step(p, h, drag, collide) {
		const n = p.n, { next, vel } = this;
		if (this.integrator === 'midpoint' || this.integrator === 'rk4') {
			// the stages with the grid's forces; a pinned particle's force is 0
			// and it is at rest, so it stays where it was, then follows the mouse
			const f = this.f;
			for (let i = 0; i < n; i++) if (p.invMass[i] === 0) p.vx[i] = p.vy[i] = p.vz[i] = 0;
			const computeForces = () => {
				for (let i = 0; i < n; i++) {
					if (p.invMass[i] === 0) f.x[i] = f.y[i] = f.z[i] = 0;
					else this.force(p, i, drag, f, i);
				}
			};
			computeForces();
			(this.integrator === 'midpoint' ? integrateMidpoint : integrateRK4)(p, f, h, computeForces);
			for (let i = 0; i < n; i++) {
				if (i === drag.index && p.invMass[i] === 0) [p.x[i], p.y[i], p.z[i]] = drag.target;
				vel[3 * i] = p.vx[i]; vel[3 * i + 1] = p.vy[i]; vel[3 * i + 2] = p.vz[i];
			}
		} else {
			const semi = this.integrator === 'semi', f = { x: [0], y: [0], z: [0] };
			for (let i = 0; i < n; i++) {
				const k3 = 3 * i;
				if (p.invMass[i] === 0) {
					if (i === drag.index) [next[k3], next[k3 + 1], next[k3 + 2]] = drag.target;
					else { next[k3] = p.x[i]; next[k3 + 1] = p.y[i]; next[k3 + 2] = p.z[i]; }
					vel[k3] = vel[k3 + 1] = vel[k3 + 2] = 0;
					continue;
				}
				this.force(p, i, drag, f, 0);
				const m = p.mass[i], vx = p.vx[i], vy = p.vy[i], vz = p.vz[i];
				const nvx = vx + f.x[0] * (h / m), nvy = vy + f.y[0] * (h / m), nvz = vz + f.z[0] * (h / m);
				const ux = semi ? nvx : vx, uy = semi ? nvy : vy, uz = semi ? nvz : vz;
				next[k3] = p.x[i] + h * ux; next[k3 + 1] = p.y[i] + h * uy; next[k3 + 2] = p.z[i] + h * uz;
				vel[k3] = nvx; vel[k3 + 1] = nvy; vel[k3 + 2] = nvz;
			}
			for (let i = 0; i < n; i++) { p.x[i] = next[3 * i]; p.y[i] = next[3 * i + 1]; p.z[i] = next[3 * i + 2]; }
		}
		gridEndStep(p, this.side, this.rest, h, collide, this.friction, this.strainLimit, this.maxStretch, this.strainPasses, vel, this.a, this.b);
		for (let i = 0; i < n; i++) { p.vx[i] = vel[3 * i]; p.vy[i] = vel[3 * i + 1]; p.vz[i] = vel[3 * i + 2]; }
	}
}

// ---------------------------------------------------------------- IMEX on the grid (GPU)
// Implicit-explicit integration (Desbrun, Schröder and Barr, GI 1999; Imex
// below) as fragment shaders compute it: the CPU version of gpu_method.js's
// GpuImex, operation for operation (opencloth::GridImex in C++, whose header
// has the steps): the forces (without the springs' damping when
// implicitDamping), the springs' damping exactly in 12 groups of springs that
// share no particle, the filter A y = f (A = M + h^2 L) by conjugate
// gradients from the last y, v += h y, the corrector's rotation, x += h v,
// then gridEndStep.
export const GRID_SPRING_DIRECTIONS = [[1, 0, 0], [0, 1, 0], [1, 1, 1], [1, -1, 1], [2, 0, 2], [0, 2, 2]];
export function gridDampingGroup(dir, i, j) {
	const [di, , kind] = GRID_SPRING_DIRECTIONS[dir], c = di !== 0 ? i : j;
	return (kind === 2 ? Math.floor(c / 2) : c) % 2;
}
// where IMEX's corrector measures the angular momentum the filter added
// (opencloth::FindHeldPivot): mode 0 the centre of mass (nothing held), 1
// about 'point' (one held place), 2 about the line through 'point' along
// 'axis' (held points in a line), 3 not at all (held points not in a line)
export function findHeldPivot(p) {
	const held = [];
	for (let i = 0; i < p.n; i++) if (p.invMass[i] === 0) held.push([p.x[i], p.y[i], p.z[i]]);
	const pivot = { mode: 0, point: [0, 0, 0], axis: [0, 0, 0] };
	if (!held.length) return pivot;
	pivot.point = held[0];
	const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]], len = (a) => Math.hypot(a[0], a[1], a[2]);
	let far = 0, other = held[0];
	for (const x of held) if (len(sub(x, held[0])) > far) { far = len(sub(x, held[0])); other = x; }
	if (far <= 1e-9) { pivot.mode = 1; return pivot; }
	pivot.axis = sub(other, held[0]).map((c) => c / far);
	for (const x of held) {
		const r = sub(x, held[0]), t = r[0] * pivot.axis[0] + r[1] * pivot.axis[1] + r[2] * pivot.axis[2];
		if (len(sub(r, pivot.axis.map((c) => c * t))) > 1e-6 * far) { pivot.mode = 3; return pivot; }
	}
	pivot.mode = 2;
	return pivot;
}
// the rotation that removes dl, I the symmetric inertia tensor about the
// pivot as [xx, yy, zz, xy, xz, yz] (opencloth::CorrectorRotation)
export function correctorRotation(pivot, I, dl) {
	const [a11, a22, a33, a12, a13, a23] = I;
	if (pivot.mode === 3) return [0, 0, 0];
	if (pivot.mode === 2) {
		const a = pivot.axis, Ia = [a11 * a[0] + a12 * a[1] + a13 * a[2], a12 * a[0] + a22 * a[1] + a23 * a[2], a13 * a[0] + a23 * a[1] + a33 * a[2]];
		const ia = a[0] * Ia[0] + a[1] * Ia[1] + a[2] * Ia[2], t = (a[0] * dl[0] + a[1] * dl[1] + a[2] * dl[2]) / ia;
		return ia > 0 ? a.map((c) => c * t) : [0, 0, 0];
	}
	const c11 = a22 * a33 - a23 * a23, c12 = a13 * a23 - a12 * a33, c13 = a12 * a23 - a13 * a22;
	const det = a11 * c11 + a12 * c12 + a13 * c13;
	if (det === 0) return [0, 0, 0];
	const c22 = a11 * a33 - a13 * a13, c23 = a12 * a13 - a11 * a23, c33 = a11 * a22 - a12 * a12;
	return [(c11 * dl[0] + c12 * dl[1] + c13 * dl[2]) / det, (c12 * dl[0] + c22 * dl[1] + c23 * dl[2]) / det,
		(c13 * dl[0] + c23 * dl[1] + c33 * dl[2]) / det];
}

export class GridImex {
	constructor() {
		this.ks = [500, 500, 600];
		this.kd = [-2, -2, -2];
		this.gravity = [0, -9.81, 0];
		this.damping = -1.25;
		this.mouse = { ks: 200, kd: -1, maxForce: 100 };
		this.correctRotation = true;
		this.rotationAboutHeld = true;		// about the held particles found at init (findHeldPivot)
		this.implicitDamping = true;
		this.iterations = 20;
		this.tolerance = 0.001;
		this.strainLimit = true;
		this.maxStretch = 1.1;
		this.strainPasses = 1;
		this.friction = 0.2;
	}
	init(p, quads, spacing) {
		this.side = quads + 1;
		this.rest = [spacing, spacing * Math.SQRT2, 2 * spacing];
		const v = () => new Float64Array(3 * p.n);
		this.b = v(); this.y = v(); this.r = v(); this.d = v(); this.u = v(); this.vel = v(); this.a = v(); this.b2 = v();
		this.residual = 0;
		this.lastRotation = [0, 0, 0];
		this.heldPivot = findHeldPivot(p);
	}
	// where the corrector measures: the held particles at init, or the centre of mass
	pivot() { return this.rotationAboutHeld ? this.heldPivot : { mode: 0, point: [0, 0, 0], axis: [0, 0, 0] }; }
	// u = A w = m w + h^2 sum ks (w - w_j); 0 for a pinned particle
	multiplyA(p, h, w, u) {
		const side = this.side, h2 = h * h;
		for (let i = 0; i < p.n; i++) {
			const k3 = 3 * i;
			if (p.invMass[i] === 0) { u[k3] = u[k3 + 1] = u[k3 + 2] = 0; continue; }
			const m = p.mass[i];
			let sx = m * w[k3], sy = m * w[k3 + 1], sz = m * w[k3 + 2];
			const ci = i % side, cj = Math.floor(i / side);
			for (const [di, dj, kind] of GRID_NEIGHBOURS) {
				const ni = ci + di, nj = cj + dj;
				if (ni < 0 || nj < 0 || ni >= side || nj >= side) continue;
				const j3 = 3 * (nj * side + ni), c = h2 * this.ks[kind];
				sx += c * (w[k3] - w[j3]); sy += c * (w[k3 + 1] - w[j3 + 1]); sz += c * (w[k3 + 2] - w[j3 + 2]);
			}
			u[k3] = sx; u[k3 + 1] = sy; u[k3 + 2] = sz;
		}
	}
	// one step of h seconds. drag: { index, target } or index -1; collide(x)
	// pushes positions x = { x, y, z } out of the colliders
	step(p, h, drag, collide) {
		const n = p.n, side = this.side, g = this.gravity, { b, y, r, d, u, vel } = this;
		const dot = (a, c) => { let t = 0; for (let i = 0; i < 3 * n; i++) t += a[i] * c[i]; return t; };
		// 1. the forces at the start; 0 for a pinned particle
		for (let i = 0; i < n; i++) {
			const k3 = 3 * i;
			if (p.invMass[i] === 0) { b[k3] = b[k3 + 1] = b[k3 + 2] = 0; continue; }
			const m = p.mass[i], vx = p.vx[i], vy = p.vy[i], vz = p.vz[i];
			let fx = m * (g[0] + this.damping * vx), fy = m * (g[1] + this.damping * vy), fz = m * (g[2] + this.damping * vz);
			const ci = i % side, cj = Math.floor(i / side);
			for (const [di, dj, kind] of GRID_NEIGHBOURS) {
				const ni = ci + di, nj = cj + dj;
				if (ni < 0 || nj < 0 || ni >= side || nj >= side) continue;
				const j = nj * side + ni;
				const dx = p.x[i] - p.x[j], dy = p.y[i] - p.y[j], dz = p.z[i] - p.z[j], l = Math.hypot(dx, dy, dz);
				if (l === 0) continue;
				const kd = this.implicitDamping ? 0 : this.kd[kind];
				const sp = -this.ks[kind] * (l - this.rest[kind]) + kd * (((vx - p.vx[j]) * dx + (vy - p.vy[j]) * dy + (vz - p.vz[j]) * dz) / l);
				fx += (sp / l) * dx; fy += (sp / l) * dy; fz += (sp / l) * dz;
			}
			if (i === drag.index) {
				const f = { x: [0], y: [0], z: [0] };
				addMouseForce({ ...this.mouse, target: drag.target }, p.x[i], p.y[i], p.z[i], vx, vy, vz, f, 0);
				fx += f.x[0]; fy += f.y[0]; fz += f.z[0];
			}
			b[k3] = fx; b[k3 + 1] = fy; b[k3 + 2] = fz;
		}
		for (let i = 0; i < n; i++) { vel[3 * i] = p.vx[i]; vel[3 * i + 1] = p.vy[i]; vel[3 * i + 2] = p.vz[i]; }
		// 2. the springs' damping, exactly, group by group
		for (let dir = 0; this.implicitDamping && dir < 6; dir++) {
			const [di, dj, kind] = GRID_SPRING_DIRECTIONS[dir], k = -this.kd[kind];
			if (k <= 0) continue;
			for (let group = 0; group < 2; group++)
				for (let cj = 0; cj < side; cj++)
					for (let ci = 0; ci < side; ci++) {
						const ni = ci + di, nj = cj + dj;
						if (gridDampingGroup(dir, ci, cj) !== group || ni < 0 || nj < 0 || ni >= side || nj >= side) continue;
						const a = cj * side + ci, c = nj * side + ni, wa = p.invMass[a], wb = p.invMass[c], w = wa + wb;
						if (w <= 0) continue;
						const dx = p.x[a] - p.x[c], dy = p.y[a] - p.y[c], dz = p.z[a] - p.z[c], len = Math.hypot(dx, dy, dz);
						if (len < 1e-12) continue;
						const ux = dx / len, uy = dy / len, uz = dz / len, a3 = 3 * a, c3 = 3 * c;
						const change = ((vel[a3] - vel[c3]) * ux + (vel[a3 + 1] - vel[c3 + 1]) * uy + (vel[a3 + 2] - vel[c3 + 2]) * uz) * (Math.exp(-k * h * w) - 1);
						const sa = (wa / w) * change, sb = (wb / w) * change;
						vel[a3] += sa * ux; vel[a3 + 1] += sa * uy; vel[a3 + 2] += sa * uz;
						vel[c3] -= sb * ux; vel[c3 + 1] -= sb * uy; vel[c3 + 2] -= sb * uz;
					}
		}
		// 3. A y = f by conjugate gradients from the last y
		this.multiplyA(p, h, y, u);
		for (let i = 0; i < n; i++) if (p.invMass[i] === 0) y[3 * i] = y[3 * i + 1] = y[3 * i + 2] = 0;
		for (let i = 0; i < 3 * n; i++) { r[i] = b[i] - u[i]; d[i] = r[i]; }
		const bb = dot(b, b), stop = this.tolerance * this.tolerance * bb;
		let rr = dot(r, r);
		for (let it = 0; it < this.iterations; it++) {
			this.multiplyA(p, h, d, u);
			const dr = dot(r, r), dg = dot(d, u), db = dot(r, u), da = dot(u, u);
			rr = dr;
			if (dr <= stop || dg <= 0) continue;		// converged: the GPU's passes change nothing either
			const alpha = dr / dg, next = dr - 2 * alpha * db + alpha * alpha * da, beta = next / dr;
			for (let i = 0; i < 3 * n; i++) { y[i] += alpha * d[i]; r[i] -= alpha * u[i]; d[i] = r[i] + beta * d[i]; }
			rr = next;
		}
		this.residual = bb > 0 ? Math.sqrt(rr / bb) : 0;
		// 4. the corrector
		let xg = [0, 0, 0], w = [0, 0, 0];
		if (this.correctRotation) {
			let total = 0;
			for (let i = 0; i < n; i++) { const m = p.mass[i]; xg[0] += m * p.x[i]; xg[1] += m * p.y[i]; xg[2] += m * p.z[i]; total += m; }
			xg = xg.map((c) => c / total);
			const held = this.pivot();
			if (held.mode !== 0) xg = held.point.slice();
			const dl = [0, 0, 0], dg = [0, 0, 0], off = [0, 0, 0];
			for (let i = 0; i < n; i++) {
				if (p.invMass[i] === 0) continue;
				const m = p.mass[i], k3 = 3 * i, rx = p.x[i] - xg[0], ry = p.y[i] - xg[1], rz = p.z[i] - xg[2];
				const gx = h * (m * y[k3] - b[k3]), gy = h * (m * y[k3 + 1] - b[k3 + 1]), gz = h * (m * y[k3 + 2] - b[k3 + 2]);
				dl[0] += ry * gz - rz * gy; dl[1] += rz * gx - rx * gz; dl[2] += rx * gy - ry * gx;
				const r2 = rx * rx + ry * ry + rz * rz;
				dg[0] += m * (r2 - rx * rx); dg[1] += m * (r2 - ry * ry); dg[2] += m * (r2 - rz * rz);
				off[0] += m * -rx * ry; off[1] += m * -rx * rz; off[2] += m * -ry * rz;
			}
			// w = I^-1 dL (or about the held line, or none), I = [[dg0, off0, off1], [off0, dg1, off2], [off1, off2, dg2]]
			w = correctorRotation(held, [dg[0], dg[1], dg[2], off[0], off[1], off[2]], dl);
		}
		this.lastRotation = w;
		// 5. the velocities and positions
		for (let i = 0; i < n; i++) {
			const k3 = 3 * i;
			if (p.invMass[i] === 0) {
				vel[k3] = vel[k3 + 1] = vel[k3 + 2] = 0;
				if (i === drag.index) [p.x[i], p.y[i], p.z[i]] = drag.target;
				continue;
			}
			const rx = p.x[i] - xg[0], ry = p.y[i] - xg[1], rz = p.z[i] - xg[2];
			const vx = vel[k3] + h * y[k3] - (w[1] * rz - w[2] * ry);
			const vy = vel[k3 + 1] + h * y[k3 + 1] - (w[2] * rx - w[0] * rz);
			const vz = vel[k3 + 2] + h * y[k3 + 2] - (w[0] * ry - w[1] * rx);
			vel[k3] = vx; vel[k3 + 1] = vy; vel[k3 + 2] = vz;
			p.x[i] += h * vx; p.y[i] += h * vy; p.z[i] += h * vz;
		}
		gridEndStep(p, side, this.rest, h, collide, this.friction, this.strainLimit, this.maxStretch, this.strainPasses, vel, this.a, this.b2);
		for (let i = 0; i < n; i++) { p.vx[i] = vel[3 * i]; p.vy[i] = vel[3 * i + 1]; p.vz[i] = vel[3 * i + 2]; }
	}
}

// ---------------------------------------------------------------- XPBD on the grid (GPU)
// Extended position based dynamics (Macklin, Mueller and Chentanez, MIG 2016;
// "Small Steps", Macklin et al., SCA 2019) on the grid's springs as fragment
// shaders compute it: the CPU version of gpu_method.js's GpuXpbd, operation
// for operation (opencloth::GridXpbd in C++, whose header has the
// equations): Verlet's prediction x' = x + (h / hLast) (x - xPrev) + g h^2,
// then 'iterations' times the springs (compliance 1/ks, damping -kd/ks) in
// 12 groups that share no particle (or all at once, 'jacobi', under-relaxed),
// the mouse (a zero-length spring constraint, |lambda| / h^2 <= maxForce) and
// the colliders.
export class GridXpbd {
	constructor() {
		this.ks = [500, 500, 600];
		this.kd = [-0.25, -0.25, -0.25];
		this.gravity = [0, -9.81, 0];
		this.mouse = { ks: 200, kd: -1, maxForce: 100 };
		this.iterations = 2;
		this.jacobi = false;
		this.relaxation = 0.25;
	}
	init(p, quads, spacing) {
		this.side = quads + 1;
		this.rest = [spacing, spacing * Math.SQRT2, 2 * spacing];
		this.start = { x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z) };		// at rest: xPrev = x
		this.sum = new Float64Array(3 * p.n);
		this.lambda = new Float64Array(6 * p.n);
		this.lastH = 0;
	}
	alpha(kind, h) { return 1 / (this.ks[kind] * h * h); }
	gamma(kind, h) { return -this.kd[kind] / (this.ks[kind] * h); }
	// spring a -> b of 'kind': [dlambda, nx, ny, nz], dlambda 0 if it has no length or no free end
	solve(p, a, b, kind, h, lambda) {
		const wa = p.invMass[a], wb = p.invMass[b], st = this.start;
		const dx = p.x[a] - p.x[b], dy = p.y[a] - p.y[b], dz = p.z[a] - p.z[b], l = Math.hypot(dx, dy, dz);
		if (!(l > 1e-9) || wa + wb <= 0) return [0, 0, 0, 0];
		const nx = dx / l, ny = dy / l, nz = dz / l, alpha = this.alpha(kind, h), gamma = this.gamma(kind, h);
		const drift = nx * ((p.x[a] - st.x[a]) - (p.x[b] - st.x[b])) + ny * ((p.y[a] - st.y[a]) - (p.y[b] - st.y[b])) + nz * ((p.z[a] - st.z[a]) - (p.z[b] - st.z[b]));
		return [(-(l - this.rest[kind]) - alpha * lambda - gamma * drift) / ((1 + gamma) * (wa + wb) + alpha), nx, ny, nz];
	}
	// one step of h seconds. drag: { index, target } or index -1; collide(x)
	// pushes positions x = { x, y, z } out of the colliders
	step(p, h, drag, collide) {
		const n = p.n, side = this.side, g = this.gravity, st = this.start;
		// 1. predict (pbd/integrate.frag with damping h / hLast)
		const ratio = this.lastH > 0 ? h / this.lastH : 1;
		for (let i = 0; i < n; i++) {
			const x = p.x[i], y = p.y[i], z = p.z[i];
			if (p.invMass[i] !== 0) {
				p.x[i] = x + ratio * (x - st.x[i]) + g[0] * h * h;
				p.y[i] = y + ratio * (y - st.y[i]) + g[1] * h * h;
				p.z[i] = z + ratio * (z - st.z[i]) + g[2] * h * h;
			} else if (i === drag.index) {
				[p.x[i], p.y[i], p.z[i]] = drag.target;		// a pinned particle follows the mouse
			}
			st.x[i] = x; st.y[i] = y; st.z[i] = z;
		}
		this.lastH = h;
		this.lambda.fill(0);
		let lambdaMouse = 0;
		const on = this.ks.map((k) => k > 0), lambda = this.lambda;
		const move = (i, s) => { p.x[i] += s[0]; p.y[i] += s[1]; p.z[i] += s[2]; };
		for (let it = 0; it < this.iterations; it++) {
			if (!this.jacobi) {
				// 2. group by group (xpbd/group.frag, one pass each)
				for (let dir = 0; dir < 6; dir++) {
					const [di, dj, kind] = GRID_SPRING_DIRECTIONS[dir];
					if (!on[kind]) continue;
					for (let group = 0; group < 2; group++)
						for (let cj = 0; cj < side; cj++)
							for (let ci = 0; ci < side; ci++) {
								const ni = ci + di, nj = cj + dj;
								if (gridDampingGroup(dir, ci, cj) !== group || ni < 0 || nj < 0 || ni >= side || nj >= side) continue;
								const a = cj * side + ci, b = nj * side + ni, k = 6 * a + dir;
								const [dl, nx, ny, nz] = this.solve(p, a, b, kind, h, lambda[k]);
								if (dl === 0) continue;
								const sa = p.invMass[a] * dl, sb = -p.invMass[b] * dl;
								move(a, [sa * nx, sa * ny, sa * nz]);
								move(b, [sb * nx, sb * ny, sb * nz]);
								lambda[k] += dl;
							}
				}
			} else {
				// 2. all at once (xpbd/jacobi.frag): every dlambda from the iteration's start
				const sum = this.sum, next = Float64Array.from(lambda);
				sum.fill(0);
				for (let cj = 0; cj < side; cj++)
					for (let ci = 0; ci < side; ci++)
						for (let dir = 0; dir < 6; dir++) {
							const [di, dj, kind] = GRID_SPRING_DIRECTIONS[dir], ni = ci + di, nj = cj + dj;
							if (!on[kind] || ni < 0 || nj < 0 || ni >= side || nj >= side) continue;
							const a = cj * side + ci, b = nj * side + ni, k = 6 * a + dir;
							const [dl, nx, ny, nz] = this.solve(p, a, b, kind, h, lambda[k]);
							if (dl === 0) continue;
							const sa = p.invMass[a] * dl, sb = p.invMass[b] * dl;
							sum[3 * a] += sa * nx; sum[3 * a + 1] += sa * ny; sum[3 * a + 2] += sa * nz;
							sum[3 * b] -= sb * nx; sum[3 * b + 1] -= sb * ny; sum[3 * b + 2] -= sb * nz;
							next[k] += this.relaxation * dl;
						}
				lambda.set(next);
				const r = this.relaxation;
				for (let i = 0; i < n; i++) move(i, [r * sum[3 * i], r * sum[3 * i + 1], r * sum[3 * i + 2]]);
			}
			// the mouse (XpbdSolver's): a zero-length spring, |lambda| / h^2 <= maxForce
			const m = drag.index;
			if (m >= 0 && m < n && p.invMass[m] > 0) {
				const t = drag.target, dx = p.x[m] - t[0], dy = p.y[m] - t[1], dz = p.z[m] - t[2], len = Math.hypot(dx, dy, dz);
				if (len > 1e-9) {
					const alpha = (this.mouse.ks > 0 ? 1 / this.mouse.ks : 0) / (h * h), w = p.invMass[m], limit = this.mouse.maxForce * h * h;
					const next = Math.max(-limit, Math.min(limit, lambdaMouse + (-len - alpha * lambdaMouse) / (w + alpha)));
					const s = (w * (next - lambdaMouse)) / len;
					move(m, [s * dx, s * dy, s * dz]);
					lambdaMouse = next;
				}
			}
			collide(p);
		}
		for (let i = 0; i < n; i++) {
			p.vx[i] = (p.x[i] - st.x[i]) / h; p.vy[i] = (p.y[i] - st.y[i]) / h; p.vz[i] = (p.z[i] - st.z[i]) / h;
		}
	}
}

// ---------------------------------------------------------------- the grid's triangles (GPU)
// The triangles of the GPU methods' grids (opencloth/grid_triangles.h, and
// shaders/common/triangles.glsl): grids of 'columns' x 'rows' particles one
// above the other, each quad split along alternating diagonals. The quad of
// particle (i, j) (j within its grid) whose first corner has the column and
// row parities (pi, pj), its triangle t's corners in MakeGrid's order:
// [whether the triangle holds the particle, the corners (null: no such quad)]
export function gridGroupTriangle(columns, rows, i, j, layer, pi, pj, t) {
	const qi = i % 2 === pi ? i : i - 1, qj = j % 2 === pj ? j : j - 1;
	if (qi < 0 || qj < 0 || qi + 1 >= columns || qj + 1 >= rows) return [false, null];
	const k = (layer * rows + qj) * columns + qi, i0 = k, i1 = k + 1, i2 = k + columns, i3 = i2 + 1;
	const c = (qi + qj) % 2 !== 0 ? (t === 0 ? [i0, i2, i1] : [i1, i2, i3]) : (t === 0 ? [i0, i2, i3] : [i0, i3, i1]);
	const me = (layer * rows + j) * columns + i;
	return [c.includes(me), c];
}
// each quad's two triangles' rest shape (stvkRest, from the positions), at
// the quad's first corner k: tri[8 k + 4 t ..] its triangle t's Dm^-1 ([0][0],
// [0][1], [1][0], [1][1]), area[2 k + t] its area; 0 where there is none
// (opencloth::GridTriangleRests): GPU PD's, VBD's and Corotated FEM's textures
export function gridTriangleRests(p, columns, rows, layers) {
	const tri = new Float64Array(8 * p.n), area = new Float64Array(2 * p.n), P = (i) => [p.x[i], p.y[i], p.z[i]];
	for (let layer = 0; layer < layers; layer++)
		for (let j = 0; j + 1 < rows; j++)
			for (let i = 0; i + 1 < columns; i++)
				for (let t = 0; t < 2; t++) {
					const c = gridGroupTriangle(columns, rows, i, j, layer, i % 2, j % 2, t)[1], r = stvkRest(c.map(P));
					if (!r) continue;
					const k = (layer * rows + j) * columns + i;
					tri.set([r.dinv[0][0], r.dinv[0][1], r.dinv[1][0], r.dinv[1][1]], 8 * k + 4 * t);
					area[2 * k + t] = r.size;
				}
	return { tri, area };
}

// ---------------------------------------------------------------- projective dynamics on the grid (GPU)
// Projective dynamics (Liu et al. 2013; Bouaziz et al. 2014) as fragment
// shaders compute it, the global step by one Jacobi sweep an iteration with
// Chebyshev acceleration (Wang 2015): the CPU version of gpu_method.js's
// GpuPd, operation for operation (opencloth::GridPd in C++, whose header has
// the equations). The springs (material 0) or each triangle's strain with the
// bending springs (1); y from Verlet's velocity, gravity and the mouse's
// force; 'iterations' passes of b, A_ii, x^ = y + (b - sum A_il (x_l - y_l)) /
// A_ii and x^(k+1) = omega (x^ - x^(k-1)) + x^(k-1); then the colliders.
export class GridPd {
	constructor() {
		this.material = 0;
		this.ks = [500, 500, 600];		// the springs' (N/m), PD's
		this.mu = lameFromYoung(1000, 0.3, true).mu;		// the strain's (N/m), PD's cloth
		this.gravity = [0, -9.81, 0];
		this.mouse = { ks: 200, kd: -1, maxForce: 100 };
		this.iterations = 10;
		this.rho = 0;					// 0: jacobiRadius(), < 0: none
		this.chebyshevDelay = 4;
	}
	springWeight(kind) {
		if (this.material === 1 && kind !== 2) return 0;
		return this.ks[kind] > 0 ? this.ks[kind] : 0;
	}
	triangleWeight() { return this.material === 1 ? 2 * this.mu : 0; }
	static omega(it, delay, rho, last) {
		const k = it - delay;
		if (!(rho > 0) || k < 0) return 1;
		return k === 0 ? 2 / (2 - rho * rho) : 4 / (4 - rho * rho * last);
	}
	init(p, columns, rows, layers, spacing) {
		Object.assign(this, { columns, rows, layers });
		this.rest = [spacing, spacing * Math.SQRT2, 2 * spacing];
		const n = p.n;
		({ tri: this.tri, area: this.area } = gridTriangleRests(p, columns, rows, layers));
		this.start = { x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z) };
		this.lastH = 0;
	}
	// go on from the particles' positions and velocities, the last step h long
	restart(p, h) {
		for (let i = 0; i < p.n; i++) { this.start.x[i] = p.x[i] - h * p.vx[i]; this.start.y[i] = p.y[i] - h * p.vy[i]; this.start.z[i] = p.z[i] - h * p.vz[i]; }
		this.lastH = h;
	}
	// the triangle t of the quad whose first corner holds (ci, cj): [weight, rows c_m of F's columns, corners] or null
	triangleOf(ci, cj, layer, g) {
		const C = this.columns, R = this.rows, pi = (g >> 1) % 2, pj = g >> 2, t = g % 2;
		const [holds, c] = gridGroupTriangle(C, R, ci, cj, layer, pi, pj, t);
		if (!holds) return null;
		const qi = ci % 2 === pi ? ci : ci - 1, qj = cj % 2 === pj ? cj : cj - 1, qk = (layer * R + qj) * C + qi;
		const w = this.triangleWeight() * this.area[2 * qk + t], d = this.tri.subarray(8 * qk + 4 * t, 8 * qk + 4 * t + 4);
		return [w, [[-(d[0] + d[2]), -(d[1] + d[3])], [d[0], d[1]], [d[2], d[3]]], c];
	}
	// a bound on the Jacobi sweep's spectral radius (Gershgorin's, at most 0.99)
	jacobiRadius(p, h) {
		const C = this.columns, R = this.rows;
		let most = 0;
		for (let layer = 0; layer < this.layers; layer++)
			for (let cj = 0; cj < R; cj++)
				for (let ci = 0; ci < C; ci++) {
					const i = (layer * R + cj) * C + ci;
					if (!(p.invMass[i] > 0)) continue;
					let diag = p.mass[i] / (h * h), sum = 0;
					for (const [di, dj, kind] of GRID_NEIGHBOURS) {
						const ni = ci + di, nj = cj + dj, w = this.springWeight(kind);
						if (!(w > 0) || ni < 0 || nj < 0 || ni >= C || nj >= R) continue;
						diag += w;
						if (p.invMass[(layer * R + nj) * C + ni] > 0) sum += w;
					}
					if (this.triangleWeight() > 0)
						for (let g = 0; g < 8; g++) {
							const tr = this.triangleOf(ci, cj, layer, g);
							if (!tr) continue;
							const [w, cc, c] = tr, o = c[0] === i ? 0 : c[1] === i ? 1 : 2;
							diag += w * (cc[o][0] * cc[o][0] + cc[o][1] * cc[o][1]);
							for (let m = 0; m < 3; m++)
								if (m !== o && p.invMass[c[m]] > 0) sum += Math.abs(w * (cc[o][0] * cc[m][0] + cc[o][1] * cc[m][1]));
						}
					most = Math.max(most, sum / diag);
				}
		return Math.min(most, 0.99);
	}
	radius(p, h) { return this.rho > 0 ? this.rho : this.rho < 0 ? 0 : this.jacobiRadius(p, h); }
	// particle i's Jacobi update x^_i from the iterate x (arrays of [x, y, z]) and y
	sweep(p, x, y, ci, cj, layer, h) {
		const C = this.columns, R = this.rows, i = (layer * R + cj) * C + ci, xi = x[i], yi = y[i];
		let diag = p.mass[i] / (h * h), b = [0, 0, 0], off = [0, 0, 0];
		for (const [di, dj, kind] of GRID_NEIGHBOURS) {
			const ni = ci + di, nj = cj + dj, w = this.springWeight(kind);
			if (!(w > 0) || ni < 0 || nj < 0 || ni >= C || nj >= R) continue;
			const l = (layer * R + nj) * C + ni, d = v3.sub(xi, x[l]), len = v3.len(d);
			const target = len > 1e-12 ? v3.scale(d, this.rest[kind] / len) : [0, 0, 0];
			b = v3.add(b, v3.scale(v3.sub(target, v3.sub(yi, y[l])), w));
			diag += w;
			if (p.invMass[l] > 0) off = v3.sub(off, v3.scale(v3.sub(x[l], y[l]), w));
		}
		if (this.triangleWeight() > 0)
			for (let g = 0; g < 8; g++) {
				const tr = this.triangleOf(ci, cj, layer, g);
				if (!tr || !(tr[0] > 0)) continue;
				const [w, cc, c] = tr, f = [[0, 0, 0], [0, 0, 0]], fy = [[0, 0, 0], [0, 0, 0]];
				for (let j = 0; j < 2; j++)
					for (let m = 0; m < 3; m++) { f[j] = v3.add(f[j], v3.scale(x[c[m]], cc[m][j])); fy[j] = v3.add(fy[j], v3.scale(y[c[m]], cc[m][j])); }
				const r = polarRotation2(f[0], f[1]), o = c[0] === i ? 0 : c[1] === i ? 1 : 2;
				let sum = [0, 0, 0];
				for (let j = 0; j < 2; j++) sum = v3.add(sum, v3.scale(v3.sub(r[j], fy[j]), cc[o][j]));
				b = v3.add(b, v3.scale(sum, w));
				diag += w * (cc[o][0] * cc[o][0] + cc[o][1] * cc[o][1]);
				for (let m = 0; m < 3; m++)
					if (m !== o && p.invMass[c[m]] > 0) off = v3.add(off, v3.scale(v3.sub(x[c[m]], y[c[m]]), w * (cc[o][0] * cc[m][0] + cc[o][1] * cc[m][1])));
			}
		return v3.add(yi, v3.scale(v3.sub(b, off), 1 / diag));
	}
	// one step of h seconds. drag: { index, target } or index -1; collide(x) pushes x = { x, y, z } out of the colliders
	step(p, h, drag, collide) {
		const n = p.n, st = this.start, g = this.gravity, ratio = this.lastH > 0 ? h / this.lastH : 1;
		const y = new Array(n);
		for (let i = 0; i < n; i++) {
			const x = [p.x[i], p.y[i], p.z[i]], s0 = [st.x[i], st.y[i], st.z[i]];
			let yi = x;
			if (p.invMass[i] !== 0) {
				let a = g.slice();
				if (i === drag.index) {
					const v = v3.scale(v3.sub(x, s0), ratio / h), d = v3.sub(x, drag.target), len = v3.len(d);
					if (len >= 1e-6) {		// MouseSpring::Force
						const dir = v3.scale(d, 1 / len), m = this.mouse, stretch = Math.min(len, m.maxForce / m.ks);
						a = v3.add(a, v3.scale(dir, (-m.ks * stretch + m.kd * v3.dot(v, dir)) * p.invMass[i]));
					}
				}
				yi = v3.add(x, v3.add(v3.scale(v3.sub(x, s0), ratio), v3.scale(a, h * h)));
			} else if (i === drag.index) {
				yi = drag.target.slice();
			}
			st.x[i] = x[0]; st.y[i] = x[1]; st.z[i] = x[2];
			y[i] = yi;
		}
		this.lastH = h;
		let x = y.map((v) => v.slice()), prev = y.map((v) => v.slice());
		const rho = this.radius(p, h);
		let omega = 1;
		for (let it = 0, count = Math.max(1, this.iterations); it < count; it++) {
			omega = GridPd.omega(it, this.chebyshevDelay, rho, omega);
			const next = new Array(n);
			for (let layer = 0; layer < this.layers; layer++)
				for (let cj = 0; cj < this.rows; cj++)
					for (let ci = 0; ci < this.columns; ci++) {
						const i = (layer * this.rows + cj) * this.columns + ci;
						if (!(p.invMass[i] > 0)) { next[i] = y[i]; continue; }
						const xh = this.sweep(p, x, y, ci, cj, layer, h);
						next[i] = v3.add(v3.scale(v3.sub(xh, prev[i]), omega), prev[i]);
					}
			prev = x;
			x = next;
		}
		for (let i = 0; i < n; i++) { p.x[i] = x[i][0]; p.y[i] = x[i][1]; p.z[i] = x[i][2]; }
		collide(p);
		for (let i = 0; i < n; i++) {
			p.vx[i] = (p.x[i] - st.x[i]) / h; p.vy[i] = (p.y[i] - st.y[i]) / h; p.vz[i] = (p.z[i] - st.z[i]) / h;
		}
	}
}

// ---------------------------------------------------------------- vertex block descent on the grid (GPU)
// Vertex block descent (Chen et al. 2024) as fragment shaders compute it: the
// CPU version of gpu_method.js's GpuVbd, operation for operation
// (opencloth::GridVbd in C++, whose header has the steps): the particles in
// five colours ((i + 2 j) mod 5), each moved by a Newton step on its 3 x 3
// block (VbdSolver.updateVertex's terms: the springs or the StVK triangles
// with the bending springs, their damping, the mouse, a penalty contact found
// at y with smoothed friction); y from Verlet's velocity and gravity, the
// initial guess y; the colliders after the iterations. With 'augmented', AVBD
// (Giles, Diaz and Yuksel 2025) as GPU AVBD: each particle's 6 springs' (to
// (1,0), (0,1), (1,1), (1,-1), (2,0), (0,2)) penalty k, multiplier and error at
// the start, its contact's state; warm started after the contacts, the dual
// step after each iteration (shaders/vbd/avbd_springs.frag, avbd_contacts.frag).
const VBD_SLOTS = [[1, 0, 0], [0, 1, 0], [1, 1, 1], [1, -1, 1], [2, 0, 2], [0, 2, 2]];
const VBD_SLOT_OF = [0, 1, 0, 1, 3, 2, 3, 2, 4, 5, 4, 5];
const VBD_OWNED_BY = [true, false, false, true, true, false, false, true, true, false, false, true];
export class GridVbd {
	constructor() {
		this.material = 0;
		this.ks = [500, 500, 600];
		this.kd = [-0.25, -0.25, -0.25];	// VBD's
		this.lame = lameFromYoung(1000, 0.3, true);
		this.triangleBeta = 0.0005;
		this.gravity = [0, -9.81, 0];
		this.mouse = { ks: 200, kd: -1, maxForce: 100 };
		this.iterations = 2;
		this.contactStiffness = 1e4;
		this.frictionEpsilon = 0.01;
		this.friction = 0;
		this.projectHessians = true;
		this.augmented = false;
		this.hard = true;		// AVBD: the structural and shear springs hard
		this.avbd = { alpha: 0.9, beta: 10, gamma: 0.99, kStart: 1, kMax: 1e9 };		// VbdSolver's
	}
	static colour(i, j) { return (i + 2 * j) % 5; }
	springKs(kind) { return this.material === 1 && kind !== 2 ? 0 : Math.max(this.ks[kind], 0); }
	springBeta(kind) {
		const ks = this.springKs(kind);
		if (!(ks > 0)) return 0;
		return this.material === 1 ? this.triangleBeta : -this.kd[kind] / ks;
	}
	init(p, columns, rows, layers, spacing) {
		Object.assign(this, { columns, rows, layers });
		this.rest = [spacing, spacing * Math.SQRT2, 2 * spacing];
		const n = p.n;
		this.start = Array.from({ length: n }, (_, i) => [p.x[i], p.y[i], p.z[i]]);
		this.y = this.start.map((v) => v.slice());
		this.contacts = new Array(n).fill(null);
		this.springK = new Float64Array(6 * n);
		this.springLambda = new Float64Array(6 * n);
		this.springC0 = new Float64Array(6 * n);
		this.contactState = Array.from({ length: n }, () => ({ kn: 0, ln: 0, kt: 0, c0: 0, lt: [0, 0, 0] }));
		this.lastH = 0;
		// each quad's triangles' rest shape, as core.GridPd's (and GPU PD's textures)
		({ tri: this.tri, area: this.area } = gridTriangleRests(p, columns, rows, layers));
	}
	// particle (ci, cj) of grid 'layer' moved by its Newton step (vbd/solve.frag)
	update(p, x, ci, cj, layer, h, drag) {
		const C = this.columns, R = this.rows, i = (layer * R + cj) * C + ci, xi = x[i], st = this.start, dx = v3.sub(xi, st[i]);
		const inertia = p.mass[i] / (h * h);
		let f = v3.scale(v3.sub(xi, this.y[i]), -inertia);
		const H = [inertia, 0, 0, 0, inertia, 0, 0, 0, inertia];
		const addH = (m, s = 1) => { for (let k = 0; k < 9; k++) H[k] += s * m[k]; };
		const outer = (a, b) => [a[0] * b[0], a[0] * b[1], a[0] * b[2], a[1] * b[0], a[1] * b[1], a[1] * b[2], a[2] * b[0], a[2] * b[1], a[2] * b[2]];
		const mulv = (m, v) => [m[0] * v[0] + m[1] * v[1] + m[2] * v[2], m[3] * v[0] + m[4] * v[1] + m[5] * v[2], m[6] * v[0] + m[7] * v[1] + m[8] * v[2]];
		const I = [1, 0, 0, 0, 1, 0, 0, 0, 1];
		for (let k = 0; k < 12; k++) {		// the springs
			const [di, dj, kind] = GRID_NEIGHBOURS[k];
			const ni = ci + di, nj = cj + dj, ks = this.springKs(kind);
			if (!(ks > 0) || ni < 0 || nj < 0 || ni >= C || nj >= R) continue;
			const o = (layer * R + nj) * C + ni, u = v3.sub(xi, x[o]), l = v3.len(u);
			if (!(l > 1e-12)) continue;
			const n = v3.scale(u, 1 / l), nn = outer(n, n), rest = this.rest[kind];
			let kSpring = ks;
			if (this.augmented) {		// AVBD: the spring's state, in its owner's slot
				const slot = (VBD_OWNED_BY[k] ? i : o) * 6 + VBD_SLOT_OF[k];
				if (this.hard && kind < 2) {		// C = l - rest - alpha C_start, pulling only, no damping
					if (!(l > 1e-9)) continue;
					const kh = this.springK[slot], lam = kh * (l - rest - this.avbd.alpha * this.springC0[slot]) + this.springLambda[slot];
					if (!(lam > 0)) continue;
					f = v3.sub(f, v3.scale(n, lam));
					addH(nn, kh);
					const geo = Math.abs(lam) / l;
					H[0] += geo * Math.sqrt(Math.max(0, 1 - n[0] * n[0]));
					H[4] += geo * Math.sqrt(Math.max(0, 1 - n[1] * n[1]));
					H[8] += geo * Math.sqrt(Math.max(0, 1 - n[2] * n[2]));
					continue;
				}
				kSpring = this.springK[slot];		// ramped up to ks
			}
			f = v3.sub(f, v3.scale(n, kSpring * (l - rest)));
			if (l >= 1e-6) { const t = Math.max(1 - rest / l, 0); for (let q = 0; q < 9; q++) H[q] += kSpring * (nn[q] + t * (I[q] - nn[q])); }
			const beta = this.springBeta(kind);
			if (beta > 0) {
				const damp = nn.map((v) => ks * v);
				f = v3.sub(f, v3.scale(mulv(damp, v3.sub(dx, v3.sub(x[o], st[o]))), beta / h));
				addH(damp, beta / h);
			}
		}
		if (this.material === 1)
			for (let g = 0; g < 8; g++) {		// the StVK triangles holding the particle
				const pi = (g >> 1) % 2, pj = g >> 2, t = g % 2;
				const [holds, c] = gridGroupTriangle(C, R, ci, cj, layer, pi, pj, t);
				if (!holds) continue;
				const qi = ci % 2 === pi ? ci : ci - 1, qj = cj % 2 === pj ? cj : cj - 1, qk = (layer * R + qj) * C + qi;
				const area = this.area[2 * qk + t];
				if (!(area > 0)) continue;
				const d = this.tri.subarray(8 * qk + 4 * t, 8 * qk + 4 * t + 4), rest = { k: 2, dinv: [[d[0], d[1]], [d[2], d[3]]], size: area };
				const damped = this.triangleBeta > 0, o = c.indexOf(i);
				let { g: g3, h: he, damp, dampDx } = stvkVertex(rest, this.lame.mu, this.lame.lambda, c.map((j) => x[j]), o, damped ? c.map((j) => v3.sub(x[j], st[j])) : null);
				if (this.projectHessians) he = projectPositiveSemidefinite(he);
				f = v3.sub(f, g3);
				addH(he);
				if (damped) { f = v3.sub(f, v3.scale(dampDx, this.triangleBeta / h)); addH(damp, this.triangleBeta / h); }
			}
		if (i === drag.index) {		// the mouse: a zero-length spring, its force at most maxForce
			const d = v3.sub(xi, drag.target), l = v3.len(d), m = this.mouse;
			if (m.ks * l <= m.maxForce) { f = v3.sub(f, v3.scale(d, m.ks)); addH(I, m.ks); }
			else { const nrm = v3.scale(d, 1 / l); f = v3.sub(f, v3.scale(nrm, m.maxForce)); addH(I.map((v, k) => v - outer(nrm, nrm)[k]), m.maxForce / l); }
		}
		const ct = this.contacts[i], cs = this.contactState[i];
		if (this.augmented) {
			if (cs.kn > 0) {		// AVBD: a hard inequality C = n . (x - target) - alpha C_start >= 0
				const ln = cs.kn * (v3.dot(ct.n, v3.sub(xi, ct.target)) - this.avbd.alpha * cs.c0) + cs.ln;
				if (ln < 0) {		// pushing
					const nn = outer(ct.n, ct.n), tangent = I.map((v, q) => v - nn[q]);
					f = v3.sub(f, v3.scale(ct.n, ln));
					addH(nn, cs.kn);
					if (this.friction > 0) {		// on the sliding, lambda_t in the cone
						const u = mulv(tangent, dx);		// the surface still
						let lt = v3.add(v3.scale(u, cs.kt), cs.lt), kt = cs.kt;
						const bound = -this.friction * ln, l = v3.len(lt);
						if (l > bound) {		// sliding: on the cone, the secant stiffness (eq. 14)
							lt = v3.scale(lt, bound / l);
							const ul = v3.len(u);
							kt = ul > 1e-12 ? Math.min(cs.kt, bound / ul) : cs.kt;
						}
						f = v3.sub(f, lt);
						addH(tangent, kt);
					}
				}
			}
		} else if (ct) {		// its contact: a penalty energy with friction
			const depth = v3.dot(ct.n, v3.sub(ct.target, xi));
			if (depth > 0) {
				const lambda = this.contactStiffness * depth, nn = outer(ct.n, ct.n), tangent = I.map((v, k) => v - nn[k]);
				f = v3.add(f, v3.scale(ct.n, lambda));
				addH(nn, this.contactStiffness);
				if (this.friction > 0) {
					const u = mulv(tangent, dx), ul = v3.len(u), eps = this.frictionEpsilon * h;
					const k = this.friction * lambda * (ul >= eps ? 1 / ul : 2 / eps - ul / (eps * eps));
					f = v3.sub(f, v3.scale(u, k));
					addH(tangent, k);
				}
			}
		}
		const c00 = H[4] * H[8] - H[5] * H[7], c01 = H[5] * H[6] - H[3] * H[8], c02 = H[3] * H[7] - H[4] * H[6];
		const det = H[0] * c00 + H[1] * c01 + H[2] * c02;
		if (!(Math.abs(det) > 1e-20 * inertia * inertia * inertia)) return;
		const c10 = H[2] * H[7] - H[1] * H[8], c11 = H[0] * H[8] - H[2] * H[6], c12 = H[1] * H[6] - H[0] * H[7];
		const c20 = H[1] * H[5] - H[2] * H[4], c21 = H[2] * H[3] - H[0] * H[5], c22 = H[0] * H[4] - H[1] * H[3];
		x[i] = [xi[0] + (c00 * f[0] + c10 * f[1] + c20 * f[2]) / det, xi[1] + (c01 * f[0] + c11 * f[1] + c21 * f[2]) / det,
			xi[2] + (c02 * f[0] + c12 * f[1] + c22 * f[2]) / det];
	}
	// one step of h seconds. drag: { index, target } or index -1; collide(x) pushes x = { x, y, z } out of the colliders
	// AVBD: the springs' warm start (warm, at x_t) or dual step (vbd/avbd_springs.frag)
	springState(p, x, h, warm) {
		const C = this.columns, R = this.rows, a = this.avbd;
		for (let layer = 0; layer < this.layers; layer++)
			for (let cj = 0; cj < R; cj++)
				for (let ci = 0; ci < C; ci++) {
					const i = (layer * R + cj) * C + ci;
					for (let s = 0; s < 6; s++) {
						const slot = 6 * i + s, [di, dj, kind] = VBD_SLOTS[s], ni = ci + di, nj = cj + dj, ks = this.springKs(kind);
						if (warm) this.springC0[slot] = 0;
						if (!(ks > 0) || ni < 0 || nj < 0 || ni >= C || nj >= R) {
							this.springK[slot] = this.springLambda[slot] = 0;
							continue;
						}
						const o = (layer * R + nj) * C + ni, l = v3.len(v3.sub(x[i], x[o])), isHard = this.hard && kind < 2;
						let k = this.springK[slot], lk = 0;
						if (warm) {
							const k0 = a.kStart * 0.5 * (p.mass[i] + p.mass[o]) / (h * h);
							if (isHard) {
								lk = a.alpha * a.gamma * this.springLambda[slot];
								k = Math.min(a.kMax, Math.max(a.gamma * k, k0));
								this.springC0[slot] = l - this.rest[kind];
							} else {
								k = Math.min(ks, Math.max(a.gamma * k, k0));
							}
						} else if (isHard) {
							const c = l - this.rest[kind] - a.alpha * this.springC0[slot], lnew = k * c + this.springLambda[slot];
							lk = Math.max(0, lnew);
							if (lnew > 0) k = Math.min(a.kMax, k + a.beta * Math.abs(c));
						} else if (k < ks) {
							k = Math.min(ks, k + a.beta * Math.abs(l - this.rest[kind]));
						}
						this.springK[slot] = k;
						this.springLambda[slot] = lk;
					}
				}
	}
	// AVBD: each particle's contact's warm start or dual step (vbd/avbd_contacts.frag)
	contactStates(p, x, h, warm) {
		const a = this.avbd;
		for (let i = 0; i < p.n; i++) {
			const cs = this.contactState[i], ct = this.contacts[i];
			if (warm) {
				if (!ct) { Object.assign(cs, { kn: 0, ln: 0, kt: 0, c0: 0, lt: [0, 0, 0] }); continue; }
				const k0 = a.kStart * p.mass[i] / (h * h);
				if (cs.kn > 0) Object.assign(cs, { kn: Math.max(a.gamma * cs.kn, k0), ln: a.gamma * cs.ln, kt: Math.max(a.gamma * cs.kt, k0), lt: v3.scale(cs.lt, a.gamma) });
				else Object.assign(cs, { kn: k0, ln: 0, kt: k0, lt: [0, 0, 0] });
				cs.c0 = Math.min(0, v3.dot(ct.n, v3.sub(this.start[i], ct.target)));
				continue;
			}
			if (!(cs.kn > 0)) continue;
			const cn = v3.dot(ct.n, v3.sub(x[i], ct.target)) - a.alpha * cs.c0, ln = cs.kn * cn + cs.ln;
			cs.ln = Math.min(0, ln);
			if (ln < 0) cs.kn = Math.min(a.kMax, cs.kn + a.beta * Math.abs(cn));
			if (!(this.friction > 0)) continue;
			const d = v3.sub(x[i], this.start[i]), u = v3.sub(d, v3.scale(ct.n, v3.dot(ct.n, d)));		// the surface still
			let lt = v3.add(v3.scale(u, cs.kt), cs.lt);
			const bound = -this.friction * cs.ln, l = v3.len(lt);
			if (l > bound) lt = l > 0 ? v3.scale(lt, bound / l) : [0, 0, 0];		// sliding: on the cone
			else cs.kt = Math.min(a.kMax, cs.kt + a.beta * v3.len(u));		// sticking
			cs.lt = lt;
		}
	}
	step(p, h, drag, collide) {
		const n = p.n, st = this.start, g = this.gravity, ratio = this.lastH > 0 ? h / this.lastH : 1;
		for (let i = 0; i < n; i++) {
			const x = [p.x[i], p.y[i], p.z[i]];
			let y = x;
			if (p.invMass[i] !== 0) y = v3.add(x, v3.add(v3.scale(v3.sub(x, st[i]), ratio), v3.scale(g, h * h)));
			else if (i === drag.index) y = drag.target.slice();
			st[i] = x;
			this.y[i] = y;
		}
		this.lastH = h;
		// the contacts at y: y pushed out
		const c = { x: new Float64Array(n), y: new Float64Array(n), z: new Float64Array(n) };
		for (let i = 0; i < n; i++) [c.x[i], c.y[i], c.z[i]] = this.y[i];
		collide(c);
		for (let i = 0; i < n; i++) {
			const d = v3.sub([c.x[i], c.y[i], c.z[i]], this.y[i]), l = v3.len(d);
			this.contacts[i] = l > 0 ? { target: [c.x[i], c.y[i], c.z[i]], n: v3.scale(d, 1 / l) } : null;
		}
		const x = this.y.map((v) => v.slice());
		if (this.augmented) {		// AVBD's warm start, at x_t
			this.springState(p, st, h, true);
			this.contactStates(p, x, h, true);
		}
		for (let it = 0; it < Math.max(1, this.iterations); it++) {
			for (let colour = 0; colour < 5; colour++)
				for (let layer = 0; layer < this.layers; layer++)
					for (let cj = 0; cj < this.rows; cj++)
						for (let ci = 0; ci < this.columns; ci++) {
							const i = (layer * this.rows + cj) * this.columns + ci;
							if (GridVbd.colour(ci, cj) === colour && p.invMass[i] > 0) this.update(p, x, ci, cj, layer, h, drag);
						}
			if (this.augmented) {		// AVBD's dual step
				this.springState(p, x, h, false);
				this.contactStates(p, x, h, false);
			}
		}
		for (let i = 0; i < n; i++) [p.x[i], p.y[i], p.z[i]] = x[i];
		collide(p);
		for (let i = 0; i < n; i++) {
			p.vx[i] = (p.x[i] - st[i][0]) / h; p.vy[i] = (p.y[i] - st[i][1]) / h; p.vz[i] = (p.z[i] - st[i][2]) / h;
		}
	}
}

// ---------------------------------------------------------------- SBD on the grid (GPU)
// Strain based dynamics (Mueller, Chentanez, Kim and Macklin, SCA 2014) on
// the grid's triangles as fragment shaders compute it: the CPU version of
// gpu_method.js's GpuSbd, operation for operation (opencloth::GridSbd in C++,
// whose header has the steps): Verlet's prediction with PBD's velocity
// damping, then 'iterations' times the triangles' strain constraints in 8
// groups that share no particle and PBD's triangle bending on the triples in
// 6 (or all at once, 'jacobi', each particle moved by the mean of its
// corrections), the mouse (a fraction of the way) and the colliders. The
// grids are 'columns' x 'rows' particles, 'layers' of them, each quad split
// along alternating diagonals (MakeGrid's triangles).
export class GridSbd {
	constructor() {
		this.k = { stretchU: 1, stretchV: 1, shearUV: 1, area: 0, bend: 0.5 };		// per step (0..1), SBD's
		this.gravity = [0, -9.81, 0];
		this.velocityDamping = 0.98;
		this.dampingStep = 1 / 60;
		this.mouseStiffness = 0.5;
		this.iterations = 10;
		this.modifiedStretch = true;
		this.normalizedShear = true;
		this.jacobi = false;
		this.relaxation = 1;
	}
	kStretch(axis) { return iterationStiffness(axis === 0 ? this.k.stretchU : this.k.stretchV, this.iterations); }
	kShear() { return iterationStiffness(this.k.shearUV, this.iterations); }
	kArea() { return iterationStiffness(this.k.area, this.iterations); }
	kBend() { return iterationStiffness(this.k.bend, this.iterations); }
	kMouse() { return iterationStiffness(this.mouseStiffness, this.iterations); }
	// the quad of particle (i, j) (j within its grid) whose first corner has
	// parities (pi, pj), its triangle t's corners; [ok, corners]
	groupTriangle(i, j, layer, pi, pj, t) { return gridGroupTriangle(this.columns, this.rows, i, j, layer, pi, pj, t); }
	// the triple along 'axis' (0 a row, 1 a column) of phase f holding (i, j): [start, end, middle] or null
	groupTriple(i, j, layer, axis, f) {
		const C = this.columns, R = this.rows, c = axis === 0 ? i : j, extent = axis === 0 ? C : R;
		const s = c - (c + 3 - f) % 3;
		if (s < 0 || s + 2 >= extent) return null;
		const index = (at) => (axis === 0 ? (layer * R + j) * C + at : (layer * R + at) * C + i);
		return [index(s), index(s + 2), index(s + 1)];
	}
	init(p, columns, rows, layers = 1, warp = [1, 0, 0]) {
		Object.assign(this, { columns, rows, layers });
		const n = p.n;
		this.tri = new Float64Array(8 * n);
		this.bendRest = new Float64Array(2 * n);
		this.start = { x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z) };
		this.sum = new Float64Array(3 * n);
		this.count = new Float64Array(n);
		this.lastH = 0;
		const P = (i) => [p.x[i], p.y[i], p.z[i]];
		for (let layer = 0; layer < layers; layer++)
			for (let j = 0; j < rows; j++)
				for (let i = 0; i < columns; i++) {
					const k = (layer * rows + j) * columns + i;
					for (let t = 0; t < 2 && i + 1 < columns && j + 1 < rows; t++) {
						const c = this.groupTriangle(i, j, layer, i % 2, j % 2, t)[1];
						const p0 = P(c[0]), e1 = v3.sub(P(c[1]), p0), e2 = v3.sub(P(c[2]), p0), m = v3.cross(e1, e2);
						if (!(v3.len(m) > 1e-12)) continue;
						const nrm = v3.scale(m, 1 / v3.len(m));
						let u = v3.sub(warp, v3.scale(nrm, v3.dot(warp, nrm)));
						if (!(v3.len(u) > 1e-6)) u = e1;
						u = v3.scale(u, 1 / v3.len(u));
						const v = v3.cross(nrm, u);
						const a = v3.dot(e1, u), b = v3.dot(e2, u), cc = v3.dot(e1, v), d = v3.dot(e2, v), det = a * d - b * cc;
						if (!(Math.abs(det) > 1e-12)) continue;
						this.tri.set([d / det, -cc / det, -b / det, a / det], 8 * k + 4 * t);
					}
					for (let axis = 0; axis < 2; axis++) {
						const tr = this.groupTriple(i, j, layer, axis, axis === 0 ? i % 3 : j % 3);
						if (!tr || tr[0] !== k) continue;
						const centre = v3.scale(v3.add(v3.add(P(tr[0]), P(tr[1])), P(tr[2])), 1 / 3);
						this.bendRest[2 * k + axis] = v3.len(v3.sub(P(tr[2]), centre));
					}
				}
	}
	// one triangle's constraints on its corners q (three [x, y, z]), inverse
	// masses w, Q^-1's columns c (4 numbers): as SbdSolver.projectElement
	projectTriangle(q, w, c) {
		let g = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
		const gradient = (a, ga, b, gb) => {
			g[1] = v3.add(v3.scale(ga, c[2 * a]), v3.scale(gb, c[2 * b]));
			g[2] = v3.add(v3.scale(ga, c[2 * a + 1]), v3.scale(gb, c[2 * b + 1]));
			g[0] = v3.sub(v3.sub([0, 0, 0], g[1]), g[2]);
		};
		const solve = (C, k) => {
			if (k <= 0) return;
			const sum = w[0] * v3.dot(g[0], g[0]) + w[1] * v3.dot(g[1], g[1]) + w[2] * v3.dot(g[2], g[2]);
			if (!(sum > 1e-12)) return;
			const s = -k * C / sum;
			for (let j = 0; j < 3; j++) q[j] = v3.add(q[j], v3.scale(g[j], s * w[j]));
		};
		const columns = () => {
			const e1 = v3.sub(q[1], q[0]), e2 = v3.sub(q[2], q[0]);
			return [v3.add(v3.scale(e1, c[0]), v3.scale(e2, c[1])), v3.add(v3.scale(e1, c[2]), v3.scale(e2, c[3]))];
		};
		for (let i = 0; i < 2; i++) {		// stretch along each material axis
			const f = columns(), l = v3.len(f[i]);
			if (!(l > 1e-12)) continue;
			if (this.modifiedStretch) { gradient(i, v3.scale(f[i], 1 / l), i, [0, 0, 0]); solve(l - 1, this.kStretch(i)); }
			else { gradient(i, v3.scale(f[i], 2), i, [0, 0, 0]); solve(l * l - 1, this.kStretch(i)); }
		}
		{		// shear
			const f = columns(), sab = v3.dot(f[0], f[1]);
			if (this.normalizedShear) {
				const la = v3.len(f[0]), lb = v3.len(f[1]);
				if (la > 1e-12 && lb > 1e-12) {
					const C = sab / (la * lb);
					gradient(0, v3.sub(v3.scale(f[1], 1 / (la * lb)), v3.scale(f[0], C / (la * la))), 1, v3.sub(v3.scale(f[0], 1 / (la * lb)), v3.scale(f[1], C / (lb * lb))));
					solve(C, this.kShear());
				}
			} else { gradient(0, f[1], 1, f[0]); solve(sab, this.kShear()); }
		}
		if (this.kArea() > 0) {		// area
			const f = columns(), m = v3.cross(f[0], f[1]), l = v3.len(m);
			if (l > 1e-12) {
				const nrm = v3.scale(m, 1 / l);
				gradient(0, v3.cross(f[1], nrm), 1, v3.cross(nrm, f[0]));
				solve(l - 1, this.kArea());
			}
		}
	}
	// a triple's bending (PbdSolver.projectBending): the moves of start, end, middle
	bend(q, w, rest) {
		const k = this.kBend(), W = w[0] + w[1] + 2 * w[2];
		const dir = v3.sub(q[2], v3.scale(v3.add(v3.add(q[0], q[1]), q[2]), 1 / 3)), dist = v3.len(dir);
		if (dist < 1e-7 || !(W > 0)) return [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
		const force = v3.scale(dir, 1 - rest / dist);
		return [v3.scale(force, k * (2 * w[0] / W)), v3.scale(force, k * (2 * w[1] / W)), v3.scale(force, -k * (4 * w[2] / W))];
	}
	// one step of h seconds. drag: { index, target } or index -1; collide(x) pushes x = { x, y, z } out of the colliders
	step(p, h, drag, collide) {
		const n = p.n, st = this.start, g = this.gravity, C = this.columns, R = this.rows, L = this.layers;
		const ratio = this.lastH > 0 ? h / this.lastH : 1, damping = Math.pow(this.velocityDamping, h / this.dampingStep) * ratio;
		for (let i = 0; i < n; i++) {
			const x = p.x[i], y = p.y[i], z = p.z[i];
			if (p.invMass[i] !== 0) {
				p.x[i] = x + damping * (x - st.x[i]) + g[0] * (h * h);
				p.y[i] = y + damping * (y - st.y[i]) + g[1] * (h * h);
				p.z[i] = z + damping * (z - st.z[i]) + g[2] * (h * h);
			} else if (i === drag.index) {
				[p.x[i], p.y[i], p.z[i]] = drag.target;
			}
			st.x[i] = x; st.y[i] = y; st.z[i] = z;
		}
		this.lastH = h;
		const get = (c) => [c.map((i) => [p.x[i], p.y[i], p.z[i]]), c.map((i) => p.invMass[i])];
		const put = (i, v) => { p.x[i] = v[0]; p.y[i] = v[1]; p.z[i] = v[2]; };
		const triAt = (layer, qj, qi, t) => this.tri.subarray(8 * ((layer * R + qj) * C + qi) + 4 * t, 8 * ((layer * R + qj) * C + qi) + 4 * t + 4);
		for (let it = 0; it < this.iterations; it++) {
			if (!this.jacobi) {
				for (let gr = 0; gr < 8; gr++) {
					const pi = (gr >> 1) % 2, pj = gr >> 2, t = gr % 2;
					for (let layer = 0; layer < L; layer++)
						for (let qj = pj; qj + 1 < R; qj += 2)
							for (let qi = pi; qi + 1 < C; qi += 2) {
								const c = this.groupTriangle(qi, qj, layer, pi, pj, t)[1], [q, w] = get(c);
								this.projectTriangle(q, w, triAt(layer, qj, qi, t));
								c.forEach((i, m) => put(i, q[m]));
							}
				}
				for (let gr = 0; gr < 6; gr++) {
					const axis = gr < 3 ? 1 : 0, f = gr % 3;		// along the columns first, as MakeGrid's triples
					for (let layer = 0; layer < L; layer++)
						for (let j = 0; j < R; j++)
							for (let i = 0; i < C; i++) {
								if ((axis === 0 ? i : j) % 3 !== f) continue;
								const c = this.groupTriple(i, j, layer, axis, f);
								if (!c) continue;
								const [q, w] = get(c), d = this.bend(q, w, this.bendRest[2 * c[0] + axis]);
								c.forEach((i2, m) => put(i2, v3.add(q[m], d[m])));
							}
				}
			} else {
				const sum = this.sum, count = this.count;
				sum.fill(0); count.fill(0);
				const gather = (c, d) => c.forEach((i, m) => { sum[3 * i] += d[m][0]; sum[3 * i + 1] += d[m][1]; sum[3 * i + 2] += d[m][2]; count[i] += 1; });
				for (let layer = 0; layer < L; layer++)
					for (let qj = 0; qj + 1 < R; qj++)
						for (let qi = 0; qi + 1 < C; qi++)
							for (let t = 0; t < 2; t++) {
								const c = this.groupTriangle(qi, qj, layer, qi % 2, qj % 2, t)[1], [q, w] = get(c), q0 = q.map((v) => v.slice());
								this.projectTriangle(q, w, triAt(layer, qj, qi, t));
								gather(c, q.map((v, m) => v3.sub(v, q0[m])));
							}
				for (let layer = 0; layer < L; layer++)
					for (let j = 0; j < R; j++)
						for (let i = 0; i < C; i++)
							for (let axis = 0; axis < 2; axis++) {
								const c = this.groupTriple(i, j, layer, axis, axis === 0 ? i % 3 : j % 3);
								if (!c || c[0] !== (layer * R + j) * C + i) continue;
								const [q, w] = get(c);
								gather(c, this.bend(q, w, this.bendRest[2 * c[0] + axis]));
							}
				for (let i = 0; i < n; i++)
					if (count[i] > 0 && p.invMass[i] !== 0) {
						const r = this.relaxation / count[i];
						p.x[i] += r * sum[3 * i]; p.y[i] += r * sum[3 * i + 1]; p.z[i] += r * sum[3 * i + 2];
					}
			}
			// the mouse (PBD's): a fraction of the way to the target
			const m = drag.index;
			if (m >= 0 && m < n && p.invMass[m] > 0) {
				const t = drag.target, d = [p.x[m] - t[0], p.y[m] - t[1], p.z[m] - t[2]], l = v3.len(d);
				if (l > 1e-7) put(m, v3.sub([p.x[m], p.y[m], p.z[m]], v3.scale(v3.scale(d, 1 / l), l * this.kMouse())));
			}
			collide(p);
		}
		for (let i = 0; i < n; i++) {
			p.vx[i] = (p.x[i] - st.x[i]) / h; p.vy[i] = (p.y[i] - st.y[i]) / h; p.vz[i] = (p.z[i] - st.z[i]) / h;
		}
	}
}

// ---------------------------------------------------------------- implicit Euler on the grid (GPU)
// Implicit Euler for the mass-spring cloth as fragment shaders compute it,
// after Rodriguez-Navarro and Susin, "Non structured meshes for Cloth GPU
// simulation using FEM", VRIPHYS 2006 (their GPU implicit Euler and conjugate
// gradients, with Baraff and Witkin's springs). The CPU version of
// gpu_method.js's GpuImplicit, operation for operation
// (opencloth::GridImplicitEuler in C++, whose header has the equations):
// A v' = b with A = M - h df/dv - h^2 df/dx, A never stored (A p sums each
// particle's 12 springs' 3x3 blocks); the paper's conjugate gradients with
// the four dot products together, always all the iterations (no change once
// r.r <= tolerance^2 b.b); then x' = x + h v', the colliders, and
// 'strainPasses' Jacobi passes of strain limiting (the velocity changes by
// the correction / h). The velocities are the particles' own (p.vx, ...).

// (h df/dv + h^2 df/dx) w of a spring along d = [dx, dy, dz], into out
function blockTimes(dx, dy, dz, rest, ks, kd, h, wx, wy, wz, out) {
	const l = Math.hypot(dx, dy, dz);
	if (l < 1e-6) { out[0] = out[1] = out[2] = 0; return; }
	const nx = dx / l, ny = dy / l, nz = dz / l, t = Math.max(1 - rest / l, 0);
	const nw = nx * wx + ny * wy + nz * wz, a = h * kd - h * h * ks, c = h * h * ks * t;
	out[0] = a * nw * nx - c * (wx - nw * nx);
	out[1] = a * nw * ny - c * (wy - nw * ny);
	out[2] = a * nw * nz - c * (wz - nw * nz);
}
// the same for the mouse spring { ks, kd, maxForce } at x towards target
function mouseBlockTimes(mouse, x, y, z, target, h, wx, wy, wz, out) {
	const dx = x - target[0], dy = y - target[1], dz = z - target[2], len = Math.hypot(dx, dy, dz);
	if (len < 1e-6) { const s = -h * h * mouse.ks; out[0] = s * wx; out[1] = s * wy; out[2] = s * wz; return; }
	const nx = dx / len, ny = dy / len, nz = dz / len, nw = nx * wx + ny * wy + nz * wz;
	let kx, ky, kz;
	if (len * mouse.ks <= mouse.maxForce) { kx = -mouse.ks * wx; ky = -mouse.ks * wy; kz = -mouse.ks * wz; }
	else { const s = -mouse.maxForce / len; kx = s * (wx - nw * nx); ky = s * (wy - nw * ny); kz = s * (wz - nw * nz); }
	out[0] = h * mouse.kd * nw * nx + h * h * kx;
	out[1] = h * mouse.kd * nw * ny + h * h * ky;
	out[2] = h * mouse.kd * nw * nz + h * h * kz;
}

// The GPU's conjugate gradients (shaders/linear_algebra/cg_start.frag and
// cg_update.frag; opencloth::GpuConjugateGradients), for the GPU's CPU
// twins: from x, r = b - A x, p = r, then 'iterations' times u = A p, the
// four dot products r.r, p.u, r.u, u.u together, alpha = r.r / p.u, the next
// r.r from them, x += alpha p, r -= alpha u, p = r + beta p; no change once
// r.r <= tolerance^2 b.b (or p.u <= 0). Flat arrays of 3 n; multiply(w, y)
// puts A w into y. Returns |r| / |b|.
export function gpuConjugateGradients(b, x, r, pv, u, iterations, tolerance, multiply) {
	const m = b.length;
	multiply(x, u);
	let bb = 0;
	for (let k = 0; k < m; k++) { r[k] = b[k] - u[k]; pv[k] = r[k]; bb += b[k] * b[k]; }
	const stop = tolerance * tolerance * bb;
	let rr = 0;
	for (let it = 0; it < iterations; it++) {
		multiply(pv, u);
		let dr = 0, dg = 0, db = 0, da = 0;
		for (let k = 0; k < m; k++) { dr += r[k] * r[k]; dg += pv[k] * u[k]; db += r[k] * u[k]; da += u[k] * u[k]; }
		rr = dr;
		if (dr <= stop || dg <= 0) continue;
		const alpha = dr / dg, next = dr - 2 * alpha * db + alpha * alpha * da, beta = next / dr;
		for (let k = 0; k < m; k++) { x[k] += alpha * pv[k]; r[k] -= alpha * u[k]; pv[k] = r[k] + beta * pv[k]; }
		rr = next;
	}
	return bb > 0 ? Math.sqrt(rr / bb) : 0;
}

export class GridImplicitEuler {
	constructor() {
		this.ks = [500, 500, 600];
		this.kd = [-2, -2, -2];
		this.gravity = [0, -9.81, 0];
		this.damping = 0;
		this.mouse = { ks: 200, kd: -1, maxForce: 100 };
		this.iterations = 50;
		this.tolerance = 0.001;
		this.strainLimit = true;
		this.maxStretch = 1.1;
		this.strainPasses = 4;
		this.friction = 0.2;
		// GPU Corotated FEM (#52): the triangles corotated membranes, the bending springs alone (opencloth::GridImplicitEuler's 'fem')
		this.fem = false;
		this.young = 1000; this.poisson = 0.3;		// Young's modulus x thickness (N/m), Poisson's ratio
		this.massDamping = 0.5; this.stiffnessDamping = 0;		// alpha (1/s), beta (s)
		// GPU ESIC (#99): the structural edges as fast projection's constraints (opencloth::GridImplicitEuler's 'esic')
		this.esic = false;
		this.esicStrain = 0;				// each edge held at l (1 + e)
		this.newtonIterations = 4;			// projections a step, all of them
		this.projectionIterations = 30;		// conjugate gradients a projection, all of them
		this.projectionTolerance = 1e-4;
		this.esicRegularization = 1e-2;		// a fraction of the diagonal added: the 0.1 scene's taut row makes the system singular
		this.maxEsicStrain = 0;				// the largest edge strain after the last step
	}
	// a kind of spring's stiffness and damping (with 'fem', the bending springs alone; 'esic', no structural springs)
	ksOf(kind) { return (this.fem && kind < 2) || (this.esic && kind === 0) ? 0 : this.ks[kind]; }
	kdOf(kind) { return (this.fem && kind < 2) || (this.esic && kind === 0) ? 0 : this.kd[kind]; }
	esicLength() { return this.rest[0] * (1 + this.esicStrain); }
	// 'esic' (GridImplicitEuler::EsicProject): the projection of positions x
	// (3 n) onto the constraints, each edge's unknown at its lower corner
	// (the edge right's at 3 i, the edge up's at 3 i + 1)
	esicProject(p, x) {
		const n = p.n, side = this.side, L = this.esicLength(), { b, r, u } = this, pv = this.p, y = this.x, g = this.g;
		const end = (i, a) => { const ci = i % side, cj = Math.floor(i / side); return a === 0 ? (ci + 1 < side ? i + 1 : -1) : (cj + 1 < side ? i + side : -1); };
		const dot = (i, j, w) => (x[3 * j] - x[3 * i]) * w[0] + (x[3 * j + 1] - x[3 * i + 1]) * w[1] + (x[3 * j + 2] - x[3 * i + 2]) * w[2];
		const gatherInto = (w, out) => {		// out = W dC^T w (esic/gather.frag)
			for (let i = 0; i < n; i++) {
				const k3 = 3 * i;
				out[k3] = out[k3 + 1] = out[k3 + 2] = 0;
				if (p.invMass[i] === 0) continue;
				const ci = i % side, cj = Math.floor(i / side);
				for (let a = 0; a < 2; a++) {
					const j = end(i, a);
					if (j < 0) continue;
					for (let c = 0; c < 3; c++) out[k3 + c] -= (2 / L) * (x[3 * j + c] - x[k3 + c]) * w[k3 + a];
				}
				if (ci > 0) for (let c = 0; c < 3; c++) out[k3 + c] += (2 / L) * (x[k3 + c] - x[3 * (i - 1) + c]) * w[3 * (i - 1)];
				if (cj > 0) for (let c = 0; c < 3; c++) out[k3 + c] += (2 / L) * (x[k3 + c] - x[3 * (i - side) + c]) * w[3 * (i - side) + 1];
				for (let c = 0; c < 3; c++) out[k3 + c] *= p.invMass[i];
			}
		};
		for (let it = 0; it < this.newtonIterations; it++) {
			for (let i = 0; i < n; i++) {		// C (esic/constraints.frag)
				b[3 * i] = b[3 * i + 1] = b[3 * i + 2] = 0;
				for (let a = 0; a < 2; a++) {
					const j = end(i, a);
					if (j >= 0) { const d = [x[3 * j] - x[3 * i], x[3 * j + 1] - x[3 * i + 1], x[3 * j + 2] - x[3 * i + 2]]; b[3 * i + a] = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) / L - L; }
				}
			}
			y.fill(0);
			gpuConjugateGradients(b, y, r, pv, u, this.projectionIterations, this.projectionTolerance, (w, out) => {
				gatherInto(w, g);
				for (let i = 0; i < n; i++) {		// dC g at each edge (esic/multiply.frag)
					out[3 * i] = out[3 * i + 1] = out[3 * i + 2] = 0;
					for (let a = 0; a < 2; a++) {
						const j = end(i, a);
						if (j >= 0) out[3 * i + a] = (2 / L) * dot(i, j, [g[3 * j] - g[3 * i], g[3 * j + 1] - g[3 * i + 1], g[3 * j + 2] - g[3 * i + 2]]) +
							this.esicRegularization * 4 * (p.invMass[i] + p.invMass[j]) * w[3 * i + a];
					}
				}
			});
			gatherInto(y, g);
			for (let k = 0; k < 3 * n; k++) x[k] -= g[k];
		}
		let worst = 0;
		for (let i = 0; i < n; i++)
			for (let a = 0; a < 2; a++) {
				const j = end(i, a);
				if (j >= 0) worst = Math.max(worst, Math.abs(Math.hypot(x[3 * j] - x[3 * i], x[3 * j + 1] - x[3 * i + 1], x[3 * j + 2] - x[3 * i + 2]) - L) / L);
			}
		this.maxEsicStrain = worst;
	}
	init(p, quads, spacing) {
		this.side = quads + 1;
		this.rest = [spacing, spacing * Math.SQRT2, 2 * spacing];
		const v = () => new Float64Array(3 * p.n);
		this.b = v(); this.x = v(); this.r = v(); this.p = v(); this.u = v(); this.next = v(); this.vel = v(); this.g = v();
		({ tri: this.tri, area: this.area } = gridTriangleRests(p, this.side, this.side, 1));
		this.rot = Array.from({ length: 4 * p.n }, () => [0, 0, 0]);
	}
	// 'fem': particle i's membrane force (w null), or the membrane part of
	// (A w)_i without its factor h beta + h^2 (fem/membrane.glsl)
	membranes(p, i, w) {
		const { mu, lambda } = lameFromYoung(this.young, this.poisson, true), side = this.side;
		const ci = i % side, cj = Math.floor(i / side);
		let sum = [0, 0, 0];
		for (let g = 0; g < 8; g++) {
			const t = g % 2, [holds, c] = gridGroupTriangle(side, side, ci, cj, 0, (g >> 1) % 2, g >> 2, t);
			if (!holds) continue;
			const qi = ci % 2 === (g >> 1) % 2 ? ci : ci - 1, qj = cj % 2 === g >> 2 ? cj : cj - 1, k = qj * side + qi;
			const area = this.area[2 * k + t];
			if (!(area > 0)) continue;
			const d = this.tri.subarray(8 * k + 4 * t, 8 * k + 4 * t + 4);
			const bx = [-(d[0] + d[2]), d[0], d[2]], by = [-(d[1] + d[3]), d[1], d[3]], det = d[0] * d[3] - d[1] * d[2];
			const xx = [0, d[3] / det, -d[1] / det], xy = [0, -d[2] / det, d[0] / det];
			const r0 = this.rot[4 * k + 2 * t], r1 = this.rot[4 * k + 2 * t + 1], o = c.indexOf(i);
			const x0 = [p.x[c[0]], p.y[c[0]], p.z[c[0]]];
			let sx = 0, sy = 0;
			for (let j = 0; j < 3; j++) {
				let ux, uy;
				if (w) {
					const wj = [w[3 * c[j]], w[3 * c[j] + 1], w[3 * c[j] + 2]];
					ux = v3.dot(r0, wj); uy = v3.dot(r1, wj);
				} else {
					const dj = v3.sub([p.x[c[j]], p.y[c[j]], p.z[c[j]]], x0);
					ux = v3.dot(r0, dj) - xx[j]; uy = v3.dot(r1, dj) - xy[j];
				}
				const bju = bx[j] * ux + by[j] * uy, bou = bx[o] * ux + by[o] * uy, bob = bx[o] * bx[j] + by[o] * by[j];
				sx += area * (lambda * bx[o] * bju + mu * bx[j] * bou + mu * bob * ux);
				sy += area * (lambda * by[o] * bju + mu * by[j] * bou + mu * bob * uy);
			}
			sum = v3.add(sum, v3.add(v3.scale(r0, sx), v3.scale(r1, sy)));
		}
		return w ? sum : v3.scale(sum, -1);
	}
	// y = A w (3n arrays), from the positions of p
	multiplyA(p, h, drag, w, y) {
		const side = this.side, o = [0, 0, 0];
		for (let i = 0; i < p.n; i++) {
			const k3 = 3 * i;
			if (p.invMass[i] === 0) { y[k3] = y[k3 + 1] = y[k3 + 2] = 0; continue; }
			const m = this.fem ? p.mass[i] * (1 + h * this.massDamping) : p.mass[i];
			let sx = m * w[k3], sy = m * w[k3 + 1], sz = m * w[k3 + 2];
			if (this.fem) {
				const k = h * this.stiffnessDamping + h * h, mw = this.membranes(p, i, w);
				sx += k * mw[0]; sy += k * mw[1]; sz += k * mw[2];
			}
			const ci = i % side, cj = Math.floor(i / side);
			for (const [di, dj, kind] of GRID_NEIGHBOURS) {
				const ni = ci + di, nj = cj + dj;
				if (ni < 0 || nj < 0 || ni >= side || nj >= side || (this.ksOf(kind) === 0 && this.kdOf(kind) === 0)) continue;
				const j = nj * side + ni, j3 = 3 * j;
				blockTimes(p.x[i] - p.x[j], p.y[i] - p.y[j], p.z[i] - p.z[j], this.rest[kind], this.ksOf(kind), this.kdOf(kind), h,
					w[k3] - w[j3], w[k3 + 1] - w[j3 + 1], w[k3 + 2] - w[j3 + 2], o);
				sx -= o[0]; sy -= o[1]; sz -= o[2];
			}
			if (i === drag.index) {
				mouseBlockTimes(this.mouse, p.x[i], p.y[i], p.z[i], drag.target, h, w[k3], w[k3 + 1], w[k3 + 2], o);
				sx -= o[0]; sy -= o[1]; sz -= o[2];
			}
			y[k3] = sx; y[k3 + 1] = sy; y[k3 + 2] = sz;
		}
	}
	// one step of h seconds. drag: { index, target } or index -1; collide(x)
	// pushes positions x = { x, y, z } out of the colliders
	step(p, h, drag, collide) {
		const n = p.n, side = this.side, { b, x, r, u, next, vel } = this, pv = this.p, g = this.gravity;
		// 'fem': each triangle's rotation, from the positions now (fem/rotation.frag)
		if (this.fem)
			for (let j = 0; j + 1 < side; j++)
				for (let i = 0; i + 1 < side; i++)
					for (let t = 0; t < 2; t++) {
						const k = j * side + i, c = gridGroupTriangle(side, side, i, j, 0, i % 2, j % 2, t)[1], d = this.tri.subarray(8 * k + 4 * t);
						const P = (q) => [p.x[q], p.y[q], p.z[q]], d1 = v3.sub(P(c[1]), P(c[0])), d2 = v3.sub(P(c[2]), P(c[0]));
						[this.rot[4 * k + 2 * t], this.rot[4 * k + 2 * t + 1]] = polarRotation2(v3.add(v3.scale(d1, d[0]), v3.scale(d2, d[2])),
							v3.add(v3.scale(d1, d[1]), v3.scale(d2, d[3])));
					}
		// b = M v + h f - h (df/dv) v
		for (let i = 0; i < n; i++) {
			const k3 = 3 * i;
			if (p.invMass[i] === 0) { b[k3] = b[k3 + 1] = b[k3 + 2] = 0; continue; }
			const m = p.mass[i], vx = p.vx[i], vy = p.vy[i], vz = p.vz[i];
			let fx = m * (g[0] + this.damping * vx), fy = m * (g[1] + this.damping * vy), fz = m * (g[2] + this.damping * vz);
			let dvx = 0, dvy = 0, dvz = 0;
			const ci = i % side, cj = Math.floor(i / side);
			for (const [di, dj, kind] of GRID_NEIGHBOURS) {
				const ni = ci + di, nj = cj + dj, ks = this.ksOf(kind), kd = this.kdOf(kind);
				if (ni < 0 || nj < 0 || ni >= side || nj >= side || (ks === 0 && kd === 0)) continue;
				const j = nj * side + ni;
				const dx = p.x[i] - p.x[j], dy = p.y[i] - p.y[j], dz = p.z[i] - p.z[j], l = Math.hypot(dx, dy, dz);
				if (l < 1e-6) continue;
				const nx = dx / l, ny = dy / l, nz = dz / l;
				const wn = (vx - p.vx[j]) * nx + (vy - p.vy[j]) * ny + (vz - p.vz[j]) * nz;
				const s = -ks * (l - this.rest[kind]) + kd * wn;
				fx += s * nx; fy += s * ny; fz += s * nz;
				dvx += kd * wn * nx; dvy += kd * wn * ny; dvz += kd * wn * nz;
			}
			if (this.fem) {
				const fm = this.membranes(p, i, null);
				fx += fm[0]; fy += fm[1]; fz += fm[2];
			}
			if (i === drag.index) {
				const f = { x: [0], y: [0], z: [0] };
				addMouseForce({ ...this.mouse, target: drag.target }, p.x[i], p.y[i], p.z[i], vx, vy, vz, f, 0);
				fx += f.x[0]; fy += f.y[0]; fz += f.z[0];
				const dx = p.x[i] - drag.target[0], dy = p.y[i] - drag.target[1], dz = p.z[i] - drag.target[2], len = Math.hypot(dx, dy, dz);
				if (len >= 1e-6) {
					const s = (this.mouse.kd * (dx * vx + dy * vy + dz * vz)) / (len * len);
					dvx += s * dx; dvy += s * dy; dvz += s * dz;
				}
			}
			b[k3] = m * vx + h * fx - h * dvx; b[k3 + 1] = m * vy + h * fy - h * dvy; b[k3 + 2] = m * vz + h * fz - h * dvz;
		}
		// conjugate gradients from the current velocities (the paper's form)
		for (let i = 0; i < n; i++) {
			const pinned = p.invMass[i] === 0;
			x[3 * i] = pinned ? 0 : p.vx[i]; x[3 * i + 1] = pinned ? 0 : p.vy[i]; x[3 * i + 2] = pinned ? 0 : p.vz[i];
		}
		this.residual = gpuConjugateGradients(b, x, r, pv, u, this.iterations, this.tolerance, (w, y) => this.multiplyA(p, h, drag, w, y));
		// 'esic': x_0 = x + h v~, projected onto the constraints, v' = (x_j - x) / h
		if (this.esic) {
			for (let i = 0; i < n; i++) {
				const k3 = 3 * i, pinned = p.invMass[i] === 0, dragged = i === drag.index;
				const at = pinned ? (dragged ? drag.target : [p.x[i], p.y[i], p.z[i]]) : [p.x[i] + h * x[k3], p.y[i] + h * x[k3 + 1], p.z[i] + h * x[k3 + 2]];
				next[k3] = at[0]; next[k3 + 1] = at[1]; next[k3 + 2] = at[2];
			}
			this.esicProject(p, next);
			for (let i = 0; i < n; i++) {
				const k3 = 3 * i, pinned = p.invMass[i] === 0;
				x[k3] = pinned ? 0 : (next[k3] - p.x[i]) / h; x[k3 + 1] = pinned ? 0 : (next[k3 + 1] - p.y[i]) / h; x[k3 + 2] = pinned ? 0 : (next[k3 + 2] - p.z[i]) / h;
			}
		}
		// x' = x + h v' (a pinned particle stays or follows the mouse), then the colliders
		for (let i = 0; i < n; i++) {
			const k3 = 3 * i;
			if (p.invMass[i] !== 0) {
				p.x[i] += h * x[k3]; p.y[i] += h * x[k3 + 1]; p.z[i] += h * x[k3 + 2];
				vel[k3] = x[k3]; vel[k3 + 1] = x[k3 + 1]; vel[k3 + 2] = x[k3 + 2];
			} else {
				if (i === drag.index) [p.x[i], p.y[i], p.z[i]] = drag.target;
				vel[k3] = vel[k3 + 1] = vel[k3 + 2] = 0;
			}
			next[k3] = p.x[i]; next[k3 + 1] = p.y[i]; next[k3 + 2] = p.z[i];
		}
		// the colliders and strain limiting (gridEndStep; next and b its scratch)
		gridEndStep(p, side, this.rest, h, collide, this.friction, this.strainLimit && !this.fem && !this.esic, this.maxStretch, this.strainPasses, vel, next, b);
		for (let i = 0; i < n; i++) { p.vx[i] = vel[3 * i]; p.vy[i] = vel[3 * i + 1]; p.vz[i] = vel[3 * i + 2]; }
	}
}

// The largest step position Verlet with the velocity (x - x_prev) / h is
// stable at, for maxSpringRates' rates: h^2 w^2 + 2 h d <= 4, so
// h = (sqrt(d^2 + 4 w^2) - d) / w^2 (opencloth::VerletStableStep).
export function verletStableStep(r) {
	const d = r.damping, w2 = r.stiffness;
	if (w2 <= 0) return d > 0 ? 2 / d : 1e30;
	return (Math.sqrt(d * d + 4 * w2) - d) / w2;
}
// semi-implicit Euler takes Verlet's steps, so it has the same stable step
// (opencloth::SemiImplicitStableStep)
export const semiImplicitStableStep = verletStableStep;

// ---------------------------------------------------------------- IMEX
// A symmetric positive definite matrix with its non-zeros within 'bandwidth'
// of the diagonal, factored once as L L^T (opencloth::BandedCholesky), in
// double precision. Row i of 'a' holds A(i, i - bw) .. A(i, i).
export class BandedCholesky {
	constructor(n, bandwidth) {
		this.n = n;
		this.bw = Math.min(bandwidth, Math.max(0, n - 1));
		this.a = new Float64Array(n * (this.bw + 1));
	}
	at(i, j) { return i * (this.bw + 1) + (this.bw - (i - j)); }		// j <= i
	add(i, j, v) { if (j > i) [i, j] = [j, i]; this.a[this.at(i, j)] += v; }
	// L L^T = A in place; false if A is not positive definite. Entry (i, j)
	// is a[i W + bw - i + j] with W = bw + 1: row i's entries from o_i = i W + bw - i
	factor() {
		const a = this.a, bw = this.bw, W = bw + 1;
		for (let i = 0; i < this.n; i++) {
			const first = Math.max(0, i - bw), oi = i * W + bw - i;
			for (let j = first; j <= i; j++) {
				const oj = j * W + bw - j;
				let sum = a[oi + j];
				for (let k = Math.max(first, j - bw); k < j; k++) sum -= a[oi + k] * a[oj + k];
				if (j === i) { if (!(sum > 0)) return false; a[oi + i] = Math.sqrt(sum); }
				else a[oi + j] = sum / a[oj + j];
			}
		}
		return true;
	}
	// b = A^-1 b, in place
	solve(b) {
		const a = this.a, bw = this.bw, n = this.n, W = bw + 1;
		for (let i = 0; i < n; i++) {
			const oi = i * W + bw - i;
			let sum = b[i];
			for (let k = Math.max(0, i - bw); k < i; k++) sum -= a[oi + k] * b[k];
			b[i] = sum / a[oi + i];
		}
		for (let i = n - 1; i >= 0; i--) {
			let sum = b[i];
			for (let k = i + 1, last = Math.min(n - 1, i + bw); k <= last; k++) sum -= a[k * W + bw - k + i] * b[k];
			b[i] = sum / a[i * W + bw];
		}
	}
	// solve() for three right-hand sides at once (x, y and z), with the same
	// results: one pass over the factor instead of three (IMEX and PD)
	solve3(bx, by, bz) {
		const a = this.a, bw = this.bw, n = this.n, W = bw + 1;
		for (let i = 0; i < n; i++) {
			const oi = i * W + bw - i;
			let sx = bx[i], sy = by[i], sz = bz[i];
			for (let k = Math.max(0, i - bw); k < i; k++) { const l = a[oi + k]; sx -= l * bx[k]; sy -= l * by[k]; sz -= l * bz[k]; }
			const d = a[oi + i];
			bx[i] = sx / d; by[i] = sy / d; bz[i] = sz / d;
		}
		for (let i = n - 1; i >= 0; i--) {
			let sx = bx[i], sy = by[i], sz = bz[i];
			for (let k = i + 1, last = Math.min(n - 1, i + bw); k <= last; k++) { const l = a[k * W + bw - k + i]; sx -= l * bx[k]; sy -= l * by[k]; sz -= l * bz[k]; }
			const d = a[i * W + bw];
			bx[i] = sx / d; by[i] = sy / d; bz[i] = sz / d;
		}
	}
	// back to zeros, to be filled again
	clear() { this.a.fill(0); }
}

// Implicit-explicit integration (Desbrun, Schröder and Barr 1999,
// opencloth::Imex): the forces filtered through the constant matrix
// A = M + h^2 L (L the springs' ks-weighted Laplacian), factored once; then
// the angular momentum the filter added removed as a rigid rotation about
// the centre of mass; then x += h v.
export class Imex {
	constructor() {
		this.correctRotation = true; this.h = 0; this.lastCorrection = 0;
		this.rotationAboutHeld = true;		// the corrector about the held particles (findHeldPivot); false: the centre of mass, as 0.1
		// the springs' damping taken out of f and applied to each spring
		// exactly, on the step's start velocities: the ends' relative velocity
		// along it decays by exp(-kd h (1/m_a + 1/m_b)), stable for any kd h / m
		// and only along the springs (explicit, a light particle's kd h / m far
		// above 2 blew the twisted ribbon up; in the filter, A = M + h^2 L + h D,
		// it damped folding too). False: explicit, as the 0.1 demo.
		// Pinned particles are fixed in the filter: their springs hold the free
		// ones in full and none of the filtered force goes to them; with
		// pinsInFilter in it as free ones, as the 0.1 demo (opencloth::Imex).
		this.implicitDamping = true;
		this.pinsInFilter = false;
		// the self-contacts (#96, collision.OgcContactEnergy): each particle's on its
		// own block after the filtered step (opencloth::Imex's self_contacts)
		this.selfContacts = null;
	}
	init(p, springs, h) {
		this.springs = springs; this.h = h; this.n = p.n;
		this.fixed = Uint8Array.from(p.invMass, (w) => (w === 0 ? 1 : 0));
		let bw = 0;
		for (let s = 0; s < springs.count; s++) bw = Math.max(bw, Math.abs(springs.a[s] - springs.b[s]));
		const A = new BandedCholesky(p.n, bw);
		for (let i = 0; i < p.n; i++) A.add(i, i, p.mass[i]);
		for (let s = 0; s < springs.count; s++) {
			const a = springs.a[s], b = springs.b[s];
			const k = h * h * springs.ks[s], fa = !this.pinsInFilter && this.fixed[a], fb = !this.pinsInFilter && this.fixed[b];
			// a fixed particle does not move: its spring holds the free one in
			// full (on its diagonal), and nothing reaches the fixed one
			if (!fa) A.add(a, a, k);
			if (!fb) A.add(b, b, k);
			if (!fa && !fb) A.add(a, b, -k);
		}
		A.factor();
		this.filter = A;
		this.fx = new Float64Array(p.n); this.fy = new Float64Array(p.n); this.fz = new Float64Array(p.n);
	}
	step(p, f, h) {
		const v0 = this.selfContacts ? { x: Float64Array.from(p.vx), y: Float64Array.from(p.vy), z: Float64Array.from(p.vz) } : null;		// the velocities before
		let pins = !this.fixed || this.fixed.length !== p.n;
		for (let i = 0; !pins && i < p.n; i++) pins = this.fixed[i] !== (p.invMass[i] === 0 ? 1 : 0);
		if (h !== this.h || p.n !== this.n || pins) this.init(p, this.springs, h);
		const n = p.n, fx = this.fx, fy = this.fy, fz = this.fz;
		if (this.implicitDamping) f = this.dampExactly(p, f, h);
		fx.set(f.x); fy.set(f.y); fz.set(f.z);
		this.filter.solve3(fx, fy, fz);
		for (let i = 0; i < n; i++) {
			const m = p.invMass[i] === 0 ? 0 : p.mass[i];
			fx[i] *= m; fy[i] *= m; fz[i] *= m;
			if (m === 0) continue;
			const s = h / p.mass[i];
			p.vx[i] += fx[i] * s; p.vy[i] += fy[i] * s; p.vz[i] += fz[i] * s;
		}
		let gx = 0, gy = 0, gz = 0, total = 0;
		for (let i = 0; i < n; i++) { gx += p.mass[i] * p.x[i]; gy += p.mass[i] * p.y[i]; gz += p.mass[i] * p.z[i]; total += p.mass[i]; }
		gx /= total; gy /= total; gz /= total;
		let wx = 0, wy = 0, wz = 0;
		if (this.correctRotation) {
			// dL = sum r x h (f' - f), I = sum m (r.r 1 - r r^T), w = I^-1 dL; about the held particles if any
			const pivot = this.rotationAboutHeld ? findHeldPivot(p) : { mode: 0 };
			if (pivot.mode !== 0) [gx, gy, gz] = pivot.point;
			let lx = 0, ly = 0, lz = 0;
			const I = [0, 0, 0, 0, 0, 0, 0, 0, 0];
			for (let i = 0; i < n; i++) {
				if (p.invMass[i] === 0) continue;
				const rx = p.x[i] - gx, ry = p.y[i] - gy, rz = p.z[i] - gz, m = p.mass[i];
				const dx = h * (fx[i] - f.x[i]), dy = h * (fy[i] - f.y[i]), dz = h * (fz[i] - f.z[i]);
				lx += ry * dz - rz * dy; ly += rz * dx - rx * dz; lz += rx * dy - ry * dx;
				const rr = rx * rx + ry * ry + rz * rz;
				I[0] += m * (rr - rx * rx); I[1] -= m * rx * ry; I[2] -= m * rx * rz;
				I[4] += m * (rr - ry * ry); I[5] -= m * ry * rz; I[8] += m * (rr - rz * rz);
			}
			[wx, wy, wz] = correctorRotation(pivot, [I[0], I[4], I[8], I[1], I[2], I[5]], [lx, ly, lz]);
		}
		this.lastCorrection = Math.sqrt(wx * wx + wy * wy + wz * wz);
		for (let i = 0; i < n; i++) {
			if (p.invMass[i] === 0) continue;
			const rx = p.x[i] - gx, ry = p.y[i] - gy, rz = p.z[i] - gz;
			p.vx[i] -= wy * rz - wz * ry; p.vy[i] -= wz * rx - wx * rz; p.vz[i] -= wx * ry - wy * rx;
		}
		// the self-contacts, each particle on its own block, at the positions before the step:
		// (m I + h^2 D) v'' = m v' + h f_c - h^2 off (OgcContactEnergy.addLocalImplicit)
		if (this.selfContacts && this.selfContacts.size > 0) {
			const next = [];
			for (let i = 0; i < n; i++) {
				if (p.invMass[i] === 0) continue;
				const l = this.selfContacts.addLocalImplicit(i, p, v0, h);
				if (l.count === 0) continue;
				const m = p.mass[i], A = l.d.map((x, k) => h * h * x + (k % 4 === 0 ? m : 0));
				const b = [m * p.vx[i] + h * l.f[0] - h * h * l.off[0], m * p.vy[i] + h * l.f[1] - h * h * l.off[1], m * p.vz[i] + h * l.f[2] - h * h * l.off[2]];
				next.push([i, m3.solveSpd(A, b, [p.vx[i], p.vy[i], p.vz[i]])]);		// #98: as the GPU's
			}
			for (const [i, v] of next) { p.vx[i] = v[0]; p.vy[i] = v[1]; p.vz[i] = v[2]; }
		}
		for (let i = 0; i < n; i++) {
			if (p.invMass[i] === 0) continue;
			p.x[i] += h * p.vx[i]; p.y[i] += h * p.vy[i]; p.z[i] += h * p.vz[i];
		}
	}
	// f without the springs' damping (computeForces put kd (dv . u) u on a,
	// minus that on b, the free ends), and that damping applied exactly to the
	// start velocities, one spring after another (before the filtered step,
	// so that it damps the motion the cloth has, not this step's spring pull)
	dampExactly(p, f, h) {
		const sp = this.springs, n = p.n, m = sp.count;
		const g = (this.g = this.g && this.g.x.length === n ? this.g : { x: new Float64Array(n), y: new Float64Array(n), z: new Float64Array(n) });
		g.x.set(f.x); g.y.set(f.y); g.z.set(f.z);
		// per spring: its unit direction this step (the positions do not change
		// in here; on: kd and the length not 0), and exp(-kd h w) - 1 kept while
		// its kd, h and w stay the same
		if (!this.damp || this.damp.u.length !== 3 * m)
			this.damp = { u: new Float64Array(3 * m), on: new Uint8Array(m), kd: new Float64Array(m), h: new Float64Array(m), w: new Float64Array(m).fill(-1), decay: new Float64Array(m) };
		const D = this.damp, U = D.u;
		for (let s = 0; s < m; s++) {
			D.on[s] = 0;
			const kd = sp.kd[s] < 0 ? -sp.kd[s] : 0;
			if (kd === 0) continue;
			const a = sp.a[s], b = sp.b[s], dx = p.x[a] - p.x[b], dy = p.y[a] - p.y[b], dz = p.z[a] - p.z[b], len = len3(dx, dy, dz);		// as the C++ Length (Math.hypot: slow)
			if (len < 1e-12) continue;
			const ux = dx / len, uy = dy / len, uz = dz / len;
			D.on[s] = 1; U[3 * s] = ux; U[3 * s + 1] = uy; U[3 * s + 2] = uz;
			const along = (p.vx[a] - p.vx[b]) * ux + (p.vy[a] - p.vy[b]) * uy + (p.vz[a] - p.vz[b]) * uz, c = -kd * along;
			if (p.invMass[a] > 0) { g.x[a] -= c * ux; g.y[a] -= c * uy; g.z[a] -= c * uz; }
			if (p.invMass[b] > 0) { g.x[b] += c * ux; g.y[b] += c * uy; g.z[b] += c * uz; }
		}
		for (let s = 0; s < m; s++) {
			const a = sp.a[s], b = sp.b[s], wa = p.invMass[a], wb = p.invMass[b], w = wa + wb;
			if (!D.on[s] || w <= 0) continue;
			const ux = U[3 * s], uy = U[3 * s + 1], uz = U[3 * s + 2];
			const kd = -sp.kd[s];		// on: kd < 0
			if (D.kd[s] !== kd || D.h[s] !== h || D.w[s] !== w) {
				D.kd[s] = kd; D.h[s] = h; D.w[s] = w; D.decay[s] = Math.exp(-kd * h * w) - 1;
			}
			const along = (p.vx[a] - p.vx[b]) * ux + (p.vy[a] - p.vy[b]) * uy + (p.vz[a] - p.vz[b]) * uz;
			const change = along * D.decay[s], ca = (wa / w) * change, cb = (wb / w) * change;
			p.vx[a] += ca * ux; p.vy[a] += ca * uy; p.vz[a] += ca * uz;
			p.vx[b] -= cb * ux; p.vy[b] -= cb * uy; p.vz[b] -= cb * uz;
		}
		return g;
	}
}

// ---------------------------------------------------------------- soft bodies
// A box of nx x ny x nz cubes, five tetrahedra each, as the 0.1 demo
// OpenCloth_CoRotated_Linear_FEM builds it (opencloth::MakeTetBlock):
// particle (i, j, k), i along x, j along z, k along y, has index
// (i (nz + 1) + j) (ny + 1) + k. Returned as a cloth with 'tets' (4 per
// tetrahedron, positive volume), its surface as 'triangles' (facing out),
// the tetrahedra's edges as 'edges' (structural), no bending, and lumped
// masses from the density.
export function makeTetBlock({ nx = 10, ny = 3, nz = 3, cell = [0.1, 0.1, 0.1], origin = [0, 0.5, -0.15], density = 1000 } = {}) {
	const n = (nx + 1) * (ny + 1) * (nz + 1), idx = (i, j, k) => (i * (nz + 1) + j) * (ny + 1) + k;
	const p = {
		n,
		x: new Float32Array(n), y: new Float32Array(n), z: new Float32Array(n),
		vx: new Float32Array(n), vy: new Float32Array(n), vz: new Float32Array(n),
		mass: new Float32Array(n), invMass: new Float32Array(n),
	};
	for (let i = 0; i <= nx; i++)
		for (let j = 0; j <= nz; j++)
			for (let k = 0; k <= ny; k++) {
				const q = idx(i, j, k);
				p.x[q] = origin[0] + cell[0] * i; p.y[q] = origin[1] + cell[1] * k; p.z[q] = origin[2] + cell[2] * j;
			}
	const tets = [];
	for (let i = 0; i < nx; i++)
		for (let j = 0; j < nz; j++)
			for (let k = 0; k < ny; k++) {
				const p0 = idx(i, j, k), p1 = p0 + 1, p3 = idx(i + 1, j, k), p2 = p3 + 1;
				const p7 = idx(i + 1, j + 1, k), p6 = p7 + 1, p4 = idx(i, j + 1, k), p5 = p4 + 1;
				if ((i + j + k) % 2 === 1) tets.push(p1, p2, p6, p3, p3, p6, p4, p7, p1, p4, p6, p5, p1, p3, p4, p0, p1, p6, p4, p3);
				else tets.push(p2, p0, p5, p1, p2, p7, p0, p3, p2, p5, p7, p6, p0, p7, p5, p4, p2, p0, p7, p5);
			}
	const body = { particles: p, tets: Uint32Array.from(tets), pinned: [], bending: new Uint32Array(0), bendingRest: new Float32Array(0) };
	for (let t = 0; t < tets.length / 4; t++)
		if (tetVolume(p, body.tets, t) < 0) [body.tets[4 * t + 2], body.tets[4 * t + 3]] = [body.tets[4 * t + 3], body.tets[4 * t + 2]];
	body.triangles = tetSurface(body.tets);
	body.edges = tetEdges(body.tets);
	body.edgeKind = new Uint8Array(body.edges.length / 2);
	body.edgeRest = new Float32Array(body.edges.length / 2);
	computeRestLengths(body);
	setMassesFromDensity(body, density);
	return body;
}

// the faces that belong to one tetrahedron only, facing out (opencloth::TetSurface)
export function tetSurface(tets) {
	const faces = new Map();
	for (let t = 0; t < tets.length; t += 4) {
		const [a, b, c, d] = [tets[t], tets[t + 1], tets[t + 2], tets[t + 3]];
		for (const f of [[a, c, b], [a, b, d], [a, d, c], [b, c, d]]) {
			const key = [...f].sort((x, y) => x - y).join(',');
			const e = faces.get(key);
			if (e) e.count++; else faces.set(key, { f, count: 1 });
		}
	}
	const out = [];
	for (const { f, count } of faces.values()) if (count === 1) out.push(...f);		// Map keeps the first appearance's order
	return Uint32Array.from(out);
}

// the tetrahedra's unique edges as (lower, higher) pairs (opencloth::TetEdges)
export function tetEdges(tets) {
	const seen = new Set(), out = [];
	for (let t = 0; t < tets.length; t += 4)
		for (let i = 0; i < 4; i++)
			for (let j = i + 1; j < 4; j++) {
				const a = Math.min(tets[t + i], tets[t + j]), b = Math.max(tets[t + i], tets[t + j]), key = a * 4294967296 + b;
				if (!seen.has(key)) { seen.add(key); out.push(a, b); }
			}
	return Uint32Array.from(out);
}

// the unique edges of a triangle list (opencloth::UniqueTriangleEdges)
export function uniqueTriangleEdges(triangles) {
	const seen = new Set(), out = [];
	for (let t = 0; t < triangles.length; t += 3)
		for (let k = 0; k < 3; k++) {
			const u = triangles[t + k], v = triangles[t + (k + 1) % 3], a = Math.min(u, v), b = Math.max(u, v), key = a * 4294967296 + b;
			if (!seen.has(key)) { seen.add(key); out.push(a, b); }
		}
	return Uint32Array.from(out);
}

// ---------------------------------------------------------------- an irregular sheet
// opencloth/delaunay.h, step for step in doubles, so both make the same mesh:
// the square's corners and sides cut into pieces of about 'spacing', darts
// thrown inside (xorshift32) and kept at least 'spacing' from every point so
// far, their Delaunay triangulation (Bowyer and Watson), and the cloth: each
// vertex a third of its triangles' mass, the triangles' edges structural,
// bending triples through the neighbours most nearly in line
export function delaunaySheetPoints({ size = 1, spacing = 1 / 24, boundarySpacing = 0, seed = 1 } = {}) {
	const pts = [], r = spacing, sides = Math.max(1, Math.round(size / (boundarySpacing > 0 ? boundarySpacing : spacing)));
	for (let k = 0; k < sides; k++) {
		const t = size * k / sides;
		pts.push(t, 0, size, t, size - t, size, 0, size - t);
	}
	const cell = r / Math.sqrt(2), g = Math.ceil(size / cell) + 1;
	const grid = Array.from({ length: g * g }, () => []);
	const cellOf = (v) => Math.min(g - 1, Math.max(0, Math.trunc(v / cell)));
	for (let i = 0; i < pts.length / 2; i++) grid[cellOf(pts[2 * i + 1]) * g + cellOf(pts[2 * i])].push(i);
	let s = (seed || 1) >>> 0;
	const next = () => {
		s ^= s << 13; s >>>= 0; s ^= s >>> 17; s ^= s << 5; s >>>= 0;
		return (s >>> 8) / 16777216;
	};
	const darts = Math.trunc(30 * size * size / (r * r));
	for (let k = 0; k < darts; k++) {
		const u = next() * size, v = next() * size, ci = cellOf(u), cj = cellOf(v);
		let free = true;
		for (let j = Math.max(0, cj - 2); free && j <= Math.min(g - 1, cj + 2); j++)
			for (let i = Math.max(0, ci - 2); free && i <= Math.min(g - 1, ci + 2); i++)
				for (const q of grid[j * g + i]) {
					const du = pts[2 * q] - u, dv = pts[2 * q + 1] - v;
					if (du * du + dv * dv < r * r) { free = false; break; }
				}
		if (!free) continue;
		grid[cj * g + ci].push(pts.length / 2);
		pts.push(u, v);
	}
	return pts;
}
// the Delaunay triangulation of 2D points (x, y pairs), counterclockwise triples
export function delaunayTriangulate(xy) {
	const n = xy.length / 2;
	if (n < 3) return [];
	let lox = xy[0], hix = xy[0], loy = xy[1], hiy = xy[1];
	for (let i = 0; i < n; i++) {
		lox = Math.min(lox, xy[2 * i]); hix = Math.max(hix, xy[2 * i]);
		loy = Math.min(loy, xy[2 * i + 1]); hiy = Math.max(hiy, xy[2 * i + 1]);
	}
	const mx = (lox + hix) / 2, my = (loy + hiy) / 2, sz = Math.max(hix - lox, hiy - loy) + 1e-9;
	const p = Array.from(xy);
	p.push(mx - 20 * sz, my - 10 * sz, mx + 20 * sz, my - 10 * sz, mx, my + 20 * sz);
	const make = (a, b, c) => {		// counterclockwise
		const ax = p[2 * a], ay = p[2 * a + 1];
		if ((p[2 * b] - ax) * (p[2 * c + 1] - ay) - (p[2 * b + 1] - ay) * (p[2 * c] - ax) < 0) [b, c] = [c, b];
		return { a, b, c };
	};
	// the in-circle determinant from the point (opencloth's InCircle)
	const inCircle = (t, x, y) => {
		const ax = p[2 * t.a] - x, ay = p[2 * t.a + 1] - y, bx = p[2 * t.b] - x, by = p[2 * t.b + 1] - y, cx = p[2 * t.c] - x, cy = p[2 * t.c + 1] - y;
		const a2 = ax * ax + ay * ay, b2 = bx * bx + by * by, c2 = cx * cx + cy * cy;
		const scale = (a2 + b2 + c2) * (a2 + b2 + c2);		// on the circle counts as outside, with a margin for the rounding
		return ax * (by * c2 - b2 * cy) - ay * (bx * c2 - b2 * cx) + a2 * (bx * cy - by * cx) > 1e-12 * scale;
	};
	let tris = [make(n, n + 1, n + 2)];
	for (let i = 0; i < n; i++) {
		const x = p[2 * i], y = p[2 * i + 1], edges = [], keep = [];
		for (const t of tris) {
			if (inCircle(t, x, y)) edges.push(t.a, t.b, t.b, t.c, t.c, t.a);
			else keep.push(t);
		}
		tris = keep;
		const m = edges.length / 2;
		for (let e = 0; e < m; e++) {
			let shared = false;
			for (let f = 0; f < m && !shared; f++) shared = f !== e && edges[2 * f] === edges[2 * e + 1] && edges[2 * f + 1] === edges[2 * e];
			if (!shared) tris.push(make(edges[2 * e], edges[2 * e + 1], i));
		}
	}
	const out = [];
	for (const t of tris) if (t.a < n && t.b < n && t.c < n) out.push(t.a, t.b, t.c);
	return out;
}
// the sheet as a cloth (opencloth::MakeDelaunaySheet), triangles facing along axisV x axisU
export function makeDelaunaySheet({ size = 1, spacing = 1 / 24, boundarySpacing = 0, seed = 1, origin = [0, 0, 0], axisU = [1, 0, 0], axisV = [0, 0, 1], gsm = 200 } = {}) {
	const uv = delaunaySheetPoints({ size, spacing, boundarySpacing, seed }), tri = delaunayTriangulate(uv), n = uv.length / 2;
	const p = {
		n,
		x: new Float32Array(n), y: new Float32Array(n), z: new Float32Array(n),
		vx: new Float32Array(n), vy: new Float32Array(n), vz: new Float32Array(n),
		mass: new Float32Array(n), invMass: new Float32Array(n),
	};
	for (let i = 0; i < n; i++) {
		const u = uv[2 * i], v = uv[2 * i + 1];
		p.x[i] = origin[0] + u * axisU[0] + v * axisV[0];
		p.y[i] = origin[1] + u * axisU[1] + v * axisV[1];
		p.z[i] = origin[2] + u * axisU[2] + v * axisV[2];
	}
	const triangles = [], mass = new Float64Array(n);
	for (let t = 0; t < tri.length; t += 3) {
		const a = tri[t], b = tri[t + 1], c = tri[t + 2];
		triangles.push(a, c, b);		// clockwise in (u, v), as makeGrid's
		const area = 0.5 * ((uv[2 * b] - uv[2 * a]) * (uv[2 * c + 1] - uv[2 * a + 1]) - (uv[2 * b + 1] - uv[2 * a + 1]) * (uv[2 * c] - uv[2 * a]));
		for (const k of [a, b, c]) mass[k] += gsm / 1000 * area / 3;
	}
	for (let i = 0; i < n; i++) { p.mass[i] = mass[i]; p.invMass[i] = mass[i] > 0 ? 1 / p.mass[i] : 0; }
	const edges = uniqueTriangleEdges(triangles), around = Array.from({ length: n }, () => []);
	for (let e = 0; e < edges.length; e += 2) { around[edges[e]].push(edges[e + 1]); around[edges[e + 1]].push(edges[e]); }
	const bending = [];
	for (let v = 0; v < n; v++) {
		const done = new Set();
		for (const a of around[v]) {
			const ax = uv[2 * a] - uv[2 * v], ay = uv[2 * a + 1] - uv[2 * v + 1];
			let best = -0.9, pick = v;
			for (const b of around[v]) {
				if (b === a) continue;
				const bx = uv[2 * b] - uv[2 * v], by = uv[2 * b + 1] - uv[2 * v + 1];
				const c = (ax * bx + ay * by) / Math.sqrt((ax * ax + ay * ay) * (bx * bx + by * by));
				if (c < best) { best = c; pick = b; }
			}
			if (pick === v) continue;
			const lo = Math.min(a, pick), hi = Math.max(a, pick), key = lo * 4294967296 + hi;
			if (done.has(key)) continue;
			done.add(key);
			bending.push(lo, hi, v);
		}
	}
	const dist = (a, b) => len3(p.x[a] - p.x[b], p.y[a] - p.y[b], p.z[a] - p.z[b]);
	const edgeRest = new Float32Array(edges.length / 2), bendingRest = new Float32Array(bending.length / 3);
	for (let e = 0; e < edgeRest.length; e++) edgeRest[e] = dist(edges[2 * e], edges[2 * e + 1]);
	for (let b = 0; b < bendingRest.length; b++) bendingRest[b] = dist(bending[3 * b], bending[3 * b + 1]);
	return {
		particles: p, edges, edgeKind: new Uint8Array(edges.length / 2), edgeRest,
		triangles: Uint32Array.from(triangles), bending: Uint32Array.from(bending), bendingRest, pinned: [],
	};
}

export function tetVolume(p, tets, t) {
	const i0 = tets[4 * t], i1 = tets[4 * t + 1], i2 = tets[4 * t + 2], i3 = tets[4 * t + 3];
	const ax = p.x[i1] - p.x[i0], ay = p.y[i1] - p.y[i0], az = p.z[i1] - p.z[i0];
	const bx = p.x[i2] - p.x[i0], by = p.y[i2] - p.y[i0], bz = p.z[i2] - p.z[i0];
	const cx = p.x[i3] - p.x[i0], cy = p.y[i3] - p.y[i0], cz = p.z[i3] - p.z[i0];
	return (ax * (by * cz - bz * cy) + ay * (bz * cx - bx * cz) + az * (bx * cy - by * cx)) / 6;
}

// lumped masses: each tetrahedron gives a quarter of density x volume to each corner; pins stay
export function setMassesFromDensity(body, density) {
	const p = body.particles;
	p.mass.fill(0);
	for (let t = 0; t < body.tets.length / 4; t++) {
		const share = 0.25 * density * tetVolume(p, body.tets, t);
		for (let k = 0; k < 4; k++) p.mass[body.tets[4 * t + k]] += share;
	}
	for (let i = 0; i < p.n; i++) p.invMass[i] = p.mass[i] > 0 && !body.pinned.includes(i) ? 1 / p.mass[i] : 0;
}

// ---------------------------------------------------------------- corotated FEM
// Corotated linear finite elements (opencloth::CorotatedFem, #57): tetrahedra
// of a soft body, or triangles of a cloth as membranes with bending springs.
// Each element's rotation R (polar decomposition of F = Ds Dm^-1) is taken
// out, f = -R K (R^T x - x_rest); one implicit Euler step, linearised with
// K' = R K R^T, solved with block-Jacobi preconditioned conjugate gradients.
// 3x3 matrices are arrays of 9 numbers, row by row.
const m3 = {
	mul: (a, b) => { const r = new Array(9); for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) r[3 * i + j] = a[3 * i] * b[j] + a[3 * i + 1] * b[3 + j] + a[3 * i + 2] * b[6 + j]; return r; },
	t: (a) => [a[0], a[3], a[6], a[1], a[4], a[7], a[2], a[5], a[8]],
	vec: (a, v) => [a[0] * v[0] + a[1] * v[1] + a[2] * v[2], a[3] * v[0] + a[4] * v[1] + a[5] * v[2], a[6] * v[0] + a[7] * v[1] + a[8] * v[2]],
	det: (a) => a[0] * (a[4] * a[8] - a[5] * a[7]) - a[1] * (a[3] * a[8] - a[5] * a[6]) + a[2] * (a[3] * a[7] - a[4] * a[6]),
	inv: (a) => {
		const d = m3.det(a);
		if (!d) return [0, 0, 0, 0, 0, 0, 0, 0, 0];
		return [(a[4] * a[8] - a[5] * a[7]) / d, (a[2] * a[7] - a[1] * a[8]) / d, (a[1] * a[5] - a[2] * a[4]) / d,
			(a[5] * a[6] - a[3] * a[8]) / d, (a[0] * a[8] - a[2] * a[6]) / d, (a[2] * a[3] - a[0] * a[5]) / d,
			(a[3] * a[7] - a[4] * a[6]) / d, (a[1] * a[6] - a[0] * a[7]) / d, (a[0] * a[4] - a[1] * a[3]) / d];
	},
	cols: (c0, c1, c2) => [c0[0], c1[0], c2[0], c0[1], c1[1], c2[1], c0[2], c1[2], c2[2]],
	// x with A x = b for a symmetric positive definite A, by Cholesky of A scaled
	// to a unit diagonal, or 'fallback' (opencloth::SolveSpd3, common/solve3.glsl; #98)
	solveSpd: (a, b, fallback) => {
		const d0 = a[0], d1 = a[4], d2 = a[8];
		if (!(Math.min(d0, d1, d2) > 0)) return fallback;
		const s0 = 1 / Math.sqrt(d0), s1 = 1 / Math.sqrt(d1), s2 = 1 / Math.sqrt(d2);
		const l10 = a[3] * s0 * s1, l20 = a[6] * s0 * s2, b21 = a[7] * s1 * s2, d11 = 1 - l10 * l10;
		if (!(d11 > 1e-12)) return fallback;
		const l11 = Math.sqrt(d11), l21 = (b21 - l20 * l10) / l11, d22 = 1 - l20 * l20 - l21 * l21;
		if (!(d22 > 1e-12)) return fallback;
		const l22 = Math.sqrt(d22), c0 = s0 * b[0], c1 = s1 * b[1], c2 = s2 * b[2];
		const y0 = c0, y1 = (c1 - l10 * y0) / l11, y2 = (c2 - l20 * y0 - l21 * y1) / l22;
		const z2 = y2 / l22, z1 = (y1 - l21 * z2) / l11, z0 = y0 - l10 * z1 - l20 * z2;
		const x = [s0 * z0, s1 * z1, s2 * z2];
		return x.every(Number.isFinite) ? x : fallback;
	},
	col: (a, j) => [a[j], a[3 + j], a[6 + j]],
	row: (a, i) => [a[3 * i], a[3 * i + 1], a[3 * i + 2]],
};
const v3 = {
	sub: (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]],
	add: (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]],
	scale: (a, s) => [a[0] * s, a[1] * s, a[2] * s],
	dot: (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2],
	cross: (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]],
	len: (a) => Math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]),
};
const perpendicular = (u) => { const c = v3.cross(u, Math.abs(u[0]) < 0.6 ? [1, 0, 0] : [0, 1, 0]); return v3.scale(c, 1 / v3.len(c)); };

// the rotation of F = R S: Jacobi eigenvectors V of F^T F, R = U V^T
// (opencloth::PolarRotation; inverted elements get a rotation too)
export function polarRotation(f) {
	const a = m3.mul(m3.t(f), f), e = [1, 0, 0, 0, 1, 0, 0, 0, 1];
	for (let sweep = 0; sweep < 12; sweep++) {
		const off = a[1] * a[1] + a[2] * a[2] + a[5] * a[5], scale = a[0] * a[0] + a[4] * a[4] + a[8] * a[8];
		if (!(off > 1e-24 * scale)) break;
		for (const [p, q] of [[0, 1], [0, 2], [1, 2]]) {
			const apq = a[3 * p + q];
			if (apq === 0) continue;
			const theta = (a[3 * q + q] - a[3 * p + p]) / (2 * apq);
			const t = (theta >= 0 ? 1 : -1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
			for (let k = 0; k < 3; k++) { const kp = a[3 * k + p], kq = a[3 * k + q]; a[3 * k + p] = c * kp - s * kq; a[3 * k + q] = s * kp + c * kq; }
			for (let k = 0; k < 3; k++) { const pk = a[3 * p + k], qk = a[3 * q + k]; a[3 * p + k] = c * pk - s * qk; a[3 * q + k] = s * pk + c * qk; }
			for (let k = 0; k < 3; k++) { const kp = e[3 * k + p], kq = e[3 * k + q]; e[3 * k + p] = c * kp - s * kq; e[3 * k + q] = s * kp + c * kq; }
		}
	}
	const order = [0, 1, 2].sort((i, j) => a[4 * j] - a[4 * i]);
	const v = order.map((i) => m3.col(e, i));
	if (v3.dot(v3.cross(v[0], v[1]), v[2]) < 0) v[2] = v3.scale(v[2], -1);
	const w1 = a[4 * order[1]], tiny = 1e-12 * Math.max(a[4 * order[0]], 1e-30);
	let u0 = m3.vec(f, v[0]), u1 = m3.vec(f, v[1]);
	const l0 = v3.len(u0);
	u0 = l0 > 0 ? v3.scale(u0, 1 / l0) : [1, 0, 0];
	u1 = v3.sub(u1, v3.scale(u0, v3.dot(u1, u0)));
	const l1 = v3.len(u1);
	u1 = w1 > tiny && l1 > 0 ? v3.scale(u1, 1 / l1) : perpendicular(u0);
	return m3.mul(m3.cols(u0, u1, v3.cross(u0, u1)), m3.t(m3.cols(v[0], v[1], v[2])));
}
// a triangle's 3 x 2 F (columns f0, f1): the 3 x 2 R as its two columns
export function polarRotation2(f0, f1) {
	const a = v3.dot(f0, f0), b = v3.dot(f0, f1), d = v3.dot(f1, f1);
	const angle = 0.5 * Math.atan2(2 * b, a - d), c = Math.cos(angle), s = Math.sin(angle);
	let u0 = v3.add(v3.scale(f0, c), v3.scale(f1, s)), u1 = v3.add(v3.scale(f0, -s), v3.scale(f1, c));
	const l0 = v3.len(u0);
	u0 = l0 > 0 ? v3.scale(u0, 1 / l0) : [1, 0, 0];
	u1 = v3.sub(u1, v3.scale(u0, v3.dot(u1, u0)));
	const l1 = v3.len(u1);
	u1 = l1 > 1e-9 * (l0 + 1e-30) ? v3.scale(u1, 1 / l1) : perpendicular(u0);
	return [v3.sub(v3.scale(u0, c), v3.scale(u1, s)), v3.add(v3.scale(u0, s), v3.scale(u1, c))];
}

// A sparse matrix of 3 x 3 blocks, a row of blocks per particle
// (opencloth/block_sparse.h): blockPattern(cols) from each row's columns (sets;
// the row's own column added) gives { start, col, diag, slot(i, j) }, the
// values a Float64Array of 9 per block (row-major); blockJacobiPcg solves
// A x = b over the free rows (invMass > 0) by conjugate gradients
// preconditioned with the diagonal blocks' inverses, from x, until
// |r| <= tolerance |b| or maxIterations, and returns the iterations
// (CorotatedFem's and MeshlessCloth's implicit steps).
// OGC's contacts in an implicit step (#96; opencloth::OgcAddForces,
// OgcAddProduct, OgcAddDiagonal, OgcImplicitExtra), on terms { i, w, force,
// m (9, row-major) } (collision.OgcContactEnergy.implicitTerms) and vectors
// of 3 n: b += scale w_k force; y += scale w_k M sum_l w_l x_l; diag (9 n)
// += scale w_k^2 M, on the free particles; the extra of blockJacobiPcg
export function ogcAddForces(terms, scale, invMass, b) {
	for (const t of terms)
		for (let k = 0; k < 4; k++) {
			const i = t.i[k];
			if (invMass[i] > 0) for (let c = 0; c < 3; c++) b[3 * i + c] += scale * t.w[k] * t.force[c];
		}
}
export function ogcAddProduct(terms, scale, invMass, x, y) {
	for (const t of terms) {
		let z0 = 0, z1 = 0, z2 = 0;
		for (let l = 0; l < 4; l++) { const j = 3 * t.i[l], w = t.w[l]; z0 += w * x[j]; z1 += w * x[j + 1]; z2 += w * x[j + 2]; }
		const m = t.m, mz = [m[0] * z0 + m[1] * z1 + m[2] * z2, m[3] * z0 + m[4] * z1 + m[5] * z2, m[6] * z0 + m[7] * z1 + m[8] * z2];
		for (let k = 0; k < 4; k++) {
			const i = t.i[k];
			if (invMass[i] > 0) for (let c = 0; c < 3; c++) y[3 * i + c] += scale * t.w[k] * mz[c];
		}
	}
}
export function ogcAddDiagonal(terms, scale, invMass, diag) {
	for (const t of terms)
		for (let k = 0; k < 4; k++) {
			const i = t.i[k];
			if (invMass[i] > 0) for (let e = 0; e < 9; e++) diag[9 * i + e] += scale * t.w[k] * t.w[k] * t.m[e];
		}
}
export function ogcImplicitExtra(terms, h, invMass, n) {
	const diag = new Float64Array(9 * n);
	ogcAddDiagonal(terms, h * h, invMass, diag);
	return { diag, add: (x, y) => ogcAddProduct(terms, h * h, invMass, x, y) };
}

export function blockPattern(cols) {
	const n = cols.length, start = new Int32Array(n + 1), col = [];
	for (let i = 0; i < n; i++) { cols[i].add(i); start[i] = col.length; col.push(...[...cols[i]].sort((a, b) => a - b)); }
	start[n] = col.length;
	const pat = { start, col: Int32Array.from(col) };
	pat.slot = (i, j) => {
		let lo = start[i], hi = start[i + 1];
		while (lo < hi) { const m = (lo + hi) >> 1; if (pat.col[m] < j) lo = m + 1; else hi = m; }
		return lo < start[i + 1] && pat.col[lo] === j ? lo : -1;
	};
	pat.diag = Int32Array.from({ length: n }, (_, i) => pat.slot(i, i));
	return pat;
}
// With 'extra' ({ diag: 9 n, add(x, y) }, opencloth::BlockExtra: what a
// solver adds to A outside its pattern, #96's self-contacts), A is the
// pattern's blocks plus extra's.
export function blockJacobiPcg(pat, A, invMass, b, v, tolerance, maxIterations, extra = null) {
	// the preconditioner's blocks in one array (free[i]: row i is free), the
	// products written out: the arithmetic of m3.inv and m3.vec, without
	// their arrays
	const n = pat.diag.length, pre = new Float64Array(9 * n), free = new Uint8Array(n), start = pat.start, col = pat.col;
	for (let i = 0; i < n; i++) {
		if (!(invMass[i] > 0)) continue;
		free[i] = 1;
		const block = A.slice(9 * pat.diag[i], 9 * pat.diag[i] + 9);
		if (extra && extra.diag) for (let k = 0; k < 9; k++) block[k] += extra.diag[9 * i + k];
		pre.set(m3.inv(block), 9 * i);
	}
	const mulA0 = (x, y) => {
		for (let i = 0; i < n; i++) {
			let s0 = 0, s1 = 0, s2 = 0;
			if (free[i])
				for (let k = start[i], end = start[i + 1]; k < end; k++) {
					const j = 3 * col[k], o = 9 * k, x0 = x[j], x1 = x[j + 1], x2 = x[j + 2];
					s0 += A[o] * x0 + A[o + 1] * x1 + A[o + 2] * x2;
					s1 += A[o + 3] * x0 + A[o + 4] * x1 + A[o + 5] * x2;
					s2 += A[o + 6] * x0 + A[o + 7] * x1 + A[o + 8] * x2;
				}
			y[3 * i] = s0; y[3 * i + 1] = s1; y[3 * i + 2] = s2;
		}
	};
	const mulA = extra ? (x, y) => { mulA0(x, y); extra.add(x, y); } : mulA0;
	const precond = (r, z) => {
		for (let i = 0; i < n; i++) {
			const k = 3 * i, o = 9 * i;
			if (!free[i]) { z[k] = z[k + 1] = z[k + 2] = 0; continue; }
			const r0 = r[k], r1 = r[k + 1], r2 = r[k + 2];
			z[k] = pre[o] * r0 + pre[o + 1] * r1 + pre[o + 2] * r2;
			z[k + 1] = pre[o + 3] * r0 + pre[o + 4] * r1 + pre[o + 5] * r2;
			z[k + 2] = pre[o + 6] * r0 + pre[o + 7] * r1 + pre[o + 8] * r2;
		}
	};
	const dot = (a, c) => { let s = 0; for (let k = 0; k < a.length; k++) s += a[k] * c[k]; return s; };
	const q = new Float64Array(3 * n), r = new Float64Array(3 * n), z = new Float64Array(3 * n), d = new Float64Array(3 * n);
	mulA(v, q);
	for (let k = 0; k < 3 * n; k++) r[k] = b[k] - q[k];
	precond(r, z); d.set(z);
	const limit = tolerance * tolerance * dot(b, b);
	let rz = dot(r, z), iterations = 0;
	while (iterations < maxIterations && dot(r, r) > limit) {
		mulA(d, q);
		const dq = dot(d, q);
		if (!(Math.abs(dq) > 0)) break;
		const alpha = rz / dq;
		for (let k = 0; k < 3 * n; k++) { v[k] += alpha * d[k]; r[k] -= alpha * q[k]; }
		precond(r, z);
		const rzNew = dot(r, z), beta = rzNew / rz;
		rz = rzNew;
		for (let k = 0; k < 3 * n; k++) d[k] = z[k] + beta * d[k];
		iterations++;
	}
	return iterations;
}

export class CorotatedFem {
	constructor() {
		this.massDamping = 1; this.stiffnessDamping = 0; this.stiffnessWarping = true;
		this.tolerance = 0.001; this.maxIterations = 100;
		this.plasticity = false; this.yieldStrain = 0.04; this.creep = 0.2; this.maxPlastic = 0.2;
		this.iterations = 0; this.elements = []; this.bend = [];
		this.selfContacts = null;		// the self-contacts in the implicit step (#96; collision.OgcContactEnergy)
	}
	// a soft body's tetrahedra, Young's modulus (Pa), Poisson's ratio
	initTets(body, young, poisson) {
		this.elements = []; this.bend = []; this.tets = true;
		for (let t = 0; t < body.tets.length / 4; t++) this.addElement(body.tets.subarray(4 * t, 4 * t + 4), body.particles, young, poisson);
		this.buildPattern(body.particles.n);
	}
	// a cloth's triangles (Young's modulus x thickness in N/m) and bending springs
	initTriangles(cloth, young, poisson, ksBend, kdBend) {
		this.elements = []; this.bend = []; this.tets = false;
		for (let t = 0; t < cloth.triangles.length / 3; t++) this.addElement(cloth.triangles.subarray(3 * t, 3 * t + 3), cloth.particles, young, poisson);
		for (let b = 0; b < cloth.bendingRest.length; b++)
			this.bend.push({ a: cloth.bending[3 * b], b: cloth.bending[3 * b + 1], rest: cloth.bendingRest[b], ks: ksBend, kd: kdBend });
		this.buildPattern(cloth.particles.n);
	}
	addElement(v, p, young, poisson) {
		const pos = (i) => [p.x[i], p.y[i], p.z[i]];
		const n = v.length, x = Array.from(v, pos), e = { n, v: Array.from(v), plastic: [0, 0, 0, 0, 0, 0] };
		let d;
		if (n === 4) {
			d = 3;
			const dm = m3.cols(v3.sub(x[1], x[0]), v3.sub(x[2], x[0]), v3.sub(x[3], x[0]));
			e.dmInv = m3.inv(dm); e.size = m3.det(dm) / 6; e.rest = x;
			e.frame = [1, 0, 0, 0, 1, 0, 0, 0, 1];
		} else {
			d = 2;
			const e1 = v3.sub(x[1], x[0]), e2 = v3.sub(x[2], x[0]), l1 = v3.len(e1), t = v3.scale(e1, 1 / l1), e2t = v3.dot(e2, t);
			const side = v3.sub(e2, v3.scale(t, e2t)), e2s = v3.len(side), s = v3.scale(side, 1 / e2s);
			e.dmInv = [1 / l1, -e2t / (l1 * e2s), 0, 0, 1 / e2s, 0, 0, 0, 0];
			e.size = 0.5 * l1 * e2s; e.rest = [[0, 0, 0], [l1, 0, 0], [e2t, e2s, 0]];
			e.frame = m3.cols(t, s, [0, 0, 0]);
		}
		e.r = e.frame;
		e.b = [[0, 0, 0]];
		for (let j = 0; j < d; j++) { e.b.push(m3.row(e.dmInv, j)); e.b[0] = v3.sub(e.b[0], e.b[j + 1]); }
		const mu = young / (2 * (1 + poisson)), lambda = d === 3 ? young * poisson / ((1 + poisson) * (1 - 2 * poisson)) : young * poisson / (1 - poisson * poisson);
		this.lame = { mu, lambda };
		e.k = [];
		for (let i = 0; i < n; i++) {
			e.k.push([]);
			for (let j = 0; j < n; j++) {
				const bi = e.b[i], bj = e.b[j], bb = v3.dot(bi, bj), k = new Array(9);
				for (let r = 0; r < 3; r++)
					for (let c = 0; c < 3; c++)
						k[3 * r + c] = e.size * (lambda * bi[r] * bj[c] + mu * bj[r] * bi[c] + (r === c && r < d ? mu * bb : 0));
				e.k[i].push(k);
			}
		}
		// sum_j K_ij rest_j, constant: f0's (as v3.add and m3.vec would sum it)
		e.krest = [];
		for (let i = 0; i < n; i++) {
			let k0 = 0, k1 = 0, k2 = 0;
			for (let j = 0; j < n; j++) {
				const k = e.k[i][j], x = e.rest[j];
				k0 += k[0] * x[0] + k[1] * x[1] + k[2] * x[2];
				k1 += k[3] * x[0] + k[4] * x[1] + k[5] * x[2];
				k2 += k[6] * x[0] + k[7] * x[1] + k[8] * x[2];
			}
			e.krest.push([k0, k1, k2]);
		}
		this.elements.push(e);
	}
	buildPattern(n) {
		const cols = Array.from({ length: n }, () => new Set());
		for (const e of this.elements) for (const i of e.v) for (const j of e.v) cols[i].add(j);
		for (const s of this.bend) { cols[s.a].add(s.b); cols[s.b].add(s.a); }
		this.pattern = blockPattern(cols);
		const col = this.pattern.col, slot = this.pattern.slot;
		this.start = this.pattern.start; this.col = col; this.diag = this.pattern.diag;
		for (const e of this.elements) e.slot = e.v.map((i) => e.v.map((j) => slot(i, j)));
		for (const s of this.bend) s.slot = [slot(s.a, s.a), slot(s.a, s.b), slot(s.b, s.a), slot(s.b, s.b)];
		this.kmat = new Float64Array(9 * col.length); this.amat = new Float64Array(9 * col.length);
		this.n = n;
	}
	updateRotations(p) {
		const pos = (i) => [p.x[i], p.y[i], p.z[i]];
		for (const e of this.elements) {
			if (!this.stiffnessWarping) { e.r = e.frame; continue; }
			const x0 = pos(e.v[0]);
			if (e.n === 4) {
				const ds = m3.cols(v3.sub(pos(e.v[1]), x0), v3.sub(pos(e.v[2]), x0), v3.sub(pos(e.v[3]), x0));
				e.r = polarRotation(m3.mul(ds, e.dmInv));
			} else {
				const a = e.v[0], b = e.v[1], c = e.v[2], di = e.dmInv;
				const d1x = p.x[b] - p.x[a], d1y = p.y[b] - p.y[a], d1z = p.z[b] - p.z[a], d2x = p.x[c] - p.x[a], d2y = p.y[c] - p.y[a], d2z = p.z[c] - p.z[a];
				const f0 = [d1x * di[0] + d2x * di[3], d1y * di[0] + d2y * di[3], d1z * di[0] + d2z * di[3]];
				const f1 = [d1x * di[1] + d2x * di[4], d1y * di[1] + d2y * di[4], d1z * di[1] + d2z * di[4]];
				const [r0, r1] = polarRotation2(f0, f1);
				e.r = m3.cols(r0, r1, [0, 0, 0]);
			}
		}
	}
	// K' = R K R^T into kmat, f0 = -R K x_rest
	assemble() {
		const K = this.kmat;
		K.fill(0);
		if (!this.f0 || this.f0.length !== 3 * this.n) this.f0 = new Float64Array(3 * this.n);
		const f0 = this.f0;
		f0.fill(0);
		for (const e of this.elements) {
			// R K R^T written out, as m3.mul(m3.mul(r, k), m3.t(r)); a triangle's
			// R (third column 0) and K (third row and column 0) without the terms
			// that are 0 (the same values, but for the sign of a zero)
			const [r0, r1, r2, r3, r4, r5, r6, r7, r8] = e.r, tet = e.n === 4;
			for (let i = 0; i < e.n; i++) {
				for (let j = 0; j < e.n; j++) {
					const k = e.k[i][j], o = 9 * e.slot[i][j];
					if (tet) {
						const k0 = k[0], k1 = k[1], k2 = k[2], k3 = k[3], k4 = k[4], k5 = k[5], k6 = k[6], k7 = k[7], k8 = k[8];
						const t0 = r0 * k0 + r1 * k3 + r2 * k6, t1 = r0 * k1 + r1 * k4 + r2 * k7, t2 = r0 * k2 + r1 * k5 + r2 * k8;
						const t3 = r3 * k0 + r4 * k3 + r5 * k6, t4 = r3 * k1 + r4 * k4 + r5 * k7, t5 = r3 * k2 + r4 * k5 + r5 * k8;
						const t6 = r6 * k0 + r7 * k3 + r8 * k6, t7 = r6 * k1 + r7 * k4 + r8 * k7, t8 = r6 * k2 + r7 * k5 + r8 * k8;
						K[o] += t0 * r0 + t1 * r1 + t2 * r2; K[o + 1] += t0 * r3 + t1 * r4 + t2 * r5; K[o + 2] += t0 * r6 + t1 * r7 + t2 * r8;
						K[o + 3] += t3 * r0 + t4 * r1 + t5 * r2; K[o + 4] += t3 * r3 + t4 * r4 + t5 * r5; K[o + 5] += t3 * r6 + t4 * r7 + t5 * r8;
						K[o + 6] += t6 * r0 + t7 * r1 + t8 * r2; K[o + 7] += t6 * r3 + t7 * r4 + t8 * r5; K[o + 8] += t6 * r6 + t7 * r7 + t8 * r8;
					} else {
						const k0 = k[0], k1 = k[1], k3 = k[3], k4 = k[4];
						const t0 = r0 * k0 + r1 * k3, t1 = r0 * k1 + r1 * k4, t3 = r3 * k0 + r4 * k3, t4 = r3 * k1 + r4 * k4, t6 = r6 * k0 + r7 * k3, t7 = r6 * k1 + r7 * k4;
						K[o] += t0 * r0 + t1 * r1; K[o + 1] += t0 * r3 + t1 * r4; K[o + 2] += t0 * r6 + t1 * r7;
						K[o + 3] += t3 * r0 + t4 * r1; K[o + 4] += t3 * r3 + t4 * r4; K[o + 5] += t3 * r6 + t4 * r7;
						K[o + 6] += t6 * r0 + t7 * r1; K[o + 7] += t6 * r3 + t7 * r4; K[o + 8] += t6 * r6 + t7 * r7;
					}
				}
				const [x0, x1, x2] = e.krest[i], o = 3 * e.v[i];		// f0 -= R K rest
				f0[o] -= r0 * x0 + r1 * x1 + r2 * x2; f0[o + 1] -= r3 * x0 + r4 * x1 + r5 * x2; f0[o + 2] -= r6 * x0 + r7 * x1 + r8 * x2;
			}
		}
	}
	elasticForces(p) {
		this.updateRotations(p); this.assemble();
		const f = new Float64Array(3 * this.n);
		for (let i = 0; i < this.n; i++)
			for (let k = this.start[i]; k < this.start[i + 1]; k++) {
				const j = this.col[k], o = 9 * k;
				for (let r = 0; r < 3; r++) f[3 * i + r] -= this.kmat[o + 3 * r] * p.x[j] + this.kmat[o + 3 * r + 1] * p.y[j] + this.kmat[o + 3 * r + 2] * p.z[j];
			}
		for (let k = 0; k < 3 * this.n; k++) f[k] -= this.f0[k];
		return f;
	}
	// one implicit step: gravity [x, y, z] on the free particles, the mouse { index, target, ks, kd, maxForce },
	// external forces (a vec array in N, e.g. the wind, or null)
	step(p, gravity, mouse, h, external = null) {
		const n = this.n, f = this.elasticForces(p);
		for (let i = 0; i < n; i++) if (p.invMass[i] > 0) for (let r = 0; r < 3; r++) f[3 * i + r] += p.mass[i] * gravity[r];
		if (external) for (let i = 0; i < n; i++) if (p.invMass[i] > 0) { f[3 * i] += external.x[i]; f[3 * i + 1] += external.y[i]; f[3 * i + 2] += external.z[i]; }
		if (this.plasticity && this.tets) this.addPlasticity(p, h, f);
		const A = this.amat, c = h * this.stiffnessDamping + h * h;
		for (let k = 0; k < A.length; k++) A[k] = c * this.kmat[k];
		for (let i = 0; i < n; i++) { const m = p.mass[i] * (1 + h * this.massDamping), o = 9 * this.diag[i]; A[o] += m; A[o + 4] += m; A[o + 8] += m; }
		const dv = new Float64Array(3 * n);
		for (const s of this.bend) {
			const dx = p.x[s.a] - p.x[s.b], dy = p.y[s.a] - p.y[s.b], dz = p.z[s.a] - p.z[s.b], l = len3(dx, dy, dz);
			if (l < 1e-6) continue;
			const nn = [dx / l, dy / l, dz / l], vel = [p.vx[s.a] - p.vx[s.b], p.vy[s.a] - p.vy[s.b], p.vz[s.a] - p.vz[s.b]];
			const fs = -s.ks * (l - s.rest) + s.kd * (vel[0] * dx + vel[1] * dy + vel[2] * dz) / l;
			for (let r = 0; r < 3; r++) {
				if (p.invMass[s.a] > 0) f[3 * s.a + r] += fs * nn[r];
				if (p.invMass[s.b] > 0) f[3 * s.b + r] -= fs * nn[r];
			}
			const t = Math.max(0, 1 - s.rest / l);		// the clamped Hessian (opencloth::DistanceHessian)
			for (let r = 0; r < 3; r++)
				for (let q = 0; q < 3; q++) {
					const nq = nn[r] * nn[q], blk = h * h * s.ks * (nq + t * ((r === q ? 1 : 0) - nq)) - h * s.kd * nq;
					A[9 * s.slot[0] + 3 * r + q] += blk; A[9 * s.slot[3] + 3 * r + q] += blk;
					A[9 * s.slot[1] + 3 * r + q] -= blk; A[9 * s.slot[2] + 3 * r + q] -= blk;
					dv[3 * s.a + r] -= h * s.kd * nq * vel[q];
					dv[3 * s.b + r] += h * s.kd * nq * vel[q];
				}
		}
		if (mouse.index !== -1) {
			const i = mouse.index, m = core_mouse(mouse, p, i);
			for (let r = 0; r < 3; r++) f[3 * i + r] += m.f[r];
			for (let k = 0; k < 9; k++) A[9 * this.diag[i] + k] -= h * m.kv[k] + h * h * m.kx[k];
			const vi = [p.vx[i], p.vy[i], p.vz[i]], kvv = m3.vec(m.kv, vi);
			for (let r = 0; r < 3; r++) dv[3 * i + r] -= h * kvv[r];
		}
		const b = new Float64Array(3 * n), v = new Float64Array(3 * n);
		for (let i = 0; i < n; i++) {
			if (p.invMass[i] === 0) continue;
			b[3 * i] = p.mass[i] * p.vx[i] + h * f[3 * i] + dv[3 * i];
			b[3 * i + 1] = p.mass[i] * p.vy[i] + h * f[3 * i + 1] + dv[3 * i + 1];
			b[3 * i + 2] = p.mass[i] * p.vz[i] + h * f[3 * i + 2] + dv[3 * i + 2];
			v[3 * i] = p.vx[i]; v[3 * i + 1] = p.vy[i]; v[3 * i + 2] = p.vz[i];
		}
		// the self-contacts (#96): their push in b, their blocks beside the pattern's
		const terms = this.selfContacts ? this.selfContacts.implicitTerms(p, { x: p.vx, y: p.vy, z: p.vz }, h) : [];
		ogcAddForces(terms, h, p.invMass, b);
		this.iterations = blockJacobiPcg(this.pattern, A, p.invMass, b, v, this.tolerance, this.maxIterations, terms.length ? ogcImplicitExtra(terms, h, p.invMass, n) : null);
		for (let i = 0; i < n; i++) {
			if (p.invMass[i] === 0) continue;
			p.vx[i] = v[3 * i]; p.vy[i] = v[3 * i + 1]; p.vz[i] = v[3 * i + 2];
			p.x[i] += h * p.vx[i]; p.y[i] += h * p.vy[i]; p.z[i] += h * p.vz[i];
		}
	}
	addPlasticity(p, h, f) {
		const { lambda, mu } = this.lame, d0 = lambda + 2 * mu, d1 = lambda, d2 = mu;
		for (const e of this.elements) {
			const total = [0, 0, 0, 0, 0, 0], rt = m3.t(e.r);
			for (let j = 0; j < 4; j++) {
				const u = v3.sub(m3.vec(rt, [p.x[e.v[j]], p.y[e.v[j]], p.z[e.v[j]]]), e.rest[j]), [b, c, d] = e.b[j];
				total[0] += b * u[0]; total[1] += c * u[1]; total[2] += d * u[2];
				total[3] += c * u[0] + b * u[1]; total[4] += d * u[0] + b * u[2]; total[5] += d * u[1] + c * u[2];
			}
			const elastic = total.map((t, i) => t - e.plastic[i]);
			if (Math.hypot(...elastic) > this.yieldStrain) { const amount = h * Math.min(this.creep, 1 / h); for (let i = 0; i < 6; i++) e.plastic[i] += amount * elastic[i]; }
			const pn = Math.hypot(...e.plastic);
			if (pn > this.maxPlastic) for (let i = 0; i < 6; i++) e.plastic[i] *= this.maxPlastic / pn;
			const ep = e.plastic;
			for (let k = 0; k < 4; k++) {
				const [b, c, d] = e.b[k];
				const fp = [b * d0 * ep[0] + b * d1 * ep[1] + b * d1 * ep[2] + c * d2 * ep[3] + d * d2 * ep[4],
					c * d1 * ep[0] + c * d0 * ep[1] + c * d1 * ep[2] + b * d2 * ep[3] + d * d2 * ep[5],
					d * d1 * ep[0] + d * d1 * ep[1] + d * d0 * ep[2] + b * d2 * ep[4] + c * d2 * ep[5]];
				const g = m3.vec(e.r, v3.scale(fp, e.size));
				for (let r = 0; r < 3; r++) f[3 * e.v[k] + r] += g[r];
			}
		}
	}
	// what a debug view draws per element (opencloth::CorotatedFem::ElementStates):
	// corners, rotation (9, row by row), strain, von Mises stress, plastic
	// strain, volume (area) ratio and turn angle (radians)
	elementStates(p) {
		const pos = (i) => [p.x[i], p.y[i], p.z[i]], { lambda, mu } = this.lame;
		return this.elements.map((e) => {
			const x0 = pos(e.v[0]);
			let r, s, d, volumeRatio, angle;
			if (e.n === 4) {
				d = 3;
				const f = m3.mul(m3.cols(v3.sub(pos(e.v[1]), x0), v3.sub(pos(e.v[2]), x0), v3.sub(pos(e.v[3]), x0)), e.dmInv);
				r = polarRotation(f); volumeRatio = m3.det(f);
				const rf = m3.mul(m3.t(r), f);
				s = [[rf[0], rf[1], rf[2]], [rf[3], rf[4], rf[5]], [rf[6], rf[7], rf[8]]];
				angle = Math.acos(Math.max(-1, Math.min(1, (r[0] + r[4] + r[8] - 1) / 2)));
			} else {
				d = 2;
				const d1 = v3.sub(pos(e.v[1]), x0), d2 = v3.sub(pos(e.v[2]), x0), di = e.dmInv;
				const f0 = v3.add(v3.scale(d1, di[0]), v3.scale(d2, di[3])), f1 = v3.add(v3.scale(d1, di[1]), v3.scale(d2, di[4]));
				const [r0, r1] = polarRotation2(f0, f1);
				r = m3.cols(r0, r1, [0, 0, 0]); volumeRatio = v3.len(v3.cross(f0, f1));
				s = [[v3.dot(r0, f0), v3.dot(r0, f1)], [v3.dot(r1, f0), v3.dot(r1, f1)]];
				const t = m3.col(e.frame, 0), sd = m3.col(e.frame, 1);
				const trace = v3.dot(r0, t) + v3.dot(r1, sd) + v3.dot(v3.cross(r0, r1), v3.cross(t, sd));
				angle = Math.acos(Math.max(-1, Math.min(1, (trace - 1) / 2)));
			}
			const eps = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
			let tr = 0, norm = 0;
			for (let i = 0; i < d; i++) for (let j = 0; j < d; j++) { eps[i][j] = 0.5 * (s[i][j] + s[j][i]) - (i === j ? 1 : 0); norm += eps[i][j] ** 2; }
			for (let i = 0; i < d; i++) tr += eps[i][i];
			const sig = eps.map((row, i) => row.map((v, j) => 2 * mu * v + (i === j && i < d ? lambda * tr : 0)));
			const vm2 = sig[0][0] ** 2 + sig[1][1] ** 2 + sig[2][2] ** 2 - sig[0][0] * sig[1][1] - sig[1][1] * sig[2][2] - sig[2][2] * sig[0][0] +
				3 * (sig[0][1] ** 2 + sig[1][2] ** 2 + sig[0][2] ** 2);
			return { corners: e.n, v: e.v, rotation: r, strain: Math.sqrt(norm), stress: Math.sqrt(Math.max(0, vm2)),
				plastic: Math.hypot(...e.plastic), volumeRatio, angle };
		});
	}
	elasticEnergy(p) {
		this.updateRotations(p);
		let energy = 0;
		for (const e of this.elements) {
			const rt = m3.t(e.r), u = e.v.map((i, k) => v3.sub(m3.vec(rt, [p.x[i], p.y[i], p.z[i]]), e.rest[k]));
			for (let i = 0; i < e.n; i++) for (let j = 0; j < e.n; j++) energy += 0.5 * v3.dot(u[i], m3.vec(e.k[i][j], u[j]));
		}
		return energy;
	}
}
// the mouse spring's force (velocity included) and Jacobians at particle i
// ---------------------------------------------------------------- meshless finite elements
// opencloth::ListMeshlessFem (#81): meshless FEM as the GPU computes it
// (gpu_method.js's GpuMeshlessFem), operation for operation, from an
// initialised MeshlessFem: each particle's neighbours (j, d_j) and holders
// (the phyxels k that have it as a neighbour, (k, d of k's fit), increasing
// k) as lists; each force evaluation every phyxel's F (meshless/stress.frag)
// then each particle's gathered force (meshless/forces.frag); leapfrog, the
// obstacles after (pushed out, contactVelocity with 'friction').
export class ListMeshlessFem {
	init(fem, p) {
		const n = p.n;
		Object.assign(this, { young: fem.young, poisson: fem.poisson, volumeStiffness: fem.volumeStiffness, damping: fem.damping,
			massDamping: fem.massDamping, friction: 0.2 });
		this.rest = fem.rest; this.volume = fem.volume; this.di = fem.di;
		this.neighbours = fem.neighbours.map((list, k) => list.map((j, m) => ({ index: j, d: fem.d[k][m] })));
		this.holders = Array.from({ length: n }, () => []);
		this.neighbours.forEach((list, k) => list.forEach((it) => this.holders[it.index].push({ index: k, d: it.d })));
		this.stress = new Array(n);
		this.a0 = new Float64Array(3 * n); this.a1 = new Float64Array(3 * n);
	}
	accelerations(p, gravity, mouse, a) {
		const n = p.n, r = this.rest, v = this.volume;
		const d15 = this.young / (1 + this.poisson) / (1 - 2 * this.poisson);
		const c0 = (1 - this.poisson) * d15, c1 = this.poisson * d15, c2 = this.young / 2 / (1 + this.poisson);
		for (let k = 0; k < n; k++) {		// 1. each phyxel's F (row-major)
			const ux = p.x[k] - r.x[k], uy = p.y[k] - r.y[k], uz = p.z[k] - r.z[k];
			const j = [1, 0, 0, 0, 1, 0, 0, 0, 1];
			for (const it of this.neighbours[k]) {
				const q = it.index, dx = p.x[q] - r.x[q] - ux, dy = p.y[q] - r.y[q] - uy, dz = p.z[q] - r.z[q] - uz, d = it.d;
				j[0] += dx * d[0]; j[1] += dx * d[1]; j[2] += dx * d[2];
				j[3] += dy * d[0]; j[4] += dy * d[1]; j[5] += dy * d[2];
				j[6] += dz * d[0]; j[7] += dz * d[1]; j[8] += dz * d[2];
			}
			const [a0, a1, a2, a3, a4, a5, a6, a7, a8] = j;
			const exx = a0 * a0 + a3 * a3 + a6 * a6 - 1, eyy = a1 * a1 + a4 * a4 + a7 * a7 - 1, ezz = a2 * a2 + a5 * a5 + a8 * a8 - 1;
			const exy = a0 * a1 + a3 * a4 + a6 * a7, eyz = a1 * a2 + a4 * a5 + a7 * a8, exz = a0 * a2 + a3 * a5 + a6 * a8;
			const sxx = c0 * exx + c1 * eyy + c1 * ezz, syy = c1 * exx + c0 * eyy + c1 * ezz, szz = c1 * exx + c1 * eyy + c0 * ezz;
			const sxy = c2 * exy, syz = c2 * eyz, sxz = c2 * exz;
			const det = a0 * (a4 * a8 - a5 * a7) - a1 * (a3 * a8 - a5 * a6) + a2 * (a3 * a7 - a4 * a6);
			const ke = -2 * v[k], kv = -v[k] * this.volumeStiffness * (det - 1);
			this.stress[k] = [
				ke * (a0 * sxx + a1 * sxy + a2 * sxz) + kv * (a4 * a8 - a5 * a7), ke * (a0 * sxy + a1 * syy + a2 * syz) + kv * (a5 * a6 - a3 * a8),
				ke * (a0 * sxz + a1 * syz + a2 * szz) + kv * (a3 * a7 - a4 * a6), ke * (a3 * sxx + a4 * sxy + a5 * sxz) + kv * (a2 * a7 - a1 * a8),
				ke * (a3 * sxy + a4 * syy + a5 * syz) + kv * (a0 * a8 - a2 * a6), ke * (a3 * sxz + a4 * syz + a5 * szz) + kv * (a1 * a6 - a0 * a7),
				ke * (a6 * sxx + a7 * sxy + a8 * sxz) + kv * (a1 * a5 - a2 * a4), ke * (a6 * sxy + a7 * syy + a8 * syz) + kv * (a2 * a3 - a0 * a5),
				ke * (a6 * sxz + a7 * syz + a8 * szz) + kv * (a0 * a4 - a1 * a3)];
		}
		const fd = (t, d) => [t[0] * d[0] + t[1] * d[1] + t[2] * d[2], t[3] * d[0] + t[4] * d[1] + t[5] * d[2], t[6] * d[0] + t[7] * d[1] + t[8] * d[2]];
		for (let i = 0; i < n; i++) {		// 2. each particle's force, gathered
			if (p.invMass[i] === 0) { a[3 * i] = a[3 * i + 1] = a[3 * i + 2] = 0; continue; }
			const m = p.mass[i], c = this.damping + this.massDamping * m, own = fd(this.stress[i], this.di[i]);
			let fx = m * gravity[0] - c * p.vx[i] + own[0], fy = m * gravity[1] - c * p.vy[i] + own[1], fz = m * gravity[2] - c * p.vz[i] + own[2];
			for (const it of this.holders[i]) { const g = fd(this.stress[it.index], it.d); fx += g[0]; fy += g[1]; fz += g[2]; }
			if (mouse && i === mouse.index) {
				const f = { x: [0], y: [0], z: [0] };
				addMouseForce(mouse, p.x[i], p.y[i], p.z[i], p.vx[i], p.vy[i], p.vz[i], f, 0);
				fx += f.x[0]; fy += f.y[0]; fz += f.z[0];
			}
			a[3 * i] = fx / m; a[3 * i + 1] = fy / m; a[3 * i + 2] = fz / m;
		}
	}
	// one leapfrog substep of h; collide(x) pushes x = { x, y, z } out of the obstacles
	step(p, gravity, mouse, h, collide) {
		const n = p.n, a0 = this.a0, a1 = this.a1;
		this.accelerations(p, gravity, mouse, a0);
		for (let i = 0; i < n; i++) {
			if (p.invMass[i] === 0) continue;
			p.x[i] += h * p.vx[i] + a0[3 * i] * (h * h * 0.5);
			p.y[i] += h * p.vy[i] + a0[3 * i + 1] * (h * h * 0.5);
			p.z[i] += h * p.vz[i] + a0[3 * i + 2] * (h * h * 0.5);
		}
		this.accelerations(p, gravity, mouse, a1);
		for (let i = 0; i < n; i++) {
			if (p.invMass[i] === 0) continue;
			p.vx[i] += (a0[3 * i] + a1[3 * i]) * (h * 0.5); p.vy[i] += (a0[3 * i + 1] + a1[3 * i + 1]) * (h * 0.5); p.vz[i] += (a0[3 * i + 2] + a1[3 * i + 2]) * (h * 0.5);
		}
		const x0 = { x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z) };
		collide(p);
		for (let i = 0; i < n; i++) {
			if (p.invMass[i] === 0) { p.x[i] = x0.x[i]; p.y[i] = x0.y[i]; p.z[i] = x0.z[i]; continue; }
			const px = p.x[i] - x0.x[i], py = p.y[i] - x0.y[i], pz = p.z[i] - x0.z[i], len = Math.hypot(px, py, pz);
			if (len > 0) [p.vx[i], p.vy[i], p.vz[i]] = contactVelocity(p.vx[i], p.vy[i], p.vz[i], px / len, py / len, pz / len, this.friction);
		}
	}
}

// ---------------------------------------------------------------- meshless cloth
// opencloth::MeshlessCloth (#90), after Yuan, Chen and Gagalowicz, "Meshless
// Virtual Cloth" (MIRAGE 2009) and Yuan et al.'s MLPG paper (CMES 2008): the
// cloth a Kirchhoff-Love thin shell, interpolated by radial basis functions
// (multiquadric) with a quadratic polynomial in its (u, v) plane; K from each
// node's cell (MLPG sub-domain) by Gauss points, the cell turned by its node's
// rotation (Higham's iteration); implicit Euler with block-Jacobi PCG. The
// header core/include/opencloth/meshless_cloth.h has the equations.

// the shape functions at 'at' of the nodes uv ([u0, v0, u1, ...]), the
// multiquadric's c: { phi, d1 (u, v per node), d2 (uu, uv, vv per node) }, or null
export function meshlessShapeFunctions(uv, at, c) {
	const n = uv.length / 2, size = n + 6, k = 6, m = new Float64Array(size * size), b = new Float64Array(size * k), l = c;
	for (let i = 0; i < n; i++) {
		const ui = uv[2 * i], vi = uv[2 * i + 1];
		for (let j = 0; j < n; j++) { const du = ui - uv[2 * j], dv = vi - uv[2 * j + 1]; m[i * size + j] = Math.sqrt(du * du + dv * dv + c * c); }
		const x = (ui - at[0]) / l, y = (vi - at[1]) / l, pi = [1, x, y, x * x, x * y, y * y];
		for (let q = 0; q < 6; q++) { m[i * size + n + q] = pi[q]; m[(n + q) * size + i] = pi[q]; }
		const du = at[0] - ui, dv = at[1] - vi, r = Math.sqrt(du * du + dv * dv + c * c), r3 = r * r * r;
		b.set([r, du / r, dv / r, 1 / r - du * du / r3, -du * dv / r3, 1 / r - dv * dv / r3], i * k);
	}
	b[n * k] = 1; b[(n + 1) * k + 1] = 1 / l; b[(n + 2) * k + 2] = 1 / l;
	b[(n + 3) * k + 3] = 2 / (l * l); b[(n + 4) * k + 4] = 1 / (l * l); b[(n + 5) * k + 5] = 2 / (l * l);
	for (let col = 0; col < size; col++) {		// Gaussian elimination, partial pivoting
		let pv = col;
		for (let r = col + 1; r < size; r++) if (Math.abs(m[r * size + col]) > Math.abs(m[pv * size + col])) pv = r;
		const big = m[pv * size + col];
		if (!(Math.abs(big) > 1e-300)) return null;
		if (pv !== col) {
			for (let j = 0; j < size; j++) { const t = m[col * size + j]; m[col * size + j] = m[pv * size + j]; m[pv * size + j] = t; }
			for (let j = 0; j < k; j++) { const t = b[col * k + j]; b[col * k + j] = b[pv * k + j]; b[pv * k + j] = t; }
		}
		for (let r = col + 1; r < size; r++) {
			const f = m[r * size + col] / big;
			if (f === 0) continue;
			for (let j = col; j < size; j++) m[r * size + j] -= f * m[col * size + j];
			for (let j = 0; j < k; j++) b[r * k + j] -= f * b[col * k + j];
		}
	}
	for (let col = size - 1; col >= 0; col--)
		for (let j = 0; j < k; j++) {
			let s = b[col * k + j];
			for (let r = col + 1; r < size; r++) s -= m[col * size + r] * b[r * k + j];
			b[col * k + j] = s / m[col * size + col];
		}
	const phi = new Float64Array(n), d1 = new Float64Array(2 * n), d2 = new Float64Array(3 * n);
	for (let i = 0; i < n; i++) {
		phi[i] = b[i * k]; d1[2 * i] = b[i * k + 1]; d1[2 * i + 1] = b[i * k + 2];
		d2[3 * i] = b[i * k + 3]; d2[3 * i + 1] = b[i * k + 4]; d2[3 * i + 2] = b[i * k + 5];
	}
	return { phi, d1, d2 };
}

const GAUSS_RULES = {
	1: [[0], [2]], 2: [[-0.5773502691896258, 0.5773502691896258], [1, 1]],
	3: [[-0.7745966692414834, 0, 0.7745966692414834], [5 / 9, 8 / 9, 5 / 9]],
	4: [[-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526], [0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538]],
};
// the polar decomposition's rotation by Higham's iteration R <- (R + R^-T) / 2
function highamRotation(f) {
	let r = f;
	for (let it = 0; it < 40; it++) {
		const ri = m3.t(m3.inv(r)), next = r.map((x, k) => 0.5 * (x + ri[k]));
		let d = 0;
		for (let k = 0; k < 9; k++) d += (next[k] - r[k]) * (next[k] - r[k]);
		r = next;
		if (d < 1e-24) break;
	}
	return r;
}

export class MeshlessCloth {
	constructor() {
		Object.assign(this, { young: 1000, poisson: 0.3, thickness: 0.001, massDamping: 0.5, stiffnessDamping: 0, corotated: true,
			tolerance: 0.001, maxIterations: 200, support: 2.5, shape: 1, gauss: 3, iterations: 0,
			gpuIterations: 50, friction: 0.2, residual: 0, selfContacts: null,		// stepGpu's (GPU Meshless Cloth's twin); the self-contacts in the step (#96)
			wrapColumns: false });		// a sleeve: the columns go round (opencloth::MeshlessCloth::wrap_columns)
	}
	// the rest shape (the positions now) of the grids of columns x rows particles, 'spacing' apart
	init(p, columns, rows, spacing) {
		const n = p.n, perLayer = columns * rows;
		if (columns < 3 || rows < 3 || n % perLayer !== 0) throw new Error('MeshlessCloth: the particles are not grids of columns x rows');
		const c = this.shape * spacing, uOf = (i) => (i % columns) * spacing, vOf = (i) => (Math.floor(i / columns) % rows) * spacing;
		this.rest = { x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z) };
		const X = (i) => [this.rest.x[i], this.rest.y[i], this.rest.z[i]];
		// each node's support and its parameter coordinates from the node's (a sleeve's across the seam the short way)
		this.supportOf = [];
		const supportUv = [];
		for (let i = 0; i < n; i++) {
			const layer = Math.floor(i / perLayer), ci = i % columns, cj = Math.floor(i / columns) % rows;
			let s = [], uv = [];
			for (let radius = this.support; s.length < 10; radius += 0.5) {
				s = []; uv = [];
				const reach = Math.floor(radius);
				for (let dj = -reach; dj <= reach; dj++)
					for (let di = -reach; di <= reach; di++) {
						let ni = ci + di;
						const nj = cj + dj;
						if (this.wrapColumns) ni = ((ni % columns) + columns) % columns;
						if (ni < 0 || nj < 0 || ni >= columns || nj >= rows || di * di + dj * dj > radius * radius + 1e-9) continue;
						s.push(layer * perLayer + nj * columns + ni);
						uv.push((ci + di) * spacing, nj * spacing);
					}
			}
			this.supportOf.push(Int32Array.from(s));
			supportUv.push(uv);
		}
		const uvOf = (i) => supportUv[i];
		this.grad = []; this.restFrameInv = [];
		for (let i = 0; i < n; i++) {
			const sf = meshlessShapeFunctions(uvOf(i), [uOf(i), vOf(i)], c), s = this.supportOf[i];
			if (!sf) throw new Error('MeshlessCloth: singular shape functions');
			this.grad.push(sf.d1);
			let a1 = [0, 0, 0], a2 = [0, 0, 0];
			s.forEach((j, q) => { a1 = v3.add(a1, v3.scale(X(j), sf.d1[2 * q])); a2 = v3.add(a2, v3.scale(X(j), sf.d1[2 * q + 1])); });
			const nrm = v3.cross(a1, a2);
			this.restFrameInv.push(m3.inv(m3.cols(a1, a2, v3.scale(nrm, 1 / v3.len(nrm)))));
		}
		const cols = Array.from({ length: n }, () => new Set());
		for (let i = 0; i < n; i++) for (const a of this.supportOf[i]) for (const q of this.supportOf[i]) cols[a].add(q);
		this.pattern = blockPattern(cols);
		this.A = new Float64Array(9 * this.pattern.col.length);
		const dm = this.young / (1 - this.poisson * this.poisson), db = dm * this.thickness * this.thickness / 12;
		const [gx, gw] = GAUSS_RULES[this.gauss] || GAUSS_RULES[3];
		const umax = (columns - 1) * spacing, vmax = (rows - 1) * spacing;
		this.cellK = []; this.cellSlot = [];
		for (let i = 0; i < n; i++) {
			const s = this.supportOf[i], ns = s.length, uv = uvOf(i), kc = new Float64Array(9 * ns * ns), slot = new Int32Array(ns * ns);
			for (let a = 0; a < ns; a++) for (let q = 0; q < ns; q++) slot[a * ns + q] = this.pattern.slot(s[a], s[q]);
			const u0 = this.wrapColumns ? uOf(i) - spacing / 2 : Math.max(0, uOf(i) - spacing / 2), u1 = this.wrapColumns ? uOf(i) + spacing / 2 : Math.min(umax, uOf(i) + spacing / 2);
			const v0 = Math.max(0, vOf(i) - spacing / 2), v1 = Math.min(vmax, vOf(i) + spacing / 2);
			for (let gu = 0; gu < gx.length; gu++)
				for (let gv = 0; gv < gx.length; gv++) {
					const at = [(u0 + u1) / 2 + gx[gu] * (u1 - u0) / 2, (v0 + v1) / 2 + gx[gv] * (v1 - v0) / 2];
					const weight = gw[gu] * gw[gv] * (u1 - u0) * (v1 - v0) / 4, sf = meshlessShapeFunctions(uv, at, c);
					if (!sf) throw new Error('MeshlessCloth: singular shape functions');
					const { d1, d2 } = sf;
					let a1 = [0, 0, 0], a2 = [0, 0, 0], a11 = [0, 0, 0], a12 = [0, 0, 0], a22 = [0, 0, 0];
					for (let q = 0; q < ns; q++) {
						const x = X(s[q]);
						a1 = v3.add(a1, v3.scale(x, d1[2 * q])); a2 = v3.add(a2, v3.scale(x, d1[2 * q + 1]));
						a11 = v3.add(a11, v3.scale(x, d2[3 * q])); a12 = v3.add(a12, v3.scale(x, d2[3 * q + 1])); a22 = v3.add(a22, v3.scale(x, d2[3 * q + 2]));
					}
					const nrm = v3.cross(a1, a2), j = v3.len(nrm), a3 = v3.scale(nrm, 1 / j);
					const g11 = v3.dot(a1, a1), g12 = v3.dot(a1, a2), g22 = v3.dot(a2, a2), det = g11 * g22 - g12 * g12;
					const gi = [[g22 / det, -g12 / det], [-g12 / det, g11 / det]], ia = [0, 1, 0], ib = [0, 1, 1], h = [];
					for (let x = 0; x < 3; x++) {
						h.push([]);
						for (let y = 0; y < 3; y++) {
							const A = ia[x], B = ib[x], C = ia[y], D = ib[y];
							h[x].push(this.poisson * gi[A][B] * gi[C][D] + (1 - this.poisson) / 2 * (gi[A][C] * gi[B][D] + gi[A][D] * gi[B][C]));
						}
					}
					const aab = [a11, a22, a12], t1 = v3.cross(a2, a3), t2 = v3.cross(a3, a1), bm = [], bb = [];
					for (let q = 0; q < ns; q++) {
						const p1 = d1[2 * q], p2 = d1[2 * q + 1];
						bm.push(v3.scale(a1, p1), v3.scale(a2, p2), v3.add(v3.scale(a2, p1), v3.scale(a1, p2)));
						for (let x = 0; x < 3; x++) {
							const ab = aab[x], second = d2[3 * q + (x === 0 ? 0 : x === 1 ? 2 : 1)];
							let row = v3.add(v3.scale(a3, second), v3.scale(v3.add(v3.scale(v3.cross(a2, ab), p1), v3.scale(v3.cross(ab, a1), p2)), 1 / j));
							row = v3.sub(row, v3.scale(v3.add(v3.scale(t1, p1), v3.scale(t2, p2)), v3.dot(ab, a3) / j));
							bb.push(x === 2 ? v3.scale(row, 2) : row);
						}
					}
					const wj = weight * j;
					for (let a = 0; a < ns; a++)
						for (let q = 0; q < ns; q++) {
							const o = 9 * (a * ns + q);
							for (let x = 0; x < 3; x++)
								for (let y = 0; y < 3; y++) {
									const cm = wj * h[x][y] * dm, cb = wj * h[x][y] * db, m1 = bm[3 * a + x], m2 = bm[3 * q + y], b1 = bb[3 * a + x], b2 = bb[3 * q + y];
									for (let r = 0; r < 3; r++) for (let cc = 0; cc < 3; cc++) kc[o + 3 * r + cc] += cm * m1[r] * m2[cc] + cb * b1[r] * b2[cc];
								}
						}
				}
			this.cellK.push(kc); this.cellSlot.push(slot);
		}
		this.rot = Array.from({ length: n }, () => [1, 0, 0, 0, 1, 0, 0, 0, 1]);
		// the cells that hold each particle, (cell, place in its support), cell increasing: the GPU's order
		this.cellsOf = Array.from({ length: n }, () => []);
		for (let i = 0; i < n; i++) this.supportOf[i].forEach((j, a) => this.cellsOf[j].push({ cell: i, place: a }));
	}
	// stepGpu's gathered sum for particle j: -sum_I R_I sum_q K (R^T (x_q - x_I) - (X_q - X_I)) (w null) or sum_I R_I sum_q K R^T w_q
	gather(p, j, w) {
		const X = this.rest, sum = [0, 0, 0];
		for (const { cell: i, place } of this.cellsOf[j]) {
			const s = this.supportOf[i], ns = s.length, kc = this.cellK[i];
			const [r0, r1, r2, r3, r4, r5, r6, r7, r8] = this.rot[i];
			let a0 = 0, a1 = 0, a2 = 0;
			for (let q = 0; q < ns; q++) {
				const k = s[q];
				let dx, dy, dz;
				if (w) { dx = w[3 * k]; dy = w[3 * k + 1]; dz = w[3 * k + 2]; }
				else { dx = p.x[k] - p.x[i]; dy = p.y[k] - p.y[i]; dz = p.z[k] - p.z[i]; }
				let u0 = r0 * dx + r3 * dy + r6 * dz, u1 = r1 * dx + r4 * dy + r7 * dz, u2 = r2 * dx + r5 * dy + r8 * dz;
				if (!w) { u0 -= X.x[k] - X.x[i]; u1 -= X.y[k] - X.y[i]; u2 -= X.z[k] - X.z[i]; }
				const o = 9 * (place * ns + q);
				a0 += kc[o] * u0 + kc[o + 1] * u1 + kc[o + 2] * u2;
				a1 += kc[o + 3] * u0 + kc[o + 4] * u1 + kc[o + 5] * u2;
				a2 += kc[o + 6] * u0 + kc[o + 7] * u1 + kc[o + 8] * u2;
			}
			sum[0] += r0 * a0 + r1 * a1 + r2 * a2; sum[1] += r3 * a0 + r4 * a1 + r5 * a2; sum[2] += r6 * a0 + r7 * a1 + r8 * a2;
		}
		return w ? sum : [-sum[0], -sum[1], -sum[2]];
	}
	// GPU Meshless Cloth's step, its CPU twin (opencloth::MeshlessCloth::StepGpu): the
	// gathered forces and products, gpuIterations of plain conjugate gradients,
	// x' = x + h v' (a pinned dragged particle moved to the target), then collide(p)
	stepGpu(p, gravity, mouse, h, drag, collide) {
		const n = p.n;
		for (const k of ['gb', 'gx', 'gr', 'gp', 'gu', 'gvel', 'gnext']) if (!this[k] || this[k].length !== 3 * n) this[k] = new Float64Array(3 * n);
		const { gb: b, gx: x, gr: r, gp: pv, gu: u, gvel: vel, gnext: next } = this;
		this.updateRotations(p);
		for (let i = 0; i < n; i++) {
			const k3 = 3 * i;
			if (p.invMass[i] === 0) { b[k3] = b[k3 + 1] = b[k3 + 2] = 0; continue; }
			const m = p.mass[i], vx = p.vx[i], vy = p.vy[i], vz = p.vz[i], fe = this.gather(p, i, null);
			let fx = m * gravity[0] + fe[0], fy = m * gravity[1] + fe[1], fz = m * gravity[2] + fe[2], dvx = 0, dvy = 0, dvz = 0;
			if (i === drag.index) {
				const f = { x: [0], y: [0], z: [0] };
				addMouseForce({ ...mouse, target: drag.target }, p.x[i], p.y[i], p.z[i], vx, vy, vz, f, 0);
				fx += f.x[0]; fy += f.y[0]; fz += f.z[0];
				const dx = p.x[i] - drag.target[0], dy = p.y[i] - drag.target[1], dz = p.z[i] - drag.target[2], len = Math.hypot(dx, dy, dz);
				if (len >= 1e-6) {
					const sc = (mouse.kd * (dx * vx + dy * vy + dz * vz)) / (len * len);
					dvx += sc * dx; dvy += sc * dy; dvz += sc * dz;
				}
			}
			b[k3] = m * vx + h * fx - h * dvx; b[k3 + 1] = m * vy + h * fy - h * dvy; b[k3 + 2] = m * vz + h * fz - h * dvz;
		}
		const c = h * this.stiffnessDamping + h * h, o = [0, 0, 0];
		const multiply = (w, y) => {
			for (let i = 0; i < n; i++) {
				const k3 = 3 * i;
				if (p.invMass[i] === 0) { y[k3] = y[k3 + 1] = y[k3 + 2] = 0; continue; }
				const md = p.mass[i] * (1 + h * this.massDamping), kw = this.gather(p, i, w);
				for (let d = 0; d < 3; d++) y[k3 + d] = md * w[k3 + d] + c * kw[d];
				if (i === drag.index) {
					mouseBlockTimes(mouse, p.x[i], p.y[i], p.z[i], drag.target, h, w[k3], w[k3 + 1], w[k3 + 2], o);
					y[k3] -= o[0]; y[k3 + 1] -= o[1]; y[k3 + 2] -= o[2];
				}
			}
		};
		for (let i = 0; i < n; i++) {
			const pinned = p.invMass[i] === 0;
			x[3 * i] = pinned ? 0 : p.vx[i]; x[3 * i + 1] = pinned ? 0 : p.vy[i]; x[3 * i + 2] = pinned ? 0 : p.vz[i];
		}
		this.residual = gpuConjugateGradients(b, x, r, pv, u, this.gpuIterations, this.tolerance, multiply);
		for (let i = 0; i < n; i++) {
			const k3 = 3 * i;
			if (p.invMass[i] !== 0) {
				p.x[i] += h * x[k3]; p.y[i] += h * x[k3 + 1]; p.z[i] += h * x[k3 + 2];
				vel[k3] = x[k3]; vel[k3 + 1] = x[k3 + 1]; vel[k3 + 2] = x[k3 + 2];
			} else {
				if (i === drag.index) [p.x[i], p.y[i], p.z[i]] = drag.target;
				vel[k3] = vel[k3 + 1] = vel[k3 + 2] = 0;
			}
		}
		gridEndStep(p, 0, [0, 0, 0], h, collide, this.friction, false, 1, 0, vel, next, b);
		for (let i = 0; i < n; i++) { p.vx[i] = vel[3 * i]; p.vy[i] = vel[3 * i + 1]; p.vz[i] = vel[3 * i + 2]; }
	}
	updateRotations(p) {
		for (let i = 0; i < this.rot.length; i++) {
			if (!this.corotated) { this.rot[i] = [1, 0, 0, 0, 1, 0, 0, 0, 1]; continue; }
			// a1, a2 = sum_q g_q x_q (v3.add and v3.scale written out)
			let a1x = 0, a1y = 0, a1z = 0, a2x = 0, a2y = 0, a2z = 0;
			const s = this.supportOf[i], g = this.grad[i];
			for (let q = 0; q < s.length; q++) {
				const j = s[q], g1 = g[2 * q], g2 = g[2 * q + 1], x = p.x[j], y = p.y[j], z = p.z[j];
				a1x += x * g1; a1y += y * g1; a1z += z * g1;
				a2x += x * g2; a2y += y * g2; a2z += z * g2;
			}
			const a1 = [a1x, a1y, a1z], a2 = [a2x, a2y, a2z], nrm = v3.cross(a1, a2), l = v3.len(nrm);
			if (!(l > 1e-12 * (v3.dot(a1, a1) + v3.dot(a2, a2)))) continue;
			this.rot[i] = highamRotation(m3.mul(m3.cols(a1, a2, v3.scale(nrm, 1 / l)), this.restFrameInv[i]));
		}
	}
	// the elastic forces (3 n) at the positions of p, each cell turned by its node's rotation
	elasticForces(p) {
		this.updateRotations(p);
		const n = p.n, f = new Float64Array(3 * n), X = this.rest;
		for (let i = 0; i < n; i++) {
			const s = this.supportOf[i], ns = s.length, r = this.rot[i], kc = this.cellK[i], u = this.uScratch && this.uScratch.length >= 3 * ns ? this.uScratch : (this.uScratch = new Float64Array(3 * ns));
			const [r0, r1, r2, r3, r4, r5, r6, r7, r8] = r;
			for (let q = 0; q < ns; q++) {		// u_q = R^T (x_q - x_i) - (X_q - X_i)
				const j = s[q], dx = p.x[j] - p.x[i], dy = p.y[j] - p.y[i], dz = p.z[j] - p.z[i];
				u[3 * q] = r0 * dx + r3 * dy + r6 * dz - (X.x[j] - X.x[i]);
				u[3 * q + 1] = r1 * dx + r4 * dy + r7 * dz - (X.y[j] - X.y[i]);
				u[3 * q + 2] = r2 * dx + r5 * dy + r8 * dz - (X.z[j] - X.z[i]);
			}
			for (let a = 0; a < ns; a++) {
				let s0 = 0, s1 = 0, s2 = 0;
				for (let q = 0; q < ns; q++) {
					const o = 9 * (a * ns + q), u0 = u[3 * q], u1 = u[3 * q + 1], u2 = u[3 * q + 2];
					s0 += kc[o] * u0 + kc[o + 1] * u1 + kc[o + 2] * u2;
					s1 += kc[o + 3] * u0 + kc[o + 4] * u1 + kc[o + 5] * u2;
					s2 += kc[o + 6] * u0 + kc[o + 7] * u1 + kc[o + 8] * u2;
				}
				const k3 = 3 * s[a];
				f[k3] -= r0 * s0 + r1 * s1 + r2 * s2; f[k3 + 1] -= r3 * s0 + r4 * s1 + r5 * s2; f[k3 + 2] -= r6 * s0 + r7 * s1 + r8 * s2;
			}
		}
		return f;
	}
	// the corotated elastic energy, 1/2 sum over the cells of u^T K u (u in each cell's frame)
	elasticEnergy(p) {
		this.updateRotations(p);
		const X = this.rest;
		let e = 0;
		for (let i = 0; i < p.n; i++) {
			const s = this.supportOf[i], ns = s.length, rt = m3.t(this.rot[i]), kc = this.cellK[i], u = [];
			for (const j of s) {
				const d = m3.vec(rt, [p.x[j] - p.x[i], p.y[j] - p.y[i], p.z[j] - p.z[i]]);
				u.push([d[0] - (X.x[j] - X.x[i]), d[1] - (X.y[j] - X.y[i]), d[2] - (X.z[j] - X.z[i])]);
			}
			for (let a = 0; a < ns; a++)
				for (let q = 0; q < ns; q++) {
					const o = 9 * (a * ns + q), ua = u[a], uq = u[q];
					for (let r = 0; r < 3; r++) e += 0.5 * ua[r] * (kc[o + 3 * r] * uq[0] + kc[o + 3 * r + 1] * uq[1] + kc[o + 3 * r + 2] * uq[2]);
				}
		}
		return e;
	}
	// one implicit step of h (CorotatedFem's: gravity, the mouse, external forces)
	step(p, gravity, mouse, h, external = null) {
		const n = p.n, f = this.elasticForces(p), A = this.A, pat = this.pattern;
		for (let i = 0; i < n; i++) if (p.invMass[i] > 0) for (let r = 0; r < 3; r++) f[3 * i + r] += p.mass[i] * gravity[r];
		if (external) for (let i = 0; i < n; i++) if (p.invMass[i] > 0) { f[3 * i] += external.x[i]; f[3 * i + 1] += external.y[i]; f[3 * i + 2] += external.z[i]; }
		const c = h * this.stiffnessDamping + h * h;
		A.fill(0);
		for (let i = 0; i < n; i++) {		// (h beta + h^2) R_i K_cell R_i^T, each cell
			const [r0, r1, r2, r3, r4, r5, r6, r7, r8] = this.rot[i], kc = this.cellK[i], slot = this.cellSlot[i];
			for (let k = 0; k < slot.length; k++) {
				const e = 9 * k, o = 9 * slot[k];
				const k0 = kc[e], k1 = kc[e + 1], k2 = kc[e + 2], k3 = kc[e + 3], k4 = kc[e + 4], k5 = kc[e + 5], k6 = kc[e + 6], k7 = kc[e + 7], k8 = kc[e + 8];
				// T = R K, then A += c T R^T (inline: this is most of the step's time)
				const t0 = r0 * k0 + r1 * k3 + r2 * k6, t1 = r0 * k1 + r1 * k4 + r2 * k7, t2 = r0 * k2 + r1 * k5 + r2 * k8;
				const t3 = r3 * k0 + r4 * k3 + r5 * k6, t4 = r3 * k1 + r4 * k4 + r5 * k7, t5 = r3 * k2 + r4 * k5 + r5 * k8;
				const t6 = r6 * k0 + r7 * k3 + r8 * k6, t7 = r6 * k1 + r7 * k4 + r8 * k7, t8 = r6 * k2 + r7 * k5 + r8 * k8;
				A[o] += c * (t0 * r0 + t1 * r1 + t2 * r2); A[o + 1] += c * (t0 * r3 + t1 * r4 + t2 * r5); A[o + 2] += c * (t0 * r6 + t1 * r7 + t2 * r8);
				A[o + 3] += c * (t3 * r0 + t4 * r1 + t5 * r2); A[o + 4] += c * (t3 * r3 + t4 * r4 + t5 * r5); A[o + 5] += c * (t3 * r6 + t4 * r7 + t5 * r8);
				A[o + 6] += c * (t6 * r0 + t7 * r1 + t8 * r2); A[o + 7] += c * (t6 * r3 + t7 * r4 + t8 * r5); A[o + 8] += c * (t6 * r6 + t7 * r7 + t8 * r8);
			}
		}
		for (let i = 0; i < n; i++) { const m = p.mass[i] * (1 + h * this.massDamping), o = 9 * pat.diag[i]; A[o] += m; A[o + 4] += m; A[o + 8] += m; }
		const dv = new Float64Array(3 * n);
		if (mouse.index !== -1) {
			const i = mouse.index, m = core_mouse(mouse, p, i);
			for (let r = 0; r < 3; r++) f[3 * i + r] += m.f[r];
			for (let k = 0; k < 9; k++) A[9 * pat.diag[i] + k] -= h * m.kv[k] + h * h * m.kx[k];
			const kvv = m3.vec(m.kv, [p.vx[i], p.vy[i], p.vz[i]]);
			for (let r = 0; r < 3; r++) dv[3 * i + r] -= h * kvv[r];
		}
		const b = new Float64Array(3 * n), v = new Float64Array(3 * n);
		for (let i = 0; i < n; i++) {
			if (p.invMass[i] === 0) continue;
			b[3 * i] = p.mass[i] * p.vx[i] + h * f[3 * i] + dv[3 * i];
			b[3 * i + 1] = p.mass[i] * p.vy[i] + h * f[3 * i + 1] + dv[3 * i + 1];
			b[3 * i + 2] = p.mass[i] * p.vz[i] + h * f[3 * i + 2] + dv[3 * i + 2];
			v[3 * i] = p.vx[i]; v[3 * i + 1] = p.vy[i]; v[3 * i + 2] = p.vz[i];
		}
		// the self-contacts (#96): their push in b, their blocks beside the pattern's
		const terms = this.selfContacts ? this.selfContacts.implicitTerms(p, { x: p.vx, y: p.vy, z: p.vz }, h) : [];
		ogcAddForces(terms, h, p.invMass, b);
		this.iterations = blockJacobiPcg(pat, A, p.invMass, b, v, this.tolerance, this.maxIterations, terms.length ? ogcImplicitExtra(terms, h, p.invMass, n) : null);
		for (let i = 0; i < n; i++) {
			if (p.invMass[i] === 0) continue;
			p.vx[i] = v[3 * i]; p.vy[i] = v[3 * i + 1]; p.vz[i] = v[3 * i + 2];
			p.x[i] += h * p.vx[i]; p.y[i] += h * p.vy[i]; p.z[i] += h * p.vz[i];
		}
	}
}

// ---------------------------------------------------------------- corotated FEM on tetrahedra (GPU)
// Corotated linear FEM on a soft body's tetrahedra as the GPU computes it
// (#81): the CPU version of gpu_method.js's GpuImplicit on a body,
// operation for operation (opencloth::ListCorotatedFem, whose header has the
// equations). Each particle's tetrahedra are a list of (tet, corner); a step
// finds each tet's rotation (polarRotation of Ds Dm^-1), b and the products
// A w gather each particle's tets (R K R^T), GPU Implicit Euler's conjugate
// gradients (gpuConjugateGradients), x' = x + h v' and the obstacles.
export class ListCorotatedFem {
	constructor() {
		Object.assign(this, { young: 3e4, poisson: 0.33, massDamping: 1, stiffnessDamping: 0, iterations: 50, tolerance: 0.001, friction: 0.2,
			mouse: { ks: 200, kd: -1, maxForce: 100 }, residual: 0 });
	}
	// the tetrahedra of 'body' at its current positions as rest shape
	init(body) {
		const p = body.particles, n = p.n, nt = body.tets.length / 4, pos = (i) => [p.x[i], p.y[i], p.z[i]];
		this.corners = Uint32Array.from(body.tets);
		this.dmInv = []; this.volume = new Float64Array(nt); this.rot = [];
		this.lists = Array.from({ length: n }, () => []);
		for (let t = 0; t < nt; t++) {
			const v = this.corners.subarray(4 * t, 4 * t + 4), x0 = pos(v[0]);
			const dm = m3.cols(v3.sub(pos(v[1]), x0), v3.sub(pos(v[2]), x0), v3.sub(pos(v[3]), x0));
			this.dmInv.push(m3.inv(dm)); this.volume[t] = m3.det(dm) / 6; this.rot.push([1, 0, 0, 0, 1, 0, 0, 0, 1]);
			for (let c = 0; c < 4; c++) this.lists[v[c]].push({ tet: t, corner: c });		// t increasing: the GPU's order
		}
		this.rest = { x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z) };
		for (const k of ['b', 'x', 'r', 'pv', 'u', 'vel', 'next']) this[k] = new Float64Array(3 * n);
	}
	get numTets() { return this.volume.length; }
	// particle o's sum over its tets: -R sum_j K_oj (R^T (x_j - x_0) - (X_j - X_0)) (w null), or R sum_j K_oj R^T w_j
	tetrahedra(p, o, w) {
		const mu = this.young / (2 * (1 + this.poisson)), lambda = this.young * this.poisson / ((1 + this.poisson) * (1 - 2 * this.poisson)), X = this.rest;
		const sum = [0, 0, 0];
		for (const it of this.lists[o]) {
			const v = this.corners.subarray(4 * it.tet, 4 * it.tet + 4), dm = this.dmInv[it.tet], r = this.rot[it.tet], rt = m3.t(r), vol = this.volume[it.tet];
			const b = [null, m3.row(dm, 0), m3.row(dm, 1), m3.row(dm, 2)];
			b[0] = v3.scale(v3.add(v3.add(b[1], b[2]), b[3]), -1);
			const q0 = v[0], bo = b[it.corner], s = [0, 0, 0];
			for (let j = 0; j < 4; j++) {
				const q = v[j];
				const u = w ? m3.vec(rt, [w[3 * q], w[3 * q + 1], w[3 * q + 2]])
					: v3.sub(m3.vec(rt, [p.x[q] - p.x[q0], p.y[q] - p.y[q0], p.z[q] - p.z[q0]]), [X.x[q] - X.x[q0], X.y[q] - X.y[q0], X.z[q] - X.z[q0]]);
				const cj = lambda * v3.dot(b[j], u), co = mu * v3.dot(bo, u), cu = mu * v3.dot(bo, b[j]);
				for (let d = 0; d < 3; d++) s[d] += vol * (cj * bo[d] + co * b[j][d] + cu * u[d]);
			}
			const rs = m3.vec(r, s);
			for (let d = 0; d < 3; d++) sum[d] += rs[d];
		}
		return w ? sum : v3.scale(sum, -1);
	}
	// one step of h: gravity on the free particles, the mouse spring pulling
	// drag.index (-1: none) towards drag.target; collide(p) pushes p's positions out
	step(p, gravity, h, drag, collide) {
		const n = p.n, { b, x, r, pv, u, vel, next } = this, pos = (i) => [p.x[i], p.y[i], p.z[i]];
		for (let t = 0; t < this.numTets; t++) {		// the rotations (fem/tet_rotation.frag)
			const v = this.corners.subarray(4 * t, 4 * t + 4), x0 = pos(v[0]);
			this.rot[t] = polarRotation(m3.mul(m3.cols(v3.sub(pos(v[1]), x0), v3.sub(pos(v[2]), x0), v3.sub(pos(v[3]), x0)), this.dmInv[t]));
		}
		for (let i = 0; i < n; i++) {		// b = M v + h f - h (df/dv) v (implicit_euler/b.frag with TETS)
			const k3 = 3 * i;
			if (p.invMass[i] === 0) { b[k3] = b[k3 + 1] = b[k3 + 2] = 0; continue; }
			const m = p.mass[i], vx = p.vx[i], vy = p.vy[i], vz = p.vz[i], fe = this.tetrahedra(p, i, null);
			let fx = m * gravity[0] + fe[0], fy = m * gravity[1] + fe[1], fz = m * gravity[2] + fe[2], dvx = 0, dvy = 0, dvz = 0;
			if (i === drag.index) {
				const f = { x: [0], y: [0], z: [0] };
				addMouseForce({ ...this.mouse, target: drag.target }, p.x[i], p.y[i], p.z[i], vx, vy, vz, f, 0);
				fx += f.x[0]; fy += f.y[0]; fz += f.z[0];
				const dx = p.x[i] - drag.target[0], dy = p.y[i] - drag.target[1], dz = p.z[i] - drag.target[2], len = Math.hypot(dx, dy, dz);
				if (len >= 1e-6) {
					const s = (this.mouse.kd * (dx * vx + dy * vy + dz * vz)) / (len * len);
					dvx += s * dx; dvy += s * dy; dvz += s * dz;
				}
			}
			b[k3] = m * vx + h * fx - h * dvx; b[k3 + 1] = m * vy + h * fy - h * dvy; b[k3 + 2] = m * vz + h * fz - h * dvz;
		}
		const c = h * this.stiffnessDamping + h * h, o = [0, 0, 0];
		const multiply = (w, y) => {		// A w (implicit_euler/multiply.frag with TETS)
			for (let i = 0; i < n; i++) {
				const k3 = 3 * i;
				if (p.invMass[i] === 0) { y[k3] = y[k3 + 1] = y[k3 + 2] = 0; continue; }
				const md = p.mass[i] * (1 + h * this.massDamping), kw = this.tetrahedra(p, i, w);
				for (let d = 0; d < 3; d++) y[k3 + d] = md * w[k3 + d] + c * kw[d];
				if (i === drag.index) {
					mouseBlockTimes(this.mouse, p.x[i], p.y[i], p.z[i], drag.target, h, w[k3], w[k3 + 1], w[k3 + 2], o);
					y[k3] -= o[0]; y[k3 + 1] -= o[1]; y[k3 + 2] -= o[2];
				}
			}
		};
		for (let i = 0; i < n; i++) {
			const pinned = p.invMass[i] === 0;
			x[3 * i] = pinned ? 0 : p.vx[i]; x[3 * i + 1] = pinned ? 0 : p.vy[i]; x[3 * i + 2] = pinned ? 0 : p.vz[i];
		}
		this.residual = gpuConjugateGradients(b, x, r, pv, u, this.iterations, this.tolerance, multiply);
		// x' = x + h v' (a pinned particle stays or follows the mouse), then the obstacles (implicit_euler/integrate.frag)
		for (let i = 0; i < n; i++) {
			const k3 = 3 * i;
			if (p.invMass[i] !== 0) {
				p.x[i] += h * x[k3]; p.y[i] += h * x[k3 + 1]; p.z[i] += h * x[k3 + 2];
				vel[k3] = x[k3]; vel[k3 + 1] = x[k3 + 1]; vel[k3 + 2] = x[k3 + 2];
			} else {
				if (i === drag.index) [p.x[i], p.y[i], p.z[i]] = drag.target;
				vel[k3] = vel[k3 + 1] = vel[k3 + 2] = 0;
			}
		}
		gridEndStep(p, 0, [0, 0, 0], h, collide, this.friction, false, 1, 0, vel, next, b);
		for (let i = 0; i < n; i++) { p.vx[i] = vel[3 * i]; p.vy[i] = vel[3 * i + 1]; p.vz[i] = vel[3 * i + 2]; }
	}
}

// opencloth::MeshlessFem (#58), after Mueller et al., "Point Based Animation
// of Elastic, Plastic and Melting Objects", SCA 2004: each particle (phyxel)
// fits the displacements of its k nearest neighbours by moving least
// squares, J = I + sum_j (u_j - u_i) d_j^T; strain J^T J - I, stress C e,
// forces (F_e + F_v) d_j on the neighbours; leapfrog steps.

// the k nearest particles to each, nearest first, ties by index
export function nearestNeighbours(p, k) {
	const out = [];
	for (let i = 0; i < p.n; i++) {
		const d = [];
		for (let j = 0; j < p.n; j++)
			if (j !== i) d.push([len3(p.x[j] - p.x[i], p.y[j] - p.y[i], p.z[j] - p.z[i]), j]);
		d.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
		out.push(d.slice(0, Math.max(0, k)).map((e) => e[1]));
	}
	return out;
}

// sigma = C e (row-major 3x3), isotropic
function meshlessStress(e, young, poisson) {
	const d15 = young / (1 + poisson) / (1 - 2 * poisson), d0 = (1 - poisson) * d15, d1 = poisson * d15, d2 = young / 2 / (1 + poisson);
	const s = new Array(9).fill(0);
	s[0] = d0 * e[0] + d1 * e[4] + d1 * e[8];
	s[4] = d1 * e[0] + d0 * e[4] + d1 * e[8];
	s[8] = d1 * e[0] + d1 * e[4] + d0 * e[8];
	s[1] = s[3] = d2 * e[1];
	s[5] = s[7] = d2 * e[5];
	s[2] = s[6] = d2 * e[2];
	return s;
}

export class MeshlessFem {
	constructor() {
		this.young = 1.5e6; this.poisson = 0.4; this.volumeStiffness = 100; this.damping = 500; this.massDamping = 0;
		this.neighbours = []; this.n = 0;
	}
	// the particles' current positions as the rest shape; neighbours: k or the
	// lists; sets the masses (fixed particles stay fixed), scaled with the
	// volumes to totalMass if it is > 0
	init(p, density, neighbours = 10, totalMass = 0) {
		const n = p.n;
		this.n = n;
		this.neighbours = typeof neighbours === 'number' ? nearestNeighbours(p, neighbours) : neighbours.map((l) => Array.from(l));
		this.rest = { x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z) };
		const rx = this.rest.x, ry = this.rest.y, rz = this.rest.z, nb = this.neighbours;
		const r = new Float64Array(n), h = new Float64Array(n);
		for (let i = 0; i < n; i++) {
			let sum = 0;
			for (const j of nb[i]) sum += len3(rx[j] - rx[i], ry[j] - ry[i], rz[j] - rz[i]);
			r[i] = nb[i].length ? sum / nb[i].length : 1;
			h[i] = 3 * r[i];
		}
		this.spacing = n ? r.reduce((u, v) => u + v, 0) / n : 1;		// for rates()
		if (!(this.spacing > 0)) this.spacing = 1;
		this.weight = nb.map((list, i) => {
			const factor = 315 / (64 * Math.PI * h[i] ** 9), h2 = h[i] * h[i];
			return list.map((j) => factor * (h2 - ((rx[j] - rx[i]) ** 2 + (ry[j] - ry[i]) ** 2 + (rz[j] - rz[i]) ** 2)) ** 3);
		});
		let scale = 0, counted = 0;
		for (let i = 0; i < n; i++) {
			let sum = 0;
			nb[i].forEach((j, m) => { sum += r[j] ** 3 * this.weight[i][m]; });
			if (sum > 0) { scale += 1 / sum; counted++; }
		}
		scale = counted ? scale / counted : 1;
		const mass = new Float64Array(n);
		let total = 0;
		for (let i = 0; i < n; i++) { mass[i] = scale * r[i] ** 3 * density; total += mass[i]; }
		this.volume = new Float64Array(n);
		for (let i = 0; i < n; i++) {
			let rho = 0;
			nb[i].forEach((j, m) => { rho += mass[j] * this.weight[i][m]; });
			this.volume[i] = rho > 0 ? mass[i] / rho : 0;
		}
		const factor = totalMass > 0 ? totalMass / total : 1;
		for (let i = 0; i < n; i++) {
			this.volume[i] *= factor;
			const fixed = p.invMass[i] === 0;
			p.mass[i] = mass[i] * factor;
			p.invMass[i] = fixed ? 0 : 1 / p.mass[i];
		}
		// the moment matrices, d_j and d_i
		this.d = []; this.di = [];
		for (let i = 0; i < n; i++) {
			const a = new Array(9).fill(0), xs = nb[i].map((j) => [rx[j] - rx[i], ry[j] - ry[i], rz[j] - rz[i]]);
			xs.forEach((x, m) => { const w = this.weight[i][m]; for (let row = 0; row < 3; row++) for (let c = 0; c < 3; c++) a[3 * row + c] += x[row] * x[c] * w; });
			const tr = a[0] + a[4] + a[8];
			let inv;
			if (Math.abs(m3.det(a)) > 1e-6 * tr * tr * tr) inv = m3.inv(a);
			else { const e = 1e-3 * tr + 1e-12; inv = m3.inv([a[0] + e, a[1], a[2], a[3], a[4] + e, a[5], a[6], a[7], a[8] + e]); }
			const di = [0, 0, 0];
			this.d.push(xs.map((x, m) => { const dj = m3.vec(inv, v3.scale(x, this.weight[i][m])); di[0] -= dj[0]; di[1] -= dj[1]; di[2] -= dj[2]; return dj; }));
			this.di.push(di);
		}
		this.force = { x: new Float64Array(n), y: new Float64Array(n), z: new Float64Array(n) };
		this.acc0 = { x: new Float64Array(n), y: new Float64Array(n), z: new Float64Array(n) };
	}
	// J (row-major): I + sum_j (u_j - u_i) d_j^T, into j (9 numbers)
	jacobian(p, i, j = new Array(9)) {
		const rx = this.rest.x, ry = this.rest.y, rz = this.rest.z, list = this.neighbours[i], d = this.d[i];
		const uix = p.x[i] - rx[i], uiy = p.y[i] - ry[i], uiz = p.z[i] - rz[i];
		let j0 = 1, j1 = 0, j2 = 0, j3 = 0, j4 = 1, j5 = 0, j6 = 0, j7 = 0, j8 = 1;
		for (let m = 0; m < list.length; m++) {
			const k = list[m], dm = d[m];
			const ux = p.x[k] - rx[k] - uix, uy = p.y[k] - ry[k] - uiy, uz = p.z[k] - rz[k] - uiz;
			j0 += ux * dm[0]; j1 += ux * dm[1]; j2 += ux * dm[2];
			j3 += uy * dm[0]; j4 += uy * dm[1]; j5 += uy * dm[2];
			j6 += uz * dm[0]; j7 += uz * dm[1]; j8 += uz * dm[2];
		}
		j[0] = j0; j[1] = j1; j[2] = j2; j[3] = j3; j[4] = j4; j[5] = j5; j[6] = j6; j[7] = j7; j[8] = j8;
		return j;
	}
	forces(p, gravity, mouse, external = null) {
		const f = this.force, n = this.n, j = new Float64Array(9);
		const d15 = this.young / (1 + this.poisson) / (1 - 2 * this.poisson);
		const c0 = (1 - this.poisson) * d15, c1 = this.poisson * d15, c2 = this.young / 2 / (1 + this.poisson);
		for (let i = 0; i < n; i++) {
			const g = p.invMass[i] > 0 ? p.mass[i] : 0, c = this.damping + this.massDamping * p.mass[i];
			f.x[i] = g * gravity[0] - c * p.vx[i]; f.y[i] = g * gravity[1] - c * p.vy[i]; f.z[i] = g * gravity[2] - c * p.vz[i];
			if (external && p.invMass[i] > 0) { f.x[i] += external.x[i]; f.y[i] += external.y[i]; f.z[i] += external.z[i]; }
		}
		for (let i = 0; i < n; i++) {
			this.jacobian(p, i, j);
			const [a0, a1, a2, a3, a4, a5, a6, a7, a8] = j;
			// e = J^T J - I (symmetric), sigma = C e
			const exx = a0 * a0 + a3 * a3 + a6 * a6 - 1, eyy = a1 * a1 + a4 * a4 + a7 * a7 - 1, ezz = a2 * a2 + a5 * a5 + a8 * a8 - 1;
			const exy = a0 * a1 + a3 * a4 + a6 * a7, eyz = a1 * a2 + a4 * a5 + a7 * a8, exz = a0 * a2 + a3 * a5 + a6 * a8;
			const sxx = c0 * exx + c1 * eyy + c1 * ezz, syy = c1 * exx + c0 * eyy + c1 * ezz, szz = c1 * exx + c1 * eyy + c0 * ezz;
			const sxy = c2 * exy, syz = c2 * eyz, sxz = c2 * exz;
			// F_e = -2 V J sigma, F_v = -V kv (det J - 1) cof(J); t = F_e + F_v
			const v = this.volume[i], det = a0 * (a4 * a8 - a5 * a7) - a1 * (a3 * a8 - a5 * a6) + a2 * (a3 * a7 - a4 * a6);
			const ke = -2 * v, kv = -v * this.volumeStiffness * (det - 1);
			const t0 = ke * (a0 * sxx + a1 * sxy + a2 * sxz) + kv * (a4 * a8 - a5 * a7);
			const t1 = ke * (a0 * sxy + a1 * syy + a2 * syz) + kv * (a5 * a6 - a3 * a8);
			const t2 = ke * (a0 * sxz + a1 * syz + a2 * szz) + kv * (a3 * a7 - a4 * a6);
			const t3 = ke * (a3 * sxx + a4 * sxy + a5 * sxz) + kv * (a2 * a7 - a1 * a8);
			const t4 = ke * (a3 * sxy + a4 * syy + a5 * syz) + kv * (a0 * a8 - a2 * a6);
			const t5 = ke * (a3 * sxz + a4 * syz + a5 * szz) + kv * (a1 * a6 - a0 * a7);
			const t6 = ke * (a6 * sxx + a7 * sxy + a8 * sxz) + kv * (a1 * a5 - a2 * a4);
			const t7 = ke * (a6 * sxy + a7 * syy + a8 * syz) + kv * (a2 * a3 - a0 * a5);
			const t8 = ke * (a6 * sxz + a7 * syz + a8 * szz) + kv * (a0 * a4 - a1 * a3);
			const list = this.neighbours[i], d = this.d[i];
			for (let m = 0; m < list.length; m++) {
				const k = list[m], dm = d[m];
				f.x[k] += t0 * dm[0] + t1 * dm[1] + t2 * dm[2];
				f.y[k] += t3 * dm[0] + t4 * dm[1] + t5 * dm[2];
				f.z[k] += t6 * dm[0] + t7 * dm[1] + t8 * dm[2];
			}
			const di = this.di[i];
			f.x[i] += t0 * di[0] + t1 * di[1] + t2 * di[2];
			f.y[i] += t3 * di[0] + t4 * di[1] + t5 * di[2];
			f.z[i] += t6 * di[0] + t7 * di[1] + t8 * di[2];
		}
		if (mouse && mouse.index !== -1) addMouseForce(mouse, p.x[mouse.index], p.y[mouse.index], p.z[mouse.index],
			p.vx[mouse.index], p.vy[mouse.index], p.vz[mouse.index], f, mouse.index);
	}
	// The fastest rates at p, for the stable step, as opencloth::MeshlessFem::Rates:
	// { damping: the largest damping / m + massDamping, stiffness: the largest
	// eigenvalue w^2 of M^-1 K } with K v from a forward difference of the
	// elastic and volume forces, by power iteration. Leapfrog is stable below
	// semiImplicitStableStep(rates).
	rates(p, iterations = 40) {
		const n = this.n, out = { damping: 0, stiffness: 0 };
		if (!n) return out;
		for (let i = 0; i < n; i++) if (p.invMass[i] > 0) out.damping = Math.max(out.damping, this.damping * p.invMass[i] + this.massDamping);
		// no velocities (no damping), no gravity, mouse or external forces
		const zero = new Float64Array(n);
		const q = { ...p, x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z), vx: zero, vy: zero, vz: zero };
		this.forces(q, [0, 0, 0], null);
		const f0 = { x: Float64Array.from(this.force.x), y: Float64Array.from(this.force.y), z: Float64Array.from(this.force.z) };
		const v = new Float64Array(3 * n), w = new Float64Array(3 * n);
		let norm = 0;
		for (let i = 0; i < n; i++) {
			if (!(p.invMass[i] > 0)) continue;
			const s = i + 1;
			v[3 * i] = Math.sin(12.9898 * s); v[3 * i + 1] = Math.sin(78.233 * s); v[3 * i + 2] = Math.sin(37.719 * s);
			norm += v[3 * i] ** 2 + v[3 * i + 1] ** 2 + v[3 * i + 2] ** 2;
		}
		if (!(norm > 0)) return out;
		for (let k = 0; k < 3 * n; k++) v[k] /= Math.sqrt(norm);
		const eps = this.spacing * 1e-6;
		for (let it = 0; it < iterations; it++) {
			for (let i = 0; i < n; i++) { q.x[i] = p.x[i] + eps * v[3 * i]; q.y[i] = p.y[i] + eps * v[3 * i + 1]; q.z[i] = p.z[i] + eps * v[3 * i + 2]; }
			this.forces(q, [0, 0, 0], null);
			norm = 0;
			for (let i = 0; i < n; i++) {
				const s = p.invMass[i] > 0 ? p.invMass[i] / eps : 0;
				w[3 * i] = (f0.x[i] - this.force.x[i]) * s; w[3 * i + 1] = (f0.y[i] - this.force.y[i]) * s; w[3 * i + 2] = (f0.z[i] - this.force.z[i]) * s;
				norm += w[3 * i] ** 2 + w[3 * i + 1] ** 2 + w[3 * i + 2] ** 2;
			}
			out.stiffness = Math.sqrt(norm);
			if (!(out.stiffness > 0)) break;
			for (let k = 0; k < 3 * n; k++) v[k] = w[k] / out.stiffness;
		}
		return out;
	}
	// one leapfrog step of h; external: more forces (a vec array in N, e.g. the wind) or null
	step(p, gravity, mouse, h, external = null) {
		const f = this.force, a = this.acc0, n = this.n;
		this.forces(p, gravity, mouse, external);
		for (let i = 0; i < n; i++) {
			if (p.invMass[i] === 0) continue;
			a.x[i] = f.x[i] / p.mass[i]; a.y[i] = f.y[i] / p.mass[i]; a.z[i] = f.z[i] / p.mass[i];
			p.x[i] += h * p.vx[i] + a.x[i] * h * h * 0.5;
			p.y[i] += h * p.vy[i] + a.y[i] * h * h * 0.5;
			p.z[i] += h * p.vz[i] + a.z[i] * h * h * 0.5;
		}
		this.forces(p, gravity, mouse, external);
		for (let i = 0; i < n; i++) {
			if (p.invMass[i] === 0) continue;
			p.vx[i] += (f.x[i] / p.mass[i] + a.x[i]) * h * 0.5;
			p.vy[i] += (f.y[i] / p.mass[i] + a.y[i]) * h * 0.5;
			p.vz[i] += (f.z[i] / p.mass[i] + a.z[i]) * h * 0.5;
		}
	}
	// each phyxel's J, rotation, strain |J^T J - I| / 2, von Mises stress, det J, angle
	phyxelStates(p) {
		const out = [];
		for (let i = 0; i < this.n; i++) {
			const j = this.jacobian(p, i), rotation = polarRotation(j);
			const e = m3.mul(m3.t(j), j); e[0] -= 1; e[4] -= 1; e[8] -= 1;
			const s = meshlessStress(e, this.young, this.poisson);
			const vm2 = s[0] ** 2 + s[4] ** 2 + s[8] ** 2 - s[0] * s[4] - s[4] * s[8] - s[8] * s[0] + 3 * (s[1] ** 2 + s[5] ** 2 + s[2] ** 2);
			out.push({ jacobian: j, rotation, strain: 0.5 * Math.sqrt(e.reduce((sum, v) => sum + v * v, 0)), stress: Math.sqrt(Math.max(0, vm2)),
				volumeRatio: m3.det(j), angle: Math.acos(Math.max(-1, Math.min(1, (rotation[0] + rotation[4] + rotation[8] - 1) / 2))) });
		}
		return out;
	}
}

// ---------------------------------------------------------------- strain based dynamics
// opencloth::SbdSolver (#61, Mueller et al. 2014): PBD on the entries of each
// element's strain tensor, F = P Q^-1 = [f_1 .. f_d], S = F^T F: stretch
// |f_i| - 1 (or S_ii - 1), shear S_ij / (|f_i||f_j|) (or S_ij), area |f_1 x f_2| - 1
// or volume det F - 1, each with its own stiffness; bending, damping, the
// mouse and the ground are PbdSolver's.
export class SbdSolver {
	constructor() {
		this.iterations = 10;
		this.modifiedStretch = true;
		this.normalizedShear = true;
		this.pbd = new PbdSolver();
		this.elements = [];
		this.afterIteration = null;		// after each iteration (not pbd's): predictive contacts (#34)
		this.F = new Float64Array(9);	// scratch: an element's columns and gradients (columnsInto, gradientInto)
		this.G = new Float64Array(12);
	}
	get predicted() { return this.pbd.predicted; }
	// k: { stretchU, stretchV, stretchW, shearUV, shearUW, shearVW, area, bend } (0..1 a step); warp: the cloth's first material axis
	init(cloth, k, warp = [1, 0, 0]) {
		const p = cloth.particles, at = (i) => [p.x[i], p.y[i], p.z[i]];
		this.pbd.iterations = 1;
		this.pbd.init(cloth, 1, k.bend);
		this.pbd.distance = [];
		this.elements = [];
		if (cloth.tets && cloth.tets.length) {
			for (let t = 0; t < cloth.tets.length / 4; t++) {
				const v = [0, 1, 2, 3].map((c) => cloth.tets[4 * t + c]), p0 = at(v[0]);
				const q = m3.cols(v3.sub(at(v[1]), p0), v3.sub(at(v[2]), p0), v3.sub(at(v[3]), p0));
				if (!(Math.abs(m3.det(q)) > 1e-12)) continue;
				const qi = m3.inv(q);
				this.elements.push({ v, corners: 4, c: [m3.col(qi, 0), m3.col(qi, 1), m3.col(qi, 2)] });
			}
		} else {
			for (let t = 0; t < cloth.triangles.length / 3; t++) {
				const v = [0, 1, 2].map((c) => cloth.triangles[3 * t + c]), p0 = at(v[0]);
				const e1 = v3.sub(at(v[1]), p0), e2 = v3.sub(at(v[2]), p0), m = v3.cross(e1, e2), ml = v3.len(m);
				if (!(ml > 1e-12)) continue;
				const n = v3.scale(m, 1 / ml);
				let u = v3.sub(warp, v3.scale(n, v3.dot(warp, n)));
				if (!(v3.len(u) > 1e-6)) u = e1;
				u = v3.scale(u, 1 / v3.len(u));
				const w = v3.cross(n, u);
				const a = v3.dot(e1, u), b = v3.dot(e2, u), c = v3.dot(e1, w), d = v3.dot(e2, w), det = a * d - b * c;
				if (!(Math.abs(det) > 1e-12)) continue;
				this.elements.push({ v, corners: 3, c: [[d / det, -c / det, 0], [-b / det, a / det, 0], [0, 0, 0]] });
			}
		}
		this.setStiffness(k);
	}
	setStiffness(k) {
		const it = (x) => iterationStiffness(x, this.iterations);
		this.kStretch = [it(k.stretchU), it(k.stretchV), it(k.stretchW)];
		this.kShear = [it(k.shearUV), it(k.shearUW), it(k.shearVW)];
		this.kArea = it(k.area);
		const kb = it(k.bend);
		for (const c of this.pbd.bending) c.kPrime = kb;
	}
	predict(p, dt, external = null) { this.pbd.predict(p, dt, external); }
	finish(p, dt) { this.pbd.finish(p, dt); }
	project(p, mouse, groundHeight = 0) {
		this.pbd.iterations = 1;
		for (let it = 0; it < this.iterations; it++) {
			for (const e of this.elements) this.projectElement(p, e);
			this.pbd.project(p, mouse, groundHeight);
			if (this.afterIteration) this.afterIteration();
		}
	}
	// one element's F columns at the predicted positions, f[0..corners-2]
	columns(e) {
		const F = this.columnsInto(e, new Float64Array(9)), f = [];
		for (let i = 0; i < e.corners - 1; i++) f.push([F[3 * i], F[3 * i + 1], F[3 * i + 2]]);
		return f;
	}
	// The element's arithmetic works in scratch arrays, F (the columns, f_i at
	// 3 i) and G (the gradients, corner j at 3 j), with the numbers of the
	// former small arrays: allocating them for each constraint was more than
	// half of SBD's time. The operations and their order are those of the vector
	// helpers (v3) they replace.
	// f_i = P c_i = sum_k (p_k - p_0) c_i[k]
	columnsInto(e, F) {
		const q = this.pbd.predicted, d = e.corners - 1, v = e.v, X = q.x, Y = q.y, Z = q.z, v0 = v[0];
		for (let i = 0; i < d; i++) {
			const c = e.c[i];
			let fx = 0, fy = 0, fz = 0;
			for (let k = 0; k < d; k++) {
				const vk = v[k + 1];
				fx += c[k] * (X[vk] - X[v0]); fy += c[k] * (Y[vk] - Y[v0]); fz += c[k] * (Z[vk] - Z[v0]);
			}
			F[3 * i] = fx; F[3 * i + 1] = fy; F[3 * i + 2] = fz;
		}
		return F;
	}
	// grad_k C = ga c_a[k] + gb c_b[k] (k = 1..d), grad_0 = -sum, into G
	gradientInto(e, a, gax, gay, gaz, b, gbx, gby, gbz) {
		const G = this.G, d = e.corners - 1, ca = e.c[a], cb = e.c[b];
		let x0 = 0, y0 = 0, z0 = 0;
		for (let k = 0; k < d; k++) {
			const x = gax * ca[k] + gbx * cb[k], y = gay * ca[k] + gby * cb[k], z = gaz * ca[k] + gbz * cb[k];
			G[3 * k + 3] = x; G[3 * k + 4] = y; G[3 * k + 5] = z;
			x0 -= x; y0 -= y; z0 -= z;
		}
		G[0] = x0; G[1] = y0; G[2] = z0;
	}
	// dp_j = -k C / (sum w |grad C|^2) w_j grad_j C, the gradients in G
	solve(p, e, c, k) {
		if (k <= 0) return;
		const W = p.invMass, q = this.pbd.predicted, G = this.G;
		let sum = 0;
		for (let j = 0; j < e.corners; j++) sum += W[e.v[j]] * (G[3 * j] * G[3 * j] + G[3 * j + 1] * G[3 * j + 1] + G[3 * j + 2] * G[3 * j + 2]);
		if (!(sum > 1e-12)) return;
		const s = (-k * c) / sum;
		for (let j = 0; j < e.corners; j++) {
			const i = e.v[j], w = W[i];
			if (w <= 0) continue;
			q.x[i] += s * w * G[3 * j]; q.y[i] += s * w * G[3 * j + 1]; q.z[i] += s * w * G[3 * j + 2];
		}
	}
	projectElement(p, e) {
		const d = e.corners - 1, F = this.F, G = this.G;
		for (let i = 0; i < d; i++) {
			this.columnsInto(e, F);
			const fx = F[3 * i], fy = F[3 * i + 1], fz = F[3 * i + 2], len = len3(fx, fy, fz);
			if (!(len > 1e-12)) continue;
			if (this.modifiedStretch) {
				const r = 1 / len;
				this.gradientInto(e, i, fx * r, fy * r, fz * r, i, 0, 0, 0);
				this.solve(p, e, len - 1, this.kStretch[i]);
			} else {
				this.gradientInto(e, i, fx * 2, fy * 2, fz * 2, i, 0, 0, 0);
				this.solve(p, e, len * len - 1, this.kStretch[i]);
			}
		}
		const pairs = [[0, 1], [0, 2], [1, 2]];
		for (let s = 0; s < (d === 3 ? 3 : 1); s++) {
			const a = pairs[s][0], b = pairs[s][1];
			this.columnsInto(e, F);
			const ax = F[3 * a], ay = F[3 * a + 1], az = F[3 * a + 2], bx = F[3 * b], by = F[3 * b + 1], bz = F[3 * b + 2];
			const sab = ax * bx + ay * by + az * bz;
			if (this.normalizedShear) {
				const la = len3(ax, ay, az), lb = len3(bx, by, bz);
				if (!(la > 1e-12 && lb > 1e-12)) continue;
				const c = sab / (la * lb), r = 1 / (la * lb), ra = c / (la * la), rb = c / (lb * lb);
				this.gradientInto(e, a, bx * r - ax * ra, by * r - ay * ra, bz * r - az * ra, b, ax * r - bx * rb, ay * r - by * rb, az * r - bz * rb);
				this.solve(p, e, c, this.kShear[s]);
			} else {
				this.gradientInto(e, a, bx, by, bz, b, ax, ay, az);
				this.solve(p, e, sab, this.kShear[s]);
			}
		}
		if (this.kArea > 0) {
			this.columnsInto(e, F);
			const ax = F[0], ay = F[1], az = F[2], bx = F[3], by = F[4], bz = F[5];
			if (d === 2) {
				// m = f_1 x f_2, n = m / |m|; d|m|/df_1 = f_2 x n, d|m|/df_2 = n x f_1
				const mx = ay * bz - az * by, my = az * bx - ax * bz, mz = ax * by - ay * bx, len = len3(mx, my, mz);
				if (len > 1e-12) {
					const r = 1 / len, nx = mx * r, ny = my * r, nz = mz * r;
					this.gradientInto(e, 0, by * nz - bz * ny, bz * nx - bx * nz, bx * ny - by * nx, 1, ny * az - nz * ay, nz * ax - nx * az, nx * ay - ny * ax);
					this.solve(p, e, len - 1, this.kArea);
				}
			} else {
				// det F = f_1 . (f_2 x f_3): d/df_1 = f_2 x f_3, d/df_2 = f_3 x f_1, d/df_3 = f_1 x f_2
				const cx = F[6], cy = F[7], cz = F[8];
				const g1x = by * cz - bz * cy, g1y = bz * cx - bx * cz, g1z = bx * cy - by * cx;
				const g2x = cy * az - cz * ay, g2y = cz * ax - cx * az, g2z = cx * ay - cy * ax;
				const g3x = ay * bz - az * by, g3y = az * bx - ax * bz, g3z = ax * by - ay * bx;
				const det = ax * g1x + ay * g1y + az * g1z;
				let x0 = 0, y0 = 0, z0 = 0;
				for (let k = 0; k < 3; k++) {
					const c0 = e.c[0][k], c1 = e.c[1][k], c2 = e.c[2][k];
					const x = 0 + g1x * c0 + g2x * c1 + g3x * c2, y = 0 + g1y * c0 + g2y * c1 + g3y * c2, z = 0 + g1z * c0 + g2z * c1 + g3z * c2;
					G[3 * k + 3] = x; G[3 * k + 4] = y; G[3 * k + 5] = z;
					x0 -= x; y0 -= y; z0 -= z;
				}
				G[0] = x0; G[1] = y0; G[2] = z0;
				this.solve(p, e, det - 1, this.kArea);
			}
		}
	}
}

// ---------------------------------------------------------------- XPBD
// opencloth::XpbdSolver (#31): extended position based dynamics (Macklin et
// al. 2016). Each spring is a constraint C = |x_a - x_b| - rest with
// compliance 1/ks and damping beta = kd/ks (s); per constraint and iteration
//   dlambda = (-C - a lambda - gamma grad C . (x - x_n)) / ((1 + gamma) sum w |grad C|^2 + a),
// a = compliance / h^2, gamma = beta / h. Optionally PBD's triangle bending
// with a stiffness of its own; the mouse a zero-length spring whose force
// stays below maxForce.
export class XpbdSolver {
	constructor() {
		this.gravity = [0, -9.81, 0];
		this.iterations = 1;
		this.distance = [];
		this.bending = [];
		this.predicted = null;
		this.afterIteration = null;		// after each iteration: predictive contacts (#34)
	}
	// springs: core.makeSprings()
	init(springs) {
		this.distance = [];
		this.bending = [];
		for (let s = 0; s < springs.count; s++) {
			const ks = springs.ks[s];
			if (!(ks > 0)) continue;		// no stiffness: no constraint (compliance 0 would make it rigid)
			this.distance.push({ a: springs.a[s], b: springs.b[s], rest: springs.rest[s], compliance: ks > 0 ? 1 / ks : 0, damping: ks > 0 ? -springs.kd[s] / ks : 0 });
		}
	}
	addTriangleBending(cloth, k, beta) {
		const p = cloth.particles, nb = cloth.bendingRest.length;
		for (let t = 0; t < nb; t++) {
			const a = cloth.bending[3 * t], b = cloth.bending[3 * t + 1], c = cloth.bending[3 * t + 2];
			const ux = p.x[c] - (p.x[a] + p.x[b] + p.x[c]) / 3, uy = p.y[c] - (p.y[a] + p.y[b] + p.y[c]) / 3, uz = p.z[c] - (p.z[a] + p.z[b] + p.z[c]) / 3;
			this.bending.push({ a, b, c, rest: len3(ux, uy, uz), compliance: k > 0 ? 1 / k : 0, damping: beta });
		}
	}
	predict(p, h, external = null) {
		const n = p.n, g = this.gravity;
		if (!this.predicted || this.predicted.x.length !== n) this.predicted = makeVecArray(n);
		const q = this.predicted;
		for (let i = 0; i < n; i++) {
			if (p.invMass[i] > 0) {
				let ax = g[0], ay = g[1], az = g[2];
				if (external) { ax += external.x[i] * p.invMass[i]; ay += external.y[i] * p.invMass[i]; az += external.z[i] * p.invMass[i]; }
				p.vx[i] += h * ax; p.vy[i] += h * ay; p.vz[i] += h * az;
				q.x[i] = p.x[i] + h * p.vx[i]; q.y[i] = p.y[i] + h * p.vy[i]; q.z[i] = p.z[i] + h * p.vz[i];
			} else { q.x[i] = p.x[i]; q.y[i] = p.y[i]; q.z[i] = p.z[i]; }
		}
		// the multipliers start at 0 (the buffers kept from step to step)
		if (!this.lambdaDistance || this.lambdaDistance.length !== this.distance.length) this.lambdaDistance = new Float64Array(this.distance.length);
		else this.lambdaDistance.fill(0);
		if (!this.lambdaBending || this.lambdaBending.length !== this.bending.length) this.lambdaBending = new Float64Array(this.bending.length);
		else this.lambdaBending.fill(0);
		this.lambdaMouse = 0;
	}
	// mouse: { index, target, ks, maxForce } (index -1: none); groundHeight or null
	project(p, mouse, groundHeight, h) {
		const q = this.predicted, h2 = h * h, w = p.invMass;
		const X = q.x, Y = q.y, Z = q.z, X0 = p.x, Y0 = p.y, Z0 = p.z;
		// The XPBD update of each constraint written out with its gradients as
		// numbers: the closures and the small arrays made per constraint cost
		// about 40 % of XPBD's time, most of it in the garbage collector. The
		// same operations in the same order as the generic update
		//   wsum = sum w_i |g_i|^2, drift = sum g_i . (q_i - x_i),
		//   dlambda = (-C - alpha lambda - gamma drift) / ((1 + gamma) wsum + alpha), q_i += w_i dlambda g_i
		for (let it = 0; it < this.iterations; it++) {
			const LD = this.lambdaDistance;
			for (let k = 0; k < this.distance.length; k++) {
				const d = this.distance[k], i = d.a, j = d.b;
				const dx = X[i] - X[j], dy = Y[i] - Y[j], dz = Z[i] - Z[j], l = len3(dx, dy, dz);
				if (!(l > 1e-9)) continue;
				// g_a = n, g_b = -n
				const nx = dx / l, ny = dy / l, nz = dz / l, mx = -nx, my = -ny, mz = -nz;
				const alpha = d.compliance / h2, gamma = d.damping / h;
				let wsum = 0, drift = 0;
				wsum += w[i] * (nx * nx + ny * ny + nz * nz);
				drift += nx * (X[i] - X0[i]) + ny * (Y[i] - Y0[i]) + nz * (Z[i] - Z0[i]);
				wsum += w[j] * (mx * mx + my * my + mz * mz);
				drift += mx * (X[j] - X0[j]) + my * (Y[j] - Y0[j]) + mz * (Z[j] - Z0[j]);
				const denom = (1 + gamma) * wsum + alpha;
				if (!(denom > 0)) continue;
				const dl = (-(l - d.rest) - alpha * LD[k] - gamma * drift) / denom;
				LD[k] += dl;
				if (w[i] > 0) { const s = w[i] * dl; X[i] += s * nx; Y[i] += s * ny; Z[i] += s * nz; }
				if (w[j] > 0) { const s = w[j] * dl; X[j] += s * mx; Y[j] += s * my; Z[j] += s * mz; }
			}
			const LB = this.lambdaBending;
			for (let k = 0; k < this.bending.length; k++) {
				const b = this.bending[k], ia = b.a, ib = b.b, ic = b.c;
				const ux = X[ic] - (X[ia] + X[ib] + X[ic]) / 3, uy = Y[ic] - (Y[ia] + Y[ib] + Y[ic]) / 3, uz = Z[ic] - (Z[ia] + Z[ib] + Z[ic]) / 3;
				const l = len3(ux, uy, uz);
				if (!(l > 0)) continue;
				// g_a = g_b = e = -n / 3, g_c = 2 n / 3
				const nx = ux / l, ny = uy / l, nz = uz / l;
				const ex = -nx / 3, ey = -ny / 3, ez = -nz / 3, cx = (2 * nx) / 3, cy = (2 * ny) / 3, cz = (2 * nz) / 3;
				const alpha = b.compliance / h2, gamma = b.damping / h;
				let wsum = 0, drift = 0;
				wsum += w[ia] * (ex * ex + ey * ey + ez * ez);
				drift += ex * (X[ia] - X0[ia]) + ey * (Y[ia] - Y0[ia]) + ez * (Z[ia] - Z0[ia]);
				wsum += w[ib] * (ex * ex + ey * ey + ez * ez);
				drift += ex * (X[ib] - X0[ib]) + ey * (Y[ib] - Y0[ib]) + ez * (Z[ib] - Z0[ib]);
				wsum += w[ic] * (cx * cx + cy * cy + cz * cz);
				drift += cx * (X[ic] - X0[ic]) + cy * (Y[ic] - Y0[ic]) + cz * (Z[ic] - Z0[ic]);
				const denom = (1 + gamma) * wsum + alpha;
				if (!(denom > 0)) continue;
				const dl = (-(l - b.rest) - alpha * LB[k] - gamma * drift) / denom;
				LB[k] += dl;
				if (w[ia] > 0) { const s = w[ia] * dl; X[ia] += s * ex; Y[ia] += s * ey; Z[ia] += s * ez; }
				if (w[ib] > 0) { const s = w[ib] * dl; X[ib] += s * ex; Y[ib] += s * ey; Z[ib] += s * ez; }
				if (w[ic] > 0) { const s = w[ic] * dl; X[ic] += s * cx; Y[ic] += s * cy; Z[ic] += s * cz; }
			}
			if (mouse && mouse.index !== -1 && w[mouse.index] > 0) {
				const m = mouse.index, dx = q.x[m] - mouse.target[0], dy = q.y[m] - mouse.target[1], dz = q.z[m] - mouse.target[2], l = len3(dx, dy, dz);
				if (l > 1e-9) {
					const alpha = (mouse.ks > 0 ? 1 / mouse.ks : 0) / h2, limit = mouse.maxForce * h2;
					const next = Math.max(-limit, Math.min(limit, this.lambdaMouse + (-l - alpha * this.lambdaMouse) / (w[m] + alpha)));
					const s = (w[m] * (next - this.lambdaMouse)) / l;
					q.x[m] += s * dx; q.y[m] += s * dy; q.z[m] += s * dz;
					this.lambdaMouse = next;
				}
			}
			if (groundHeight !== null) collideGround(q, p.n, groundHeight);
			if (this.afterIteration) this.afterIteration();
		}
	}
	finish(p, h) {
		const q = this.predicted;
		for (let i = 0; i < p.n; i++) {
			if (p.invMass[i] > 0) { p.vx[i] = (q.x[i] - p.x[i]) / h; p.vy[i] = (q.y[i] - p.y[i]) / h; p.vz[i] = (q.z[i] - p.z[i]) / h; }
			p.x[i] = q.x[i]; p.y[i] = q.y[i]; p.z[i] = q.z[i];
		}
	}
	maxStretch(p) {
		let most = 0;
		for (const d of this.distance) if (d.rest > 0) most = Math.max(most, (len3(p.x[d.a] - p.x[d.b], p.y[d.a] - p.y[d.b], p.z[d.a] - p.z[d.b]) - d.rest) / d.rest);
		return most;
	}
}

// ---------------------------------------------------------------- vertex block descent
// opencloth::VbdSolver (#32, Chen et al. 2024): implicit Euler's step as the
// minimum of G(x) = sum m/(2 h^2) |x - y|^2 + E(x), y = x_t + h v_t + h^2 a_ext,
// found one particle at a time: a Newton step on its own 3 x 3 block,
//   f_i = -m/h^2 (x_i - y_i) - sum dE/dx_i,  H_i = m/h^2 I + sum d2E/dx_i^2,  x_i += H_i^-1 f_i,
// the particles coloured so that no energy has two of a colour. The energies:
// springs (ks, Rayleigh beta = -kd/ks of the motion along them), StVK
// triangles (N/m) and tetrahedra (Pa), with Rayleigh damping of the relative
// motion; each block made positive semidefinite. Obstacles' contacts are
// penalty energies k_c/2 d^2 with smoothed Coulomb friction; Chebyshev
// acceleration with rho > 0. Internally in doubles.

// the eigenvalues w and eigenvectors (columns of e, row by row) of a symmetric
// 3 x 3 matrix (9 numbers, row by row), cyclic Jacobi as opencloth's
function symmetricEigen(m) {
	const a = m.slice(), e = [1, 0, 0, 0, 1, 0, 0, 0, 1];
	for (let sweep = 0; sweep < 12; sweep++) {
		const off = a[1] * a[1] + a[2] * a[2] + a[5] * a[5], scale = a[0] * a[0] + a[4] * a[4] + a[8] * a[8];
		if (!(off > 1e-24 * scale)) break;
		for (const [p, q] of [[0, 1], [0, 2], [1, 2]]) {
			const apq = a[3 * p + q];
			if (apq === 0) continue;
			const theta = (a[3 * q + q] - a[3 * p + p]) / (2 * apq);
			const t = (theta >= 0 ? 1 : -1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
			for (let k = 0; k < 3; k++) { const kp = a[3 * k + p], kq = a[3 * k + q]; a[3 * k + p] = c * kp - s * kq; a[3 * k + q] = s * kp + c * kq; }
			for (let k = 0; k < 3; k++) { const pk = a[3 * p + k], qk = a[3 * q + k]; a[3 * p + k] = c * pk - s * qk; a[3 * q + k] = s * pk + c * qk; }
			for (let k = 0; k < 3; k++) { const kp = e[3 * k + p], kq = e[3 * k + q]; e[3 * k + p] = c * kp - s * kq; e[3 * k + q] = s * kp + c * kq; }
		}
	}
	return { w: [a[0], a[4], a[8]], e };
}
// opencloth::ProjectPositiveSemidefinite: the negative eigenvalues set to 0
export function projectPositiveSemidefinite(h) {
	const m = [h[0], 0.5 * (h[1] + h[3]), 0.5 * (h[2] + h[6]), 0.5 * (h[1] + h[3]), h[4], 0.5 * (h[5] + h[7]), 0.5 * (h[2] + h[6]), 0.5 * (h[5] + h[7]), h[8]];
	if (m[0] > 0 && m[0] * m[4] - m[1] * m[3] > 0 && m3.det(m) > 0) return m;
	const { w, e } = symmetricEigen(m), r = [0, 0, 0, 0, 0, 0, 0, 0, 0];
	for (let k = 0; k < 3; k++) {
		if (!(w[k] > 0)) continue;
		for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) r[3 * i + j] += w[k] * e[3 * i + k] * e[3 * j + k];
	}
	return r;
}

// a StVK element of k = 2 (triangle) or 3 (tetrahedron) edges: its rest
// Dm^-1 (k x k, dinv[i][j]) and size (area or volume), from the positions
// x (arrays of [x, y, z]); null if degenerate. A triangle is measured in its
// own plane, as opencloth::MakeTriangleRest.
export function stvkRest(x) {
	if (x.length === 3) {
		const e1 = v3.sub(x[1], x[0]), e2 = v3.sub(x[2], x[0]), l1 = v3.len(e1);
		if (!(l1 > 0)) return null;
		const t = v3.scale(e1, 1 / l1), e2t = v3.dot(e2, t), e2b = v3.len(v3.sub(e2, v3.scale(t, e2t))), det = l1 * e2b;
		if (!(det > 1e-5 * l1 * v3.len(e2))) return null;
		return { k: 2, dinv: [[1 / l1, -e2t / det], [0, 1 / e2b]], size: 0.5 * det };
	}
	const dm = m3.cols(v3.sub(x[1], x[0]), v3.sub(x[2], x[0]), v3.sub(x[3], x[0])), det = m3.det(dm);
	if (!(det > 0)) return null;
	const inv = m3.inv(dm);
	return { k: 3, dinv: [m3.row(inv, 0), m3.row(inv, 1), m3.row(inv, 2)], size: det / 6 };
}
// vertex v's gradient g ([x, y, z]) and its own Hessian block h (9, row by
// row) of a StVK element (opencloth::StvkVertex), at positions x; with dx (a
// displacement per corner), also the damping: the material part of the
// Hessian, its row times dx (dampDx) and its own block (damp)
export function stvkVertex(rest, mu, lambda, x, v, dx = null) {
	const k = rest.k, d = rest.dinv, f = [];
	for (let j = 0; j < k; j++) {
		let fx = 0, fy = 0, fz = 0;
		for (let i = 0; i < k; i++) { const c = d[i][j]; fx += (x[i + 1][0] - x[0][0]) * c; fy += (x[i + 1][1] - x[0][1]) * c; fz += (x[i + 1][2] - x[0][2]) * c; }
		f.push([fx, fy, fz]);
	}
	// G, S = 2 mu G + lambda tr(G) I
	const S = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
	let tr = 0;
	for (let i = 0; i < k; i++) tr += 0.5 * (v3.dot(f[i], f[i]) - 1);
	for (let i = 0; i < k; i++) for (let j = 0; j < k; j++) S[i][j] = mu * (v3.dot(f[i], f[j]) - (i === j ? 1 : 0)) + (i === j ? lambda * tr : 0);
	// r_j: how vertex v moves F's column j (dinv[v-1][j], or minus the column sums for v = 0)
	const r = [];
	for (let j = 0; j < k; j++) {
		if (v > 0) r.push(d[v - 1][j]);
		else { let sum = 0; for (let i = 0; i < k; i++) sum -= d[i][j]; r.push(sum); }
	}
	// gradient: A sum_j P_j r_j, P = F S
	const g = [0, 0, 0];
	for (let j = 0; j < k; j++) for (let i = 0; i < k; i++) { const c = rest.size * S[i][j] * r[j]; g[0] += f[i][0] * c; g[1] += f[i][1] * c; g[2] += f[i][2] * c; }
	// the block, a column c at a time: dF_j = e_c r_j
	const h = [0, 0, 0, 0, 0, 0, 0, 0, 0];
	for (let c = 0; c < 3; c++) {
		const dG = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
		let dtr = 0;
		for (let i = 0; i < k; i++) for (let j = 0; j < k; j++) dG[i][j] = 0.5 * (r[i] * f[j][c] + r[j] * f[i][c]);
		for (let i = 0; i < k; i++) dtr += dG[i][i];
		const col = [0, 0, 0];
		for (let j = 0; j < k; j++) {
			// dP_j = sum_i dF_i S_ij + F_i dS_ij
			const dp = [0, 0, 0];
			for (let i = 0; i < k; i++) {
				dp[c] += r[i] * S[i][j];
				const ds = 2 * mu * dG[i][j] + (i === j ? lambda * dtr : 0);
				dp[0] += f[i][0] * ds; dp[1] += f[i][1] * ds; dp[2] += f[i][2] * ds;
			}
			col[0] += rest.size * dp[0] * r[j]; col[1] += rest.size * dp[1] * r[j]; col[2] += rest.size * dp[2] * r[j];
		}
		h[c] = col[0]; h[3 + c] = col[1]; h[6 + c] = col[2];
	}
	if (!dx) return { g, h };
	// the damping (opencloth::StvkVertex): the material part of the Hessian,
	// F dS from dG without dF S; its row times dx, and its own block
	const material = (dfOf) => {
		const df = [];
		for (let j = 0; j < k; j++) df.push(dfOf(j));
		const dG = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
		let dtr = 0;
		for (let i = 0; i < k; i++) for (let j = 0; j < k; j++) dG[i][j] = 0.5 * (v3.dot(df[i], f[j]) + v3.dot(f[i], df[j]));
		for (let i = 0; i < k; i++) dtr += dG[i][i];
		const out = [0, 0, 0];
		for (let j = 0; j < k; j++)
			for (let i = 0; i < k; i++) {
				const ds = 2 * mu * dG[i][j] + (i === j ? lambda * dtr : 0), c = rest.size * r[j] * ds;
				out[0] += f[i][0] * c; out[1] += f[i][1] * c; out[2] += f[i][2] * c;
			}
		return out;
	};
	const dampDx = material((j) => {
		const w = [0, 0, 0];
		for (let i = 0; i < k; i++) for (let c = 0; c < 3; c++) w[c] += (dx[i + 1][c] - dx[0][c]) * d[i][j];
		return w;
	});
	const damp = [0, 0, 0, 0, 0, 0, 0, 0, 0];
	for (let c = 0; c < 3; c++) {
		const col = material((j) => { const w = [0, 0, 0]; w[c] = r[j]; return w; });
		damp[c] = col[0]; damp[3 + c] = col[1]; damp[6 + c] = col[2];
	}
	return { g, h, dampDx, damp };
}
export function lameFromYoung(young, poisson, membrane = false) {
	const mu = young / (2 * (1 + poisson));
	return { mu, lambda: membrane ? (young * poisson) / (1 - poisson * poisson) : (young * poisson) / ((1 + poisson) * (1 - 2 * poisson)) };
}

export class VbdSolver {
	constructor() {
		this.gravity = [0, -9.81, 0];
		this.iterations = 10;
		this.rho = 0;
		this.init = 'adaptive';		// 'previous', 'inertia', 'inertia + acceleration' or 'adaptive'
		this.projectHessians = true;
		this.contactStiffness = 1e4;
		this.frictionEpsilon = 0.01;
		// the cloth's contacts with itself as OGC's energy in each vertex's step
		// (#96; collision.js OgcContactEnergy, opencloth::VbdSolver::self_contacts), else null
		this.selfContacts = null;
		// AVBD (#62, opencloth::VbdSolver's 'augmented'): hard springs (spring.hard:
		// l <= rest), finite ones ramped up to ks, contacts hard with a friction cone
		this.augmented = false;
		this.avbd = { alpha: 0.9, beta: 10, gamma: 0.99, kStart: 1, kMax: 1e9 };
		this.clear();
	}
	clear() {
		this.springs = []; this.triangles = []; this.tets = []; this.contacts = [];
		this.colours = []; this.colour = new Int32Array(0); this.n = 0; this.lastV = null;
		this.lastContacts = new Map();
	}
	// springs: core.makeSprings()
	addSprings(springs) {
		for (let s = 0; s < springs.count; s++) {
			const ks = springs.ks[s];
			// every field from the start (AVBD's hard, k, lambda and c0 too), so that
			// all the springs have one shape for the engine's inline caches
			this.springs.push({ a: springs.a[s], b: springs.b[s], rest: springs.rest[s], ks, beta: ks > 0 ? -springs.kd[s] / ks : 0, hard: false, equality: false, k: 0, lambda: 0, c0: 0 });
		}
	}
	// lame: { mu, lambda }; the rest shape from the particles' positions
	addTriangles(cloth, lame, beta) {
		const p = cloth.particles, tri = cloth.triangles;
		for (let t = 0; t < tri.length / 3; t++) {
			const v = [tri[3 * t], tri[3 * t + 1], tri[3 * t + 2]], rest = stvkRest(v.map((i) => [p.x[i], p.y[i], p.z[i]]));
			if (rest) this.triangles.push({ v, rest, ...lame, beta });
		}
	}
	addTets(cloth, lame, beta) {
		const p = cloth.particles, tets = cloth.tets;
		for (let t = 0; t < tets.length / 4; t++) {
			const v = [tets[4 * t], tets[4 * t + 1], tets[4 * t + 2], tets[4 * t + 3]], rest = stvkRest(v.map((i) => [p.x[i], p.y[i], p.z[i]]));
			if (rest) this.tets.push({ v, rest, ...lame, beta });
		}
	}
	// each particle's energies, and the colours (greedy, in the particles' order)
	build(n) {
		this.n = n;
		const refs = Array.from({ length: n }, () => []);
		const nb = Array.from({ length: n }, () => []);
		const add = (kind, index, v) => v.forEach((a, k) => { refs[a].push([kind, index, k]); for (const b of v) if (b !== a) nb[a].push(b); });
		this.springs.forEach((s, i) => add(0, i, [s.a, s.b]));
		this.triangles.forEach((e, i) => add(1, i, e.v));
		this.tets.forEach((e, i) => add(2, i, e.v));
		// particle i's energies (kind 0 spring, 1 triangle, 2 tetrahedron; index;
		// corner) at refStart[i] .. refStart[i + 1], in typed arrays for updateVertex()
		const count = refs.reduce((sum, r) => sum + r.length, 0);
		this.refStart = new Int32Array(n + 1);
		this.refKind = new Int32Array(count); this.refIndex = new Int32Array(count); this.refCorner = new Int32Array(count);
		for (let i = 0, r = 0; i < n; i++) {
			this.refStart[i] = r;
			for (const [kind, index, corner] of refs[i]) { this.refKind[r] = kind; this.refIndex[r] = index; this.refCorner[r] = corner; r++; }
			this.refStart[i + 1] = r;
		}
		this.colour = new Int32Array(n).fill(-1);
		this.colours = [];
		for (let i = 0; i < n; i++) {
			const used = new Set();
			for (const j of nb[i]) if (this.colour[j] >= 0) used.add(this.colour[j]);
			let c = 0;
			while (used.has(c)) c++;
			this.colour[i] = c;
			(this.colours[c] = this.colours[c] || []).push(i);
		}
		for (const sp of this.springs) { sp.k = 0; sp.lambda = 0; sp.c0 = 0; }		// AVBD: started in predict()
		this.lastContacts = new Map();
	}
	predict(p, h, external = null) {
		const n = p.n, g = this.gravity;
		if (n !== this.n) this.build(n);
		if (!this.y || this.y.x.length !== n) {
			this.y = { x: new Float64Array(n), y: new Float64Array(n), z: new Float64Array(n) };
			this.positions = { x: new Float64Array(n), y: new Float64Array(n), z: new Float64Array(n) };
		}
		const y = this.y, q = this.positions, adaptive = this.init === 'adaptive' && this.lastV && this.lastV.x.length === n;
		for (let i = 0; i < n; i++) {
			if (!(p.invMass[i] > 0)) { y.x[i] = q.x[i] = p.x[i]; y.y[i] = q.y[i] = p.y[i]; y.z[i] = q.z[i] = p.z[i]; continue; }
			let ax = g[0], ay = g[1], az = g[2];
			if (external) { ax += external.x[i] * p.invMass[i]; ay += external.y[i] * p.invMass[i]; az += external.z[i] * p.invMass[i]; }
			const ix = p.x[i] + h * p.vx[i], iy = p.y[i] + h * p.vy[i], iz = p.z[i] + h * p.vz[i], h2 = h * h;
			y.x[i] = ix + h2 * ax; y.y[i] = iy + h2 * ay; y.z[i] = iz + h2 * az;
			let s = 1;
			if (this.init === 'previous') { q.x[i] = p.x[i]; q.y[i] = p.y[i]; q.z[i] = p.z[i]; continue; }
			if (this.init === 'inertia') s = 0;
			else if (this.init === 'adaptive' && adaptive) {
				const la = len3(ax, ay, az);
				if (la > 0) {
					const along = ((p.vx[i] - this.lastV.x[i]) * ax + (p.vy[i] - this.lastV.y[i]) * ay + (p.vz[i] - this.lastV.z[i]) * az) / (h * la);
					s = along > la ? 1 : along < 0 ? 0 : along / la;
				}
			}
			q.x[i] = ix + h2 * s * ax; q.y[i] = iy + h2 * s * ay; q.z[i] = iz + h2 * s * az;
		}
		if (!this.lastV || this.lastV.x.length !== n) this.lastV = { x: new Float64Array(n), y: new Float64Array(n), z: new Float64Array(n) };
		this.lastV.x.set(p.vx); this.lastV.y.set(p.vy); this.lastV.z.set(p.vz);
		if (!this.augmented) return;
		// AVBD's warm start: lambda = alpha gamma lambda, k = max(gamma k, k_start m/h^2)
		const av = this.avbd;
		for (const sp of this.springs) {
			const k0 = (av.kStart * 0.5 * (p.mass[sp.a] + p.mass[sp.b])) / (h * h);
			if (sp.hard) {
				sp.lambda *= av.alpha * av.gamma;
				sp.k = Math.min(av.kMax, Math.max(av.gamma * sp.k, k0));
				sp.c0 = len3(p.x[sp.a] - p.x[sp.b], p.y[sp.a] - p.y[sp.b], p.z[sp.a] - p.z[sp.b]) - sp.rest;
			} else {
				sp.lambda = 0;
				sp.k = Math.min(sp.ks, Math.max(av.gamma * sp.k, k0));
			}
		}
	}
	// contacts: [{ i, n: [x, y, z], target: [x, y, z], friction, stop, velocity
	// (optional: the obstacle's surface's, its friction relative to it) }], found at
	// solver.y; mouse: { index, target, ks, maxForce } (index -1: none)
	solve(p, mouse, h) {
		const n = p.n, q = this.positions, byParticle = new Map(), av = this.avbd;
		for (const c of this.contacts) { if (!byParticle.has(c.i)) byParticle.set(c.i, []); byParticle.get(c.i).push(c); }
		if (this.augmented) {
			// each contact's state, warm started from the same particle's contact of the last step
			for (const [i, list] of byParticle) {
				const old = this.lastContacts.get(i) || [], k0 = (av.kStart * p.mass[i]) / (h * h);
				list.forEach((c, slot) => {
					const o = old[slot];
					c.state = o ? { kN: Math.max(av.gamma * o.kN, k0), lambdaN: av.gamma * o.lambdaN, kT: Math.max(av.gamma * o.kT, k0), lambdaT: o.lambdaT.map((v) => av.gamma * v) }
						: { kN: k0, lambdaN: 0, kT: k0, lambdaT: [0, 0, 0] };
					c.state.c0 = Math.min(0, c.n[0] * (p.x[i] - c.target[0]) + c.n[1] * (p.y[i] - c.target[1]) + c.n[2] * (p.z[i] - c.target[2]));
				});
			}
		}
		const cheb = this.rho > 0 && !this.augmented, rho2 = this.rho * this.rho;
		let prev1, prev2, omega = 1;
		if (cheb) { prev1 = { x: q.x.slice(), y: q.y.slice(), z: q.z.slice() }; prev2 = { x: q.x.slice(), y: q.y.slice(), z: q.z.slice() }; }
		for (let it = 0; it < this.iterations; it++) {
			for (const colour of this.colours)
				for (const i of colour) if (p.invMass[i] > 0) this.updateVertex(p, mouse, h, i, byParticle.get(i));
			if (this.augmented) this.dualUpdate(p, h, byParticle);
			if (!cheb) continue;
			omega = it === 0 ? 1 : it === 1 ? 2 / (2 - rho2) : 4 / (4 - rho2 * omega);
			for (let i = 0; i < n; i++) {
				if (!(p.invMass[i] > 0)) continue;
				const x = omega * (q.x[i] - prev2.x[i]) + prev2.x[i], y = omega * (q.y[i] - prev2.y[i]) + prev2.y[i], z = omega * (q.z[i] - prev2.z[i]) + prev2.z[i];
				prev2.x[i] = prev1.x[i]; prev2.y[i] = prev1.y[i]; prev2.z[i] = prev1.z[i];
				prev1.x[i] = q.x[i] = x; prev1.y[i] = q.y[i] = y; prev1.z[i] = q.z[i] = z;
			}
		}
		if (this.augmented) this.lastContacts = new Map([...byParticle].map(([i, list]) => [i, list.map((c) => c.state)]));
	}
	// AVBD's dual step: a hard spring's lambda = max(0, k C + lambda) and its k
	// ramped while it pulls; a finite spring's k ramped up to ks; a contact's
	// lambda clamped to pushing, its friction to the cone
	dualUpdate(p, h, byParticle) {
		const q = this.positions, av = this.avbd;
		for (const sp of this.springs) {
			const l = len3(q.x[sp.a] - q.x[sp.b], q.y[sp.a] - q.y[sp.b], q.z[sp.a] - q.z[sp.b]);
			if (sp.hard) {
				const c = l - sp.rest - av.alpha * sp.c0, lam = sp.k * c + sp.lambda;
				sp.lambda = sp.equality ? lam : Math.max(0, lam);		// an equality (a joint): either way
				if (lam > 0 || sp.equality) sp.k = Math.min(av.kMax, sp.k + av.beta * Math.abs(c));
			} else if (sp.k < sp.ks) sp.k = Math.min(sp.ks, sp.k + av.beta * Math.abs(l - sp.rest));
		}
		for (const [i, list] of byParticle)
			for (const c of list) {
				const st = c.state, nrm = c.n;
				const cn = nrm[0] * (q.x[i] - c.target[0]) + nrm[1] * (q.y[i] - c.target[1]) + nrm[2] * (q.z[i] - c.target[2]) - av.alpha * st.c0;
				const lamN = st.kN * cn + st.lambdaN;
				st.lambdaN = Math.min(0, lamN);
				if (lamN < 0) st.kN = Math.min(av.kMax, st.kN + av.beta * Math.abs(cn));
				if (!(c.friction > 0) && !c.stop) continue;
				const sv = c.velocity || [0, 0, 0];		// the obstacle's surface (a spinning sphere's)
				const dx = [q.x[i] - p.x[i] - h * sv[0], q.y[i] - p.y[i] - h * sv[1], q.z[i] - p.z[i] - h * sv[2]], dn = v3.dot(dx, nrm), u = v3.sub(dx, v3.scale(nrm, dn));
				let lt = v3.add(v3.scale(u, st.kT), st.lambdaT);
				const bound = c.stop ? 1e30 : -c.friction * st.lambdaN, ll = v3.len(lt);
				if (ll > bound) lt = ll > 0 ? v3.scale(lt, bound / ll) : [0, 0, 0];
				else st.kT = Math.min(av.kMax, st.kT + av.beta * v3.len(u));
				st.lambdaT = lt;
			}
	}
	// One particle's Newton step on its 3 x 3 block. The hot loop of VBD: it
	// runs for every particle, every iteration, every substep, so it keeps its
	// vectors in reused typed arrays and writes the springs out as scalars
	// (allocating a few small arrays per spring made the web VBD 7 times
	// slower than the C++ one, mostly the garbage collector's work)
	updateVertex(p, mouse, h, i, contacts) {
		if (!this.scratch) this.scratch = { x: new Float64Array(3), dx: new Float64Array(3), f: new Float64Array(3), H: new Float64Array(9) };
		const q = this.positions, { x, dx, f, H } = this.scratch;
		x[0] = q.x[i]; x[1] = q.y[i]; x[2] = q.z[i];
		dx[0] = x[0] - p.x[i]; dx[1] = x[1] - p.y[i]; dx[2] = x[2] - p.z[i];
		const inertia = p.mass[i] / (h * h);
		f[0] = -inertia * (x[0] - this.y.x[i]); f[1] = -inertia * (x[1] - this.y.y[i]); f[2] = -inertia * (x[2] - this.y.z[i]);
		H.fill(0);
		H[0] = H[4] = H[8] = inertia;
		const augmented = this.augmented, refKind = this.refKind, refIndex = this.refIndex, refCorner = this.refCorner;
		for (let r = this.refStart[i], end = this.refStart[i + 1]; r < end; r++) {
			const kind = refKind[r], index = refIndex[r], corner = refCorner[r];
			if (kind === 0) {
				const s = this.springs[index], o = corner === 0 ? s.b : s.a;
				const ux = x[0] - q.x[o], uy = x[1] - q.y[o], uz = x[2] - q.z[o], l = len3(ux, uy, uz);
				if (!(l > 1e-6)) continue;
				const nx = ux / l, ny = uy / l, nz = uz / l;
				if (augmented && s.hard) {
					// AVBD's hard spring, l <= rest: (k C + lambda) n while it pulls;
					// k n n^T, and lambda / l times the column norms of I - n n^T
					const lam = s.k * (l - s.rest - this.avbd.alpha * s.c0) + s.lambda;
					if (!(lam > 0) && !s.equality) continue;
					f[0] -= lam * nx; f[1] -= lam * ny; f[2] -= lam * nz;
					const k = s.k, geo = Math.abs(lam) / l;
					H[0] += k * nx * nx + geo * Math.sqrt(Math.max(0, 1 - nx * nx)); H[1] += k * nx * ny; H[2] += k * nx * nz;
					H[3] += k * ny * nx; H[4] += k * ny * ny + geo * Math.sqrt(Math.max(0, 1 - ny * ny)); H[5] += k * ny * nz;
					H[6] += k * nz * nx; H[7] += k * nz * ny; H[8] += k * nz * nz + geo * Math.sqrt(Math.max(0, 1 - nz * nz));
					continue;
				}
				// ks (l - rest) n; the clamped Hessian ks (n n^T + t (I - n n^T)) = a n n^T + d I
				const ks = augmented ? s.k : s.ks, c = ks * (l - s.rest), t = Math.max(0, 1 - s.rest / l);
				f[0] -= c * nx; f[1] -= c * ny; f[2] -= c * nz;
				let a = ks * (1 - t);
				const d = ks * t;
				if (s.beta > 0) {
					// Rayleigh damping along the spring (its own kd) of the ends'
					// relative displacement: (beta / h) ks n n^T, as opencloth::VbdSolver
					const b = (s.beta / h) * s.ks;
					const rx = dx[0] - (q.x[o] - p.x[o]), ry = dx[1] - (q.y[o] - p.y[o]), rz = dx[2] - (q.z[o] - p.z[o]);
					const rn = b * (nx * rx + ny * ry + nz * rz);
					f[0] -= rn * nx; f[1] -= rn * ny; f[2] -= rn * nz;
					a += b;
				}
				H[0] += a * nx * nx + d; H[1] += a * nx * ny; H[2] += a * nx * nz;
				H[3] += a * ny * nx; H[4] += a * ny * ny + d; H[5] += a * ny * nz;
				H[6] += a * nz * nx; H[7] += a * nz * ny; H[8] += a * nz * nz + d;
				continue;
			}
			const e = kind === 1 ? this.triangles[index] : this.tets[index], beta = e.beta;
			const ds = beta > 0 ? e.v.map((j) => [q.x[j] - p.x[j], q.y[j] - p.y[j], q.z[j] - p.z[j]]) : null;
			let { g, h: he, damp, dampDx } = stvkVertex(e.rest, e.mu, e.lambda, e.v.map((j) => [q.x[j], q.y[j], q.z[j]]), corner, ds);
			if (this.projectHessians) he = projectPositiveSemidefinite(he);
			for (let k = 0; k < 3; k++) f[k] -= g[k];
			for (let k = 0; k < 9; k++) H[k] += he[k];
			if (beta > 0) {
				// Rayleigh damping of the relative motion (the material part of the
				// Hessian, so a rigid motion is not damped), as opencloth::VbdSolver
				const b = beta / h;
				for (let k = 0; k < 3; k++) f[k] -= b * dampDx[k];
				for (let k = 0; k < 9; k++) H[k] += b * damp[k];
			}
		}
		if (mouse && i === mouse.index) {
			const d = [x[0] - mouse.target[0], x[1] - mouse.target[1], x[2] - mouse.target[2]], l = v3.len(d);
			if (mouse.ks * l <= mouse.maxForce) {
				for (let k = 0; k < 3; k++) { f[k] -= mouse.ks * d[k]; H[4 * k] += mouse.ks; }
			} else {
				const nrm = v3.scale(d, 1 / l), kk = mouse.maxForce / l;
				for (let r = 0; r < 3; r++) {
					f[r] -= mouse.maxForce * nrm[r];
					for (let c = 0; c < 3; c++) H[3 * r + c] += kk * ((r === c ? 1 : 0) - nrm[r] * nrm[c]);
				}
			}
		}
		// the contacts, in scalars as the springs (no small arrays per contact)
		if (contacts && this.augmented)
			for (const c of contacts) {
				// AVBD: hard, lambda <= 0 pushing out; friction in the cone, its Hessian
				// the secant stiffness while it slides
				const st = c.state, nrm = c.n;
				const cn = nrm[0] * (x[0] - c.target[0]) + nrm[1] * (x[1] - c.target[1]) + nrm[2] * (x[2] - c.target[2]) - this.avbd.alpha * st.c0;
				const lamN = st.kN * cn + st.lambdaN;
				if (!(lamN < 0)) continue;
				let ltx = 0, lty = 0, ltz = 0, kt = 0;
				if (c.friction > 0 || c.stop) {
					const sv = c.velocity, rx = dx[0] - h * (sv ? sv[0] : 0), ry = dx[1] - h * (sv ? sv[1] : 0), rz = dx[2] - h * (sv ? sv[2] : 0);
					const dn = rx * nrm[0] + ry * nrm[1] + rz * nrm[2], ux = rx - nrm[0] * dn, uy = ry - nrm[1] * dn, uz = rz - nrm[2] * dn;
					ltx = ux * st.kT + st.lambdaT[0]; lty = uy * st.kT + st.lambdaT[1]; ltz = uz * st.kT + st.lambdaT[2];
					const bound = c.stop ? 1e30 : -c.friction * lamN, ll = len3(ltx, lty, ltz), ul = len3(ux, uy, uz);
					kt = st.kT;
					if (ll > bound) {
						const s = bound / ll;
						ltx *= s; lty *= s; ltz *= s;
						kt = ul > 1e-12 ? Math.min(st.kT, bound / ul) : st.kT;
					}
				}
				f[0] += -lamN * nrm[0] - ltx; f[1] += -lamN * nrm[1] - lty; f[2] += -lamN * nrm[2] - ltz;
				for (let r = 0; r < 3; r++)
					for (let col = 0; col < 3; col++) H[3 * r + col] += st.kN * nrm[r] * nrm[col] + kt * ((r === col ? 1 : 0) - nrm[r] * nrm[col]);
			}
		else if (contacts)
			for (const c of contacts) {
				const nrm = c.n, depth = nrm[0] * (c.target[0] - x[0]) + nrm[1] * (c.target[1] - x[1]) + nrm[2] * (c.target[2] - x[2]);
				if (!(depth > 0)) continue;
				const kc = this.contactStiffness, lambda = kc * depth;
				const sv = c.velocity, rx = dx[0] - h * (sv ? sv[0] : 0), ry = dx[1] - h * (sv ? sv[1] : 0), rz = dx[2] - h * (sv ? sv[2] : 0);
				const dn = rx * nrm[0] + ry * nrm[1] + rz * nrm[2], ux = rx - dn * nrm[0], uy = ry - dn * nrm[1], uz = rz - dn * nrm[2];
				let kt = 0;
				if (c.stop) kt = kc;
				else if (c.friction > 0) {
					const ul = len3(ux, uy, uz), eps = this.frictionEpsilon * h;
					kt = c.friction * lambda * (ul >= eps ? 1 / ul : 2 / eps - ul / (eps * eps));
				}
				f[0] += lambda * nrm[0] - kt * ux; f[1] += lambda * nrm[1] - kt * uy; f[2] += lambda * nrm[2] - kt * uz;
				for (let r = 0; r < 3; r++)
					for (let col = 0; col < 3; col++) H[3 * r + col] += kc * nrm[r] * nrm[col] + kt * ((r === col ? 1 : 0) - nrm[r] * nrm[col]);
			}
		// the self-contacts (OGC's energy, #96), at the positions as they are, the side from x_t
		if (this.selfContacts) this.selfContacts.add(i, q, p, f, H);
		// H^-1 f by the cofactors (H is symmetric)
		const c00 = H[4] * H[8] - H[5] * H[7], c01 = H[5] * H[6] - H[3] * H[8], c02 = H[3] * H[7] - H[4] * H[6];
		const det = H[0] * c00 + H[1] * c01 + H[2] * c02;
		if (!(Math.abs(det) > 1e-20 * inertia * inertia * inertia)) return;
		const c10 = H[2] * H[7] - H[1] * H[8], c11 = H[0] * H[8] - H[2] * H[6], c12 = H[1] * H[6] - H[0] * H[7];
		const c20 = H[1] * H[5] - H[2] * H[4], c21 = H[2] * H[3] - H[0] * H[5], c22 = H[0] * H[4] - H[1] * H[3];
		q.x[i] = x[0] + (c00 * f[0] + c10 * f[1] + c20 * f[2]) / det;
		q.y[i] = x[1] + (c01 * f[0] + c11 * f[1] + c21 * f[2]) / det;
		q.z[i] = x[2] + (c02 * f[0] + c12 * f[1] + c22 * f[2]) / det;
	}
	finish(p, h) {
		const q = this.positions;
		for (let i = 0; i < p.n; i++) {
			if (p.invMass[i] > 0) { p.vx[i] = (q.x[i] - p.x[i]) / h; p.vy[i] = (q.y[i] - p.y[i]) / h; p.vz[i] = (q.z[i] - p.z[i]) / h; }
			p.x[i] = q.x[i]; p.y[i] = q.y[i]; p.z[i] = q.z[i];
		}
	}
	// the largest stretch of the springs at p
	maxStretch(p) {
		let most = 0;
		for (const s of this.springs) if (s.rest > 0) most = Math.max(most, (len3(p.x[s.a] - p.x[s.b], p.y[s.a] - p.y[s.b], p.z[s.a] - p.z[s.b]) - s.rest) / s.rest);
		return most;
	}
}

// ---------------------------------------------------------------- projective dynamics
// opencloth::PdSolver (#33, Liu et al. 2013, Bouaziz et al. 2014): implicit
// Euler's step by a local step (each spring projected to its rest length,
// each triangle or tetrahedron's F to its nearest rotation) and a global
// step, (M/h^2 + sum w A^T A)(x - y) = sum w A^T (p - A y), with one matrix
// factored once (BandedCholesky). Springs weigh ks; elements 2 mu times their
// area or volume. Pinned particles stay where they are put. Chebyshev
// acceleration (Wang 2015) with rho > 0, after chebyshevDelay iterations.
// With selfContacts (#96, OGC's contact model; collision.OgcContactEnergy)
// the self-contacts are projective terms in the global step, which then
// assembles its matrix with them (blockPattern) and solves it by
// blockJacobiPcg from the iterate (PdSolver::SolveWithContacts);
// afterIteration is called after each iteration.
// reverse Cuthill-McKee over the free particles (rows[i] >= 0) joined by the
// entries, as PdSolver::RowOrder: each component from its particle of fewest
// neighbours (lowest index on a tie), breadth first, neighbours by how many
// they have (then index), reversed
function pdRowOrder(n, entries, rows) {
	const around = Array.from({ length: n }, () => new Set());
	for (const [a, b] of entries) if (a !== b && rows[a] >= 0 && rows[b] >= 0) { around[a].add(b); around[b].add(a); }
	const fewer = (x, y) => (around[x].size !== around[y].size ? around[x].size - around[y].size : x - y);
	const sorted = around.map((a) => Array.from(a).sort(fewer));
	const order = [], seen = new Uint8Array(n);
	for (;;) {
		let start = -1;
		for (let i = 0; i < n; i++) if (rows[i] >= 0 && !seen[i] && (start < 0 || fewer(i, start) < 0)) start = i;
		if (start < 0) break;
		let head = order.length;
		order.push(start); seen[start] = 1;
		for (; head < order.length; head++)
			for (const b of sorted[order[head]]) if (!seen[b]) { seen[b] = 1; order.push(b); }
	}
	return order.reverse();
}

export class PdSolver {
	constructor() {
		this.gravity = [0, -9.81, 0];
		this.iterations = 10;
		this.rho = 0;
		this.chebyshevDelay = 4;
		this.factorizations = 0;
		this.selfContacts = null;		// the self-contacts as projective terms (#96)
		this.afterIteration = null;
		this.clear();
	}
	clear() { this.springs = []; this.elements = []; this.dirty = true; }
	addSprings(springs) {
		for (let s = 0; s < springs.count; s++) if (springs.ks[s] > 0) this.springs.push({ a: springs.a[s], b: springs.b[s], rest: springs.rest[s], weight: springs.ks[s] });
		this.dirty = true;
	}
	// mu: N/m for the triangles, Pa for the tetrahedra
	addTriangles(cloth, mu) { this.addElements(cloth.particles, cloth.triangles, 3, mu); }
	addTets(cloth, mu) { this.addElements(cloth.particles, cloth.tets, 4, mu); }
	addElements(p, list, corners, mu) {
		for (let t = 0; t < list.length / corners; t++) {
			const v = Array.from(list.slice(corners * t, corners * t + corners)), rest = stvkRest(v.map((i) => [p.x[i], p.y[i], p.z[i]]));
			if (!rest) continue;
			const k = rest.k, c = [];
			for (let q = 0; q < corners; q++) {
				const row = [];
				for (let j = 0; j < k; j++) {
					if (q > 0) row.push(rest.dinv[q - 1][j]);
					else { let sum = 0; for (let i = 0; i < k; i++) sum -= rest.dinv[i][j]; row.push(sum); }
				}
				c.push(row);
			}
			this.elements.push({ v, c, weight: 2 * mu * rest.size });
		}
		this.dirty = true;
	}
	factor(p, h) {
		const n = p.n;
		this.index = new Int32Array(n).fill(-1);
		this.particle = [];
		for (let i = 0; i < n; i++) if (p.invMass[i] > 0) { this.index[i] = this.particle.length; this.particle.push(i); }
		const entries = [];
		for (const s of this.springs) entries.push([s.a, s.a, s.weight], [s.b, s.b, s.weight], [s.a, s.b, -s.weight]);
		for (const e of this.elements)
			for (let k = 0; k < e.v.length; k++)
				for (let l = k; l < e.v.length; l++) {
					let v = 0;
					for (let j = 0; j < e.c[k].length; j++) v += e.c[k][j] * e.c[l][j];
					entries.push([e.v[k], e.v[l], e.weight * v]);
				}
		this.entries = entries;		// for the global step with the self-contacts
		const bandwidth = () => {
			let w = 0;
			for (const [a, b] of entries) if (this.index[a] >= 0 && this.index[b] >= 0) w = Math.max(w, Math.abs(this.index[a] - this.index[b]));
			return w;
		};
		let bw = bandwidth();
		{		// reverse Cuthill-McKee when it narrows the band (PdSolver::RowOrder)
			const natural = Int32Array.from(this.index), order = pdRowOrder(n, entries, this.index);
			order.forEach((i, r) => { this.index[i] = r; });
			const reordered = bandwidth();
			if (reordered < bw) { bw = reordered; this.particle = order; } else this.index = natural;
		}
		this.matrix = new BandedCholesky(this.particle.length, bw);
		this.particle.forEach((i, r) => this.matrix.add(r, r, p.mass[i] / (h * h)));
		for (const [a, b, v] of entries) if (this.index[a] >= 0 && this.index[b] >= 0) this.matrix.add(this.index[a], this.index[b], v);
		this.mass = Float64Array.from(p.mass);
		this.h = h;
		this.dirty = false;
		this.factorizations++;
		return this.matrix.factor();
	}
	// mouse: { index, target, ks, kd, maxForce } or null, a force on y
	predict(p, h, external = null, mouse = null) {
		const n = p.n;
		let refactor = this.dirty || h !== this.h || !this.index || this.index.length !== n;
		for (let i = 0; i < n && !refactor; i++) refactor = p.mass[i] !== this.mass[i] || (p.invMass[i] > 0) !== (this.index[i] >= 0);
		if (refactor) this.factor(p, h);
		if (!this.y || this.y.x.length !== n) {
			this.y = { x: new Float64Array(n), y: new Float64Array(n), z: new Float64Array(n) };
			this.positions = { x: new Float64Array(n), y: new Float64Array(n), z: new Float64Array(n) };
		}
		const y = this.y, g = this.gravity, h2 = h * h;
		for (let i = 0; i < n; i++) {
			if (!(p.invMass[i] > 0)) { y.x[i] = p.x[i]; y.y[i] = p.y[i]; y.z[i] = p.z[i]; continue; }
			let ax = g[0], ay = g[1], az = g[2];
			if (external) { ax += external.x[i] * p.invMass[i]; ay += external.y[i] * p.invMass[i]; az += external.z[i] * p.invMass[i]; }
			if (mouse && i === mouse.index) {
				const { f } = core_mouse(mouse, p, i);
				ax += f[0] * p.invMass[i]; ay += f[1] * p.invMass[i]; az += f[2] * p.invMass[i];
			}
			y.x[i] = p.x[i] + h * p.vx[i] + h2 * ax; y.y[i] = p.y[i] + h * p.vy[i] + h2 * ay; y.z[i] = p.z[i] + h * p.vz[i] + h2 * az;
		}
		this.positions.x.set(y.x); this.positions.y.set(y.y); this.positions.z.set(y.z);
	}
	columns(e, x) {
		const f = [];
		for (let j = 0; j < e.c[0].length; j++) {
			const col = [0, 0, 0];
			e.v.forEach((i, k) => { const c = e.c[k][j]; col[0] += c * x.x[i]; col[1] += c * x.y[i]; col[2] += c * x.z[i]; });
			f.push(col);
		}
		return f;
	}
	rotation(f) {
		if (f.length === 2) return polarRotation2(f[0], f[1]);
		const r = polarRotation(m3.cols(f[0], f[1], f[2]));
		return [m3.col(r, 0), m3.col(r, 1), m3.col(r, 2)];
	}
	// The hot loop of PD (the local step and three solves a step's iteration):
	// its buffers are kept from step to step, the springs written out as
	// scalars, A y (the same in every iteration) found once a step, and the
	// three solves made in one pass over the factor (BandedCholesky.solve3)
	solve(p) {
		const n = p.n, m = this.particle.length, q = this.positions, y = this.y, particle = this.particle;
		if (!this.bx || this.bx.length !== n) { this.bx = new Float64Array(n); this.by = new Float64Array(n); this.bz = new Float64Array(n); }
		if (!this.rx || this.rx.length !== m) { this.rx = new Float64Array(m); this.ry = new Float64Array(m); this.rz = new Float64Array(m); }
		const bx = this.bx, by = this.by, bz = this.bz, b = [bx, by, bz], rx = this.rx, ry = this.ry, rz = this.rz;
		const cheb = this.rho > 0, rho2 = this.rho * this.rho;
		let prev1, prev2, omega = 1;
		if (cheb) { prev1 = { x: q.x.slice(), y: q.y.slice(), z: q.z.slice() }; prev2 = { x: q.x.slice(), y: q.y.slice(), z: q.z.slice() }; }
		// A y: each spring's y_a - y_b, each element's F at y
		const springs = this.springs, ns = springs.length, elements = this.elements;
		if (!this.springAy || this.springAy.length !== 3 * ns) this.springAy = new Float64Array(3 * ns);
		const say = this.springAy;
		for (let k = 0; k < ns; k++) {
			const s = springs[k];
			say[3 * k] = y.x[s.a] - y.x[s.b]; say[3 * k + 1] = y.y[s.a] - y.y[s.b]; say[3 * k + 2] = y.z[s.a] - y.z[s.b];
		}
		const elementAy = elements.map((e) => this.columns(e, y));
		const contacts = this.selfContacts && this.selfContacts.size > 0, start = { x: p.x, y: p.y, z: p.z };
		if (contacts) {		// the pattern: the springs', the elements' and every pair's blocks
			const cols = Array.from({ length: n }, () => new Set());
			for (const [a, b] of this.entries) { cols[a].add(b); cols[b].add(a); }
			for (const q of this.selfContacts.pairs) for (const a of q.i) for (const b of q.i) cols[a].add(b);
			this.pattern = blockPattern(cols);
			this.cgIterations = 0;
		}
		for (let it = 0; it < this.iterations; it++) {
			// local: w A^T (p - A y) for each constraint's projection p at the positions
			bx.fill(0); by.fill(0); bz.fill(0);
			for (let k = 0; k < ns; k++) {
				const s = springs[k], a = s.a, c = s.b, w = s.weight;
				const dx = q.x[a] - q.x[c], dy = q.y[a] - q.y[c], dz = q.z[a] - q.z[c], l = len3(dx, dy, dz), r = l > 1e-12 ? s.rest / l : 0;
				const tx = w * (r * dx - say[3 * k]), ty = w * (r * dy - say[3 * k + 1]), tz = w * (r * dz - say[3 * k + 2]);
				bx[a] += tx; bx[c] -= tx; by[a] += ty; by[c] -= ty; bz[a] += tz; bz[c] -= tz;
			}
			for (let k = 0; k < elements.length; k++) {
				const e = elements[k], rot = this.rotation(this.columns(e, q)), fy = elementAy[k];
				for (let c = 0; c < e.v.length; c++) {
					const i = e.v[c], ec = e.c[c];
					for (let d = 0; d < 3; d++) {
						let sum = 0;
						for (let j = 0; j < rot.length; j++) sum += ec[j] * (rot[j][d] - fy[j][d]);
						b[d][i] += e.weight * sum;
					}
				}
			}
			// global: the three solves with the one factored matrix (with the self-contacts: by conjugate gradients)
			if (contacts) this.solveWithContacts(p, start);
			else {
				for (let row = 0; row < m; row++) { const i = particle[row]; rx[row] = bx[i]; ry[row] = by[i]; rz[row] = bz[i]; }
				this.matrix.solve3(rx, ry, rz);
				for (let row = 0; row < m; row++) { const i = particle[row]; q.x[i] = y.x[i] + rx[row]; q.y[i] = y.y[i] + ry[row]; q.z[i] = y.z[i] + rz[row]; }
			}
			if (!cheb) { if (this.afterIteration) this.afterIteration(); continue; }
			const k = it - this.chebyshevDelay;
			omega = k < 0 ? 1 : k === 0 ? 2 / (2 - rho2) : 4 / (4 - rho2 * omega);
			for (let i = 0; i < n; i++) {
				if (!(p.invMass[i] > 0)) continue;
				for (const c of ['x', 'y', 'z']) {
					const v = omega * (q[c][i] - prev2[c][i]) + prev2[c][i];
					prev2[c][i] = prev1[c][i]; prev1[c][i] = v; q[c][i] = v;
				}
			}
			if (this.afterIteration) {
				this.afterIteration();
				for (const c of ['x', 'y', 'z']) prev1[c].set(q[c]);		// the iterate as the caller left it
			}
		}
	}
	// the global step with the self-contacts at the iterate: the matrix with their terms, x - y by conjugate gradients
	solveWithContacts(p, start) {
		const n = p.n, q = this.positions, y = this.y, pat = this.pattern, h2 = this.h * this.h;
		const terms = this.selfContacts.projections(q, start), A = new Float64Array(9 * pat.col.length);
		const addI = (slot, v) => { A[9 * slot] += v; A[9 * slot + 4] += v; A[9 * slot + 8] += v; };
		for (let i = 0; i < n; i++) addI(pat.diag[i], p.mass[i] / h2);
		for (const [a, b, v] of this.entries) { addI(pat.slot(a, b), v); if (a !== b) addI(pat.slot(b, a), v); }
		const rhs = new Float64Array(3 * n), u = new Float64Array(3 * n);
		for (let i = 0; i < n; i++) { rhs[3 * i] = this.bx[i]; rhs[3 * i + 1] = this.by[i]; rhs[3 * i + 2] = this.bz[i]; }
		for (const t of terms) {
			const zy = [0, 0, 0];
			for (let k = 0; k < 4; k++) { zy[0] += t.w[k] * y.x[t.i[k]]; zy[1] += t.w[k] * y.y[t.i[k]]; zy[2] += t.w[k] * y.z[t.i[k]]; }
			const d = [t.target[0] - zy[0], t.target[1] - zy[1], t.target[2] - zy[2]], m = t.m;
			const r = [m[0] * d[0] + m[1] * d[1] + m[2] * d[2], m[3] * d[0] + m[4] * d[1] + m[5] * d[2], m[6] * d[0] + m[7] * d[1] + m[8] * d[2]];
			for (let k = 0; k < 4; k++) {
				for (let c = 0; c < 3; c++) rhs[3 * t.i[k] + c] += t.w[k] * r[c];
				for (let l = 0; l < 4; l++) {
					const o = 9 * pat.slot(t.i[k], t.i[l]), ww = t.w[k] * t.w[l];
					for (let e = 0; e < 9; e++) A[o + e] += ww * m[e];
				}
			}
		}
		for (let i = 0; i < n; i++)
			if (p.invMass[i] > 0) { u[3 * i] = q.x[i] - y.x[i]; u[3 * i + 1] = q.y[i] - y.y[i]; u[3 * i + 2] = q.z[i] - y.z[i]; }
		this.cgIterations += blockJacobiPcg(pat, A, p.invMass, rhs, u, 1e-4, 100);
		for (let i = 0; i < n; i++)
			if (p.invMass[i] > 0) { q.x[i] = y.x[i] + u[3 * i]; q.y[i] = y.y[i] + u[3 * i + 1]; q.z[i] = y.z[i] + u[3 * i + 2]; }
	}
	finish(p, h) {
		const q = this.positions;
		for (let i = 0; i < p.n; i++) {
			// a pinned particle keeps its velocity (zero, or the rate the caller
			// moves it at) and goes where the caller put it in 'positions'
			if (p.invMass[i] > 0) { p.vx[i] = (q.x[i] - p.x[i]) / h; p.vy[i] = (q.y[i] - p.y[i]) / h; p.vz[i] = (q.z[i] - p.z[i]) / h; }
			p.x[i] = q.x[i]; p.y[i] = q.y[i]; p.z[i] = q.z[i];
		}
	}
	// the constraints' energy at x: springs ks/2 (l - rest)^2, elements w/2 |F - R|^2
	elasticEnergy(x) {
		let e = 0;
		for (const s of this.springs) { const c = len3(x.x[s.a] - x.x[s.b], x.y[s.a] - x.y[s.b], x.z[s.a] - x.z[s.b]) - s.rest; e += 0.5 * s.weight * c * c; }
		for (const el of this.elements) {
			const f = this.columns(el, x), r = this.rotation(f);
			f.forEach((col, j) => { const d = v3.sub(col, r[j]); e += 0.5 * el.weight * v3.dot(d, d); });
		}
		return e;
	}
	maxStretch(p) {
		let most = 0;
		for (const s of this.springs) if (s.rest > 0) most = Math.max(most, (len3(p.x[s.a] - p.x[s.b], p.y[s.a] - p.y[s.b], p.z[s.a] - p.z[s.b]) - s.rest) / s.rest);
		return most;
	}
}

// ---------------------------------------------------------------- wind
// opencloth/wind.h (#59): an aerodynamic force on every triangle,
// f = 1/2 rho A (C_n |u_n| u_n + C_t |u_t| u_t), u the air's velocity relative
// to the triangle (u_n across it, u_t along it), a third on each corner; and
// gusts, an Ornstein-Uhlenbeck offset to the mean wind from a seeded xorshift.

// Inextensible cloth by fast projection (Goldenthal, Harmon, Fattal,
// Bercovier and Grinspun, "Efficient Simulation of Inextensible Cloth",
// SIGGRAPH 2007), as opencloth::FastProjectionSolver. The structural (warp
// and weft) edges are constraints C = |x_b - x_a|^2 / l - l; shear and
// bending are soft springs. A step: the forces move the cloth to x_0
// (implicit Euler by default, or explicit); then, while some edge's strain
// is over the tolerance, (dC W dC^T) y = C and x -= alpha W dC^T y (alpha
// halved from 1 until |C|^2 falls), the matrix's
// rows in the order of the edges' lower particle (banded) and factored with
// BandedCholesky; contacts(p, positions, h); v = (x - x_start) / h. A step
// that does not converge is taken again as two halves.
export class FastProjectionSolver {
	constructor() {
		this.gravity = [0, -9.81, 0];
		this.damping = 0;
		this.implicit = true;
		this.tolerance = 0.001;
		// 0: each edge held at its rest length l, to 'tolerance'; above 0, each
		// edge held at L = l (1 + strainLimit), to max(min(tolerance,
		// strainLimit / 10), 1e-4) of l (opencloth::FastProjectionSolver::strain_limit)
		this.strainLimit = 0;
		this.maxIterations = 10;
		this.maxHalvings = 3;
		this.iterations = 0; this.halvings = 0; this.converged = true;
		this.implicitSolver = new ImplicitEuler();
		this.clear();
	}
	clear() { this.constraints = []; this.springs = { count: 0, a: [], b: [], rest: [], ks: [], kd: [] }; this.dirty = true; }
	addConstraint(a, b, rest) { this.constraints.push({ a, b, rest }); this.dirty = true; }
	// a constraint per structural edge, makeSprings(cloth, k) on the shear edges and bending triples
	addCloth(cloth, k) {
		const all = makeSprings(cloth, k), ne = cloth.edgeKind.length, s = this.springs;
		for (let i = 0; i < all.count; i++) {
			if (i < ne && cloth.edgeKind[i] === 0) { this.addConstraint(all.a[i], all.b[i], all.rest[i]); continue; }
			if (all.ks[i] === 0 && all.kd[i] === 0) continue;
			s.a.push(all.a[i]); s.b.push(all.b[i]); s.rest.push(all.rest[i]); s.ks.push(all.ks[i]); s.kd.push(all.kd[i]); s.count++;
		}
	}
	build(n) {
		const c = this.constraints, m = c.length;
		const key = (i) => [Math.min(c[i].a, c[i].b), Math.max(c[i].a, c[i].b)];
		this.row = Array.from({ length: m }, (_, i) => i).sort((x, y) => { const kx = key(x), ky = key(y); return kx[0] - ky[0] || kx[1] - ky[1] || x - y; });
		const at = Array.from({ length: n }, () => []);
		this.row.forEach((ci, r) => { at[c[ci].a].push([r, -1]); at[c[ci].b].push([r, 1]); });
		this.pairs = [];
		this.bandwidth = 0;
		for (let i = 0; i < n; i++)
			for (let s = 0; s < at[i].length; s++)
				for (let t = s + 1; t < at[i].length; t++) {
					const r0 = at[i][s][0], r1 = at[i][t][0];
					this.pairs.push([Math.max(r0, r1), Math.min(r0, r1), i, at[i][s][1] * at[i][t][1]]);
					this.bandwidth = Math.max(this.bandwidth, Math.abs(r0 - r1));
				}
		this.c = new Float64Array(m); this.y = new Float64Array(m); this.lambda = new Float64Array(m);
		this.force = new Float64Array(m); this.grad = new Float64Array(3 * m);
		this.n = n;
		this.dirty = false;
	}
	predict(p, h, external = null, mouse = { index: -1 }) {
		const n = p.n;
		if (!this.f || this.f.x.length !== n) {
			this.f = makeVecArray(n);
			this.positions = { x: new Float64Array(n), y: new Float64Array(n), z: new Float64Array(n) };
		}
		const f = this.f, q = this.positions;
		computeForces(p, velocitiesOf(p), this.springs, { gravity: this.gravity, damping: this.damping, external }, mouse, f);
		if (this.implicit) {
			// implicit Euler on a copy: v~, and x + h v~
			const tmp = { ...p, x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z),
				vx: Float64Array.from(p.vx), vy: Float64Array.from(p.vy), vz: Float64Array.from(p.vz) };
			this.implicitSolver.step(tmp, this.springs, f, mouse, h);
			q.x.set(tmp.x); q.y.set(tmp.y); q.z.set(tmp.z);
			return;
		}
		for (let i = 0; i < n; i++) {
			const w = p.invMass[i];
			q.x[i] = p.x[i] + (w > 0 ? h * (p.vx[i] + h * w * f.x[i]) : 0);
			q.y[i] = p.y[i] + (w > 0 ? h * (p.vy[i] + h * w * f.y[i]) : 0);
			q.z[i] = p.z[i] + (w > 0 ? h * (p.vz[i] + h * w * f.z[i]) : 0);
		}
	}
	// C = |d|^2 / L - L (L = l (1 + strainLimit)), the gradients and the
	// largest |len - L| / l of the rows with a free end; |C|^2 in merit
	evaluate(p) {
		const q = this.positions, c = this.constraints, g = this.grad;
		let most = 0;
		this.merit = 0;
		this.row.forEach((ci, r) => {
			const k = c[ci];
			if (!(p.invMass[k.a] > 0) && !(p.invMass[k.b] > 0)) { this.c[r] = 0; g[3 * r] = g[3 * r + 1] = g[3 * r + 2] = 0; return; }
			const dx = q.x[k.b] - q.x[k.a], dy = q.y[k.b] - q.y[k.a], dz = q.z[k.b] - q.z[k.a], len2 = dx * dx + dy * dy + dz * dz;
			const held = k.rest * (1 + this.strainLimit);		// L
			this.c[r] = len2 / held - held;
			this.merit += this.c[r] * this.c[r];
			g[3 * r] = 2 * dx / held; g[3 * r + 1] = 2 * dy / held; g[3 * r + 2] = 2 * dz / held;
			most = Math.max(most, Math.abs(Math.sqrt(len2) - held) / k.rest);
		});
		return most;
	}
	// Algorithm 1 on the positions; true if every strain is within the tolerance
	project(p, h) {
		if (this.dirty || this.n !== p.n) this.build(p.n);
		const m = this.row.length, c = this.constraints, g = this.grad, q = this.positions, y = this.y, w = p.invMass;
		this.lambda.fill(0);
		let strain = this.evaluate(p), j = 0;
		const limit = this.strainLimit > 0 ? Math.max(Math.min(this.tolerance, this.strainLimit / 10), 1e-4) : this.tolerance;
		while (strain > limit && j < this.maxIterations) {
			if (!this.matrix || this.matrix.n !== m || this.matrix.bw !== Math.min(this.bandwidth, Math.max(0, m - 1))) this.matrix = new BandedCholesky(m, this.bandwidth);
			const A = this.matrix;
			A.clear();
			for (let r = 0; r < m; r++) {
				const k = c[this.row[r]], wr = w[k.a] + w[k.b];
				A.add(r, r, wr > 0 ? wr * (g[3 * r] ** 2 + g[3 * r + 1] ** 2 + g[3 * r + 2] ** 2) : 1);
				y[r] = this.c[r];
			}
			for (const [r, s, i, sign] of this.pairs)
				if (w[i] > 0) A.add(r, s, sign * w[i] * (g[3 * r] * g[3 * s] + g[3 * r + 1] * g[3 * s + 1] + g[3 * r + 2] * g[3 * s + 2]));
			if (!A.factor()) break;
			A.solve(y);
			// dx = -W dC^T y; then x += alpha dx, alpha halved until |C|^2 falls
			const n = p.n;
			if (!this.dx || this.dx.length !== 3 * n) this.dx = new Float64Array(3 * n);
			const dx = this.dx;
			dx.fill(0);
			for (let r = 0; r < m; r++) {
				const k = c[this.row[r]], sa = w[k.a] * y[r], sb = -w[k.b] * y[r];
				dx[3 * k.a] += sa * g[3 * r]; dx[3 * k.a + 1] += sa * g[3 * r + 1]; dx[3 * k.a + 2] += sa * g[3 * r + 2];
				dx[3 * k.b] += sb * g[3 * r]; dx[3 * k.b + 1] += sb * g[3 * r + 1]; dx[3 * k.b + 2] += sb * g[3 * r + 2];
			}
			const move = (a) => { for (let i = 0; i < n; i++) { q.x[i] += a * dx[3 * i]; q.y[i] += a * dx[3 * i + 1]; q.z[i] += a * dx[3 * i + 2]; } };
			const before = this.merit;
			let alpha = 1;
			move(1);
			strain = this.evaluate(p);
			for (let tries = 0; tries < 8 && !(this.merit < before); tries++) { alpha *= 0.5; move(-alpha); strain = this.evaluate(p); }
			for (let r = 0; r < m; r++) this.lambda[r] += alpha * y[r];
			j++;
			if (!Number.isFinite(strain) || !(this.merit < before)) break;
		}
		this.iterations = (this.inStep ? this.iterations : 0) + j;
		for (let r = 0; r < m; r++)
			this.force[this.row[r]] = Math.hypot(g[3 * r], g[3 * r + 1], g[3 * r + 2]) * this.lambda[r] / (h * h);
		this.converged = strain <= limit;
		return this.converged;
	}
	finish(p, h) {
		const q = this.positions;
		for (let i = 0; i < p.n; i++) {
			// a pinned particle keeps its velocity (zero, or the rate the caller
			// moves it at) and goes where the caller put it in 'positions'
			if (p.invMass[i] > 0) { p.vx[i] = (q.x[i] - p.x[i]) / h; p.vy[i] = (q.y[i] - p.y[i]) / h; p.vz[i] = (q.z[i] - p.z[i]) / h; }
			p.x[i] = q.x[i]; p.y[i] = q.y[i]; p.z[i] = q.z[i];
		}
	}
	stepPart(p, h, external, mouse, contacts, depth) {
		this.predict(p, h, external, mouse);
		if (!this.project(p, h) && depth < this.maxHalvings) {
			this.halvings++;
			return this.stepPart(p, h / 2, external, mouse, contacts, depth + 1) + this.stepPart(p, h / 2, external, mouse, contacts, depth + 1);
		}
		if (contacts) contacts(p, this.positions, h);
		this.finish(p, h);
		return 1;
	}
	// one step of h; returns the steps it took (more than 1 when halved)
	step(p, h, external = null, mouse = { index: -1 }, contacts = null) {
		this.iterations = 0; this.halvings = 0; this.inStep = true;
		const steps = this.stepPart(p, h, external, mouse, contacts, 0);
		this.inStep = false;
		return steps;
	}
	// the largest |len - l| / l at the positions q ({x, y, z}); with p, edges between two pinned particles left out
	maxStrain(q, p = null) {
		let most = 0;
		for (const k of this.constraints) {
			if (p && !(p.invMass[k.a] > 0) && !(p.invMass[k.b] > 0)) continue;
			most = Math.max(most, Math.abs(Math.hypot(q.x[k.b] - q.x[k.a], q.y[k.b] - q.y[k.a], q.z[k.b] - q.z[k.a]) - k.rest) / k.rest);
		}
		return most;
	}
}

export function defaultWind() {
	return { velocity: [0, 0, 0], airDensity: 1.2, normalDrag: 1, tangentialDrag: 0.02, gustStrength: 0, gustTime: 1 };
}

// adds the force on the triangles to f (a vec array); v: the velocities (a vec
// array, Verlet's) or null for p's own; fixed particles get none
export function addWindForces(triangles, p, v, air, wind, f) {
	const vx = v ? v.x : p.vx, vy = v ? v.y : p.vy, vz = v ? v.z : p.vz, half = 0.5 * wind.airDensity;
	for (let t = 0; t + 2 < triangles.length; t += 3) {
		const a = triangles[t], b = triangles[t + 1], c = triangles[t + 2];
		const ex = p.x[b] - p.x[a], ey = p.y[b] - p.y[a], ez = p.z[b] - p.z[a];
		const gx = p.x[c] - p.x[a], gy = p.y[c] - p.y[a], gz = p.z[c] - p.z[a];
		let nx = ey * gz - ez * gy, ny = ez * gx - ex * gz, nz = ex * gy - ey * gx;
		const twice = len3(nx, ny, nz);
		if (!(twice > 0)) continue;
		nx /= twice; ny /= twice; nz /= twice;
		const ux = air[0] - (vx[a] + vx[b] + vx[c]) / 3, uy = air[1] - (vy[a] + vy[b] + vy[c]) / 3, uz = air[2] - (vz[a] + vz[b] + vz[c]) / 3;
		const un = ux * nx + uy * ny + uz * nz, tx = ux - un * nx, ty = uy - un * ny, tz = uz - un * nz;
		const k = half * 0.5 * twice, kn = k * wind.normalDrag * Math.abs(un) * un, kt = k * wind.tangentialDrag * len3(tx, ty, tz);
		const fx = (kn * nx + kt * tx) / 3, fy = (kn * ny + kt * ty) / 3, fz = (kn * nz + kt * tz) / 3;
		for (const i of [a, b, c]) if (p.invMass[i] > 0) { f.x[i] += fx; f.y[i] += fy; f.z[i] += fz; }
	}
}
// the same into f, made the particles' size and zeroed first
export function computeWindForces(triangles, p, v, air, wind, f) {
	if (!f || f.x.length !== p.n) f = makeVecArray(p.n);
	else { f.x.fill(0); f.y.fill(0); f.z.fill(0); }
	addWindForces(triangles, p, v, air, wind, f);
	return f;
}

export class Gusts {
	constructor(seed = 1) { this.reset(seed); }
	reset(seed = 1) { this.state = (seed >>> 0) || 1; this.offset = [0, 0, 0]; }
	// about normal, mean 0, variance 1: four xorshift32 uniforms summed
	normal() {
		let sum = 0;
		for (let k = 0; k < 4; k++) {
			let x = this.state;
			x ^= x << 13; x >>>= 0;
			x ^= x >>> 17;
			x ^= x << 5; x >>>= 0;
			this.state = x;
			sum += x / 4294967296;
		}
		return (sum - 2) * 1.7320508075688772;
	}
	// moves the offset on by dt; returns the air's velocity
	advance(wind, dt) {
		if (wind.gustStrength > 0 && wind.gustTime > 0 && dt > 0) {
			const decay = Math.exp(-dt / wind.gustTime), spread = wind.gustStrength * Math.sqrt(Math.max(0, 1 - decay * decay));
			const x = this.normal(), y = this.normal(), z = this.normal();
			this.offset = [decay * this.offset[0] + spread * x, decay * this.offset[1] + spread * 0.5 * y, decay * this.offset[2] + spread * z];
		} else if (!(wind.gustStrength > 0)) this.offset = [0, 0, 0];
		return wind.velocity.map((w, k) => w + this.offset[k]);
	}
}

function core_mouse(mouse, p, i) {
	const f = { x: [0], y: [0], z: [0] };
	addMouseForce(mouse, p.x[i], p.y[i], p.z[i], p.vx[i], p.vy[i], p.vz[i], f, 0);
	const dx = p.x[i] - mouse.target[0], dy = p.y[i] - mouse.target[1], dz = p.z[i] - mouse.target[2], len = len3(dx, dy, dz);
	const kx = new Array(9).fill(0), kv = new Array(9).fill(0);
	if (len < 1e-6) { kx[0] = kx[4] = kx[8] = -mouse.ks; }
	else {
		const nv = [dx / len, dy / len, dz / len], limited = len * mouse.ks > mouse.maxForce;
		for (let r = 0; r < 3; r++)
			for (let c = 0; c < 3; c++) {
				const nn = nv[r] * nv[c], id = r === c ? 1 : 0;
				kx[3 * r + c] = limited ? -(mouse.maxForce / len) * (id - nn) : -mouse.ks * id;
				kv[3 * r + c] = mouse.kd * nn;
			}
	}
	return { f: [f.x[0], f.y[0], f.z[0]], kx, kv };
}

// ---------------------------------------------------------------- intersections
// The edge-triangle pairs (sharing no particle) where a triangle edge
// properly crosses a triangle of the cloth: none for a cloth free of
// self-intersection (#48; opencloth::CountIntersections in C++). The
// triangles go into a uniform grid of cells the size of the largest
// triangle's box; each edge is tested against the triangles of the cells its
// box covers. Positions within 512 cells of the origin.
export function countIntersections(cloth, p) {
	const tri = cloth.triangles, nt = tri.length / 3, X = p.x, Y = p.y, Z = p.z;
	// the triangle edges, each once (kept with the cloth)
	if (!cloth.collisionEdges) {
		const seen = new Set(), list = [];
		for (let t = 0; t < nt; t++)
			for (let c = 0; c < 3; c++) {
				const a = tri[3 * t + c], b = tri[3 * t + ((c + 1) % 3)], k = a < b ? a * 1048576 + b : b * 1048576 + a;
				if (!seen.has(k)) { seen.add(k); list.push(Math.min(a, b), Math.max(a, b)); }
			}
		cloth.collisionEdges = Uint32Array.from(list);
	}
	let cell = 1e-9;
	for (let t = 0; t < nt; t++) {
		const a = tri[3 * t], b = tri[3 * t + 1], d = tri[3 * t + 2];
		cell = Math.max(cell, Math.max(X[a], X[b], X[d]) - Math.min(X[a], X[b], X[d]),
			Math.max(Y[a], Y[b], Y[d]) - Math.min(Y[a], Y[b], Y[d]), Math.max(Z[a], Z[b], Z[d]) - Math.min(Z[a], Z[b], Z[d]));
	}
	const key = (i, j, k) => ((i + 512) * 1024 + (j + 512)) * 1024 + (k + 512);
	const grid = new Map();
	for (let t = 0; t < nt; t++) {
		const a = tri[3 * t], b = tri[3 * t + 1], d = tri[3 * t + 2];
		const i0 = Math.floor(Math.min(X[a], X[b], X[d]) / cell), i1 = Math.floor(Math.max(X[a], X[b], X[d]) / cell);
		const j0 = Math.floor(Math.min(Y[a], Y[b], Y[d]) / cell), j1 = Math.floor(Math.max(Y[a], Y[b], Y[d]) / cell);
		const k0 = Math.floor(Math.min(Z[a], Z[b], Z[d]) / cell), k1 = Math.floor(Math.max(Z[a], Z[b], Z[d]) / cell);
		for (let i = i0; i <= i1; i++) for (let j = j0; j <= j1; j++) for (let k = k0; k <= k1; k++) {
			const id = key(i, j, k);
			const list = grid.get(id);
			if (list) list.push(t); else grid.set(id, [t]);
		}
	}
	const edges = cloth.collisionEdges, stamp = new Int32Array(nt).fill(-1);
	let count = 0;
	for (let e = 0; e < edges.length / 2; e++) {
		const ia = edges[2 * e], ib = edges[2 * e + 1];
		const ax = X[ia], ay = Y[ia], az = Z[ia], bx = X[ib], by = Y[ib], bz = Z[ib];
		const i0 = Math.floor(Math.min(ax, bx) / cell), i1 = Math.floor(Math.max(ax, bx) / cell);
		const j0 = Math.floor(Math.min(ay, by) / cell), j1 = Math.floor(Math.max(ay, by) / cell);
		const k0 = Math.floor(Math.min(az, bz) / cell), k1 = Math.floor(Math.max(az, bz) / cell);
		for (let i = i0; i <= i1; i++) for (let j = j0; j <= j1; j++) for (let k = k0; k <= k1; k++) {
			const list = grid.get(key(i, j, k));
			if (!list) continue;
			for (const t of list) {
				if (stamp[t] === e) continue;
				stamp[t] = e;
				const t0 = tri[3 * t], t1 = tri[3 * t + 1], t2 = tri[3 * t + 2];
				if (ia === t0 || ia === t1 || ia === t2 || ib === t0 || ib === t1 || ib === t2) continue;
				// a proper crossing: the ends on both sides of the plane, the crossing point inside
				const ux = X[t1] - X[t0], uy = Y[t1] - Y[t0], uz = Z[t1] - Z[t0];
				const vx = X[t2] - X[t0], vy = Y[t2] - Y[t0], vz = Z[t2] - Z[t0];
				const nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx;
				const da = nx * (ax - X[t0]) + ny * (ay - Y[t0]) + nz * (az - Z[t0]);
				const db = nx * (bx - X[t0]) + ny * (by - Y[t0]) + nz * (bz - Z[t0]);
				if (da * db >= 0) continue;
				const s = da / (da - db), px = ax + (bx - ax) * s, py = ay + (by - ay) * s, pz = az + (bz - az) * s;
				const side = (i0_, i1_) => {		// the sign of the corner i0_, i1_, crossing point, along n
					const qx = X[i0_] - px, qy = Y[i0_] - py, qz = Z[i0_] - pz, rx = X[i1_] - px, ry = Y[i1_] - py, rz = Z[i1_] - pz;
					return nx * (qy * rz - qz * ry) + ny * (qz * rx - qx * rz) + nz * (qx * ry - qy * rx);
				};
				const w0 = side(t1, t2), w1 = side(t2, t0), w2 = side(t0, t1);
				if ((w0 > 0 && w1 > 0 && w2 > 0) || (w0 < 0 && w1 < 0 && w2 < 0)) count++;
			}
		}
	}
	return count;
}

// ---------------------------------------------------------------- picking and stepping

// the particle nearest to the camera within 'radius' of the ray (origin,
// unit direction), with its distance along the ray, or null
export function pickOnRay(p, origin, dir, radius) {
	let best = -1, bestT = 0;
	for (let i = 0; i < p.n; i++) {
		const dx = p.x[i] - origin[0], dy = p.y[i] - origin[1], dz = p.z[i] - origin[2];
		const t = dx * dir[0] + dy * dir[1] + dz * dir[2];
		if (t <= 0) continue;
		const ox = dx - t * dir[0], oy = dy - t * dir[1], oz = dz - t * dir[2];
		if (ox * ox + oy * oy + oz * oz >= radius * radius) continue;
		if (best === -1 || t < bestT) { best = i; bestT = t; }
	}
	return best === -1 ? null : { index: best, depth: bestT };
}

// fixed steps of 'step' seconds, at most maxSteps after a slow frame
export class FixedTimeStep {
	constructor(step = 1 / 60, maxSteps = 5) {
		this.step = step;
		this.maxSteps = maxSteps;
		this.reset();
	}
	reset() { this.accumulator = this.step; }
	addTime(seconds) { this.accumulator = Math.min(this.accumulator + seconds, this.maxSteps * this.step); }
	takeStep() {
		if (this.accumulator < this.step) return false;
		this.accumulator -= this.step;
		return true;
	}
}

// ---------------------------------------------------------------- the Statistics panel's stages
// the solvers' stages timed while the panel's table is open (profile.js), with
// the C++ core's names (OPENCLOTH_PROFILE in core/src)
computeForces = profiled('ComputeForces', computeForces);
integrateExplicitEuler = profiled('Integrate', integrateExplicitEuler);
integrateSemiImplicitEuler = profiled('Integrate', integrateSemiImplicitEuler);
integrateMidpoint = profiled('IntegrateMidpoint', integrateMidpoint);
integrateRK4 = profiled('IntegrateRK4', integrateRK4);
integrateVerlet = profiled('Integrate', integrateVerlet);
limitStrain = profiled('LimitStrain', limitStrain);
profileMethods(ImplicitEuler, { step: 'ImplicitEuler::Step' });
profileMethods(Imex, { step: 'Imex::Step' });
profileMethods(CorotatedFem, { step: 'CorotatedFem::Step' });
profileMethods(MeshlessCloth, { step: 'MeshlessCloth::Step' });
profileMethods(MeshlessFem, { step: 'MeshlessFem::Step' });
profileMethods(PbdSolver, { predict: 'PbdSolver::Predict', project: 'PbdSolver::Project', finish: 'PbdSolver::Finish' });
profileMethods(XpbdSolver, { predict: 'XpbdSolver::Predict', project: 'XpbdSolver::Project', finish: 'XpbdSolver::Finish' });
profileMethods(SbdSolver, { project: 'SbdSolver::Project' });
profileMethods(VbdSolver, { predict: 'VbdSolver::Predict', solve: 'VbdSolver::Solve', finish: 'VbdSolver::Finish' });
profileMethods(PdSolver, { predict: 'PdSolver::Predict', solve: 'PdSolver::Solve', finish: 'PdSolver::Finish' });
profileMethods(FastProjectionSolver, { predict: 'FastProjection::Predict', project: 'FastProjection::Project', finish: 'FastProjection::Finish' });
