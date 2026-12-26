// Last modified: 26 December 2026
// test_stability.mjs: the web app's methods run without a window, checked for
// NaNs and bounded energy, as core/tests/test_stability.cpp checks the C++
// core (issue #24). Run with Node.js 18 or later:
//
//   node web/app/test_stability.mjs
//
// The cloth falls onto the ellipsoid (0 - 2 s), its free corner is dragged
// around and under it (2 - 5 s), then let go to settle (5 - 10 s). After every
// 1/60 s step: all positions and velocities finite, no particle below the
// ground or more than 0.1 of the radius inside the ellipsoid, and without a
// pull the energy (kinetic + gravitational + spring) never more than 2 % of
// the initial energy above its value at the start or at letting go. At the
// end, with the default sliding contact, the kinetic energy is below 1 % of
// the initial energy ('stop' can glue the cloth to the ellipsoid); a cloth
// still moving at 10 s gets up to 10 s more, with the same checks (a folded,
// lightly damped cloth can slip off the ellipsoid late, and when is chaotic),
// and the table says when it settled. Every method
// runs with the apps' defaults and both ellipsoid contacts; exit code 1 if a
// check failed. The GPU methods run as their CPU versions (core.JacobiVerlet,
// core.GridSpringVerlet and core.GridImplicitEuler, the same computation as
// the shaders); GPU PBD once, as it has no contact settings. The "crossings"
// column: the most edges through a triangle at any step (#48,
// core.countIntersections); PBD and XPBD with the collision pass's
// self-collision and CCD (#50, ClothMethod.collision) must have none, for the
// other methods it is for information.
import { countIntersections } from './core.js';
import { ClothMethod, ExplicitEuler, SemiImplicitEuler, Verlet, ImplicitEuler, Imex, CorotatedFem, MeshlessCloth, Pbd, Xpbd, Sbd, Vbd, Avbd, Pd, Esic, GpuVerletReference, GpuSpringReference, GpuImplicitReference } from './methods.js';

const STEP = 1 / 60, STEPS = 600, MAX_STEPS = 1200, DRAG_START = 120, DRAG_END = 300, CORNER = 420;
const PATH = [[1.5, 1.0, 2.0], [0.5, 0.3, 1.2], [-0.5, 0.4, -0.8], [-1.5, 1.2, -1.5]];
const ENERGY_SLACK = 0.02, SETTLED = 0.01, MAX_PENETRATION = 0.1;
let failures = 0;

// Verlet keeps its velocity as x - x_last
function velocity(m, i) {
	const p = m.particles;
	if (m instanceof Verlet) {
		const h = STEP / m.substeps;
		return [(p.x[i] - m.xLast.x[i]) / h, (p.y[i] - m.xLast.y[i]) / h, (p.z[i] - m.xLast.z[i]) / h];
	}
	return [p.vx[i], p.vy[i], p.vz[i]];
}

function energy(m) {
	const p = m.particles;
	let kinetic = 0, gravity = 0, spring = 0;
	for (let i = 0; i < p.n; i++) {
		const v = velocity(m, i);
		kinetic += 0.5 * p.mass[i] * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
		gravity += p.mass[i] * 9.81 * p.y[i];
	}
	const s = m.springs;
	if (s)
		for (let k = 0; k < s.count; k++) {
			const a = s.a[k], b = s.b[k];
			const stretch = Math.hypot(p.x[a] - p.x[b], p.y[a] - p.y[b], p.z[a] - p.z[b]) - s.rest[k];
			spring += 0.5 * s.ks[k] * stretch * stretch;
		}
	else if (m.solver && m.solver.elasticEnergy) spring = m.solver.elasticEnergy(p);		// PD's strain constraints and bending
	return { kinetic, total: kinetic + gravity + spring };
}

// collide: the collision pass's self-collision and CCD on for this run
function check(name, m, collide = false) {
	ClothMethod.collision.self = ClothMethod.collision.ccd = collide;
	m.init();
	if (m.mouseSpring) m.mouseSpring.maxForce = 500;		// a hard pull
	const p = m.particles, M = m.ellipsoid.inverse, radius = 1 + ClothMethod.scene.margin;
	const e0 = energy(m).total;
	let bound = e0, release = 0, excess = 0, deepest = 0, lowest = 0, nanStep = -1, crossings = 0;
	let steps = 0;
	for (let k = 0; k < MAX_STEPS && nanStep < 0; k++) {
		if (k >= DRAG_START && k < DRAG_END) {
			m.drag = CORNER;
			m.dragTarget = PATH[Math.floor(((k - DRAG_START) * 4) / (DRAG_END - DRAG_START))];
		} else m.drag = -1;
		m.step(STEP);
		for (let i = 0; i < p.n; i++) {
			if (![p.x[i], p.y[i], p.z[i], p.vx[i], p.vy[i], p.vz[i]].every(Number.isFinite)) { nanStep = k; break; }
			const lx = M[0] * p.x[i] + M[4] * p.y[i] + M[8] * p.z[i] + M[12];
			const ly = M[1] * p.x[i] + M[5] * p.y[i] + M[9] * p.z[i] + M[13];
			const lz = M[2] * p.x[i] + M[6] * p.y[i] + M[10] * p.z[i] + M[14];
			deepest = Math.max(deepest, radius - Math.hypot(lx, ly, lz));
			lowest = Math.max(lowest, -p.y[i]);
		}
		crossings = Math.max(crossings, countIntersections(m.cloth, p));		// the no-intersection check (#48)
		const now = energy(m), e = now.total;
		if (k === DRAG_END - 1) bound = release = e;
		else if (k < DRAG_START || k >= DRAG_END) excess = Math.max(excess, e - bound);
		steps = k + 1;
		if (steps >= STEPS && !(ClothMethod.scene.contact === 'slide' && !(now.kinetic < SETTLED * e0))) break;		// 10 s, or settled after them
	}
	const end = energy(m);
	const problems = [];
	if (nanStep >= 0) problems.push(`NaN or infinity at step ${nanStep}`);
	else {
		if (excess > ENERGY_SLACK * e0) problems.push('the energy grew while nothing pulled the cloth');
		// 'stop' can glue the cloth to the ellipsoid (the reason the apps slide), so
		// only the default contact has to settle
		if (ClothMethod.scene.contact === 'slide' && !(end.kinetic < SETTLED * e0)) problems.push('the cloth has not settled');
		if (deepest > MAX_PENETRATION) problems.push('particles went into the ellipsoid');
		if (lowest > 1e-4) problems.push('particles went below the ground');
		if (collide && crossings > 0) problems.push('the cloth passed through itself');
	}
	for (const what of problems) console.log(`FAILED ${name}: ${what}`);
	failures += problems.length;
	const f = (v, w, d) => v.toFixed(d).padStart(w);
	console.log(`${name.padEnd(30)} ${f(e0, 7, 1)} ${f(release, 8, 1)} ${f(end.total, 7, 1)} ${f(end.kinetic, 10, 5)} ${f(excess, 9, 4)} ${f(deepest, 8, 4)} ${String(crossings).padStart(9)}  ${problems.length ? 'FAILED' : 'ok'}${steps > STEPS ? `, settled at ${(steps / 60).toFixed(1)} s` : ''}`);
}

console.log(`${STEPS} steps of 1/60 s per run; energy in J; depth into the ellipsoid in its sphere space`);
console.log(`${'method, contact'.padEnd(30)} ${'start'.padStart(7)} ${'release'.padStart(8)} ${'end'.padStart(7)} ${'kinetic'.padStart(10)} ${'growth'.padStart(9)} ${'depth'.padStart(8)} ${'crossings'.padStart(9)}`);
const defaults = { ...ClothMethod.scene };
for (const [contact, margin] of [['slide', 0.05], ['stop (0.1 demos)', 0]]) {
	Object.assign(ClothMethod.scene, defaults, { contact, margin });
	const label = contact.split(' ')[0];
	const methods = [['explicit Euler', () => new ExplicitEuler()], ['semi-implicit Euler', () => new SemiImplicitEuler()], ['Verlet', () => new Verlet()],
		['implicit Euler', () => new ImplicitEuler()], ['IMEX', () => new Imex()], ['corotated FEM', () => new CorotatedFem()], ['PBD', () => new Pbd()], ['PBD + self-collision', () => new Pbd(), true],
		['XPBD', () => new Xpbd()], ['XPBD + self-collision', () => new Xpbd(), true], ['SBD', () => new Sbd()],
		['VBD', () => new Vbd()], ['VBD (StVK)', () => { const m = new Vbd(); m.material = 'StVK (triangles or tetrahedra)'; return m; }],
		['AVBD (inextensible)', () => new Avbd()], ['PD', () => new Pd()], ['PD (strain)', () => { const m = new Pd(); m.material = 'strain (triangles or tetrahedra)'; return m; }],
		['ESIC', () => new Esic()]];
	if (label === 'slide')
		methods.splice(1, 0,
			['midpoint (RK2)', () => { const m = new ExplicitEuler(); m.integrator = 'midpoint (RK2)'; return m; }],
			['Runge-Kutta (RK4)', () => { const m = new ExplicitEuler(); m.integrator = 'Runge-Kutta (RK4)'; return m; }]);
	if (label === 'slide') methods.push(['meshless cloth', () => new MeshlessCloth()]);		// slow in JavaScript: one contact mode
	if (label === 'slide') methods.push(['GPU PBD (CPU version)', () => new GpuVerletReference()]);
	methods.push(['GPU Mass Spring Verlet (CPU version)', () => new GpuSpringReference()]);
	methods.push(['GPU Implicit Euler (CPU version)', () => new GpuImplicitReference()]);
	for (const [name, make, collide] of methods) check(`${name}, contact ${label}`, make(), !!collide);
}
console.log(failures ? `${failures} check(s) failed` : 'all checks passed');
process.exit(failures ? 1 : 0);
