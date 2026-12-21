// Last modified: 21 December 2026
// methods.js: the simulation methods of the OpenCloth web app, the same as
// in the C++ app (app/ in the repository). Every method implements one
// interface:
//
//   init()                    builds the scene and the solver (also on Reset)
//   step(dt)                  advances the simulation by one fixed step dt (s)
//   render(view)              hands its particles to the view (main.js draws them)
//   drawUI(folder)            adds its parameter controls to a lil-gui folder
//   onMouse(type, origin, dir) picking and dragging along the mouse ray;
//                             type 'press', 'move' or 'release'; true if used
//
// The cloth methods share the scene of the 0.1 demos (ClothMethod): a 4 m
// cloth held at two corners above an ellipsoid and the ground. No rendering
// or user interface library is imported here.
import * as core from './core.js';
import * as collision from './collision.js';

// ---------------------------------------------------------------- the shared scene

// the demos' ellipsoid: a unit sphere moved to (0, 2, 0), turned 45 degrees
// about x and flattened to half its depth; column-major 4x4 and its inverse
function ellipsoidMatrices() {
	const c = Math.cos(Math.PI / 4), s = Math.sin(Math.PI / 4);
	// T = translate(0, 2, 0) * rotateX(45) * scale(1, 1, 0.5)
	const transform = [1, 0, 0, 0, 0, c, s, 0, 0, -s * 0.5, c * 0.5, 0, 0, 2, 0, 1];
	// T^-1 = scale(1, 1, 2) * rotateX(-45) * translate(0, -2, 0)
	const inverse = [1, 0, 0, 0, 0, c, -2 * s, 0, 0, s, 2 * c, 0, 0, -2 * c, 4 * s, 1];
	return { transform, inverse };
}

export class ClothMethod {
	init() {
		const sc = ClothMethod.scene;
		this.cloth = core.makeGrid({ quads: sc.quads, size: sc.size, origin: [-sc.size / 2, sc.size + 1, 0], gsm: sc.gsm });
		core.pin(this.cloth, 0);
		core.pin(this.cloth, sc.quads);
		if (this.softBody()) {
			// the soft body (#56): a beam of 10 x 3 x 3 cubes of 20 cm cut into
			// tetrahedra, from x = -1 to 1 over the ellipsoid, held at its x = -1 end
			const cell = ClothMethod.softBodyCell;
			this.cloth = core.makeTetBlock({ cell: [cell, cell, cell], origin: [-1, 3.2, -0.3], density: sc.density });
			for (let j = 0; j <= 3; j++) for (let k = 0; k <= 3; k++) core.pin(this.cloth, j * 4 + k);
			this.cloth.surfaceEdges = core.uniqueTriangleEdges(this.cloth.triangles);
		}
		this.ellipsoid = ellipsoidMatrices();
		this.drag = -1;			// particle being dragged
		this.dragDepth = 0;		// its distance from the camera along the ray
		this.dragTarget = [0, 0, 0];
		this.gusts = new core.Gusts(1);
		this.air = [0, 0, 0];
		this.initSolver();
	}

	// false for a method that simulates the grid cloth only (the GPU methods)
	canSimulateSoftBody() { return true; }
	// the wind (#59, core.addWindForces), shared by the methods: advanceWind(dt)
	// once a step, windForces(v) where the forces are taken (null when off)
	hasWind() { return true; }		// false: the GPU methods, for now
	windParams() {
		const w = ClothMethod.wind, a = (w.direction * Math.PI) / 180;
		return { ...core.defaultWind(), velocity: [w.speed * Math.sin(a), 0, w.speed * Math.cos(a)], normalDrag: w.normalDrag,
			tangentialDrag: w.tangentialDrag, gustStrength: w.gusts, gustTime: w.gustTime };
	}
	advanceWind(dt) { this.air = ClothMethod.wind.on && this.hasWind() ? this.gusts.advance(this.windParams(), dt) : [0, 0, 0]; }
	windForces(v = null) {
		if (!ClothMethod.wind.on || !this.hasWind()) return null;
		this.windF = core.computeWindForces(this.cloth.triangles, this.particles, v, this.air, this.windParams(), this.windF);
		return this.windF;
	}
	// false for a method that simulates solids only (meshless FEM): it gets the soft body
	canSimulateCloth() { return true; }
	softBody() { return this.canSimulateSoftBody() && (ClothMethod.scene.body === 'soft body (tetrahedra)' || !this.canSimulateCloth()); }
	// the distance between neighbouring particles at rest (m)
	spacing() { const sc = ClothMethod.scene; return this.softBody() ? ClothMethod.softBodyCell : sc.size / sc.quads; }
	// the largest stretch of a structural edge, (length - rest) / rest, for the
	// stretch plots (#60); the soft body's edges are all structural
	largestStretch() {
		const c = this.cloth, p = this.particles;
		let most = 0;
		for (let e = 0; e < c.edgeKind.length; e++) {
			if (c.edgeKind[e] !== 0 || !(c.edgeRest[e] > 0)) continue;
			const a = c.edges[2 * e], b = c.edges[2 * e + 1];
			most = Math.max(most, (Math.hypot(p.x[a] - p.x[b], p.y[a] - p.y[b], p.z[a] - p.z[b]) - c.edgeRest[e]) / c.edgeRest[e]);
		}
		return most;
	}

	get particles() { return this.cloth.particles; }
	numParticles() { return this.cloth.particles.n; }

	// the particle the mouse pulls (a free particle being dragged), or -1
	mouseIndex() { return this.drag !== -1 && this.particles.invMass[this.drag] > 0 ? this.drag : -1; }

	// a pinned particle being dragged follows the mouse directly
	movePinned(i, t) {
		const p = this.particles;
		p.x[i] = t[0]; p.y[i] = t[1]; p.z[i] = t[2];
		p.vx[i] = p.vy[i] = p.vz[i] = 0;
	}

	onMouse(type, origin, dir) {
		if (type === 'press') {
			const hit = core.pickOnRay(this.particles, origin, dir, 0.5 * this.spacing());	// half a grid spacing
			if (!hit) return false;
			this.drag = hit.index;
			this.dragDepth = hit.depth;
			this.dragTarget = origin.map((o, k) => o + hit.depth * dir[k]);
			return true;
		}
		if (this.drag === -1) return false;
		if (type === 'move') {
			// the mouse end moves at the picked particle's distance from the camera
			this.dragTarget = origin.map((o, k) => o + this.dragDepth * dir[k]);
			if (this.particles.invMass[this.drag] === 0) this.movePinned(this.drag, this.dragTarget);
		} else {
			this.drag = -1;
		}
		return true;
	}

	// the ground, and the ellipsoid if the scene has it; onHit(i, nx, ny, nz)
	// for each particle pushed out of the ellipsoid
	collideScene(x, onHit) {
		const n = this.particles.n, sc = ClothMethod.scene;
		core.collideGround(x, n, 0);
		if (sc.ellipsoid) core.collideEllipsoid(this.ellipsoid.transform, this.ellipsoid.inverse, x, n, onHit, 1 + sc.margin);
	}

	// the still shape (#30), as the C++ app: the particles at x pushed out of the
	// table (a triangle mesh; 'start' where they began the step, so a path
	// through it is caught too) or the torus (a distance field), 'margin'
	// metres off it; onHit(i, nx, ny, nz) as for the ellipsoid. The GPU methods
	// (and their CPU versions) collide with the ellipsoid only.
	collideShape(x, onHit, start = null) {
		const sc = ClothMethod.scene;
		if (sc.shape === 'none') return;
		const shapes = sceneShapes(), p = this.particles, keepOff = Math.max(sc.margin, 0.01), out = [];
		if (sc.shape === shapes.names[1]) shapes.table.findContacts(start || x, x, p.n, keepOff, sc.friction, out, p.invMass);
		else shapes.torus.findContacts(x, p.n, keepOff, sc.friction, out, p.invMass);
		for (const c of out) {
			const i = c.i[0];
			x.x[i] = c.target[0]; x.y[i] = c.target[1]; x.z[i] = c.target[2];
			onHit(i, ...c.n);
		}
	}

	// what happens to the velocity of a particle that hit the ellipsoid:
	// 'slide' removes the part into the surface and reduces the rest by the
	// friction; 'stop' sets it to zero, as the 0.1 demos did
	contact(i, nx, ny, nz) {
		const p = this.particles, sc = ClothMethod.scene;
		if (sc.contact === 'stop (0.1 demos)') { p.vx[i] = p.vy[i] = p.vz[i] = 0; return; }
		[p.vx[i], p.vy[i], p.vz[i]] = core.contactVelocity(p.vx[i], p.vy[i], p.vz[i], nx, ny, nz, sc.friction);
	}

	render(view) {
		view.drawCloth(this.cloth, this.ellipsoid.transform, this.drag, this.dragTarget);
		// the air's velocity: an arrow half a metre above the middle of the held edge, 0.25 m per m/s
		if (ClothMethod.wind.on && ClothMethod.wind.arrow && this.hasWind() && view.drawArrow)
			view.drawArrow([0, ClothMethod.scene.size + 1.5, 0], this.air.map((u) => 0.25 * u));
	}
}

// shared by all methods, so they can be compared; changing quads or gsm restarts.
// margin: the cloth keeps this fraction of the radius away from the ellipsoid,
// so its triangles do not cut into it between the particles.
ClothMethod.scene = { quads: 20, size: 4, gsm: 200, ellipsoid: true, contact: 'slide', friction: 0.2, margin: 0.05, shape: 'none',
	body: 'cloth', density: 15 };
// the soft body's cubes (m); its density is in kg/m^3 (expanded polystyrene is about 15 to 30)
ClothMethod.softBodyCell = 0.2;
// the wind: speed (m/s), direction (degrees about y: 0 blows along +z, off the
// held edge, 90 along +x), gusts (m/s rms) lasting gustTime (s), the drag
// coefficients; changing it does not reset the methods
ClothMethod.wind = { on: false, speed: 3, direction: 0, gusts: 1, gustTime: 1, normalDrag: 1, tangentialDrag: 0.02, arrow: true };

// The still shapes (#30), built once, as the C++ app's: a table under the
// cloth's free side, as boxes (a triangle mesh collider), and a torus lying
// there (a signed distance field built from its mesh)
let shapes = null;
export function sceneShapes() {
	if (shapes) return shapes;
	const top = 2.5;
	let table = collision.boxMesh([-1.2, top - 0.08, 0.8], [1.2, top, 3.2]);
	for (const x of [-1.1, 0.98]) for (const z of [0.9, 2.98]) table = collision.appendMesh(table, collision.boxMesh([x, 0, z], [x + 0.12, top - 0.08, z + 0.12]));
	const torus = collision.torusMesh([0, 1.4, 2], 1, 0.35, 64, 32);
	shapes = { names: ['none', 'table (triangle mesh)', 'torus (distance field)'], tableMesh: table, torusMesh: torus,
		table: new collision.MeshCollider(), torus: new collision.SdfCollider() };
	shapes.table.build(table);
	shapes.torus.buildFromMesh(torus, 0.04, 0.2);
	return shapes;
}

// ---------------------------------------------------------------- mass-spring methods

class MassSpringMethod extends ClothMethod {
	constructor(defaults) {
		super();
		this.stiffness = { ksStruct: 500, kdStruct: -1, ksShear: 500, kdShear: -1, ksBend: 600, kdBend: -1, ...defaults.stiffness };
		this.forces = { gravity: [0, -9.81, 0], damping: defaults.damping };
		this.mouseSpring = { ks: 200, kd: -1, maxForce: 100 };
		this.substeps = defaults.substeps;
		this.strainLimit = true;
		this.maxStretch = 1.1;
		this.autoSubsteps = true;
		this.required = 1;
	}
	initSolver() {
		this.springs = core.makeSprings(this.cloth, this.stiffness);
		this.f = core.makeVecArray(this.particles.n);
		this.springsChanged();
	}
	// the springs changed: the substeps they need, for a method with a stable
	// step (stableStep(rates), the largest stable step for the springs' rates).
	// The spring damping kd is per spring, so per kg it grows as the particles
	// get lighter (as quads^2), and the stiffest modes need ever smaller steps.
	springsChanged() {
		if (!this.stableStep) return;
		this.rates = core.maxSpringRates(this.particles, this.springs);
		this.required = Math.max(1, Math.ceil(1 / 60 / (0.95 * this.stableStep(this.rates))));
		this.updateNote?.();
	}
	effectiveSubsteps() { return this.autoSubsteps ? Math.max(this.substeps, this.required) : this.substeps; }
	// the substeps slider, "auto substeps" (raises them to the stable step, 5 %
	// margin) and a note on the substeps the cloth needs
	substepsUI(folder) {
		folder.add(this, 'substeps', 1, 200, 1).onChange(() => this.updateNote());
		folder.add(this, 'autoSubsteps').name('auto substeps').onChange(() => this.updateNote());
		const note = document.createElement('div');
		note.className = 'note';
		folder.$children.appendChild(note);
		this.updateNote = () => {
			if (this.effectiveSubsteps() > this.substeps) { note.style.color = '#ffcc4d'; note.textContent = `${this.effectiveSubsteps()} substeps (stable from ${this.required})`; }
			else if (this.substeps < this.required) { note.style.color = '#ff664d'; note.textContent = `unstable below ${this.required} substeps`; }
			else { note.style.color = ''; note.textContent = `stable from ${this.required} substeps`; }
		};
		this.updateNote();
	}
	mouse() { return { index: this.mouseIndex(), target: this.dragTarget, ...this.mouseSpring }; }

	// the sliders the mass-spring methods share
	springUI(folder) {
		const rebuild = () => { this.springs = core.makeSprings(this.cloth, this.stiffness); this.springsChanged(); };
		const k = this.stiffness;
		const f = folder.addFolder('Springs: ks (N/m), kd (N s/m)');
		f.add(k, 'ksStruct', 10, 5000, 1).name('ks structural').onChange(rebuild);
		f.add(k, 'ksShear', 10, 5000, 1).name('ks shear').onChange(rebuild);
		f.add(k, 'ksBend', 10, 5000, 1).name('ks bend').onChange(rebuild);
		f.add(k, 'kdStruct', -5, 0, 0.01).name('kd structural').onChange(rebuild);
		f.add(k, 'kdShear', -5, 0, 0.01).name('kd shear').onChange(rebuild);
		f.add(k, 'kdBend', -5, 0, 0.01).name('kd bend').onChange(rebuild);
		folder.add(this.forces, 'damping', -5, 0, 0.001).name('air drag (1/s)');
		folder.add(this.forces.gravity, '1', -20, 0, 0.01).name('gravity (m/s²)');
		folder.add(this, 'strainLimit').name('strain limiting (Provot)');
		folder.add(this, 'maxStretch', 1, 1.5, 0.01).name('max stretch');
		folder.add(this.mouseSpring, 'ks', 10, 2000, 1).name('mouse ks (N/m)');
		folder.add(this.mouseSpring, 'maxForce', 1, 500, 1).name('mouse max force (N)');
	}
}

// explicit Euler, midpoint or RK4 in small substeps (OpenCloth_ExplicitEuler).
// How small: the springs' damping kd is per spring, so per kg it grows as the
// particles get lighter (as quads^2), and a strongly damped mode lambda needs
// h |lambda| <= 2; with 48 substeps the cloth of 37 quads blows up. "auto
// substeps" (on by default) raises the substeps to the stable step of
// core.explicitStableStep, with a 5 % margin; the Stability tab of its plots
// shows the cloth's stiffest mode against the method's region of stability.
export class ExplicitEuler extends MassSpringMethod {
	constructor() {
		super({ substeps: 48, damping: -1.25 });
		this.integrator = 'explicit Euler';
		this.stability = { plots: false };
	}
	stableStep(r) { return core.explicitStableStep(r); }
	// h w of the circle test for the cloth: a structural spring between two
	// particles of mass m, w = sqrt(2 ks / m), over one substep
	clothHw() {
		const p = this.particles, m = p.mass[Math.floor(p.n / 2)];
		return (1 / 60 / this.effectiveSubsteps()) * Math.sqrt((2 * this.stiffness.ksStruct) / m);
	}
	// the cloth's stiffest mode times one substep, for the region plot
	stabilityModes() {
		const h = 1 / 60 / this.effectiveSubsteps();
		return core.stiffestMode(this.rates).map(([re, im]) => [h * re, h * im]);
	}
	stabilityText() {
		return `The springs' rates: damping ${this.rates.damping.toFixed(0)} 1/s, stiffness ω = ${Math.sqrt(this.rates.stiffness).toFixed(0)} rad/s; ` +
			`h = 1/60 s / ${this.effectiveSubsteps()} substeps. Explicit Euler is stable from ${this.required} substeps (5 % margin): the white squares inside the red disk.`;
	}
	get name() { return 'Explicit Euler'; }
	get description() { return 'Mass-spring cloth, explicit (forward) Euler, midpoint or RK4, in small substeps.'; }

	step(dt) {
		const substeps = this.effectiveSubsteps();
		const p = this.particles, mouse = this.mouse(), h = dt / substeps;
		const v = core.velocitiesOf(p);
		this.advanceWind(dt);
		const forces = () => { this.forces.external = this.windForces(); core.computeForces(p, v, this.springs, this.forces, mouse, this.f); };
		for (let s = 0; s < substeps; s++) {
			forces();
			if (this.integrator === 'midpoint (RK2)') core.integrateMidpoint(p, this.f, h, forces);
			else if (this.integrator === 'Runge-Kutta (RK4)') core.integrateRK4(p, this.f, h, forces);
			else core.integrateExplicitEuler(p, this.f, h);
			this.collideScene({ x: p.x, y: p.y, z: p.z }, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
			this.collideShape({ x: p.x, y: p.y, z: p.z }, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
			if (this.strainLimit) core.limitStrain(p, this.springs, h, this.maxStretch);
		}
	}
	drawUI(folder) {
		folder.add(this, 'integrator', ['explicit Euler', 'midpoint (RK2)', 'Runge-Kutta (RK4)']);
		this.substepsUI(folder);
		this.springUI(folder);
		folder.add(this.stability, 'plots').name('plots: stability');
	}
}

// semi-implicit (symplectic) Euler (OpenCloth_SemiImplicit): the new velocity
// moves the particles. That keeps an undamped spring from growing up to
// h w = 2, so it needs about half the substeps of explicit Euler, and it takes
// the same steps as Verlet.
export class SemiImplicitEuler extends ExplicitEuler {
	constructor() {
		super();
		this.substeps = 24;
		Object.assign(this.stiffness, { kdStruct: -0.25, kdShear: -0.25, kdBend: -0.25 });
		this.circleShown = [true, false, false, false, true];	// explicit Euler next to it, for comparison
	}
	stableStep(r) { return core.semiImplicitStableStep(r); }
	stabilityText() {
		return `The springs' rates: damping ${this.rates.damping.toFixed(0)} 1/s, stiffness ω = ${Math.sqrt(this.rates.stiffness).toFixed(0)} rad/s; ` +
			`h = 1/60 s / ${this.effectiveSubsteps()} substeps. Semi-implicit Euler is stable from ${this.required} substeps (5 % margin): ` +
			`the white squares inside the purple region. Explicit Euler would need ${Math.max(1, Math.ceil(1 / 60 / (0.95 * core.explicitStableStep(this.rates))))}.`;
	}
	get name() { return 'Semi-implicit Euler'; }
	get description() { return 'Mass-spring cloth, semi-implicit (symplectic) Euler: the new velocity moves the particles.'; }
	step(dt) {
		const substeps = this.effectiveSubsteps();
		const p = this.particles, mouse = this.mouse(), h = dt / substeps;
		const v = core.velocitiesOf(p);
		this.advanceWind(dt);
		for (let s = 0; s < substeps; s++) {
			this.forces.external = this.windForces();
			core.computeForces(p, v, this.springs, this.forces, mouse, this.f);
			core.integrateSemiImplicitEuler(p, this.f, h);
			this.collideScene({ x: p.x, y: p.y, z: p.z }, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
			this.collideShape({ x: p.x, y: p.y, z: p.z }, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
			if (this.strainLimit) core.limitStrain(p, this.springs, h, this.maxStretch);
		}
	}
	drawUI(folder) {
		this.substepsUI(folder);
		this.springUI(folder);
		folder.add(this.stability, 'plots').name('plots: stability');
	}
}

// position Verlet, the velocity in x - x_last (OpenCloth_Verlet)
export class Verlet extends MassSpringMethod {
	constructor() { super({ substeps: 24, damping: -1.25, stiffness: { kdStruct: -0.25, kdShear: -0.25, kdBend: -0.25 } }); }
	get name() { return 'Verlet'; }
	get description() { return 'Mass-spring cloth, position Verlet: the velocity is in x - x_last.'; }
	// with 24 substeps a cloth of more than about 40 quads per side is unstable
	// (at 58 it needs 47); strain limiting keeps it together, but it never settles
	stableStep(r) { return core.verletStableStep(r); }

	initSolver() {
		super.initSolver();
		const p = this.particles;
		this.xLast = { x: p.x.slice(), y: p.y.slice(), z: p.z.slice() };	// at rest
		this.v = core.makeVecArray(p.n);
	}
	movePinned(i, t) {
		super.movePinned(i, t);
		this.xLast.x[i] = t[0]; this.xLast.y[i] = t[1]; this.xLast.z[i] = t[2];
	}
	step(dt) {
		const substeps = this.effectiveSubsteps();
		const p = this.particles, mouse = this.mouse(), h = dt / substeps, xl = this.xLast;
		this.advanceWind(dt);
		for (let s = 0; s < substeps; s++) {
			core.verletVelocities(p, xl, h, this.v);
			this.forces.external = this.windForces(this.v);
			core.computeForces(p, this.v, this.springs, this.forces, mouse, this.f);
			core.integrateVerlet(p, xl, this.f, h);
			// Verlet keeps the velocity as x - x_last: the contact acts on that
			const hit = (i, nx, ny, nz) => {
				if (ClothMethod.scene.contact === 'stop (0.1 demos)') { xl.x[i] = p.x[i]; xl.y[i] = p.y[i]; xl.z[i] = p.z[i]; return; }
				const v = core.contactVelocity(p.x[i] - xl.x[i], p.y[i] - xl.y[i], p.z[i] - xl.z[i], nx, ny, nz, ClothMethod.scene.friction);
				xl.x[i] = p.x[i] - v[0]; xl.y[i] = p.y[i] - v[1]; xl.z[i] = p.z[i] - v[2];
			};
			this.collideScene({ x: p.x, y: p.y, z: p.z }, hit);
			this.collideShape({ x: p.x, y: p.y, z: p.z }, hit);
			if (this.strainLimit) core.limitStrain(p, this.springs, h, this.maxStretch, false);
		}
	}
	drawUI(folder) {
		this.substepsUI(folder);
		this.springUI(folder);
	}
}

// the size of a 3x3 block (its Frobenius norm): block s of k, 9 values each
function blockNorm(k, s) {
	let t = 0;
	for (let i = 9 * s; i < 9 * s + 9; i++) t += k[i] * k[i];
	return Math.sqrt(t);
}

// backward Euler with conjugate gradients (OpenCloth_ImplicitEuler). It can
// also show the force derivatives its matrix is built from, df/dx and df/dv:
// the springs coloured by the size of their 3x3 blocks, and both 3n x 3n
// matrices as heatmaps (main.js draws them, with the circle test of the
// method's stability).
export class ImplicitEuler extends MassSpringMethod {
	constructor() {
		// 2 substeps, not one step a frame as in the 0.1 demo: see test_stability
		super({ substeps: 2, damping: 0, stiffness: { kdStruct: -2, kdShear: -2, kdBend: -2 } });
		this.solver = new core.ImplicitEuler();
		this.derivatives = { colorBy: 'off', springs: 'structural + shear', autoRange: true, min: 0, max: 1000, plots: false };
	}
	initSolver() {
		super.initSolver();
		// a new solver: no derivatives until the first step; the settings stay
		const { tolerance, maxIterations } = this.solver;
		this.solver = new core.ImplicitEuler();
		Object.assign(this.solver, { tolerance, maxIterations });
	}

	// the solver has derivatives (kx = df/dx, kv = df/dv, one 3x3 block per
	// spring, see core.js) for the current springs
	derivativesReady() { return !!this.solver.kx && this.solver.kx.length === 9 * this.springs.count; }

	// the springs to colour: their particles a and b, the sizes of their blocks,
	// and the range the colours span; null when off
	springColors() {
		const d = this.derivatives;
		if (d.colorBy === 'off' || !this.derivativesReady()) return null;
		const k = d.colorBy === 'df/dx (N/m)' ? this.solver.kx : this.solver.kv;
		const sp = this.springs, edges = this.cloth.edgeKind.length, shown = [];
		for (let s = 0; s < sp.count; s++)
			if (d.springs === 'all' || (d.springs === 'structural + shear') === (s < edges)) shown.push(s);
		if (!shown.length) return null;
		const values = Float32Array.from(shown, (s) => blockNorm(k, s));
		// the auto range spans the 5th to the 95th percentile, so that a few
		// springs pulled hard (at a pinned corner, by the mouse) do not squeeze
		// the colours of all the others together; they get the end colours
		const sorted = Float32Array.from(values).sort();
		let lo = sorted[Math.floor((sorted.length * 5) / 100)], hi = sorted[Math.floor((sorted.length * 95) / 100)];
		if (!d.autoRange) { lo = d.min; hi = d.max; }
		return { a: shown.map((s) => sp.a[s]), b: shown.map((s) => sp.b[s]), values, lo, hi,
			unit: d.colorBy === 'df/dx (N/m)' ? 'N/m' : 'N s/m' };
	}

	// df/dx ('x') or df/dv ('v') as one cell per particle pair holding the size
	// of its 3x3 block: an off-diagonal block is minus its spring's block, a
	// diagonal block the sum of the particle's springs' blocks (the mouse spring
	// is left out). Above 512 particles a cell holds a bin of particles (the
	// largest block in it). null before the first step.
	heatmap(which) {
		if (!this.derivativesReady()) return null;
		const k = which === 'x' ? this.solver.kx : this.solver.kv, sp = this.springs;
		const n = this.particles.n, bin = Math.floor((n + 511) / 512), m = Math.ceil(n / bin);
		const cells = new Float32Array(m * m), diagonal = new Float64Array(9 * n);
		const put = (i, j, v) => { const c = Math.floor(i / bin) * m + Math.floor(j / bin); if (v > cells[c]) cells[c] = v; };
		for (let s = 0; s < sp.count; s++) {
			const a = sp.a[s], b = sp.b[s], v = blockNorm(k, s);
			put(a, b, v); put(b, a, v);
			for (let i = 0; i < 9; i++) { diagonal[9 * a + i] += k[9 * s + i]; diagonal[9 * b + i] += k[9 * s + i]; }
		}
		for (let i = 0; i < n; i++) put(i, i, blockNorm(diagonal, i));
		let max = 0;
		for (const v of cells) max = Math.max(max, v);
		return { n, bin, m, cells, max };
	}

	// the springs' rates, for the cloth's stiffest mode in the Stability tab
	springsChanged() { this.rates = core.maxSpringRates(this.particles, this.springs); }
	stabilityModes() {
		const h = 1 / 60 / this.substeps;
		return core.stiffestMode(this.rates).map(([re, im]) => [h * re, h * im]);
	}
	stabilityText() {
		return `The springs' rates: damping ${this.rates.damping.toFixed(0)} 1/s, stiffness ω = ${Math.sqrt(this.rates.stiffness).toFixed(0)} rad/s; ` +
			`h = 1/60 s / ${this.substeps} substeps. Implicit Euler is stable anywhere in the left half-plane.`;
	}

	// h w of the cloth for the circle test: a structural spring between two
	// particles of mass m oscillates at w = sqrt(2 ks / m); h is one substep
	clothHw() {
		const p = this.particles, m = p.mass[Math.floor(p.n / 2)];	// a particle inside the cloth
		return (1 / 60 / this.substeps) * Math.sqrt((2 * this.stiffness.ksStruct) / m);
	}

	render(view) {
		super.render(view);
		view.drawSpringColors(this.springColors());
	}
	get name() { return 'Implicit Euler'; }
	get description() { return 'Mass-spring cloth, backward Euler (Baraff & Witkin), conjugate gradients; stable at large steps.'; }

	step(dt) {
		const p = this.particles, mouse = this.mouse(), h = dt / this.substeps;
		const v = core.velocitiesOf(p);
		this.advanceWind(dt);
		for (let s = 0; s < this.substeps; s++) {
			this.forces.external = this.windForces();
			core.computeForces(p, v, this.springs, this.forces, mouse, this.f);
			this.solver.step(p, this.springs, this.f, mouse, h);
			this.collideScene({ x: p.x, y: p.y, z: p.z }, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
			this.collideShape({ x: p.x, y: p.y, z: p.z }, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
			if (this.strainLimit) core.limitStrain(p, this.springs, h, this.maxStretch);
		}
	}
	drawUI(folder) {
		folder.add(this, 'substeps', 1, 20, 1);
		folder.add(this.solver, 'maxIterations', 1, 200, 1).name('CG iterations (max)');
		folder.add(this.solver, 'tolerance', 0.00001, 0.1, 0.00001).name('CG tolerance');
		this.springUI(folder);

		const d = this.derivatives, f = folder.addFolder('Derivatives');
		f.add(d, 'colorBy', ['off', 'df/dx (N/m)', 'df/dv (N s/m)']).name('color springs by');
		f.add(d, 'springs', ['structural + shear', 'bending', 'all']);
		f.add(d, 'autoRange').name('auto range (5 to 95 %)');
		f.add(d, 'min', 0, 10000, 1).name('range min');
		f.add(d, 'max', 0, 10000, 1).name('range max');
		// main.js draws the colour scale into this canvas
		this.scaleCanvas = document.createElement('canvas');
		this.scaleCanvas.className = 'color-scale';
		f.$children.appendChild(this.scaleCanvas);
		const note = document.createElement('div');
		note.className = 'note';
		note.innerHTML = 'Size (Frobenius norm) of each spring\'s 3x3 block.<br>' +
			'df/dx = −ks (n nᵀ + (1 − L/l)(I − n nᵀ)): grows as a spring stretches (along it only when compressed).<br>' +
			'df/dv = kd n nᵀ: the same size |kd| for every spring; only its direction n turns.';
		f.$children.appendChild(note);
		f.add(d, 'plots').name('plots: df/dx, df/dv and stability');
	}
}

// implicit-explicit integration (OpenCloth_IMEX, Desbrun et al. 1999): the
// forces filtered through one constant matrix, factored once (core.Imex)
export class Imex extends MassSpringMethod {
	constructor() {
		super({ substeps: 8, damping: -1.25, stiffness: { kdStruct: -2, kdShear: -2, kdBend: -2 } });
		this.solver = new core.Imex();
	}
	get name() { return 'IMEX'; }
	get description() { return 'Mass-spring cloth, implicit-explicit (Desbrun et al. 1999): the forces filtered through one constant matrix, factored once, then the spurious rotation removed.'; }
	// the springs changed: the filter A = M + h^2 L depends on their ks
	springsChanged() { this.solver.init(this.particles, this.springs, 1 / 60 / this.substeps); }
	step(dt) {
		const p = this.particles, mouse = this.mouse(), h = dt / this.substeps;
		const v = core.velocitiesOf(p);
		this.advanceWind(dt);
		for (let s = 0; s < this.substeps; s++) {
			this.forces.external = this.windForces();
			core.computeForces(p, v, this.springs, this.forces, mouse, this.f);
			this.solver.step(p, this.f, h);		// builds the filter again when h changed
			this.collideScene({ x: p.x, y: p.y, z: p.z }, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
			this.collideShape({ x: p.x, y: p.y, z: p.z }, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
			if (this.strainLimit) core.limitStrain(p, this.springs, h, this.maxStretch);
		}
		if (this.updateInfo) this.updateInfo();
	}
	drawUI(folder) {
		folder.add(this, 'substeps', 1, 200, 1);
		folder.add(this.solver, 'correctRotation').name('angular momentum correction');
		const info = document.createElement('div');
		info.className = 'note';
		folder.$children.appendChild(info);
		this.updateInfo = () => {
			const f = this.solver.filter;
			info.textContent = f ? `filter: ${f.n} × ${f.n}, bandwidth ${f.bw}, factored once for h = 1/${Math.round(1 / this.solver.h)} s; ` +
				`rotation removed, last substep: ${this.solver.lastCorrection.toPrecision(2)} rad/s` : '';
		};
		this.updateInfo();
		this.springUI(folder);
	}
}

// corotated linear finite elements (#57, core.CorotatedFem): the soft body's
// tetrahedra (the 0.1 demo OpenCloth_CoRotated_Linear_FEM) or the cloth's
// triangles as membranes (Etzmuss et al. 2003) with bending springs; one
// implicit step a frame
export class CorotatedFem extends ClothMethod {
	constructor() {
		super();
		// the cloth takes 4 substeps: with one it lands deep in the ellipsoid and the
		// contact's push puts energy in (no strain limiting takes it up)
		this.body = { young: 3e4, poisson: 0.33, massDamping: 1, stiffnessDamping: 0, substeps: 1 };
		this.clothMaterial = { young: 1000, poisson: 0.3, massDamping: 0.5, stiffnessDamping: 0, substeps: 4 };
		this.bend = { ks: 600, kd: -2 };
		this.solver = new core.CorotatedFem();
		this.gravity = -9.81;
		this.mouseSpring = { ks: 200, kd: -1, maxForce: 100 };
		// the elements' debug view
		this.elementsView = { colorBy: 'off', shrink: 0, frames: false, autoRange: true, from: 0, to: 1 };
	}
	get name() { return 'Corotated FEM'; }
	get description() { return 'Corotated linear finite elements: tetrahedra for the soft body (as the 0.1 demo), triangles for the cloth (Etzmuss et al. 2003); implicit Euler with conjugate gradients.'; }
	material() { return this.softBody() ? this.body : this.clothMaterial; }
	initSolver() {
		const m = this.material();
		if (this.softBody()) this.solver.initTets(this.cloth, m.young, m.poisson);
		else this.solver.initTriangles(this.cloth, m.young, m.poisson, this.bend.ks, this.bend.kd);
		// the tetrahedron each surface triangle belongs to, to colour the surface
		this.surfaceOwner = null;
		if (this.softBody()) {
			const owner = new Map(), key = (a, b, c) => [a, b, c].sort((x, y) => x - y).join(','), t4 = this.cloth.tets;
			for (let t = 0; t < t4.length / 4; t++)
				for (let skip = 0; skip < 4; skip++) owner.set(key(...[0, 1, 2, 3].filter((c) => c !== skip).map((c) => t4[4 * t + c])), t);
			const tri = this.cloth.triangles;
			this.surfaceOwner = Int32Array.from({ length: tri.length / 3 }, (_, t) => owner.get(key(tri[3 * t], tri[3 * t + 1], tri[3 * t + 2])));
		}
	}
	// the debug view: each element coloured by a quantity, shrunk towards its
	// centre, with its rotation frame (as the C++ app)
	render(view) {
		super.render(view);
		const ev = this.elementsView;
		if (ev.colorBy === 'off' && ev.shrink <= 0 && !ev.frames) return;
		const p = this.particles, states = this.solver.elementStates(p), at = (i) => [p.x[i], p.y[i], p.z[i]];
		const value = (st) => ({ strain: st.strain, 'stress (von Mises)': st.stress, 'volume change': st.volumeRatio,
			'plastic strain': st.plastic, rotation: (st.angle * 180) / Math.PI })[ev.colorBy];
		const values = states.map((st) => (ev.colorBy === 'off' ? 0 : value(st)));
		if (ev.colorBy !== 'off' && ev.autoRange && values.length) {
			const sorted = Float32Array.from(values).sort();
			ev.from = sorted[Math.floor((sorted.length * 2) / 100)];
			ev.to = sorted[Math.min(sorted.length - 1, Math.floor((sorted.length * 98) / 100))];
			if (ev.to <= ev.from) ev.to = ev.from + 1e-6;
		}
		const vOf = (k) => (ev.colorBy === 'off' ? null : states[k].corners === 4 && states[k].volumeRatio <= 0 ? Infinity : values[k]);
		const tri = [], vals = [], edges = [];
		const triangle = (a, b, c, v) => { tri.push(...a, ...b, ...c); vals.push(v, v, v); };
		const edge = (a, b) => edges.push(...a, ...b);
		const keep = 1 - ev.shrink;
		if (ev.shrink <= 0 && this.surfaceOwner) {
			const t3 = this.cloth.triangles;
			for (let t = 0; t < t3.length / 3; t++) {
				const [a, b, c] = [at(t3[3 * t]), at(t3[3 * t + 1]), at(t3[3 * t + 2])];
				triangle(a, b, c, vOf(this.surfaceOwner[t]));
				edge(a, b); edge(b, c); edge(c, a);
			}
		} else {
			states.forEach((st, k) => {
				const x = st.v.map(at), centre = [0, 1, 2].map((d) => x.reduce((s, q) => s + q[d], 0) / st.corners);
				const y = x.map((q) => q.map((c, d) => centre[d] + keep * (c - centre[d]))), v = vOf(k);
				if (st.corners === 4) {
					triangle(y[0], y[2], y[1], v); triangle(y[0], y[1], y[3], v); triangle(y[0], y[3], y[2], v); triangle(y[1], y[2], y[3], v);
					for (let a = 0; a < 4; a++) for (let b = a + 1; b < 4; b++) edge(y[a], y[b]);
				} else {
					triangle(y[0], y[1], y[2], v);
					edge(y[0], y[1]); edge(y[1], y[2]); edge(y[2], y[0]);
				}
			});
		}
		let frames = null;
		if (ev.frames) {
			const points = [], colors = [], len = 0.3 * this.spacing();
			for (const st of states) {
				const x = st.v.map(at), c = [0, 1, 2].map((d) => x.reduce((s, q) => s + q[d], 0) / st.corners), r = st.rotation;
				const axes = [[r[0], r[3], r[6]], [r[1], r[4], r[7]]];
				axes.push(st.corners === 4 ? [r[2], r[5], r[8]] : [axes[0][1] * axes[1][2] - axes[0][2] * axes[1][1], axes[0][2] * axes[1][0] - axes[0][0] * axes[1][2], axes[0][0] * axes[1][1] - axes[0][1] * axes[1][0]]);
				axes.forEach((a, k) => {
					points.push(...c, c[0] + len * a[0], c[1] + len * a[1], c[2] + len * a[2]);
					const rgb = [k === 0 ? 1 : 0.2, k === 1 ? 1 : 0.2, k === 2 ? 1 : 0.2];
					colors.push(...rgb, ...rgb);
				});
			}
			frames = { points: Float32Array.from(points), colors: Float32Array.from(colors) };
		}
		view.drawElements({ triangles: Float32Array.from(tri), values: ev.colorBy === 'off' ? null : vals, lo: ev.from, hi: ev.to,
			edges: Float32Array.from(edges), frames });
		if (this.updateLegend) this.updateLegend();
	}
	step(dt) {
		const p = this.particles, m = this.material(), h = dt / m.substeps, sv = this.solver;
		sv.massDamping = m.massDamping; sv.stiffnessDamping = m.stiffnessDamping;
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, ...this.mouseSpring };
		this.advanceWind(dt);
		for (let s = 0; s < m.substeps; s++) {
			sv.step(p, [0, this.gravity, 0], mouse, h, this.windForces());
			this.collideScene({ x: p.x, y: p.y, z: p.z }, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
			this.collideShape({ x: p.x, y: p.y, z: p.z }, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
		}
		if (this.updateInfo) this.updateInfo();
	}
	// the elements' debug view, under Display (main.js)
	get displayTitle() { return 'Elements (corotated FEM)'; }
	drawDisplayUI(folder) {
		const ev = this.elementsView, f = folder;
		f.add(ev, 'colorBy', ['off', 'strain', 'stress (von Mises)', 'volume change', 'plastic strain', 'rotation']).name('colour by');
		f.add(ev, 'shrink', 0, 0.9, 0.01).name('shrink');
		f.add(ev, 'frames').name('rotation frames');
		f.add(ev, 'autoRange').name('auto range (2nd to 98th percentile)');
		const fromControl = f.add(ev, 'from').name('from'), toControl = f.add(ev, 'to').name('to');
		const legend = document.createElement('div');
		legend.className = 'note';
		f.$children.appendChild(legend);
		this.updateLegend = () => {
			const units = { 'stress (von Mises)': this.softBody() ? ' Pa' : ' N/m', 'volume change': ' V/V0', rotation: '°' };
			legend.textContent = ev.colorBy === 'off' ? 'Shrink shows the tetrahedra inside the beam; the frames are each element\'s rotation (x red, y green, z blue).'
				: `Viridis (dark blue to yellow) from ${Number(ev.from.toPrecision(4))} to ${Number(ev.to.toPrecision(4))}${units[ev.colorBy] || ''}` +
				(ev.colorBy === 'volume change' && this.softBody() ? '; magenta: inside out.' : '.');
			if (ev.autoRange) { fromControl.updateDisplay(); toControl.updateDisplay(); }
		};
		this.updateLegend();
	}
	drawUI(folder) {
		const m = this.material(), rebuild = () => this.initSolver();
		folder.add(m, 'substeps', 1, 20, 1);
		if (this.softBody()) folder.add(m, 'young', 1e3, 1e7).name("Young's modulus (Pa)").onFinishChange(rebuild);
		else folder.add(m, 'young', 10, 1e5).name("Young's modulus × thickness (N/m)").onFinishChange(rebuild);
		folder.add(m, 'poisson', 0, 0.49, 0.01).name("Poisson's ratio").onFinishChange(rebuild);
		if (!this.softBody()) {
			folder.add(this.bend, 'ks', 0, 5000, 1).name('ks bend (N/m)').onFinishChange(rebuild);
			folder.add(this.bend, 'kd', -5, 0, 0.01).name('kd bend (N s/m)').onFinishChange(rebuild);
		}
		folder.add(m, 'massDamping', 0, 10, 0.01).name('mass damping (1/s)');
		folder.add(m, 'stiffnessDamping', 0, 0.1, 0.0001).name('stiffness damping (s)');
		folder.add(this.solver, 'stiffnessWarping').name('stiffness warping');
		if (this.softBody()) {
			folder.add(this.solver, 'plasticity');
			folder.add(this.solver, 'yieldStrain', 0.001, 0.2, 0.001).name('yield (strain)');
			folder.add(this.solver, 'creep', 0, 5, 0.01).name('creep (1/s)');
			folder.add(this.solver, 'maxPlastic', 0, 1, 0.01).name('max plastic strain');
		}
		folder.add(this.solver, 'maxIterations', 1, 500, 1).name('CG iterations (max)');
		folder.add(this.solver, 'tolerance', 1e-6, 0.1).name('CG tolerance');
		folder.add(this, 'gravity', -20, 0, 0.01).name('gravity (m/s²)');
		const info = document.createElement('div');
		info.className = 'note';
		folder.$children.appendChild(info);
		this.updateInfo = () => { info.textContent = `${this.solver.elements.length} elements; ${this.solver.iterations} CG iterations last step. Stiffness warping off: plain linear elasticity, which treats a rotation as a deformation.`; };
		this.updateInfo();

	}
}

// ---------------------------------------------------------------- meshless finite elements

// core.MeshlessFem (#58), after Mueller et al. 2004, as the C++ app's: the
// soft body's particles as phyxels, ten neighbours each, 16 leapfrog steps a
// frame. Solids only: with the cloth scene it shows the soft body.
export class MeshlessFem extends ClothMethod {
	constructor() {
		super();
		this.solver = new core.MeshlessFem();
		this.material = { substeps: 16, young: 3e4, poisson: 0.33, volumeStiffness: 100, massDamping: 1, neighbours: 10 };
		this.gravity = -9.81;
		this.mouseSpring = { ks: 200, kd: -1, maxForce: 100 };
		this.phyxelView = { colorBy: 'off', links: false, frames: false, autoRange: true, from: 0, to: 1 };
		this.autoSubsteps = true;
		this.ratedFor = null;		// the material the substeps it needs were found for
		this.requiredSubsteps = 1;
	}
	get name() { return 'Meshless FEM'; }
	get description() { return 'Meshless finite elements (Mueller et al. 2004, as the 0.1 demo): the soft body\'s particles as phyxels, each deformation fitted to its nearest neighbours; leapfrog steps. Solids only.'; }
	canSimulateCloth() { return false; }
	settings() {
		const m = this.material, sv = this.solver;
		sv.young = m.young; sv.poisson = m.poisson; sv.volumeStiffness = m.volumeStiffness; sv.damping = 0; sv.massDamping = m.massDamping;
	}
	initSolver() {
		this.settings();
		const p = this.particles;
		let total = 0;
		for (let i = 0; i < p.n; i++) total += p.mass[i];
		this.solver.init(p, ClothMethod.scene.density, this.material.neighbours, total);
		this.ratedFor = null;		// a new body: its rates again
	}
	// the substeps the material needs, found again when it changes: h within
	// two thirds of the stable step (the mass-spring methods keep 5 % inside
	// theirs). The stable step is the free body's; the contacts push phyxels
	// within a step, and a stiff beam whipping into the ellipsoid blew up with
	// 5 %, not with 33 %
	required() {
		const m = this.material, key = [m.young, m.poisson, m.volumeStiffness, m.massDamping].join();
		if (this.ratedFor !== key) {
			this.settings();
			this.requiredSubsteps = Math.max(1, Math.ceil((1.5 / 60) / core.semiImplicitStableStep(this.solver.rates(this.particles))));
			this.ratedFor = key;
		}
		return this.requiredSubsteps;
	}
	effectiveSubsteps() { return this.autoSubsteps ? Math.max(this.material.substeps, this.required()) : this.material.substeps; }
	step(dt) {
		const p = this.particles, substeps = this.effectiveSubsteps(), h = dt / substeps;
		this.settings();
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, ...this.mouseSpring };
		this.advanceWind(dt);
		for (let s = 0; s < substeps; s++) {
			this.solver.step(p, [0, this.gravity, 0], mouse, h, this.windForces());
			this.collideScene({ x: p.x, y: p.y, z: p.z }, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
			this.collideShape({ x: p.x, y: p.y, z: p.z }, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
		}
	}
	// the debug view: the surface coloured by each phyxel's value, the links to
	// its neighbours, its rotation frame (as the C++ app)
	render(view) {
		super.render(view);
		const pv = this.phyxelView;
		if (pv.colorBy === 'off' && !pv.links && !pv.frames) return;
		const p = this.particles, states = this.solver.phyxelStates(p), at = (i) => [p.x[i], p.y[i], p.z[i]];
		const value = (st) => ({ strain: st.strain, 'stress (von Mises)': st.stress, 'volume change': st.volumeRatio, rotation: (st.angle * 180) / Math.PI })[pv.colorBy];
		const values = states.map((st) => (pv.colorBy === 'off' ? 0 : value(st)));
		if (pv.colorBy !== 'off' && pv.autoRange && values.length) {
			const sorted = Float32Array.from(values).sort();
			pv.from = sorted[Math.floor((sorted.length * 2) / 100)];
			pv.to = sorted[Math.min(sorted.length - 1, Math.floor((sorted.length * 98) / 100))];
			if (pv.to <= pv.from) pv.to = pv.from + 1e-6;
		}
		const vOf = (i) => (pv.colorBy === 'off' ? null : states[i].volumeRatio <= 0 ? Infinity : values[i]);
		const tri = [], vals = [], edges = [], t3 = this.cloth.triangles;
		for (let t = 0; t < t3.length / 3; t++) {
			const v = [t3[3 * t], t3[3 * t + 1], t3[3 * t + 2]];
			v.forEach((i) => { tri.push(...at(i)); vals.push(vOf(i)); });
			if (!pv.links) for (let k = 0; k < 3; k++) edges.push(...at(v[k]), ...at(v[(k + 1) % 3]));
		}
		if (pv.links) this.solver.neighbours.forEach((list, i) => list.forEach((j) => edges.push(...at(i), ...at(j))));
		let frames = null;
		if (pv.frames) {
			const points = [], colors = [], len = 0.3 * this.spacing();
			states.forEach((st, i) => {
				const c = at(i), r = st.rotation;
				for (let a = 0; a < 3; a++) {
					points.push(...c, c[0] + len * r[a], c[1] + len * r[3 + a], c[2] + len * r[6 + a]);
					const rgb = [a === 0 ? 1 : 0.2, a === 1 ? 1 : 0.2, a === 2 ? 1 : 0.2];
					colors.push(...rgb, ...rgb);
				}
			});
			frames = { points: Float32Array.from(points), colors: Float32Array.from(colors) };
		}
		view.drawElements({ triangles: Float32Array.from(tri), values: pv.colorBy === 'off' ? null : vals, lo: pv.from, hi: pv.to,
			edges: Float32Array.from(edges), frames });
		if (this.updateLegend) this.updateLegend();
	}
	// the phyxels' debug view, under Display (main.js)
	get displayTitle() { return 'Phyxels (meshless FEM)'; }
	drawDisplayUI(folder) {
		const pv = this.phyxelView, f = folder;
		f.add(pv, 'colorBy', ['off', 'strain', 'stress (von Mises)', 'volume change', 'rotation']).name('colour by');
		f.add(pv, 'links').name('neighbour links');
		f.add(pv, 'frames').name('rotation frames');
		f.add(pv, 'autoRange').name('auto range (2nd to 98th percentile)');
		const fromControl = f.add(pv, 'from').name('from'), toControl = f.add(pv, 'to').name('to');
		const legend = document.createElement('div');
		legend.className = 'note';
		f.$children.appendChild(legend);
		this.updateLegend = () => {
			const units = { 'stress (von Mises)': ' Pa', 'volume change': ' V/V0', rotation: '°' };
			legend.textContent = pv.colorBy === 'off' ? 'The links join each phyxel to the neighbours its deformation is fitted to; the frames are each phyxel\'s rotation (x red, y green, z blue).'
				: `Viridis (dark blue to yellow) from ${Number(pv.from.toPrecision(4))} to ${Number(pv.to.toPrecision(4))}${units[pv.colorBy] || ''}` +
				(pv.colorBy === 'volume change' ? '; magenta: inside out.' : '.');
			if (pv.autoRange) { fromControl.updateDisplay(); toControl.updateDisplay(); }
		};
		this.updateLegend();
	}
	drawUI(folder) {
		const m = this.material;
		folder.add(m, 'substeps', 1, 64, 1);
		folder.add(this, 'autoSubsteps').name('auto substeps');
		const stable = document.createElement('div');
		stable.className = 'note';
		folder.$children.appendChild(stable);
		const show = () => {
			if (!stable.isConnected) return;
			const req = this.required(), eff = this.effectiveSubsteps();
			if (eff > m.substeps) { stable.style.color = '#ffcc4d'; stable.textContent = `${eff} substeps (stable from ${req})`; }
			else if (m.substeps < req) { stable.style.color = '#ff664d'; stable.textContent = `unstable below ${req} substeps`; }
			else { stable.style.color = ''; stable.textContent = `stable from ${req} substeps`; }
			setTimeout(show, 300);
		};
		show();
		// from 5 kPa: softer, the beam cannot hold its weight and its phyxels turn
		// inside out (det J < 0 at 1 kPa), which this material never undoes
		folder.add(m, 'young', 5e3, 1e6).name("Young's modulus (Pa)");
		folder.add(m, 'poisson', 0, 0.49, 0.01).name("Poisson's ratio");
		folder.add(m, 'volumeStiffness', 0, 1e4).name('volume stiffness kv');
		folder.add(m, 'massDamping', 0, 10, 0.01).name('mass damping (1/s)');
		folder.add(m, 'neighbours', 4, 26, 1).onFinishChange(() => this.init());
		folder.add(this, 'gravity', -20, 0, 0.01).name('gravity (m/s²)');
		const info = document.createElement('div');
		info.className = 'note';
		info.textContent = `${this.solver.n} phyxels. Solids only: with the cloth scene it shows the soft body. Leapfrog is explicit: too few substeps for the stiffness and it blows up, so auto substeps raises them to what the material needs (its stiffest mode, by power iteration on the forces). Changing the neighbours restarts.`;
		folder.$children.appendChild(info);
	}
}

// ---------------------------------------------------------------- position based dynamics

export class Pbd extends ClothMethod {
	constructor() {
		super();
		this.solver = new core.PbdSolver();
		this.substeps = 1;
		this.kStretch = 1;
		this.kBend = 0.5;
		this.kMouse = 0.5;		// fraction of the distance to the mouse closed per step
	}
	get name() { return 'PBD'; }
	get description() { return 'Position based dynamics: distance and triangle bending constraints, solved by projection, iteration after iteration.'; }

	initSolver() { this.solver.init(this.cloth, this.kStretch, this.kBend); }
	step(dt) {
		const p = this.particles, h = dt / this.substeps, q = () => this.solver.predicted;
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, kPrime: core.iterationStiffness(this.kMouse, this.solver.iterations) };
		this.advanceWind(dt);
		for (let s = 0; s < this.substeps; s++) {
			this.solver.predict(p, h, this.windForces());
			this.solver.project(p, mouse, 0);
			// PBD takes the velocities from the positions in finish(), so a
			// particle pushed out slides along the surface whatever is set here
			if (ClothMethod.scene.ellipsoid)
				core.collideEllipsoid(this.ellipsoid.transform, this.ellipsoid.inverse, q(), p.n,
				                      (i) => { p.vx[i] = p.vy[i] = p.vz[i] = 0; }, 1 + ClothMethod.scene.margin);
			this.collideShape(q(), () => {}, { x: p.x, y: p.y, z: p.z });
			this.afterProject();
			this.solver.finish(p, h);
		}
	}
	drawUI(folder) {
		const update = () => this.solver.setStiffness(this.kStretch, this.kBend);
		folder.add(this.solver, 'iterations', 1, 100, 1).onChange(update);
		folder.add(this, 'substeps', 1, 20, 1);
		folder.add(this, 'kStretch', 0, 1, 0.001).name('stretch stiffness').onChange(update);
		folder.add(this, 'kBend', 0, 1, 0.001).name('bending stiffness').onChange(update);
		folder.add(this.solver, 'velocityDamping', 0.9, 1, 0.001).name('velocity damping');
		folder.add(this.solver, 'kDamp', 0, 0.1, 0.00001).name('rigid-motion damping');
		folder.add(this.solver.gravity, '1', -20, 0, 0.01).name('gravity (m/s²)');
		folder.add(this, 'kMouse', 0, 1, 0.01).name('mouse stiffness');
	}
	// between projecting and finish(): the predicted positions may still move
	afterProject() {}
}

// ---------------------------------------------------------------- PBD with self-collision
// The C++ app's "PBD + self-collision" (#49, #50): after PBD's projection, the
// motion of every particle from where it was to where PBD put it is checked
// (continuous collision detection, collision.js): pairs meeting on the way or
// ending closer than the thickness are pushed apart, and what still crosses
// goes back (the fail-safe). The cloth never passes through itself. The BVH
// over the triangles can be shown, one level at a time.
export class PbdSelfCollision extends Pbd {
	constructor() {
		super();
		this.self = new collision.SelfCollision();
		this.enabled = true;
		this.thickness = 0.01;
		this.passes = 2;
		this.broadPhase = 'BVH (refitted)';
		this.showBvh = false;
		this.bvhLevel = 3;
		this.stats = { contacts: 0, passes: 0, frozen: 0 };
		this.ms = 0;
	}
	get name() { return 'PBD + self-collision'; }
	get description() {
		return 'Position based dynamics with self-collision: continuous collision detection between the start and the end of ' +
			'each substep, contacts pushed apart, a fail-safe for what still crosses. The cloth never passes through itself.';
	}
	initSolver() {
		super.initSolver();
		this.createSelfCollision();
	}
	createSelfCollision() {
		const spacing = this.spacing();
		// the hash's cells: twice the particle spacing, as the 0.1 demo
		this.self.init(this.cloth, this.broadPhase === 'spatial hash' ? new collision.HashBroadPhase(2 * spacing) : null);
		this.self.thickness = this.thickness;
		this.self.passes = this.passes;
		this.self.maxCorrection = 0.5 * spacing;
	}
	afterProject() {
		if (!this.enabled) return;
		const p = this.particles, t0 = performance.now();
		this.stats = this.self.resolve({ x: p.x, y: p.y, z: p.z }, this.solver.predicted, p.invMass);
		this.ms = performance.now() - t0;
	}
	// the BVH over the triangles: the boxes of one level (or the leaves above
	// it), from cool (the root) to warm (the leaves)
	bvhLines() {
		const tree = this.self.broadPhase.triangles;
		if (!this.showBvh || !(this.self.broadPhase instanceof collision.BvhBroadPhase) || !tree.numNodes) return null;
		const level = Math.min(this.bvhLevel, tree.depth), out = [];
		tree.forEachNode((B, o, depth, leaf) => { if (depth === level || (leaf && depth < level)) collision.appendBoxLines(B, o, out); });
		const t = tree.depth > 0 ? level / tree.depth : 0;
		return { points: out, color: [0.3 + 0.7 * t, 0.9 - 0.4 * t, 1 - 0.8 * t] };
	}
	render(view) {
		super.render(view);
		view.drawLines(this.bvhLines());
	}
	drawUI(folder) {
		super.drawUI(folder);
		const f = folder.addFolder('Self-collision');
		f.add(this, 'enabled').name('self-collision');
		f.add(this, 'thickness', 0.001, 0.05, 0.001).name('thickness (m)').onChange((v) => { this.self.thickness = v; });
		f.add(this, 'passes', 1, 20, 1).name('resolve passes').onChange((v) => { this.self.passes = v; });
		f.add(this, 'broadPhase', ['BVH (refitted)', 'spatial hash']).name('broad phase').onChange(() => this.createSelfCollision());
		f.add(this, 'showBvh').name('show BVH');
		f.add(this, 'bvhLevel', 0, 16, 1).name('BVH level');
		const note = document.createElement('div');
		note.className = 'note';
		f.$children.appendChild(note);
		// the counts, refreshed while the panel shows them
		const update = () => {
			if (!note.isConnected) return;
			const tree = this.self.broadPhase && this.self.broadPhase.triangles;
			const bvh = tree && tree.numNodes ? `; BVH ${tree.numNodes} nodes, depth ${tree.depth}` : '';
			note.textContent = `contacts ${this.stats.contacts}, passes ${this.stats.passes}, frozen ${this.stats.frozen}; ` +
				`${this.ms.toFixed(2)} ms per substep${bvh}`;
			setTimeout(update, 250);
		};
		update();
	}
}

// ---------------------------------------------------------------- XPBD
// The C++ app's "XPBD" (#31, core.XpbdSolver): the mass-spring methods' springs
// as constraints with their real stiffness (compliance 1/ks), small steps of
// few iterations, optionally PBD's triangle bending, and self-collision as
// PBD + self-collision has it.
export class Xpbd extends ClothMethod {
	constructor() {
		super();
		this.solver = new core.XpbdSolver();
		this.substeps = 10;
		this.iterations = 2;
		this.stiffness = { ksStruct: 500, kdStruct: -0.25, ksShear: 500, kdShear: -0.25, ksBend: 600, kdBend: -0.25 };
		this.bending = 'bending springs';
		this.kTriangleBend = 2000;
		this.betaTriangleBend = 0;
		this.mouseSpring = { ks: 200, kd: -1, maxForce: 100 };
		this.self = new collision.SelfCollision();
		this.selfCollision = false;
		this.thickness = 0.01;
		this.passes = 2;
		this.stretch = 0;
	}
	get name() { return 'XPBD'; }
	get description() { return 'Extended position based dynamics (Macklin et al. 2016): the springs as constraints with their real stiffness (compliance 1/k) and Lagrange multipliers; small steps of few iterations (Macklin et al. 2019).'; }
	buildConstraints() {
		const k = { ...this.stiffness }, triangle = this.bending !== 'bending springs';
		if (triangle) k.ksBend = 0;
		this.springs = core.makeSprings(this.cloth, k);		// also for the tests' spring energy
		this.solver.init(this.springs);
		if (triangle && this.cloth.bendingRest.length) this.solver.addTriangleBending(this.cloth, this.kTriangleBend, this.betaTriangleBend);
	}
	initSolver() {
		this.buildConstraints();
		const spacing = this.spacing();
		this.self.init(this.cloth, null);
		this.self.thickness = this.thickness;
		this.self.passes = this.passes;
		this.self.maxCorrection = 0.5 * spacing;
	}
	step(dt) {
		const p = this.particles, h = dt / this.substeps, sv = this.solver;
		sv.iterations = this.iterations;
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, ...this.mouseSpring };
		this.advanceWind(dt);
		for (let s = 0; s < this.substeps; s++) {
			sv.predict(p, h, this.windForces());
			sv.project(p, mouse, 0, h);
			// contacts on the predicted positions, with Coulomb friction on how far
			// a particle slid (the scene's contact friction): the velocities come
			// from the positions in finish()
			const q = sv.predicted, start = { x: p.x, y: p.y, z: p.z }, before = { x: q.x.slice(), y: q.y.slice(), z: q.z.slice() }, hits = [];
			const hit = (i, nx, ny, nz) => hits.push([i, nx, ny, nz]);
			if (ClothMethod.scene.ellipsoid)
				core.collideEllipsoid(this.ellipsoid.transform, this.ellipsoid.inverse, q, p.n, hit, 1 + ClothMethod.scene.margin);
			this.collideShape(q, hit, start);
			for (const [i, nx, ny, nz] of hits) {
				const pushed = Math.hypot(q.x[i] - before.x[i], q.y[i] - before.y[i], q.z[i] - before.z[i]);
				collision.applyContactPositionFriction({ count: 1, i: [i], n: [nx, ny, nz], friction: ClothMethod.scene.friction, distance: -pushed,
					velocity: [0, 0, 0] }, start, h, q);
			}
			if (this.selfCollision) this.stats = this.self.resolve({ x: p.x, y: p.y, z: p.z }, q, p.invMass);
			sv.finish(p, h);
		}
		this.stretch = sv.maxStretch(p);
	}
	drawUI(folder) {
		const rebuild = () => this.buildConstraints();
		folder.add(this, 'substeps', 1, 50, 1);
		folder.add(this, 'iterations', 1, 100, 1).name('iterations (per substep)');
		const k = this.stiffness, f = folder.addFolder('Springs: ks (N/m), kd (N s/m)');
		f.add(k, 'ksStruct', 10, 5000, 1).name('ks structural').onChange(rebuild);
		f.add(k, 'ksShear', 10, 5000, 1).name('ks shear').onChange(rebuild);
		f.add(k, 'ksBend', 10, 5000, 1).name('ks bend').onChange(rebuild);
		f.add(k, 'kdStruct', -5, 0, 0.01).name('kd structural').onChange(rebuild);
		f.add(k, 'kdShear', -5, 0, 0.01).name('kd shear').onChange(rebuild);
		f.add(k, 'kdBend', -5, 0, 0.01).name('kd bend').onChange(rebuild);
		folder.add(this, 'bending', ['bending springs', "triangle bending (PBD's)"]).onChange(rebuild);
		folder.add(this, 'kTriangleBend', 1, 1e5, 1).name('k triangle bending (N/m)').onChange(rebuild);
		folder.add(this, 'betaTriangleBend', 0, 0.1, 0.0001).name('β triangle bending (s)').onChange(rebuild);
		folder.add(this.solver.gravity, '1', -20, 0, 0.01).name('gravity (m/s²)');
		folder.add(this.mouseSpring, 'ks', 10, 2000, 1).name('mouse ks (N/m)');
		folder.add(this.mouseSpring, 'maxForce', 1, 500, 1).name('mouse max force (N)');
		folder.add(this, 'selfCollision').name('self-collision');
		folder.add(this, 'thickness', 0.001, 0.05, 0.001).name('thickness (m)').onChange((v) => { this.self.thickness = v; });
		const note = document.createElement('div');
		note.className = 'note';
		folder.$children.appendChild(note);
		const update = () => {
			if (!note.isConnected) return;
			note.textContent = `Each spring: compliance 1/ks, damping β = kd/ks (s). Largest stretch: ${(this.stretch * 100).toFixed(2)} %.`;
			setTimeout(update, 250);
		};
		update();
	}
}

// ---------------------------------------------------------------- strain based dynamics
// The C++ app's "SBD" (#61, core.SbdSolver): PBD on each element's strain
// tensor, every mode with its own stiffness; contacts as PBD's.
export class Sbd extends ClothMethod {
	constructor() {
		super();
		this.solver = new core.SbdSolver();
		this.substeps = 1;
		this.k = { stretchU: 1, stretchV: 1, stretchW: 1, shearUV: 1, shearUW: 1, shearVW: 1, area: 0, bend: 0.5 };
		this.kMouse = 0.5;
	}
	get name() { return 'SBD'; }
	get description() { return 'Strain based dynamics (Mueller et al. 2014): PBD on the entries of each element\'s strain tensor, stretch along the warp and the weft, shear and area (or volume), each with its own stiffness.'; }
	initSolver() { this.solver.init(this.cloth, this.k); }
	step(dt) {
		const p = this.particles, h = dt / this.substeps, sv = this.solver;
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, kPrime: core.iterationStiffness(this.kMouse, sv.iterations) };
		this.advanceWind(dt);
		for (let s = 0; s < this.substeps; s++) {
			sv.predict(p, h, this.windForces());
			sv.project(p, mouse, 0);
			const q = sv.predicted;
			if (ClothMethod.scene.ellipsoid)
				core.collideEllipsoid(this.ellipsoid.transform, this.ellipsoid.inverse, q, p.n, () => {}, 1 + ClothMethod.scene.margin);
			this.collideShape(q, () => {}, { x: p.x, y: p.y, z: p.z });
			sv.finish(p, h);
		}
	}
	drawUI(folder) {
		const sv = this.solver, update = () => sv.setStiffness(this.k), body = this.softBody(), k = this.k;
		folder.add(sv, 'iterations', 1, 100, 1).onChange(update);
		folder.add(this, 'substeps', 1, 20, 1);
		folder.add(k, 'stretchU', 0, 1, 0.001).name(body ? 'stretch x' : 'stretch u (warp)').onChange(update);
		folder.add(k, 'stretchV', 0, 1, 0.001).name(body ? 'stretch y' : 'stretch v (weft)').onChange(update);
		if (body) folder.add(k, 'stretchW', 0, 1, 0.001).name('stretch z').onChange(update);
		folder.add(k, 'shearUV', 0, 1, 0.001).name(body ? 'shear xy' : 'shear uv').onChange(update);
		if (body) {
			folder.add(k, 'shearUW', 0, 1, 0.001).name('shear xz').onChange(update);
			folder.add(k, 'shearVW', 0, 1, 0.001).name('shear yz').onChange(update);
		}
		folder.add(k, 'area', 0, 1, 0.001).name(body ? 'volume' : 'area').onChange(update);
		if (!body) folder.add(k, 'bend', 0, 1, 0.001).name('bending').onChange(update);
		folder.add(sv, 'modifiedStretch').name('stretch |f_i| − 1 (else S_ii − 1)');
		folder.add(sv, 'normalizedShear').name('shear normalised (else S_ij)');
		folder.add(sv.pbd, 'velocityDamping', 0.9, 1, 0.001).name('velocity damping');
		folder.add(sv.pbd, 'kDamp', 0, 0.1, 0.00001).name('rigid-motion damping');
		folder.add(sv.pbd.gravity, '1', -20, 0, 0.01).name('gravity (m/s²)');
		folder.add(this, 'kMouse', 0, 1, 0.01).name('mouse stiffness');
		const note = document.createElement('div');
		note.className = 'note';
		note.textContent = `Stiffness per step (0..1). ${sv.elements.length} ${body ? 'tetrahedra' : 'triangles'}; u is the warp (x), v the weft (z).`;
		folder.$children.appendChild(note);
	}
}

// ---------------------------------------------------------------- vertex block descent
// The C++ app's "VBD" (#32, core.VbdSolver): implicit Euler's step as the
// minimum of the incremental potential, one particle at a time by a Newton
// step on its 3 x 3 block, the particles coloured to be independent. The
// mass-spring methods' springs, or StVK triangles (the soft body: StVK
// tetrahedra) with the bending springs; the obstacles' contacts are found at
// y as penalty energies, and what is still inside after the solve is pushed
// out. "show the colours" draws each particle's colour.
export class Vbd extends ClothMethod {
	constructor(augmented = false) {
		super();
		this.solver = new core.VbdSolver();
		this.augmented = augmented;
		this.solver.augmented = augmented;
		this.inextensible = true;
		this.substeps = augmented ? 20 : 10;
		this.iterations = 2;
		this.material = 'mass-spring (the springs)';
		this.stiffness = { ksStruct: 500, kdStruct: -0.25, ksShear: 500, kdShear: -0.25, ksBend: 600, kdBend: -0.25 };
		this.clothMaterial = { young: 1000, poisson: 0.3, beta: 0.0005 };
		this.body = { young: 3e4, poisson: 0.33, beta: 0.002 };
		this.ksBend = 600;
		this.mouseSpring = { ks: 200, kd: -1, maxForce: 100 };
		this.self = new collision.SelfCollision();
		this.selfCollision = false;
		this.thickness = 0.01;
		this.showColours = false;
		this.stretch = 0;
	}
	get name() { return this.augmented ? 'AVBD' : 'VBD'; }
	get description() {
		if (this.augmented) return 'Augmented vertex block descent (Giles et al. 2025): VBD with an augmented Lagrangian, so that springs can be hard (an inextensible cloth), stiff springs converge, and contacts are hard with Coulomb friction.';
		return 'Vertex block descent (Chen et al. 2024): implicit Euler\'s step as the minimum of the incremental potential, one particle at a time by a Newton step on its 3 x 3 block, the particles coloured to be independent.';
	}
	initSolver() {
		const p = this.particles;
		this.rest = { ...this.cloth, particles: { ...p, x: p.x.slice(), y: p.y.slice(), z: p.z.slice() } };	// the cloth as it was made
		this.build();
		this.self.init(this.cloth, null);
		this.self.thickness = this.thickness;
		this.self.maxCorrection = 0.5 * this.spacing();
	}
	// the energies, from the rest shape; keeps the positions
	build() {
		const sv = this.solver, rest = this.rest;
		sv.clear();
		if (this.material === 'mass-spring (the springs)') {
			this.springs = core.makeSprings(rest, this.stiffness);
			sv.addSprings(this.springs);
			// AVBD: the edges' springs hard (an inextensible cloth), the bending ones ramped
			if (this.augmented && this.inextensible) for (let e = 0; e < rest.edgeRest.length; e++) sv.springs[e].hard = true;
		} else if (this.softBody()) {
			this.springs = null;
			sv.addTets(rest, core.lameFromYoung(this.body.young, this.body.poisson), this.body.beta);
		} else {
			const m = this.clothMaterial;
			sv.addTriangles(rest, core.lameFromYoung(m.young, m.poisson, true), m.beta);
			const all = core.makeSprings(rest, { ksStruct: 0, kdStruct: 0, ksShear: 0, kdShear: 0, ksBend: this.ksBend, kdBend: -m.beta * this.ksBend });
			sv.addSprings(all);
			sv.springs = sv.springs.filter((s) => s.ks > 0);
			this.springs = null;
		}
		sv.build(this.particles.n);
	}
	// the obstacles' contacts at x (the ground, the ellipsoid, the still shape):
	// [{ i, n, target, friction, stop }], found by pushing a copy of x out
	contactsAt(x, start) {
		const n = this.particles.n, sc = ClothMethod.scene, out = [], stop = sc.contact === 'stop (0.1 demos)';
		for (let i = 0; i < n; i++) if (x.y[i] < 0) out.push({ i, n: [0, 1, 0], target: [x.x[i], 0, x.z[i]], friction: 0, stop: false });
		const copy = { x: Float64Array.from(x.x), y: Float64Array.from(x.y), z: Float64Array.from(x.z) };
		core.collideGround(copy, n, 0);
		const hit = (i, nx, ny, nz) => out.push({ i, n: [nx, ny, nz], target: [copy.x[i], copy.y[i], copy.z[i]], friction: sc.friction, stop });
		if (sc.ellipsoid) core.collideEllipsoid(this.ellipsoid.transform, this.ellipsoid.inverse, copy, n, hit, 1 + sc.margin);
		this.collideShape(copy, hit, start);
		return out;
	}
	step(dt) {
		const p = this.particles, h = dt / this.substeps, sv = this.solver;
		sv.iterations = this.iterations;
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, ...this.mouseSpring };
		this.advanceWind(dt);
		for (let s = 0; s < this.substeps; s++) {
			sv.predict(p, h, this.windForces());
			const start = { x: p.x, y: p.y, z: p.z };
			sv.contacts = this.contactsAt(sv.y, start);
			sv.solve(p, mouse, h);
			// what is still inside goes onto the surface, found where it is now
			const q = sv.positions;
			this.collideScene(q, () => {});
			this.collideShape(q, () => {}, start);
			if (this.selfCollision) this.stats = this.self.resolve(start, q, p.invMass);
			sv.finish(p, h);
		}
		const c = this.cloth;
		let most = 0;
		for (let e = 0; e < c.edgeRest.length; e++) {
			const a = c.edges[2 * e], b = c.edges[2 * e + 1], r = c.edgeRest[e];
			if (r > 0) most = Math.max(most, (Math.sqrt((p.x[a] - p.x[b]) ** 2 + (p.y[a] - p.y[b]) ** 2 + (p.z[a] - p.z[b]) ** 2) - r) / r);
		}
		this.stretch = most;
	}
	// each particle in its colour (golden-angle hues, as the C++ app)
	render(view) {
		super.render(view);
		if (!this.showColours) return;
		const p = this.particles, t3 = this.cloth.triangles, colour = this.solver.colour, tri = [], colors = [], edges = [];
		const rgb = (c) => {
			const hue = ((0.61803398875 * c) % 1) * 6, x = 1 - Math.abs((hue % 2) - 1), k = Math.floor(hue);
			const r = [1, x, 0, 0, x, 1][k], g = [x, 1, 1, x, 0, 0][k], b = [0, 0, x, 1, 1, x][k];
			return [0.15 + 0.8 * r, 0.15 + 0.8 * g, 0.15 + 0.8 * b];
		};
		// each particle's cell of the surface: every triangle cut into three, a
		// corner's part bounded by the midpoints of its edges and the centre
		const at = (i) => [p.x[i], p.y[i], p.z[i]], mid = (a, b) => a.map((c, k) => 0.5 * (c + b[k]));
		for (let t = 0; t < t3.length / 3; t++) {
			const v = [t3[3 * t], t3[3 * t + 1], t3[3 * t + 2]], x = v.map(at), centre = [0, 1, 2].map((k) => (x[0][k] + x[1][k] + x[2][k]) / 3);
			for (let k = 0; k < 3; k++) {
				const a = x[k], ab = mid(a, x[(k + 1) % 3]), ac = mid(a, x[(k + 2) % 3]), c = rgb(colour[v[k]]);
				for (const q of [a, ab, centre, a, centre, ac]) { tri.push(...q); colors.push(...c); }
			}
			for (let k = 0; k < 3; k++) edges.push(...x[k], ...x[(k + 1) % 3]);
		}
		view.drawElements({ triangles: Float32Array.from(tri), colors: Float32Array.from(colors), edges: Float32Array.from(edges) });
	}
	get displayTitle() { return 'Vertex colours (VBD)'; }
	drawDisplayUI(folder) {
		folder.add(this, 'showColours').name('show the colours');
	}
	drawUI(folder) {
		const sv = this.solver, springs = 'mass-spring (the springs)';
		const groups = [];		// [controller, shown for: 'springs', 'body' or 'cloth']
		const show = () => {
			const which = this.material === springs ? 'springs' : this.softBody() ? 'body' : 'cloth';
			for (const [c, w] of groups) c.show(w === which);
		};
		const rebuild = () => this.build();
		folder.add(this, 'material', [springs, 'StVK (triangles or tetrahedra)']).onChange(() => { rebuild(); show(); });
		folder.add(this, 'substeps', 1, 50, 1);
		folder.add(this, 'iterations', 1, 100, 1).name('iterations (per substep)');
		if (this.augmented) {
			folder.add(this, 'inextensible').name('inextensible (hard structural and shear springs)').onChange(rebuild);
			folder.add(sv.avbd, 'alpha', 0, 1, 0.01).name('α (error left)');
			folder.add(sv.avbd, 'beta', 1, 1e6, 1).name('β (k ramp, N/m per m)');
			folder.add(sv.avbd, 'gamma', 0.5, 1, 0.001).name('γ (warm start)');
			folder.add(sv.avbd, 'kStart', 0.01, 100, 0.01).name('k start (× m/h²)');
		} else folder.add(sv, 'rho', 0, 0.99, 0.01).name('Chebyshev ρ');
		folder.add(sv, 'init', ['previous', 'inertia', 'inertia + acceleration', 'adaptive']).name('initial guess');
		folder.add(sv, 'projectHessians').name('blocks made positive semidefinite');
		const k = this.stiffness, f = folder.addFolder('Springs: ks (N/m), kd (N s/m)');
		f.add(k, 'ksStruct', 10, 5000, 1).name('ks structural').onChange(rebuild);
		f.add(k, 'ksShear', 10, 5000, 1).name('ks shear').onChange(rebuild);
		f.add(k, 'ksBend', 10, 5000, 1).name('ks bend').onChange(rebuild);
		f.add(k, 'kdStruct', -5, 0, 0.01).name('kd structural').onChange(rebuild);
		f.add(k, 'kdShear', -5, 0, 0.01).name('kd shear').onChange(rebuild);
		f.add(k, 'kdBend', -5, 0, 0.01).name('kd bend').onChange(rebuild);
		groups.push([f, 'springs']);
		groups.push([folder.add(this.body, 'young', 1e3, 1e7, 1e3).name("Young's modulus (Pa)").onChange(rebuild), 'body']);
		groups.push([folder.add(this.body, 'poisson', 0, 0.49, 0.01).name("Poisson's ratio").onChange(rebuild), 'body']);
		groups.push([folder.add(this.body, 'beta', 0, 0.05, 0.0001).name('Rayleigh damping β (s)').onChange(rebuild), 'body']);
		const m = this.clothMaterial;
		groups.push([folder.add(m, 'young', 10, 1e5, 10).name("Young's modulus × thickness (N/m)").onChange(rebuild), 'cloth']);
		groups.push([folder.add(m, 'poisson', 0, 0.49, 0.01).name("Poisson's ratio").onChange(rebuild), 'cloth']);
		groups.push([folder.add(m, 'beta', 0, 0.05, 0.0001).name('Rayleigh damping β (s)').onChange(rebuild), 'cloth']);
		groups.push([folder.add(this, 'ksBend', 10, 5000, 1).name('ks bend (N/m)').onChange(rebuild), 'cloth']);
		show();
		if (!this.augmented) {
			folder.add(sv, 'contactStiffness', 1e3, 1e7, 1e3).name('contact stiffness (N/m)');
			folder.add(sv, 'frictionEpsilon', 0.001, 1, 0.001).name('friction ε_v (m/s)');
		}
		folder.add(sv.gravity, '1', -20, 0, 0.01).name('gravity (m/s²)');
		folder.add(this.mouseSpring, 'ks', 10, 2000, 1).name('mouse ks (N/m)');
		folder.add(this.mouseSpring, 'maxForce', 1, 500, 1).name('mouse max force (N)');
		folder.add(this, 'selfCollision').name('self-collision');
		folder.add(this, 'thickness', 0.001, 0.05, 0.001).name('thickness (m)').onChange((v) => { this.self.thickness = v; });
		const note = document.createElement('div');
		note.className = 'note';
		folder.$children.appendChild(note);
		const update = () => {
			if (!note.isConnected) return;
			note.textContent = `Rayleigh damping of each spring: β = −kd/ks (s). ${sv.colours.length} colours; largest stretch: ${(this.stretch * 100).toFixed(2)} %.`;
			setTimeout(update, 250);
		};
		update();
	}
}

// ---------------------------------------------------------------- augmented vertex block descent
// The C++ app's "AVBD" (#62): core.VbdSolver with 'augmented', the edges'
// springs hard (an inextensible cloth), the bending springs ramped up to
// their ks, contacts hard with the friction cone; 20 substeps of 2 iterations.
export class Avbd extends Vbd {
	constructor() { super(true); }
}

// ---------------------------------------------------------------- projective dynamics
// The C++ app's "PD" (#33, core.PdSolver): local projections and a global
// solve with one prefactored matrix; the springs, or strain constraints on
// the triangles (the soft body: tetrahedra) with the bending springs.
// Contacts on the solved positions with Coulomb friction, as XPBD's.
export class Pd extends ClothMethod {
	constructor() {
		super();
		this.solver = new core.PdSolver();
		this.substeps = 10;
		this.iterations = 2;
		this.material = 'mass-spring (the springs)';
		this.stiffness = { ksStruct: 500, kdStruct: 0, ksShear: 500, kdShear: 0, ksBend: 600, kdBend: 0 };
		this.clothMaterial = { young: 1000, poisson: 0.3 };
		this.body = { young: 3e4, poisson: 0.33 };
		this.ksBend = 600;
		this.mouseSpring = { ks: 200, kd: -1, maxForce: 100 };
		this.self = new collision.SelfCollision();
		this.selfCollision = false;
		this.thickness = 0.01;
		this.stretch = 0;
	}
	get name() { return 'PD'; }
	get description() { return 'Projective dynamics (Liu et al. 2013, Bouaziz et al. 2014): implicit Euler\'s step by local projections (each spring to its rest length, each element to a rotation) and a global solve with one matrix, factored once.'; }
	initSolver() {
		const p = this.particles;
		this.rest = { ...this.cloth, particles: { ...p, x: p.x.slice(), y: p.y.slice(), z: p.z.slice() } };
		this.build();
		this.self.init(this.cloth, null);
		this.self.thickness = this.thickness;
		this.self.maxCorrection = 0.5 * this.spacing();
	}
	build() {
		const sv = this.solver, rest = this.rest;
		sv.clear();
		this.springs = null;
		if (this.material === 'mass-spring (the springs)') {
			this.springs = core.makeSprings(rest, this.stiffness);
			sv.addSprings(this.springs);
		} else if (this.softBody()) {
			sv.addTets(rest, core.lameFromYoung(this.body.young, this.body.poisson).mu);
		} else {
			const m = this.clothMaterial;
			sv.addTriangles(rest, core.lameFromYoung(m.young, m.poisson, true).mu);
			sv.addSprings(core.makeSprings(rest, { ksStruct: 0, kdStruct: 0, ksShear: 0, kdShear: 0, ksBend: this.ksBend, kdBend: 0 }));
		}
	}
	step(dt) {
		const p = this.particles, h = dt / this.substeps, sv = this.solver;
		sv.iterations = this.iterations;
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, ...this.mouseSpring };
		this.advanceWind(dt);
		for (let s = 0; s < this.substeps; s++) {
			sv.predict(p, h, this.windForces(), mouse.index !== -1 ? mouse : null);
			sv.solve(p);
			// contacts on the solved positions, with Coulomb friction on the slide (as XPBD's)
			const q = sv.positions, start = { x: p.x, y: p.y, z: p.z }, before = { x: q.x.slice(), y: q.y.slice(), z: q.z.slice() }, hits = [];
			const hit = (i, nx, ny, nz) => hits.push([i, nx, ny, nz]);
			core.collideGround(q, p.n, 0);
			if (ClothMethod.scene.ellipsoid)
				core.collideEllipsoid(this.ellipsoid.transform, this.ellipsoid.inverse, q, p.n, hit, 1 + ClothMethod.scene.margin);
			this.collideShape(q, hit, start);
			for (const [i, nx, ny, nz] of hits) {
				const pushed = Math.hypot(q.x[i] - before.x[i], q.y[i] - before.y[i], q.z[i] - before.z[i]);
				collision.applyContactPositionFriction({ count: 1, i: [i], n: [nx, ny, nz], friction: ClothMethod.scene.friction, distance: -pushed,
					velocity: [0, 0, 0] }, start, h, q);
			}
			if (this.selfCollision) this.stats = this.self.resolve(start, q, p.invMass);
			sv.finish(p, h);
		}
		const c = this.cloth;
		let most = 0;
		for (let e = 0; e < c.edgeRest.length; e++) {
			const a = c.edges[2 * e], b = c.edges[2 * e + 1], r = c.edgeRest[e];
			if (r > 0) most = Math.max(most, (Math.sqrt((p.x[a] - p.x[b]) ** 2 + (p.y[a] - p.y[b]) ** 2 + (p.z[a] - p.z[b]) ** 2) - r) / r);
		}
		this.stretch = most;
	}
	drawUI(folder) {
		const sv = this.solver, springs = 'mass-spring (the springs)', groups = [];
		const show = () => {
			const which = this.material === springs ? 'springs' : this.softBody() ? 'body' : 'cloth';
			for (const [c, w] of groups) c.show(w === which);
		};
		const rebuild = () => this.build();
		folder.add(this, 'material', [springs, 'strain (triangles or tetrahedra)']).onChange(() => { rebuild(); show(); });
		folder.add(this, 'substeps', 1, 50, 1);
		folder.add(this, 'iterations', 1, 100, 1).name('iterations (per substep)');
		folder.add(sv, 'rho', 0, 0.99, 0.01).name('Chebyshev ρ');
		const k = this.stiffness, f = folder.addFolder('Springs: ks (N/m)');
		f.add(k, 'ksStruct', 10, 5000, 1).name('ks structural').onChange(rebuild);
		f.add(k, 'ksShear', 10, 5000, 1).name('ks shear').onChange(rebuild);
		f.add(k, 'ksBend', 10, 5000, 1).name('ks bend').onChange(rebuild);
		groups.push([f, 'springs']);
		groups.push([folder.add(this.body, 'young', 1e3, 1e7, 1e3).name("Young's modulus (Pa)").onChange(rebuild), 'body']);
		groups.push([folder.add(this.body, 'poisson', 0, 0.49, 0.01).name("Poisson's ratio").onChange(rebuild), 'body']);
		const m = this.clothMaterial;
		groups.push([folder.add(m, 'young', 10, 1e5, 10).name("Young's modulus × thickness (N/m)").onChange(rebuild), 'cloth']);
		groups.push([folder.add(m, 'poisson', 0, 0.49, 0.01).name("Poisson's ratio").onChange(rebuild), 'cloth']);
		groups.push([folder.add(this, 'ksBend', 10, 5000, 1).name('ks bend (N/m)').onChange(rebuild), 'cloth']);
		show();
		folder.add(sv.gravity, '1', -20, 0, 0.01).name('gravity (m/s²)');
		folder.add(this.mouseSpring, 'ks', 10, 2000, 1).name('mouse ks (N/m)');
		folder.add(this.mouseSpring, 'maxForce', 1, 500, 1).name('mouse max force (N)');
		folder.add(this, 'selfCollision').name('self-collision');
		folder.add(this, 'thickness', 0.001, 0.05, 0.001).name('thickness (m)').onChange((v) => { this.self.thickness = v; });
		const note = document.createElement('div');
		note.className = 'note';
		folder.$children.appendChild(note);
		const update = () => {
			if (!note.isConnected) return;
			const mtx = sv.matrix;
			note.textContent = `No damping but implicit Euler's own. Matrix: ${mtx ? mtx.n : 0} rows, bandwidth ${mtx ? mtx.bw : 0}, factored ${sv.factorizations} times; largest stretch: ${(this.stretch * 100).toFixed(2)} %.`;
			setTimeout(update, 250);
		};
		update();
	}
}

// ---------------------------------------------------------------- inextensible cloth
// The C++ app's "ESIC" (core.FastProjectionSolver): Goldenthal et al. 2007's
// fast projection keeps the warp and weft edges within the permissible
// strain; shear and bending springs, implicit or explicit. Contacts and
// self-collision on the projected positions (the last filter), as XPBD's.
// The cloth only.
export class Esic extends ClothMethod {
	constructor() {
		super();
		this.solver = new core.FastProjectionSolver();
		this.substeps = 10;
		this.tolerance = 0.001;
		this.integrator = 'implicit Euler';
		this.stiffness = { ksStruct: 0, kdStruct: 0, ksShear: 500, kdShear: -1, ksBend: 600, kdBend: -1 };
		this.mouseSpring = { ks: 200, kd: -1, maxForce: 100 };
		this.self = new collision.SelfCollision();
		this.selfCollision = false;
		this.thickness = 0.01;
		this.strain = 0; this.perStep = 0; this.halvings = 0;
		this.showForces = false;
	}
	get name() { return 'ESIC'; }
	get description() { return 'Efficient simulation of inextensible cloth (Goldenthal et al. 2007): the warp and weft edges are constraints, kept within the permissible strain by fast projection, a few Newton steps of one sparse solve each.'; }
	canSimulateSoftBody() { return false; }
	get springs() { return this.solver.springs; }		// the soft springs (the tests' energy)
	initSolver() {
		this.build();
		this.self.init(this.cloth, null);
		this.self.thickness = this.thickness;
		this.self.maxCorrection = 0.5 * this.spacing();
	}
	build() {
		this.solver.clear();
		this.solver.addCloth(this.cloth, this.stiffness);
		this.required = Math.max(1, Math.ceil((1 / 60) / (0.95 * core.semiImplicitStableStep(core.maxSpringRates(this.particles, this.solver.springs)))));
	}
	step(dt) {
		const p = this.particles, h = dt / this.substeps, sv = this.solver;
		sv.tolerance = this.tolerance;
		sv.implicit = this.integrator === 'implicit Euler';
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, ...this.mouseSpring };
		this.advanceWind(dt);
		let strain = 0, iterations = 0, steps = 0, halvings = 0;
		const contacts = (p0, q, hh) => {
			strain = Math.max(strain, sv.maxStrain(q));
			const start = { x: p0.x, y: p0.y, z: p0.z }, before = { x: q.x.slice(), y: q.y.slice(), z: q.z.slice() }, hits = [];
			const hit = (i, nx, ny, nz) => hits.push([i, nx, ny, nz]);
			core.collideGround(q, p0.n, 0);
			if (ClothMethod.scene.ellipsoid)
				core.collideEllipsoid(this.ellipsoid.transform, this.ellipsoid.inverse, q, p0.n, hit, 1 + ClothMethod.scene.margin);
			this.collideShape(q, hit, start);
			for (const [i, nx, ny, nz] of hits) {
				const pushed = Math.hypot(q.x[i] - before.x[i], q.y[i] - before.y[i], q.z[i] - before.z[i]);
				collision.applyContactPositionFriction({ count: 1, i: [i], n: [nx, ny, nz], friction: ClothMethod.scene.friction, distance: -pushed,
					velocity: [0, 0, 0] }, start, hh, q);
			}
			if (this.selfCollision) this.stats = this.self.resolve(start, q, p0.invMass);
		};
		for (let s = 0; s < this.substeps; s++) {
			steps += sv.step(p, h, this.windForces(), mouse, contacts);
			iterations += sv.iterations;
			halvings += sv.halvings;
		}
		this.strain = strain;
		this.perStep = steps ? iterations / steps : 0;
		this.halvings = halvings;
	}
	// the warp and weft edges in the colours of the forces that held them in
	// the last projection (log scale, 5th to 95th percentile)
	render(view) {
		super.render(view);
		const sv = this.solver;
		if (!this.showForces || !sv.force) return;
		const c = sv.constraints, values = Float32Array.from(c, (_, k) => Math.log10(Math.max(sv.force[k], 1e-4)));
		const sorted = Float32Array.from(values).sort();
		const lo = sorted[Math.floor((sorted.length * 5) / 100)], hi = sorted[Math.floor((sorted.length * 95) / 100)];
		this.forceRange = [10 ** lo, 10 ** hi];
		view.drawSpringColors({ a: c.map((k) => k.a), b: c.map((k) => k.b), values, lo, hi, unit: 'log10 N' });
	}
	drawUI(folder) {
		const sv = this.solver, rebuild = () => this.build();
		folder.add(this, 'substeps', 1, 50, 1);
		folder.add(this, 'tolerance', 0.00001, 0.2, 0.00001).name('permissible strain');
		folder.add(sv, 'maxIterations', 1, 30, 1).name('projection steps (max)');
		folder.add(sv, 'maxHalvings', 0, 6, 1).name('halvings (max)');
		folder.add(this, 'integrator', ['implicit Euler', 'explicit (symplectic Euler)']).name('shear and bending');
		const k = this.stiffness, f = folder.addFolder('Soft springs: ks (N/m), kd (N s/m)');
		f.add(k, 'ksShear', 1, 5000, 1).name('ks shear').onChange(rebuild);
		f.add(k, 'ksBend', 1, 5000, 1).name('ks bend').onChange(rebuild);
		f.add(k, 'kdShear', -5, 0, 0.01).name('kd shear').onChange(rebuild);
		f.add(k, 'kdBend', -5, 0, 0.01).name('kd bend').onChange(rebuild);
		folder.add(sv, 'damping', -5, 0, 0.001).name('air drag (1/s)');
		folder.add(sv.gravity, '1', -20, 0, 0.01).name('gravity (m/s²)');
		folder.add(this.mouseSpring, 'ks', 10, 2000, 1).name('mouse ks (N/m)');
		folder.add(this.mouseSpring, 'maxForce', 1, 500, 1).name('mouse max force (N)');
		folder.add(this, 'selfCollision').name('self-collision');
		folder.add(this, 'thickness', 0.001, 0.05, 0.001).name('thickness (m)').onChange((v) => { this.self.thickness = v; });
		folder.add(this, 'showForces').name('colour the warp and weft by force');
		const note = document.createElement('div');
		note.className = 'note';
		folder.$children.appendChild(note);
		const update = () => {
			if (!note.isConnected) return;
			const explicit = this.integrator !== 'implicit Euler';
			note.textContent = `Largest strain ${(this.strain * 100).toFixed(4)} %, ${this.perStep.toFixed(2)} projection steps a step, ${this.halvings} halvings; ` +
				`matrix: ${sv.row ? sv.row.length : 0} rows (one per edge), bandwidth ${sv.bandwidth || 0}.` +
				(explicit ? ` Explicit springs: ${this.substeps < this.required ? 'unstable below' : 'stable from'} ${this.required} substeps.` : '') +
				(this.showForces && this.forceRange ? ` Forces (viridis, log): ${this.forceRange[0].toPrecision(2)} N to ${this.forceRange[1].toPrecision(2)} N.` : '');
			setTimeout(update, 250);
		};
		update();
	}
}

// ---------------------------------------------------------------- Verlet with constraints on the GPU
// The cloth of Simon Green, "Stupid OpenGL Shader Tricks", NVIDIA, GDC 2003:
// Jakobsen's position-based Verlet ("Advanced Character Physics", GDC 2001)
// in fragment shaders, every particle on its own (Jacobi). gpu_method.js runs
// it on the GPU; this class holds its parameters and panel and steps it on the
// CPU (core.JacobiVerlet), which the tests use and the GPU is checked against.
// There are no forces or masses: stiffness comes from the constraints, and
// a particle pushed out of the ellipsoid keeps the velocity along it.
export class GpuVerletReference extends ClothMethod {
	hasWind() { return false; }		// not in the shaders yet
	canSimulateSoftBody() { return false; }		// textures of a grid
	constructor() {
		super();
		this.solver = new core.JacobiVerlet();
		this.substeps = 4;
		this.neighbours = { structural: true, shear: true, bending: true };
	}
	get name() { return 'GPU PBD (CPU reference)'; }
	get description() {
		return 'Position-based Verlet with distance constraints, solved per particle (Jacobi) as fragment shaders do (Green, GDC 2003).';
	}
	initSolver() {
		const sc = ClothMethod.scene;
		this.solver.init(this.particles, sc.quads, sc.size / sc.quads);
	}
	// the mouse for the solver: a dragged particle and the mouse position
	dragState() { return this.drag !== -1 ? { index: this.drag, target: this.dragTarget } : { index: -1, target: [0, 0, 0] }; }
	// a dragged pinned particle follows the mouse in the solver's step
	movePinned() {}
	syncSolver() {
		const n = this.neighbours;
		this.solver.enabled = [n.structural, n.shear, n.bending];
	}
	step(dt) {
		this.syncSolver();
		const h = dt / this.substeps, drag = this.dragState();
		for (let s = 0; s < this.substeps; s++) this.solver.step(this.particles, h, drag, (x) => this.collideScene(x, () => {}));
	}
	drawUI(folder) {
		const j = this.solver, n = this.neighbours;
		folder.add(this, 'substeps', 1, 10, 1);
		folder.add(j, 'iterations', 1, 100, 1).name('iterations (passes)');
		folder.add(j, 'relaxation', 1, 2, 0.01).name('relaxation ω');
		folder.add(j, 'damping', 0.9, 1, 0.001).name('damping (kept per step)');
		const c = folder.addFolder('Constraints: on, stiffness (0 to 1)');
		c.add(n, 'structural');
		c.add(j.stiffness, '0', 0, 1, 0.01).name('k structural');
		c.add(n, 'shear');
		c.add(j.stiffness, '1', 0, 1, 0.01).name('k shear');
		c.add(n, 'bending');
		c.add(j.stiffness, '2', 0, 1, 0.01).name('k bending');
		folder.add(j.gravity, '1', -20, 0, 0.01).name('gravity (m/s²)');
		folder.add(j, 'mouseStiffness', 0, 1, 0.01).name('mouse stiffness');
		const note = document.createElement('div');
		note.className = 'note';
		note.textContent = 'No forces or masses: the fabric weight and the ellipsoid contact and friction do not apply. ' +
			'Stiffer cloth: more substeps or iterations.';
		folder.$children.appendChild(note);
	}
}

// The CPU version of the GPU Mass Spring Verlet method (gpu_method.js), after
// the 0.1 demo OpenCloth_Verlet_GLSL(GPGPU): mass-spring forces on the grid,
// position Verlet, strain limiting and contact, every particle on its own
// (core.GridSpringVerlet). The springs need small steps on the light particles
// of a fine grid: "auto substeps" raises the substeps to core.verletStableStep
// of the springs' largest rates, with a 5 % margin.
export class GpuSpringReference extends MassSpringMethod {
	hasWind() { return false; }		// not in the shaders yet
	canSimulateSoftBody() { return false; }
	constructor() {
		super({ substeps: 24, damping: -1.25, stiffness: { kdStruct: -0.25, kdShear: -0.25, kdBend: -0.25 } });
		this.solver = new core.GridSpringVerlet();
	}
	get name() { return 'GPU Mass Spring Verlet (CPU reference)'; }
	get description() {
		return 'Mass-spring cloth and position Verlet, every particle on its own as fragment shaders do (the 0.1 demo OpenCloth_Verlet_GLSL(GPGPU)).';
	}
	initSolver() {
		super.initSolver();		// the springs, for the rates
		const sc = ClothMethod.scene;
		this.solver.init(this.particles, sc.quads, sc.size / sc.quads);
	}
	stableStep(r) { return core.verletStableStep(r); }
	dragState() { return this.drag !== -1 ? { index: this.drag, target: this.dragTarget } : { index: -1, target: [0, 0, 0] }; }
	movePinned() {}		// a dragged pinned particle follows the mouse in the solver's step
	// the method's settings into the solver
	syncSolver() {
		const j = this.solver, k = this.stiffness, sc = ClothMethod.scene;
		j.ks = [k.ksStruct, k.ksShear, k.ksBend];
		j.kd = [k.kdStruct, k.kdShear, k.kdBend];
		j.gravity = this.forces.gravity;
		j.damping = this.forces.damping;
		j.mouse = this.mouseSpring;
		j.strainLimit = this.strainLimit;
		j.maxStretch = this.maxStretch;
		j.friction = sc.contact === 'slide' ? sc.friction : 1;		// "stop": no sliding
	}
	step(dt) {
		this.syncSolver();
		const substeps = this.effectiveSubsteps(), h = dt / substeps, drag = this.dragState();
		for (let s = 0; s < substeps; s++) this.solver.step(this.particles, h, drag, (x) => this.collideScene(x, () => {}));
	}
	drawUI(folder) {
		this.substepsUI(folder);
		this.springUI(folder);
	}
}

// The CPU version of the GPU Implicit Euler method (gpu_method.js), after
// Rodriguez-Navarro and Susin, VRIPHYS 2006: implicit Euler for the springs of
// the grid, matrix-free, with the paper's conjugate gradients
// (core.GridImplicitEuler). The springs and defaults of implicit Euler.
export class GpuImplicitReference extends MassSpringMethod {
	hasWind() { return false; }		// not in the shaders yet
	canSimulateSoftBody() { return false; }
	constructor() {
		super({ substeps: 2, damping: 0, stiffness: { kdStruct: -2, kdShear: -2, kdBend: -2 } });
		this.solver = new core.GridImplicitEuler();
	}
	get name() { return 'GPU Implicit Euler (CPU reference)'; }
	get description() {
		return 'Implicit Euler for the grid\'s springs, matrix-free, with the conjugate gradients of Rodriguez-Navarro and Susin (VRIPHYS 2006), as fragment shaders compute it.';
	}
	initSolver() {
		super.initSolver();
		const sc = ClothMethod.scene;
		this.solver.init(this.particles, sc.quads, sc.size / sc.quads);
	}
	dragState() { return this.drag !== -1 ? { index: this.drag, target: this.dragTarget } : { index: -1, target: [0, 0, 0] }; }
	movePinned() {}		// a dragged pinned particle follows the mouse in the solver's step
	syncSolver() {
		const j = this.solver, k = this.stiffness, sc = ClothMethod.scene;
		j.ks = [k.ksStruct, k.ksShear, k.ksBend];
		j.kd = [k.kdStruct, k.kdShear, k.kdBend];
		j.gravity = this.forces.gravity;
		j.damping = this.forces.damping;
		j.mouse = this.mouseSpring;
		j.strainLimit = this.strainLimit;
		j.maxStretch = this.maxStretch;
		j.friction = sc.contact === 'slide' ? sc.friction : 1;		// "stop": no sliding
	}
	step(dt) {
		this.syncSolver();
		const h = dt / this.substeps, drag = this.dragState();
		for (let s = 0; s < this.substeps; s++) this.solver.step(this.particles, h, drag, (x) => this.collideScene(x, () => {}));
	}
	drawUI(folder) {
		folder.add(this, 'substeps', 1, 20, 1);
		folder.add(this.solver, 'iterations', 1, 200, 1).name('CG iterations');
		folder.add(this.solver, 'tolerance', 0.00001, 0.1, 0.00001).name('CG tolerance');
		folder.add(this.solver, 'strainPasses', 1, 10, 1).name('strain passes');
		this.springUI(folder);
		const note = document.createElement('div');
		note.className = 'note';
		note.textContent = 'All iterations always run (nothing is read back); once converged they change nothing.';
		folder.$children.appendChild(note);
	}
}

export function makeMethods() {
	return [new ExplicitEuler(), new SemiImplicitEuler(), new Verlet(), new ImplicitEuler(), new Imex(), new CorotatedFem(), new MeshlessFem(), new Pbd(), new PbdSelfCollision(), new Xpbd(), new Sbd(), new Vbd(), new Avbd(), new Pd(), new Esic()];
}
