// Last modified: 31 December 2026
// methods.js: the simulation methods of the OpenCloth web app, the same as
// in the C++ app (app/ in the repository). Every method implements one
// interface:
//
//   init()                    builds the scene and the solver (also on Reset)
//   step(dt)                  advances the simulation by one fixed step dt (s):
//                             ClothMethod's beforeStep(), the method's
//                             stepSolver(), afterStep()
//   render(view)              hands its particles to the view (main.js draws them)
//   drawUI(folder)            adds its parameter controls to a lil-gui folder
//   onMouse(type, origin, dir) picking and dragging along the mouse ray;
//                             type 'press', 'move' or 'release'; true if used
//
// The cloth methods share the scene (ClothMethod): the 0.1 demos' (a 4 m
// cloth held at two corners above an ellipsoid and the ground) or one of the
// contact benchmark scenes (#64, contact_scenes.js), and the collision pass
// (collision.js CollisionPass, as the C++ app's ClothMethod): self-collision
// and CCD, with rigid impact zones (#36), predictive contacts (#34) and
// untangling (#37). The position-based methods run it in each substep on
// their end positions; the force-based ones keep their layers apart with
// impulses on the velocities in each substep (Bridson et al. 2002) and run
// the CCD once a step. No rendering or user interface library is imported here.
import * as core from './core.js';
import * as collision from './collision.js';
import { makeContactScene, CONTACT_SCENES } from './contact_scenes.js';
import { IpcSolver } from './ipc.js';
import { profileMethods } from './profile.js';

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
		const sc = ClothMethod.scene, inScene = this.inContactScene();
		// entering a contact scene turns on self-collision and CCD: its point
		this.enteredContactScene = inScene && this.lastSetup !== sc.setup;
		this.lastSetup = inScene ? sc.setup : 0;
		if (this.lastSetup !== ClothMethod.lastViewSetup) {
			ClothMethod.viewPending = true;		// main.js moves the camera (takeView())
			if (this.lastSetup > 0) ClothMethod.collision.self = ClothMethod.collision.ccd = true;
			ClothMethod.lastViewSetup = this.lastSetup;
		}
		this.sceneTime = this.nextTime = 0;
		this.contactScene = null;
		this.cloth = core.makeGrid({ quads: sc.quads, size: sc.size, origin: [-sc.size / 2, sc.size + 1, 0], gsm: sc.gsm });
		core.pin(this.cloth, 0);
		core.pin(this.cloth, sc.quads);
		if (inScene) {
			this.contactScene = makeContactScene(sc.setup, sc.quads, sc.gsm);
			this.cloth = this.contactScene.cloth;
			const p = this.cloth.particles;
			this.sceneSpacing = Math.hypot(p.x[1] - p.x[0], p.y[1] - p.y[0], p.z[1] - p.z[0]);
		} else if (this.softBody()) {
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
		this.initCollisionPass();
		this.initSolver();
	}

	// ------------------------------------------------ the contact scenes and the collision pass
	// false for a method that runs the 0.1 scene only (meshless FEM)
	canRunContactScenes() { return true; }
	inContactScene() { return ClothMethod.scene.setup > 0 && this.canRunContactScenes() && this.canSimulateCloth(); }
	// true for the position-based methods (PBD, XPBD, SBD, VBD, PD, ESIC):
	// the collision pass in each substep (collideStep()); the others get it once a step (afterStep())
	positionBased() { return false; }
	// false for the GPU methods, which have none of it
	canCollide() { return true; }
	// whether the collision pass's self-collision or CCD is on for this method
	collides() { const c = ClothMethod.collision; return this.canCollide() && !this.softBody() && (c.self || c.ccd); }
	// a position-based method's obstacles go through the collision pass (with
	// friction): in a contact scene, or with the pass on
	usesPass() { return this.inContactScene() || this.collides(); }
	// the camera for a scene just entered: { target, distance, yaw, pitch }
	// once (null otherwise; the 0.1 scene: 'plain')
	takeView() {
		if (!ClothMethod.viewPending) return null;
		ClothMethod.viewPending = false;
		const s = this.contactScene;
		return s ? { target: s.lookAt, distance: s.viewDistance, yaw: s.viewYaw, pitch: s.viewPitch } : 'plain';
	}
	// the contact scene's softer cloth (ContactScene.soften): a copy of the stiffness
	sceneSprings(k) { const c = { ...k }; if (this.inContactScene()) this.contactScene.soften(c); return c; }
	sceneBending(k) { return this.inContactScene() ? k * this.contactScene.bendScale : k; }
	sceneShear(k) { return this.inContactScene() ? k * this.contactScene.shearScale : k; }
	// PBD's and SBD's velocity damping: the 0.1 demos' 0.98 each 1/60 s in the
	// 0.1 scene, none in a contact scene (#38): it slowed the cloth's motion
	// with the spinning sphere, more than the friction gave back, and the
	// cloth slid off. Their rigid-motion damping (kDamp) stays.
	sceneVelocityDamping() { return this.inContactScene() ? 1 : 0.98; }
	// a method's substeps in the contact scenes ('scene') and the 0.1 scene
	// ('plain'): obj[key] set when the scene changes; a number the user chose
	// stays until then
	sceneSubsteps(obj, key, scene = 10, plain = 1) {
		const inScene = this.inContactScene();
		if (inScene !== !!this.substepsInScene) obj[key] = inScene ? scene : plain;
		this.substepsInScene = inScene;
	}

	initCollisionPass() {
		this.passReady = false;
		this.passStats = null;
		if (!this.canCollide() || this.softBody()) return;
		this.pass = new collision.CollisionPass();
		const spacing = this.spacing();
		this.pass.init(this.cloth, spacing, ClothMethod.collision.broadPhase === 'spatial hash' ? new collision.HashBroadPhase(2 * spacing) : null);
		this.passReady = true;
		this.passMs = 0;
		this.shownZones = null; this.zonesHold = 0;
		this.shownUntangle = null; this.untangleHold = 0;
	}
	// the obstacles' contacts of the particles at X (collision.js contacts):
	// the contact scene's, or the 0.1 scene's ground, ellipsoid ('slide' with
	// the friction, or 'stop') and still shape; 'start': where the particles
	// were at the step's start, so that the table also catches a path through it
	sceneContacts(X, start = null) {
		const n = this.particles.n, out = [];
		if (this.inContactScene()) return this.contactScene.findContacts(X, start, n, this.sceneTime, out);
		const sc = ClothMethod.scene, stop = sc.contact === 'stop (0.1 demos)', one = { x: new Float64Array(1), y: new Float64Array(1), z: new Float64Array(1) };
		for (let i = 0; i < n; i++) {
			let at = [X.x[i], X.y[i], X.z[i]];
			if (at[1] < 0) {
				const c = collision.makeContact();
				c.count = 1; c.i[0] = i; c.w[0] = 1; c.n = [0, 1, 0]; c.target = [at[0], 0, at[2]]; c.distance = at[1];
				out.push(c);
				at = c.target;
			}
			if (!sc.ellipsoid) continue;
			one.x[0] = at[0]; one.y[0] = at[1]; one.z[0] = at[2];
			let normal = null;
			core.collideEllipsoid(this.ellipsoid.transform, this.ellipsoid.inverse, one, 1, (k, nx, ny, nz) => { normal = [nx, ny, nz]; }, 1 + sc.margin);
			if (!normal) continue;
			const c = collision.makeContact();
			c.count = 1; c.i[0] = i; c.w[0] = 1; c.n = normal; c.target = [one.x[0], one.y[0], one.z[0]];
			c.distance = -Math.hypot(one.x[0] - at[0], one.y[0] - at[1], one.z[0] - at[2]);
			c.friction = sc.friction; c.stop = stop;
			out.push(c);
		}
		if (sc.shape !== 'none') {
			const shapes = sceneShapes(), keepOff = Math.max(sc.margin, 0.01), from = out.length;
			if (sc.shape === shapes.names[1]) shapes.table.findContacts(start || X, X, n, keepOff, sc.friction, out);
			else shapes.torus.findContacts(X, n, keepOff, sc.friction, out);
			for (let k = from; k < out.length; k++) out[k].stop = stop;
		}
		return out;
	}
	runPass(start, q, h, obstacleFriction) {
		const c = ClothMethod.collision, pass = this.pass, on = this.collides() && this.passReady;
		if (!this.passReady) return;
		// with the self-contacts in the solver (selfContactEnergy), CCD only below a quarter of the thickness: the fail-safe
		Object.assign(pass, { selfCollision: on && c.self && !this.selfInSolver, ccd: on && c.ccd, thickness: this.selfInSolver ? 0.25 * c.thickness : c.thickness,
			selfFriction: c.selfFriction, iterations: c.iterations, passes: c.passes, impactZones: c.impactZones, untangle: c.untangle, obstacleFriction });
		pass.self.ogc = c.ogc;		// the contact model (#96)
		const t0 = performance.now();
		this.passStats = pass.apply(start, q, this.particles.invMass, h, (X, from, out) => { for (const k of this.sceneContacts(X, from)) out.push(k); });
		this.passMs += performance.now() - t0;
		this.keepCollisionDebug();
	}
	// what the debug drawing shows: the last zones and untangling, held a second
	keepCollisionDebug() {
		const st = this.passStats, ids = this.pass.self.zoneIds;
		if (st && st.ccd.zoneIterations > 0 && ids && ids.some((z) => z >= 0)) { this.shownZones = Int32Array.from(ids); this.zonesHold = 60; }
		const u = this.pass.untangleDebug;
		if (u.cutEdges.length) { this.shownUntangle = u; this.untangleHold = 60; }
	}
	// the self-contacts in the solver (OGC's energy, #96; ClothMethod::
	// SelfContactEnergy): with self-collision and OGC's contact model on, the
	// pairs within twice the thickness on the way from 'start' to 'ahead', and
	// the displacement bounds at the start; runPass then leaves the
	// self-collision to the solver (CCD stays, if on). Else null.
	selfContactEnergy(start, ahead, h) {
		const c = ClothMethod.collision;
		this.selfInSolver = this.collides() && this.passReady && c.self && c.ogc;
		if (!this.selfInSolver) return null;
		const self = this.pass.self;
		self.thickness = c.thickness;
		// the pairs within reach that may be OGC's contacts within the substep (#91): OGC's sets, two edges kept with
		// their lines' closest points within OGC_EDGE_SLACK of the thickness of both; the solver takes OGC's contacts among them
		self.ogc = true;
		self.ogcEdgeSlack = collision.OGC_EDGE_SLACK * c.thickness;
		self.gather(start, ahead, c.thickness);
		self.ogcEdgeSlack = 0;
		if (!this.selfEnergy) this.selfEnergy = new collision.OgcContactEnergy();
		Object.assign(this.selfEnergy, { stiffness: c.ogcStiffness, radius: c.thickness, friction: c.selfFriction, frictionEpsilon: 0.01 * h });
		this.selfEnergy.build(self.mesh, self.ogcTopology, self.gathered);
		const gamma = 0.45;
		this.selfBounds = self.bounds(start, c.thickness + 10 * h / gamma, gamma);
		return this.selfEnergy;
	}
	// with them: the solver's positions q kept within the bounds from 'start'
	keepWithinBounds(start, q) {
		if (!this.selfInSolver || !this.selfBounds) return;
		for (let i = 0; i < this.selfBounds.length; i++) {
			const ex = q.x[i] - start.x[i], ey = q.y[i] - start.y[i], ez = q.z[i] - start.z[i], l = Math.hypot(ex, ey, ez), b = this.selfBounds[i];
			if (l > b && l > 0) { q.x[i] = start.x[i] + ex * b / l; q.y[i] = start.y[i] + ey * b / l; q.z[i] = start.z[i] + ez * b / l; }
		}
	}
	// XPBD's (ClothMethod::SelfContactConstraints): what its iterations do
	// after each, with the self-contacts in the solver: OGC's contacts as hard
	// constraints on q (OgcContactEnergy.project, Jacobi), then 'then' (the
	// predictive contacts, if any), then q within the bounds; else 'then'
	selfContactConstraints(start, q, then) {
		if (!this.selfInSolver) return then;
		const invMass = this.particles.invMass;
		return () => {
			const dx = this.selfEnergy.project(q, start, invMass);
			for (let i = 0; 3 * i < dx.length; i++) { q.x[i] += dx[3 * i]; q.y[i] += dx[3 * i + 1]; q.z[i] += dx[3 * i + 2]; }
			if (then) then();
			this.keepWithinBounds(start, q);
		};
	}
	// a position-based method's substep in a contact scene or with the pass
	// on, from 'start' to its end positions q, 'until' seconds into the step:
	// the held particles where they are then, the obstacles' contacts with
	// friction (none if the solver has its own: VBD), self-collision and CCD
	collideStep(start, until, h, q, obstacleFriction = true) {
		if (this.inContactScene()) this.contactScene.holdAt(this.sceneTime + until, q);
		this.runPass(start, q, h, obstacleFriction);
	}
	// predictive contacts (#34) for PBD, XPBD and SBD: after predicting q from
	// 'start', the held particles where they are at 'until', the obstacles'
	// contacts and the close pairs found at q; the hook it returns (the
	// solver's afterIteration) keeps them in each iteration. null when off.
	predictContacts(start, until, q) {
		if (!ClothMethod.collision.predictive || !this.usesPass() || !this.passReady) return null;
		if (this.inContactScene()) this.contactScene.holdAt(this.sceneTime + until, q);
		this.pass.selfCollision = this.collides() && ClothMethod.collision.self && !this.selfInSolver;		// in the solver: the obstacles only
		this.pass.thickness = ClothMethod.collision.thickness;
		const t0 = performance.now();
		this.pass.predict(start, q, (X, from, out) => { for (const k of this.sceneContacts(X, from)) out.push(k); });
		this.passMs += performance.now() - t0;
		const invMass = this.particles.invMass;
		return () => this.pass.constrain(q, invMass);
	}

	// a step: the scene's time and held particles, the force-based methods'
	// gathering ahead; the method's stepSolver(); their collision pass
	step(dt) {
		this.beforeStep(dt);
		this.stepSolver(dt);
		this.afterStep(dt);
	}
	beforeStep(dt) {
		this.passMs = 0;
		const p = this.particles, c = ClothMethod.collision;
		if (this.inContactScene()) {
			this.sceneTime = this.nextTime;
			this.nextTime += dt;
			if (!this.positionBased())
				this.contactScene.held.forEach((i, k) => this.movePinned(i, this.contactScene.heldPosition(k, this.sceneTime)));
		}
		// a force-based method's collision pass starts from here (afterStep)
		this.velocitySelf = false;
		this.frameStart = null;
		if (this.positionBased() || !this.collides() || !this.passReady) return;
		this.frameStart = { x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z) };
		// its self-collision: the pairs that may come within the thickness over
		// the step, on the straight paths the velocities and gravity give (with
		// the self-contacts in the implicit step, #96: those, in each substep)
		if (c.self && !(c.ogc && this.implicitContacts)) {
			const t0 = performance.now();
			Object.assign(this.pass, { thickness: c.thickness, selfFriction: c.selfFriction });
			this.pass.self.ogc = c.ogc;
			this.pass.gatherAhead(p, this.ahead(dt, dt));
			this.velocitySelf = true;
			this.substepCount = 0;
			this.passMs += performance.now() - t0;
		}
	}
	// where the velocities and gravity take the particles over 'span'
	// (Verlet's xl and h: its velocity (x - xl) / h)
	ahead(span, xl = null, h = 0) {
		const p = this.particles, fall = 0.5 * 9.81 * span * span;
		const a = (this.aheadX = this.aheadX && this.aheadX.x.length === p.n ? this.aheadX : { x: new Float64Array(p.n), y: new Float64Array(p.n), z: new Float64Array(p.n) });
		for (let i = 0; i < p.n; i++) {
			const vx = xl ? (p.x[i] - xl.x[i]) / h : p.vx[i], vy = xl ? (p.y[i] - xl.y[i]) / h : p.vy[i], vz = xl ? (p.z[i] - xl.z[i]) / h : p.vz[i];
			a.x[i] = p.x[i] + span * vx; a.y[i] = p.y[i] + span * vy - fall; a.z[i] = p.z[i] + span * vz;
		}
		return a;
	}
	afterStep(dt) {
		if (this.positionBased() || !this.frameStart) return;
		// the step's motion, from where the particles were before it to where
		// the integrator put them: the obstacles (their friction is the
		// integrator's own), the CCD (the self-collision was on the velocities)
		const p = this.particles, c = ClothMethod.collision;
		const q = { x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z) };
		const self = c.self;
		if (this.velocitySelf) c.self = false;
		this.runPass(this.frameStart, q, dt, false);
		c.self = self;
		if (this.velocitySelf && this.passStats) this.passStats.gathered = this.pass.self.gathered.length;
		this.applyCorrection(q, dt);
	}
	// the collision pass's correction (the positions moved to q over dt): the
	// velocities change by it too (Verlet moves its last positions instead)
	applyCorrection(q, dt) {
		const p = this.particles;
		for (let i = 0; i < p.n; i++) {
			const dx = q.x[i] - p.x[i], dy = q.y[i] - p.y[i], dz = q.z[i] - p.z[i];
			p.x[i] = q.x[i]; p.y[i] = q.y[i]; p.z[i] = q.z[i];
			if (p.invMass[i] > 0) { p.vx[i] += dx / dt; p.vy[i] += dy / dt; p.vz[i] += dz / dt; }
		}
	}
	// a force-based method's substep start: where the particles are (for
	// collideSelf), and every 'regather' substeps (and at least eight times a
	// frame) the close pairs gathered again, on the paths over twice that
	// A method with implicitContacts (implicit Euler, corotated FEM, meshless
	// cloth, IMEX, and as forces the explicit methods) and OGC's contact model
	// has its self-contacts in its step instead (#96, ClothMethod::SubstepStart):
	// substepStart returns them (else null; Verlet's velocities from xl), and
	// collideSelf keeps the particles within the displacement bounds, one cut
	// back moving at the velocity of the move it is left (Verlet's xl moved for it).
	substepStart(h, xl = null) {
		const p = this.particles, c = ClothMethod.collision;
		if (c.ogc && this.implicitContacts) {
			this.selfInSolver = false;
			if (!this.collides() || !this.passReady || !c.self) return null;
			const t0 = performance.now();
			this.subStart = { x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z) };
			const e = this.selfContactEnergy(this.subStart, this.ahead(h, xl, h), h);
			this.passMs += performance.now() - t0;
			return e;
		}
		if (!this.velocitySelf) return null;
		this.subStart = { x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z) };
		const perFrame = Math.round(1 / (60 * h)), every = Math.min(c.regather, Math.max(1, Math.floor(perFrame / 8)));
		if (c.regather > 0 && ++this.substepCount % every === 0) {
			const t0 = performance.now();
			this.pass.gatherAhead(p, this.ahead(2 * every * h));
			this.passMs += performance.now() - t0;
		}
		return null;
	}
	// with them, as forces (the explicit methods): every free particle's contact
	// forces at the positions and velocities now (OgcContactEnergy.addExplicit)
	// added to f (ClothMethod::AddContactForces)
	addContactForces(e, h, V, f) {
		if (!e) return;
		const p = this.particles;
		for (let i = 0; i < p.n; i++) {
			if (!(p.invMass[i] > 0)) continue;
			const r = e.addExplicit(i, p, V, h, p.mass[i]);
			if (r.count) { f.x[i] += r.f[0]; f.y[i] += r.f[1]; f.z[i] += r.f[2]; }
		}
	}
	// a force-based method's substep end, after the obstacles and the strain
	// limit: the gathered pairs stopped at the thickness by impulses on the
	// velocities. Verlet passes xl, its velocity being (x - xl) / h.
	collideSelf(h, xl = null) {
		if (this.selfInSolver && this.implicitContacts) {		// the self-contacts were in the step: the bounds
			const p = this.particles, S = this.subStart, b = this.selfBounds;
			if (!S || !b || b.length !== p.n) return;
			for (let i = 0; i < p.n; i++) {
				if (!(p.invMass[i] > 0)) continue;
				const ex = p.x[i] - S.x[i], ey = p.y[i] - S.y[i], ez = p.z[i] - S.z[i], l = Math.hypot(ex, ey, ez);
				if (l > b[i] && l > 0) {
					const k = b[i] / l;
					p.x[i] = S.x[i] + k * ex; p.y[i] = S.y[i] + k * ey; p.z[i] = S.z[i] + k * ez;
					p.vx[i] = k * ex / h; p.vy[i] = k * ey / h; p.vz[i] = k * ez / h;		// the move it is left
					if (xl) { xl.x[i] = p.x[i] - k * ex; xl.y[i] = p.y[i] - k * ey; xl.z[i] = p.z[i] - k * ez; }		// Verlet's velocity, the same
				}
			}
			return;
		}
		if (!this.velocitySelf || !this.subStart) return;
		const p = this.particles, t0 = performance.now();
		if (!xl) this.pass.applyVelocities(p, { x: p.vx, y: p.vy, z: p.vz }, p.invMass, h, this.subStart);
		else {
			const v = (this.verletV = this.verletV && this.verletV.x.length === p.n ? this.verletV : { x: new Float64Array(p.n), y: new Float64Array(p.n), z: new Float64Array(p.n) });
			for (let i = 0; i < p.n; i++) { v.x[i] = (p.x[i] - xl.x[i]) / h; v.y[i] = (p.y[i] - xl.y[i]) / h; v.z[i] = (p.z[i] - xl.z[i]) / h; }
			// (as the C++ app: the positions it moves carry the change into x - xl)
			this.pass.applyVelocities(p, v, p.invMass, h, this.subStart);
		}
		this.passMs += performance.now() - t0;
	}
	// a force-based method's held particles in a contact scene, after a
	// substep h ending 'until' seconds into the step: where they are then,
	// moving at their rate (Verlet's xl: where they are, at rest relative to it)
	holdSubstep(until, h, xl = null) {
		if (!this.inContactScene() || this.positionBased()) return;
		const p = this.particles, s = this.contactScene;
		if (xl) for (const i of s.held) { xl.x[i] = p.x[i]; xl.y[i] = p.y[i]; xl.z[i] = p.z[i]; }
		s.holdAt(this.sceneTime + until, p);
		s.held.forEach((i, k) => {
			const a = s.heldPosition(k, this.sceneTime + until), b = s.heldPosition(k, this.sceneTime + until + h);
			p.vx[i] = (b[0] - a[0]) / h; p.vy[i] = (b[1] - a[1]) / h; p.vz[i] = (b[2] - a[2]) / h;
		});
	}
	// after a substep h of a force-based method, 'until' seconds into the
	// step: in a contact scene the held particles, then the obstacles (pushed
	// out, the velocity slides along them with their friction, or stops); in
	// the 0.1 scene the ground, the ellipsoid and the still shape, hit(i, nx,
	// ny, nz) for each particle pushed out. Verlet passes xl.
	collideSubstep(until, h, hit, xl = null) {
		const p = this.particles, X = { x: p.x, y: p.y, z: p.z };
		if (!this.inContactScene()) { this.collideScene(X, hit); this.collideShape(X, hit); return; }
		this.holdSubstep(until, h, xl);
		for (const c of this.sceneContacts(X)) {
			collision.applyContactPosition(c, X, p.invMass);
			if (xl) collision.applyContactVerlet(c, X, xl, p.invMass, h);
			else collision.applyContactVelocity(c, { x: p.vx, y: p.vy, z: p.vz }, p.invMass);
		}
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
	softBody() { return !this.inContactScene() && this.canSimulateSoftBody() && (ClothMethod.scene.body === 'soft body (tetrahedra)' || !this.canSimulateCloth()); }
	// the distance between neighbouring particles at rest (m)
	spacing() {
		const sc = ClothMethod.scene;
		if (this.inContactScene()) return this.sceneSpacing;
		return this.softBody() ? ClothMethod.softBodyCell : sc.size / sc.quads;
	}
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
	// (and their CPU versions) do not collide with the still shapes.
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
		view.drawCloth(this.cloth, this.ellipsoid.transform, this.drag, this.dragTarget,
			this.inContactScene() ? { scene: this.contactScene, time: this.sceneTime } : null);
		// the air's velocity: an arrow half a metre above the middle of the held
		// edge (a contact scene: a metre above where the camera looks), 0.25 m per m/s
		if (ClothMethod.wind.on && ClothMethod.wind.arrow && this.hasWind() && view.drawArrow) {
			const at = this.inContactScene() ? this.contactScene.lookAt.map((c, k) => c + (k === 1 ? 1 : 0)) : [0, ClothMethod.scene.size + 1.5, 0];
			view.drawArrow(at, this.air.map((u) => 0.25 * u));
		}
		if (view.drawDebug) {
			const debug = this.collides() && this.passReady ? this.collisionDebug() : { lines: [], points: [] }, ogc = this.ogcViews();
			view.drawDebug({ lines: [...debug.lines, ...ogc.lines], points: [...debug.points, ...ogc.points] });
		}
	}
	// OGC's views (ClothMethod::DrawOgcViews), for any method: found where the
	// particles are now (a GPU method's read back) by the CPU's code: OGC's
	// contacts (a line from the one piece's closest point to the other's: a
	// triangle's inside blue, its edge green, its corner orange, two edges
	// magenta) and the displacement bounds (points from dark, 0, to bright, the largest)
	ogcViews() {
		const c = ClothMethod.collision, out = { lines: [], points: [] };
		if (!c.self || !c.ogc || !(c.showOgcContacts || c.showOgcBounds) || !this.cloth || !this.cloth.triangles) return out;
		this.readBack?.();
		const p = this.particles, X = { x: p.x, y: p.y, z: p.z };
		if (!this.ogcView || this.ogcView.n !== p.n) {
			const self = new collision.SelfCollision();
			self.init(this.cloth);
			this.ogcView = { n: p.n, self, energy: new collision.OgcContactEnergy() };
		}
		const { self, energy } = this.ogcView;
		self.thickness = c.thickness;
		if (c.showOgcContacts) {
			self.ogc = true;
			self.gather(X, X, c.thickness);
			energy.radius = c.thickness;
			energy.build(self.mesh, self.ogcTopology, self.gathered);
			const tint = [[0.2, 0.45, 1], [0.1, 0.85, 0.3], [1, 0.55, 0.1], [0.9, 0.2, 0.9]], by = [[], [], [], []];
			for (const { c: k, kind } of energy.contacts(X, X)) {
				const a = [0, 0, 0], b = [0, 0, 0];
				for (let m = 0; m < 4; m++) {
					const i = k.i[m], w = k.w[m], x = [p.x[i], p.y[i], p.z[i]];
					for (let d = 0; d < 3; d++) if (w > 0) a[d] += w * x[d]; else b[d] -= w * x[d];
				}
				by[kind].push(...a, ...b);
			}
			by.forEach((points, kind) => out.lines.push({ points, color: tint[kind] }));
		}
		if (c.showOgcBounds) {		// for a substep of the contact scenes (16 a frame) at 10 m/s
			const gamma = 0.45, h = 1 / 960, b = self.bounds(X, c.thickness + 10 * h / gamma, gamma);
			const largest = Math.max(0, ...b), shades = [[], [], [], [], []];
			for (let i = 0; i < p.n; i++) shades[largest > 0 ? Math.min(4, Math.floor(5 * b[i] / largest)) : 0].push(p.x[i], p.y[i], p.z[i]);
			shades.forEach((points, k) => { const f = k / 4; out.points.push({ points, color: [0.15 + 0.85 * f, 0.1 + 0.7 * f * f, 0.25 * (1 - f)] }); });
		}
		return out;
	}
	// the collision pass's debug drawing (main.js View.drawDebug): one level
	// of the BVH; the close pairs (yellow, between each pair's closest
	// points); each rigid impact zone in its colour (its particles and
	// edges); the untangling (the cut edges red, the regions that went
	// through orange, the particles moved back white); the last two held a
	// second after the step that had them
	collisionDebug() {
		const c = ClothMethod.collision, p = this.particles, mesh = this.pass.self.mesh, lines = [], points = [];
		const at = (out, i) => out.push(p.x[i], p.y[i], p.z[i]);
		const broad = this.pass.self.broadPhase;
		if (c.showBvh && broad instanceof collision.BvhBroadPhase && broad.triangles && broad.triangles.count) {
			const tree = broad.triangles, level = Math.min(c.bvhLevel, tree.depth), out = [];
			tree.forEachNode((B, o, depth, leaf) => { if (depth === level || (leaf && depth < level)) collision.appendBoxLines(B, o, out); });
			const t = tree.depth > 0 ? level / tree.depth : 0;
			lines.push({ points: out, color: [0.3 + 0.7 * t, 0.9 - 0.4 * t, 1 - 0.8 * t] });
		}
		if (c.showPairs) {
			const out = [];
			for (const g of this.pass.self.gathered) {
				const a = [0, 0, 0], b = [0, 0, 0];
				for (let k = 0; k < g.count; k++) {
					const i = g.i[k], w = g.w[k], x = [p.x[i], p.y[i], p.z[i]];
					for (let d = 0; d < 3; d++) if (w > 0) a[d] += w * x[d]; else b[d] -= w * x[d];
				}
				out.push(...a, ...b);
			}
			lines.push({ points: out, color: [1, 0.9, 0.2] });
		}
		if (c.showZones && this.zonesHold > 0 && this.shownZones && this.shownZones.length === p.n) {
			const palette = [[0.2, 0.9, 1], [1, 0.3, 0.9], [0.5, 1, 0.3], [1, 0.6, 0.1], [0.6, 0.5, 1], [1, 1, 0.4]], z = this.shownZones;
			for (let k = 0; k < 6; k++) {
				const pts = [], ln = [];
				for (let i = 0; i < p.n; i++) if (z[i] >= 0 && z[i] % 6 === k) at(pts, i);
				for (let e = 0; e < mesh.numEdges; e++) {
					const a = mesh.edges[2 * e], b = mesh.edges[2 * e + 1];
					if (z[a] >= 0 && z[a] === z[b] && z[a] % 6 === k) { at(ln, a); at(ln, b); }
				}
				points.push({ points: pts, color: palette[k] });
				lines.push({ points: ln, color: palette[k] });
			}
		}
		if (c.showUntangle && this.untangleHold > 0 && this.shownUntangle) {
			const u = this.shownUntangle, cut = [], through = [], moved = [];
			for (const e of u.cutEdges) { at(cut, mesh.edges[2 * e]); at(cut, mesh.edges[2 * e + 1]); }
			for (const i of u.through) at(through, i);
			for (const i of u.moved) at(moved, i);
			lines.push({ points: cut, color: [1, 0.15, 0.1] });
			points.push({ points: through, color: [1, 0.55, 0.1] }, { points: moved, color: [1, 1, 1] });
		}
		if (this.zonesHold > 0) this.zonesHold--;
		if (this.untangleHold > 0) this.untangleHold--;
		return { lines, points };
	}
}

// shared by all methods, so they can be compared; changing quads or gsm restarts.
// margin: the cloth keeps this fraction of the radius away from the ellipsoid,
// so its triangles do not cut into it between the particles.
// setup: 0 the 0.1 demos' scene; 1 to 5 a contact benchmark scene (#64)
// with its own obstacles and the quads and fabric here. Meshless FEM runs
// the 0.1 scene only.
ClothMethod.scene = { setup: 0, quads: 20, size: 4, gsm: 200, ellipsoid: true, contact: 'slide', friction: 0.2, margin: 0.05, shape: 'none',
	body: 'cloth', density: 15 };
ClothMethod.setups = ["the 0.1 demos' scene", ...CONTACT_SCENES.map((name, k) => `${k + 1} ${name}`)];
ClothMethod.lastViewSetup = 0;		// the scene the camera was last set for
ClothMethod.viewPending = false;
// The collision pass every CPU cloth method can turn on (the Collision
// panel), shared by all of them; the contact scenes turn self-collision and
// CCD on. regather: the force-based methods' close pairs gathered again
// every this many substeps, and at least eight times a frame (gathered once
// a step, they went stale over a hundred-odd substeps and a tightening twist
// crumpled). show*: the debug drawing.
// gpuBroadPhase: the GPU methods' self-collision broad phase (0 the box hash, 1 the linear BVH, #40);
// gpuBounds: the GPU methods' displacement bounds (Offset Geometric Contact, #95);
// ogc: the contact model, Offset Geometric Contact's sets (#96; the default, in every cloth method's solver but IPC's)
// or the proximity tests (CPU and GPU); showOgcContacts, showOgcBounds: OGC's views (ogcViews());
// ogcStiffness: OGC's contact energy's k (N/m), in the solvers that take it (VBD, AVBD)
ClothMethod.collision = { gpuBroadPhase: 1, gpuBounds: true, ogc: true, ogcStiffness: 1e4, showOgcContacts: false, showOgcBounds: false, self: false, ccd: false, thickness: 0.01, selfFriction: 0.3, iterations: 4, passes: 2, impactZones: true,
	predictive: true, untangle: true, regather: 8, broadPhase: 'BVH (refitted)', showBvh: false, bvhLevel: 3,
	showPairs: false, showZones: false, showUntangle: false };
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
		this.rateFollower = new core.SpringRateFollower();
	}
	initSolver() {
		this.springs = core.makeSprings(this.cloth, this.sceneSprings(this.stiffness));
		this.f = core.makeVecArray(this.particles.n);
		this.springsChanged();
	}
	// the springs changed: the substeps they need, for a method with a stable
	// step (stableStep(rates), the largest stable step for the springs' rates).
	// The spring damping kd is per spring, so per kg it grows as the particles
	// get lighter (as quads^2), and the stiffest modes need ever smaller steps.
	springsChanged() {
		if (!this.stableStep) return;
		this.rates = { ...this.rateFollower.start(this.particles, this.springs) };
		this.boundRequired = Math.max(1, Math.ceil(1 / 60 / (0.95 * core.explicitStableStep(core.springRateBound(this.particles, this.springs)))));
		this.required = this.requiredFor(this.rates);
		this.updateNote?.();
	}
	// the substeps the rates need; explicit Euler and midpoint (bounded()): from
	// core.springRateBound, which holds however the cloth folds (a corner
	// folding between two estimates blew them up in the funnel scene: their
	// region ends at h lambda = -2 on the real axis, nothing to spare)
	requiredFor(rates) {
		return this.bounded?.() ? this.boundRequired : Math.max(1, Math.ceil(1 / 60 / (0.95 * this.stableStep(rates))));
	}
	// once a step: the rates followed as the cloth folds (every few steps at
	// the current positions; a GPU method reads them back first, readPositions)
	followRates() {
		if (!this.stableStep || !this.springs || !this.rateFollower.tick()) return;
		this.readPositions?.();
		this.rates = { ...this.rateFollower.update(this.particles, this.springs) };
		this.required = this.requiredFor(this.rates);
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
		const rebuild = () => { this.springs = core.makeSprings(this.cloth, this.sceneSprings(this.stiffness)); this.springsChanged(); };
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
// Explicit Euler and midpoint take theirs from core.springRateBound
// (requiredFor).
export class ExplicitEuler extends MassSpringMethod {
	constructor() {
		super({ substeps: 48, damping: -1.25 });
		this.integrator = 'explicit Euler';
		this.stability = { plots: false };
		this.implicitContacts = true;		// OGC's forces, capped for the explicit step, with that contact model (#96)
	}
	stableStep(r) { return core.explicitStableStep(r); }
	bounded() { return this.integrator !== 'Runge-Kutta (RK4)'; }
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

	stepSolver(dt) {
		this.followRates();
		const substeps = this.effectiveSubsteps();
		const p = this.particles, mouse = this.mouse(), h = dt / substeps;
		const v = core.velocitiesOf(p);
		this.advanceWind(dt);
		let contacts = null;		// the self-contacts as forces (#96), or none
		const forces = () => { this.forces.external = this.windForces(); core.computeForces(p, v, this.springs, this.forces, mouse, this.f); this.addContactForces(contacts, h, v, this.f); };
		for (let s = 0; s < substeps; s++) {
			contacts = this.substepStart(h);
			forces();
			if (this.integrator === 'midpoint (RK2)') core.integrateMidpoint(p, this.f, h, forces);
			else if (this.integrator === 'Runge-Kutta (RK4)') core.integrateRK4(p, this.f, h, forces);
			else core.integrateExplicitEuler(p, this.f, h);
			this.collideSubstep((s + 1) * h, h, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
			if (this.strainLimit) core.limitStrain(p, this.springs, h, this.maxStretch);
			this.collideSelf(h);
		}
	}
	drawUI(folder) {
		folder.add(this, 'integrator', ['explicit Euler', 'midpoint (RK2)', 'Runge-Kutta (RK4)']).onChange(() => { this.required = this.requiredFor(this.rates); this.updateNote?.(); });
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
	bounded() { return false; }
	stabilityText() {
		return `The springs' rates: damping ${this.rates.damping.toFixed(0)} 1/s, stiffness ω = ${Math.sqrt(this.rates.stiffness).toFixed(0)} rad/s; ` +
			`h = 1/60 s / ${this.effectiveSubsteps()} substeps. Semi-implicit Euler is stable from ${this.required} substeps (5 % margin): ` +
			`the white squares inside the purple region. Explicit Euler would need ${Math.max(1, Math.ceil(1 / 60 / (0.95 * core.explicitStableStep(this.rates))))}.`;
	}
	get name() { return 'Semi-implicit Euler'; }
	get description() { return 'Mass-spring cloth, semi-implicit (symplectic) Euler: the new velocity moves the particles.'; }
	stepSolver(dt) {
		this.followRates();
		const substeps = this.effectiveSubsteps();
		const p = this.particles, mouse = this.mouse(), h = dt / substeps;
		const v = core.velocitiesOf(p);
		this.advanceWind(dt);
		for (let s = 0; s < substeps; s++) {
			const contacts = this.substepStart(h);		// the self-contacts as forces (#96), or none
			this.forces.external = this.windForces();
			core.computeForces(p, v, this.springs, this.forces, mouse, this.f);
			this.addContactForces(contacts, h, v, this.f);
			core.integrateSemiImplicitEuler(p, this.f, h);
			this.collideSubstep((s + 1) * h, h, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
			if (this.strainLimit) core.limitStrain(p, this.springs, h, this.maxStretch);
			this.collideSelf(h);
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
	constructor() {
		super({ substeps: 24, damping: -1.25, stiffness: { kdStruct: -0.25, kdShear: -0.25, kdBend: -0.25 } });
		this.implicitContacts = true;		// OGC's forces, capped for the explicit step, with that contact model (#96)
	}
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
	// the collision pass's correction over the step dt: its last positions
	// move by (1 - h / dt) of it, so that its velocity (x - x_last) / h
	// changes by delta / dt, as the other methods' does
	applyCorrection(q, dt) {
		const p = this.particles, xl = this.xLast, keep = 1 - this.lastH / dt;
		for (let i = 0; i < p.n; i++) {
			const dx = q.x[i] - p.x[i], dy = q.y[i] - p.y[i], dz = q.z[i] - p.z[i];
			p.x[i] = q.x[i]; p.y[i] = q.y[i]; p.z[i] = q.z[i];
			xl.x[i] += keep * dx; xl.y[i] += keep * dy; xl.z[i] += keep * dz;
		}
	}
	stepSolver(dt) {
		this.followRates();
		const substeps = this.effectiveSubsteps();
		const p = this.particles, mouse = this.mouse(), h = dt / substeps, xl = this.xLast;
		this.lastH = h;
		this.advanceWind(dt);
		for (let s = 0; s < substeps; s++) {
			const contacts = this.substepStart(h, xl);		// the self-contacts as forces (#96), or none
			core.verletVelocities(p, xl, h, this.v);
			this.forces.external = this.windForces(this.v);
			core.computeForces(p, this.v, this.springs, this.forces, mouse, this.f);
			this.addContactForces(contacts, h, this.v, this.f);
			core.integrateVerlet(p, xl, this.f, h);
			// Verlet keeps the velocity as x - x_last: the contact acts on that
			const hit = (i, nx, ny, nz) => {
				if (ClothMethod.scene.contact === 'stop (0.1 demos)') { xl.x[i] = p.x[i]; xl.y[i] = p.y[i]; xl.z[i] = p.z[i]; return; }
				const v = core.contactVelocity(p.x[i] - xl.x[i], p.y[i] - xl.y[i], p.z[i] - xl.z[i], nx, ny, nz, ClothMethod.scene.friction);
				xl.x[i] = p.x[i] - v[0]; xl.y[i] = p.y[i] - v[1]; xl.z[i] = p.z[i] - v[2];
			};
			this.collideSubstep((s + 1) * h, h, hit, xl);
			if (this.strainLimit) core.limitStrain(p, this.springs, h, this.maxStretch, false);
			this.collideSelf(h, xl);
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
		this.implicitContacts = true;		// OGC's energy in the implicit step, with that contact model (#96)
		this.derivatives = { colorBy: 'off', springs: 'structural + shear', autoRange: true, min: 0, max: 1000, plots: false };
	}
	initSolver() {
		// sixteen substeps in the contact scenes, two in the 0.1 scene: its
		// contacts are outside its solve, and with two the twisted ribbon's folds
		// were left to the CCD and the impact zones, which tore it
		this.sceneSubsteps(this, 'substeps', 16, 2);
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

	stepSolver(dt) {
		const p = this.particles, mouse = this.mouse(), h = dt / this.substeps;
		const v = core.velocitiesOf(p);
		this.advanceWind(dt);
		for (let s = 0; s < this.substeps; s++) {
			this.solver.selfContacts = this.substepStart(h);		// with OGC's contact model, the self-contacts in the step (#96)
			this.forces.external = this.windForces();
			core.computeForces(p, v, this.springs, this.forces, mouse, this.f);
			this.solver.step(p, this.springs, this.f, mouse, h);
			this.collideSubstep((s + 1) * h, h, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
			if (this.strainLimit) core.limitStrain(p, this.springs, h, this.maxStretch);
			this.collideSelf(h);
		}
	}
	drawUI(folder) {
		folder.add(this, 'substeps', 1, 32, 1);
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
		this.implicitContacts = true;		// OGC's energy, each particle's own block (#96)
	}
	get name() { return 'IMEX'; }
	get description() { return 'Mass-spring cloth, implicit-explicit (Desbrun, Schröder and Barr 1999): the forces filtered through one constant matrix, factored once, then the spurious rotation removed. Fast, not accurate under large deformation.'; }
	initSolver() {
		// the contact scenes hold the cloth or let it lie on obstacles: its
		// angular momentum is not conserved there, and the corrector, which
		// assumes a free cloth, took out the rotation the held ends drive (the
		// twisted ribbon ballooned). Off in them, on in the 0.1 scene; a choice
		// stays until the scene changes.
		if (this.inContactScene() !== !!this.correctorInScene) this.solver.correctRotation = !this.inContactScene();
		this.correctorInScene = this.inContactScene();
		// sixteen substeps in the contact scenes (eight in the 0.1 scene): the
		// filter treats folding like stretching, and with their light particles
		// (h^2 ks / m about 10 at eight) it held the cloth stiff as a card
		this.sceneSubsteps(this, 'substeps', 16, 8);
		super.initSolver();
	}
	// the springs changed: the filter A = M + h^2 L + h D depends on their ks and kd
	springsChanged() { this.solver.init(this.particles, this.springs, 1 / 60 / this.substeps); }
	stepSolver(dt) {
		const p = this.particles, mouse = this.mouse(), h = dt / this.substeps;
		const v = core.velocitiesOf(p);
		this.advanceWind(dt);
		for (let s = 0; s < this.substeps; s++) {
			this.solver.selfContacts = this.substepStart(h);		// with OGC's contact model, the self-contacts in the step (#96)
			this.forces.external = this.windForces();
			core.computeForces(p, v, this.springs, this.forces, mouse, this.f);
			this.solver.step(p, this.f, h);		// builds the filter again when h or the pinned particles changed
			this.collideSubstep((s + 1) * h, h, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
			if (this.strainLimit) core.limitStrain(p, this.springs, h, this.maxStretch);
			this.collideSelf(h);
		}
		if (this.updateInfo) this.updateInfo();
	}
	drawUI(folder) {
		folder.add(this, 'substeps', 1, 200, 1);
		folder.add(this.solver, 'correctRotation').name('angular momentum correction');
		folder.add(this.solver, 'implicitDamping').name('implicit damping');
		const info = document.createElement('div');
		info.className = 'note';
		folder.$children.appendChild(info);
		this.updateInfo = () => {
			const f = this.solver.filter;
			info.textContent = (f ? `filter: ${f.n} × ${f.n}, bandwidth ${f.bw}, factored once for h = 1/${Math.round(1 / this.solver.h)} s; ` +
				`rotation removed, last substep: ${this.solver.lastCorrection.toPrecision(2)} rad/s. ` : '') +
				'Implicit damping (on): the springs\' damping applied exactly along each spring, stable with light particles; off: explicit, as the 0.1 demo. ' +
				'Fast, not accurate under large deformation: the filter is the rest shape\'s, the same in every direction ' +
				'(for a twisted ribbon: implicit Euler, IPC).';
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
		this.implicitContacts = true;		// OGC's energy in the implicit step, with that contact model (#96)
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
		// sixteen substeps in the contact scenes (its contacts are outside its solve)
		if (!this.softBody()) this.sceneSubsteps(this.clothMaterial, 'substeps', 16, 4);
		const m = this.material();
		if (this.softBody()) this.solver.initTets(this.cloth, m.young, m.poisson);
		else this.solver.initTriangles(this.cloth, m.young, m.poisson, this.sceneBending(this.bend.ks), this.sceneBending(this.bend.kd));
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
	stepSolver(dt) {
		const p = this.particles, m = this.material(), h = dt / m.substeps, sv = this.solver;
		sv.massDamping = m.massDamping; sv.stiffnessDamping = m.stiffnessDamping;
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, ...this.mouseSpring };
		this.advanceWind(dt);
		for (let s = 0; s < m.substeps; s++) {
			sv.selfContacts = this.substepStart(h);		// with OGC's contact model, the self-contacts in the step (#96)
			sv.step(p, [0, this.gravity, 0], mouse, h, this.windForces());
			this.collideSubstep((s + 1) * h, h, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
			this.collideSelf(h);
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
	canCollide() { return false; }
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

// The meshless cloth (#90; core.MeshlessCloth, opencloth::MeshlessCloth in
// C++), after Yuan, Chen and Gagalowicz, "Meshless Virtual Cloth" (MIRAGE
// 2009): a Kirchhoff-Love thin shell interpolated by radial basis functions
// with a quadratic polynomial in the cloth's (u, v) plane, corotated by each
// node's rotation; implicit Euler with conjugate gradients. Cloth only.
export class MeshlessCloth extends ClothMethod {
	constructor() {
		super();
		this.solver = new core.MeshlessCloth();
		this.implicitContacts = true;		// OGC's energy in the implicit step, with that contact model (#96)
		// the Corotated FEM cloth's membrane, 1 mm thick for bending, two substeps
		this.material = { substeps: 2, young: 1000, thicknessMm: 1, poisson: 0.3, support: 2.5, massDamping: 0.5, stiffnessDamping: 0 };
		this.gravity = -9.81;
		this.mouseSpring = { ks: 200, kd: -1, maxForce: 100 };
	}
	get name() { return 'Meshless Cloth'; }
	get description() {
		return 'Meshless cloth (Yuan et al. 2009): a Kirchhoff-Love thin shell interpolated by radial basis functions with a quadratic polynomial in the ' +
			'cloth\'s (u, v) plane, its stiffness from each node\'s sub-domain (MLPG), corotated by each node\'s rotation; implicit Euler with conjugate gradients.';
	}
	canSimulateSoftBody() { return false; }		// a shell: Meshless FEM has the soft body
	initSolver() {
		// sixteen substeps in the contact scenes (its contacts are outside its solve)
		this.sceneSubsteps(this.material, 'substeps', 16, 2);
		const m = this.material, sv = this.solver, s = this.inContactScene() ? this.contactScene : null;
		sv.young = m.young;
		sv.thickness = m.thicknessMm * 0.001 * Math.sqrt(this.sceneBending(1));		// a contact scene's softer bending: D goes as t^2
		sv.poisson = m.poisson;
		sv.support = m.support;
		const columns = s ? s.columns : ClothMethod.scene.quads + 1, rows = s ? s.rows : ClothMethod.scene.quads + 1;
		sv.init(this.particles, columns, rows, this.spacing());
	}
	stepSolver(dt) {
		const p = this.particles, m = this.material, h = dt / m.substeps, sv = this.solver;
		sv.massDamping = m.massDamping; sv.stiffnessDamping = m.stiffnessDamping;
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, ...this.mouseSpring };
		this.advanceWind(dt);
		for (let s = 0; s < m.substeps; s++) {
			sv.selfContacts = this.substepStart(h);		// with OGC's contact model, the self-contacts in the step (#96)
			sv.step(p, [0, this.gravity, 0], mouse, h, this.windForces());
			this.collideSubstep((s + 1) * h, h, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
			this.collideSelf(h);
		}
		if (this.updateInfo) this.updateInfo();
	}
	drawUI(folder) {
		const m = this.material, rebuild = () => this.initSolver();
		folder.add(m, 'substeps', 1, 20, 1);
		folder.add(m, 'young', 10, 1e5).name("Young's modulus × thickness (N/m)").onFinishChange(rebuild);
		folder.add(m, 'thicknessMm', 0.05, 10, 0.01).name('thickness (mm, bending)').onFinishChange(rebuild);
		folder.add(m, 'poisson', 0, 0.49, 0.01).name("Poisson's ratio").onFinishChange(rebuild);
		folder.add(m, 'support', 1.5, 4, 0.1).name('support (spacings)').onFinishChange(rebuild);
		folder.add(m, 'massDamping', 0, 10, 0.01).name('mass damping (1/s)');
		folder.add(m, 'stiffnessDamping', 0, 0.1, 0.0001).name('stiffness damping (s)');
		folder.add(this.solver, 'corotated');
		folder.add(this.solver, 'maxIterations', 1, 1000, 1).name('CG iterations (max)');
		folder.add(this.solver, 'tolerance', 1e-6, 0.1).name('CG tolerance');
		folder.add(this, 'gravity', -20, 0, 0.01).name('gravity (m/s²)');
		const info = document.createElement('div');
		info.className = 'note';
		folder.$children.appendChild(info);
		this.updateInfo = () => { info.textContent = `${this.solver.pattern ? this.solver.pattern.col.length : 0} blocks in K; ${this.solver.iterations} CG iterations last step. The thickness sets the bending stiffness D = E t³ / (12 (1 − ν²)). Corotated off: linear, which treats a rotation as a deformation.`; };
		this.updateInfo();
	}
}

// The CPU version of the GPU Meshless Cloth method (gpu_method.js, #90): the
// Meshless Cloth method's shell and material, stepped as the GPU steps them
// (core.MeshlessCloth.stepGpu: the forces and products gathered from each
// particle's cells, plain conjugate gradients, always gpuIterations of them),
// then the obstacles with the scene's friction. The 0.1 scene only.
export class GpuMeshlessClothReference extends MeshlessCloth {
	constructor() {
		super();
		this.material.iterations = 50;		// 25 in a contact scene (the GPU method's)
	}
	get name() { return 'GPU Meshless Cloth (CPU reference)'; }
	get description() { return 'The meshless Kirchhoff-Love shell (Yuan et al. 2009) as fragment shaders compute it: each particle gathering its cells\' R K R^T, plain conjugate gradients with a fixed number of iterations.'; }
	canRunContactScenes() { return false; }
	canCollide() { return false; }
	hasWind() { return false; }		// not in the shaders yet
	dragState() { return this.drag !== -1 ? { index: this.drag, target: this.dragTarget } : { index: -1, target: [0, 0, 0] }; }
	movePinned() {}		// a dragged pinned particle follows the mouse in the solver's step
	syncSolver() {
		const m = this.material, sv = this.solver, sc = ClothMethod.scene;
		sv.massDamping = m.massDamping; sv.stiffnessDamping = m.stiffnessDamping;
		sv.gpuIterations = m.iterations;
		sv.friction = sc.contact === 'slide' ? sc.friction : 1;		// "stop": no sliding
	}
	step(dt) {
		this.syncSolver();
		const h = dt / this.material.substeps, drag = this.dragState();
		for (let s = 0; s < this.material.substeps; s++)
			this.solver.stepGpu(this.particles, [0, this.gravity, 0], this.mouseSpring, h, drag, (x) => this.collideScene(x, () => {}));
	}
}

// ---------------------------------------------------------------- position based dynamics


// The CPU version of the GPU Meshless FEM method (gpu_method.js, #81): the
// Meshless FEM method's phyxels and material, stepped as the GPU steps them
// (core.ListMeshlessFem: the forces gathered from index lists), the
// obstacles pushing the phyxels out with the scene's friction.
export class GpuMeshlessFemReference extends MeshlessFem {
	constructor() {
		super();
		this.twin = new core.ListMeshlessFem();
	}
	get name() { return 'GPU Meshless FEM (CPU reference)'; }
	get description() { return 'Meshless finite elements (Mueller et al. 2004) as fragment shaders compute them: each phyxel\'s F from its neighbours\' list, each particle gathering its forces from its holders\' list; leapfrog steps.'; }
	canRunContactScenes() { return false; }
	hasWind() { return false; }
	initSolver() {
		super.initSolver();
		this.twin.init(this.solver, this.particles);
	}
	syncSolver() { this.settings(); }		// before each step (gpu_method.js)
	settings() {
		super.settings();
		const m = this.material, t = this.twin;
		Object.assign(t, { young: m.young, poisson: m.poisson, volumeStiffness: m.volumeStiffness, damping: 0, massDamping: m.massDamping,
			friction: ClothMethod.scene.friction });
	}
	step(dt) {
		const p = this.particles, substeps = this.effectiveSubsteps(), h = dt / substeps;
		this.settings();
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, ...this.mouseSpring };
		for (let s = 0; s < substeps; s++) this.twin.step(p, [0, this.gravity, 0], mouse, h, (x) => this.collideScene(x, () => {}));
	}
	render(view) { ClothMethod.prototype.render.call(this, view); }		// no phyxel view
	get displayTitle() { return null; }
	drawDisplayUI() {}
}
export class Pbd extends ClothMethod {
	constructor() {
		super();
		this.solver = new core.PbdSolver();
		this.substeps = 1;
		this.kStretch = 1;
		this.kBend = 0.5;
		this.kMouse = 0.5;		// fraction of the distance to the mouse closed per step
		// XPBD's springs instead of the demo's constraints (the contact scenes' default)
		this.constraints = "PBD's (distance + triangle bending)";
		this.stiffness = { ksStruct: 500, kdStruct: -0.25, ksShear: 500, kdShear: -0.25, ksBend: 600, kdBend: -0.25 };
	}
	get name() { return 'PBD'; }
	get description() { return 'Position based dynamics: distance and triangle bending constraints, solved by projection, iteration after iteration.'; }
	positionBased() { return true; }
	springs() { return this.constraints !== "PBD's (distance + triangle bending)"; }

	// the contact scenes: ten substeps, XPBD's springs (the cloth as soft as
	// XPBD's there) and no velocity damping (#38); the 0.1 scene: the demo's
	// constraints and damping. A choice stays until the scene changes.
	initSolver() {
		const was = !!this.substepsInScene;
		this.sceneSubsteps(this, 'substeps');
		if (was !== this.substepsInScene) {
			this.constraints = this.substepsInScene ? "XPBD's springs (N/m)" : "PBD's (distance + triangle bending)";
			this.solver.velocityDamping = this.sceneVelocityDamping();
		}
		if (this.springs()) {
			this.springH = 1 / 60 / this.substeps;
			this.springIterations = this.solver.iterations;
			this.solver.initSprings(this.cloth, core.makeSprings(this.cloth, this.sceneSprings(this.stiffness)), this.springH);
		} else this.solver.init(this.cloth, this.kStretch, this.sceneBending(this.kBend));
	}
	stepSolver(dt) {
		const p = this.particles, h = dt / this.substeps, q = () => this.solver.predicted;
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, kPrime: core.iterationStiffness(this.kMouse, this.solver.iterations) };
		// XPBD's springs: their stiffness for this step
		if (this.springs() && (h !== this.springH || this.solver.iterations !== this.springIterations)) {
			this.solver.setSpringStiffness(p, h);
			this.springH = h;
			this.springIterations = this.solver.iterations;
		}
		this.advanceWind(dt);
		for (let s = 0; s < this.substeps; s++) {
			this.solver.predict(p, h, this.windForces());
			if (this.usesPass()) {
				// predictive contacts (#34), the ground the collision pass's (with its
				// friction), then the obstacles, self-collision and CCD on the end positions
				const start = { x: p.x, y: p.y, z: p.z };
				// with OGC's contact model the self-contacts as hard constraints after each iteration (#96), as XPBD's
				this.selfContactEnergy(start, q(), h);
				this.solver.afterIteration = this.selfContactConstraints(start, q(), this.predictContacts(start, (s + 1) * h, q()));
				this.solver.project(p, mouse, -1e30);
				this.solver.afterIteration = null;
				this.collideStep(start, (s + 1) * h, h, q());
				this.solver.finish(p, h);
				continue;
			}
			this.solver.project(p, mouse, 0);
			// PBD takes the velocities from the positions in finish(), so a
			// particle pushed out slides along the surface whatever is set here
			if (ClothMethod.scene.ellipsoid)
				core.collideEllipsoid(this.ellipsoid.transform, this.ellipsoid.inverse, q(), p.n,
				                      (i) => { p.vx[i] = p.vy[i] = p.vz[i] = 0; }, 1 + ClothMethod.scene.margin);
			this.collideShape(q(), () => {}, { x: p.x, y: p.y, z: p.z });
			this.solver.finish(p, h);
		}
	}
	drawUI(folder) {
		const update = () => { if (this.springs()) this.springIterations = -1; else this.solver.setStiffness(this.kStretch, this.sceneBending(this.kBend)); };
		folder.add(this.solver, 'iterations', 1, 100, 1).onChange(update);
		folder.add(this, 'substeps', 1, 20, 1);
		folder.add(this, 'constraints', ["PBD's (distance + triangle bending)", "XPBD's springs (N/m)"]).onChange(() => { this.init(); if (this.rebuildUI) this.rebuildUI(); });
		if (this.springs()) {
			const k = this.stiffness, f = folder.addFolder('Springs: ks (N/m)'), rebuild = () => this.initSolver();
			f.add(k, 'ksStruct', 10, 5000, 1).name('ks structural').onChange(rebuild);
			f.add(k, 'ksShear', 10, 5000, 1).name('ks shear').onChange(rebuild);
			f.add(k, 'ksBend', 10, 5000, 1).name('ks bend').onChange(rebuild);
		} else {
			folder.add(this, 'kStretch', 0, 1, 0.001).name('stretch stiffness').onChange(update);
			folder.add(this, 'kBend', 0, 1, 0.001).name('bending stiffness').onChange(update);
		}
		folder.add(this.solver, 'velocityDamping', 0.9, 1, 0.001).name('velocity damping');
		folder.add(this.solver, 'kDamp', 0, 0.1, 0.00001).name('rigid-motion damping');
		folder.add(this.solver.gravity, '1', -20, 0, 0.01).name('gravity (m/s²)');
		folder.add(this, 'kMouse', 0, 1, 0.01).name('mouse stiffness');
	}
}

// ---------------------------------------------------------------- XPBD
// The C++ app's "XPBD" (#31, core.XpbdSolver): the mass-spring methods' springs
// as constraints with their real stiffness (compliance 1/ks), small steps of
// few iterations, optionally PBD's triangle bending; the collision pass in
// each substep, with predictive contacts.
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
		this.stretch = 0;
	}
	positionBased() { return true; }
	get name() { return 'XPBD'; }
	get description() { return 'Extended position based dynamics (Macklin et al. 2016): the springs as constraints with their real stiffness (compliance 1/k) and Lagrange multipliers; small steps of few iterations (Macklin et al. 2019).'; }
	buildConstraints() {
		const k = this.sceneSprings(this.stiffness), triangle = this.bending !== 'bending springs';
		if (triangle) k.ksBend = 0;
		this.springs = core.makeSprings(this.cloth, k);		// also for the tests' spring energy
		this.solver.init(this.springs);
		if (triangle && this.cloth.bendingRest.length) this.solver.addTriangleBending(this.cloth, this.sceneBending(this.kTriangleBend), this.betaTriangleBend);
	}
	initSolver() { this.buildConstraints(); }
	stepSolver(dt) {
		const p = this.particles, h = dt / this.substeps, sv = this.solver;
		sv.iterations = this.iterations;
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, ...this.mouseSpring };
		this.advanceWind(dt);
		for (let s = 0; s < this.substeps; s++) {
			sv.predict(p, h, this.windForces());
			if (this.usesPass()) {
				// predictive contacts, the ground the collision pass's (with its friction);
				// with OGC's contact model the self-contacts as constraints in the
				// iterations (#96), the pairs on the paths to the prediction
				const start = { x: p.x, y: p.y, z: p.z };
				this.selfContactEnergy(start, sv.predicted, h);
				sv.afterIteration = this.selfContactConstraints(start, sv.predicted, this.predictContacts(start, (s + 1) * h, sv.predicted));
				sv.project(p, mouse, null, h);
				sv.afterIteration = null;
				this.collideStep(start, (s + 1) * h, h, sv.predicted);
				sv.finish(p, h);
				continue;
			}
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
	positionBased() { return true; }
	// the stiffness, the shear and the bending softened in a contact scene
	stiffness() { return { ...this.k, shearUV: this.sceneShear(this.k.shearUV), bend: this.sceneBending(this.k.bend) }; }
	initSolver() {
		// ten substeps and no velocity damping in the contact scenes (#38), as PBD
		const was = !!this.substepsInScene;
		this.sceneSubsteps(this, 'substeps');
		if (was !== this.substepsInScene) this.solver.pbd.velocityDamping = this.sceneVelocityDamping();
		this.solver.init(this.cloth, this.stiffness());
	}
	stepSolver(dt) {
		const p = this.particles, h = dt / this.substeps, sv = this.solver;
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, kPrime: core.iterationStiffness(this.kMouse, sv.iterations) };
		this.advanceWind(dt);
		for (let s = 0; s < this.substeps; s++) {
			sv.predict(p, h, this.windForces());
			if (this.usesPass()) {
				const start = { x: p.x, y: p.y, z: p.z };
				// with OGC's contact model the self-contacts as hard constraints after each iteration (#96), as XPBD's
				this.selfContactEnergy(start, sv.predicted, h);
				sv.afterIteration = this.selfContactConstraints(start, sv.predicted, this.predictContacts(start, (s + 1) * h, sv.predicted));
				sv.project(p, mouse, -1e30);		// the ground is the collision pass's, with its friction
				sv.afterIteration = null;
				this.collideStep(start, (s + 1) * h, h, sv.predicted);
				sv.finish(p, h);
				continue;
			}
			sv.project(p, mouse, 0);
			const q = sv.predicted;
			if (ClothMethod.scene.ellipsoid)
				core.collideEllipsoid(this.ellipsoid.transform, this.ellipsoid.inverse, q, p.n, () => {}, 1 + ClothMethod.scene.margin);
			this.collideShape(q, () => {}, { x: p.x, y: p.y, z: p.z });
			sv.finish(p, h);
		}
	}
	drawUI(folder) {
		const sv = this.solver, update = () => sv.setStiffness(this.stiffness()), body = this.softBody(), k = this.k;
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
		this.showColours = false;
		this.stretch = 0;
	}
	get name() { return this.augmented ? 'AVBD' : 'VBD'; }
	positionBased() { return true; }
	get description() {
		if (this.augmented) return 'Augmented vertex block descent (Giles et al. 2025): VBD with an augmented Lagrangian, so that springs can be hard (an inextensible cloth), stiff springs converge, and contacts are hard with Coulomb friction.';
		return 'Vertex block descent (Chen et al. 2024): implicit Euler\'s step as the minimum of the incremental potential, one particle at a time by a Newton step on its 3 x 3 block, the particles coloured to be independent.';
	}
	initSolver() {
		const p = this.particles;
		this.rest = { ...this.cloth, particles: { ...p, x: p.x.slice(), y: p.y.slice(), z: p.z.slice() } };	// the cloth as it was made
		this.build();
	}
	// the energies, from the rest shape; keeps the positions
	build() {
		const sv = this.solver, rest = this.rest;
		sv.clear();
		if (this.material === 'mass-spring (the springs)') {
			this.springs = core.makeSprings(rest, this.sceneSprings(this.stiffness));
			sv.addSprings(this.springs);
			// AVBD: the edges' springs hard (an inextensible cloth), the bending ones ramped
			if (this.augmented && this.inextensible) for (let e = 0; e < rest.edgeRest.length; e++) sv.springs[e].hard = true;
		} else if (this.softBody()) {
			this.springs = null;
			sv.addTets(rest, core.lameFromYoung(this.body.young, this.body.poisson), this.body.beta);
		} else {
			const m = this.clothMaterial;
			sv.addTriangles(rest, core.lameFromYoung(m.young, m.poisson, true), m.beta);
			const kb = this.sceneBending(this.ksBend), all = core.makeSprings(rest, { ksStruct: 0, kdStruct: 0, ksShear: 0, kdShear: 0, ksBend: kb, kdBend: -m.beta * kb });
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
	stepSolver(dt) {
		const p = this.particles, h = dt / this.substeps, sv = this.solver;
		sv.iterations = this.iterations;
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, ...this.mouseSpring };
		this.advanceWind(dt);
		for (let s = 0; s < this.substeps; s++) {
			sv.predict(p, h, this.windForces());
			const start = { x: p.x, y: p.y, z: p.z };
			if (this.usesPass()) {
				// the obstacles' contacts at the inertia y, as penalty energies with
				// their friction; then the collision pass without the obstacles'
				// friction (the solve has its own)
				sv.contacts = this.sceneContacts(sv.y, start).map((c) => ({ i: c.i[0], n: c.n, target: c.target, friction: c.friction, stop: !!c.stop, velocity: c.velocity }));
				// the self-contacts as OGC's energy in the solve, with that contact model (#96)
				sv.selfContacts = this.selfContactEnergy(start, sv.y, h);
				sv.solve(p, mouse, h);
				this.keepWithinBounds(start, sv.positions);
				this.collideStep(start, (s + 1) * h, h, sv.positions, false);
				sv.finish(p, h);
				continue;
			}
			sv.contacts = this.contactsAt(sv.y, start);
			sv.solve(p, mouse, h);
			// what is still inside goes onto the surface, found where it is now
			const q = sv.positions;
			this.collideScene(q, () => {});
			this.collideShape(q, () => {}, start);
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
		this.stretch = 0;
	}
	get name() { return 'PD'; }
	positionBased() { return true; }
	get description() { return 'Projective dynamics (Liu et al. 2013, Bouaziz et al. 2014): implicit Euler\'s step by local projections (each spring to its rest length, each element to a rotation) and a global solve with one matrix, factored once.'; }
	initSolver() {
		const p = this.particles;
		this.rest = { ...this.cloth, particles: { ...p, x: p.x.slice(), y: p.y.slice(), z: p.z.slice() } };
		this.build();
	}
	build() {
		const sv = this.solver, rest = this.rest;
		sv.clear();
		this.springs = null;
		if (this.material === 'mass-spring (the springs)') {
			this.springs = core.makeSprings(rest, this.sceneSprings(this.stiffness));
			sv.addSprings(this.springs);
		} else if (this.softBody()) {
			sv.addTets(rest, core.lameFromYoung(this.body.young, this.body.poisson).mu);
		} else {
			const m = this.clothMaterial;
			sv.addTriangles(rest, core.lameFromYoung(m.young, m.poisson, true).mu);
			sv.addSprings(core.makeSprings(rest, { ksStruct: 0, kdStruct: 0, ksShear: 0, kdShear: 0, ksBend: this.sceneBending(this.ksBend), kdBend: 0 }));
		}
	}
	stepSolver(dt) {
		const p = this.particles, h = dt / this.substeps, sv = this.solver;
		sv.iterations = this.iterations;
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, ...this.mouseSpring };
		this.advanceWind(dt);
		for (let s = 0; s < this.substeps; s++) {
			sv.predict(p, h, this.windForces(), mouse.index !== -1 ? mouse : null);
			// with OGC's contact model the self-contacts as projective terms in the solve (#96): the pairs on the
			// paths to y, the bounds at the start, kept after each iteration
			const from = { x: p.x, y: p.y, z: p.z };
			sv.selfContacts = this.selfContactEnergy(from, sv.y, h);
			sv.afterIteration = sv.selfContacts ? () => this.keepWithinBounds(from, sv.positions) : null;
			sv.solve(p);
			if (this.usesPass()) {
				this.collideStep({ x: p.x, y: p.y, z: p.z }, (s + 1) * h, h, sv.positions);
				sv.finish(p, h);
				continue;
			}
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
		this.strain = 0; this.perStep = 0; this.halvings = 0;
		this.showForces = false;
	}
	get name() { return 'ESIC'; }
	positionBased() { return true; }
	get description() { return 'Efficient simulation of inextensible cloth (Goldenthal et al. 2007): the warp and weft edges are constraints, kept within the permissible strain by fast projection, a few Newton steps of one sparse solve each.'; }
	canSimulateSoftBody() { return false; }
	get springs() { return this.solver.springs; }		// the soft springs (the tests' energy)
	initSolver() {
		this.build();
	}
	build() {
		this.solver.clear();
		this.solver.addCloth(this.cloth, this.sceneSprings(this.stiffness));
		this.required = Math.max(1, Math.ceil((1 / 60) / (0.95 * core.semiImplicitStableStep(core.maxSpringRates(this.particles, this.solver.springs)))));
	}
	stepSolver(dt) {
		const p = this.particles, h = dt / this.substeps, sv = this.solver;
		sv.tolerance = this.tolerance;
		sv.implicit = this.integrator === 'implicit Euler';
		const mouse = { index: this.mouseIndex(), target: this.dragTarget, ...this.mouseSpring };
		this.advanceWind(dt);
		let strain = 0, iterations = 0, steps = 0, halvings = 0, until = 0;		// until: the end of each part the solver takes (it halves steps)
		const contacts = (p0, q, hh) => {
			strain = Math.max(strain, sv.maxStrain(q));
			until += hh;
			if (this.usesPass()) {
				// with OGC's contact model the self-contacts here (#96): fast projection solves for velocities, so
				// not in its iterations; OGC's contacts as hard constraints on the projected positions, ten Jacobi
				// passes each kept within the bounds from the start (ClothMethod's Esic: kSelfIterations)
				const start = { x: p0.x, y: p0.y, z: p0.z };
				this.selfContactEnergy(start, q, hh);
				const project = this.selfContactConstraints(start, q, null);
				if (project) for (let k = 0; k < 10; k++) project();
				this.collideStep(start, until, hh, q);
				return;
			}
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

// ---------------------------------------------------------------- incremental potential contact
// The C++ app's "IPC" (#66, ipc.js, Li et al. 2020; C-IPC, Li et al. 2021):
// implicit Euler's step as the minimum of the incremental potential with a
// barrier on every contact, by Newton's method and a line search that never
// lets the cloth pass through itself. The springs are its elasticity (the
// mass-spring methods' and XPBD's); the ground, the contact scenes' spheres
// (spinning) and funnel, the 0.1 scene's ellipsoid and table are the
// barrier's, with lagged friction (the torus, a distance field, is pushed
// out after the step). Its contacts are its own: no collision pass.
export class Ipc extends ClothMethod {
	constructor() {
		super();
		this.solver = new IpcSolver();
		this.substeps = 2;
		this.stiffness = { ksStruct: 500, kdStruct: 0, ksShear: 500, kdShear: 0, ksBend: 600, kdBend: 0 };
		this.mouseSpring = { ks: 200, kd: -1, maxForce: 100 };
		this.stats = { newton: 0, cg: 0, contacts: 0, minDistance: 0, minStep: 1, converged: true };
		this.newton = 0; this.cg = 0; this.converged = true; this.ms = 0;
	}
	get name() { return 'IPC'; }
	get description() {
		return 'Incremental potential contact (Li et al. 2020): implicit Euler\'s step as the minimum of the incremental potential with a barrier on every contact, ' +
			'by Newton\'s method and a line search that never lets the cloth pass through itself.';
	}
	canSimulateSoftBody() { return false; }
	positionBased() { return true; }
	canCollide() { return false; }		// its contacts are its own: the collision pass is not run for it
	get springs() { return this.solver.springs; }		// (the tests' spring energy)
	initSolver() { this.build(); }
	build() { this.solver.init(this.cloth, core.makeSprings(this.cloth, this.sceneSprings(this.stiffness))); }
	stepSolver(dt) {
		const t0 = performance.now(), p = this.particles, sv = this.solver, sc = ClothMethod.scene, h = dt / this.substeps;
		this.advanceWind(dt);
		// the obstacles the barrier keeps off
		const cs = this.inContactScene() ? this.contactScene : null;
		sv.ground = cs ? cs.ground.height : 0;
		sv.groundFriction = cs ? cs.ground.friction : 0;
		sv.spheres = cs && cs.sphere ? [{ centre: cs.centre, radius: cs.radius + cs.offset, omega: [0, 0, 0], friction: cs.friction }] : [];
		sv.ellipsoids = !cs && sc.ellipsoid ? [{ inverse: this.ellipsoid.inverse, radius: 1 + sc.margin, friction: sc.friction }] : [];
		const shapes = sceneShapes();
		if (cs && cs.funnel) sv.setMesh(cs.funnel, cs.friction);
		else if (!cs && sc.shape === shapes.names[1]) sv.setMesh(shapes.tableMesh, sc.friction);
		else sv.setMesh(null, 0);
		const pushOut = !cs && sc.shape === shapes.names[2];		// the torus, a distance field
		this.newton = this.cg = 0;
		this.converged = true;
		for (let s = 0; s < this.substeps; s++) {
			const until = (s + 1) * h;
			if (sv.spheres.length) sv.spheres[0].omega = [0, cs.sphereSpin(this.sceneTime + until - h / 2), 0];
			if (cs) cs.holdAt(this.sceneTime + until, p);		// the held particles where they are at the substep's end
			// the wind and the mouse's spring as external forces
			let external = this.windForces();
			const m = this.mouseIndex();
			if (m >= 0) {
				const f = (this.forcesMouse = this.forcesMouse && this.forcesMouse.x.length === p.n ? this.forcesMouse : core.makeVecArray(p.n));
				if (external) { f.x.set(external.x); f.y.set(external.y); f.z.set(external.z); } else { f.x.fill(0); f.y.fill(0); f.z.fill(0); }
				const ms = this.mouseSpring, t = this.dragTarget;
				f.x[m] += ms.ks * (t[0] - p.x[m]) + ms.kd * p.vx[m]; f.y[m] += ms.ks * (t[1] - p.y[m]) + ms.kd * p.vy[m]; f.z[m] += ms.ks * (t[2] - p.z[m]) + ms.kd * p.vz[m];
				external = f;
			}
			this.stats = sv.step(p, h, external);
			this.newton += this.stats.newton;
			this.cg += this.stats.cg;
			this.converged = this.converged && this.stats.converged;
			if (pushOut) this.collideShape({ x: p.x, y: p.y, z: p.z }, (i, nx, ny, nz) => this.contact(i, nx, ny, nz));
		}
		this.ms = performance.now() - t0;
	}
	drawUI(folder) {
		const sv = this.solver, rebuild = () => this.build();
		folder.add(this, 'substeps', 1, 20, 1);
		folder.add(sv, 'dhat', 0.001, 0.05, 0.001).name('dhat (m)').onFinishChange(rebuild);
		folder.add(sv, 'thickness', 0, 0.02, 0.0005).name('thickness (m)');
		folder.add(sv, 'kappa', 0, 100, 0.001).name('kappa (0: auto)').onFinishChange(rebuild);
		folder.add(sv, 'selfFriction', 0, 1, 0.01).name('friction between layers');
		folder.add(sv, 'epsilonV', 1e-5, 0.1, 1e-5).name('friction stick speed (m/s)');
		folder.add(sv, 'tolerance', 1e-5, 0.1, 1e-5).name('tolerance (m/s)');
		folder.add(sv, 'maxNewton', 1, 100, 1).name('Newton iterations (max)');
		folder.add(sv, 'maxCg', 10, 1000, 1).name('CG iterations (max)');
		const k = this.stiffness, f = folder.addFolder('Springs: ks (N/m)');
		f.add(k, 'ksStruct', 1, 5000, 1).name('ks structural').onFinishChange(rebuild);
		f.add(k, 'ksShear', 1, 5000, 1).name('ks shear').onFinishChange(rebuild);
		f.add(k, 'ksBend', 1, 5000, 1).name('ks bend').onFinishChange(rebuild);
		folder.add(sv.gravity, '1', -20, 0, 0.01).name('gravity (m/s²)');
		folder.add(this.mouseSpring, 'ks', 10, 2000, 1).name('mouse ks (N/m)');
		const note = document.createElement('div');
		note.className = 'note';
		folder.$children.appendChild(note);
		const update = () => {
			if (!note.isConnected) return;
			const st = this.stats;
			note.textContent = `Newton iterations ${this.newton}, CG iterations ${this.cg} per frame${this.converged ? '' : ' (not converged)'}; ` +
				`contacts ${st.contacts}, closest ${(st.minDistance * 1000).toFixed(2)} mm, smallest step ${st.minStep.toFixed(3)}; ${this.ms.toFixed(1)} ms per frame. ` +
				'dhat: the barrier acts closer than this (the cloth rests about half of it apart); thickness: C-IPC\'s offset, at most about 0.7 of the spacing less dhat. ' +
				'The ground, the spheres, the ellipsoid, the funnel and the table are the barrier\'s; the torus is pushed out after the step.';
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
	canRunContactScenes() { return false; }		// the 0.1 scene only (the GPU method on it runs them all)
	canCollide() { return false; }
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
		this.sceneSubsteps(this, 'substeps', 10, 4);
		this.solver.init(this.particles, ClothMethod.scene.quads, this.spacing());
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
		note.textContent = 'No forces or masses: the fabric weight does not apply. No friction in the 0.1 scene; in a contact scene Coulomb\'s, after the passes, and no damping. ' +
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
	canRunContactScenes() { return false; }		// the 0.1 scene only
	canCollide() { return false; }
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
		this.solver.init(this.particles, ClothMethod.scene.quads, this.spacing());
	}
	stableStep(r) { return core.verletStableStep(r); }
	dragState() { return this.drag !== -1 ? { index: this.drag, target: this.dragTarget } : { index: -1, target: [0, 0, 0] }; }
	movePinned() {}		// a dragged pinned particle follows the mouse in the solver's step
	// the method's settings into the solver
	syncSolver() {
		const j = this.solver, k = this.sceneSprings(this.stiffness), sc = ClothMethod.scene;		// softer in a contact scene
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
		this.followRates();
		const substeps = this.effectiveSubsteps(), h = dt / substeps, drag = this.dragState();
		for (let s = 0; s < substeps; s++) this.solver.step(this.particles, h, drag, (x) => this.collideScene(x, () => {}));
	}
	drawUI(folder) {
		this.substepsUI(folder);
		this.springUI(folder);
	}
}

// The CPU version of the GPU Explicit Euler, GPU Semi-implicit Euler, GPU
// Midpoint and GPU RK4 methods (gpu_method.js, #77): the grid's springs,
// every particle on its own as fragment shaders do (core.GridExplicitEuler).
// The springs and defaults of explicit Euler (48 substeps, kd -1; midpoint
// and RK4 are its other integrators) or semi-implicit Euler (24, kd -0.25),
// with auto substeps from the same stable steps.
export class GpuExplicitReference extends MassSpringMethod {
	canRunContactScenes() { return false; }		// the 0.1 scene only
	canCollide() { return false; }
	hasWind() { return false; }		// not in the shaders yet
	canSimulateSoftBody() { return false; }
	// integrator: 'explicit', 'semi', 'midpoint' or 'rk4' (core.GridExplicitEuler's)
	constructor(integrator = 'explicit') {
		const semi = integrator === 'semi';
		super(semi ? { substeps: 24, damping: -1.25, stiffness: { kdStruct: -0.25, kdShear: -0.25, kdBend: -0.25 } } : { substeps: 48, damping: -1.25 });
		this.solver = new core.GridExplicitEuler();
		this.solver.integrator = integrator;
	}
	get integratorName() {
		return { explicit: 'Explicit Euler', semi: 'Semi-implicit Euler', midpoint: 'Midpoint', rk4: 'RK4' }[this.solver.integrator];
	}
	get name() { return `GPU ${this.integratorName} (CPU reference)`; }
	get description() {
		const how = { explicit: 'explicit Euler', semi: 'semi-implicit Euler', midpoint: 'midpoint (RK2)', rk4: 'Runge-Kutta (RK4)' }[this.solver.integrator];
		return `Mass-spring cloth, ${how}, every particle on its own as fragment shaders do.`;
	}
	initSolver() {
		super.initSolver();		// the springs, for the rates
		this.solver.init(this.particles, ClothMethod.scene.quads, this.spacing());
	}
	stableStep(r) { return this.solver.integrator === 'semi' ? core.semiImplicitStableStep(r) : core.explicitStableStep(r); }
	bounded() { return this.solver.integrator === 'explicit' || this.solver.integrator === 'midpoint'; }
	dragState() { return this.drag !== -1 ? { index: this.drag, target: this.dragTarget } : { index: -1, target: [0, 0, 0] }; }
	movePinned() {}		// a dragged pinned particle follows the mouse in the solver's step
	// the method's settings into the solver
	syncSolver() {
		const j = this.solver, k = this.sceneSprings(this.stiffness), sc = ClothMethod.scene;		// softer in a contact scene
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
		this.followRates();
		const substeps = this.effectiveSubsteps(), h = dt / substeps, drag = this.dragState();
		for (let s = 0; s < substeps; s++) this.solver.step(this.particles, h, drag, (x) => this.collideScene(x, () => {}));
	}
	drawUI(folder) {
		this.substepsUI(folder);
		folder.add(this.solver, 'strainPasses', 1, 10, 1).name('strain passes');
		this.springUI(folder);
	}
}
export class GpuSemiImplicitReference extends GpuExplicitReference {
	constructor() { super('semi'); }
}
export class GpuMidpointReference extends GpuExplicitReference {
	constructor() { super('midpoint'); }
}
export class GpuRK4Reference extends GpuExplicitReference {
	constructor() { super('rk4'); }
}

// The CPU version of the GPU IMEX method (gpu_method.js, #77): implicit-
// explicit integration of the grid's springs as fragment shaders compute it
// (core.GridImex): the filter by conjugate gradients, the springs' damping
// in 12 groups of springs that share no particle, the corrector. The
// defaults of IMEX: 8 substeps (16 in a contact scene), kd -2, the corrector
// on in the 0.1 scene and off in the contact scenes.
export class GpuImexReference extends MassSpringMethod {
	canRunContactScenes() { return false; }		// the 0.1 scene only
	canCollide() { return false; }
	hasWind() { return false; }		// not in the shaders yet
	canSimulateSoftBody() { return false; }
	constructor() {
		super({ substeps: 8, damping: -1.25, stiffness: { kdStruct: -2, kdShear: -2, kdBend: -2 } });
		this.solver = new core.GridImex();
	}
	get name() { return 'GPU IMEX (CPU reference)'; }
	get description() {
		return 'Implicit-explicit (Desbrun, Schröder and Barr 1999) for the grid\'s springs, the filter by conjugate gradients, as fragment shaders compute it.';
	}
	initSolver() {
		if (this.inContactScene() !== !!this.correctorInScene) this.solver.correctRotation = !this.inContactScene();
		this.correctorInScene = this.inContactScene();
		this.sceneSubsteps(this, 'substeps', 16, 8);
		super.initSolver();
		this.solver.init(this.particles, ClothMethod.scene.quads, this.spacing());
	}
	dragState() { return this.drag !== -1 ? { index: this.drag, target: this.dragTarget } : { index: -1, target: [0, 0, 0] }; }
	movePinned() {}		// a dragged pinned particle follows the mouse in the solver's step
	syncSolver() {
		const j = this.solver, k = this.sceneSprings(this.stiffness), sc = ClothMethod.scene;		// softer in a contact scene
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
		folder.add(this, 'substeps', 1, 64, 1);
		folder.add(this.solver, 'iterations', 1, 200, 1).name('CG iterations');
		folder.add(this.solver, 'tolerance', 0.00001, 0.1, 0.00001).name('CG tolerance');
		folder.add(this.solver, 'correctRotation').name('angular momentum correction');
		folder.add(this.solver, 'implicitDamping').name('implicit damping');
		folder.add(this.solver, 'strainPasses', 1, 10, 1).name('strain passes');
		this.springUI(folder);
	}
}

// The CPU version of the GPU Implicit Euler method (gpu_method.js), after
// Rodriguez-Navarro and Susin, VRIPHYS 2006: implicit Euler for the springs of
// the grid, matrix-free, with the paper's conjugate gradients
// (core.GridImplicitEuler). The springs and defaults of implicit Euler.
// With useFem(true), the GPU Corotated FEM method's (#52): the triangles
// corotated linear membranes, the CPU Corotated FEM cloth's (1000 N/m,
// Poisson's ratio 0.3, mass damping 0.5 /s, the bending springs; 4 substeps),
// and on the soft body (#81) its tetrahedra, as the CPU Corotated FEM's beam
// (core.ListCorotatedFem: each particle gathers its tetrahedra from a list).
export class GpuImplicitReference extends MassSpringMethod {
	canRunContactScenes() { return false; }		// the 0.1 scene only
	canCollide() { return false; }
	hasWind() { return false; }		// not in the shaders yet
	canSimulateSoftBody() { return this.solver.fem; }		// GPU Corotated FEM's tetrahedra (#81)
	constructor() {
		super({ substeps: 2, damping: 0, stiffness: { kdStruct: -2, kdShear: -2, kdBend: -2 } });
		this.solver = new core.GridImplicitEuler();
		// the soft body (GPU Corotated FEM): the CPU Corotated FEM's foam beam
		this.body = { young: 3e4, poisson: 0.33, massDamping: 1, stiffnessDamping: 0, substeps: 1, iterations: 50, tolerance: 0.001 };
		this.twin = new core.ListCorotatedFem();
	}
	// GPU Corotated FEM (or GPU Implicit Euler)
	useFem(on) {
		this.solver.fem = on;
		this.substeps = on ? 4 : 2;
	}
	// GPU ESIC (#99): the structural edges as fast projection's constraints;
	// 20 conjugate gradient iterations for the soft springs, 4 projections of 20
	useEsic(on) {
		this.solver.esic = on;
		this.solver.iterations = on ? 20 : 50;
		this.solver.projectionIterations = 20;
	}
	get name() {
		return this.solver.fem ? 'GPU Corotated FEM (CPU reference)' : this.solver.esic ? 'GPU ESIC (CPU reference)' : 'GPU Implicit Euler (CPU reference)';
	}
	get description() {
		if (this.solver.esic) return 'Inextensible cloth by fast projection (Goldenthal et al., SIGGRAPH 2007) on the grid, as fragment shaders compute it: the structural edges constraints, the soft springs in an implicit step, then Newton projections each solved by matrix-free conjugate gradients.';
		if (this.solver.fem) return 'Corotated linear membranes on the grid\'s triangles with implicit Euler and the conjugate gradients of Rodriguez-Navarro and Susin (VRIPHYS 2006), as fragment shaders compute it.';
		return 'Implicit Euler for the grid\'s springs, matrix-free, with the conjugate gradients of Rodriguez-Navarro and Susin (VRIPHYS 2006), as fragment shaders compute it.';
	}
	// 16 substeps in a contact scene, and 25 conjugate gradient iterations
	// there, not 50: the GPU runs them all, and with the small substeps they
	// reach the tolerance in at most 25 in every scene (gpu_verlet_method.cpp)
	initSolver() {
		const was = !!this.substepsInScene;
		this.sceneSubsteps(this, 'substeps', 16, this.solver.fem ? 4 : 2);
		if (was !== !!this.substepsInScene) this.solver.iterations = this.substepsInScene ? 25 : 50;
		super.initSolver();
		if (this.softBody()) this.twin.init(this.cloth);		// the rest shape: the body as it is made
		else this.solver.init(this.particles, ClothMethod.scene.quads, this.spacing());
	}
	dragState() { return this.drag !== -1 ? { index: this.drag, target: this.dragTarget } : { index: -1, target: [0, 0, 0] }; }
	movePinned() {}		// a dragged pinned particle follows the mouse in the solver's step
	syncSolver() {
		const j = this.solver, k = this.sceneSprings(this.stiffness), sc = ClothMethod.scene;		// softer in a contact scene
		j.ks = [k.ksStruct, k.ksShear, k.ksBend];
		j.kd = [k.kdStruct, k.kdShear, k.kdBend];
		if (j.fem) {		// the CPU Corotated FEM's bending springs
			j.ks[2] = this.sceneBending(this.stiffness.ksBend);
			j.kd[2] = this.sceneBending(this.stiffness.kdBend);
		}
		j.gravity = this.forces.gravity;
		j.damping = this.forces.damping;
		j.mouse = this.mouseSpring;
		j.strainLimit = this.strainLimit;
		j.maxStretch = this.maxStretch;
		j.friction = sc.contact === 'slide' ? sc.friction : 1;		// "stop": no sliding
		const bd = this.body;
		Object.assign(this.twin, { young: bd.young, poisson: bd.poisson, massDamping: bd.massDamping, stiffnessDamping: bd.stiffnessDamping,
			iterations: bd.iterations, tolerance: bd.tolerance, friction: j.friction, mouse: this.mouseSpring });
	}
	step(dt) {
		this.syncSolver();
		const drag = this.dragState(), collide = (x) => this.collideScene(x, () => {});
		if (this.softBody()) {
			const h = dt / this.body.substeps;
			for (let s = 0; s < this.body.substeps; s++) this.twin.step(this.particles, this.forces.gravity, h, drag, collide);
			return;
		}
		const h = dt / this.substeps;
		for (let s = 0; s < this.substeps; s++) this.solver.step(this.particles, h, drag, collide);
	}
	drawUI(folder) {
		if (this.softBody()) {		// the CPU Corotated FEM's soft beam
			const bd = this.body;
			folder.add(bd, 'substeps', 1, 20, 1);
			folder.add(bd, 'iterations', 1, 400, 1).name('CG iterations');
			folder.add(bd, 'tolerance', 0.00001, 0.1, 0.00001).name('CG tolerance');
			const f = folder.addFolder('Tetrahedra');
			f.add(bd, 'young', 5e3, 1e7, 1).name("Young's modulus (Pa)");
			f.add(bd, 'poisson', 0, 0.49, 0.01).name("Poisson's ratio");
			f.add(bd, 'massDamping', 0, 10, 0.01).name('mass damping (1/s)');
			f.add(bd, 'stiffnessDamping', 0, 0.1, 0.0001).name('stiffness damping (s)');
			const note = document.createElement('div');
			note.className = 'note';
			note.textContent = 'All iterations always run (nothing is read back); once converged they change nothing.';
			folder.$children.appendChild(note);
			return;
		}
		folder.add(this, 'substeps', 1, 20, 1);
		folder.add(this.solver, 'iterations', 1, 200, 1).name('CG iterations');
		folder.add(this.solver, 'tolerance', 0.00001, 0.1, 0.00001).name('CG tolerance');
		if (this.solver.fem) {
			const j = this.solver, f = folder.addFolder('Membranes');
			f.add(j, 'young', 10, 1e5, 1).name("Young's modulus × thickness (N/m)");
			f.add(j, 'poisson', 0, 0.49, 0.01).name("Poisson's ratio");
			f.add(j, 'massDamping', 0, 10, 0.01).name('mass damping (1/s)');
			f.add(j, 'stiffnessDamping', 0, 0.1, 0.0001).name('stiffness damping (s)');
			f.add(this.stiffness, 'ksBend', 0, 5000, 1).name('ks bend (N/m)');
			f.add(this.stiffness, 'kdBend', -5, 0, 0.01).name('kd bend (N s/m)');
		} else if (this.solver.esic) {		// GPU ESIC: the projections
			folder.add(this.solver, 'newtonIterations', 1, 20, 1).name('projections');
			folder.add(this.solver, 'projectionIterations', 1, 200, 1).name('projection CG iterations');
			folder.add(this.solver, 'esicStrain', 0, 0.2, 0.001).name('permissible strain');
			this.springUI(folder);
		} else {
			folder.add(this.solver, 'strainPasses', 1, 10, 1).name('strain passes');
			this.springUI(folder);
		}
		const note = document.createElement('div');
		note.className = 'note';
		note.textContent = 'All iterations always run (nothing is read back); once converged they change nothing.';
		folder.$children.appendChild(note);
	}
}

// The CPU version of the GPU XPBD method (gpu_method.js, #78): extended
// position based dynamics on the grid's springs, the springs in 12 groups
// that share no particle (or Jacobi), as fragment shaders compute it
// (core.GridXpbd). The springs and defaults of XPBD (10 substeps of 2
// iterations, kd -0.25).
export class GpuXpbdReference extends ClothMethod {
	canRunContactScenes() { return false; }		// the 0.1 scene only
	canCollide() { return false; }
	hasWind() { return false; }		// not in the shaders yet
	canSimulateSoftBody() { return false; }
	constructor() {
		super();
		this.solver = new core.GridXpbd();
		this.substeps = 10;
		this.stiffness = { ksStruct: 500, kdStruct: -0.25, ksShear: 500, kdShear: -0.25, ksBend: 600, kdBend: -0.25 };
		this.mouseSpring = { ks: 200, kd: -1, maxForce: 100 };
	}
	get name() { return 'GPU XPBD (CPU reference)'; }
	get description() {
		return 'Extended position based dynamics (Macklin et al. 2016) on the grid\'s springs, 12 groups of springs that share no particle (or Jacobi), as fragment shaders compute it.';
	}
	initSolver() { this.solver.init(this.particles, ClothMethod.scene.quads, this.spacing()); }
	dragState() { return this.drag !== -1 ? { index: this.drag, target: this.dragTarget } : { index: -1, target: [0, 0, 0] }; }
	movePinned() {}		// a dragged pinned particle follows the mouse in the solver's step
	syncSolver() {
		const j = this.solver, k = this.sceneSprings(this.stiffness);		// softer in a contact scene
		j.ks = [k.ksStruct, k.ksShear, k.ksBend];
		j.kd = [k.kdStruct, k.kdShear, k.kdBend];
		j.mouse = this.mouseSpring;
	}
	step(dt) {
		this.syncSolver();
		const h = dt / this.substeps, drag = this.dragState();
		for (let s = 0; s < this.substeps; s++) this.solver.step(this.particles, h, drag, (x) => this.collideScene(x, () => {}));
	}
	drawUI(folder) {
		folder.add(this, 'substeps', 1, 50, 1);
		folder.add(this.solver, 'iterations', 1, 100, 1).name('iterations (per substep)');
		folder.add(this.solver, 'jacobi').name('Jacobi (all springs at once)');
		folder.add(this.solver, 'relaxation', 0.05, 1, 0.01).name('Jacobi relaxation');
		const k = this.stiffness, f = folder.addFolder('Springs: ks (N/m), kd (N s/m)');
		f.add(k, 'ksStruct', 10, 5000, 1).name('ks structural');
		f.add(k, 'ksShear', 10, 5000, 1).name('ks shear');
		f.add(k, 'ksBend', 0, 5000, 1).name('ks bend');
		f.add(k, 'kdStruct', -5, 0, 0.01).name('kd structural');
		f.add(k, 'kdShear', -5, 0, 0.01).name('kd shear');
		f.add(k, 'kdBend', -5, 0, 0.01).name('kd bend');
		folder.add(this.solver.gravity, '1', -20, 0, 0.01).name('gravity (m/s²)');
		folder.add(this.mouseSpring, 'ks', 10, 2000, 1).name('mouse ks (N/m)');
		folder.add(this.mouseSpring, 'maxForce', 1, 500, 1).name('mouse max force (N)');
		const note = document.createElement('div');
		note.className = 'note';
		note.textContent = 'Each spring: compliance 1/ks, damping β = kd/ks (s). No friction in the 0.1 scene; in a contact scene Coulomb\'s, after the iterations.';
		folder.$children.appendChild(note);
	}
}

// The CPU version of the GPU SBD method (gpu_method.js, #78): strain based
// dynamics on the grid's triangles, 8 groups of triangles and 6 of bending
// triples that share no particle (or Jacobi), as fragment shaders compute it
// (core.GridSbd). The settings of SBD (one step of 10 iterations; stretch 1,
// 1, shear 1, area 0, bending 0.5 a step; velocity damping 0.98).
export class GpuSbdReference extends ClothMethod {
	canRunContactScenes() { return false; }		// the 0.1 scene only
	canCollide() { return false; }
	hasWind() { return false; }		// not in the shaders yet
	canSimulateSoftBody() { return false; }
	constructor() {
		super();
		this.solver = new core.GridSbd();
		this.substeps = 1;
	}
	get name() { return 'GPU SBD (CPU reference)'; }
	get description() {
		return 'Strain based dynamics (Mueller et al. 2014) on the grid\'s triangles, 8 groups of triangles and 6 of bending triples that share no particle (or Jacobi), as fragment shaders compute it.';
	}
	// the grids: the 0.1 scene's, or the contact scene's (columns x rows, layers of them)
	initSolver() {
		const s = this.inContactScene() ? this.contactScene : null;
		const columns = s ? s.columns : ClothMethod.scene.quads + 1, rows = s ? s.rows : ClothMethod.scene.quads + 1;
		const was = !!this.substepsInScene;
		this.sceneSubsteps(this, 'substeps');		// ten substeps and no velocity damping in the contact scenes (#38), as SBD
		if (was !== this.substepsInScene) this.solver.velocityDamping = this.sceneVelocityDamping();
		this.solver.init(this.particles, columns, rows, this.particles.n / (columns * rows));
	}
	dragState() { return this.drag !== -1 ? { index: this.drag, target: this.dragTarget } : { index: -1, target: [0, 0, 0] }; }
	movePinned() {}		// a dragged pinned particle follows the mouse in the solver's step
	// the stiffness, the shear and the bending softened in a contact scene, for one step
	syncSolver() {
		this.k = this.k || { ...this.solver.k };
		this.solver.k = { ...this.k, shearUV: this.sceneShear(this.k.shearUV), bend: this.sceneBending(this.k.bend) };
	}
	step(dt) {
		this.syncSolver();
		const h = dt / this.substeps, drag = this.dragState();
		for (let s = 0; s < this.substeps; s++) this.solver.step(this.particles, h, drag, (x) => this.collideScene(x, () => {}));
	}
	drawUI(folder) {
		const sv = this.solver;
		this.k = this.k || { ...sv.k };
		const k = this.k;
		folder.add(this, 'substeps', 1, 20, 1);
		folder.add(sv, 'iterations', 1, 100, 1);
		folder.add(sv, 'jacobi').name('Jacobi (all constraints at once)');
		folder.add(sv, 'relaxation', 0.5, 2, 0.01).name('Jacobi relaxation');
		folder.add(k, 'stretchU', 0, 1, 0.001).name('stretch u (warp)');
		folder.add(k, 'stretchV', 0, 1, 0.001).name('stretch v (weft)');
		folder.add(k, 'shearUV', 0, 1, 0.001).name('shear uv');
		folder.add(k, 'area', 0, 1, 0.001).name('area');
		folder.add(k, 'bend', 0, 1, 0.001).name('bending');
		folder.add(sv, 'modifiedStretch').name('stretch |f_i| − 1 (else S_ii − 1)');
		folder.add(sv, 'normalizedShear').name('shear normalised (else S_ij)');
		folder.add(sv, 'velocityDamping', 0.9, 1, 0.001).name('velocity damping');
		folder.add(sv.gravity, '1', -20, 0, 0.01).name('gravity (m/s²)');
		folder.add(sv, 'mouseStiffness', 0, 1, 0.01).name('mouse stiffness');
		const note = document.createElement('div');
		note.className = 'note';
		note.textContent = 'Stiffness per step (0..1); u is the warp (x), v the weft (z). No rigid-motion damping (the CPU SBD\'s pull towards the cloth\'s rigid motion). No friction in the 0.1 scene; in a contact scene Coulomb\'s.';
		folder.$children.appendChild(note);
	}
}

// The CPU version of the GPU PD method (gpu_method.js, #80): projective
// dynamics with the global step by one Jacobi sweep an iteration and
// Chebyshev acceleration, as fragment shaders compute it (core.GridPd). PD's
// constraints: the springs (500, 500, 600 N/m), or each triangle's strain
// (Young's modulus 1000 N/m, Poisson's ratio 0.3) with the bending springs;
// 10 substeps of 10 iterations.
export class GpuPdReference extends ClothMethod {
	canRunContactScenes() { return false; }		// the 0.1 scene only
	canCollide() { return false; }
	hasWind() { return false; }		// not in the shaders yet
	canSimulateSoftBody() { return false; }
	constructor() {
		super();
		this.solver = new core.GridPd();
		this.substeps = 10;
		this.stiffness = { ksStruct: 500, ksShear: 500, ksBend: 600 };
		this.strain = { young: 1000, poisson: 0.3 };
		this.chebyshev = 'auto';		// 'auto' (a bound on Jacobi's), 'set', 'off'
		this.rhoSet = 0.9;
	}
	get name() { return 'GPU PD (CPU reference)'; }
	get description() {
		return 'Projective dynamics (Bouaziz et al. 2014), each iteration the local projections and one Jacobi sweep of the global step, with Chebyshev acceleration (Wang 2015), as fragment shaders compute it.';
	}
	initSolver() {
		const s = this.inContactScene() ? this.contactScene : null;
		const columns = s ? s.columns : ClothMethod.scene.quads + 1, rows = s ? s.rows : ClothMethod.scene.quads + 1;
		this.solver.init(this.particles, columns, rows, this.particles.n / (columns * rows), this.spacing());
	}
	dragState() { return this.drag !== -1 ? { index: this.drag, target: this.dragTarget } : { index: -1, target: [0, 0, 0] }; }
	movePinned() {}		// a dragged pinned particle follows the mouse in the solver's step
	// the springs (softer in a contact scene), the strain's mu, Chebyshev's rho, for one step
	syncSolver() {
		const k = this.sceneSprings({ ksStruct: this.stiffness.ksStruct, kdStruct: 0, ksShear: this.stiffness.ksShear, kdShear: 0, ksBend: this.stiffness.ksBend, kdBend: 0 });
		const sv = this.solver;
		sv.ks = [k.ksStruct, k.ksShear, sv.material === 1 ? this.sceneBending(this.stiffness.ksBend) : k.ksBend];
		sv.mu = core.lameFromYoung(this.strain.young, this.strain.poisson, true).mu;
		sv.rho = this.chebyshev === 'auto' ? 0 : this.chebyshev === 'set' ? this.rhoSet : -1;
	}
	step(dt) {
		this.syncSolver();
		const h = dt / this.substeps, drag = this.dragState();
		for (let s = 0; s < this.substeps; s++) this.solver.step(this.particles, h, drag, (x) => this.collideScene(x, () => {}));
	}
	drawUI(folder) {
		const sv = this.solver;
		folder.add(sv, 'material', { 'mass-spring (the springs)': 0, 'strain (triangles)': 1 });
		folder.add(this, 'substeps', 1, 50, 1);
		folder.add(sv, 'iterations', 1, 200, 1).name('iterations (per substep)');
		folder.add(this, 'chebyshev', ['auto', 'set', 'off']).name('Chebyshev rho');
		folder.add(this, 'rhoSet', 0, 0.999, 0.001).name('rho (when set)');
		const k = this.stiffness, f = folder.addFolder('Springs: ks (N/m)');
		f.add(k, 'ksStruct', 10, 5000, 1).name('ks structural');
		f.add(k, 'ksShear', 10, 5000, 1).name('ks shear');
		f.add(k, 'ksBend', 10, 5000, 1).name('ks bend');
		const m = folder.addFolder('Strain');
		m.add(this.strain, 'young', 10, 1e5, 1).name("Young's modulus × thickness (N/m)");
		m.add(this.strain, 'poisson', 0, 0.49, 0.01).name("Poisson's ratio");
		folder.add(sv.gravity, '1', -20, 0, 0.01).name('gravity (m/s²)');
		folder.add(sv.mouse, 'ks', 10, 2000, 1).name('mouse ks (N/m)');
		folder.add(sv.mouse, 'maxForce', 1, 500, 1).name('mouse max force (N)');
		const note = document.createElement('div');
		note.className = 'note';
		note.textContent = 'No damping but implicit Euler\'s own (kd is not used). The mouse is a spring force, as PD\'s. No friction in the 0.1 scene; in a contact scene Coulomb\'s.';
		folder.$children.appendChild(note);
	}
}

// The CPU version of the GPU VBD method (gpu_method.js, #79): vertex block
// descent with the particles in five colours, as fragment shaders compute it
// (core.GridVbd). VBD's energies: the springs (500, 500, 600 N/m, kd -0.25),
// or StVK triangles (Young's modulus 1000 N/m, Poisson's ratio 0.3, beta
// 0.0005 s) with the bending springs; penalty contacts; 10 substeps of 2
// iterations. With 'augmented', the GPU AVBD method's (#79): AVBD's
// (Giles, Diaz and Yuksel 2025) hard structural and shear springs, ramped
// bending springs, hard contacts with the friction cone; 20 substeps.
export class GpuVbdReference extends ClothMethod {
	canRunContactScenes() { return false; }		// the 0.1 scene only
	canCollide() { return false; }
	hasWind() { return false; }		// not in the shaders yet
	canSimulateSoftBody() { return false; }
	constructor() {
		super();
		this.solver = new core.GridVbd();
		this.substeps = 10;
		this.stiffness = { ksStruct: 500, kdStruct: -0.25, ksShear: 500, kdShear: -0.25, ksBend: 600, kdBend: -0.25 };
		this.strain = { young: 1000, poisson: 0.3 };
	}
	// AVBD (the GPU AVBD method) or VBD
	useAugmented(on) {
		this.solver.augmented = on;
		this.substeps = on ? 20 : 10;
	}
	get name() { return this.solver.augmented ? 'GPU AVBD (CPU reference)' : 'GPU VBD (CPU reference)'; }
	get description() {
		if (this.solver.augmented) return 'Augmented vertex block descent (Giles et al. 2025) as fragment shaders compute it: VBD\'s five colours, hard springs and contacts, each constraint\'s penalty and multiplier kept.';
		return 'Vertex block descent (Chen et al. 2024), the particles in five colours, each a Newton step on its 3 x 3 block, as fragment shaders compute it.';
	}
	initSolver() {
		const s = this.inContactScene() ? this.contactScene : null;
		const columns = s ? s.columns : ClothMethod.scene.quads + 1, rows = s ? s.rows : ClothMethod.scene.quads + 1;
		this.solver.init(this.particles, columns, rows, this.particles.n / (columns * rows), this.spacing());
	}
	dragState() { return this.drag !== -1 ? { index: this.drag, target: this.dragTarget } : { index: -1, target: [0, 0, 0] }; }
	movePinned() {}		// a dragged pinned particle follows the mouse in the solver's step
	// the springs (softer in a contact scene) and the StVK membrane, for one step
	syncSolver() {
		const k = this.sceneSprings(this.stiffness), sv = this.solver;
		sv.ks = [k.ksStruct, k.ksShear, sv.material === 1 ? this.sceneBending(this.stiffness.ksBend) : k.ksBend];
		sv.kd = [k.kdStruct, k.kdShear, k.kdBend];
		sv.lame = core.lameFromYoung(this.strain.young, this.strain.poisson, true);
	}
	step(dt) {
		this.syncSolver();
		const h = dt / this.substeps, drag = this.dragState();
		for (let s = 0; s < this.substeps; s++) this.solver.step(this.particles, h, drag, (x) => this.collideScene(x, () => {}));
	}
	drawUI(folder) {
		const sv = this.solver;
		folder.add(sv, 'material', { 'mass-spring (the springs)': 0, 'StVK (triangles)': 1 });
		folder.add(this, 'substeps', 1, 50, 1);
		folder.add(sv, 'iterations', 1, 100, 1).name('iterations (per substep)');
		folder.add(sv, 'projectHessians').name('Hessian blocks made positive semidefinite');
		if (sv.augmented) {
			folder.add(sv, 'hard').name('inextensible (hard structural and shear springs)');
			const a = folder.addFolder('AVBD');
			a.add(sv.avbd, 'alpha', 0, 1, 0.01).name('alpha (error left)');
			a.add(sv.avbd, 'beta', 1, 1e6, 1).name('beta (k ramp, N/m per m)');
			a.add(sv.avbd, 'gamma', 0.5, 1, 0.001).name('gamma (warm start)');
			a.add(sv.avbd, 'kStart', 0.01, 100, 0.01).name('k start (x m/h²)');
		}
		const k = this.stiffness, f = folder.addFolder('Springs: ks (N/m), kd (N s/m)');
		f.add(k, 'ksStruct', 10, 5000, 1).name('ks structural');
		f.add(k, 'ksShear', 10, 5000, 1).name('ks shear');
		f.add(k, 'ksBend', 10, 5000, 1).name('ks bend');
		f.add(k, 'kdStruct', -5, 0, 0.01).name('kd structural');
		f.add(k, 'kdShear', -5, 0, 0.01).name('kd shear');
		f.add(k, 'kdBend', -5, 0, 0.01).name('kd bend');
		const m = folder.addFolder('StVK');
		m.add(this.strain, 'young', 10, 1e5, 1).name("Young's modulus × thickness (N/m)");
		m.add(this.strain, 'poisson', 0, 0.49, 0.01).name("Poisson's ratio");
		m.add(sv, 'triangleBeta', 0, 0.05, 0.0001).name('Rayleigh damping beta (s)');
		if (!sv.augmented) {		// AVBD's contacts are hard
			folder.add(sv, 'contactStiffness', 1e3, 1e7, 1).name('contact stiffness (N/m)');
			folder.add(sv, 'frictionEpsilon', 0.001, 1, 0.001).name('friction eps_v (m/s)');
		}
		folder.add(sv.gravity, '1', -20, 0, 0.01).name('gravity (m/s²)');
		folder.add(sv.mouse, 'ks', 10, 2000, 1).name('mouse ks (N/m)');
		folder.add(sv.mouse, 'maxForce', 1, 500, 1).name('mouse max force (N)');
		const note = document.createElement('div');
		note.className = 'note';
		note.textContent = sv.augmented ? 'Starts from y (the CPU AVBD: adaptive). Contacts found at y, hard with the friction cone in the solve, then pushed out.'
			: 'Starts from y (the CPU VBD: adaptive); no Chebyshev. Contacts found at y, penalties with friction in the solve, then pushed out.';
		folder.$children.appendChild(note);
	}
}

// the Statistics panel's stages round the solvers' (profile.js), as the C++ app's
profileMethods(ClothMethod, { beforeStep: 'Collisions (before the step)', afterStep: 'Collisions (after the step)', collideSelf: 'Self-collision' });

export function makeMethods() {
	return [new ExplicitEuler(), new SemiImplicitEuler(), new Verlet(), new ImplicitEuler(), new Imex(), new CorotatedFem(), new MeshlessFem(), new Pbd(), new Xpbd(), new Sbd(), new Vbd(), new Avbd(), new Pd(), new Esic(), new Ipc(), new MeshlessCloth()];
}
