// Last modified: 23 December 2026
// contact_scenes.js: the contact benchmark scenes (#64) for the web app, as
// opencloth/contact_scenes.h makes them for the C++ app and bench_solvers:
//   1 drape on a sphere: a 2 m cloth dropped flat onto a sphere of 0.5 m
//     radius, 1 m above the ground
//   2 cloth on a rotating sphere: a 2 m cloth on a sphere resting on the
//     ground, which spins up about the vertical after 1.5 s (friction 0.8
//     with the sphere, 0.3 with the ground)
//   3 twisted cloth: a ribbon 1 m long and 25 cm wide held at its ends,
//     which turn the opposite ways about its length, a full turn between them
//     in 8 s
//   4 cloth through a funnel: a 1 m cloth falls into an open cone (a triangle
//     mesh) 1.6 m across at the top, 50 cm at the neck
//   5 layers on a rotating sphere: three 2 m cloths, each turned 15 degrees
//     from the one below and 6 cm above it, onto scene 2's sphere
// A scene gives the cloth (its held particles pinned), where the held
// particles are at any time (heldPosition, moveHeld, holdAt) and the
// obstacles' contacts at any time (findContacts, the ground included), as
// collision.js's contacts. Positions are vec arrays { x, y, z }.
import * as core from './core.js';
import * as collision from './collision.js';

export const CONTACT_SCENES = ['drape on a sphere', 'cloth on a rotating sphere', 'twisted cloth', 'cloth through a funnel', 'layers on a rotating sphere'];

// a square cloth of 'size' m, level at height y, centred over (0, 0) and
// turned by 'turn' about the vertical
function levelCloth(quads, size, y, gsm, turn = 0) {
	const c = Math.cos(turn), s = Math.sin(turn), h = size / 2;
	return core.makeGrid({ nx: quads, ny: quads, sizeU: size, sizeV: size, gsm, axisU: [c, 0, s], axisV: [-s, 0, c],
		origin: [-h * (c - s), y, -h * (s + c)] });
}
// v turned by 'angle' about the unit vector a (Rodrigues)
function turn(v, a, angle) {
	const c = Math.cos(angle), s = Math.sin(angle), d = a[0] * v[0] + a[1] * v[1] + a[2] * v[2];
	const x = [a[1] * v[2] - a[2] * v[1], a[2] * v[0] - a[0] * v[2], a[0] * v[1] - a[1] * v[0]];
	return [0, 1, 2].map((k) => c * v[k] + s * x[k] + (1 - c) * d * a[k]);
}

export class ContactScene {
	constructor() {
		this.kind = 1;
		this.layers = 1;
		this.duration = 5;
		this.friction = 0.3;			// with the obstacles (and the ground, unless groundFriction is given)
		this.groundFriction = -1;
		this.offset = 0.02;				// the cloth keeps this far off the obstacles (m)
		// the cloth is softer than the 0.1 demos': bending x bendScale, shear x shearScale
		this.bendScale = 0.001;
		this.shearScale = 0.01;
		this.sphere = false;
		this.centre = [0, 0, 0];
		this.radius = 0;
		this.spin = 0;
		this.spinFrom = 0;
		this.funnel = null;				// { vertices, triangles }
		this.neck = 0;
		this.held = [];
		this.heldStart = [];
		this.axisPoint = [0, 0, 0];
		this.axis = [1, 0, 0];
		this.twist = 0;
		this.squeeze = 0;
		this.lookAt = [0, 0, 0];
		this.viewDistance = 4; this.viewYaw = 30; this.viewPitch = 25;
	}
	// the springs' stiffness { ksStruct, kdStruct, ksShear, ... } softened in place
	soften(k) {
		k.ksBend *= this.bendScale; k.kdBend *= this.bendScale;
		k.ksShear *= this.shearScale; k.kdShear *= this.shearScale;
		return k;
	}
	sphereSpin(time) { const t = time - this.spinFrom; return t <= 0 ? 0 : this.spin * Math.min(t, 1); }
	sphereAngle(time) { const t = time - this.spinFrom; return t <= 0 ? 0 : t < 1 ? (this.spin * t * t) / 2 : this.spin * (t - 0.5); }
	sphereVelocity(x, time) {
		const w = this.sphereSpin(time), rx = x[0] - this.centre[0], rz = x[2] - this.centre[2];
		return [w * rz, 0, -w * rx];		// (0, w, 0) x r
	}
	heldPosition(k, time) {
		const a = this.axis, o = this.axisPoint, s0 = this.heldStart[k];
		const r = [s0[0] - o[0], s0[1] - o[1], s0[2] - o[2]], d = r[0] * a[0] + r[1] * a[1] + r[2] * a[2], side = d < 0 ? -1 : 1;
		const t = turn([r[0] - d * a[0], r[1] - d * a[1], r[2] - d * a[2]], a, side * this.twist * time), along = d - side * this.squeeze * time;
		return [o[0] + along * a[0] + t[0], o[1] + along * a[1] + t[1], o[2] + along * a[2] + t[2]];
	}
	// the held particles where they are at 'time', with the velocity they move at
	moveHeld(time, p) {
		const a = this.axis, o = this.axisPoint;
		this.held.forEach((i, k) => {
			const x = this.heldPosition(k, time), s0 = this.heldStart[k];
			const side = (s0[0] - o[0]) * a[0] + (s0[1] - o[1]) * a[1] + (s0[2] - o[2]) * a[2] < 0 ? -1 : 1;
			const r = [x[0] - o[0], x[1] - o[1], x[2] - o[2]], w = side * this.twist;
			const c = [a[1] * r[2] - a[2] * r[1], a[2] * r[0] - a[0] * r[2], a[0] * r[1] - a[1] * r[0]];
			p.x[i] = x[0]; p.y[i] = x[1]; p.z[i] = x[2];
			p.vx[i] = -side * this.squeeze * a[0] + w * c[0]; p.vy[i] = -side * this.squeeze * a[1] + w * c[1]; p.vz[i] = -side * this.squeeze * a[2] + w * c[2];
		});
	}
	// the held particles where they are at 'time', written into X (a solver's end positions)
	holdAt(time, X) {
		this.held.forEach((i, k) => { const x = this.heldPosition(k, time); X.x[i] = x[0]; X.y[i] = x[1]; X.z[i] = x[2]; });
	}
	// the ground's, the sphere's (with its surface's velocity) and the
	// funnel's contacts of the particles at X, at 'time'; 'start' (or null):
	// where they were at the step's start, so that the funnel also catches a
	// path through it. Appended to 'out'.
	findContacts(X, start, n, time, out) {
		const g = this.ground;
		for (let i = 0; i < n; i++) {
			let at = [X.x[i], X.y[i], X.z[i]];
			if (at[1] < g.height) {
				const c = collision.makeContact();
				c.count = 1; c.i[0] = i; c.w[0] = 1; c.n = [0, 1, 0];
				c.target = [at[0], g.height, at[2]]; c.distance = at[1] - g.height; c.friction = g.friction;
				out.push(c);
				at = c.target;		// the sphere's contact from where the ground put it
			}
			if (!this.sphere) continue;
			const r = [at[0] - this.centre[0], at[1] - this.centre[1], at[2] - this.centre[2]], len = Math.hypot(r[0], r[1], r[2]), keep = this.radius + this.offset;
			if (!(len < keep)) continue;
			const c = collision.makeContact();
			c.count = 1; c.i[0] = i; c.w[0] = 1;
			c.n = len > 0 ? [r[0] / len, r[1] / len, r[2] / len] : [0, 1, 0];
			c.target = [0, 1, 2].map((k) => this.centre[k] + keep * c.n[k]);
			c.distance = len - keep;
			c.friction = this.friction;
			c.velocity = this.sphereVelocity(c.target, time);
			out.push(c);
		}
		if (this.funnelCollider) this.funnelCollider.findContacts(start || X, X, n, this.offset, this.friction, out);
		return out;
	}
}

// scene 'kind' (1 to 5) with 'quads' quads along each side (the ribbon: 2 x
// quads along, quads / 2 across) and the fabric's weight (g/m^2), as
// opencloth::MakeContactScene
export function makeContactScene(kind, quads = 20, gsm = 200) {
	const s = new ContactScene();
	s.kind = Math.min(Math.max(kind, 1), CONTACT_SCENES.length);
	// each grid's particles along a row and its rows (the GPU methods' textures)
	s.columns = s.rows = quads + 1;
	if (s.kind === 1) {
		s.cloth = levelCloth(quads, 2, 1.7, gsm);
		Object.assign(s, { sphere: true, centre: [0, 1, 0], radius: 0.5, friction: 0.3, duration: 5, lookAt: [0, 0.8, 0], viewDistance: 4.2, viewPitch: 25 });
	} else if (s.kind === 2 || s.kind === 5) {
		// the sphere rests on the ground; it grips (0.8), the ground lets the cloth slide (0.3)
		s.cloth = levelCloth(quads, 2, 1.2, gsm);
		if (s.kind === 5) {		// three cloths, each turned 15 degrees from the one below and 6 cm above it
			s.layers = 3;
			for (let k = 1; k < s.layers; k++) s.cloth = core.appendCloth(s.cloth, levelCloth(quads, 2, 1.2 + 0.06 * k, gsm, (Math.PI / 12) * k));
		}
		Object.assign(s, { sphere: true, centre: [0, 0.5, 0], radius: 0.5, friction: 0.8, groundFriction: 0.3, spin: 3, spinFrom: 1.5, duration: 8,
			lookAt: [0, 0.5, 0], viewDistance: 4.2, viewPitch: 35 });
	} else if (s.kind === 3) {
		// a ribbon 1 m long and a quarter of that wide, its ends turned where they are
		const along = 2 * quads, across = Math.max(2, Math.floor(quads / 2));
		s.columns = along + 1;
		s.rows = across + 1;
		s.cloth = core.makeGrid({ nx: along, ny: across, sizeU: 1, sizeV: 0.25, origin: [-0.5, 1.5, -0.125], gsm });
		Object.assign(s, { axisPoint: [0, 1.5, 0], axis: [1, 0, 0], duration: 8, twist: Math.PI / 8, squeeze: 0 });
		const p = s.cloth.particles;
		for (let j = 0; j <= across; j++)
			for (const i of [0, along]) {
				const k = j * (along + 1) + i;
				core.pin(s.cloth, k);
				s.held.push(k);
				s.heldStart.push([p.x[k], p.y[k], p.z[k]]);
			}
		Object.assign(s, { lookAt: [0, 1.3, 0], viewDistance: 1.8, viewYaw: 25, viewPitch: 20 });
	} else {
		// falls flat into the funnel, nothing held
		s.cloth = levelCloth(quads, 1, 2, gsm);
		s.neck = 0.7;
		s.funnel = collision.funnelMesh(0.8, 1.6, 0.25, s.neck);
		s.funnelCollider = new collision.MeshCollider();
		s.funnelCollider.build(s.funnel);
		Object.assign(s, { friction: 0.1, duration: 7, lookAt: [0, 1, 0], viewDistance: 3.6, viewPitch: 40 });
	}
	s.ground = { height: 0, friction: s.groundFriction < 0 ? s.friction : s.groundFriction };
	return s;
}
