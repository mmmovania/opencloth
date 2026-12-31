// Last modified: 31 December 2026
// ipc.js: incremental potential contact (#66) for the web app, as
// opencloth/ipc.h: after Li, Ferguson, Schneider, Langlois, Zorin, Panozzo,
// Jiang and Kaufman, "Incremental Potential Contact" (SIGGRAPH 2020), and its
// codimensional form for cloth (C-IPC, Li, Kaufman and Jiang, SIGGRAPH 2021).
//
// A step of implicit Euler is the minimum of the incremental potential
//
//   E(x) = sum m/(2 h^2) |x - x^|^2 + sum springs 1/2 ks (|xa - xb| - L)^2
//          + kappa sum contacts b(d),    x^ = x + h v + h^2 g,
//
// d the distance between a vertex and a triangle, two edges, or a particle
// and an obstacle (the ground, spheres, ellipsoids, a still triangle mesh),
// and the barrier b(d) = -(d - dhat)^2 ln(d / dhat) for d < dhat, 0 beyond,
// which grows without bound as d goes to 0. Newton's method: the gradient, a
// positive semi-definite Hessian (each spring's projected to its positive
// part, each contact's kappa b''(d) g g^T) solved by conjugate gradients with
// the diagonal as preconditioner, and a line search that keeps every pair at
// least a tenth of its distance apart (the step at most 0.9 d over the
// largest relative motion of the pair's two sides), then backtracks until
// the energy falls: the cloth never passes through itself. Lagged friction:
// each contact found at the step's start keeps its normal force kappa
// |b'(d)| and its normal for the step, and adds mu lambda f0(|u|), u its
// motion along the surface relative to the obstacle's (a spinning sphere's),
// f0 a smoothed |u| (sticking below epsilonV h). 'thickness': C-IPC's offset.
// Positions are vec arrays { x, y, z }; the particles { n, x, y, z, vx, vy,
// vz, mass, invMass } as core.js's.
import * as collision from './collision.js';
import { profileMethods } from './profile.js';

const barrier = (d, dhat) => { const u = d - dhat; return -u * u * Math.log(d / dhat); };
const barrier1 = (d, dhat) => { const u = d - dhat; return -2 * u * Math.log(d / dhat) - (u * u) / d; };
const barrier2 = (d, dhat) => { const u = d - dhat; return -2 * Math.log(d / dhat) - (4 * u) / d + (u * u) / (d * d); };
const vec = (n) => ({ x: new Float64Array(n), y: new Float64Array(n), z: new Float64Array(n) });
const dotV = (a, b) => { let s = 0; for (let i = 0; i < a.x.length; i++) s += a.x[i] * b.x[i] + a.y[i] * b.y[i] + a.z[i] * b.z[i]; return s; };
const copyV = (to, from) => { to.x.set(from.x); to.y.set(from.y); to.z.set(from.z); };

export class IpcSolver {
	constructor() {
		this.gravity = [0, -9.81, 0];
		this.dhat = 0.01;			// the barrier acts closer than this (m), beyond the thickness
		this.thickness = 0;			// C-IPC's offset (m): the cloth's pieces kept at least this far apart
		this.kappa = 0;				// the barrier's stiffness; 0: from the masses (ten times a particle's weight at dhat / 2)
		this.tolerance = 1e-3;		// Newton stops when no particle moves faster than this (m/s) more
		this.maxNewton = 30;
		this.maxCg = 200;
		this.cgTolerance = 1e-3;
		this.selfFriction = 0.3;	// between the cloth's layers
		this.groundFriction = 0;
		this.epsilonV = 1e-3;		// the speed below which a contact sticks (m/s)
		this.ground = -1e30;		// the ground's height (far below: none)
		this.spheres = [];			// { centre, radius, omega: [x, y, z] (rad/s), friction }
		this.ellipsoids = [];		// { inverse (column-major 4 x 4, world -> sphere space), radius, friction }
		this.obstacleMesh = null;
		this.meshFriction = 0;
	}

	// a still triangle mesh { vertices, triangles } (null: none), its friction
	setMesh(mesh, friction) {
		this.meshFriction = friction;
		if (mesh === this.obstacleMesh) return;
		this.obstacleMesh = mesh;
		if (!mesh) return;
		const nt = mesh.triangles.length / 3, boxes = new Float64Array(6 * nt), V = mesh.vertices, T = mesh.triangles;
		for (let t = 0; t < nt; t++) {
			const o = 6 * t;
			boxes[o] = boxes[o + 1] = boxes[o + 2] = 1e30; boxes[o + 3] = boxes[o + 4] = boxes[o + 5] = -1e30;
			for (let k = 0; k < 3; k++) {
				const v = V[T[3 * t + k]];
				for (let c = 0; c < 3; c++) { boxes[o + c] = Math.min(boxes[o + c], v[c]); boxes[o + 3 + c] = Math.max(boxes[o + 3 + c], v[c]); }
			}
		}
		this.meshTree = new collision.Bvh();
		this.meshTree.build(boxes, nt);
		this.query = new Float64Array(6);
	}

	// the cloth's triangles and edges for its contacts, the springs (core.makeSprings) for its elasticity
	init(cloth, springs) {
		this.springs = springs;
		this.mesh = collision.makeCollisionMesh(cloth);
		this.broad = new collision.BvhBroadPhase();
		this.candidates = { vt: [], ee: [] };
		const p = cloth.particles;
		let mass = 0, free = 0;
		for (let i = 0; i < p.n; i++) if (p.invMass[i] > 0) { mass += p.mass[i]; free++; }
		const m = free ? mass / free : 1, g = Math.hypot(...this.gravity) || 9.81;		// (with no gravity, the earth's: a weight of 0 left the barrier with no stiffness)
		this.kappaUsed = this.kappa > 0 ? this.kappa : (10 * m * g) / (Math.abs(barrier1(this.dhat / 2, this.dhat)) + 1e-12);
	}

	obstacleFriction(o) {
		if (o === -2) return this.selfFriction;
		if (o === -1) return this.groundFriction;
		if (o === -3) return this.meshFriction;
		return o < this.spheres.length ? this.spheres[o].friction : this.ellipsoids[o - this.spheres.length].friction;
	}
	// a point's first-order distance to ellipsoid k and its direction, or null
	ellipsoidDistance(k, x) {
		const e = this.ellipsoids[k], M = e.inverse, x0 = x[0], x1 = x[1], x2 = x[2];		// (in scalars: it runs for every particle)
		const q0 = M[0] * x0 + M[4] * x1 + M[8] * x2 + M[12], q1 = M[1] * x0 + M[5] * x1 + M[9] * x2 + M[13], q2 = M[2] * x0 + M[6] * x1 + M[10] * x2 + M[14];
		const len = Math.hypot(q0, q1, q2);
		if (len < 1e-12) return null;
		const u0 = q0 / len, u1 = q1 / len, u2 = q2 / len;
		// grad (|q| - radius) = J^T u, J the inverse's linear part (its columns)
		const g0 = u0 * M[0] + u1 * M[1] + u2 * M[2], g1 = u0 * M[4] + u1 * M[5] + u2 * M[6], g2 = u0 * M[8] + u1 * M[9] + u2 * M[10];
		const gl = Math.hypot(g0, g1, g2);
		if (gl < 1e-12) return null;
		return { d: (len - e.radius) / gl, n: [g0 / gl, g1 / gl, g2 / gl] };
	}
	// the mesh's triangles whose boxes meet the box of a and b grown by r: f(closest point)
	meshQuery(a, b, r, f) {
		const Q = this.query, V = this.obstacleMesh.vertices, T = this.obstacleMesh.triangles;
		for (let c = 0; c < 3; c++) { Q[c] = Math.min(a[c], b[c]) - r; Q[3 + c] = Math.max(a[c], b[c]) + r; }
		this.meshTree.query(Q, 0, (t) => f(collision.closestPointOnTriangle(a, V[T[3 * t]], V[T[3 * t + 1]], V[T[3 * t + 2]])));
	}

	// the contacts closer than dhat at X; reuse: the cloth's candidate pairs
	// maxStep() found over the motion (they cover the line search)
	findPairs(p, X, reuse = false) {
		const pairs = (this.pairs = []), dhat = this.dhat;
		const one = (i, n, d, obstacle) => pairs.push({ count: 1, i: [i], w: [1], n, d, obstacle });
		for (let i = 0; i < p.n; i++) {
			if (p.invMass[i] <= 0) continue;
			const xi = [X.x[i], X.y[i], X.z[i]];
			const dg = xi[1] - this.ground;
			if (dg < dhat && dg > 0) one(i, [0, 1, 0], dg, -1);
			this.spheres.forEach((s, k) => {
				const r = [xi[0] - s.centre[0], xi[1] - s.centre[1], xi[2] - s.centre[2]], len = Math.hypot(...r), ds = len - s.radius;
				if (ds < dhat && ds > 0 && len > 1e-12) one(i, r.map((c) => c / len), ds, k);
			});
			for (let k = 0; k < this.ellipsoids.length; k++) {
				const e = this.ellipsoidDistance(k, xi);
				if (e && e.d < dhat && e.d > 0) one(i, e.n, e.d, this.spheres.length + k);
			}
			if (this.obstacleMesh)
				this.meshQuery(xi, xi, dhat, (cp) => {
					const r = [xi[0] - cp[0], xi[1] - cp[1], xi[2] - cp[2]], dm = Math.hypot(...r);
					if (dm < dhat && dm > 1e-12) one(i, r.map((c) => c / dm), dm, -3);
				});
		}
		// the cloth's own: the pairs whose boxes, grown by dhat, overlap
		const m = this.mesh, T = m.triangles, E = m.edges, reach = dhat + this.thickness;
		if (!reuse) {
			this.boxes = collision.particleBoxes(X, null, p.n, reach, this.boxes);
			this.broad.find(m, this.boxes, this.candidates);
		}
		const take = (c) => {
			if (!c) return;
			const d = c.distance - this.thickness;		// (C-IPC's offset: the barrier beyond the cloth's thickness)
			if (d > 0 && d < dhat) pairs.push({ count: c.count, i: c.i.slice(0, c.count), w: c.w.slice(0, c.count), n: c.n, d, obstacle: -2 });
		};
		const vt = this.candidates.vt, ee = this.candidates.ee;
		for (let k = 0; k + 1 < vt.length; k += 2) {
			const t = vt[k + 1];
			take(collision.vertexTriangleProximity(vt[k], T[3 * t], T[3 * t + 1], T[3 * t + 2], X, reach));
		}
		for (let k = 0; k + 1 < ee.length; k += 2) {
			const e = ee[k], f = ee[k + 1];
			take(collision.edgeEdgeProximity(E[2 * e], E[2 * e + 1], E[2 * f], E[2 * f + 1], X, reach));
		}
	}

	// a friction contact's tangential motion u and f1(|u|) / |u|
	slide(f, X) {
		const d = [-f.moved[0], -f.moved[1], -f.moved[2]];
		for (let m = 0; m < f.count; m++) {
			const i = f.i[m], w = f.w[m];
			d[0] += w * (X.x[i] - this.start.x[i]); d[1] += w * (X.y[i] - this.start.y[i]); d[2] += w * (X.z[i] - this.start.z[i]);
		}
		const dn = d[0] * f.n[0] + d[1] * f.n[1] + d[2] * f.n[2], u = [d[0] - dn * f.n[0], d[1] - dn * f.n[1], d[2] - dn * f.n[2]];
		const y = Math.hypot(...u), eps = this.eps;
		return { u, y, scale: y < eps ? 2 / eps - y / (eps * eps) : 1 / y };
	}

	energyAt(p, X) {
		let e = 0;
		for (let i = 0; i < p.n; i++) {
			if (p.invMass[i] <= 0) continue;
			const dx = X.x[i] - this.hat.x[i], dy = X.y[i] - this.hat.y[i], dz = X.z[i] - this.hat.z[i];
			e += (p.mass[i] / (2 * this.h2)) * (dx * dx + dy * dy + dz * dz);
		}
		const s = this.springs;
		for (let k = 0; k < s.count; k++) {
			const a = s.a[k], b = s.b[k], l = Math.hypot(X.x[a] - X.x[b], X.y[a] - X.y[b], X.z[a] - X.z[b]) - s.rest[k];
			e += (s.ks[k] / 2) * l * l;
		}
		for (const c of this.pairs) e += this.kappaUsed * barrier(c.d, this.dhat);
		const eps = this.eps;
		for (const f of this.friction) {
			const y = this.slide(f, X).y;
			e += f.k * (y < eps ? (-y * y * y) / (3 * eps * eps) + (y * y) / eps + eps / 3 : y);
		}
		return e;
	}
	// the energy at X and the step h, for the tests
	energy(p, X, h) {
		this.h2 = h * h;
		if (!this.hat || this.hat.x.length !== p.n) {
			this.hat = vec(p.n);
			for (let i = 0; i < p.n; i++) {
				this.hat.x[i] = p.x[i] + h * p.vx[i] + this.h2 * this.gravity[0];
				this.hat.y[i] = p.y[i] + h * p.vy[i] + this.h2 * this.gravity[1];
				this.hat.z[i] = p.z[i] + h * p.vz[i] + this.h2 * this.gravity[2];
			}
		}
		this.friction = this.friction || [];
		this.eps = this.eps || this.epsilonV * h;
		this.findPairs(p, X);
		return this.energyAt(p, X);
	}

	gradient(p, X, g) {
		const n = p.n, h2 = this.h2;
		for (let i = 0; i < n; i++) {
			const k = p.invMass[i] > 0 ? p.mass[i] / h2 : 0;
			g.x[i] = k * (X.x[i] - this.hat.x[i]); g.y[i] = k * (X.y[i] - this.hat.y[i]); g.z[i] = k * (X.z[i] - this.hat.z[i]);
		}
		const s = this.springs;
		for (let k = 0; k < s.count; k++) {
			const a = s.a[k], b = s.b[k], dx = X.x[a] - X.x[b], dy = X.y[a] - X.y[b], dz = X.z[a] - X.z[b], len = Math.hypot(dx, dy, dz);
			if (len < 1e-12) continue;
			const c = (s.ks[k] * (len - s.rest[k])) / len;
			g.x[a] += c * dx; g.y[a] += c * dy; g.z[a] += c * dz;
			g.x[b] -= c * dx; g.y[b] -= c * dy; g.z[b] -= c * dz;
		}
		for (const c of this.pairs) {
			const b1 = this.kappaUsed * barrier1(c.d, this.dhat);
			for (let m = 0; m < c.count; m++) { const i = c.i[m], w = b1 * c.w[m]; g.x[i] += w * c.n[0]; g.y[i] += w * c.n[1]; g.z[i] += w * c.n[2]; }
		}
		for (const f of this.friction) {
			const { u, scale } = this.slide(f, X);
			for (let m = 0; m < f.count; m++) { const i = f.i[m], w = f.k * scale * f.w[m]; g.x[i] += w * u[0]; g.y[i] += w * u[1]; g.z[i] += w * u[2]; }
		}
		for (let i = 0; i < n; i++) if (p.invMass[i] <= 0) g.x[i] = g.y[i] = g.z[i] = 0;
	}

	// the Hessian's parts at X, once a Newton iteration
	prepare(X) {
		const s = this.springs;
		if (!this.springU || this.springU.length !== 3 * s.count) { this.springU = new Float64Array(3 * s.count); this.springAcross = new Float64Array(s.count); }
		for (let k = 0; k < s.count; k++) {
			const a = s.a[k], b = s.b[k], dx = X.x[a] - X.x[b], dy = X.y[a] - X.y[b], dz = X.z[a] - X.z[b], len = Math.hypot(dx, dy, dz);
			if (len < 1e-12) {
				this.springU[3 * k] = this.springU[3 * k + 1] = this.springU[3 * k + 2] = this.springAcross[k] = 0;
				continue;
			}
			this.springU[3 * k] = dx / len; this.springU[3 * k + 1] = dy / len; this.springU[3 * k + 2] = dz / len;
			this.springAcross[k] = Math.max(0, 1 - s.rest[k] / len);
		}
		this.pairK = this.pairs.map((c) => this.kappaUsed * barrier2(c.d, this.dhat));
		// friction: mu lambda f1(y) / y across the motion u, mu lambda f1'(y) along it
		const eps = this.eps;
		this.frictionParts = this.friction.map((f) => {
			const { u, y, scale } = this.slide(f, X);
			return { k: f.k * scale, along: f.k * (y < eps ? 2 / eps - (2 * y) / (eps * eps) : 0), dir: y > 1e-12 ? u.map((c) => c / y) : [0, 0, 0] };
		});
	}
	multiply(p, v, out) {
		const n = p.n, h2 = this.h2, s = this.springs, U = this.springU;
		for (let i = 0; i < n; i++) {
			const k = p.invMass[i] > 0 ? p.mass[i] / h2 : 0;
			out.x[i] = k * v.x[i]; out.y[i] = k * v.y[i]; out.z[i] = k * v.z[i];
		}
		for (let k = 0; k < s.count; k++) {
			const a = s.a[k], b = s.b[k], ux = U[3 * k], uy = U[3 * k + 1], uz = U[3 * k + 2], t = this.springAcross[k];
			const dx = v.x[a] - v.x[b], dy = v.y[a] - v.y[b], dz = v.z[a] - v.z[b], along = ux * dx + uy * dy + uz * dz, ks = s.ks[k];
			const fx = ks * (along * ux + t * (dx - along * ux)), fy = ks * (along * uy + t * (dy - along * uy)), fz = ks * (along * uz + t * (dz - along * uz));
			out.x[a] += fx; out.y[a] += fy; out.z[a] += fz;
			out.x[b] -= fx; out.y[b] -= fy; out.z[b] -= fz;
		}
		// (the contacts and the friction in scalars: this runs every CG iteration)
		const pairs = this.pairs, pairK = this.pairK;
		for (let j = 0; j < pairs.length; j++) {
			const c = pairs[j], n0 = c.n[0], n1 = c.n[1], n2 = c.n[2];
			let gv = 0;
			for (let m = 0; m < c.count; m++) { const i = c.i[m]; gv += c.w[m] * (n0 * v.x[i] + n1 * v.y[i] + n2 * v.z[i]); }
			const k = pairK[j] * gv;
			for (let m = 0; m < c.count; m++) { const i = c.i[m], w = k * c.w[m]; out.x[i] += w * n0; out.y[i] += w * n1; out.z[i] += w * n2; }
		}
		const friction = this.friction, parts = this.frictionParts;
		for (let j = 0; j < friction.length; j++) {
			const f = friction[j], fp = parts[j], fn = f.n;
			let s0 = 0, s1 = 0, s2 = 0;
			for (let m = 0; m < f.count; m++) { const i = f.i[m]; s0 += f.w[m] * v.x[i]; s1 += f.w[m] * v.y[i]; s2 += f.w[m] * v.z[i]; }
			const sn = s0 * fn[0] + s1 * fn[1] + s2 * fn[2], p0 = s0 - sn * fn[0], p1 = s1 - sn * fn[1], p2 = s2 - sn * fn[2], e = fp.dir;
			const ed = (fp.along - fp.k) * (e[0] * p0 + e[1] * p1 + e[2] * p2);
			const t0 = fp.k * p0 + ed * e[0], t1 = fp.k * p1 + ed * e[1], t2 = fp.k * p2 + ed * e[2];
			for (let m = 0; m < f.count; m++) { const i = f.i[m], w = f.w[m]; out.x[i] += w * t0; out.y[i] += w * t1; out.z[i] += w * t2; }
		}
		for (let i = 0; i < n; i++) if (p.invMass[i] <= 0) out.x[i] = out.y[i] = out.z[i] = 0;
	}
	diagonal(p, X, dg) {
		const n = p.n, s = this.springs;
		for (let i = 0; i < n; i++) { const m = p.invMass[i] > 0 ? p.mass[i] / this.h2 : 1; dg.x[i] = dg.y[i] = dg.z[i] = m; }
		for (let k = 0; k < s.count; k++) {
			const a = s.a[k], b = s.b[k], dx = X.x[a] - X.x[b], dy = X.y[a] - X.y[b], dz = X.z[a] - X.z[b], len = Math.hypot(dx, dy, dz);
			if (len < 1e-12) continue;
			const ux = dx / len, uy = dy / len, uz = dz / len, t = Math.max(0, 1 - s.rest[k] / len), ks = s.ks[k];
			const kx = ks * (ux * ux + t * (1 - ux * ux)), ky = ks * (uy * uy + t * (1 - uy * uy)), kz = ks * (uz * uz + t * (1 - uz * uz));
			dg.x[a] += kx; dg.y[a] += ky; dg.z[a] += kz;
			dg.x[b] += kx; dg.y[b] += ky; dg.z[b] += kz;
		}
		for (const c of this.pairs) {
			const k = this.kappaUsed * barrier2(c.d, this.dhat);
			for (let m = 0; m < c.count; m++) {
				const i = c.i[m], w = k * c.w[m] * c.w[m];
				dg.x[i] += w * c.n[0] * c.n[0]; dg.y[i] += w * c.n[1] * c.n[1]; dg.z[i] += w * c.n[2] * c.n[2];
			}
		}
		this.friction.forEach((f, j) => {
			const fp = this.frictionParts[j], e = fp.dir, k = fp.k, a = fp.along - k;
			const pd = [0, 1, 2].map((c) => k * (1 - f.n[c] * f.n[c]) + a * e[c] * e[c]);
			for (let m = 0; m < f.count; m++) {
				const i = f.i[m], w = f.w[m] * f.w[m];
				dg.x[i] += w * pd[0]; dg.y[i] += w * pd[1]; dg.z[i] += w * pd[2];
			}
		});
	}
	// H dir = -g by conjugate gradients with the diagonal as preconditioner; the iterations
	solve(p, X, g, dir) {
		const n = p.n, { r, z, s, q, diag } = this.work;
		this.prepare(X);
		this.diagonal(p, X, diag);
		dir.x.fill(0); dir.y.fill(0); dir.z.fill(0);
		for (let i = 0; i < n; i++) { r.x[i] = -g.x[i]; r.y[i] = -g.y[i]; r.z[i] = -g.z[i]; }
		const precondition = () => { for (let i = 0; i < n; i++) { z.x[i] = r.x[i] / diag.x[i]; z.y[i] = r.y[i] / diag.y[i]; z.z[i] = r.z[i] / diag.z[i]; } };
		precondition();
		copyV(s, z);
		let rz = dotV(r, z), it = 0;
		const stop = this.cgTolerance * this.cgTolerance * dotV(r, r);
		for (; it < this.maxCg; it++) {
			if (dotV(r, r) <= stop) break;
			this.multiply(p, s, q);
			const sq = dotV(s, q);
			if (!(sq > 0)) break;
			const a = rz / sq;
			for (let i = 0; i < n; i++) {
				dir.x[i] += a * s.x[i]; dir.y[i] += a * s.y[i]; dir.z[i] += a * s.z[i];
				r.x[i] -= a * q.x[i]; r.y[i] -= a * q.y[i]; r.z[i] -= a * q.z[i];
			}
			precondition();
			const rz2 = dotV(r, z), beta = rz2 / rz;
			rz = rz2;
			for (let i = 0; i < n; i++) { s.x[i] = z.x[i] + beta * s.x[i]; s.y[i] = z.y[i] + beta * s.y[i]; s.z[i] = z.z[i] + beta * s.z[i]; }
		}
		return it;
	}

	// the largest step along dir that keeps every pair 10 % of its distance
	// apart: a pair's distance falls by at most the largest relative motion of
	// a vertex of one side and one of the other (an obstacle's: the particle's)
	maxStep(p, X, dir) {
		const n = p.n;
		let alpha = 1;
		const speed = (this.speed = this.speed && this.speed.length === n ? this.speed : new Float64Array(n));
		for (let i = 0; i < n; i++) speed[i] = Math.hypot(dir.x[i], dir.y[i], dir.z[i]);
		for (let i = 0; i < n; i++) {
			if (p.invMass[i] <= 0 || speed[i] <= 0) continue;
			const xi = [X.x[i], X.y[i], X.z[i]], di = [dir.x[i], dir.y[i], dir.z[i]], dg = xi[1] - this.ground;
			if (di[1] < 0 && dg > 0) alpha = Math.min(alpha, (0.9 * dg) / -di[1]);
			for (const s of this.spheres) {
				const ds = Math.hypot(xi[0] - s.centre[0], xi[1] - s.centre[1], xi[2] - s.centre[2]) - s.radius;
				if (ds > 0 && ds < speed[i]) alpha = Math.min(alpha, (0.9 * ds) / speed[i]);
			}
			for (let k = 0; k < this.ellipsoids.length; k++) {
				const e = this.ellipsoidDistance(k, xi);
				if (e && e.d > 0 && e.d < speed[i]) alpha = Math.min(alpha, (0.9 * e.d) / speed[i]);
			}
			if (this.obstacleMesh)
				this.meshQuery(xi, [xi[0] + di[0], xi[1] + di[1], xi[2] + di[2]], this.dhat, (cp) => {
					const dm = Math.hypot(xi[0] - cp[0], xi[1] - cp[1], xi[2] - cp[2]);
					if (dm > 0 && dm < speed[i]) alpha = Math.min(alpha, (0.9 * dm) / speed[i]);
				});
		}
		// the cloth's pairs that the motion could bring together
		const trial = this.work.trial;
		for (let i = 0; i < n; i++) { trial.x[i] = X.x[i] + dir.x[i]; trial.y[i] = X.y[i] + dir.y[i]; trial.z[i] = X.z[i] + dir.z[i]; }
		const m = this.mesh, T = m.triangles, E = m.edges, th = this.thickness;
		this.boxes = collision.particleBoxes(X, trial, n, this.dhat + th, this.boxes);
		this.broad.find(m, this.boxes, this.candidates);
		const rel = (a, b) => Math.hypot(dir.x[a] - dir.x[b], dir.y[a] - dir.y[b], dir.z[a] - dir.z[b]);
		const bound = (c, move) => { if (c && c.distance - th < move) alpha = Math.min(alpha, (0.9 * Math.max(0, c.distance - th)) / move); };
		const vt = this.candidates.vt, ee = this.candidates.ee;
		for (let k = 0; k + 1 < vt.length; k += 2) {
			const t = vt[k + 1], v = vt[k], a = T[3 * t], b = T[3 * t + 1], c = T[3 * t + 2];
			// how fast the two sides can close: the largest relative motion of a vertex of one and one of the other
			const move = Math.max(rel(v, a), rel(v, b), rel(v, c));
			if (move <= 0) continue;
			bound(collision.vertexTriangleProximity(v, a, b, c, X, move + th), move);
		}
		for (let k = 0; k + 1 < ee.length; k += 2) {
			const e = ee[k], f = ee[k + 1], a = E[2 * e], b = E[2 * e + 1], q1 = E[2 * f], q2 = E[2 * f + 1];
			const move = Math.max(rel(a, q1), rel(a, q2), rel(b, q1), rel(b, q2));
			if (move <= 0) continue;
			bound(collision.edgeEdgeProximity(a, b, q1, q2, X, move + th), move);
		}
		return Math.max(alpha, 0);
	}

	// one implicit Euler step of h: x and v updated; external: more forces (N)
	// on the particles ({ x, y, z }, e.g. the wind), or null. The stats:
	// { newton, cg, contacts, minDistance, minStep, converged }
	step(p, h, external = null) {
		const n = p.n, stats = { newton: 0, cg: 0, contacts: 0, minDistance: 0, minStep: 1, converged: false };
		this.h2 = h * h;
		if (!this.work || this.work.r.x.length !== n)
			this.work = { r: vec(n), z: vec(n), s: vec(n), q: vec(n), diag: vec(n), trial: vec(n), grad: vec(n), dir: vec(n) };
		const hat = (this.hat = this.hat && this.hat.x.length === n ? this.hat : vec(n)), x = (this.x = this.x && this.x.x.length === n ? this.x : vec(n));
		const g = this.gravity;
		for (let i = 0; i < n; i++) {
			x.x[i] = p.x[i]; x.y[i] = p.y[i]; x.z[i] = p.z[i];
			if (p.invMass[i] <= 0) { hat.x[i] = p.x[i]; hat.y[i] = p.y[i]; hat.z[i] = p.z[i]; continue; }
			let ax = g[0], ay = g[1], az = g[2];
			if (external) { ax += p.invMass[i] * external.x[i]; ay += p.invMass[i] * external.y[i]; az += p.invMass[i] * external.z[i]; }
			hat.x[i] = p.x[i] + h * p.vx[i] + this.h2 * ax; hat.y[i] = p.y[i] + h * p.vy[i] + this.h2 * ay; hat.z[i] = p.z[i] + h * p.vz[i] + this.h2 * az;
		}
		// Newton from the start positions, which are free of intersections
		this.start = { x: Float64Array.from(x.x), y: Float64Array.from(x.y), z: Float64Array.from(x.z) };
		this.eps = this.epsilonV * h;
		this.friction = [];
		this.findPairs(p, x);
		// the lagged friction: each contact now, its normal force and normal for the step
		for (const c of this.pairs) {
			const mu = this.obstacleFriction(c.obstacle);
			if (mu <= 0) continue;
			let moved = [0, 0, 0];
			if (c.obstacle >= 0 && c.obstacle < this.spheres.length) {
				const s = this.spheres[c.obstacle], i = c.i[0], w = s.omega || [0, 0, 0];
				const r = [x.x[i] - s.centre[0], x.y[i] - s.centre[1], x.z[i] - s.centre[2]];
				moved = [h * (w[1] * r[2] - w[2] * r[1]), h * (w[2] * r[0] - w[0] * r[2]), h * (w[0] * r[1] - w[1] * r[0])];
			}
			this.friction.push({ count: c.count, i: c.i, w: c.w, n: c.n, moved, k: mu * this.kappaUsed * Math.abs(barrier1(c.d, this.dhat)) });
		}
		const { grad, dir, trial } = this.work;
		let energy = this.energyAt(p, x);
		for (let it = 0; it < this.maxNewton; it++) {
			stats.newton = it + 1;
			this.gradient(p, x, grad);
			stats.cg += this.solve(p, x, grad, dir);
			let biggest = 0;
			for (let i = 0; i < n; i++) biggest = Math.max(biggest, Math.hypot(dir.x[i], dir.y[i], dir.z[i]));
			if (biggest / h < this.tolerance) { stats.converged = true; break; }
			// the line search: no closer than 10 % of any distance, then backtracking
			let alpha = this.maxStep(p, x, dir);
			const slope = dotV(grad, dir);
			for (let k = 0; k < 30; k++) {
				for (let i = 0; i < n; i++) { trial.x[i] = x.x[i] + alpha * dir.x[i]; trial.y[i] = x.y[i] + alpha * dir.y[i]; trial.z[i] = x.z[i] + alpha * dir.z[i]; }
				this.findPairs(p, trial, true);
				const e = this.energyAt(p, trial);
				if (e <= energy + 1e-4 * alpha * slope || alpha < 1e-6) { energy = e; break; }
				alpha /= 2;
			}
			stats.minStep = Math.min(stats.minStep, alpha);
			copyV(x, trial);
			if ((alpha * biggest) / h < this.tolerance) break;		// stalled: the line search makes no headway
		}
		stats.contacts = this.pairs.length;
		for (const c of this.pairs) if (stats.minDistance === 0 || c.d < stats.minDistance) stats.minDistance = c.d;
		// the velocities from the motion
		for (let i = 0; i < n; i++) {
			if (p.invMass[i] <= 0) continue;
			p.vx[i] = (x.x[i] - p.x[i]) / h; p.vy[i] = (x.y[i] - p.y[i]) / h; p.vz[i] = (x.z[i] - p.z[i]) / h;
			p.x[i] = x.x[i]; p.y[i] = x.y[i]; p.z[i] = x.z[i];
		}
		return stats;
	}
}

// the Statistics panel's stage (profile.js), with the C++ core's name
profileMethods(IpcSolver, { step: 'IpcSolver::Step' });
