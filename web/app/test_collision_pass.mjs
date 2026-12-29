// Last modified: 29 December 2026
// test_collision_pass.mjs: the web app's collision pass (collision.js,
// CollisionPass, with SelfCollision's rigid impact zones and untangle()),
// checked as core/tests/test_collision_pass.cpp and test_ccd.cpp check the
// C++ core: an upper sheet falling through a lower one in a step stays above
// it with CCD; self-collision's friction; a stack pressed onto the ground;
// the ground's friction; the velocity-level self-collision of the
// force-based methods; predictive contacts; rigid impact zones; untangling;
// Offset Geometric Contact's sets (#96, as core/tests/test_ogc.cpp).
// Run with Node.js 18 or later:
//
//   node web/app/test_collision_pass.mjs
//
// Exit code 1 if a check failed.
import * as core from './core.js';
import * as col from './collision.js';
import { makeContactScene } from './contact_scenes.js';

let checks = 0, failed = 0;
function check(ok, what) {
	checks++;
	if (!ok) { failed++; console.log(`FAILED: ${what}`); }
	else console.log(`ok: ${what}`);
}
const half = 81;		// particles per sheet
const h = 1 / 60;

// two level 1 m sheets of 8 x 8 quads, the lower at y0, the upper 'gap' above
// it (shifted by dx, dz)
function twoSheets(y0, gap, dx = 0, dz = 0) {
	const sheet = (y, ox, oz) => core.makeGrid({ nx: 8, ny: 8, sizeU: 1, sizeV: 1, origin: [-0.5 + ox, y, -0.5 + oz] });
	return core.appendCloth(sheet(y0, 0, 0), sheet(y0 + gap, dx, dz));
}
const copy = (p) => ({ x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z) });
const crossings = (pass, X) => col.findIntersections(pass.self.mesh, X).length;
const groundContact = (i, X, friction) => {
	const c = col.makeContact();
	c.count = 1; c.i[0] = i; c.w[0] = 1; c.n = [0, 1, 0];
	c.target = [X.x[i], 0, X.z[i]]; c.distance = X.y[i]; c.friction = friction;
	return c;
};

// the upper sheet falls 10 cm through the lower one in one step
for (let mode = 0; mode < 4; mode++) {		// 0 no pass; 1 CCD only; 2 self-collision only; 3 both
	const c = twoSheets(1, 0.05), p = c.particles, X0 = copy(p), X = copy(p);
	for (let i = half; i < p.n; i++) X.y[i] -= 0.1;
	const pass = new col.CollisionPass();
	pass.init(c, 0.125);
	pass.ccd = (mode & 1) !== 0;
	pass.selfCollision = (mode & 2) !== 0;
	if (mode) pass.apply(X0, X, p.invMass, h, null);
	let gap = 1;
	for (let i = 0; i < half; i++) gap = Math.min(gap, X.y[half + i] - X.y[i]);
	const n = crossings(pass, X);
	if (mode === 0 || mode === 2) check(gap < 0, `mode ${mode}: the upper sheet ends under the lower (gap ${gap.toFixed(4)} m)`);
	else check(n === 0 && gap > 0.009, `mode ${mode}: CCD keeps it above, ${n} crossings, gap ${gap.toFixed(4)} m`);
}

// self-collision friction: the upper sheet slides 5 cm sideways while pressed
// into the lower: with friction it slides less
{
	const slid = [0, 0];
	for (let f = 0; f < 2; f++) {
		const c = twoSheets(1, 0.009), p = c.particles, X0 = copy(p), X = copy(p);
		for (let i = half; i < p.n; i++) { X.x[i] += 0.05; X.y[i] -= 0.004; }
		const pass = new col.CollisionPass();
		pass.init(c, 0.125);
		pass.ccd = false;
		pass.selfFriction = f ? 0.5 : 0;
		pass.apply(X0, X, p.invMass, h, null);
		let sum = 0;
		for (let i = half; i < p.n; i++) sum += X.x[i] - X0.x[i];
		slid[f] = sum / half;
	}
	check(slid[0] > 0.045 && slid[1] < slid[0] - 0.002, `self friction: slid ${slid[0].toFixed(4)} m without, ${slid[1].toFixed(4)} m with`);
}

// a stack pressed onto the ground: the layers come apart without the lower going into it
{
	const c = twoSheets(0.001, 0.02), p = c.particles, X0 = copy(p), X = copy(p);
	for (let i = half; i < p.n; i++) X.y[i] = 0.004;
	const pass = new col.CollisionPass();
	pass.init(c, 0.125);
	const obstacles = (A, start, out) => { for (let i = 0; i < p.n; i++) if (A.y[i] < 0.002) out.push(groundContact(i, A, 0.5)); };
	pass.apply(X0, X, p.invMass, h, obstacles);
	let lowest = 1, gap = 1;
	for (let i = 0; i < p.n; i++) lowest = Math.min(lowest, X.y[i]);
	for (let i = 0; i < half; i++) gap = Math.min(gap, X.y[half + i] - X.y[i]);
	check(lowest > -1e-3 && gap > 0.005 && crossings(pass, X) === 0, `stack on the ground: lowest ${lowest.toFixed(4)} m, gap ${gap.toFixed(4)} m`);
}

// the obstacles' friction: a particle sliding 10 cm along the ground while
// pressed 1 cm into it slides less with friction 0.5 than with none
{
	const moved = [0, 0];
	for (let f = 0; f < 2; f++) {
		const c = twoSheets(0, 0.5), p = c.particles, X0 = copy(p), X = copy(p);
		X.x[0] += 0.1; X.y[0] -= 0.01;
		const pass = new col.CollisionPass();
		pass.init(c, 0.125);
		pass.selfCollision = pass.ccd = false;
		pass.apply(X0, X, p.invMass, h, (A, start, out) => { if (A.y[0] < 0) out.push(groundContact(0, A, f ? 0.5 : 0)); });
		moved[f] = X.x[0] - X0.x[0];
		check(Math.abs(X.y[0]) < 1e-6, `ground friction ${f ? 0.5 : 0}: on the ground`);
	}
	check(Math.abs(moved[0] - 0.1) < 1e-6 && moved[1] < 0.096, `ground friction: slid ${moved[0].toFixed(4)} m without, ${moved[1].toFixed(4)} m with`);
}

// velocity-level self-collision: the upper sheet coming down at 1 m/s onto
// the lower, 5 cm below; ten frames of ten substeps, the pairs gathered
// ahead at each frame's start
{
	const c = twoSheets(1, 0.05), p = c.particles, X = copy(p), V = { x: new Float64Array(p.n), y: new Float64Array(p.n), z: new Float64Array(p.n) };
	for (let i = half; i < p.n; i++) V.y[i] = -1;
	const pass = new col.CollisionPass();
	pass.init(c, 0.125);
	const frame = 1 / 60, sub = frame / 10;
	let momentum0 = 0;
	for (let i = 0; i < p.n; i++) momentum0 += p.mass[i] * V.y[i];
	for (let f = 0; f < 10; f++) {
		const A = copy(X);
		for (let i = 0; i < p.n; i++) { A.x[i] += frame * V.x[i]; A.y[i] += frame * V.y[i]; A.z[i] += frame * V.z[i]; }
		pass.gatherAhead(X, A);
		for (let k = 0; k < 10; k++) {
			for (let i = 0; i < p.n; i++) { X.x[i] += sub * V.x[i]; X.y[i] += sub * V.y[i]; X.z[i] += sub * V.z[i]; }
			pass.applyVelocities(X, V, p.invMass, sub);
		}
	}
	let low = 1, high = -1, upper = 0, lower = 0, mu = 0, ml = 0, momentum = 0;
	for (let i = 0; i < half; i++) {
		low = Math.min(low, X.y[half + i]); high = Math.max(high, X.y[i]);
		upper += p.mass[half + i] * V.y[half + i]; mu += p.mass[half + i];
		lower += p.mass[i] * V.y[i]; ml += p.mass[i];
	}
	for (let i = 0; i < p.n; i++) momentum += p.mass[i] * V.y[i];
	const gap = low - high, closing = lower / ml - upper / mu;
	check(gap > 0.5 * pass.effectiveThickness() && gap < 0.02, `velocities: gap ${gap.toFixed(4)} m`);
	check(Math.abs(closing) < 0.01 && upper / mu > -0.6, `velocities: stopped together (${(upper / mu).toFixed(4)}, ${(lower / ml).toFixed(4)} m/s)`);
	check(Math.abs(momentum - momentum0) < 1e-4 * Math.abs(momentum0), `velocities: momentum kept (${momentum0.toFixed(6)} -> ${momentum.toFixed(6)})`);
	check(crossings(pass, X) === 0, 'velocities: no crossings');
}

// predictive contacts (#34): a PBD-like step (predict, contacts kept in four
// iterations, then apply() and the velocities from the positions): the upper
// sheet comes to rest on the lower, the CCD has nothing to resolve
{
	const c = twoSheets(1, 0.05), p = c.particles, X = copy(p), V = { x: new Float64Array(p.n), y: new Float64Array(p.n), z: new Float64Array(p.n) };
	for (let i = half; i < p.n; i++) V.y[i] = -1;
	const pass = new col.CollisionPass();
	pass.init(c, 0.125);
	let ccd = 0, predicted = 0;
	for (let f = 0; f < 20; f++) {
		const Q = copy(X);
		for (let i = 0; i < p.n; i++) { Q.x[i] += h * V.x[i]; Q.y[i] += h * V.y[i]; Q.z[i] += h * V.z[i]; }
		predicted += pass.predict(X, Q, null);
		for (let it = 0; it < 4; it++) pass.constrain(Q, p.invMass);
		ccd += pass.apply(X, Q, p.invMass, h, null).ccd.contacts;
		for (let i = 0; i < p.n; i++) {
			V.x[i] = (Q.x[i] - X.x[i]) / h; V.y[i] = (Q.y[i] - X.y[i]) / h; V.z[i] = (Q.z[i] - X.z[i]) / h;
			X.x[i] = Q.x[i]; X.y[i] = Q.y[i]; X.z[i] = Q.z[i];
		}
	}
	let low = 1, high = -1;
	for (let i = 0; i < half; i++) { low = Math.min(low, X.y[half + i]); high = Math.max(high, X.y[i]); }
	check(predicted > 0 && ccd === 0, `predictive: ${predicted} predicted, ${ccd} left for the CCD`);
	check(low - high > 0.9 * pass.effectiveThickness() && low - high < 0.03 && crossings(pass, X) === 0, `predictive: gap ${(low - high).toFixed(4)} m, no crossings`);
}

// rigid impact zones (#36): no resolve passes, the upper sheet tilting
// through the lower; free, the crossing pairs move as rigid bodies, nothing
// crosses or is put back, the momentum of the motion is kept; the lower
// sheet pinned, the zones stay where they started
for (let pinned = 0; pinned < 2; pinned++) {
	const make = () => {
		const c = twoSheets(0, 0.05, 0.013, 0.017);
		if (pinned) for (let i = 0; i < half; i++) core.pin(c, i);
		return c;
	};
	const c = make(), p = c.particles, X0 = copy(p), X = copy(p);
	for (let i = half; i < p.n; i++) { X.y[i] -= 0.1 * (X.x[i] + 0.5); X.x[i] += 0.02; }
	let m0 = [0, 0, 0];
	for (let i = 0; i < p.n; i++) if (p.invMass[i] > 0) { m0[0] += p.mass[i] * (X.x[i] - X0.x[i]); m0[1] += p.mass[i] * (X.y[i] - X0.y[i]); m0[2] += p.mass[i] * (X.z[i] - X0.z[i]); }
	const self = new col.SelfCollision();
	self.init(c);
	self.passes = 0;
	const before = col.findIntersections(self.mesh, X).length;
	const st = self.resolve(X0, X, p.invMass);
	let m = [0, 0, 0];
	for (let i = 0; i < p.n; i++) if (p.invMass[i] > 0) { m[0] += p.mass[i] * (X.x[i] - X0.x[i]); m[1] += p.mass[i] * (X.y[i] - X0.y[i]); m[2] += p.mass[i] * (X.z[i] - X0.z[i]); }
	const name = pinned ? 'pinned' : 'free';
	check(before > 0 && st.zones > 0 && st.zoneIterations > 0 && st.frozen === 0, `impact zones (lower ${name}): ${before} crossings, ${st.zones} zones of ${st.zoneParticles} particles, ${st.frozen} put back`);
	check(col.findIntersections(self.mesh, X).length === 0, `impact zones (lower ${name}): no crossings after`);
	if (pinned) {
		let still = true;
		for (let j = 0; j < half; j++) still &&= X.y[j] === 0;
		check(still, 'impact zones: the pinned sheet where it was');
	} else {
		const d = Math.hypot(m[0] - m0[0], m[1] - m0[1], m[2] - m0[2]);
		check(d < 1e-4 * Math.hypot(...m0), `impact zones: the momentum kept (${d.toExponential(1)})`);
	}
	// without the zones the last fail-safe puts particles back
	const c2 = make(), q = c2.particles, Y = copy(q);
	for (let i = half; i < q.n; i++) { Y.y[i] -= 0.1 * (Y.x[i] + 0.5); Y.x[i] += 0.02; }
	const plain = new col.SelfCollision();
	plain.init(c2);
	plain.passes = 0;
	plain.impactZones = false;
	const st2 = plain.resolve(X0, Y, q.invMass);
	check(st2.frozen > 0 && st2.zones === 0 && col.findIntersections(plain.mesh, Y).length === 0, `without zones (lower ${name}): ${st2.frozen} put back, no crossings`);
}

// untangling (#37): the upper sheet has a patch pushed 3 cm through the
// lower, or its border row (a curve that runs off the cloth); the pass, from
// a start already tangled, moves them back round after round
for (let open = 0; open < 2; open++) {
	const c = twoSheets(1, 0.05, 0.013, 0.017), p = c.particles;
	const pushed = [];
	for (let r = 0; r < 9; r++)
		for (let k = 0; k < 9; k++)
			if (open ? r === 0 : r >= 3 && r <= 5 && k >= 3 && k <= 5) pushed.push(half + r * 9 + k);
	const X = copy(p);
	for (const i of pushed) X.y[i] = 1 - 0.03;
	const pass = new col.CollisionPass();
	pass.init(c, 0.125);
	const before = crossings(pass, X);
	let rounds = 0, regions = 0;
	for (; rounds < 20; rounds++) {
		const st = pass.apply(copy(X), X, p.invMass, h, null);
		if (rounds === 0) regions = st.untangle.regions;
		if (st.untangle.intersections === 0) break;
	}
	const after = crossings(pass, X);
	const above = pushed.every((i) => X.y[i] > 1);
	check(before > 0 && after === 0 && above && (open || regions >= 1),
		`untangle (${open ? 'border row' : 'patch'}): ${before} crossings, ${regions} regions through, ${rounds} rounds, ${after} after`);
}

// the thickness: at most maxThickness x the spacing
{
	const c = twoSheets(1, 0.5), pass = new col.CollisionPass();
	pass.init(c, 0.025);
	const thin = pass.effectiveThickness();
	pass.init(c, 0.125);
	check(Math.abs(thin - 0.005) < 1e-9 && Math.abs(pass.effectiveThickness() - 0.01) < 1e-9, 'the thickness at most a fifth of the spacing');
}

// the contact benchmark scenes (#64): the cloths, the twisted ribbon's ends
// half a turn each after 8 s, the sphere's spin and contacts, the funnel's
{
	const sizes = [441, 441, 451, 441, 1323];
	for (let k = 1; k <= 5; k++) {
		const s = makeContactScene(k);
		check(s.cloth.particles.n === sizes[k - 1], `scene ${k}: ${s.cloth.particles.n} particles`);
	}
	const twist = makeContactScene(3), p = twist.cloth.particles;
	check(twist.held.length === 22 && twist.held.every((i) => p.invMass[i] === 0), 'twist: 22 held particles, pinned');
	let ok = true;
	twist.held.forEach((i, k) => {
		const x = twist.heldPosition(k, 8), s0 = twist.heldStart[k];
		// half a turn about the x axis through (0, 1.5, 0): z and y - 1.5 change sign
		ok &&= Math.abs(x[0] - s0[0]) < 1e-9 && Math.abs(x[2] + s0[2]) < 1e-6 && Math.abs(x[1] - 1.5 + (s0[1] - 1.5)) < 1e-6;
	});
	check(ok, 'twist: each end half a turn after 8 s');
	const v = { x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z), vx: new Float64Array(p.n), vy: new Float64Array(p.n), vz: new Float64Array(p.n) };
	twist.moveHeld(1, v);
	const k0 = 0, i0 = twist.held[k0], x1 = twist.heldPosition(k0, 1), x2 = twist.heldPosition(k0, 1 + 1e-6);
	check(Math.abs(v.vy[i0] - (x2[1] - x1[1]) / 1e-6) < 1e-4 && Math.abs(v.vz[i0] - (x2[2] - x1[2]) / 1e-6) < 1e-4, 'twist: moveHeld() gives the rate the ends move at');
	const spin = makeContactScene(2);
	check(spin.sphereSpin(1) === 0 && Math.abs(spin.sphereSpin(3) - 3) < 1e-12 && Math.abs(spin.sphereAngle(8) - 3 * 6) < 1e-12, 'rotating sphere: spin and angle');
	const X = { x: [0.3], y: [0.5], z: [0], }, out = spin.findContacts(X, null, 1, 3, []);
	check(out.length === 1 && Math.abs(out[0].target[0] - 0.52) < 1e-9 && Math.abs(out[0].velocity[2] + 3 * 0.52) < 1e-9 && out[0].friction === 0.8,
		'rotating sphere: a particle inside is put 2 cm off it, moving with its surface');
	const below = spin.findContacts({ x: [2], y: [-0.01], z: [0] }, null, 1, 0, []);
	check(below.length === 1 && below[0].target[1] === 0 && below[0].friction === 0.3, 'rotating sphere: the ground, friction 0.3');
	const funnel = makeContactScene(4), wall = funnel.findContacts({ x: [0.6], y: [1.1], z: [0] }, { x: [0.4], y: [1.1], z: [0] }, 1, 0, []);
	check(wall.length === 1 && wall[0].friction === 0.1, 'funnel: a path through its wall is caught');
}

// ---------------------------------------------------------------- Offset Geometric Contact (#96)
{
	const mesh = (n, triangles) => col.makeCollisionMesh({ particles: { n }, triangles: Uint32Array.from(triangles) });
	const pos = (points) => { const X = core.makeVecArray(points.length); points.forEach((q, i) => { X.x[i] = q[0]; X.y[i] = q[1]; X.z[i] = q[2]; }); return X; };
	const count = (m, topo, p, X, r, ogc) => {
		const found = [];
		for (let t = 0; t < m.numTriangles; t++) {
			const a = m.triangles[3 * t], b = m.triangles[3 * t + 1], c = m.triangles[3 * t + 2];
			if (p === a || p === b || p === c) continue;
			const k = ogc ? col.ogcVertexTriangle(topo, p, t, a, b, c, X, r) : col.vertexTriangleProximity(p, a, b, c, X, r);
			if (k) found.push(k);
		}
		return found;
	};
	// a square of two triangles sharing (0, 2); a vertex 5 mm over the diagonal, a corner, an inside
	const m = mesh(5, [0, 1, 2, 0, 2, 3]), topo = col.ogcTopology(m), r = 0.01;
	const X = pos([[0, 0, 0], [1, 0, 0], [1, 0, 1], [0, 0, 1], [0.5, 0.005, 0.5]]);
	const diagonal = count(m, topo, 4, X, r, true);
	check(count(m, topo, 4, X, r, false).length === 2 && diagonal.length === 1 && Math.abs(diagonal[0].distance - 0.005) < 1e-9,
		'OGC: a vertex over the edge two triangles share, two proximity contacts, one OGC contact');
	X.x[4] = 0; X.z[4] = 0;
	check(count(m, topo, 4, X, r, false).length === 2 && count(m, topo, 4, X, r, true).length === 1, 'OGC: over a corner both share, one');
	// two edges, the second ending short of the first's middle: OGC's only with a slack beyond the gap (#91)
	{
		const E = pos([[-1, 0, 0], [1, 0, 0], [0, 0.005, -1], [0, 0.005, -0.0002]]);
		const a = col.ogcEdgeEdge(0, 1, 2, 3, E, r), b = col.ogcEdgeEdge(0, 1, 2, 3, E, r, null, 0.0005);
		E.z[3] = -0.001;
		const c = col.ogcEdgeEdge(0, 1, 2, 3, E, r, null, 0.0005);
		check(!a && b && !c, 'OGC: two edges short of each other kept within the slack only');
	}
	// OGC's contacts as constraints (OgcContactEnergy.correct, XPBD's; test_ogc's TestConstraint): a vertex 4 mm
	// over a triangle, r 1 cm, unit masses: one Jacobi correction puts it at r; friction takes back a 1 mm slide
	// with mu 1, 0.6 mm of it with mu 0.1
	{
		const tm = mesh(4, [0, 1, 2]), tt = col.ogcTopology(tm), Q = () => pos([[0, 0, 0], [1, 0, 0], [0, 0, 1], [0.3, 0.004, 0.3]]), S = Q();
		const cons = new col.OgcContactEnergy(), inv = [1, 1, 1, 1];
		cons.radius = r;
		cons.build(tm, tt, [col.vertexTriangleProximity(3, 0, 1, 2, S, 2 * r)]);
		const apply = (q) => { const dx = cons.project(q, S, inv); for (let i = 0; i < 4; i++) { q.x[i] += dx[3 * i]; q.y[i] += dx[3 * i + 1]; q.z[i] += dx[3 * i + 2]; } return q; };
		const sliding = (q) => {
			const c = col.vertexTriangleProximity(3, 0, 1, 2, q, 2 * r);
			const rel = [0, 0, 0];
			for (let k = 0; k < 4; k++) for (const [a, ax] of [[0, 'x'], [1, 'y'], [2, 'z']]) rel[a] += c.w[k] * (q[ax][c.i[k]] - S[ax][c.i[k]]);
			const dn = rel[0] * c.n[0] + rel[1] * c.n[1] + rel[2] * c.n[2];
			return Math.hypot(rel[0] - dn * c.n[0], rel[1] - dn * c.n[1], rel[2] - dn * c.n[2]);
		};
		const after = col.vertexTriangleProximity(3, 0, 1, 2, apply(Q()), 2 * r);
		check(after && Math.abs(after.distance - r) < 1e-5, `OGC constraints: one correction puts the pair at r (${after && after.distance})`);
		S.x[3] = 0.299;
		cons.friction = 1;
		const stuck = sliding(apply(Q()));
		cons.friction = 0.1;
		const slid = sliding(apply(Q()));
		check(stuck < 1e-5 && Math.abs(slid - 0.0004) < 2e-5, `OGC constraints: friction takes back the slide (left ${stuck.toExponential(1)} with mu 1, ${slid.toExponential(2)} m with mu 0.1)`);
	}
	// OGC's contacts in an implicit step (implicitTerms, addImplicit; implicit Euler's, test_ogc's TestImplicit): the vertex
	// 4 mm over a pinned triangle, mass 1, k 1e4, h 0.01: one step moves it to 6.44 mm
	{
		const tm = mesh(4, [0, 1, 2]), tt = col.ogcTopology(tm), S = pos([[0, 0, 0], [1, 0, 0], [0, 0, 1], [0.3, 0.004, 0.3]]), V = pos([[0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0]]);
		const terms = new col.OgcContactEnergy(), h = 0.01;
		Object.assign(terms, { radius: r, stiffness: 1e4, frictionEpsilon: 0.01 * h });
		terms.build(tm, tt, [col.vertexTriangleProximity(3, 0, 1, 2, S, 2 * r)]);
		const t = terms.implicitTerms(S, V, h), push = terms.addImplicit(3, S, V, h);
		const vy = h * push[1] / (1 + h * h * t[0].m[4]), d1 = 0.004 + h * vy;
		check(t.length === 1 && push[3] === 1 && Math.abs(push[1] - t[0].force[1]) < 1e-12 && Math.abs(d1 - 0.00644) < 1e-4,
			`OGC implicit terms: one step moves the vertex from 4 mm to ${(d1 * 1000).toFixed(2)} mm`);
		const l = terms.addLocalImplicit(3, S, V, h);		// IMEX's own block: the same, the triangle pinned and at rest
		check(l.count === 1 && Math.abs(l.f[1] - push[1]) < 1e-12 && Math.hypot(...l.off) < 1e-12 && Math.abs(l.d[4] - t[0].m[4]) < 1e-6,
			'OGC implicit terms: IMEX\'s own block as the step\'s, for a vertex over a pinned triangle');
	}
	// OGC's contacts as projective terms (addProjection, PD's; test_ogc's TestProjection): the vertex free (mass 1),
	// the triangle pinned, k 1e6 against m/h^2 = 1: one global step puts it at r to within 1e-5 m
	{
		const tm = mesh(4, [0, 1, 2]), tt = col.ogcTopology(tm), S = pos([[0, 0, 0], [1, 0, 0], [0, 0, 1], [0.3, 0.004, 0.3]]);
		const terms = new col.OgcContactEnergy();
		Object.assign(terms, { radius: r, stiffness: 1e6 });
		terms.build(tm, tt, [col.vertexTriangleProximity(3, 0, 1, 2, S, 2 * r)]);
		const row = terms.addProjection(3, S, S, S, [0, 0, 0, 1]), all = terms.projections(S, S);
		const uy = (row.b[1] - row.off[1]) / (1 + row.a[4]);
		check(row.count === 1 && all.length === 1 && Math.abs(all[0].target[1] - r) < 1e-12 && Math.abs(uy - (r - 0.004)) < 1e-5,
			`OGC projective terms: one global step moves the vertex ${uy.toFixed(6)} m (the gap ${(r - 0.004).toFixed(6)} m)`);
	}
	X.x[4] = 0.7; X.z[4] = 0.2;
	check(count(m, topo, 4, X, r, true).length === 1, 'OGC: over a triangle\'s inside, one');
	// a saddle vertex's block is empty
	const saddle = pos([[0, 0, 0], [1, 0.3, 0], [0, -0.3, 1], [-1, 0.3, 0], [0, -0.3, -1]]);
	const st = col.ogcTopology(mesh(5, [0, 1, 2, 0, 2, 3, 0, 3, 4, 0, 4, 1]));
	let inside = 0;
	for (let k = 0; k < 1000; k++) if (col.inVertexBlock(st, 0, saddle, [0.01 * Math.random() - 0.005, 0.01 * Math.random() - 0.005, 0.01 * Math.random() - 0.005])) inside++;
	check(inside === 0, 'OGC: a saddle vertex\'s block is empty');
	// two edges: crossing in the middle, a contact; an end over the other's middle, none
	const E = pos([[-1, 0, 0], [1, 0, 0], [0, 0.005, -1], [0, 0.005, 1]]);
	const crossing = !!col.ogcEdgeEdge(0, 1, 2, 3, E, r);
	E.z[3] = 0;
	check(crossing && col.edgeEdgeProximity(0, 1, 2, 3, E, r) && !col.ogcEdgeEdge(0, 1, 2, 3, E, r), 'OGC: two edges only by their insides');
	// scene 5's layers jittered: the OGC gather against a brute force over every piece
	const scene = makeContactScene(5), cloth = scene.cloth, n = cloth.particles.n;
	let seed = 7;
	const rnd = () => { seed = (seed * 1103515245 + 12345) % 2147483648; return 2 * seed / 2147483648 - 1; };
	const L = core.makeVecArray(n);
	for (let i = 0; i < n; i++) { L.x[i] = cloth.particles.x[i] + 0.01 * rnd(); L.y[i] = cloth.particles.y[i] + 0.04 * rnd(); L.z[i] = cloth.particles.z[i] + 0.01 * rnd(); }
	const self = new col.SelfCollision();
	self.init(cloth);
	Object.assign(self, { thickness: r, jacobi: true });
	const proximity = self.gather(L, L, 0), before = self.gathered;
	self.ogc = true;
	const ogc = self.gather(L, L, 0), lm = self.mesh, lt = self.ogcTopology;
	const key = (c) => {
		if (c.w[0] !== 1) {
			let e = [Math.min(c.i[0], c.i[1]), Math.max(c.i[0], c.i[1])], f = [Math.min(c.i[2], c.i[3]), Math.max(c.i[2], c.i[3])];
			if (f[0] < e[0] || (f[0] === e[0] && f[1] < e[1])) [e, f] = [f, e];
			return `e ${e} ${f}`;
		}
		const piece = [];
		for (let k = 1; k < 4; k++) if (c.w[k] !== 0) piece.push(c.i[k]);
		return `v ${c.i[0]} ${piece.sort((u, v) => u - v)}`;
	};
	const got = self.gathered.map(key), unique = new Set(got), want = new Set();
	const at = (i) => [L.x[i], L.y[i], L.z[i]], d3 = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
	for (let v = 0; v < n; v++) {
		const xv = at(v);
		for (let w = 0; w < n; w++) if (w !== v && d3(xv, at(w)) < r && lt.vertexOwner[w] >= 0 && col.inVertexBlock(lt, w, L, xv)) want.add(`v ${v} ${w}`);
		for (let e = 0; e < lm.numEdges; e++) {
			const a = lm.edges[2 * e], b = lm.edges[2 * e + 1];
			if (a === v || b === v) continue;
			const xa = at(a), ab = [L.x[b] - xa[0], L.y[b] - xa[1], L.z[b] - xa[2]];
			const s = ((xv[0] - xa[0]) * ab[0] + (xv[1] - xa[1]) * ab[1] + (xv[2] - xa[2]) * ab[2]) / (ab[0] ** 2 + ab[1] ** 2 + ab[2] ** 2);
			if (!(s > 0 && s < 1)) continue;
			const foot = [xa[0] + s * ab[0], xa[1] + s * ab[1], xa[2] + s * ab[2]];
			if (d3(xv, foot) < r && col.inEdgeBlock(lt, e, L, xv, foot)) want.add(`v ${v} ${Math.min(a, b)},${Math.max(a, b)}`);
		}
		for (let t = 0; t < lm.numTriangles; t++) {
			const c = [lm.triangles[3 * t], lm.triangles[3 * t + 1], lm.triangles[3 * t + 2]];
			if (c.includes(v)) continue;
			const w = col.closestOnTriangle(xv, at(c[0]), at(c[1]), at(c[2]));
			if (!(w[0] > 0 && w[1] > 0 && w[2] > 0)) continue;
			const q = [0, 1, 2].map((k) => w[0] * at(c[0])[k] + w[1] * at(c[1])[k] + w[2] * at(c[2])[k]);
			if (d3(xv, q) < r) want.add(`v ${v} ${c.sort((u, v2) => u - v2)}`);
		}
	}
	for (const c of before) if (c.w[0] !== 1 && c.w.every((w) => w !== 0)) want.add(key(c));
	const same = unique.size === want.size && [...want].every((k) => unique.has(k));
	check(got.length === unique.size && same && ogc < proximity,
		`OGC on scene 5's layers: ${proximity} proximity contacts, ${ogc} OGC, each once, as a brute force over every piece (${want.size})`);
	let worst = 0;
	for (const c of self.gathered) {
		const e = col.ogcEvaluate(c, L, L);
		worst = Math.max(worst, Math.abs(e.distance - c.distance), ...e.w.map((w, k) => Math.abs(w - c.w[k])));
	}
	check(worst < 1e-6, `OGC: ogcEvaluate where gathered gives the same contacts (to ${worst.toExponential(1)})`);
}

console.log(`test_collision_pass: ${checks} checks, ${failed} failed`);
process.exit(failed ? 1 : 0);
