// Last modified: 21 December 2026
// test_collision.mjs: the web app's collision code (collision.js, #50), checked
// as core/tests/test_contact.cpp, test_broad_phase.cpp and test_ccd.cpp check
// the C++ core, and steps a few of the self-collision page's scenes; and the
// soft bodies: the tetrahedral block, and core.MeshlessFem against the 0.1
// demo (as core/tests/test_meshless_fem.cpp, from its reference_0_1.h) and as
// the app's method; and the wind (as core/tests/test_wind.cpp) in every CPU
// method, XPBD, SBD, VBD, AVBD, PD and ESIC; and core.VbdSolver (also
// augmented), core.PdSolver and core.FastProjectionSolver (as
// core/tests/test_vbd.cpp, test_avbd.cpp, test_pd.cpp and
// test_fast_projection.cpp).
// Run with Node.js 18 or later:
//
//   node web/app/test_collision.mjs
//
// Exit code 1 if a check failed.
import * as core from './core.js';
import * as col from './collision.js';
import { SelfCollisionDemo } from './self_collision_scenes.js';
import { ClothMethod, MeshlessFem, makeMethods } from './methods.js';
import { readFileSync } from 'node:fs';

let checks = 0, failed = 0;
function check(ok, what) {
	checks++;
	if (!ok) { failed++; console.log(`FAILED: ${what}`); }
}
const near = (a, b, tol = 1e-6) => Math.abs(a - b) <= tol * (1 + Math.abs(b));
const nearV = (a, b, tol = 1e-6) => a.every((v, k) => near(v, b[k], tol));
const vec = (points) => {
	const X = core.makeVecArray(points.length);
	points.forEach((p, i) => { X.x[i] = p[0]; X.y[i] = p[1]; X.z[i] = p[2]; });
	return X;
};
const level = (quads, size, y, turn = 0) => {
	const g = core.makeGrid({ quads, size, origin: [-size / 2, y, -size / 2] });
	if (turn) {
		const p = g.particles, c = Math.cos(turn), s = Math.sin(turn);
		for (let i = 0; i < p.n; i++) { const x = p.x[i], z = p.z[i]; p.x[i] = c * x + s * z; p.z[i] = -s * x + c * z; }
	}
	return g;
};

// ---------------------------------------------------------------- contacts
{
	const X = vec([[0, 0.5, 0], [-1, 0, -1], [1, 0, -1], [0, 0, 1]]), w = new Float32Array([1, 1, 1, 1]);
	const c = col.vertexTriangleProximity(0, 1, 2, 3, X, 1);
	check(c && c.count === 4 && nearV(c.n, [0, 1, 0]) && near(c.distance, 0.5), 'vertex over a triangle: normal up, distance 0.5');
	check(near(c.w.reduce((s, v) => s + v, 0), 0), 'vertex-triangle weights sum to 0');
	col.applyContactPosition(c, X, w, 1);
	const sep = c.w.reduce((s, wk, k) => s + wk * X.y[c.i[k]], 0);
	check(near(sep, 1.01, 1e-5), 'applyContactPosition: separated to 1.01 x the thickness');
	const E = vec([[-1, 0, 0], [1, 0, 0], [0, 0.2, -1], [0, 0.2, 1]]);
	const e = col.edgeEdgeProximity(0, 1, 2, 3, E, 0.5);
	check(e && nearV(e.n, [0, 1, 0]) && near(e.distance, 0.2) && near(e.w[0], -0.5) && near(e.w[2], 0.5), 'two crossing edges 0.2 apart');
	check(!col.edgeEdgeProximity(0, 1, 2, 3, E, 0.1), 'not closer than 0.1');
	// a capsule along x from -1 to 1, radius 0.5
	const cap = { a: [-1, 0, 0], b: [1, 0, 0], radius: 0.5 };
	const k = col.capsuleContact(cap, 3, [0.2, 0.3, 0], 0.4);
	check(k && nearV(k.n, [0, 1, 0]) && nearV(k.target, [0.2, 0.5, 0]) && near(k.distance, -0.2), 'capsule side');
	const r = col.capsuleContact(cap, 0, [1.3, 0, 0]);
	check(r && nearV(r.n, [1, 0, 0]) && nearV(r.target, [1.5, 0, 0]), 'capsule end');
	check(!col.capsuleContact(cap, 0, [0, 0.6, 0]), 'outside the capsule');
	// Coulomb friction: 1 cm in, a 5 mm slide sticks; a 10 cm slide loses friction x 1 cm
	const P = vec([[0, 1, 0]]), start = vec([[0.005, 1, 0]]);
	const f = col.makeContact();
	Object.assign(f, { count: 1, i: [0, -1, -1, -1], w: [1, 0, 0, 0], n: [0, 1, 0], distance: -0.01, target: [0, 1, 0], velocity: [0, 0, 0.2], friction: 1 });
	col.applyContactPositionFriction(f, start, 0.01, P);
	check(nearV([P.x[0], P.y[0], P.z[0]], [0.005, 1, 0.002], 1e-5), 'position friction sticks');
	const Q = vec([[0, 1, 0]]), far = vec([[0.1, 1, 0]]);
	Object.assign(f, { velocity: [0, 0, 0], friction: 0.5 });
	col.applyContactPositionFriction(f, far, 0.01, Q);
	check(near(Q.x[0], 0.005, 1e-4), 'position friction slides on');
}

// ---------------------------------------------------------------- CCD
{
	check(col.cubicRoots(0, 0, 1, -0.5).length === 1 && near(col.cubicRoots(0, 0, 1, -0.5)[0], 0.5), 'linear root');
	const r = col.cubicRoots(1, -1.4, 0.51, -0.054);		// (t - 0.2)(t - 0.3)(t - 0.9)
	check(r.length === 3 && near(r[0], 0.2, 1e-6) && near(r[1], 0.3, 1e-6) && near(r[2], 0.9, 1e-6), 'three roots');
	check(col.cubicRoots(1, 0, 0, 2).length === 0, 'no root in [0, 1]');
	// a vertex falls through a still triangle
	const X0 = vec([[0, 1, 0], [-1, 0, -1], [1, 0, -1], [0, 0, 1]]), X1 = vec([[0, -1, 0], [-1, 0, -1], [1, 0, -1], [0, 0, 1]]);
	const c = col.vertexTriangleCcd(0, 1, 2, 3, X0, X1, 0.01, false);
	check(c && nearV(c.n, [0, 1, 0]), 'vertex through a triangle: met, normal to where it came from');
	const X2 = vec([[2, 1, 0], [-1, 0, -1], [1, 0, -1], [0, 0, 1]]), X3 = vec([[2, -1, 0], [-1, 0, -1], [1, 0, -1], [0, 0, 1]]);
	check(!col.vertexTriangleCcd(0, 1, 2, 3, X2, X3, 0.01, false), 'vertex past the triangle: not met');
	// an edge falls through another
	const E0 = vec([[-1, 1, 0], [1, 1, 0], [0, 0, -1], [0, 0, 1]]), E1 = vec([[-1, -1, 0], [1, -1, 0], [0, 0, -1], [0, 0, 1]]);
	const e = col.edgeEdgeCcd(0, 1, 2, 3, E0, E1, 0.01, false);
	check(e && nearV(e.n, [0, -1, 0], 1e-6), 'edge through an edge: met (normal from the lower edge to the upper)');
}

// ---------------------------------------------------------------- broad phase
{
	const sorted = (list) => {
		const pairs = [];
		for (let k = 0; k < list.length; k += 2) pairs.push(list[k] * 100000 + list[k + 1]);
		return pairs.sort((a, b) => a - b).join(',');
	};
	// a cloth folded over itself: rows past the middle turned back above
	const g = level(10, 1, 0.5);
	const p = g.particles;
	for (let i = 0; i < p.n; i++) if (p.z[i] > 0) { p.y[i] = 0.5 + 0.02 + 0.1 * p.z[i]; p.z[i] = -p.z[i]; }
	const mesh = col.makeCollisionMesh(g);
	check(mesh.numEdges === 11 * 10 * 2 + 10 * 10, 'triangle edges, each once');
	const X = { x: p.x, y: p.y, z: p.z };
	const boxes = col.particleBoxes(X, null, p.n, 0.03);
	const brute = col.findCandidatesBruteForce(mesh, boxes);
	for (const broad of [new col.BvhBroadPhase(), new col.HashBroadPhase(0.2)]) {
		const out = { vt: [], ee: [] };
		broad.find(mesh, boxes, out);
		check(sorted(out.vt) === sorted(brute.vt) && sorted(out.ee) === sorted(brute.ee), `${broad.name}: the pairs testing all finds`);
		broad.find(mesh, boxes, out);		// the BVH refitted
		check(sorted(out.vt) === sorted(brute.vt) && sorted(out.ee) === sorted(brute.ee), `${broad.name}, again`);
	}
	check(brute.vt.length > 0 && brute.ee.length > 0, 'the fold has pairs');
}
// a refitted BVH grown loose is built again (as test_broad_phase.cpp): three
// cloths 6 cm apart, the top one slid 3 m away
{
	let layers = level(12, 4, 0);
	for (let k = 1; k < 3; k++) layers = core.appendCloth(layers, level(12, 4, 0.06 * k));
	const p = layers.particles, mesh = col.makeCollisionMesh(layers), bvh = new col.BvhBroadPhase(), out = { vt: [], ee: [] };
	const same = () => {
		const boxes = col.particleBoxes({ x: p.x, y: p.y, z: p.z }, null, p.n, 0.01), brute = col.findCandidatesBruteForce(mesh, boxes);
		bvh.find(mesh, boxes, out);
		return out.vt.length === brute.vt.length && out.ee.length === brute.ee.length;
	};
	check(same() && bvh.rebuilds === 0, 'loose BVH: built once');
	for (let i = 0; i < p.n; i++) p.x[i] += 0.01 * Math.sin(i);
	check(same() && bvh.rebuilds === 0, 'loose BVH: a small motion keeps the tree');
	for (let i = 2 * 169; i < p.n; i++) p.x[i] += 3;
	check(same() && bvh.rebuilds === 1, 'loose BVH: the top cloth slid away, built again');
}

// ---------------------------------------------------------------- self-collision
// two sheets, the upper falling through the lower in one step: resolve()
// keeps them apart (no crossing edge), and the fail-safe is not needed
{
	const cloth = level(8, 1, 0);
	const upper = level(8, 1, 0.05, 0.3);
	// joined as one cloth (opencloth::Cloth::Append)
	const n0 = cloth.particles.n, n = n0 + upper.particles.n;
	const join = (a, b, off = 0) => { const out = new (a.constructor)(a.length + b.length); out.set(a); out.set(b.map((v) => v + off), a.length); return out; };
	const p = { n, x: join(cloth.particles.x, upper.particles.x), y: join(cloth.particles.y, upper.particles.y), z: join(cloth.particles.z, upper.particles.z),
		invMass: join(cloth.particles.invMass, upper.particles.invMass) };
	const both = { particles: p, triangles: join(cloth.triangles, upper.triangles, n0) };
	const X0 = { x: p.x.slice(), y: p.y.slice(), z: p.z.slice() }, X = { x: p.x.slice(), y: p.y.slice(), z: p.z.slice() };
	for (let i = n0; i < n; i++) X.y[i] -= 0.1;		// through the lower sheet
	for (const broad of [null, new col.HashBroadPhase(0.25)]) {
		const self = new col.SelfCollision();
		self.init(both, broad);
		self.thickness = 0.01;
		const Y = { x: X.x.slice(), y: X.y.slice(), z: X.z.slice() };
		const stats = self.resolve(X0, Y, p.invMass);
		const name = broad ? broad.name : 'BVH';
		check(stats.contacts > 0, `${name}: contacts found`);
		check(core.countIntersections(both, { n, x: Y.x, y: Y.y, z: Y.z }) === 0, `${name}: no edge through a triangle after resolve()`);
		let up = 0, down = 0;
		for (let i = 0; i < n0; i++) down += Y.y[i] / n0;
		for (let i = n0; i < n; i++) up += Y.y[i] / (n - n0);
		check(up > down, `${name}: the upper sheet stays above the lower`);
	}
	// gather() / applyGathered(): two sheets 6 mm apart pushed to the thickness
	const self = new col.SelfCollision();
	self.init(both);
	const Z0 = { x: p.x.slice(), y: p.y.slice(), z: p.z.slice() };
	for (let i = n0; i < n; i++) Z0.y[i] = 0.006;
	const Z = { x: Z0.x.slice(), y: Z0.y.slice(), z: Z0.z.slice() };
	check(self.gather(Z0, Z, 0) > 0, 'gather(): the pairs of two close sheets');
	for (let it = 0; it < 20; it++) self.applyGathered(Z, p.invMass);
	let mean = 0;
	for (let i = n0; i < n; i++) mean += Z.y[i] - Z.y[i - n0];
	check(mean / (n - n0) > 0.0099, 'applyGathered(): apart by the thickness');
}

// ---------------------------------------------------------------- still shapes (#30), as test_mesh_collider.cpp
{
	const m = col.readObj('# a square and a triangle\nv 0 0 0\nv 1 0 0\nv 1 0 1\nv 0 0 1\nvt 0 0\nf 1/1 2/1 3/1 4/1\nv 0 1 0\nf -1 1 2\n');
	check(m && m.vertices.length === 5 && m.triangles.join() === '0,1,2,0,2,3,4,0,1', 'OBJ: a quad as two triangles, a/t/n and negative indices');
	check(col.readObj('v 0 0 0\nf 1 2 3\n') === null, 'OBJ: an index out of range');
	const table = new col.MeshCollider();
	table.build(col.boxMesh([-1, 0.7, -1], [1, 0.75, 1]));
	let c = table.collide(3, [0.2, 0.76, 0], [0.2, 0.755, 0], 0.01, 0.5);
	check(c && c.i[0] === 3 && nearV(c.n, [0, 1, 0]) && nearV(c.target, [0.2, 0.76, 0]) && near(c.distance, -0.005), 'mesh: resting 5 mm above, pushed to 1 cm');
	c = table.collide(0, [0.3, 0.9, 0.1], [0.3, 0.6, 0.1], 0.01, 0);
	check(c && nearV(c.n, [0, 1, 0]) && c.target[1] > 0.75, 'mesh: through the top in one step, back on top');
	c = table.collide(0, [0, 0.6, 0], [0, 0.9, 0], 0.01, 0);
	check(c && nearV(c.n, [0, -1, 0]) && c.target[1] < 0.7, 'mesh: through it from below, back under it');
	c = table.collide(0, [1.005, 0.72, 0], [1.005, 0.72, 0], 0.01, 0);
	check(c && nearV(c.n, [1, 0, 0], 1e-5) && near(c.target[0], 1.01, 1e-5), 'mesh: beside the edge, out sideways');
	check(!table.collide(0, [0, 2, 0], [0, 1.9, 0], 0.01, 0), 'mesh: far above, nothing');
	const centre = [0, 0.3, 0], exact = new col.SdfCollider(), meshed = new col.SdfCollider();
	exact.build((p) => col.torusSdf(p, centre, 0.5, 0.2), { lo: [-1, 0, -1], hi: [1, 0.6, 1] }, 0.02);
	meshed.buildFromMesh(col.torusMesh(centre, 0.5, 0.2, 96, 48), 0.02, 0.1);
	for (const p of [[0, 0.3, 0], [0.5, 0.3, 0], [0, 0.55, 0.5], [0.3, 0.4, -0.3], [-0.75, 0.3, 0], [0.1, 0.1, 0.6]]) {
		const d = col.torusSdf(p, centre, 0.5, 0.2);
		check(Math.abs(exact.distance(p) - d) < 0.003 && Math.abs(meshed.distance(p) - d) < 0.01, `SDF at ${p}: ${d.toFixed(3)}`);
	}
	c = exact.collide(2, [0.5, 0.505, 0], 0.01, 0.3);
	check(c && c.i[0] === 2 && nearV(c.n, [0, 1, 0], 0.02) && Math.abs(c.target[1] - 0.51) < 0.002, 'SDF: 5 mm above the tube, pushed to 1 cm');
	check(Math.abs(col.boxSdf([0, 0.5, 0], [0, 0, 0], [0.5, 0.25, 0.5]) - 0.25) < 1e-9 && Math.abs(col.boxSdf([0, 0, 0], [0, 0, 0], [0.5, 0.25, 0.5]) + 0.25) < 1e-9, 'box SDF');
}

// ---------------------------------------------------------------- the demo's scenes
// (WebGLOpenClothSelfCollision.html): a second of each light one, finite and
// free of crossings
for (const number of [4, 5, 8, 10]) {
	const d = new SelfCollisionDemo(number);
	for (let k = 0; k < 60; k++) d.step();
	const p = d.scene.cloth.particles;
	let finite = true;
	for (let i = 0; i < p.n; i++) if (!Number.isFinite(p.x[i] + p.y[i] + p.z[i])) finite = false;
	check(finite && core.countIntersections(d.scene.cloth, p) === 0, `scene ${number} (${d.scene.name}): finite, no crossings`);
}
// the contact benchmark scenes (#64): built as opencloth::MakeContactScene
// (core/tests/test_contact_scenes.cpp), a second of each, finite, no
// crossings, off the sphere, the held particles where they should be
{
	const counts = [441, 441, 451, 441, 3 * 441], pinned = [0, 0, 22, 0, 0];
	for (let kind = 1; kind <= 5; kind++) {
		const d = new SelfCollisionDemo(10 + kind), s = d.scene, p = s.cloth.particles;
		let held = 0;
		for (let i = 0; i < p.n; i++) held += p.invMass[i] === 0 ? 1 : 0;
		check(s.benchmark === kind && p.n === counts[kind - 1] && held === pinned[kind - 1], `benchmark ${kind} (${s.name}): ${p.n} particles, ${held} held`);
		for (let k = 0; k < 60; k++) d.step();
		let finite = true, outside = true;
		for (let i = 0; i < p.n; i++) {
			if (!Number.isFinite(p.x[i] + p.y[i] + p.z[i])) finite = false;
			if (s.obstacle === 2 && Math.hypot(p.x[i] - s.centre[0], p.y[i] - s.centre[1], p.z[i] - s.centre[2]) < s.radius) outside = false;
		}
		check(finite && outside && core.countIntersections(s.cloth, p) === 0, `benchmark ${kind}: a second, finite, off the sphere, no crossings`);
		if (kind === 3) {		// after 1 s each end turned 22.5 degrees where it is, the other way from the other
			const a = 0, b = 40;		// the first row's two ends: (-0.5, 1.5, -0.125) and (0.5, 1.5, -0.125) at the start
			const sin = 0.125 * Math.sin(Math.PI / 8), cos = 0.125 * Math.cos(Math.PI / 8);
			check(near(p.x[a], -0.5, 1e-4) && near(p.y[a], 1.5 - sin, 1e-4) && near(p.z[a], -cos, 1e-4) &&
				near(p.x[b], 0.5, 1e-4) && near(p.y[b], 1.5 + sin, 1e-4) && near(p.z[b], -cos, 1e-4), 'benchmark 3: the ends turned where they are');
		}
		if (kind === 4) check(p.y[220] < 1.8, 'benchmark 4: the cloth fell into the funnel, nothing held');
		if (kind === 5) {		// each layer turned 15 degrees from the one below, 6 cm above it
			const s0 = new SelfCollisionDemo(15).scene.cloth.particles;
			let ok = true;
			for (let l = 0; l < 3; l++) {
				const a = 441 * l, b = a + 1;
				ok = ok && near(Math.atan2(s0.z[b] - s0.z[a], s0.x[b] - s0.x[a]), (l * Math.PI) / 12, 1e-5) && near(s0.y[a], 1.2 + 0.06 * l, 1e-6);
			}
			check(ok && near(s.spinAt(1.4), 0, 0) && near(s.spinAt(2), 1.5, 1e-9), 'benchmark 5: the layers turned 15 degrees apart, the sphere spins up after 1.5 s');
		}
		if (kind === 2)
			check(near(s.spinAt(2), 1.5, 1e-9) && near(s.angleAt(3.5), 3 * 1.5, 1e-9) && near(s.spinAt(1.4), 0, 0) && s.radius === 0.5 &&
				s.friction === 0.8 && s.groundFriction === 0.3, 'benchmark 2: the sphere of 0.5 m spins up after 1.5 s; it grips (0.8), the ground lets the cloth slide (0.3)');
	}
}

// ---------------------------------------------------------------- soft bodies
// core.makeTetBlock (#56), as core/tests/test_tet_mesh.cpp: the 0.1 demo's block
{
	const b = core.makeTetBlock(), p = b.particles;
	check(p.n === 176 && b.tets.length === 4 * 450 && b.triangles.length === 3 * 276 && b.edges.length === 2 * 763,
		'tetrahedral block: 176 particles, 450 tetrahedra, 276 surface triangles, 763 edges (as the C++ core)');
	let smallest = Infinity, total = 0, mass = 0;
	for (let t = 0; t < 450; t++) { const v = core.tetVolume(p, b.tets, t); smallest = Math.min(smallest, v); total += v; }
	for (let i = 0; i < p.n; i++) mass += p.mass[i];
	check(smallest > 0 && near(total, 0.09, 1e-5) && near(mass, 90, 1e-4), 'tetrahedral block: positive volumes filling the box, mass density x volume');
	// closed and oriented: every directed surface edge once, and its reverse once
	const directed = new Map();
	for (let t = 0; t < b.triangles.length; t += 3)
		for (let k = 0; k < 3; k++) { const key = `${b.triangles[t + k]},${b.triangles[t + (k + 1) % 3]}`; directed.set(key, (directed.get(key) || 0) + 1); }
	let closed = true;
	for (const [key, count] of directed) { const [u, v] = key.split(','); if (count !== 1 || directed.get(`${v},${u}`) !== 1) closed = false; }
	let enclosed = 0;
	for (let t = 0; t < b.triangles.length; t += 3) {
		const [i, j, k] = [b.triangles[t], b.triangles[t + 1], b.triangles[t + 2]];
		enclosed += (p.x[i] * (p.y[j] * p.z[k] - p.z[j] * p.y[k]) + p.y[i] * (p.z[j] * p.x[k] - p.x[j] * p.z[k]) + p.z[i] * (p.x[j] * p.y[k] - p.y[j] * p.x[k])) / 6;
	}
	check(closed && near(enclosed, 0.09, 1e-5), 'tetrahedral block: the surface is closed, faces outwards and encloses the box');
}

// ---------------------------------------------------------------- meshless FEM
// core.MeshlessFem (#58) on the 0.1 demo's block with the demo's neighbour
// lists, against OpenCloth_MeshlessFEM after one second (the C++ core's
// reference, read from core/tests/reference_0_1.h)
{
	const header = readFileSync(new URL('../../core/tests/reference_0_1.h', import.meta.url), 'utf8');
	const array = (name) => header.slice(header.indexOf(name)).split(';')[0].split('=')[1].match(/-?[\d.]+(e-?\d+)?/g).map(Number);
	const nbFlat = array('kMeshlessNeighbours[250][10]'), samples = array('kMeshlessSamples[10]'), ref = array('kMeshlessFem[10][3]');
	const block = () => {
		const p = { n: 250, x: new Float32Array(250), y: new Float32Array(250), z: new Float32Array(250), vx: new Float32Array(250),
			vy: new Float32Array(250), vz: new Float32Array(250), mass: new Float32Array(250), invMass: new Float32Array(250) };
		let n = 0;
		for (let k = 0; k < 5; k++) for (let j = 0; j < 5; j++) for (let i = 0; i < 10; i++, n++) {
			p.x[n] = Math.fround(Math.fround(i / 9) * 4); p.y[n] = Math.fround(((j / 4) * 2 - 1) * 0.5 + 4); p.z[n] = Math.fround(((k / 4) * 2 - 1) * 0.5);
			p.mass[n] = 1; p.invMass[n] = p.x[n] === 0 ? 0 : 1;
		}
		return p;
	};
	const run = (neighbours) => {
		const p = block(), f = new core.MeshlessFem();
		f.init(p, 1000, neighbours);
		for (let s = 0; s < 600; s++) f.step(p, [0, -9.81, 0], null, 1 / 600);
		return samples.reduce((worst, i, s) => Math.max(worst, Math.hypot(p.x[i] - ref[3 * s], p.y[i] - ref[3 * s + 1], p.z[i] - ref[3 * s + 2])), 0);
	};
	const lists = Array.from({ length: 250 }, (_, i) => nbFlat.slice(10 * i, 10 * i + 10));
	const demo = run(lists), own = run(10);
	check(demo < 1e-4, `meshless FEM with the demo's neighbours: ${demo.toExponential(2)} m from the 0.1 demo`);
	check(own < 0.06, `meshless FEM with its own neighbours (ties by index): ${own.toFixed(3)} m from the 0.1 demo`);
	// the forces turn with the body (the volume force uses cof J, as the C++ core)
	const c = Math.cos(1.2), sn = Math.sin(1.2), ax = [-1, 2, 1].map((v) => v / Math.sqrt(6));
	const rot = (v) => {	// Rodrigues
		const d = ax[0] * v[0] + ax[1] * v[1] + ax[2] * v[2], cr = [ax[1] * v[2] - ax[2] * v[1], ax[2] * v[0] - ax[0] * v[2], ax[0] * v[1] - ax[1] * v[0]];
		return v.map((x, k) => x * c + cr[k] * sn + ax[k] * d * (1 - c));
	};
	const moves = [0, 1].map((turn) => {
		const p = block(), f = new core.MeshlessFem();
		p.invMass.fill(1);
		Object.assign(f, { young: 1e4, poisson: 0.3, volumeStiffness: 1e5, damping: 0 });
		f.init(p, 1000, 10);
		const start = [];
		for (let i = 0; i < p.n; i++) {
			let x = [p.x[i] * 0.8, 4 + (p.y[i] - 4) * 1.1, p.z[i]];
			if (turn) x = rot(x);
			[p.x[i], p.y[i], p.z[i]] = x;
			start.push([p.x[i], p.y[i], p.z[i]]);
		}
		f.step(p, [0, 0, 0], null, 1e-2);
		return start.map((x, i) => [p.x[i] - x[0], p.y[i] - x[1], p.z[i] - x[2]]);
	});
	let worst = 0, largest = 0;
	moves[0].forEach((m, i) => { largest = Math.max(largest, Math.hypot(...m)); const t = rot(m); worst = Math.max(worst, Math.hypot(t[0] - moves[1][i][0], t[1] - moves[1][i][1], t[2] - moves[1][i][2])); });
	check(largest > 0 && worst < 1e-3 * largest, `meshless FEM: a squeezed block turned moves as the unturned one turned (${(worst / largest).toExponential(1)})`);
	const nb = core.nearestNeighbours({ n: 5, x: [0, 1, 3, 4, 1.5], y: [0, 0, 0, 0, 0], z: [0, 0, 0, 0, 0] }, 3);
	check(nb[4].join() === '1,0,2' && nb[0].join() === '1,4,2', 'nearest neighbours: nearest first, ties by index');
}

// the app's Meshless FEM picks its substeps from MeshlessFem.rates(), with h
// within two thirds of the stable step: at them the beam is stable for 2 s;
// at two thirds of the bare estimate (as core/tests/test_meshless_fem.cpp)
// it blows up, so the estimate is not needlessly cautious
for (const [young, poisson] of [[3e4, 0.33], [1e6, 0.33]]) {
	ClothMethod.scene.body = 'soft body (tetrahedra)';
	const blown = (m) => { const p = m.particles; for (let i = 0; i < p.n; i++) if (!Number.isFinite(p.x[i]) || Math.hypot(p.vx[i], p.vy[i], p.vz[i]) > 50) return true; return false; };
	const m = new MeshlessFem();
	Object.assign(m.material, { young, poisson });
	m.init();
	const needed = m.required();
	for (let k = 0; k < 120; k++) m.step(1 / 60);
	const stable = !blown(m);
	m.autoSubsteps = false;
	m.material.substeps = Math.max(1, Math.floor((Math.ceil(needed / 1.5) * 2) / 3));
	m.init();
	for (let k = 0; k < 120; k++) m.step(1 / 60);
	check(stable && blown(m), `meshless FEM, E ${young} Pa: auto substeps (${needed}) keep it stable, two thirds of the bare estimate do not`);
	ClothMethod.scene.body = 'cloth';
}
// the app's method: the beam, pulled at its tip and let go, stays finite and settles
{
	const m = new MeshlessFem();
	ClothMethod.scene.body = 'cloth';		// solids only: it simulates the beam anyway
	m.init();
	const p = m.particles;
	let total = 0;
	for (let i = 0; i < p.n; i++) total += p.mass[i];
	check(p.n === 176 && near(total, 0.72 * ClothMethod.scene.density, 1e-5), 'meshless FEM method: the beam, weighing what it should');
	let finite = true;
	for (let k = 0; k < 360 && finite; k++) {
		if (k >= 60 && k < 120) { m.drag = 175; m.dragTarget = [1.2, 3.8, 0.4]; } else m.drag = -1;
		m.step(1 / 60);
		for (let i = 0; i < p.n; i++) finite = finite && [p.x[i], p.y[i], p.z[i], p.vx[i], p.vy[i], p.vz[i]].every(Number.isFinite);
	}
	let speed = 0;
	for (let i = 0; i < p.n; i++) speed = Math.max(speed, Math.hypot(p.vx[i], p.vy[i], p.vz[i]));
	check(finite && speed < 0.1, `meshless FEM method: finite after a pull, settling (${speed.toFixed(3)} m/s)`);
}

// ---------------------------------------------------------------- wind
// core.addWindForces and core.Gusts (#59), as core/tests/test_wind.cpp
{
	const p = { n: 4, x: [0, 1, 1, 0], y: [0, 0, 0, 0], z: [0, 0, 1, 1], vx: [0, 0, 0, 0], vy: [0, 0, 0, 0], vz: [0, 0, 0, 0], invMass: [1, 1, 1, 1] };
	const w = core.defaultWind(), tri = [0, 1, 2, 0, 2, 3];
	let f = core.computeWindForces(tri, p, null, [0, -4, 0], w, null);
	const drag = 0.5 * 1.2 * 1 * 16, sum = (a) => a.reduce((s, v) => s + v, 0);
	check(near(sum(f.y), -drag, 1e-6) && near(f.y[0], -drag / 3, 1e-6) && near(f.y[1], -drag / 6, 1e-6), 'wind: face-on, 1/2 rho C_n A u^2, a third per triangle on each corner');
	f = core.computeWindForces(tri, p, null, [4, 0, 0], w, f);
	check(near(sum(f.x), 0.5 * 1.2 * 0.02 * 16, 1e-6) && Math.abs(sum(f.y)) < 1e-6, 'wind: edge-on, the skin friction only');
	const g = new core.Gusts(7), gw = { ...w, velocity: [3, 0, 0], gustStrength: 2, gustTime: 0.5 };
	let a;
	for (let k = 0; k < 3; k++) a = g.advance(gw, 1 / 60);
	check(a[0] === 2.5152239774921377 && a[1] === -0.23225443321022943, 'gusts: the C++ core\'s numbers for the same seed');
	// every CPU method in the wind for two seconds: finite, blown downwind (+z)
	const saved = { ...ClothMethod.wind }, blown = new Map();
	for (const on of [true, false]) {
		Object.assign(ClothMethod.wind, { on, speed: 5, gusts: 1 });
		for (const m of makeMethods()) {
			if (!m.canSimulateCloth()) continue;
			m.init();
			for (let k = 0; k < 120; k++) m.step(1 / 60);
			const q = m.particles;
			let finite = true, z = 0;
			for (let i = 0; i < q.n; i++) { finite = finite && [q.x[i], q.y[i], q.z[i]].every(Number.isFinite); z += q.z[i] / q.n; }
			if (on) { check(finite, `${m.name} in the wind: finite`); blown.set(m.name, z); }
			else check(blown.get(m.name) > z + 0.2, `${m.name}: blown downwind (mean z ${z.toFixed(2)} still, ${blown.get(m.name).toFixed(2)} in the wind)`);
		}
	}
	Object.assign(ClothMethod.wind, saved);
}

// ---------------------------------------------------------------- XPBD
// core.XpbdSolver (#31), as core/tests/test_xpbd.cpp: a mass on a spring
// settles at m g / k with 1 iteration or 50
for (const iterations of [1, 50]) {
	const p = { n: 2, x: new Float32Array([0, 0]), y: new Float32Array([0, -1]), z: new Float32Array(2), vx: new Float32Array(2), vy: new Float32Array(2),
		vz: new Float32Array(2), mass: new Float32Array([0.1, 0.1]), invMass: new Float32Array([0, 10]) };
	const x = new core.XpbdSolver();
	x.iterations = iterations;
	x.init({ count: 1, a: [0], b: [1], rest: [1], ks: [50], kd: [-0.5] });
	for (let s = 0; s < 600; s++) { x.predict(p, 1 / 60); x.project(p, null, -100, 1 / 60); x.finish(p, 1 / 60); }
	check(near(-p.y[1] - 1, (0.1 * 9.81) / 50, 1e-2), `XPBD, ${iterations} iteration(s): a spring stretches m g / k`);
}

// ---------------------------------------------------------------- strain based dynamics
// core.SbdSolver (#61), as core/tests/test_sbd.cpp: a triangle stretched 60 %
// along the warp is back at its rest length after one projection of |f_u| - 1;
// a squashed tetrahedron gets its volume back
{
	const tri = { particles: { n: 3, x: new Float32Array([0, 1.6, 0]), y: new Float32Array([1, 1, 1]), z: new Float32Array([0, 0, 1]),
		vx: new Float32Array(3), vy: new Float32Array(3), vz: new Float32Array(3), mass: new Float32Array([1, 1, 1]), invMass: new Float32Array([1, 1, 1]) },
		triangles: [0, 1, 2], edges: [], edgeKind: [], edgeRest: [], bending: [], bendingRest: [] };
	tri.particles.x[1] = 1;
	const s = new core.SbdSolver();
	s.iterations = 1;
	s.init(tri, { stretchU: 1, stretchV: 0, stretchW: 0, shearUV: 0, shearUW: 0, shearVW: 0, area: 0, bend: 0 });
	s.pbd.predicted.x[1] = 1.6;
	s.projectElement(tri.particles, s.elements[0]);
	check(near(s.pbd.predicted.x[1] - s.pbd.predicted.x[0], 1, 1e-5), 'SBD: the stretch |f_u| - 1 is met in one projection');
	const tet = { particles: { n: 4, x: new Float32Array([0, 1, 0, 0]), y: new Float32Array([0, 0, 1, 0]), z: new Float32Array([0, 0, 0, 1]),
		vx: new Float32Array(4), vy: new Float32Array(4), vz: new Float32Array(4), mass: new Float32Array(4).fill(1), invMass: new Float32Array(4).fill(1) },
		tets: [0, 1, 2, 3], triangles: [], edges: [], edgeKind: [], edgeRest: [], bending: [], bendingRest: [] };
	const v = new core.SbdSolver();
	v.iterations = 1;
	v.init(tet, { stretchU: 0, stretchV: 0, stretchW: 0, shearUV: 0, shearUW: 0, shearVW: 0, area: 1, bend: 0 });
	for (let i = 0; i < 4; i++) { v.pbd.predicted.x[i] *= 0.7; v.pbd.predicted.z[i] *= 0.8; }
	for (let n = 0; n < 10; n++) v.projectElement(tet.particles, v.elements[0]);
	const f = v.columns(v.elements[0]);
	check(near(f[0][0] * (f[1][1] * f[2][2] - f[1][2] * f[2][1]) - f[1][0] * (f[0][1] * f[2][2] - f[0][2] * f[2][1]) + f[2][0] * (f[0][1] * f[1][2] - f[0][2] * f[1][1]), 1, 1e-3),
		'SBD: a squashed tetrahedron gets its volume back');
}

// ---------------------------------------------------------------- vertex block descent
// core.VbdSolver (#32), as core/tests/test_vbd.cpp: a StVK vertex's gradient
// and block against differences; the colours; the same steps with each
// colour's particles the other way round; a free cloth with Rayleigh damping
// still falls freely; implicit Euler's own damping of a spring, and Rayleigh's; a particle sliding v^2 / (2 mu g) on the ground
{
	const mu = 300, lambda = 200;
	const energy = (rest, x) => {
		const k = rest.k, d = rest.dinv, f = [];
		for (let j = 0; j < k; j++) { const v = [0, 0, 0]; for (let i = 0; i < k; i++) for (let c = 0; c < 3; c++) v[c] += (x[i + 1][c] - x[0][c]) * d[i][j]; f.push(v); }
		let gg = 0, tr = 0;
		for (let i = 0; i < k; i++) for (let j = 0; j < k; j++) { const G = 0.5 * (f[i][0] * f[j][0] + f[i][1] * f[j][1] + f[i][2] * f[j][2] - (i === j ? 1 : 0)); gg += G * G; if (i === j) tr += G; }
		return rest.size * (mu * gg + 0.5 * lambda * tr * tr);
	};
	for (const x0 of [[[0, 0, 0], [1, 0, 0], [0, 1, 0]], [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]]) {
		const rest = core.stvkRest(x0), x = x0.map((q, i) => q.map((c, k) => c + 0.2 * Math.sin(3 * i + k + 1)));
		let eg = 0, eh = 0;
		for (let v = 0; v < x.length; v++) {
			const { g, h } = core.stvkVertex(rest, mu, lambda, x, v), e = 1e-6;
			for (let c = 0; c < 3; c++) {
				const xp = x.map((q) => q.slice()), xm = x.map((q) => q.slice());
				xp[v][c] += e; xm[v][c] -= e;
				eg = Math.max(eg, Math.abs((energy(rest, xp) - energy(rest, xm)) / (2 * e) - g[c]));
				const gp = core.stvkVertex(rest, mu, lambda, xp, v).g, gm = core.stvkVertex(rest, mu, lambda, xm, v).g;
				for (let r = 0; r < 3; r++) eh = Math.max(eh, Math.abs((gp[r] - gm[r]) / (2 * e) - h[3 * r + c]));
			}
		}
		check(eg < 1e-6 && eh < 1e-5, `VBD: a StVK ${x.length === 3 ? 'triangle' : 'tetrahedron'}'s vertex gradient and block against differences`);
	}
	const w = core.projectPositiveSemidefinite([2, 1, 0, 1, -3, 0, 0, 0, 1]);
	check(core.projectPositiveSemidefinite([2, 1, 0, 1, 3, 0, 0, 0, 1]).every((v, k) => v === [2, 1, 0, 1, 3, 0, 0, 0, 1][k]) &&
		w[0] * w[4] - w[1] * w[3] > -1e-9 && Math.abs(w[8] - 1) < 1e-12, 'VBD: a block made positive semidefinite');

	const cloth = () => {
		const c = core.makeGrid({ quads: 10, size: 2 });
		core.pin(c, 0); core.pin(c, 10);
		return c;
	};
	const springs = (c) => core.makeSprings(c, { ksStruct: 500, kdStruct: -0.25, ksShear: 500, kdShear: -0.25, ksBend: 600, kdBend: -0.25 });
	for (const stvk of [false, true]) {
		const c = cloth(), sv = new core.VbdSolver();
		if (stvk) sv.addTriangles(c, core.lameFromYoung(1000, 0.3, true), 0); else sv.addSprings(springs(c));
		sv.build(c.particles.n);
		let ok = true;
		for (const s of sv.springs) ok = ok && sv.colour[s.a] !== sv.colour[s.b];
		for (const t of sv.triangles) ok = ok && new Set(t.v.map((i) => sv.colour[i])).size === 3;
		check(ok && sv.colours.flat().length === c.particles.n, `VBD: no ${stvk ? 'triangle' : 'spring'} has two particles of a colour (${sv.colours.length} colours)`);
		const run = (reverse) => {
			const d = cloth(), v = new core.VbdSolver();
			if (stvk) v.addTriangles(d, core.lameFromYoung(1000, 0.3, true), 0); else v.addSprings(springs(d));
			v.build(d.particles.n);
			if (reverse) v.colours.forEach((col) => col.reverse());
			for (let s = 0; s < 20; s++) { v.predict(d.particles, 1 / 60); v.contacts = []; v.solve(d.particles, null, 1 / 60); v.finish(d.particles, 1 / 60); }
			return d.particles;
		};
		const a = run(false), b = run(true);
		check(a.x.every((x, i) => x === b.x[i] && a.y[i] === b.y[i] && a.z[i] === b.z[i]), `VBD (${stvk ? 'StVK' : 'springs'}): each colour's particles the other way round, the same steps`);
	}
	// Rayleigh damping damps the deformation, not the fall: a free cloth with
	// strong damping falls freely, springs or StVK
	for (const stvk of [false, true]) {
		const c = core.makeGrid({ quads: 10, size: 2 }), v = new core.VbdSolver();
		if (stvk) v.addTriangles(c, core.lameFromYoung(1000, 0.3, true), 0.05);
		else v.addSprings(core.makeSprings(c, { ksStruct: 500, kdStruct: -25, ksShear: 500, kdShear: -25, ksBend: 600, kdBend: -30 }));
		v.build(c.particles.n);
		for (let s = 0; s < 30; s++) { v.predict(c.particles, 1 / 60); v.contacts = []; v.solve(c.particles, null, 1 / 60); v.finish(c.particles, 1 / 60); }
		const vy = c.particles.vy.reduce((a, b) => a + b, 0) / c.particles.n;
		check(Math.abs(vy / (-9.81 * 0.5) - 1) < 1e-3, `VBD (${stvk ? 'StVK' : 'springs'}): with Rayleigh damping a free cloth still falls freely (${vy.toFixed(3)} m/s after 0.5 s)`);
	}
	const spring = (beta) => {
		const p = { n: 2, x: new Float32Array(2), y: new Float32Array([0, -1.1]), z: new Float32Array(2), vx: new Float32Array(2), vy: new Float32Array(2),
			vz: new Float32Array(2), mass: new Float32Array([0.1, 0.1]), invMass: new Float32Array([0, 10]) };
		const v = new core.VbdSolver();
		v.gravity = [0, 0, 0];
		v.iterations = 20;
		v.springs.push({ a: 0, b: 1, rest: 1, ks: 50, beta });
		v.build(2);
		for (let s = 0; s < 1200; s++) { v.predict(p, 1 / 600); v.solve(p, null, 1 / 600); v.finish(p, 1 / 600); }
		const stretch = -p.y[1] - 1;
		return 0.5 * 0.1 * p.vy[1] * p.vy[1] + 0.5 * 50 * stretch * stretch;
	};
	const e0 = 0.5 * 50 * 0.01, expected = e0 * Math.pow(1 / (1 + 500 / 360000), 1200), none = spring(0);
	check(Math.abs(none / expected - 1) < 0.05, `VBD: a spring loses implicit Euler's energy, ${none.toFixed(4)} J of ${expected.toFixed(4)}`);
	check(spring(0.02) < 0.01 * none, 'VBD: Rayleigh damping takes the rest');
	const p = { n: 1, x: new Float32Array(1), y: new Float32Array(1), z: new Float32Array(1), vx: new Float32Array([2]), vy: new Float32Array(1),
		vz: new Float32Array(1), mass: new Float32Array([0.01]), invMass: new Float32Array([100]) };
	const v = new core.VbdSolver();
	v.iterations = 5;
	v.contactStiffness = 1e5;
	v.build(1);
	for (let s = 0; s < 1200; s++) {
		v.predict(p, 1 / 600);
		v.contacts = v.y.y[0] < 0 ? [{ i: 0, n: [0, 1, 0], target: [v.y.x[0], 0, v.y.z[0]], friction: 0.5, stop: false }] : [];
		v.solve(p, null, 1 / 600);
		if (v.positions.y[0] < 0) v.positions.y[0] = 0;
		v.finish(p, 1 / 600);
	}
	const slide = 4 / (2 * 0.5 * 9.81);
	check(Math.abs(p.x[0] / slide - 1) < 0.1 && Math.abs(p.vx[0]) < 1e-3, `VBD: friction 0.5 stops a particle at 2 m/s after ${p.x[0].toFixed(3)} m (v²/(2 μ g) = ${slide.toFixed(3)} m)`);
}

// ---------------------------------------------------------------- augmented vertex block descent
// core.VbdSolver with 'augmented' (#62), as core/tests/test_avbd.cpp: a
// pendulum on a hard rod keeps its length and gains no energy; a 1 kg
// particle rests on the ground with no penetration; on a 20 degree slope
// friction 0.5 holds it, 0.2 lets it slide g (sin - mu cos) t^2 / 2
{
	const one = (mass, x, vx) => ({ n: 1, x: new Float32Array([x]), y: new Float32Array(1), z: new Float32Array(1), vx: new Float32Array([vx]), vy: new Float32Array(1),
		vz: new Float32Array(1), mass: new Float32Array([mass]), invMass: new Float32Array([1 / mass]) });
	const plane = (v, point, n, mu) => {
		const y = [v.y.x[0], v.y.y[0], v.y.z[0]], d = v3dot(n, y.map((c, k) => c - point[k]));
		v.contacts = d < 0 ? [{ i: 0, n, target: y.map((c, k) => c - d * n[k]), friction: mu, stop: false }] : [];
	};
	const v3dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
	{
		const p = { n: 2, x: new Float32Array([0, 0.1]), y: new Float32Array(2), z: new Float32Array(2), vx: new Float32Array(2), vy: new Float32Array(2),
			vz: new Float32Array(2), mass: new Float32Array([0.01, 0.01]), invMass: new Float32Array([0, 100]) };
		const v = new core.VbdSolver();
		v.augmented = true; v.iterations = 4;
		v.springs.push({ a: 0, b: 1, rest: 0.1, ks: 0, beta: 0, hard: true });
		v.build(2);
		const energy = () => 0.5 * 0.01 * (p.vx[1] ** 2 + p.vy[1] ** 2) + 0.01 * 9.81 * p.y[1];
		const e0 = energy();
		let gain = 0, error = 0;
		for (let s = 0; s < 6000; s++) {
			v.predict(p, 1 / 600); v.contacts = []; v.solve(p, null, 1 / 600); v.finish(p, 1 / 600);
			gain = Math.max(gain, energy() - e0);
			error = Math.max(error, Math.abs(Math.hypot(p.x[1] - p.x[0], p.y[1] - p.y[0]) - 0.1) / 0.1);
		}
		check(error < 2e-4 && gain < 1e-6, `AVBD: a pendulum on a hard rod keeps its length (${(error * 100).toFixed(4)} %) and gains no energy`);
	}
	{
		const p = one(1, 0, 0), v = new core.VbdSolver();
		p.y[0] = 0.1;
		v.augmented = true; v.iterations = 4; v.build(1);
		let depth = 0;
		for (let s = 0; s < 600; s++) {
			v.predict(p, 1 / 600); plane(v, [0, 0, 0], [0, 1, 0], 0); v.solve(p, null, 1 / 600);
			if (s > 300) depth = Math.max(depth, -v.positions.y[0]);
			v.finish(p, 1 / 600);
		}
		check(depth < 1e-5, `AVBD: 1 kg rests on the ground ${depth.toExponential(2)} m deep`);
	}
	const slope = (mu) => {
		const th = 0.35, n = [-Math.sin(th), Math.cos(th), 0], p = one(0.01, 0, 0), v = new core.VbdSolver();
		v.augmented = true; v.iterations = 4; v.build(1);
		for (let s = 0; s < 600; s++) { v.predict(p, 1 / 600); plane(v, [0, 0, 0], n, mu); v.solve(p, null, 1 / 600); v.finish(p, 1 / 600); }
		return Math.hypot(p.x[0], p.y[0]);
	};
	const expected = 0.5 * 9.81 * (Math.sin(0.35) - 0.2 * Math.cos(0.35));
	check(slope(0.5) < 1e-4, 'AVBD: friction 0.5 holds a particle on a 20 degree slope');
	check(Math.abs(slope(0.2) / expected - 1) < 0.05, `AVBD: friction 0.2 lets it slide ${slope(0.2).toFixed(3)} m in 1 s (${expected.toFixed(3)} m)`);
}

// ---------------------------------------------------------------- projective dynamics
// core.PdSolver (#33), as core/tests/test_pd.cpp: on the springs, a converged
// step is VBD's; the matrix is factored once; a spring loses implicit
// Euler's energy; a cloth or body moving with no gravity keeps its shape
{
	const stretched = () => {
		const c = core.makeGrid({ quads: 10, size: 2 });
		core.pin(c, 0); core.pin(c, 10);
		for (let i = 0; i < c.particles.n; i++) c.particles.x[i] *= 1.1;
		return c;
	};
	const k = { ksStruct: 500, kdStruct: 0, ksShear: 500, kdShear: 0, ksBend: 600, kdBend: 0 };
	const a = stretched(), pd = new core.PdSolver();
	pd.iterations = 3000;
	pd.addSprings(core.makeSprings(a, k));
	pd.predict(a.particles, 1 / 60);
	pd.solve(a.particles);
	const b = stretched(), v = new core.VbdSolver();
	v.init = 'inertia + acceleration';
	v.iterations = 3000;
	v.addSprings(core.makeSprings(b, k));
	v.build(b.particles.n);
	v.predict(b.particles, 1 / 60);
	v.contacts = [];
	v.solve(b.particles, null, 1 / 60);
	let apart = 0;
	for (let i = 0; i < a.particles.n; i++) apart = Math.max(apart, Math.hypot(pd.positions.x[i] - v.positions.x[i], pd.positions.y[i] - v.positions.y[i], pd.positions.z[i] - v.positions.z[i]));
	check(apart < 2e-5, `PD: on the springs, a converged step is VBD's (${apart.toExponential(2)} m apart)`);
	for (let s = 0; s < 20; s++) { pd.iterations = 2; pd.predict(a.particles, 1 / 60); pd.solve(a.particles); pd.finish(a.particles, 1 / 60); }
	check(pd.factorizations === 1, 'PD: the global matrix is factored once');

	const p = { n: 2, x: new Float32Array(2), y: new Float32Array([0, -1.1]), z: new Float32Array(2), vx: new Float32Array(2), vy: new Float32Array(2),
		vz: new Float32Array(2), mass: new Float32Array([0.1, 0.1]), invMass: new Float32Array([0, 10]) };
	const sp = new core.PdSolver();
	sp.gravity = [0, 0, 0];
	sp.iterations = 50;
	sp.springs.push({ a: 0, b: 1, rest: 1, weight: 50 });
	for (let s = 0; s < 1200; s++) { sp.predict(p, 1 / 600); sp.solve(p); sp.finish(p, 1 / 600); }
	const st = -p.y[1] - 1, e = 0.5 * 0.1 * p.vy[1] ** 2 + 0.5 * 50 * st * st, expected = 0.25 * Math.pow(1 / (1 + 500 / 360000), 1200);
	check(Math.abs(e / expected - 1) < 0.05, `PD: a spring loses implicit Euler's energy, ${e.toFixed(4)} J of ${expected.toFixed(4)}`);

	for (const tets of [false, true]) {
		const c = tets ? core.makeTetBlock({ nx: 4, ny: 2, nz: 2, cell: [0.2, 0.2, 0.2], density: 15 }) : core.makeGrid({ quads: 8, size: 2 });
		const q = c.particles, s = new core.PdSolver();
		for (let i = 0; i < q.n; i++) { q.invMass[i] = 1 / q.mass[i]; q.vx[i] = 1; q.vy[i] = 2; q.vz[i] = -3; }
		const x0 = Float64Array.from(q.x);
		if (tets) s.addTets(c, 1e4); else s.addTriangles(c, 500);
		s.gravity = [0, 0, 0];
		for (let k2 = 0; k2 < 60; k2++) { s.predict(q, 1 / 60); s.solve(q); s.finish(q, 1 / 60); }
		let worst = 0;
		for (let i = 0; i < q.n; i++) worst = Math.max(worst, Math.abs(q.x[i] - x0[i] - 1), Math.abs(q.vy[i] - 2));
		check(worst < 1e-4, `PD: a ${tets ? 'soft body of tetrahedra' : 'cloth of triangles'} moving with no gravity keeps its shape and momentum`);
	}
}

// ---------------------------------------------------------------- inextensible cloth
// core.FastProjectionSolver (Goldenthal et al. 2007), as
// core/tests/test_fast_projection.cpp: a pendulum lands on the closest
// point of its circle; the projection converges quadratically; a hanging
// chain's links hold the weights below them; a free cloth keeps its
// momentum; the app's method keeps the strain within its tolerance
{
	const particles = (n, m) => ({ n, x: new Float32Array(n), y: new Float32Array(n), z: new Float32Array(n), vx: new Float32Array(n),
		vy: new Float32Array(n), vz: new Float32Array(n), mass: new Float32Array(n).fill(m), invMass: new Float32Array(n).fill(1 / m) });

	const p = particles(2, 1);
	p.invMass[0] = 0; p.x[1] = 1;
	const fp = new core.FastProjectionSolver();
	fp.addConstraint(0, 1, 1);
	fp.tolerance = 1e-9;
	let closest = 0, gained = 0;
	for (let k = 0; k < 600; k++) {
		fp.predict(p, 1 / 600);
		const x0 = [fp.positions.x[1], fp.positions.y[1], fp.positions.z[1]];
		fp.project(p, 1 / 600);
		const x = [fp.positions.x[1], fp.positions.y[1], fp.positions.z[1]];
		closest = Math.max(closest, Math.abs(x[0] * x0[1] - x[1] * x0[0]) / Math.hypot(...x0));
		fp.finish(p, 1 / 600);
		gained = Math.max(gained, 0.5 * (p.vx[1] ** 2 + p.vy[1] ** 2) + 9.81 * p.y[1]);
	}
	check(closest < 1e-12, `ESIC: a pendulum's projection is the closest point of its circle (${closest.toExponential(1)} off the line)`);
	check(Math.abs(Math.hypot(p.x[1], p.y[1]) - 1) < 1e-6 && gained < 1e-5, 'ESIC: the pendulum keeps its length and gains no energy');

	const g = core.makeGrid({ quads: 10, size: 2 }), q = g.particles;
	for (let i = 0; i < q.n; i++) { q.vx[i] = 0.3 * Math.sin(i); q.vy[i] = -1; q.vz[i] = 2 * Math.cos(3 * i); }
	const cp = new core.FastProjectionSolver();
	cp.addCloth(g, { ksStruct: 0, kdStruct: 0, ksShear: 500, kdShear: -1, ksBend: 600, kdBend: -1 });
	cp.gravity = [0, 0, 0];
	cp.tolerance = 0;
	cp.maxIterations = 1;
	cp.predict(q, 1 / 60);
	const strains = [cp.maxStrain(cp.positions)];
	for (let j = 0; j < 4; j++) { cp.project(q, 1 / 60); strains.push(cp.maxStrain(cp.positions)); }
	check(strains[0] > 0.01 && strains.slice(1).every((s, j) => s <= Math.max(10 * strains[j] ** 2, 1e-12)) && strains[4] < 1e-10,
		`ESIC: the projection converges quadratically (${strains.map((s) => s.toExponential(1)).join(', ')})`);

	const n = 11, chain = particles(n, 0.1), cf = new core.FastProjectionSolver();
	chain.invMass[0] = 0;
	for (let i = 0; i < n; i++) chain.y[i] = -0.1 * i;
	for (let i = 0; i + 1 < n; i++) cf.addConstraint(i, i + 1, 0.1);
	cf.tolerance = 1e-10;
	cf.predict(chain, 1 / 600);
	cf.project(chain, 1 / 600);
	let worst = 0;
	for (let e = 0; e + 1 < n; e++) worst = Math.max(worst, Math.abs(cf.force[e] / ((n - 1 - e) * 0.1 * 9.81) - 1));
	check(worst < 1e-3, `ESIC: each link of a hanging chain holds the weight below it (${cf.force[0].toFixed(3)} N at the top, 9.81 N)`);

	const f = core.makeGrid({ quads: 8, size: 1 }), r = f.particles, mp = new core.FastProjectionSolver();
	for (let i = 0; i < r.n; i++) { r.vx[i] = 0.5 * Math.sin(i); r.vy[i] = 1; r.vz[i] = 0.5 * Math.cos(2 * i); }
	mp.addCloth(f, { ksStruct: 0, kdStruct: 0, ksShear: 5, kdShear: -0.001, ksBend: 5, kdBend: -0.001 });
	mp.implicit = false;
	mp.gravity = [0, 0, 0];
	const momentum = () => [0, 1, 2].map((d) => { let m = 0; for (let i = 0; i < r.n; i++) m += r.mass[i] * [r.vx, r.vy, r.vz][d][i]; return m; });
	const m0 = momentum();
	let most = 0;
	for (let k = 0; k < 300; k++) { mp.step(r, 1 / 600); most = Math.max(most, mp.maxStrain(r, r)); }
	const m1 = momentum(), drift = Math.hypot(...m1.map((v, d) => v - m0[d])) / Math.hypot(...m0);
	check(drift < 1e-5 && most <= mp.tolerance * 1.001, `ESIC: a free cloth keeps its momentum (drift ${drift.toExponential(1)}) and its edges within 0.1 %`);

	const esic = makeMethods().find((m) => m.name === 'ESIC');
	esic.init();
	let strain = 0, finite = true;
	for (let k = 0; k < 120; k++) {
		esic.step(1 / 60);
		strain = Math.max(strain, esic.strain);
		for (let i = 0; i < esic.particles.n; i++) finite &&= Number.isFinite(esic.particles.x[i]);
	}
	check(finite && strain <= 0.001 * 1.001, `ESIC (the app's method): 2 s over the ellipsoid, the strain within 0.1 % (${(strain * 100).toFixed(4)} %), ${esic.perStep.toFixed(2)} projection steps a step`);
}

console.log(`test_collision: ${checks} checks, ${failed} failed`);
process.exit(failed ? 1 : 0);
