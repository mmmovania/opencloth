// Last modified: 16 December 2026
// collision.js: the collision code of opencloth_core for the web app (#50),
// a port of opencloth/contact.h, proximity.h, broad_phase.h and ccd.h:
//   contacts      one particle against an obstacle, or a vertex-triangle /
//                 edge-edge pair of the cloth, as weights on up to four
//                 particles and a normal (opencloth::Contact)
//   proximity     the closest points of a triangle and a point, of two
//                 segments; pairs closer than a thickness
//   broad phase   particle boxes, a BVH (built once, refitted) and a spatial
//                 hash, giving the vertex-triangle and edge-edge pairs to test
//   CCD           over a step in which every particle moves on a straight
//                 line, when a vertex meets a triangle or an edge an edge
//   SelfCollision Resolve(): pushes the pairs apart and puts back what still
//                 crosses; Gather() / applyGathered() / applyGatheredFriction()
//                 for keeping pairs apart inside a solver's iterations
// Positions are "vec arrays" { x, y, z } (core.js); the arithmetic is in
// JavaScript's doubles, as the C++ CCD is. Same results as the C++ code up to
// the rounding of the Float32Array positions.

// ---------------------------------------------------------------- small vectors [x, y, z]
const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const scale = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const length = (a) => Math.sqrt(dot(a, a));
const lerp = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
const clamp01 = (v) => (v < 0 ? 0 : v > 1 ? 1 : v);
const at = (X, i) => [X.x[i], X.y[i], X.z[i]];

// ---------------------------------------------------------------- contacts
// separation = n . sum_k w[k] x[i[k]]; count 1: a particle and an obstacle
// (target: where the obstacle puts it, velocity: the obstacle's there)
export function makeContact() {
	return { count: 0, i: [-1, -1, -1, -1], w: [0, 0, 0, 0], n: [0, 1, 0], distance: 0, target: [0, 0, 0], velocity: [0, 0, 0], friction: 0 };
}

// moves the particles along n until the separation is the thickness (an
// obstacle's: to its target); no particle moves more than maxCorrection
export function applyContactPosition(c, X, invMass, thickness = 0, maxCorrection = 1e30) {
	if (c.count === 1) {
		const i = c.i[0];
		X.x[i] = c.target[0]; X.y[i] = c.target[1]; X.z[i] = c.target[2];
		return;
	}
	let separation = 0, denom = 0;
	for (let k = 0; k < c.count; k++) {
		const i = c.i[k];
		separation += c.w[k] * (c.n[0] * X.x[i] + c.n[1] * X.y[i] + c.n[2] * X.z[i]);
		denom += c.w[k] * c.w[k] * invMass[i];
	}
	// aim a little beyond the thickness, so that rounding does not report it again
	const delta = 1.01 * thickness - separation;
	if (delta <= 0 || denom <= 1e-12) return;
	const s = delta / denom;
	for (let k = 0; k < c.count; k++) {
		const i = c.i[k];
		let f = s * c.w[k] * invMass[i];
		if (f > maxCorrection) f = maxCorrection;
		else if (f < -maxCorrection) f = -maxCorrection;
		X.x[i] += f * c.n[0]; X.y[i] += f * c.n[1]; X.z[i] += f * c.n[2];
	}
}

// Coulomb friction for position-based solvers, after applyContactPosition on
// an obstacle's contact: the sliding over the surface in a step of h seconds
// (from 'start', relative to the obstacle's velocity) shrinks by up to
// friction x how far the contact pushed the particle out (-distance); all of
// it while shorter (it sticks)
export function applyContactPositionFriction(c, start, h, X) {
	if (c.count !== 1 || c.friction <= 0) return;
	const i = c.i[0], v = c.velocity, n = c.n;
	const d = [X.x[i] - start.x[i] - h * v[0], X.y[i] - start.y[i] - h * v[1], X.z[i] - start.z[i] - h * v[2]];
	const dn = dot(d, n);
	const slide = [d[0] - dn * n[0], d[1] - dn * n[1], d[2] - dn * n[2]];
	const len = length(slide), most = c.friction * (c.distance < 0 ? -c.distance : 0);
	const f = len <= most ? 1 : most / len;
	X.x[i] -= f * slide[0]; X.y[i] -= f * slide[1]; X.z[i] -= f * slide[2];
}

// A capsule { a, b, radius }: the points within radius of the segment a-b.
// A particle i at x inside it as a contact (else null): the normal from the
// segment's closest point, the target on the surface; the caller sets the
// velocity of a moving capsule.
export function capsuleContact(capsule, i, x, friction = 0) {
	const ab = sub(capsule.b, capsule.a), l2 = dot(ab, ab);
	const t = l2 > 0 ? clamp01(dot(sub(x, capsule.a), ab) / l2) : 0;
	const closest = add(capsule.a, scale(ab, t)), d = sub(x, closest), len = length(d);
	if (!(len < capsule.radius)) return null;
	let n;
	if (len > 1e-5 * capsule.radius) n = scale(d, 1 / len);
	else {		// on the segment: any direction across it
		n = cross(ab, Math.abs(ab[0]) < Math.abs(ab[1]) ? [1, 0, 0] : [0, 1, 0]);
		const l = length(n);
		n = l > 0 ? scale(n, 1 / l) : [0, 1, 0];
	}
	const c = makeContact();
	c.count = 1; c.i[0] = i; c.w[0] = 1;
	c.n = n;
	c.target = add(closest, scale(n, capsule.radius));
	c.distance = len - capsule.radius;
	c.friction = friction;
	return c;
}

// ---------------------------------------------------------------- proximity
// barycentric [u, v, w] of the point of triangle (a, b, c) closest to p (Ericson)
export function closestOnTriangle(p, a, b, c) {
	const ab = sub(b, a), ac = sub(c, a), ap = sub(p, a);
	const d1 = dot(ab, ap), d2 = dot(ac, ap);
	if (d1 <= 0 && d2 <= 0) return [1, 0, 0];
	const bp = sub(p, b), d3 = dot(ab, bp), d4 = dot(ac, bp);
	if (d3 >= 0 && d4 <= d3) return [0, 1, 0];
	const vc = d1 * d4 - d3 * d2;
	if (vc <= 0 && d1 >= 0 && d3 <= 0) { const v = d1 / (d1 - d3); return [1 - v, v, 0]; }
	const cp = sub(p, c), d5 = dot(ab, cp), d6 = dot(ac, cp);
	if (d6 >= 0 && d5 <= d6) return [0, 0, 1];
	const vb = d5 * d2 - d1 * d6;
	if (vb <= 0 && d2 >= 0 && d6 <= 0) { const w = d2 / (d2 - d6); return [1 - w, 0, w]; }
	const va = d3 * d6 - d5 * d4;
	if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) { const w = (d4 - d3) / (d4 - d3 + (d5 - d6)); return [0, 1 - w, w]; }
	const denom = 1 / (va + vb + vc), v = vb * denom, w = vc * denom;
	return [1 - v - w, v, w];
}

// [s, t] of the closest points p1 + s (p2 - p1) and q1 + t (q2 - q1) (Ericson)
export function closestOnSegments(p1, p2, q1, q2) {
	const d1 = sub(p2, p1), d2 = sub(q2, q1), r = sub(p1, q1);
	const a = dot(d1, d1), e = dot(d2, d2), f = dot(d2, r), tiny = 1e-20;
	if (a <= tiny && e <= tiny) return [0, 0];
	if (a <= tiny) return [0, clamp01(f / e)];
	const c = dot(d1, r);
	if (e <= tiny) return [clamp01(-c / a), 0];
	const b = dot(d1, d2), denom = a * e - b * b;
	let s = denom > tiny ? clamp01((b * f - c * e) / denom) : 0;
	let t = (b * s + f) / e;
	if (t < 0) { t = 0; s = clamp01(-c / a); } else if (t > 1) { t = 1; s = clamp01((b - c) / a); }
	return [s, t];
}

// the normal from a direction, or 'fallback' when it is too short ('tiny'),
// turned to the side the pair started on if 'start' is given
function orient(c, direction, fallback, tiny, start) {
	const len = length(direction);
	let n = len > tiny ? scale(direction, 1 / len) : fallback;
	const fl = length(n);
	n = fl < 1e-12 ? [0, 1, 0] : scale(n, 1 / fl);
	if (start) {
		let s0 = 0;
		for (let k = 0; k < c.count; k++) s0 += c.w[k] * dot(n, at(start, c.i[k]));
		if (s0 < 0) n = scale(n, -1);
	}
	c.n = n;
}

function vertexTriangleContact(p, a, b, t, bc) {
	const c = makeContact();
	c.count = 4;
	c.i = [p, a, b, t];
	c.w = [1, -bc[0], -bc[1], -bc[2]];
	return c;
}
function edgeEdgeContact(p1, p2, q1, q2, s, t) {
	const c = makeContact();
	c.count = 4;
	c.i = [p1, p2, q1, q2];
	c.w = [-(1 - s), -s, 1 - t, t];
	return c;
}

// vertex p closer than the thickness to triangle (a, b, c) at positions X: a
// contact (else null), its normal turned to the side of 'start' if given
export function vertexTriangleProximity(p, a, b, c, X, thickness, start = null) {
	const xp = at(X, p), xa = at(X, a), xb = at(X, b), xc = at(X, c);
	const bc = closestOnTriangle(xp, xa, xb, xc);
	const q = [bc[0] * xa[0] + bc[1] * xb[0] + bc[2] * xc[0], bc[0] * xa[1] + bc[1] * xb[1] + bc[2] * xc[1], bc[0] * xa[2] + bc[1] * xb[2] + bc[2] * xc[2]];
	const d = sub(xp, q);
	if (!(length(d) < thickness)) return null;
	const out = vertexTriangleContact(p, a, b, c, bc);
	orient(out, d, cross(sub(xb, xa), sub(xc, xa)), 1e-3 * thickness, start);
	out.distance = dot(out.n, d);
	return out;
}

// edges (p1, p2) and (q1, q2) closer than the thickness: a contact (else null)
export function edgeEdgeProximity(p1, p2, q1, q2, X, thickness, start = null) {
	const a1 = at(X, p1), a2 = at(X, p2), b1 = at(X, q1), b2 = at(X, q2);
	const [s, t] = closestOnSegments(a1, a2, b1, b2);
	const d = sub(lerp(b1, b2, t), lerp(a1, a2, s));
	if (!(length(d) < thickness)) return null;
	const out = edgeEdgeContact(p1, p2, q1, q2, s, t);
	orient(out, d, cross(sub(a2, a1), sub(b2, b1)), 1e-3 * thickness, start);
	out.distance = dot(out.n, d);
	return out;
}

// ---------------------------------------------------------------- boxes
// A box is 6 numbers (lo x, y, z, hi x, y, z) in a Float64Array, at an offset.
const BIG = 1e30;
function emptyBox(B, o) { B[o] = B[o + 1] = B[o + 2] = BIG; B[o + 3] = B[o + 4] = B[o + 5] = -BIG; }
function addPoint(B, o, x, y, z) {
	if (x < B[o]) B[o] = x; if (y < B[o + 1]) B[o + 1] = y; if (z < B[o + 2]) B[o + 2] = z;
	if (x > B[o + 3]) B[o + 3] = x; if (y > B[o + 4]) B[o + 4] = y; if (z > B[o + 5]) B[o + 5] = z;
}
function addBox(B, o, C, p) {
	if (C[p] < B[o]) B[o] = C[p]; if (C[p + 1] < B[o + 1]) B[o + 1] = C[p + 1]; if (C[p + 2] < B[o + 2]) B[o + 2] = C[p + 2];
	if (C[p + 3] > B[o + 3]) B[o + 3] = C[p + 3]; if (C[p + 4] > B[o + 4]) B[o + 4] = C[p + 4]; if (C[p + 5] > B[o + 5]) B[o + 5] = C[p + 5];
}
const overlaps = (B, o, C, p) =>
	B[o] <= C[p + 3] && C[p] <= B[o + 3] && B[o + 1] <= C[p + 4] && C[p + 1] <= B[o + 4] && B[o + 2] <= C[p + 5] && C[p + 2] <= B[o + 5];

// the 12 edges of box o of B as 24 points, appended to 'out' (an array)
export function appendBoxLines(B, o, out) {
	const lo = [B[o], B[o + 1], B[o + 2]], hi = [B[o + 3], B[o + 4], B[o + 5]];
	const c = [[lo[0], lo[1], lo[2]], [hi[0], lo[1], lo[2]], [hi[0], hi[1], lo[2]], [lo[0], hi[1], lo[2]],
		[lo[0], lo[1], hi[2]], [hi[0], lo[1], hi[2]], [hi[0], hi[1], hi[2]], [lo[0], hi[1], hi[2]]];
	for (const k of [0, 1, 1, 2, 2, 3, 3, 0, 4, 5, 5, 6, 6, 7, 7, 4, 0, 4, 1, 5, 2, 6, 3, 7]) out.push(c[k][0], c[k][1], c[k][2]);
}

// What collides: the cloth's triangles and their edges, each once
// (opencloth::MakeCollisionMesh: in the order they are first met, a < b)
export function makeCollisionMesh(cloth) {
	const tri = cloth.triangles, nt = tri.length / 3, seen = new Set(), edges = [];
	for (let t = 0; t < nt; t++)
		for (let k = 0; k < 3; k++) {
			let a = tri[3 * t + k], b = tri[3 * t + ((k + 1) % 3)];
			if (a > b) [a, b] = [b, a];
			const key = a * 4194304 + b;
			if (!seen.has(key)) { seen.add(key); edges.push(a, b); }
		}
	return { triangles: cloth.triangles, edges: Uint32Array.from(edges), numParticles: cloth.particles.n, numTriangles: nt, numEdges: edges.length / 2 };
}

// the particles' boxes: positions in X (and Xend, if given), grown by margin
export function particleBoxes(X, Xend, n, margin, out) {
	if (!out || out.length !== 6 * n) out = new Float64Array(6 * n);
	for (let i = 0; i < n; i++) {
		const o = 6 * i;
		let x = X.x[i], y = X.y[i], z = X.z[i];
		out[o] = out[o + 3] = x; out[o + 1] = out[o + 4] = y; out[o + 2] = out[o + 5] = z;
		if (Xend) addPoint(out, o, Xend.x[i], Xend.y[i], Xend.z[i]);
		out[o] -= margin; out[o + 1] -= margin; out[o + 2] -= margin;
		out[o + 3] += margin; out[o + 4] += margin; out[o + 5] += margin;
	}
	return out;
}

// ---------------------------------------------------------------- BVH
// A tree over n boxes: split at the median of the centres along the longest
// axis, parents before children; refit() keeps the tree and updates the boxes.
export class Bvh {
	build(boxes, n) {
		this.count = 0;
		this.depth = 0;
		if (n === 0) return;
		const max = 2 * n;
		this.box = new Float64Array(6 * max);
		this.left = new Int32Array(max).fill(-1);
		this.right = new Int32Array(max).fill(-1);
		this.primitive = new Int32Array(max).fill(-1);
		this.size = new Int32Array(max).fill(1);
		const order = new Int32Array(n);
		for (let k = 0; k < n; k++) order[k] = k;
		const range = (begin, end, depth) => {
			const index = this.count++;
			this.depth = Math.max(this.depth, depth);
			const o = 6 * index;
			emptyBox(this.box, o);
			for (let k = begin; k < end; k++) addBox(this.box, o, boxes, 6 * order[k]);
			if (end - begin === 1) { this.primitive[index] = order[begin]; return index; }
			const sx = this.box[o + 3] - this.box[o], sy = this.box[o + 4] - this.box[o + 1], sz = this.box[o + 5] - this.box[o + 2];
			const axis = sx >= sy && sx >= sz ? 0 : sy >= sz ? 1 : 2;
			const key = (p) => boxes[6 * p + axis] + boxes[6 * p + 3 + axis];
			const part = Array.from(order.subarray(begin, end)).sort((a, b) => key(a) - key(b));
			order.set(part, begin);
			const mid = begin + ((end - begin) >> 1);
			this.left[index] = range(begin, mid, depth + 1);
			this.right[index] = range(mid, end, depth + 1);
			this.size[index] = end - begin;
			return index;
		};
		range(0, n, 0);
		this.stack = new Int32Array(Math.max(64, 4 * (this.depth + 2)));
	}
	refit(boxes) {
		const B = this.box;
		for (let k = this.count - 1; k >= 0; k--) {
			const o = 6 * k, p = this.primitive[k];
			if (p >= 0) for (let c = 0; c < 6; c++) B[o + c] = boxes[6 * p + c];
			else {
				const l = 6 * this.left[k], r = 6 * this.right[k];
				for (let c = 0; c < 3; c++) {
					B[o + c] = Math.min(B[l + c], B[r + c]);
					B[o + 3 + c] = Math.max(B[l + 3 + c], B[r + 3 + c]);
				}
			}
		}
	}
	// f(primitive) for every primitive whose box overlaps box q of Q
	query(Q, q, f) {
		if (!this.count) return;
		const s = this.stack, B = this.box;
		let top = 0;
		s[top++] = 0;
		while (top > 0) {
			const k = s[--top];
			if (!overlaps(B, 6 * k, Q, q)) continue;
			if (this.primitive[k] >= 0) f(this.primitive[k]);
			else { s[top++] = this.left[k]; s[top++] = this.right[k]; }
		}
	}
	// f(a, b) once for every two primitives whose boxes overlap: the tree against itself
	selfPairs(f) {
		if (!this.count) return;
		const B = this.box, P = this.primitive, L = this.left, R = this.right, S = this.size;
		const stack = [0, 0];
		while (stack.length) {
			const b = stack.pop(), a = stack.pop();
			if (a === b) {
				if (P[a] < 0) stack.push(L[a], L[a], R[a], R[a], L[a], R[a]);
				continue;
			}
			if (!overlaps(B, 6 * a, B, 6 * b)) continue;
			if (P[a] >= 0 && P[b] >= 0) f(P[a], P[b]);
			else if (P[b] >= 0 || (P[a] < 0 && S[a] >= S[b])) stack.push(L[a], b, R[a], b);
			else stack.push(a, L[b], a, R[b]);
		}
	}
	// f(boxes, offset, depth, leaf) for every node, the root at depth 0
	forEachNode(f) {
		if (!this.count) return;
		const stack = [0, 0];
		while (stack.length) {
			const d = stack.pop(), k = stack.pop();
			const leaf = this.primitive[k] >= 0;
			f(this.box, 6 * k, d, leaf);
			if (!leaf) stack.push(this.left[k], d + 1, this.right[k], d + 1);
		}
	}
	get numNodes() { return this.count || 0; }
}

// ---------------------------------------------------------------- spatial hash
// every box in the cells of size 'cell' it overlaps; counting sort into a table
export class SpatialHash {
	build(boxes, n, cell) {
		this.cell = cell;
		const table = 2 * n + 1;
		this.table = table;
		const start = new Int32Array(table + 1);
		this.stamp = new Int32Array(n).fill(-1);
		let total = 0;
		for (let k = 0; k < n; k++)
			this.cells(boxes, 6 * k, (h) => { start[h]++; total++; });
		let sum = 0;
		for (let h = 0; h < table; h++) { sum += start[h]; start[h] = sum; }
		start[table] = sum;
		const items = new Int32Array(total);
		for (let k = 0; k < n; k++) this.cells(boxes, 6 * k, (h) => { items[--start[h]] = k; });
		this.start = start;
		this.items = items;
	}
	hash(x, y, z) {
		const h = (Math.imul(x, 92837111) ^ Math.imul(y, 689287499) ^ Math.imul(z, 283923481)) >>> 0;
		return h % this.table;
	}
	cells(B, o, f) {
		const c = this.cell;
		const x0 = Math.floor(B[o] / c), x1 = Math.floor(B[o + 3] / c), y0 = Math.floor(B[o + 1] / c), y1 = Math.floor(B[o + 4] / c);
		const z0 = Math.floor(B[o + 2] / c), z1 = Math.floor(B[o + 5] / c);
		for (let z = z0; z <= z1; z++) for (let y = y0; y <= y1; y++) for (let x = x0; x <= x1; x++) f(this.hash(x, y, z));
	}
	// f(primitive) for each primitive sharing a cell with box q of Q and overlapping it, once ('key': new per query)
	query(Q, q, boxes, key, f) {
		const start = this.start, items = this.items, stamp = this.stamp;
		this.cells(Q, q, (h) => {
			for (let k = start[h]; k < start[h + 1]; k++) {
				const p = items[k];
				if (stamp[p] === key) continue;
				stamp[p] = key;
				if (overlaps(boxes, 6 * p, Q, q)) f(p);
			}
		});
	}
}

// ---------------------------------------------------------------- the broad phases
// find(mesh, particleBoxes, out): out.vt = [vertex, triangle, ...] (not its
// own), out.ee = [e, f, ...] (e < f, no shared particle), each pair once
function primitiveBoxes(bp, mesh, pb) {
	const nt = mesh.numTriangles, ne = mesh.numEdges, T = mesh.triangles, E = mesh.edges;
	if (!bp.triangleBoxes || bp.triangleBoxes.length !== 6 * nt) bp.triangleBoxes = new Float64Array(6 * nt);
	if (!bp.edgeBoxes || bp.edgeBoxes.length !== 6 * ne) bp.edgeBoxes = new Float64Array(6 * ne);
	const tb = bp.triangleBoxes, eb = bp.edgeBoxes;
	for (let t = 0; t < nt; t++) {
		const o = 6 * t;
		for (let c = 0; c < 6; c++) tb[o + c] = pb[6 * T[3 * t] + c];
		addBox(tb, o, pb, 6 * T[3 * t + 1]);
		addBox(tb, o, pb, 6 * T[3 * t + 2]);
	}
	for (let e = 0; e < ne; e++) {
		const o = 6 * e;
		for (let c = 0; c < 6; c++) eb[o + c] = pb[6 * E[2 * e] + c];
		addBox(eb, o, pb, 6 * E[2 * e + 1]);
	}
}
const inTriangle = (m, v, t) => m.triangles[3 * t] === v || m.triangles[3 * t + 1] === v || m.triangles[3 * t + 2] === v;
function shareParticle(m, e, f) {
	const a = m.edges[2 * e], b = m.edges[2 * e + 1], c = m.edges[2 * f], d = m.edges[2 * f + 1];
	return a === c || a === d || b === c || b === d;
}

// builds its trees the first time (or after rebuild()), refits them afterwards
export class BvhBroadPhase {
	constructor() { this.triangles = new Bvh(); this.edges = new Bvh(); this.built = false; }
	get name() { return 'BVH'; }
	rebuild() { this.built = false; }
	find(mesh, pb, out) {
		out.vt.length = 0; out.ee.length = 0;
		primitiveBoxes(this, mesh, pb);
		if (!this.built) {
			this.triangles.build(this.triangleBoxes, mesh.numTriangles);
			this.edges.build(this.edgeBoxes, mesh.numEdges);
			this.built = true;
		} else {
			this.triangles.refit(this.triangleBoxes);
			this.edges.refit(this.edgeBoxes);
		}
		const vt = out.vt, ee = out.ee;
		for (let v = 0; v < mesh.numParticles; v++)
			this.triangles.query(pb, 6 * v, (t) => { if (!inTriangle(mesh, v, t)) vt.push(v, t); });
		this.edges.selfPairs((e, f) => { if (!shareParticle(mesh, e, f)) ee.push(e < f ? e : f, e < f ? f : e); });
	}
}

// cell: the grid's cell size (the 0.1 demo: twice the particle spacing)
export class HashBroadPhase {
	constructor(cell) { this.cell = cell; this.triangles = new SpatialHash(); this.edges = new SpatialHash(); }
	get name() { return 'spatial hash'; }
	find(mesh, pb, out) {
		out.vt.length = 0; out.ee.length = 0;
		primitiveBoxes(this, mesh, pb);
		this.triangles.build(this.triangleBoxes, mesh.numTriangles, this.cell);
		this.edges.build(this.edgeBoxes, mesh.numEdges, this.cell);
		const vt = out.vt, ee = out.ee;
		for (let v = 0; v < mesh.numParticles; v++)
			this.triangles.query(pb, 6 * v, this.triangleBoxes, v, (t) => { if (!inTriangle(mesh, v, t)) vt.push(v, t); });
		for (let e = 0; e < mesh.numEdges; e++)
			this.edges.query(this.edgeBoxes, 6 * e, this.edgeBoxes, e, (f) => { if (f > e && !shareParticle(mesh, e, f)) ee.push(e, f); });
	}
}

// every pair whose boxes overlap, by testing all of them (for the tests)
export function findCandidatesBruteForce(mesh, pb) {
	const bp = {}, out = { vt: [], ee: [] };
	primitiveBoxes(bp, mesh, pb);
	for (let v = 0; v < mesh.numParticles; v++)
		for (let t = 0; t < mesh.numTriangles; t++)
			if (overlaps(bp.triangleBoxes, 6 * t, pb, 6 * v) && !inTriangle(mesh, v, t)) out.vt.push(v, t);
	for (let e = 0; e < mesh.numEdges; e++)
		for (let f = e + 1; f < mesh.numEdges; f++)
			if (overlaps(bp.edgeBoxes, 6 * e, bp.edgeBoxes, 6 * f) && !shareParticle(mesh, e, f)) out.ee.push(e, f);
	return out;
}

// ---------------------------------------------------------------- CCD
// the coefficients [c0, c1, c2, c3] of dot(cross(b - a, c - a), d - a) as a
// cubic in t, for points moving at constant velocities
function coplanarityCubic(a0, va, b0, vb, c0, vc, d0, vd) {
	const B0 = sub(b0, a0), Bv = sub(vb, va), C0 = sub(c0, a0), Cv = sub(vc, va), D0 = sub(d0, a0), Dv = sub(vd, va);
	const X0 = cross(B0, C0), X1 = add(cross(B0, Cv), cross(Bv, C0)), X2 = cross(Bv, Cv);
	return [dot(X0, D0), dot(X1, D0) + dot(X0, Dv), dot(X2, D0) + dot(X1, Dv), dot(X2, Dv)];
}

// the roots in [0, 1] of c3 t^3 + c2 t^2 + c1 t + c0, in increasing order:
// Bernstein rejection, then bisection on monotonic pieces
export function cubicRoots(c3, c2, c1, c0) {
	const sc = Math.max(Math.abs(c3), Math.abs(c2), Math.abs(c1), Math.abs(c0));
	if (sc < 1e-30) return [0, 0.5, 1];		// they stay coplanar: test a few times instead
	c3 /= sc; c2 /= sc; c1 /= sc; c0 /= sc;
	const b0 = c0, b1 = c0 + c1 / 3, b2 = c0 + (2 * c1 + c2) / 3, b3 = c0 + c1 + c2 + c3;
	if ((b0 > 0 && b1 > 0 && b2 > 0 && b3 > 0) || (b0 < 0 && b1 < 0 && b2 < 0 && b3 < 0)) return [];
	const ts = [0];
	const A = 3 * c3, B = 2 * c2, C = c1;
	if (Math.abs(A) > 1e-12) {
		const disc = B * B - 4 * A * C;
		if (disc >= 0) {
			const s = Math.sqrt(disc);
			let r1 = (-B - s) / (2 * A), r2 = (-B + s) / (2 * A);
			if (r1 > r2) [r1, r2] = [r2, r1];
			if (r1 > 0 && r1 < 1) ts.push(r1);
			if (r2 > 0 && r2 < 1) ts.push(r2);
		}
	} else if (Math.abs(B) > 1e-12) {
		const r = -C / B;
		if (r > 0 && r < 1) ts.push(r);
	}
	ts.push(1);
	const f = (t) => ((c3 * t + c2) * t + c1) * t + c0;
	const roots = [];
	for (let k = 0; k + 1 < ts.length; k++) {
		let lo = ts[k], hi = ts[k + 1], flo = f(lo);
		const fhi = f(hi);
		if (flo === 0) {
			if (!roots.length || roots[roots.length - 1] !== lo) roots.push(lo);
			continue;
		}
		if (flo * fhi > 0) continue;
		for (let it = 0; it < 50; it++) {
			const mid = 0.5 * (lo + hi), fm = f(mid);
			if (flo * fm <= 0) hi = mid; else { lo = mid; flo = fm; }
		}
		roots.push(0.5 * (lo + hi));
	}
	return roots;
}

// along n, points a (start and end of their motion) more than gap from points b
function separated(n, a, b, gap) {
	const len = length(n);
	if (len < 1e-30) return false;
	let alo = 1e300, ahi = -1e300, blo = 1e300, bhi = -1e300;
	for (const p of a) { const d = dot(n, p); if (d < alo) alo = d; if (d > ahi) ahi = d; }
	for (const p of b) { const d = dot(n, p); if (d < blo) blo = d; if (d > bhi) bhi = d; }
	return blo - ahi > gap * len || alo - bhi > gap * len;
}

const TOUCH = (thickness) => 1e-6 + 1e-3 * thickness;

// vertex p and triangle (a, b, c) moving from X0 to X1: a contact (else null)
// if they meet on the way, or (proximity) end closer than the thickness
export function vertexTriangleCcd(p, a, b, c, X0, X1, thickness, proximity) {
	const p0 = at(X0, p), a0 = at(X0, a), b0 = at(X0, b), c0 = at(X0, c);
	const p1 = at(X1, p), a1 = at(X1, a), b1 = at(X1, b), c1 = at(X1, c);
	if (separated(cross(sub(b0, a0), sub(c0, a0)), [p0, p1], [a0, b0, c0, a1, b1, c1], thickness)) return null;
	if (proximity) {
		const near = vertexTriangleProximity(p, a, b, c, X1, thickness, X0);
		if (near) return near;
	}
	const k = coplanarityCubic(a0, sub(a1, a0), b0, sub(b1, b0), c0, sub(c1, c0), p0, sub(p1, p0));
	for (const t of cubicRoots(k[3], k[2], k[1], k[0])) {
		const pt = lerp(p0, p1, t), at_ = lerp(a0, a1, t), bt = lerp(b0, b1, t), ct = lerp(c0, c1, t);
		const bc = closestOnTriangle(pt, at_, bt, ct);
		const q = add(add(scale(at_, bc[0]), scale(bt, bc[1])), scale(ct, bc[2]));
		if (length(sub(pt, q)) < TOUCH(thickness)) {
			const out = vertexTriangleContact(p, a, b, c, bc);
			orient(out, [0, 0, 0], cross(sub(bt, at_), sub(ct, at_)), 1e-12, X0);		// touching: the triangle's normal
			return out;
		}
	}
	// the backup for nearly coplanar motion: the vertex changed sides while close to the triangle and over it
	const n0 = cross(sub(b0, a0), sub(c0, a0)), n1 = cross(sub(b1, a1), sub(c1, a1));
	const l0 = length(n0), l1 = length(n1);
	if (l0 > 1e-20 && l1 > 1e-20) {
		const s0 = dot(n0, sub(p0, a0)) / l0, s1 = dot(n1, sub(p1, a1)) / l1;
		if (s0 * s1 <= 0 && Math.abs(s0) < thickness && Math.abs(s1) < thickness) {
			const bc0 = closestOnTriangle(p0, a0, b0, c0), bc1 = closestOnTriangle(p1, a1, b1, c1);
			const q0 = add(add(scale(a0, bc0[0]), scale(b0, bc0[1])), scale(c0, bc0[2]));
			const q1 = add(add(scale(a1, bc1[0]), scale(b1, bc1[1])), scale(c1, bc1[2]));
			const over0 = length(sub(p0, q0)) < Math.abs(s0) + 1e-3 * thickness;
			const over1 = length(sub(p1, q1)) < Math.abs(s1) + 1e-3 * thickness;
			if (over0 || over1) {
				const out = vertexTriangleContact(p, a, b, c, over1 ? bc1 : bc0);
				orient(out, [0, 0, 0], n1, 1e-12, X0);
				return out;
			}
		}
	}
	return null;
}

// edges (e1, e2) and (f1, f2) moving from X0 to X1: a contact (else null)
export function edgeEdgeCcd(e1, e2, f1, f2, X0, X1, thickness, proximity) {
	const p10 = at(X0, e1), p20 = at(X0, e2), q10 = at(X0, f1), q20 = at(X0, f2);
	const p11 = at(X1, e1), p21 = at(X1, e2), q11 = at(X1, f1), q21 = at(X1, f2);
	if (separated(cross(sub(p20, p10), sub(q20, q10)), [p10, p20, p11, p21], [q10, q20, q11, q21], thickness)) return null;
	if (proximity) {
		const near = edgeEdgeProximity(e1, e2, f1, f2, X1, thickness, X0);
		if (near) return near;
	}
	const k = coplanarityCubic(p10, sub(p11, p10), p20, sub(p21, p20), q10, sub(q11, q10), q20, sub(q21, q20));
	for (const tt of cubicRoots(k[3], k[2], k[1], k[0])) {
		const p1t = lerp(p10, p11, tt), p2t = lerp(p20, p21, tt), q1t = lerp(q10, q11, tt), q2t = lerp(q20, q21, tt);
		const [s, t] = closestOnSegments(p1t, p2t, q1t, q2t);
		if (length(sub(lerp(q1t, q2t, t), lerp(p1t, p2t, s))) < TOUCH(thickness)) {
			const out = edgeEdgeContact(e1, e2, f1, f2, s, t);
			orient(out, [0, 0, 0], cross(sub(p2t, p1t), sub(q2t, q1t)), 1e-12, X0);
			return out;
		}
	}
	// the backup: the side of edge f that edge e is on changed while the closest
	// points were close and inside both edges (not for nearly parallel edges,
	// whose cross product turns at random)
	const m0 = cross(sub(p20, p10), sub(q20, q10)), m1 = cross(sub(p21, p11), sub(q21, q11));
	const k0 = length(m0), k1 = length(m1);
	const par0 = 0.05 * length(sub(p20, p10)) * length(sub(q20, q10)), par1 = 0.05 * length(sub(p21, p11)) * length(sub(q21, q11));
	if (k0 > 1e-20 && k1 > 1e-20 && k0 > par0 && k1 > par1) {
		const s0 = dot(m0, sub(q10, p10)) / k0, s1 = dot(m1, sub(q11, p11)) / k1;
		if (s0 * s1 <= 0 && Math.abs(s0) < thickness && Math.abs(s1) < thickness) {
			const [a0, b0] = closestOnSegments(p10, p20, q10, q20), [a1, b1] = closestOnSegments(p11, p21, q11, q21);
			const inner0 = a0 > 0 && a0 < 1 && b0 > 0 && b0 < 1, inner1 = a1 > 0 && a1 < 1 && b1 > 0 && b1 < 1;
			if (inner0 || inner1) {
				const out = edgeEdgeContact(e1, e2, f1, f2, inner1 ? a1 : a0, inner1 ? b1 : b0);
				orient(out, [0, 0, 0], m1, 1e-12, X0);
				return out;
			}
		}
	}
	return null;
}

// ---------------------------------------------------------------- self-collision
// One step of self-collision (opencloth::SelfCollision). init(cloth, broad)
// (a refitted BVH unless another broad phase is given), then
// resolve(X0, X, invMass): from the start positions X0 to the end positions
// X (changed in place), 'passes' passes of detection and 'sweeps' sweeps of
// the contacts (forwards, backwards) until no pair crosses or ends closer than
// the thickness; what still crosses goes back to its start (the fail-safe).
// Returns { contacts, passes, frozen }.
export class SelfCollision {
	constructor() {
		this.thickness = 0.01;
		this.passes = 2;
		this.sweeps = 4;
		this.maxCorrection = 0.1;
		this.candidates = { vt: [], ee: [] };
		this.contacts = [];
		this.gathered = [];
		this.backwards = false;
	}
	init(cloth, broad = null) {
		this.mesh = makeCollisionMesh(cloth);
		this.broadPhase = broad || new BvhBroadPhase();
	}

	detect(X0, X1, proximity, candidates, margin) {
		const m = this.mesh, out = [];
		if (candidates) {
			this.boxes = particleBoxes(X0, X1, m.numParticles, margin, this.boxes);
			this.broadPhase.find(m, this.boxes, this.candidates);
		}
		// the motion now, grown by the thickness: a pair whose boxes are apart cannot meet
		const b = (this.tight = particleBoxes(X0, X1, m.numParticles, this.thickness, this.tight));
		const tb = (this.tightTriangles = this.tightTriangles && this.tightTriangles.length === 6 * m.numTriangles ? this.tightTriangles : new Float64Array(6 * m.numTriangles));
		const eb = (this.tightEdges = this.tightEdges && this.tightEdges.length === 6 * m.numEdges ? this.tightEdges : new Float64Array(6 * m.numEdges));
		const T = m.triangles, E = m.edges;
		for (let t = 0; t < m.numTriangles; t++) {
			const o = 6 * t;
			for (let c = 0; c < 6; c++) tb[o + c] = b[6 * T[3 * t] + c];
			addBox(tb, o, b, 6 * T[3 * t + 1]);
			addBox(tb, o, b, 6 * T[3 * t + 2]);
		}
		for (let e = 0; e < m.numEdges; e++) {
			const o = 6 * e;
			for (let c = 0; c < 6; c++) eb[o + c] = b[6 * E[2 * e] + c];
			addBox(eb, o, b, 6 * E[2 * e + 1]);
		}
		const vt = this.candidates.vt, ee = this.candidates.ee;
		for (let k = 0; k + 1 < vt.length; k += 2) {
			const v = vt[k], t = vt[k + 1];
			if (!overlaps(tb, 6 * t, b, 6 * v)) continue;
			const c = vertexTriangleCcd(v, T[3 * t], T[3 * t + 1], T[3 * t + 2], X0, X1, this.thickness, proximity);
			if (c) out.push(c);
		}
		for (let k = 0; k + 1 < ee.length; k += 2) {
			const e = ee[k], f = ee[k + 1];
			if (!overlaps(eb, 6 * e, eb, 6 * f)) continue;
			const c = edgeEdgeCcd(E[2 * e], E[2 * e + 1], E[2 * f], E[2 * f + 1], X0, X1, this.thickness, proximity);
			if (c) out.push(c);
		}
		return out;
	}

	resolve(X0, X, invMass) {
		const stats = { contacts: 0, passes: 0, frozen: 0 };
		for (let pass = 0; pass < this.passes; pass++) {
			const contacts = this.detect(X0, X, true, pass === 0, this.thickness);
			if (pass === 0) stats.contacts = contacts.length;
			this.contacts = contacts;
			if (!contacts.length) break;
			stats.passes = pass + 1;
			const n = contacts.length;
			for (let sweep = 0; sweep < Math.max(1, this.sweeps); sweep++)		// forwards, backwards, ...
				for (let k = 0; k < n; k++)
					applyContactPosition(contacts[sweep % 2 ? n - 1 - k : k], X, invMass, this.thickness, this.maxCorrection);
		}
		// the fail-safe: what still passes through the cloth goes back to its start
		// (free of intersections), again until none is left
		const back = new Uint8Array(this.mesh.numParticles);
		for (let first = true; ; first = false) {
			const contacts = this.detect(X0, X, false, first, this.thickness);
			let changed = false;
			for (const c of contacts)
				for (let k = 0; k < c.count; k++) {
					const i = c.i[k];
					if (back[i]) continue;
					back[i] = 1;
					X.x[i] = X0.x[i]; X.y[i] = X0.y[i]; X.z[i] = X0.z[i];
					stats.frozen++;
					changed = true;
				}
			if (!changed) break;
		}
		this.frozen = back;
		return stats;
	}

	// For solvers that iterate (PBD): the pairs closer than thickness + margin at
	// X1 (their normals from X0), to keep apart inside the iterations with
	// applyGathered(); resolve() afterwards still checks the motion
	gather(X0, X1, margin) {
		const m = this.mesh, reach = this.thickness + margin, T = m.triangles, E = m.edges;
		this.boxes = particleBoxes(X0, X1, m.numParticles, reach, this.boxes);
		this.broadPhase.find(m, this.boxes, this.candidates);
		const out = [], vt = this.candidates.vt, ee = this.candidates.ee;
		for (let k = 0; k + 1 < vt.length; k += 2) {
			const t = vt[k + 1], c = vertexTriangleProximity(vt[k], T[3 * t], T[3 * t + 1], T[3 * t + 2], X1, reach, X0);
			if (c) out.push(c);
		}
		for (let k = 0; k + 1 < ee.length; k += 2) {
			const e = ee[k], f = ee[k + 1], c = edgeEdgeProximity(E[2 * e], E[2 * e + 1], E[2 * f], E[2 * f + 1], X1, reach, X0);
			if (c) out.push(c);
		}
		// how far each pair is inside the thickness: the "normal force" of its friction
		this.pushed = out.map((c) => (c.distance < this.thickness ? this.thickness - c.distance : 0));
		this.gathered = out;
		return out.length;
	}
	// each call runs through the pairs the other way round from the last
	applyGathered(X, invMass) {
		const g = this.gathered, n = g.length;
		for (let j = 0; j < n; j++) applyContactPosition(g[this.backwards ? n - 1 - j : j], X, invMass, this.thickness, this.maxCorrection);
		this.backwards = !this.backwards;
	}
	// Coulomb friction between the gathered pairs, once after the iterations:
	// their sliding since X0 shrinks by up to friction x how far inside the
	// thickness they were
	applyGatheredFriction(X0, friction, X, invMass) {
		if (friction <= 0) return;
		const g = this.gathered, used = new Float64Array(g.length);
		for (let sweep = 0; sweep < Math.max(1, this.sweeps); sweep++)
			for (let k = 0; k < g.length; k++) {
				const c = g[k], most = friction * this.pushed[k] - used[k];
				if (most <= 0) continue;
				let denom = 0, sx = 0, sy = 0, sz = 0;
				for (let m = 0; m < c.count; m++) {
					const i = c.i[m], w = c.w[m];
					sx += w * (X.x[i] - X0.x[i]); sy += w * (X.y[i] - X0.y[i]); sz += w * (X.z[i] - X0.z[i]);
					denom += w * w * invMass[i];
				}
				if (denom <= 1e-12) continue;
				const sn = sx * c.n[0] + sy * c.n[1] + sz * c.n[2];
				sx -= sn * c.n[0]; sy -= sn * c.n[1]; sz -= sn * c.n[2];
				const len = Math.sqrt(sx * sx + sy * sy + sz * sz), take = len < most ? len : most;
				if (take <= 0) continue;
				used[k] += take;
				const f = -take / (len * denom);
				for (let m = 0; m < c.count; m++) {
					const i = c.i[m], s = c.w[m] * invMass[i] * f;
					X.x[i] += s * sx; X.y[i] += s * sy; X.z[i] += s * sz;
				}
			}
	}
}
