// Last modified: 31 December 2026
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
//   SelfCollision resolve(): pushes the pairs apart, moves what still
//                 crosses as rigid impact zones (#36) and puts back what is
//                 left; gather() / applyGathered() / applyGatheredFriction()
//                 for keeping pairs apart inside a solver's iterations
//   OGC           Offset Geometric Contact's contact sets (#96; opencloth/ogc.h):
//                 ogcTopology(), ogcVertexTriangle(), ogcEdgeEdge(),
//                 ogcEvaluate(); SelfCollision's 'ogc' gathers through them
//   untangling    findIntersections(), untangle() (#37): a cloth already
//                 through itself moved back (opencloth::Untangle)
//   CollisionPass the obstacles, self-collision and CCD in one pass for any
//                 integrator, with predictive contacts (#34) and the
//                 velocity-level self-collision of the force-based methods
//                 (opencloth/collision_pass.h)
//   still shapes  (opencloth/mesh_collider.h, #30) triangle meshes (OBJ,
//                 boxes, tori), MeshCollider (a BVH over them: contacts, and
//                 paths through a triangle) and SdfCollider (signed distances
//                 on a grid, from a function or a closed mesh)
// Positions are "vec arrays" { x, y, z } (core.js); the arithmetic is in
// JavaScript's doubles, as the C++ CCD is. Same results as the C++ code up to
// the rounding of the Float32Array positions.

// ---------------------------------------------------------------- small vectors [x, y, z]
import { profileMethods } from './profile.js';

const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const scale = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const length = (a) => Math.sqrt(dot(a, a));
const lerp = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
const clamp01 = (v) => (v < 0 ? 0 : v > 1 ? 1 : v);
const at = (X, i) => [X.x[i], X.y[i], X.z[i]];
// A x = b for a 3 x 3 matrix (row-major), by its adjugate
function solve3(A, b) {
	const c0 = A[4] * A[8] - A[5] * A[7], c1 = A[5] * A[6] - A[3] * A[8], c2 = A[3] * A[7] - A[4] * A[6];
	const det = A[0] * c0 + A[1] * c1 + A[2] * c2;
	if (Math.abs(det) < 1e-300) return [0, 0, 0];
	const inv = [c0, A[2] * A[7] - A[1] * A[8], A[1] * A[5] - A[2] * A[4],
		c1, A[0] * A[8] - A[2] * A[6], A[2] * A[3] - A[0] * A[5],
		c2, A[1] * A[6] - A[0] * A[7], A[0] * A[4] - A[1] * A[3]];
	return [0, 1, 2].map((r) => (inv[3 * r] * b[0] + inv[3 * r + 1] * b[1] + inv[3 * r + 2] * b[2]) / det);
}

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

// an obstacle's contact applied, its push along the normal added to push (or null)
function keepOut(c, X, invMass, push) {
	if (!push || c.count !== 1) { applyContactPosition(c, X, invMass); return; }
	const i = c.i[0], x = X.x[i], y = X.y[i], z = X.z[i];
	applyContactPosition(c, X, invMass);
	push[i] += (X.x[i] - x) * c.n[0] + (X.y[i] - y) * c.n[1] + (X.z[i] - z) * c.n[2];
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

// The velocity response of a contact (opencloth::ApplyContactVelocity), on
// V ({ x, y, z } arrays): an obstacle's particle slides along it relative to
// its surface's velocity, its tangential part reduced by the friction, or
// stops ('stop', the 0.1 demos'); a pair of the cloth has its approach ended,
// shared in proportion to w / m, its sliding reduced by Coulomb friction
function respond(c, v, invMass) {
	if (c.count === 1) {
		const u = c.velocity || [0, 0, 0];
		if (c.stop) { v[0] = [...u]; return; }
		const r = sub(v[0], u), vn = dot(r, c.n), t = sub(r, scale(c.n, vn)), keep = 1 - c.friction;
		v[0] = add(add(scale(t, keep), scale(c.n, vn < 0 ? 0 : vn)), u);
		return;
	}
	let rel = [0, 0, 0], denom = 0;
	for (let k = 0; k < c.count; k++) { rel = add(rel, scale(v[k], c.w[k])); denom += c.w[k] * c.w[k] * invMass[c.i[k]]; }
	const vn = dot(c.n, rel);
	if (vn >= 0 || denom <= 1e-12) return;
	let change = scale(c.n, -vn);
	const slide = sub(rel, scale(c.n, vn)), len = length(slide);
	if (len > 0) change = sub(change, scale(slide, c.friction * -vn >= len ? 1 : (c.friction * -vn) / len));
	for (let k = 0; k < c.count; k++) v[k] = add(v[k], scale(change, (c.w[k] * invMass[c.i[k]]) / denom));
}
export function applyContactVelocity(c, V, invMass) {
	const v = [];
	for (let k = 0; k < c.count; k++) v.push(at(V, c.i[k]));
	respond(c, v, invMass);
	for (let k = 0; k < c.count; k++) { const i = c.i[k]; V.x[i] = v[k][0]; V.y[i] = v[k][1]; V.z[i] = v[k][2]; }
}
// the same for Verlet, whose velocity over a step of h is (X - XL) / h: XL moves
export function applyContactVerlet(c, X, XL, invMass, h) {
	if (c.count === 1) {
		// in displacements per step, as the Verlet methods always had it
		const i = c.i[0], p = at(X, i), u = scale(c.velocity || [0, 0, 0], h);
		let d;
		if (c.stop) d = u;
		else {
			const r = sub(sub(p, at(XL, i)), u), vn = dot(r, c.n), t = sub(r, scale(c.n, vn));
			d = add(add(scale(t, 1 - c.friction), scale(c.n, vn < 0 ? 0 : vn)), u);
		}
		XL.x[i] = p[0] - d[0]; XL.y[i] = p[1] - d[1]; XL.z[i] = p[2] - d[2];
		return;
	}
	const v = [];
	for (let k = 0; k < c.count; k++) v.push(scale(sub(at(X, c.i[k]), at(XL, c.i[k])), 1 / h));
	respond(c, v, invMass);
	for (let k = 0; k < c.count; k++) {
		const i = c.i[k];
		XL.x[i] = X.x[i] - h * v[k][0]; XL.y[i] = X.y[i] - h * v[k][1]; XL.z[i] = X.z[i] - h * v[k][2];
	}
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

// the closest point of triangle (a, b, c) to p, as barycentrics into BC (scalars, no allocation)
const BC = new Float64Array(3);
function closestBarycentric(px, py, pz, ax, ay, az, bx, by, bz, cx, cy, cz) {
	const abx = bx - ax, aby = by - ay, abz = bz - az, acx = cx - ax, acy = cy - ay, acz = cz - az;
	const apx = px - ax, apy = py - ay, apz = pz - az;
	const d1 = abx * apx + aby * apy + abz * apz, d2 = acx * apx + acy * apy + acz * apz;
	if (d1 <= 0 && d2 <= 0) { BC[0] = 1; BC[1] = 0; BC[2] = 0; return; }
	const bpx = px - bx, bpy = py - by, bpz = pz - bz;
	const d3 = abx * bpx + aby * bpy + abz * bpz, d4 = acx * bpx + acy * bpy + acz * bpz;
	if (d3 >= 0 && d4 <= d3) { BC[0] = 0; BC[1] = 1; BC[2] = 0; return; }
	const vc = d1 * d4 - d3 * d2;
	if (vc <= 0 && d1 >= 0 && d3 <= 0) { const v = d1 / (d1 - d3); BC[0] = 1 - v; BC[1] = v; BC[2] = 0; return; }
	const cpx = px - cx, cpy = py - cy, cpz = pz - cz;
	const d5 = abx * cpx + aby * cpy + abz * cpz, d6 = acx * cpx + acy * cpy + acz * cpz;
	if (d6 >= 0 && d5 <= d6) { BC[0] = 0; BC[1] = 0; BC[2] = 1; return; }
	const vb = d5 * d2 - d1 * d6;
	if (vb <= 0 && d2 >= 0 && d6 <= 0) { const w = d2 / (d2 - d6); BC[0] = 1 - w; BC[1] = 0; BC[2] = w; return; }
	const va = d3 * d6 - d5 * d4;
	if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) { const w = (d4 - d3) / (d4 - d3 + (d5 - d6)); BC[0] = 0; BC[1] = 1 - w; BC[2] = w; return; }
	const denom = 1 / (va + vb + vc), v = vb * denom, w = vc * denom;
	BC[0] = 1 - v - w; BC[1] = v; BC[2] = w;
}

// vertex p closer than the thickness to triangle (a, b, c) at positions X: a
// contact (else null), its normal turned to the side of 'start' if given
export function vertexTriangleProximity(p, a, b, c, X, thickness, start = null) {
	const x = X.x, y = X.y, z = X.z;
	closestBarycentric(x[p], y[p], z[p], x[a], y[a], z[a], x[b], y[b], z[b], x[c], y[c], z[c]);
	const u = BC[0], v = BC[1], w = BC[2];
	const dx = x[p] - (u * x[a] + v * x[b] + w * x[c]), dy = y[p] - (u * y[a] + v * y[b] + w * y[c]), dz = z[p] - (u * z[a] + v * z[b] + w * z[c]);
	if (!(dx * dx + dy * dy + dz * dz < thickness * thickness)) return null;
	const xa = at(X, a), xb = at(X, b), xc = at(X, c), d = [dx, dy, dz];
	const out = vertexTriangleContact(p, a, b, c, [u, v, w]);
	orient(out, d, cross(sub(xb, xa), sub(xc, xa)), 1e-3 * thickness, start);
	out.distance = dot(out.n, d);
	return out;
}

// edges (p1, p2) and (q1, q2) closer than the thickness: a contact (else null)
export function edgeEdgeProximity(p1, p2, q1, q2, X, thickness, start = null) {
	const x = X.x, y = X.y, z = X.z;
	// closestOnSegments, in scalars
	const d1x = x[p2] - x[p1], d1y = y[p2] - y[p1], d1z = z[p2] - z[p1], d2x = x[q2] - x[q1], d2y = y[q2] - y[q1], d2z = z[q2] - z[q1];
	const rx = x[p1] - x[q1], ry = y[p1] - y[q1], rz = z[p1] - z[q1];
	const A = d1x * d1x + d1y * d1y + d1z * d1z, E = d2x * d2x + d2y * d2y + d2z * d2z, F = d2x * rx + d2y * ry + d2z * rz, tiny = 1e-20;
	let s, t;
	if (A <= tiny && E <= tiny) { s = 0; t = 0; }
	else if (A <= tiny) { s = 0; t = clamp01(F / E); }
	else {
		const C = d1x * rx + d1y * ry + d1z * rz;
		if (E <= tiny) { t = 0; s = clamp01(-C / A); }
		else {
			const Bd = d1x * d2x + d1y * d2y + d1z * d2z, denom = A * E - Bd * Bd;
			s = denom > tiny ? clamp01((Bd * F - C * E) / denom) : 0;
			t = (Bd * s + F) / E;
			if (t < 0) { t = 0; s = clamp01(-C / A); } else if (t > 1) { t = 1; s = clamp01((Bd - C) / A); }
		}
	}
	const ex = x[q1] + t * d2x - (x[p1] + s * d1x), ey = y[q1] + t * d2y - (y[p1] + s * d1y), ez = z[q1] + t * d2z - (z[p1] + s * d1z);
	if (!(ex * ex + ey * ey + ez * ez < thickness * thickness)) return null;
	const out = edgeEdgeContact(p1, p2, q1, q2, s, t), d = [ex, ey, ez];
	orient(out, d, [d1y * d2z - d1z * d2y, d1z * d2x - d1x * d2z, d1x * d2y - d1y * d2x], 1e-3 * thickness, start);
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

// ---------------------------------------------------------------- Offset Geometric Contact
// opencloth/ogc.h (#96; Chen, Hsu, Liu, Macklin, Yang and Yuksel, SIGGRAPH
// 2025): a vertex in contact only with the piece of a triangle (a corner, an
// edge, the inside) whose block holds it (Eqs. 8 to 10), a piece the
// triangles round it share taken from its owner (its lowest numbered
// triangle) only; two edges only when both closest points are inside them.
// ogcTopology(mesh): each particle's neighbours, each edge's far vertices,
// the owners
export function ogcTopology(mesh) {
	const n = mesh.numParticles, around = Array.from({ length: n }, () => new Set()), edgeOf = new Map();
	for (let e = 0; e < mesh.numEdges; e++) {
		const a = mesh.edges[2 * e], b = mesh.edges[2 * e + 1];
		edgeOf.set(Math.min(a, b) * 4194304 + Math.max(a, b), e);
		around[a].add(b); around[b].add(a);
	}
	const first = new Int32Array(n + 1), neighbours = [];
	for (let i = 0; i < n; i++) { first[i] = neighbours.length; neighbours.push(...[...around[i]].sort((u, v) => u - v)); }
	first[n] = neighbours.length;
	const far0 = new Int32Array(mesh.numEdges).fill(-1), far1 = new Int32Array(mesh.numEdges).fill(-1);
	const vertexOwner = new Int32Array(n).fill(-1), edgeOwner = new Int32Array(mesh.numEdges).fill(-1);
	const edge = (a, b) => { const e = edgeOf.get(Math.min(a, b) * 4194304 + Math.max(a, b)); return e === undefined ? -1 : e; };
	const T = mesh.triangles, triangleOf = new Map();
	for (let t = 0; t < mesh.numTriangles; t++) triangleOf.set([T[3 * t], T[3 * t + 1], T[3 * t + 2]].sort((a, b) => a - b).join(','), t);
	const triangle = (a, b, c) => { const t = triangleOf.get([a, b, c].sort((u, v) => u - v).join(',')); return t === undefined ? -1 : t; };
	for (let t = 0; t < mesh.numTriangles; t++) {
		const v = [T[3 * t], T[3 * t + 1], T[3 * t + 2]];
		for (let k = 0; k < 3; k++) {
			if (vertexOwner[v[k]] < 0) vertexOwner[v[k]] = t;
			const e = edge(v[k], v[(k + 1) % 3]);
			if (e < 0) continue;
			if (edgeOwner[e] < 0) edgeOwner[e] = t;
			const far = v[(k + 2) % 3];
			if (far0[e] < 0) far0[e] = far; else if (far1[e] < 0 && far !== far0[e]) far1[e] = far;
		}
	}
	return { first, neighbours: Int32Array.from(neighbours), far0, far1, vertexOwner, edgeOwner, edge, triangle };
}
// in vertex u's block (Eq. 8), in edge e's (Eq. 9; its foot given)
export function inVertexBlock(topo, u, X, point) {
	const xu = at(X, u), d = sub(point, xu);
	for (let k = topo.first[u]; k < topo.first[u + 1]; k++) if (dot(d, sub(xu, at(X, topo.neighbours[k]))) < 0) return false;
	return true;
}
export function inEdgeBlock(topo, e, X, point, foot) {
	const d = sub(point, foot);
	for (const far of [topo.far0[e], topo.far1[e]]) if (far >= 0 && dot(d, sub(foot, at(X, far))) < 0) return false;
	return true;
}
// vertex p and triangle t (a, b, c): vertexTriangleProximity's contact if p
// is in the block of the piece of t closest to it and t owns that piece, else null
export function ogcVertexTriangle(topo, p, t, a, b, c, X, reach, start = null) {
	const out = vertexTriangleProximity(p, a, b, c, X, reach, start);
	if (!out) return null;
	const piece = [];
	for (let k = 1; k < 4; k++) if (out.w[k] !== 0) piece.push(out.i[k]);
	const xp = at(X, p);
	if (piece.length === 1) return topo.vertexOwner[piece[0]] === t && inVertexBlock(topo, piece[0], X, xp) ? out : null;
	if (piece.length === 2) {
		const e = topo.edge(piece[0], piece[1]);
		if (e < 0 || topo.edgeOwner[e] !== t) return null;
		let foot = [0, 0, 0];
		for (let k = 1; k < 4; k++) foot = sub(foot, scale(at(X, out.i[k]), out.w[k]));
		return inEdgeBlock(topo, e, X, xp, foot) ? out : null;
	}
	return out;
}
// two edges: edgeEdgeProximity's contact if both closest points are inside
// them; with slack > 0 (m; #91, the in-solver contacts' search) also if the
// lines' closest points are within slack of both edges, or nearly parallel
// (opencloth::OgcEdgeEdge)
export function ogcEdgeEdge(p1, p2, q1, q2, X, reach, start = null, slack = 0) {
	const out = edgeEdgeProximity(p1, p2, q1, q2, X, reach, start);
	if (!out) return null;
	if (out.w[0] !== 0 && out.w[1] !== 0 && out.w[2] !== 0 && out.w[3] !== 0) return out;
	if (!(slack > 0)) return null;
	const a = at(X, p1), q = at(X, q1), d1 = sub(at(X, p2), a), d2 = sub(at(X, q2), q), r0 = sub(a, q);
	const a11 = dot(d1, d1), a22 = dot(d2, d2), a12 = dot(d1, d2), den = a11 * a22 - a12 * a12;
	if (den <= 1e-6 * a11 * a22) return out;		// nearly parallel
	const s = (a12 * dot(d2, r0) - a22 * dot(d1, r0)) / den, t = (a11 * dot(d2, r0) - a12 * dot(d1, r0)) / den;
	const m1 = slack / Math.sqrt(a11), m2 = slack / Math.sqrt(a22);
	return s >= -m1 && s <= 1 + m1 && t >= -m2 && t <= 1 + m2 ? out : null;
}
// the in-solver contacts' edge slack, times the thickness (opencloth::kOgcEdgeSlack, #91)
export const OGC_EDGE_SLACK = 0.05;
// the displacement bounds' standoff, times the thickness (#96; opencloth::kOgcStandoff):
// b = gamma max(d - standoff, 0), so two pieces never come nearer than it (on the GPU
// touching layers otherwise close in below what single precision tells apart)
export const OGC_STANDOFF = 1e-3;
// the explicit methods' cap on a contact's stiffness and friction (#96; opencloth::kOgcExplicitCap)
export const OGC_EXPLICIT_CAP = 0.5;
// their contacts' damping, of the capped spring's critical damping (#96; opencloth::kOgcExplicitDamping)
export const OGC_EXPLICIT_DAMPING = 0.5;
// a gathered contact where it is now, on the same piece (opencloth::OgcEvaluate)
export function ogcEvaluate(g, X, start = null) {
	if (g.w[0] !== 1) return edgeEdgeProximity(g.i[0], g.i[1], g.i[2], g.i[3], X, 1e30, start);
	const piece = [];
	for (let k = 1; k < 4; k++) if (g.w[k] !== 0) piece.push(g.i[k]);
	if (piece.length === 3) return vertexTriangleProximity(g.i[0], piece[0], piece[1], piece[2], X, 1e30, start);
	const p = g.i[0], xp = at(X, p);
	let s = 0, q = at(X, piece[0]);
	if (piece.length === 2) {
		const a = at(X, piece[0]), ab = sub(at(X, piece[1]), a), len2 = dot(ab, ab);
		s = len2 > 1e-20 ? Math.min(1, Math.max(0, dot(sub(xp, a), ab) / len2)) : 0;
		q = add(a, scale(ab, s));
	}
	const out = makeContact();
	out.count = 4;
	out.i = g.i.slice();
	out.w = [1, 0, 0, 0];
	for (let k = 1; k < 4; k++) out.w[k] = g.w[k] === 0 ? 0 : g.i[k] === piece[0] ? -(piece.length === 2 ? 1 - s : 1) : -s;
	const d = sub(xp, q), len = length(d);
	let n = len > 1e-12 ? scale(d, 1 / len) : g.n.slice();
	if (start && len <= 1e-12) {
		let s0 = 0;
		for (let k = 0; k < 4; k++) s0 += out.w[k] * dot(n, at(start, out.i[k]));
		if (s0 < 0) n = scale(n, -1);
	}
	out.n = n;
	out.distance = dot(n, d);
	return out;
}

// OGC's contact energy (opencloth::OgcContactEnergy, #96): g'(d), g''(d) of
// Eqs. 18 to 20 (tau = r/2; d at least r / 1000)
export function ogcDerivatives(d, k, r) {
	const tau = 0.5 * r;
	d = Math.max(d, 0.001 * r);
	if (d >= tau) return [-k * (r - d), k];
	const kp = tau * k * (r - tau);
	return [-kp / d, kp / (d * d)];
}
// the pairs (contacts of the proximity tests, gather()'s), each particle's;
// add(v, X, S, f, H): particle v's contacts' forces and Hessian blocks
// (H row-major, 9) at X, the side and the friction's sliding from S; how many.
// correct(v, X, S, invMass): OGC's contacts as hard constraints (XPBD's,
// OgcContactEnergy::Correct): particle v's correction [x, y, z, count], the
// mean of its contacts'; project(X, S, invMass): every particle's (Jacobi).
// projections(X, S): OGC's contacts as projective terms (PD's,
// OgcContactEnergy::Projections): [{ i, w, m (9, row-major), target }];
// addProjection(v, X, S, Y, invMass): particle v's row of them
// ({ a (9), b, off, count }, AddProjection's)
export class OgcContactEnergy {
	constructor() { Object.assign(this, { stiffness: 1e4, radius: 0.01, friction: 0, frictionEpsilon: 1e-4, pairs: [], first: null, list: null }); }
	build(mesh, topology, pairs) {
		this.topology = topology;
		this.pairs = pairs.map((c) => ({ i: c.i.slice(), triangle: c.w[0] === 1 ? topology.triangle(c.i[1], c.i[2], c.i[3]) : -1 }));
		const n = mesh.numParticles, first = new Int32Array(n + 1);
		for (const q of this.pairs) for (const i of q.i) first[i + 1]++;
		for (let i = 0; i < n; i++) first[i + 1] += first[i];
		const list = new Int32Array(first[n]), fill = first.slice(0, n);
		this.pairs.forEach((q, k) => { for (const i of q.i) list[fill[i]++] = k; });
		Object.assign(this, { first, list });
	}
	get size() { return this.pairs.length; }
	// the contacts OGC has at X within r (S: where the substep began), for
	// drawing (OgcContactEnergy::Contacts): [{ c, kind }], kind 0 a triangle's
	// inside, 1 its edge, 2 its corner (the piece the vertex meets), 3 two edges
	contacts(X, S) {
		const out = [];
		for (const q of this.pairs) {
			const e = this.evaluatePair(q, X, S);
			if (!e) continue;
			const c = e[0];
			let kind = 3;
			if (q.triangle >= 0) {
				const on = (c.w[1] !== 0) + (c.w[2] !== 0) + (c.w[3] !== 0);
				kind = on === 3 ? 0 : on === 2 ? 1 : 2;
			}
			out.push({ c, kind });
		}
		return out;
	}
	// pair q at X: [contact, v's weight, normal, distance] if OGC has it within
	// r (turned to the side it started on), else null
	evaluate(q, v, X, S) {
		const e = this.evaluatePair(q, X, S);
		if (!e) return null;
		const [c, n, d] = e;
		let w = 0;
		for (let m = 0; m < 4; m++) if (c.i[m] === v) w = c.w[m];
		return w === 0 ? null : [c, w, n, d];
	}
	// the same for the pair: [contact, normal, distance] or null
	evaluatePair(q, X, S) {
		const c = q.triangle >= 0 ? ogcVertexTriangle(this.topology, q.i[0], q.triangle, q.i[1], q.i[2], q.i[3], X, this.radius, S)
			: ogcEdgeEdge(q.i[0], q.i[1], q.i[2], q.i[3], X, this.radius, S);
		if (!c) return null;
		let n = c.n, d = c.distance, s0 = 0;
		for (let m = 0; m < 4; m++) s0 += c.w[m] * dot(n, at(S, c.i[m]));
		if (s0 < 0) { n = scale(n, -1); d = -d; }		// crossed since the start: to the side it started on
		return [c, n, d];
	}
	// a contact's projective term: [M (9, row-major), p]
	projectionOf(c, n, d, X, S) {
		let from = [0, 0, 0];
		for (let k = 0; k < 4; k++) from = add(from, scale(at(S, c.i[k]), c.w[k]));
		const target = add(scale(n, this.radius), sub(from, scale(n, dot(from, n))));
		let kf = 0;
		if (this.friction > 0) {		// the lagged friction's stiffness, on the pair's sliding since the start
			const lambda = this.stiffness * (this.radius - d), u = OgcContactEnergy.sliding(c, n, X, S), ul = length(u), eps = this.frictionEpsilon;
			kf = this.friction * lambda * (ul >= eps ? 1 / ul : 2 / eps - ul / (eps * eps));
		}
		const m = new Float64Array(9);
		for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) m[3 * a + b] = this.stiffness * n[a] * n[b] + kf * ((a === b ? 1 : 0) - n[a] * n[b]);
		return [m, target];
	}
	projections(X, S) {
		const out = [];
		if (!this.first) return out;
		for (const q of this.pairs) {
			const e = this.evaluatePair(q, X, S);
			if (!e) continue;
			const [c, n, d] = e, [m, target] = this.projectionOf(c, n, d, X, S);
			out.push({ i: c.i.slice(), w: c.w.slice(), m, target });
		}
		return out;
	}
	// OGC's contacts at X as terms of an implicit step for the velocities V
	// (opencloth::OgcContactEnergy::ImplicitTerms): [{ i, w, force, m (9) }]
	implicitOf(c, n, d, V, h) {
		const [g1, g2] = ogcDerivatives(d, this.stiffness, this.radius);
		let kf = 0;
		if (this.friction > 0 && g1 < 0) {		// the lagged friction, on the sliding the velocities predict
			let rel = [0, 0, 0];
			for (let k = 0; k < 4; k++) rel = add(rel, scale(at(V, c.i[k]), c.w[k]));
			const u = scale(sub(rel, scale(n, dot(rel, n))), h), ul = length(u), eps = this.frictionEpsilon;
			kf = this.friction * (-g1) * (ul >= eps ? 1 / ul : 2 / eps - ul / (eps * eps));
		}
		const m = new Float64Array(9);
		for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) m[3 * a + b] = g2 * n[a] * n[b] + kf * ((a === b ? 1 : 0) - n[a] * n[b]);
		return [scale(n, -g1), m];
	}
	implicitTerms(X, V, h) {
		const out = [];
		if (!this.first) return out;
		for (const q of this.pairs) {
			const e = this.evaluatePair(q, X, X);
			if (!e) continue;
			const [c, n, d] = e, [force, m] = this.implicitOf(c, n, d, V, h);
			out.push({ i: c.i.slice(), w: c.w.slice(), force, m });
		}
		return out;
	}
	// particle p's part of them, as a fragment takes it (AddImplicit): with W
	// null its push, else A's contact part times W (before h^2); [x, y, z, count]
	addImplicit(p, X, V, h, W = null) {
		const out = [0, 0, 0, 0];
		if (!this.first || p + 1 >= this.first.length) return out;
		for (let k = this.first[p]; k < this.first[p + 1]; k++) {
			const e = this.evaluate(this.pairs[this.list[k]], p, X, X);
			if (!e) continue;
			const [c, share, n, d] = e, [force, m] = this.implicitOf(c, n, d, V, h);
			let v = force;
			if (W) {
				let z = [0, 0, 0];
				for (let l = 0; l < 4; l++) z = add(z, scale(at(W, c.i[l]), c.w[l]));
				v = [m[0] * z[0] + m[1] * z[1] + m[2] * z[2], m[3] * z[0] + m[4] * z[1] + m[5] * z[2], m[6] * z[0] + m[7] * z[1] + m[8] * z[2]];
			}
			for (let a = 0; a < 3; a++) out[a] += share * v[a];
			out[3]++;
		}
		return out;
	}
	// particle p's own block of them (IMEX's, AddLocalImplicit; V the
	// velocities before the step): { f, d (9, row-major), off, count }
	addLocalImplicit(p, X, V, h) {
		const out = { f: [0, 0, 0], d: new Float64Array(9), off: [0, 0, 0], count: 0 };
		if (!this.first || p + 1 >= this.first.length) return out;
		for (let k = this.first[p]; k < this.first[p + 1]; k++) {
			const e = this.evaluate(this.pairs[this.list[k]], p, X, X);
			if (!e) continue;
			const [c, share, n, d] = e, [force, m] = this.implicitOf(c, n, d, V, h);
			out.f = add(out.f, scale(force, share));
			for (let j = 0; j < 9; j++) out.d[j] += share * share * m[j];
			let z = [0, 0, 0];
			for (let l = 0; l < 4; l++) if (c.i[l] !== p) z = add(z, scale(at(V, c.i[l]), c.w[l]));
			out.off = add(out.off, scale([m[0] * z[0] + m[1] * z[1] + m[2] * z[2], m[3] * z[0] + m[4] * z[1] + m[5] * z[2], m[6] * z[0] + m[7] * z[1] + m[8] * z[2]], share));
			out.count++;
		}
		return out;
	}
	// particle p's contact forces at X for an explicit step of h (#96;
	// opencloth::OgcContactEnergy::AddExplicit): w lambda n, lambda = -g'(d) at most
	// OGC_EXPLICIT_CAP m / (h^2 w^2) (r - d), damped (OGC_EXPLICIT_DAMPING), and the
	// lagged friction, at most what stops p's part of the sliding; { f, count }
	addExplicit(p, X, V, h, mass) {
		const out = { f: [0, 0, 0], count: 0 };
		if (!this.first || p + 1 >= this.first.length) return out;
		const cap = OGC_EXPLICIT_CAP * mass / (h * h);
		for (let k = this.first[p]; k < this.first[p + 1]; k++) {
			const e = this.evaluate(this.pairs[this.list[k]], p, X, X);
			if (!e) continue;
			const [c, share, n, d] = e, [g1] = ogcDerivatives(d, this.stiffness, this.radius), s2 = share * share;
			const lambda = Math.min(-g1, cap / s2 * (this.radius - d));		// a force the step can take
			let rel = [0, 0, 0];
			for (let l = 0; l < 4; l++) rel = add(rel, scale(at(V, c.i[l]), c.w[l]));
			const vn = dot(rel, n), damping = OGC_EXPLICIT_DAMPING * 2 * Math.sqrt(OGC_EXPLICIT_CAP) * mass / (h * s2);
			out.f = add(out.f, scale(n, share * Math.max(lambda - damping * vn, 0)));		// damped, never pulling
			if (this.friction > 0 && lambda > 0) {		// the lagged friction, at most what stops p's part of the sliding
				const t = sub(rel, scale(n, vn)), tl = length(t), ul = h * tl, eps = this.frictionEpsilon;
				const f1 = ul >= eps ? 1 : (2 - ul / eps) * ul / eps;
				const force = Math.min(this.friction * lambda * f1, cap * h / s2 * tl);
				if (tl > 0) out.f = sub(out.f, scale(t, share * force / tl));
			}
			out.count++;
		}
		return out;
	}
	addProjection(v, X, S, Y, invMass) {
		const out = { a: new Float64Array(9), b: [0, 0, 0], off: [0, 0, 0], count: 0 };
		if (!this.first || v + 1 >= this.first.length) return out;
		const mv = (m, x) => [m[0] * x[0] + m[1] * x[1] + m[2] * x[2], m[3] * x[0] + m[4] * x[1] + m[5] * x[2], m[6] * x[0] + m[7] * x[1] + m[8] * x[2]];
		for (let k = this.first[v]; k < this.first[v + 1]; k++) {
			const e = this.evaluate(this.pairs[this.list[k]], v, X, S);
			if (!e) continue;
			const [c, w, n, d] = e, [m, target] = this.projectionOf(c, n, d, X, S);
			let zy = [0, 0, 0];
			for (let l = 0; l < 4; l++) zy = add(zy, scale(at(Y, c.i[l]), c.w[l]));
			for (let j = 0; j < 9; j++) out.a[j] += w * w * m[j];
			out.b = add(out.b, scale(mv(m, sub(target, zy)), w));
			for (let l = 0; l < 4; l++)
				if (c.i[l] !== v && invMass[c.i[l]] > 0) out.off = add(out.off, scale(mv(m, sub(at(X, c.i[l]), at(Y, c.i[l]))), w * c.w[l]));
			out.count++;
		}
		return out;
	}
	// the pair's sliding since the start, its normal part left out
	static sliding(c, n, X, S) {
		let rel = [0, 0, 0];
		for (let m = 0; m < 4; m++) rel = add(rel, scale(sub(at(X, c.i[m]), at(S, c.i[m])), c.w[m]));
		return sub(rel, scale(n, dot(rel, n)));
	}
	add(v, X, S, f, H) {
		let count = 0;
		if (!this.first || v + 1 >= this.first.length) return 0;
		for (let k = this.first[v]; k < this.first[v + 1]; k++) {
			const e = this.evaluate(this.pairs[this.list[k]], v, X, S);
			if (!e) continue;
			const [c, w, n, d] = e;
			const [g1, g2] = ogcDerivatives(d, this.stiffness, this.radius);
			for (let a = 0; a < 3; a++) {
				f[a] -= g1 * w * n[a];
				for (let b = 0; b < 3; b++) H[3 * a + b] += g2 * w * w * n[a] * n[b];
			}
			if (this.friction > 0 && g1 < 0) {		// the friction, on the pair's sliding since the start
				const u = OgcContactEnergy.sliding(c, n, X, S), ul = length(u), eps = this.frictionEpsilon;
				const kf = this.friction * (-g1) * (ul >= eps ? 1 / ul : 2 / eps - ul / (eps * eps));
				for (let a = 0; a < 3; a++) {
					f[a] -= kf * w * u[a];
					for (let b = 0; b < 3; b++) H[3 * a + b] += kf * w * w * ((a === b ? 1 : 0) - n[a] * n[b]);
				}
			}
			count++;
		}
		return count;
	}
	correct(v, X, S, invMass) {
		const out = [0, 0, 0, 0];
		if (!this.first || v + 1 >= this.first.length || !(invMass[v] > 0)) return out;
		let sum = [0, 0, 0], count = 0;
		for (let k = this.first[v]; k < this.first[v + 1]; k++) {
			const e = this.evaluate(this.pairs[this.list[k]], v, X, S);
			if (!e) continue;
			const [c, w, n, d] = e;
			const violation = d - this.radius;		// C
			if (violation >= 0) continue;
			let s = 0;
			for (let m = 0; m < 4; m++) s += c.w[m] * c.w[m] * invMass[c.i[m]];
			if (s <= 1e-12) continue;
			const dlambda = -violation / s;
			let dx = scale(n, invMass[v] * w * dlambda);
			if (this.friction > 0) {		// the pair's sliding since the start, taken back up to mu dlambda
				const u = OgcContactEnergy.sliding(c, n, X, S), ul = length(u);
				if (ul > 1e-12) dx = sub(dx, scale(u, invMass[v] * w * Math.min(ul / s, this.friction * dlambda) / ul));
			}
			sum = add(sum, dx);
			count++;
		}
		if (count > 0) { out[0] = sum[0] / count; out[1] = sum[1] / count; out[2] = sum[2] / count; }
		out[3] = count;
		return out;
	}
	project(X, S, invMass) {
		const n = this.first ? this.first.length - 1 : 0, dx = new Float64Array(3 * n);
		for (let v = 0; v < n; v++) {
			if (this.first[v] === this.first[v + 1]) continue;
			const c = this.correct(v, X, S, invMass);
			dx[3 * v] = c[0]; dx[3 * v + 1] = c[1]; dx[3 * v + 2] = c[2];
		}
		return dx;
	}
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
	// the inner nodes' surface area over the leaves': how loose the tree is
	// (a refitted tree whose primitives moved far from where it was built grows)
	looseness() {
		const B = this.box;
		let inner = 0, leaves = 0;
		for (let k = 0; k < this.count; k++) {
			const o = 6 * k, x = B[o + 3] - B[o], y = B[o + 4] - B[o + 1], z = B[o + 5] - B[o + 2], a = 2 * (x * y + y * z + z * x);
			if (this.primitive[k] >= 0) leaves += a; else inner += a;
		}
		return leaves > 0 ? inner / leaves : 0;
	}
	// f(primitive) for every primitive whose box overlaps box q of Q (a node
	// goes on the stack only if its box overlaps, and the last one a node
	// would push is taken next without pushing it: the order of testing
	// every node as it comes off the stack, with less work)
	query(Q, q, f) {
		if (!this.count || !overlaps(this.box, 0, Q, q)) return;
		const s = this.stack, B = this.box, P = this.primitive, L = this.left, R = this.right;
		let top = 0, k = 0;
		for (;;) {
			if (P[k] >= 0) f(P[k]);
			else {
				const l = L[k], r = R[k], left = overlaps(B, 6 * l, Q, q), right = overlaps(B, 6 * r, Q, q);
				if (left && right) s[top++] = l;
				if (left || right) { k = right ? r : l; continue; }
			}
			if (top === 0) break;
			k = s[--top];
		}
	}
	// f(a, b) once for every two primitives whose boxes overlap: the tree
	// against itself (two different nodes go on the stack only if their boxes
	// overlap, and the last pair a step would push is taken next without
	// pushing it: the same pairs in the same order as testing every pair as
	// it comes off the stack, with less work)
	selfPairs(f) {
		if (!this.count) return;
		const B = this.box, P = this.primitive, L = this.left, R = this.right, S = this.size;
		let stack = this.pairStack || (this.pairStack = new Int32Array(1024)), top = 0;
		const push = (a, b) => {
			if (top + 2 > stack.length) { const bigger = new Int32Array(2 * stack.length); bigger.set(stack); stack = this.pairStack = bigger; }
			stack[top++] = a; stack[top++] = b;
		};
		let a = 0, b = 0;
		for (;;) {
			let next = false;		// (a, b) is the next pair to look at
			if (a === b) {		// a node against itself
				if (P[a] < 0) {
					const l = L[a], r = R[a];
					push(l, l);
					if (overlaps(B, 6 * l, B, 6 * r)) { push(r, r); a = l; b = r; } else { a = r; b = r; }
					next = true;
				}
			} else if (P[a] >= 0 && P[b] >= 0) f(P[a], P[b]);		// (their boxes overlap)
			else {
				// the two pairs it splits into, those whose boxes overlap: the first pushed, the second (or the only one) next
				let a1 = a, b1 = b, a2 = a, b2 = b;
				if (P[b] >= 0 || (P[a] < 0 && S[a] >= S[b])) { a1 = L[a]; a2 = R[a]; } else { b1 = L[b]; b2 = R[b]; }
				const first = overlaps(B, 6 * a1, B, 6 * b1), second = overlaps(B, 6 * a2, B, 6 * b2);
				if (first && second) push(a1, b1);
				if (second) { a = a2; b = b2; next = true; } else if (first) { a = a1; b = b1; next = true; }
			}
			if (next) continue;
			if (top === 0) break;
			b = stack[--top]; a = stack[--top];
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

// find() in parts: update(mesh, pb) takes the boxes (the BVH refits its
// trees, or builds them again; the hash enters them into its cells); then
// vertexTriangles(mesh, pb, vt) and edgeEdges(mesh, ee) append the pairs;
// edgePartners(mesh, e, out), after update(): the edges whose boxes overlap
// edge e's and that share no particle with it (in no particular order)
function findAll(bp, mesh, pb, out) {
	out.vt.length = 0; out.ee.length = 0;
	bp.update(mesh, pb);
	bp.vertexTriangles(mesh, pb, out.vt);
	bp.edgeEdges(mesh, out.ee);
}

// builds its trees the first time (or after rebuild()), refits them afterwards
export class BvhBroadPhase {
	// the trees are built again when the refitted triangle tree has become
	// rebuildLooseness times looser than it was when built (as the C++ core, #64)
	constructor() { this.triangles = new Bvh(); this.edges = new Bvh(); this.built = false; this.rebuildLooseness = 1.5; this.rebuilds = -1; }
	get name() { return 'BVH'; }
	rebuild() { this.built = false; }
	find(mesh, pb, out) { findAll(this, mesh, pb, out); }
	update(mesh, pb) {
		primitiveBoxes(this, mesh, pb);
		if (this.built) {
			this.triangles.refit(this.triangleBoxes);
			this.edges.refit(this.edgeBoxes);
			this.built = !(this.triangles.looseness() > this.rebuildLooseness * this.builtLooseness);
		}
		if (!this.built) {
			this.triangles.build(this.triangleBoxes, mesh.numTriangles);
			this.edges.build(this.edgeBoxes, mesh.numEdges);
			this.builtLooseness = this.triangles.looseness();
			this.built = true;
			this.rebuilds++;
		}
	}
	vertexTriangles(mesh, pb, vt) {
		for (let v = 0; v < mesh.numParticles; v++)
			this.triangles.query(pb, 6 * v, (t) => { if (!inTriangle(mesh, v, t)) vt.push(v, t); });
	}
	edgeEdges(mesh, ee) {
		this.edges.selfPairs((e, f) => { if (!shareParticle(mesh, e, f)) ee.push(e < f ? e : f, e < f ? f : e); });
	}
	edgePartners(mesh, e, out) {
		this.edges.query(this.edgeBoxes, 6 * e, (f) => { if (f !== e && !shareParticle(mesh, e, f)) out.push(f); });
	}
}

// cell: the grid's cell size (the 0.1 demo: twice the particle spacing)
export class HashBroadPhase {
	constructor(cell) { this.cell = cell; this.triangles = new SpatialHash(); this.edges = new SpatialHash(); }
	get name() { return 'spatial hash'; }
	find(mesh, pb, out) { findAll(this, mesh, pb, out); }
	update(mesh, pb) {
		primitiveBoxes(this, mesh, pb);
		this.triangles.build(this.triangleBoxes, mesh.numTriangles, this.cell);
		this.edges.build(this.edgeBoxes, mesh.numEdges, this.cell);
		this.key = 0;		// SpatialHash.query()'s key: new for every query since update()
	}
	vertexTriangles(mesh, pb, vt) {
		for (let v = 0; v < mesh.numParticles; v++)
			this.triangles.query(pb, 6 * v, this.triangleBoxes, this.key++, (t) => { if (!inTriangle(mesh, v, t)) vt.push(v, t); });
	}
	edgeEdges(mesh, ee) {
		for (let e = 0; e < mesh.numEdges; e++)
			this.edges.query(this.edgeBoxes, 6 * e, this.edgeBoxes, this.key++, (f) => { if (f > e && !shareParticle(mesh, e, f)) ee.push(e, f); });
	}
	edgePartners(mesh, e, out) {
		this.edges.query(this.edgeBoxes, 6 * e, this.edgeBoxes, this.key++, (f) => { if (f !== e && !shareParticle(mesh, e, f)) out.push(f); });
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

const TOUCH = (thickness) => 1e-6 + 1e-3 * thickness;

// A quick rejection, without allocating: along the triangle's normal at the
// start, the vertex (where it starts and ends) and the triangle (its corners
// at the start and the end) stay more than 'gap' apart. Every point moves on a
// straight line, so it stays inside its interval: they never come closer.
function vertexTriangleApart(p, a, b, c, X0, X1, gap) {
	const ax = X0.x[a], ay = X0.y[a], az = X0.z[a];
	const ux = X0.x[b] - ax, uy = X0.y[b] - ay, uz = X0.z[b] - az, vx = X0.x[c] - ax, vy = X0.y[c] - ay, vz = X0.z[c] - az;
	const nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx;
	const len = Math.sqrt(nx * nx + ny * ny + nz * nz);
	if (len < 1e-30) return false;
	const d = (X, i) => nx * X.x[i] + ny * X.y[i] + nz * X.z[i];
	const p0 = d(X0, p), p1 = d(X1, p);
	const plo = Math.min(p0, p1), phi = Math.max(p0, p1);
	const t0 = d(X0, a), t1 = d(X0, b), t2 = d(X0, c), t3 = d(X1, a), t4 = d(X1, b), t5 = d(X1, c);
	const tlo = Math.min(t0, t1, t2, t3, t4, t5), thi = Math.max(t0, t1, t2, t3, t4, t5);
	return tlo - phi > gap * len || plo - thi > gap * len;
}
// the same for two edges: along the cross product of their directions at the start
function edgeEdgeApart(e1, e2, f1, f2, X0, X1, gap) {
	const ux = X0.x[e2] - X0.x[e1], uy = X0.y[e2] - X0.y[e1], uz = X0.z[e2] - X0.z[e1];
	const vx = X0.x[f2] - X0.x[f1], vy = X0.y[f2] - X0.y[f1], vz = X0.z[f2] - X0.z[f1];
	const nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx;
	const len = Math.sqrt(nx * nx + ny * ny + nz * nz);
	if (len < 1e-30) return false;
	const d = (X, i) => nx * X.x[i] + ny * X.y[i] + nz * X.z[i];
	const a0 = d(X0, e1), a1 = d(X0, e2), a2 = d(X1, e1), a3 = d(X1, e2);
	const b0 = d(X0, f1), b1 = d(X0, f2), b2 = d(X1, f1), b3 = d(X1, f2);
	const alo = Math.min(a0, a1, a2, a3), ahi = Math.max(a0, a1, a2, a3), blo = Math.min(b0, b1, b2, b3), bhi = Math.max(b0, b1, b2, b3);
	return blo - ahi > gap * len || alo - bhi > gap * len;
}

// The coplanarity cubic of points a, b, c, d moving from X0 to X1, in
// scalars (no allocation), into K; true if it may have a root in [0, 1]
// (cubicRoots' Bernstein rejection)
const K = new Float64Array(4);
function coplanarityMayMeet(X0, X1, a, b, c, d) {
	const ax = X0.x[a], ay = X0.y[a], az = X0.z[a];
	const vax = X1.x[a] - ax, vay = X1.y[a] - ay, vaz = X1.z[a] - az;
	const Bx = X0.x[b] - ax, By = X0.y[b] - ay, Bz = X0.z[b] - az;
	const Bvx = X1.x[b] - X0.x[b] - vax, Bvy = X1.y[b] - X0.y[b] - vay, Bvz = X1.z[b] - X0.z[b] - vaz;
	const Cx = X0.x[c] - ax, Cy = X0.y[c] - ay, Cz = X0.z[c] - az;
	const Cvx = X1.x[c] - X0.x[c] - vax, Cvy = X1.y[c] - X0.y[c] - vay, Cvz = X1.z[c] - X0.z[c] - vaz;
	const Dx = X0.x[d] - ax, Dy = X0.y[d] - ay, Dz = X0.z[d] - az;
	const Dvx = X1.x[d] - X0.x[d] - vax, Dvy = X1.y[d] - X0.y[d] - vay, Dvz = X1.z[d] - X0.z[d] - vaz;
	// X0 = B x C, X1 = B x Cv + Bv x C, X2 = Bv x Cv
	const x0x = By * Cz - Bz * Cy, x0y = Bz * Cx - Bx * Cz, x0z = Bx * Cy - By * Cx;
	const x1x = By * Cvz - Bz * Cvy + Bvy * Cz - Bvz * Cy, x1y = Bz * Cvx - Bx * Cvz + Bvz * Cx - Bvx * Cz, x1z = Bx * Cvy - By * Cvx + Bvx * Cy - Bvy * Cx;
	const x2x = Bvy * Cvz - Bvz * Cvy, x2y = Bvz * Cvx - Bvx * Cvz, x2z = Bvx * Cvy - Bvy * Cvx;
	const c0 = x0x * Dx + x0y * Dy + x0z * Dz;
	const c1 = x1x * Dx + x1y * Dy + x1z * Dz + x0x * Dvx + x0y * Dvy + x0z * Dvz;
	const c2 = x2x * Dx + x2y * Dy + x2z * Dz + x1x * Dvx + x1y * Dvy + x1z * Dvz;
	const c3 = x2x * Dvx + x2y * Dvy + x2z * Dvz;
	const sc = Math.max(Math.abs(c3), Math.abs(c2), Math.abs(c1), Math.abs(c0));
	if (sc < 1e-30) return true;
	const b0 = c0, b1 = c0 + c1 / 3, b2 = c0 + (2 * c1 + c2) / 3, b3 = c0 + c1 + c2 + c3;
	return !((b0 > 0 && b1 > 0 && b2 > 0 && b3 > 0) || (b0 < 0 && b1 < 0 && b2 < 0 && b3 < 0));
}
// the signed distance of point p from the plane through a, b, c (normal (b - a) x (c - a)), or NaN if degenerate
function planeDistance(X, p, a, b, c) {
	const ax = X.x[a], ay = X.y[a], az = X.z[a];
	const ux = X.x[b] - ax, uy = X.y[b] - ay, uz = X.z[b] - az, vx = X.x[c] - ax, vy = X.y[c] - ay, vz = X.z[c] - az;
	const nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx, l = Math.sqrt(nx * nx + ny * ny + nz * nz);
	return l > 1e-20 ? (nx * (X.x[p] - ax) + ny * (X.y[p] - ay) + nz * (X.z[p] - az)) / l : NaN;
}
// edge f's side of edge e (along e x f), or NaN for nearly parallel edges
function edgeSide(X, e1, e2, f1, f2) {
	const ux = X.x[e2] - X.x[e1], uy = X.y[e2] - X.y[e1], uz = X.z[e2] - X.z[e1];
	const vx = X.x[f2] - X.x[f1], vy = X.y[f2] - X.y[f1], vz = X.z[f2] - X.z[f1];
	const mx = uy * vz - uz * vy, my = uz * vx - ux * vz, mz = ux * vy - uy * vx, k = Math.sqrt(mx * mx + my * my + mz * mz);
	const parallel = 0.05 * Math.sqrt(ux * ux + uy * uy + uz * uz) * Math.sqrt(vx * vx + vy * vy + vz * vz);
	return k > 1e-20 && k > parallel ? (mx * (X.x[f1] - X.x[e1]) + my * (X.y[f1] - X.y[e1]) + mz * (X.z[f1] - X.z[e1])) / k : NaN;
}
// the backups' first condition: changed sides while closer than the thickness
const crossedClose = (s0, s1, thickness) => s0 * s1 <= 0 && Math.abs(s0) < thickness && Math.abs(s1) < thickness;

// vertex p and triangle (a, b, c) moving from X0 to X1: a contact (else null)
// if they meet on the way, or (proximity) end closer than the thickness
export function vertexTriangleCcd(p, a, b, c, X0, X1, thickness, proximity) {
	if (vertexTriangleApart(p, a, b, c, X0, X1, thickness)) return null;
	const p0 = at(X0, p), a0 = at(X0, a), b0 = at(X0, b), c0 = at(X0, c);
	const p1 = at(X1, p), a1 = at(X1, a), b1 = at(X1, b), c1 = at(X1, c);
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
	if (edgeEdgeApart(e1, e2, f1, f2, X0, X1, thickness)) return null;
	const p10 = at(X0, e1), p20 = at(X0, e2), q10 = at(X0, f1), q20 = at(X0, f2);
	const p11 = at(X1, e1), p21 = at(X1, e2), q11 = at(X1, f1), q21 = at(X1, f2);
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
// an Int32Array of n (the one given, if it has that size)
const sized = (a, n) => (a && a.length === n ? a : new Int32Array(n));
// a copy of the first n of 'from' in 'to' (a new array of from's kind unless 'to' is one of n)
function copyInto(to, from, n) {
	if (!to || to.length !== n || to.constructor !== from.constructor) to = new from.constructor(n);
	for (let i = 0; i < n; i++) to[i] = from[i];
	return to;
}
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
		this.kept = { valid: false };				// detect()'s results, for the next one (see there)
		this.candidatesAt = { valid: false };		// the positions of the last broad phase in resolve()
		this.contacts = [];
		this.gathered = [];
		this.backwards = false;
		this.impactZones = true;		// rigid impact zones (#36) before the last fail-safe
		this.zoneIterations = 20;		// times the zones are merged and moved before it
		this.zoneIds = null;			// the last resolve()'s zones: per particle its zone (0, 1, ...), or -1
		// applyGathered() and applyGatheredFriction() in Jacobi form, as the
		// GPU computes them (shaders/collision/self_push.frag,
		// self_friction.frag; #76): every pair from the positions before the
		// call, each particle moved by the mean of what its pairs ask; the
		// friction in one sweep, a pair pressed by how far the pushes moved it
		// apart since gather(); the edges of a pair in the order of their
		// particles (opencloth::SelfCollision::jacobi)
		this.jacobi = false;
		// gather() through Offset Geometric Contact's sets (ogcVertexTriangle,
		// ogcEdgeEdge; opencloth::SelfCollision::ogc, #96); in Jacobi's means
		// a particle with no weight in a contact is not in it
		this.ogc = false;
	}
	init(cloth, broad = null) {
		this.mesh = makeCollisionMesh(cloth);
		this.ogcTopology = ogcTopology(this.mesh);
		this.broadPhase = broad || new BvhBroadPhase();
	}

	// The last detection's results, per candidate pair, are taken again for
	// a pair none of whose particles has moved since, when the candidates
	// are the same (a detection in the same resolve() that did not run the
	// broad phase): the test would give the same answer. Without the
	// proximity test a pair finds a contact only if it found one with it, so
	// a pair that found none with it finds none again; one that found one is
	// tested again. (opencloth::SelfCollision::Detect)
	detect(X0, X1, proximity, candidates, margin) {
		const m = this.mesh, out = [], np = m.numParticles;
		if (candidates) {
			this.boxes = particleBoxes(X0, X1, np, margin, this.boxes);
			this.broadPhase.find(m, this.boxes, this.candidates);
			this.keepCandidates(X1, margin);
		}
		const kept = this.kept, reuse = !candidates && kept.valid && (kept.proximity === proximity || kept.proximity);
		const moved = (this.moved = this.moved && this.moved.length === np ? this.moved : new Uint8Array(np));
		if (reuse) for (let i = 0; i < np; i++) moved[i] = Object.is(X1.x[i], kept.x[i]) && Object.is(X1.y[i], kept.y[i]) && Object.is(X1.z[i], kept.z[i]) ? 0 : 1;
		// the contact kept for a pair (null: none; undefined: test it)
		const keptContact = (found, k, a, b, c, d) => {
			if (!reuse || moved[a] || moved[b] || moved[c] || moved[d]) return undefined;
			const j = found[k];
			if (j < -1) return undefined;		// (failSafeCandidates(): not tested yet)
			return j < 0 ? null : kept.proximity !== proximity ? undefined : kept.contacts[j];
		};
		// the motion now, grown by the thickness: a pair whose boxes are apart cannot meet
		const b = (this.tight = particleBoxes(X0, X1, np, this.thickness, this.tight));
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
		const foundVt = (this.foundVt = sized(this.foundVt, vt.length >> 1)), foundEe = (this.foundEe = sized(this.foundEe, ee.length >> 1));
		for (let k = 0; k + 1 < vt.length; k += 2) {
			const v = vt[k], t = vt[k + 1], ta = T[3 * t], tb_ = T[3 * t + 1], tc = T[3 * t + 2];
			let c = keptContact(foundVt, k >> 1, v, ta, tb_, tc);
			if (c === undefined) c = overlaps(tb, 6 * t, b, 6 * v) ? vertexTriangleCcd(v, ta, tb_, tc, X0, X1, this.thickness, proximity) : null;
			foundVt[k >> 1] = c ? out.length : -1;
			if (c) out.push(c);
		}
		for (let k = 0; k + 1 < ee.length; k += 2) {
			const e = ee[k], f = ee[k + 1], e1 = E[2 * e], e2 = E[2 * e + 1], f1 = E[2 * f], f2 = E[2 * f + 1];
			let c = keptContact(foundEe, k >> 1, e1, e2, f1, f2);
			if (c === undefined) c = overlaps(eb, 6 * e, eb, 6 * f) ? edgeEdgeCcd(e1, e2, f1, f2, X0, X1, this.thickness, proximity) : null;
			foundEe[k >> 1] = c ? out.length : -1;
			if (c) out.push(c);
		}
		// kept for the next detection
		kept.contacts = out;
		kept.x = copyInto(kept.x, X1.x, np); kept.y = copyInto(kept.y, X1.y, np); kept.z = copyInto(kept.z, X1.z, np);
		kept.proximity = proximity;
		kept.valid = true;
		return out;
	}
	// the positions the last broad phase (in this resolve()) ran on, and its margin
	keepCandidates(X1, margin) {
		const c = this.candidatesAt, np = this.mesh.numParticles;
		c.x = copyInto(c.x, X1.x, np); c.y = copyInto(c.y, X1.y, np); c.z = copyInto(c.z, X1.z, np);
		c.margin = margin;
		c.valid = true;
	}
	// The fail-safe's candidates (resolve(), its last part): the pairs whose
	// boxes (the motion from X0 to X1, grown by the thickness) overlap, the
	// broad phase's, but not in its order: the fail-safe puts back every
	// particle of every contact it finds, round after round, so the order of
	// the pairs does not change what it does. A pair none of whose particles
	// has moved since the last broad phase (from the same X0, with the same
	// margin) overlaps now if and only if it did then, so it is taken from
	// that broad phase's pairs, with the result detect() kept for it; the
	// broad phase is asked again for the vertex-triangle pairs (the smaller
	// part of its work) and for the edge pairs with an edge that moved,
	// instead of for all of them. (opencloth::SelfCollision::FailSafeCandidates)
	failSafeCandidates(X0, X1) {
		const m = this.mesh, np = m.numParticles, T = m.triangles, E = m.edges, at = this.candidatesAt, bp = this.broadPhase;
		this.boxes = particleBoxes(X0, X1, np, this.thickness, this.boxes);
		bp.update(m, this.boxes);		// (the trees refitted, or built again, as find() does)
		const moved = (this.moved = this.moved && this.moved.length === np ? this.moved : new Uint8Array(np));
		for (let i = 0; i < np; i++) moved[i] = Object.is(X1.x[i], at.x[i]) && Object.is(X1.y[i], at.y[i]) && Object.is(X1.z[i], at.z[i]) ? 0 : 1;
		// the vertex-triangle pairs; those that have not moved keep their
		// result, found among the last pairs of their vertex (in the order of the vertices)
		const oldVt = this.candidates.vt, start = new Int32Array(np + 1);
		for (let k = 0; k + 1 < oldVt.length; k += 2) start[oldVt[k] + 1] += 2;
		for (let i = 0; i < np; i++) start[i + 1] += start[i];
		const vt = [];
		bp.vertexTriangles(m, this.boxes, vt);
		const foundVt = new Int32Array(vt.length >> 1);
		for (let k = 0; k + 1 < vt.length; k += 2) {
			const v = vt[k], t = vt[k + 1];
			foundVt[k >> 1] = -3;		// (not tested yet)
			if (moved[v] || moved[T[3 * t]] || moved[T[3 * t + 1]] || moved[T[3 * t + 2]]) continue;
			for (let j = start[v]; j < start[v + 1]; j += 2)
				if (oldVt[j + 1] === t) { foundVt[k >> 1] = this.foundVt[j >> 1]; break; }
		}
		// the edge pairs: those of the last broad phase whose edges have not
		// moved, then those with an edge that moved (each once)
		const edgeMoved = new Uint8Array(m.numEdges);
		for (let e = 0; e < m.numEdges; e++) edgeMoved[e] = moved[E[2 * e]] | moved[E[2 * e + 1]];
		const oldEe = this.candidates.ee, ee = [], foundEe = [], partners = [];
		for (let k = 0; k + 1 < oldEe.length; k += 2)
			if (!edgeMoved[oldEe[k]] && !edgeMoved[oldEe[k + 1]]) { ee.push(oldEe[k], oldEe[k + 1]); foundEe.push(this.foundEe[k >> 1]); }
		for (let e = 0; e < m.numEdges; e++) {
			if (!edgeMoved[e]) continue;
			partners.length = 0;
			bp.edgePartners(m, e, partners);
			for (const f of partners)
				if (!edgeMoved[f] || e < f) { ee.push(Math.min(e, f), Math.max(e, f)); foundEe.push(-3); }
		}
		this.candidates = { vt, ee };
		this.foundVt = foundVt;
		this.foundEe = Int32Array.from(foundEe);
		this.keepCandidates(X1, this.thickness);
	}

	// x0: the start of the step, free of intersections; X: the end, moved in
	// place. this.frozen afterwards: 1 for the particles the fail-safe put
	// back (an impact zone's are not: their motion is the zone's)
	resolve(X0, X, invMass) {
		const stats = { contacts: 0, passes: 0, frozen: 0, zones: 0, zoneParticles: 0, zoneIterations: 0 };
		this.kept.valid = this.candidatesAt.valid = false;		// (detect(): nothing kept from another step)
		// (clean: the last detection found nothing and nothing has moved since,
		// so a detection without the proximity test on the same candidates
		// finds nothing either; fresh: and its candidates were the broad
		// phase's of the positions as they are, so running it again finds
		// nothing too. Those detections are skipped.)
		let clean = false, fresh = false;
		for (let pass = 0; pass < this.passes; pass++) {
			const contacts = this.detect(X0, X, true, pass === 0, this.thickness);
			if (pass === 0) stats.contacts = contacts.length;
			this.contacts = contacts;
			if (!contacts.length) { clean = true; fresh = pass === 0; break; }
			stats.passes = pass + 1;
			const n = contacts.length;
			for (let sweep = 0; sweep < Math.max(1, this.sweeps); sweep++)		// forwards, backwards, ...
				for (let k = 0; k < n; k++)
					applyContactPosition(contacts[sweep % 2 ? n - 1 - k : k], X, invMass, this.thickness, this.maxCorrection);
		}
		// rigid impact zones (Provot 1997; Bridson, Fedkiw and Anderson 2002):
		// the particles of each crossing pair join one zone, every zone moves
		// rigidly from its start; until nothing crosses
		const np = this.mesh.numParticles;
		if (this.impactZones && !clean) {
			const zone = (this.zone = this.zone && this.zone.length === np ? this.zone : new Int32Array(np));
			for (let i = 0; i < np; i++) zone[i] = i;
			for (let it = 0; it < this.zoneIterations; it++) {
				// (the zones' rigid motion can leave the first broad phase's boxes)
				const again = it > 0 || this.passes <= 0;
				const contacts = this.detect(X0, X, false, again, this.thickness);
				if (!contacts.length) { fresh = again; break; }
				for (const c of contacts)
					for (let k = 1; k < c.count; k++) {
						const a = this.root(c.i[0]), b = this.root(c.i[k]);
						if (a !== b) zone[b] = a;
					}
				const moved = this.moveZones(X0, X, invMass);
				stats.zones = moved.zones;
				stats.zoneParticles = moved.particles;
				stats.zoneIterations = it + 1;
			}
		}
		// the zones of two or more particles, numbered, for drawing them
		const ids = (this.zoneIds = new Int32Array(np).fill(-1));
		if (stats.zoneIterations > 0) {
			const count = new Int32Array(np), id = new Int32Array(np).fill(-1);
			for (let i = 0; i < np; i++) count[this.root(i)]++;
			let next = 0;
			for (let i = 0; i < np; i++) {
				const r = this.root(i);
				if (count[r] < 2) continue;
				if (id[r] < 0) id[r] = next++;
				ids[i] = id[r];
			}
		}
		// the last fail-safe: what still passes through the cloth goes back to
		// its start (free of intersections), again until none is left
		const back = new Uint8Array(np);
		for (let first = true; !fresh; first = false) {
			// (the first round's candidates from the last broad phase's, when it
			// ran in this resolve() with the same margin: failSafeCandidates())
			const update = first && this.kept.valid && this.candidatesAt.valid && this.candidatesAt.margin === this.thickness;
			if (update) this.failSafeCandidates(X0, X);
			const contacts = this.detect(X0, X, false, first && !update, this.thickness);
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

	// the impact zones' union-find
	root(i) {
		const z = this.zone;
		while (z[i] !== i) { z[i] = z[z[i]]; i = z[i]; }
		return i;
	}
	// moves every zone of two or more particles rigidly from X0: its
	// particles' mean motion and the rotation of their angular momentum; a
	// zone holding a fixed particle (pinned, held) stays where it started
	moveZones(X0, X, invMass) {
		const np = this.zone.length, members = new Map();
		for (let i = 0; i < np; i++) {
			const r = this.root(i);
			const m = members.get(r);
			if (m) m.push(i); else members.set(r, [i]);
		}
		let zones = 0, particles = 0;
		for (const m of members.values()) {
			if (m.length < 2) continue;		// (a zone of one is no zone)
			zones++;
			particles += m.length;
			let fixed = false, mass = 0, cx = 0, cy = 0, cz = 0, dx = 0, dy = 0, dz = 0;
			for (const i of m) {
				if (invMass[i] <= 0) { fixed = true; continue; }
				const w = 1 / invMass[i];
				mass += w;
				cx += w * X0.x[i]; cy += w * X0.y[i]; cz += w * X0.z[i];
				dx += w * (X.x[i] - X0.x[i]); dy += w * (X.y[i] - X0.y[i]); dz += w * (X.z[i] - X0.z[i]);
			}
			if (fixed || mass <= 0) {
				for (const i of m) if (invMass[i] > 0) { X.x[i] = X0.x[i]; X.y[i] = X0.y[i]; X.z[i] = X0.z[i]; }
				continue;
			}
			cx /= mass; cy /= mass; cz /= mass; dx /= mass; dy /= mass; dz /= mass;
			// the angular momentum of the motion about the centre, the inertia
			const l = [0, 0, 0], I = [0, 0, 0, 0, 0, 0, 0, 0, 0];
			let trace = 0;
			for (const i of m) {
				const w = 1 / invMass[i];
				const r = [X0.x[i] - cx, X0.y[i] - cy, X0.z[i] - cz];
				const u = [X.x[i] - X0.x[i] - dx, X.y[i] - X0.y[i] - dy, X.z[i] - X0.z[i] - dz];
				const c = cross(r, u);
				l[0] += w * c[0]; l[1] += w * c[1]; l[2] += w * c[2];
				const rr = dot(r, r);
				trace += w * rr;
				for (let a = 0; a < 3; a++)
					for (let b = 0; b < 3; b++) I[3 * a + b] += w * ((a === b ? rr : 0) - r[a] * r[b]);
			}
			// (regularised: a zone on a line has no inertia about it)
			const reg = 1e-6 * trace + 1e-12;
			I[0] += reg; I[4] += reg; I[8] += reg;
			const omega = solve3(I, l), angle = length(omega);		// the rotation over the step: axis times angle
			const k = angle > 1e-12 ? scale(omega, 1 / angle) : [0, 0, 0], co = Math.cos(angle), si = Math.sin(angle);
			for (const i of m) {
				const r = [X0.x[i] - cx, X0.y[i] - cy, X0.z[i] - cz], kr = cross(k, r), kd = dot(k, r) * (1 - co);
				X.x[i] = cx + dx + r[0] * co + kr[0] * si + k[0] * kd;
				X.y[i] = cy + dy + r[1] * co + kr[1] * si + k[1] * kd;
				X.z[i] = cz + dz + r[2] * co + kr[2] * si + k[2] * kd;
			}
		}
		return { zones, particles };
	}

	// For solvers that iterate (PBD): the pairs closer than thickness + margin at
	// X1 (their normals from X0), to keep apart inside the iterations with
	// applyGathered(); resolve() afterwards still checks the motion
	// OGC's displacement bounds (opencloth::SelfCollision::Bounds, #95, #96):
	// each particle's gamma max(min(d_v, d_T, d_E) - standoff, 0), each at
	// most 'query', the standoff OGC_STANDOFF times the thickness; the
	// gathered contacts kept
	bounds(X, query, gamma) {
		const keep = [this.gathered, this.pushed, this.pressed], ogc = this.ogc, t = this.thickness;
		this.ogc = false;
		this.thickness = 0;
		this.gather(X, X, query);
		const nearest = new Float64Array(this.mesh.numParticles).fill(query);
		for (const c of this.gathered) for (const i of c.i) nearest[i] = Math.min(nearest[i], Math.abs(c.distance));
		[this.gathered, this.pushed, this.pressed] = keep;
		this.ogc = ogc;
		this.thickness = t;
		const standoff = OGC_STANDOFF * t;		// less the standoff: pieces never nearer
		return nearest.map((d) => gamma * Math.max(d - standoff, 0));
	}
	gather(X0, X1, margin) {
		const m = this.mesh, reach = this.thickness + margin, T = m.triangles, E = m.edges;
		this.boxes = particleBoxes(X0, X1, m.numParticles, reach, this.boxes);
		this.broadPhase.find(m, this.boxes, this.candidates);
		const out = [], vt = this.candidates.vt, ee = this.candidates.ee;
		for (let k = 0; k + 1 < vt.length; k += 2) {
			const t = vt[k + 1], c = this.ogc ? ogcVertexTriangle(this.ogcTopology, vt[k], t, T[3 * t], T[3 * t + 1], T[3 * t + 2], X1, reach, X0)
				: vertexTriangleProximity(vt[k], T[3 * t], T[3 * t + 1], T[3 * t + 2], X1, reach, X0);
			if (c) out.push(c);
		}
		for (let k = 0; k + 1 < ee.length; k += 2) {
			let e = ee[k], f = ee[k + 1];
			// jacobi: the edges in the order of their particles, as the GPU takes them
			if (this.jacobi && (E[2 * f] < E[2 * e] || (E[2 * f] === E[2 * e] && E[2 * f + 1] < E[2 * e + 1]))) [e, f] = [f, e];
			const c = this.ogc ? ogcEdgeEdge(E[2 * e], E[2 * e + 1], E[2 * f], E[2 * f + 1], X1, reach, X0, this.ogcEdgeSlack || 0)
				: edgeEdgeProximity(E[2 * e], E[2 * e + 1], E[2 * f], E[2 * f + 1], X1, reach, X0);
			if (c) out.push(c);
		}
		// how far each pair is inside the thickness: the "normal force" of its friction
		this.pushed = out.map((c) => (c.distance < this.thickness ? this.thickness - c.distance : 0));
		this.pressed = new Float64Array(out.length);		// applyGathered()'s pushes on each since
		this.gathered = out;
		return out.length;
	}
	// each call runs through the pairs the other way round from the last
	// jacobi: each particle moved by the mean of the moves in 'sum' (x, y, z, hits per particle)
	applyMean(X, sum) {
		for (let i = 0; i < sum.hits.length; i++) {
			if (!sum.hits[i]) continue;
			const a = 1 / sum.hits[i];
			X.x[i] += a * sum.x[i]; X.y[i] += a * sum.y[i]; X.z[i] += a * sum.z[i];
		}
	}
	means() {
		const n = this.mesh.numParticles;
		return { x: new Float64Array(n), y: new Float64Array(n), z: new Float64Array(n), hits: new Int32Array(n) };
	}
	applyGathered(X, invMass) {
		const g = this.gathered, n = g.length;
		if (this.jacobi) {
			// every pair from the positions before: what applyContactPosition()
			// would move each of its particles by, added up; then the means
			const sum = this.means();
			for (const c of g) {
				let separation = 0, denom = 0;
				for (let m = 0; m < c.count; m++) {
					const i = c.i[m];
					separation += c.w[m] * (c.n[0] * X.x[i] + c.n[1] * X.y[i] + c.n[2] * X.z[i]);
					denom += c.w[m] * c.w[m] * invMass[i];
				}
				const delta = 1.01 * this.thickness - separation;
				if (delta <= 0 || denom <= 1e-12) continue;
				const s = delta / denom;
				for (let m = 0; m < c.count; m++) {
					const i = c.i[m];
					if (invMass[i] <= 0 || (this.ogc && c.w[m] === 0)) continue;
					const f = Math.min(Math.max(s * c.w[m] * invMass[i], -this.maxCorrection), this.maxCorrection);
					sum.x[i] += f * c.n[0]; sum.y[i] += f * c.n[1]; sum.z[i] += f * c.n[2];
					sum.hits[i]++;
				}
			}
			this.applyMean(X, sum);
			return;
		}
		const sep = (c) => {
			let s = 0;
			for (let m = 0; m < c.count; m++) {
				const i = c.i[m];
				s += c.w[m] * (c.n[0] * X.x[i] + c.n[1] * X.y[i] + c.n[2] * X.z[i]);
			}
			return s;
		};
		for (let j = 0; j < n; j++) {
			const k = this.backwards ? n - 1 - j : j, c = g[k], before = sep(c);
			applyContactPosition(c, X, invMass, this.thickness, this.maxCorrection);
			// how far apart it was pushed: counted for its friction
			const after = sep(c);
			if (after > before) this.pressed[k] += after - before;
		}
		this.backwards = !this.backwards;
	}
	// Coulomb friction between the gathered pairs, once after the iterations:
	// their sliding since X0 shrinks by up to friction x the deeper of how far
	// inside the thickness they were and all applyGathered()'s pushes on them
	// since gather() (the weight of the layers above pressing on them), those
	// counted up to a thickness (more is the pair crushed, not pressed)
	applyGatheredFriction(X0, friction, X, invMass) {
		if (friction <= 0) return;
		if (this.jacobi) {
			// one sweep from the positions after the pushes; a pair pressed by
			// how far they moved it apart since gather()
			const g = this.gathered, sum = this.means();
			for (let k = 0; k < g.length; k++) {
				const c = g[k];
				let separation = 0, denom = 0, sx = 0, sy = 0, sz = 0;
				for (let m = 0; m < c.count; m++) {
					const i = c.i[m], w = c.w[m];
					separation += w * (c.n[0] * X.x[i] + c.n[1] * X.y[i] + c.n[2] * X.z[i]);
					sx += w * (X.x[i] - X0.x[i]); sy += w * (X.y[i] - X0.y[i]); sz += w * (X.z[i] - X0.z[i]);
					denom += w * w * invMass[i];
				}
				const moved = separation - c.distance, pressed = moved < 0 ? 0 : Math.min(moved, this.thickness);
				const most = friction * Math.max(pressed, this.pushed[k]);
				if (most <= 0 || denom <= 1e-12) continue;
				const sn = sx * c.n[0] + sy * c.n[1] + sz * c.n[2];
				sx -= sn * c.n[0]; sy -= sn * c.n[1]; sz -= sn * c.n[2];
				const len = Math.sqrt(sx * sx + sy * sy + sz * sz), take = len < most ? len : most;
				if (take <= 0) continue;
				const f = -take / (len * denom);
				for (let m = 0; m < c.count; m++) {
					const i = c.i[m];
					if (invMass[i] <= 0 || (this.ogc && c.w[m] === 0)) continue;
					const s = c.w[m] * invMass[i] * f;
					sum.x[i] += s * sx; sum.y[i] += s * sy; sum.z[i] += s * sz;
					sum.hits[i]++;
				}
			}
			this.applyMean(X, sum);
			return;
		}
		const g = this.gathered, used = new Float64Array(g.length);
		for (let sweep = 0; sweep < Math.max(1, this.sweeps); sweep++)
			for (let k = 0; k < g.length; k++) {
				const c = g[k], most = friction * Math.max(this.pushed[k], Math.min(this.pressed[k], this.thickness)) - used[k];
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

// ---------------------------------------------------------------- intersections and untangling (#37)
// The edge-triangle pairs of the cloth (sharing no particle) where an edge
// properly crosses a triangle at X, as opencloth::FindIntersections: { edge,
// triangle, s (where along the edge), d0, d1 (its ends' signed distances
// along the triangle's normal), n (the unit normal) }
export function findIntersections(mesh, X) {
	const T = mesh.triangles, E = mesh.edges, nt = mesh.numTriangles, out = [];
	const boxes = new Float64Array(6 * nt);
	for (let t = 0; t < nt; t++) {
		emptyBox(boxes, 6 * t);
		for (let k = 0; k < 3; k++) { const i = T[3 * t + k]; addPoint(boxes, 6 * t, X.x[i], X.y[i], X.z[i]); }
	}
	const tree = new Bvh();
	tree.build(boxes, nt);
	const eb = new Float64Array(6);
	for (let e = 0; e < mesh.numEdges; e++) {
		const ia = E[2 * e], ib = E[2 * e + 1], A = at(X, ia), B = at(X, ib);
		emptyBox(eb, 0);
		addPoint(eb, 0, A[0], A[1], A[2]);
		addPoint(eb, 0, B[0], B[1], B[2]);
		tree.query(eb, 0, (t) => {
			const i0 = T[3 * t], i1 = T[3 * t + 1], i2 = T[3 * t + 2];
			if (ia === i0 || ia === i1 || ia === i2 || ib === i0 || ib === i1 || ib === i2) return;
			// a proper crossing: the ends on opposite sides of the triangle's
			// plane, the crossing point inside the triangle
			const P0 = at(X, i0), P1 = at(X, i1), P2 = at(X, i2), nrm = cross(sub(P1, P0), sub(P2, P0));
			const da = dot(nrm, sub(A, P0)), db = dot(nrm, sub(B, P0));
			if (da * db >= 0) return;
			const P = lerp(A, B, da / (da - db));
			const w0 = dot(cross(sub(P1, P), sub(P2, P)), nrm), w1 = dot(cross(sub(P2, P), sub(P0, P)), nrm), w2 = dot(cross(sub(P0, P), sub(P1, P)), nrm);
			if (!((w0 > 0 && w1 > 0 && w2 > 0) || (w0 < 0 && w1 < 0 && w2 < 0))) return;
			const len = length(nrm);
			out.push({ edge: e, triangle: t, s: da / (da - db), d0: da / len, d1: db / len, n: scale(nrm, 1 / len) });
		});
	}
	return out;
}

// Untangling a cloth that already passes through itself (#37), after the
// global intersection analysis of Baraff, Witkin and Kass ("Untangling
// cloth", SIGGRAPH 2003), as opencloth::Untangle. The intersection curves
// cut the cloth along the edges that cross a triangle; the particles are
// flood-filled into regions that do not cross a cut edge, and in each piece
// every region but the largest has gone through. Each crossing edge with one
// end in such a region has that end moved back through the triangle to its
// other end's side, the thickness beyond it; where a curve runs off the
// border (no region enclosed) the shallower end goes back. One round; the
// next step's takes what still crosses. debug (optional) gets the cut edges,
// the particles that went through and those moved.
export function untangle(mesh, X, invMass, thickness, debug = null) {
	const stats = { intersections: 0, regions: 0, moved: 0 };
	if (debug) { debug.cutEdges = []; debug.through = []; debug.moved = []; }
	const found = findIntersections(mesh, X);
	stats.intersections = found.length;
	if (!found.length) return stats;
	const n = mesh.numParticles, E = mesh.edges, ne = mesh.numEdges;
	const cut = new Uint8Array(ne);
	for (const f of found) cut[f.edge] = 1;
	if (debug) for (let e = 0; e < ne; e++) if (cut[e]) debug.cutEdges.push(e);
	const next = Array.from({ length: n }, () => []);
	for (let e = 0; e < ne; e++) {
		if (cut[e]) continue;
		next[E[2 * e]].push(E[2 * e + 1]);
		next[E[2 * e + 1]].push(E[2 * e]);
	}
	// the regions (flood fill)
	const region = new Int32Array(n).fill(-1), size = [];
	for (let i = 0; i < n; i++) {
		if (region[i] >= 0) continue;
		const r = size.length, stack = [i];
		size.push(0);
		region[i] = r;
		while (stack.length) {
			const k = stack.pop();
			size[r]++;
			for (const m of next[k]) if (region[m] < 0) { region[m] = r; stack.push(m); }
		}
	}
	// the pieces: regions joined by cut edges; the largest region of each
	const piece = size.map((_, r) => r);
	const find = (r) => { while (piece[r] !== r) r = piece[r] = piece[piece[r]]; return r; };
	for (let e = 0; e < ne; e++)
		if (cut[e]) {
			const a = find(region[E[2 * e]]), b = find(region[E[2 * e + 1]]);
			if (a !== b) piece[b] = a;
		}
	const largest = new Int32Array(size.length).fill(-1);
	for (let r = 0; r < size.length; r++) {
		const p = find(r);
		if (largest[p] < 0 || size[r] > size[largest[p]]) largest[p] = r;
	}
	const through = new Uint8Array(size.length);
	for (let r = 0; r < size.length; r++) if (largest[find(r)] !== r) { through[r] = 1; stats.regions++; }
	if (debug) for (let i = 0; i < n; i++) if (through[region[i]]) debug.through.push(i);
	// each crossing edge: the end that went through goes back, the thickness
	// beyond the triangle's plane on its other end's side; one move per particle, the deepest
	const move = new Float64Array(n), dir = new Float64Array(3 * n);
	for (const f of found) {
		const a = E[2 * f.edge], b = E[2 * f.edge + 1], ta = through[region[a]] !== 0, tb = through[region[b]] !== 0;
		let i, d;
		if (ta !== tb) { i = ta ? a : b; d = ta ? f.d0 : f.d1; }
		else { const aShallow = Math.abs(f.d0) <= Math.abs(f.d1); i = aShallow ? a : b; d = aShallow ? f.d0 : f.d1; }
		if (invMass[i] <= 0) {		// fixed: the other end instead
			i = i === a ? b : a;
			d = i === a ? f.d0 : f.d1;
			if (invMass[i] <= 0) continue;
		}
		const need = Math.abs(d) + thickness, sign = d > 0 ? -1 : 1;
		if (need > move[i]) { move[i] = need; dir[3 * i] = sign * f.n[0]; dir[3 * i + 1] = sign * f.n[1]; dir[3 * i + 2] = sign * f.n[2]; }
	}
	for (let i = 0; i < n; i++)
		if (move[i] > 0) {
			X.x[i] += move[i] * dir[3 * i]; X.y[i] += move[i] * dir[3 * i + 1]; X.z[i] += move[i] * dir[3 * i + 2];
			stats.moved++;
			if (debug) debug.moved.push(i);
		}
	return stats;
}

// ---------------------------------------------------------------- one collision pass for any integrator
// opencloth/collision_pass.h. Given where the particles were at a step's
// start (X0) and where the integrator put them (X), apply() moves X so that
// the cloth
//   1. is off the obstacles (the caller's contacts: the ground, a sphere, a
//      mesh), with Coulomb friction on how far a particle slid along them;
//   2. self-collision: keeps its own layers apart: the pairs closer than the
//      thickness pushed apart a few times, the obstacles' contacts applied
//      again after each time, then Coulomb friction between the layers;
//   3. CCD: never passes through itself: the motion from X0 to X checked
//      continuously (SelfCollision.resolve(), with rigid impact zones and the
//      fail-safe), and the obstacles' contacts found along the paths.
// A step that starts tangled is untangled instead (untangle(), #37).
// Position-based solvers run it on their end positions in each substep;
// PBD, XPBD and SBD also predict the contacts (predict(), constrain()).
// Force-based ones keep their layers apart on the velocities (Bridson,
// Fedkiw and Anderson 2002): gatherAhead() finds the pairs that may come
// within the thickness, applyVelocities() after each substep stops their
// approach, and apply() with selfCollision off runs the CCD once a step as
// the fail-safe. obstacles(X, start, out): the obstacles' contacts of the
// particles at X, also along their paths from 'start' when it is given.
export class CollisionPass {
	constructor() {
		this.selfCollision = true;
		this.ccd = true;
		this.obstacleFriction = true;	// off for a solver that has its own
		this.thickness = 0.01;			// kept between layers of cloth (m)
		this.iterations = 4;			// times the close pairs are pushed apart
		this.selfFriction = 0.3;		// Coulomb friction between layers
		this.passes = 2;				// CCD resolve passes before the zones
		this.impactZones = true;
		this.untangle = true;
		this.maxThickness = 0.2;		// the thickness is at most this times the cloth's spacing
		this.separationTime = 0.02;		// applyVelocities(): a pair found inside comes out over this (s)
		this.velocitySweeps = 4;		// applyVelocities(): Jacobi sweeps
		this.gatherMargin = 0;			// gatherAhead(): this times the spacing more
		this.self = new SelfCollision();
		this.untangleDebug = { cutEdges: [], through: [], moved: [] };
	}
	// spacing: the cloth's rest spacing; a contact moves a particle at most
	// half of it in one CCD pass
	init(cloth, spacing, broad = null) {
		this.self.init(cloth, broad);
		this.self.maxCorrection = 0.5 * spacing;
		this.spacing = spacing;
		this.n = cloth.particles.n;
		this.frozen = new Uint8Array(this.n);
		this.predicted = [];
		this.predictedReady = false;
		this.clean = false;		// looked at on the first step (untangle)
	}
	effectiveThickness() { return Math.min(this.thickness, this.maxThickness * this.spacing); }
	// push (or null): each particle's push out of an obstacle along its
	// normal added to it; more (or null): the contacts found
	reproject(X0, X, invMass, obstacles, push = null, more = []) {
		if (!obstacles) return 0;
		obstacles(X, this.ccd ? X0 : null, more);
		for (const c of more) keepOut(c, X, invMass, push);
		return more.length;
	}

	// predictive contacts (#34): after a solver predicts X1 from X0, the
	// obstacles' contacts and the cloth's pairs within twice the thickness at
	// X1; constrain(), after each of its iterations, keeps them
	predict(X0, X1, obstacles) {
		this.predicted = [];
		if (obstacles) obstacles(X1, X0, this.predicted);
		let pairs = 0;
		if (this.selfCollision) {
			this.self.thickness = this.effectiveThickness();
			pairs = this.self.gather(X0, X1, this.self.thickness);
		}
		this.pressed = new Float64Array(this.n);		// constrain()'s pushes out of the obstacles
		this.predictedReady = true;
		return this.predicted.length + pairs;
	}
	constrain(X, invMass) {
		// an obstacle's contact as an inequality: kept on the outside of the
		// plane through its target (putting it at the target would pin it)
		for (const c of this.predicted) {
			if (c.count !== 1) { applyContactPosition(c, X, invMass); continue; }
			const i = c.i[0];
			if (invMass[i] <= 0) continue;
			const d = c.n[0] * (X.x[i] - c.target[0]) + c.n[1] * (X.y[i] - c.target[1]) + c.n[2] * (X.z[i] - c.target[2]);
			if (d >= 0) continue;
			X.x[i] -= d * c.n[0]; X.y[i] -= d * c.n[1]; X.z[i] -= d * c.n[2];
			this.pressed[i] -= d;
		}
		if (this.selfCollision) this.self.applyGathered(X, invMass);
	}

	// velocity-level self-collision: the pairs that may come within the
	// thickness between X0 and X1 (where the velocities take the particles)
	gatherAhead(X0, X1) {
		this.self.thickness = this.effectiveThickness();
		return this.self.gather(X0, X1, this.self.thickness + this.gatherMargin * this.spacing);
	}
	// after a substep of h that took the particles to X with velocities V
	// ({ x, y, z } arrays): each gathered pair, found again where it is, that
	// ends inside the thickness has its relative normal velocity raised so
	// that it ends at it (inelastic; one that started inside comes out over
	// separationTime), its sliding slowed by Coulomb friction, X moved with
	// it; Jacobi sweeps. from: the substep's start (else X - h V)
	applyVelocities(X, V, invMass, h, from = null) {
		const t = this.effectiveThickness(), pairs = this.self.gathered, n = this.n;
		if (!pairs.length) return;
		if (!from) {
			const s = (this.start = this.start && this.start.x.length === n ? this.start : { x: new Float64Array(n), y: new Float64Array(n), z: new Float64Array(n) });
			for (let i = 0; i < n; i++) { s.x[i] = X.x[i] - h * V.x[i]; s.y[i] = X.y[i] - h * V.y[i]; s.z[i] = X.z[i] - h * V.z[i]; }
			from = s;
		}
		const X0 = from, far = 1e30;
		const dv = (this.dv = this.dv && this.dv.length === 3 * n ? this.dv : new Float64Array(3 * n));
		const dx = (this.dx = this.dx && this.dx.length === 3 * n ? this.dx : new Float64Array(3 * n));
		const hits = (this.hits = this.hits && this.hits.length === n ? this.hits : new Int32Array(n));
		// Jacobi sweeps: each pair's change from the same velocities, a particle
		// in several pairs taking their average (one pair after another, two
		// touching sheets pushed each other's particles on and parted faster than they met)
		for (let sweep = 0; sweep < this.velocitySweeps; sweep++) {
			dv.fill(0); dx.fill(0); hits.fill(0);
			let any = false;
			for (const g of pairs) {
				// the pair where it is now: its closest points and normal
				const c = this.self.ogc ? ogcEvaluate(g, X, X0)		// on the piece gathered
					: g.w[0] === 1 ? vertexTriangleProximity(g.i[0], g.i[1], g.i[2], g.i[3], X, far, X0)
						: edgeEdgeProximity(g.i[0], g.i[1], g.i[2], g.i[3], X, far, X0);
				if (!c) continue;
				const end = c.distance;
				if (end >= t) continue;
				let r0 = 0, ux = 0, uy = 0, uz = 0, denom = 0;
				for (let m = 0; m < c.count; m++) {
					const i = c.i[m], w = c.w[m];
					r0 += w * (c.n[0] * X0.x[i] + c.n[1] * X0.y[i] + c.n[2] * X0.z[i]);
					ux += w * V.x[i]; uy += w * V.y[i]; uz += w * V.z[i];
					denom += w * w * invMass[i];
				}
				if (denom <= 1e-12) continue;
				const start = r0, un = c.n[0] * ux + c.n[1] * uy + c.n[2] * uz;
				// it ends at the thickness, no closer; one that started inside
				// approaches no further and comes out over separationTime
				const goal = start >= t ? t : start + (t - start) * Math.min(1, h / this.separationTime);
				if (end >= goal) continue;
				const dun = Math.max(0, (goal - start) / h - un);
				let ix = dun * c.n[0], iy = dun * c.n[1], iz = dun * c.n[2];
				// Coulomb friction: the sliding slowed by up to friction x the change
				const sx = ux - un * c.n[0], sy = uy - un * c.n[1], sz = uz - un * c.n[2];
				const sl = Math.sqrt(sx * sx + sy * sy + sz * sz), most = this.selfFriction * dun;
				if (sl > 0 && most > 0) { const f = sl <= most ? 1 : most / sl; ix -= f * sx; iy -= f * sy; iz -= f * sz; }
				const push = (goal - end) / denom;
				for (let m = 0; m < c.count; m++) {
					const i = c.i[m], k = c.w[m] * invMass[i];
					if (k === 0) continue;
					dv[3 * i] += (k * ix) / denom; dv[3 * i + 1] += (k * iy) / denom; dv[3 * i + 2] += (k * iz) / denom;
					dx[3 * i] += k * push * c.n[0]; dx[3 * i + 1] += k * push * c.n[1]; dx[3 * i + 2] += k * push * c.n[2];
					hits[i]++;
				}
				any = true;
			}
			if (!any) break;
			for (let i = 0; i < n; i++) {
				if (!hits[i]) continue;
				const a = 1 / hits[i];
				V.x[i] += a * dv[3 * i]; V.y[i] += a * dv[3 * i + 1]; V.z[i] += a * dv[3 * i + 2];
				X.x[i] += a * dx[3 * i]; X.y[i] += a * dx[3 * i + 1]; X.z[i] += a * dx[3 * i + 2];
			}
		}
	}

	// X0: the step's start (free of crossings); X: its end, moved in place; h: the step
	apply(X0, X, invMass, h, obstacles) {
		const stats = { obstacles: 0, gathered: 0, ccd: { contacts: 0, passes: 0, frozen: 0, zones: 0, zoneParticles: 0, zoneIterations: 0 },
			untangle: { intersections: 0, regions: 0, moved: 0 } };
		const thickness = this.effectiveThickness();
		// 1. the obstacles, with friction on the sliding since X0
		const contacts = [];
		if (obstacles) obstacles(X, this.ccd ? X0 : null, contacts);
		stats.obstacles = contacts.length;
		// with predictive contacts the iterations kept the particles out: their
		// friction goes with how far inside the prediction was
		const predicted = this.predictedReady && this.predicted.length > 0;
		let touched = null;
		if (predicted) {
			touched = new Uint8Array(this.n);
			for (const c of this.predicted) if (c.count === 1) touched[c.i[0]] = 1;
		}
		for (const c of contacts) {
			applyContactPosition(c, X, invMass);
			if (this.obstacleFriction && !(predicted && c.count === 1 && touched[c.i[0]])) applyContactPositionFriction(c, X0, h, X);
		}
		// the normal force: the deeper of the prediction's depth and all the
		// iterations' pushes out of the obstacle (with the cloth or the layers
		// above pressing a particle on, more than the prediction's alone)
		if (predicted && this.obstacleFriction)
			for (const c of this.predicted) {
				if (c.count !== 1) { applyContactPositionFriction(c, X0, h, X); continue; }
				const depth = c.distance < 0 ? -c.distance : 0;
				applyContactPositionFriction({ ...c, distance: -Math.max(depth, this.pressed[c.i[0]]) }, X0, h, X);
			}
		// a tangled start (#37): untangled instead of the self-collision and the CCD
		if (this.untangle && (this.selfCollision || this.ccd)) {
			const tangled = !this.clean || !this.ccd ? findIntersections(this.self.mesh, X0).length > 0 : false;
			if (tangled) {
				stats.untangle = untangle(this.self.mesh, X, invMass, thickness, this.untangleDebug);
				this.reproject(X0, X, invMass, obstacles);
				this.clean = findIntersections(this.self.mesh, X).length === 0;
				this.predictedReady = false;
				this.frozen.fill(0);
				return stats;
			}
		}
		this.untangleDebug = { cutEdges: [], through: [], moved: [] };
		this.clean = this.ccd;		// CCD from a clean start ends clean
		// 2. the cloth's own layers apart, the obstacles kept after each push,
		// then friction between the layers
		if (this.selfCollision) {
			this.self.thickness = thickness;
			const kept = this.predictedReady;		// predict() gathered them
			stats.gathered = kept ? this.self.gathered.length : this.self.gather(X0, X, thickness);
			if (stats.gathered) {
				// how far the obstacles pushed each particle back out while the
				// layers were pushed apart: the weight of the layers above pressing
				// the lowest onto the obstacle, which its friction goes with
				const push = this.obstacleFriction ? new Float64Array(this.n) : null;
				for (let k = 0; k < (kept ? 1 : this.iterations); k++) {
					this.self.applyGathered(X, invMass);
					for (const c of contacts) keepOut(c, X, invMass, push);
				}
				this.self.applyGatheredFriction(X0, this.selfFriction, X, invMass);
				// the pushes can move particles into an obstacle that were clear of it
				const more = [];
				this.reproject(X0, X, invMass, obstacles, push, more);
				// the obstacles' friction on those pushes too (the step's own
				// contacts had it on their depth alone: a stack's lowest layer slid
				// off the spinning sphere under the two above it)
				if (push) {
					const rubbed = new Uint8Array(this.n);
					for (const c of more.concat(contacts)) {
						if (c.count !== 1 || rubbed[c.i[0]] || push[c.i[0]] <= 0) continue;
						rubbed[c.i[0]] = 1;
						applyContactPositionFriction({ ...c, distance: -push[c.i[0]] }, X0, h, X);
					}
				}
			}
		}
		this.predictedReady = false;
		// 3. the motion checked: nothing passes through
		if (this.ccd) {
			this.self.thickness = thickness;
			this.self.passes = this.passes;
			this.self.impactZones = this.impactZones;
			stats.ccd = this.self.resolve(X0, X, invMass);
			this.frozen = this.self.frozen;
			if (stats.ccd.contacts > 0 && this.reproject(X0, X, invMass, obstacles) > 0) {
				const again = this.self.resolve(X0, X, invMass);
				stats.ccd.frozen += again.frozen;
				stats.ccd.zones += again.zones;
				stats.ccd.zoneParticles += again.zoneParticles;
				const f = new Uint8Array(this.n);
				for (let i = 0; i < this.n; i++) f[i] = this.frozen[i] | this.self.frozen[i];
				this.frozen = f;
			}
		}
		return stats;
	}
}

// ---------------------------------------------------------------- still shapes (#30)
// opencloth/mesh_collider.h: triangle meshes { vertices: [[x, y, z], ...],
// triangles: [a, b, c, ...] } and the two colliders made from them.

// Wavefront OBJ text: 'v' and 'f' lines ('a/t/n' forms, negative indices,
// polygons as fans); null if there are no triangles or an index is out of range
export function readObj(text) {
	const vertices = [], triangles = [];
	for (const line of text.split(/\r?\n/)) {
		const parts = line.trim().split(/\s+/);
		if (parts[0] === 'v') vertices.push([Number(parts[1]), Number(parts[2]), Number(parts[3])]);
		else if (parts[0] === 'f') {
			const face = parts.slice(1).map((item) => { const k = parseInt(item, 10); return k < 0 ? vertices.length + k : k - 1; });
			if (face.some((k) => !(k >= 0 && k < vertices.length))) return null;
			for (let k = 1; k + 1 < face.length; k++) triangles.push(face[0], face[k], face[k + 1]);
		}
	}
	return triangles.length ? { vertices, triangles } : null;
}
// a box from corner lo to corner hi, 12 triangles counter-clockwise from outside
export function boxMesh(lo, hi) {
	const vertices = [];
	for (let k = 0; k < 8; k++) vertices.push([k & 1 ? hi[0] : lo[0], k & 2 ? hi[1] : lo[1], k & 4 ? hi[2] : lo[2]]);
	const triangles = [];
	for (const f of [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]]) triangles.push(f[0], f[1], f[2], f[0], f[2], f[3]);
	return { vertices, triangles };
}
// a torus round the vertical through 'centre'
export function torusMesh(centre, R, r, around = 48, tube = 24) {
	const vertices = [], triangles = [];
	for (let i = 0; i < around; i++)
		for (let j = 0; j < tube; j++) {
			const a = (2 * Math.PI * i) / around, b = (2 * Math.PI * j) / tube, rho = R + r * Math.cos(b);
			vertices.push([centre[0] + rho * Math.cos(a), centre[1] + r * Math.sin(b), centre[2] + rho * Math.sin(a)]);
		}
	const at = (i, j) => (i % around) * tube + (j % tube);
	for (let i = 0; i < around; i++)
		for (let j = 0; j < tube; j++) triangles.push(at(i, j), at(i, j + 1), at(i + 1, j + 1), at(i, j), at(i + 1, j + 1), at(i + 1, j));
	return { vertices, triangles };
}
// a funnel: an open cone round the vertical through (0, 0), from radius rTop at
// height yTop down to rNeck at yNeck, as opencloth::FunnelMesh (#64)
export function funnelMesh(rTop, yTop, rNeck, yNeck, around = 48, rings = 6) {
	const vertices = [], triangles = [];
	for (let k = 0; k <= rings; k++) {
		const t = k / rings, r = rTop + t * (rNeck - rTop), y = yTop + t * (yNeck - yTop);
		for (let a = 0; a < around; a++) {
			const angle = (2 * Math.PI * a) / around;
			vertices.push([r * Math.cos(angle), y, r * Math.sin(angle)]);
		}
	}
	for (let k = 0; k < rings; k++)
		for (let a = 0; a < around; a++) {
			const i0 = k * around + a, i1 = k * around + ((a + 1) % around), j0 = i0 + around, j1 = i1 + around;
			triangles.push(i0, i1, j0, i1, j1, j0);		// counter-clockwise seen from outside the cone
		}
	return { vertices, triangles };
}
export function appendMesh(a, b) {
	const off = a.vertices.length;
	return { vertices: [...a.vertices, ...b.vertices], triangles: [...a.triangles, ...b.triangles.map((v) => v + off)] };
}
// the point of triangle (a, b, c) closest to p
export function closestPointOnTriangle(p, a, b, c) {
	const w = closestOnTriangle(p, a, b, c);
	return [w[0] * a[0] + w[1] * b[0] + w[2] * c[0], w[0] * a[1] + w[1] * b[1] + w[2] * c[1], w[0] * a[2] + w[1] * b[2] + w[2] * c[2]];
}
// t in [0, 1] where the segment p-q crosses triangle (a, b, c), or -1 (Moller and Trumbore)
export function segmentTriangle(p, q, a, b, c) {
	const d = sub(q, p), e1 = sub(b, a), e2 = sub(c, a), h = cross(d, e2), det = dot(e1, h);
	if (Math.abs(det) < 1e-20) return -1;
	const f = 1 / det, s = sub(p, a), u = f * dot(s, h);
	if (u < 0 || u > 1) return -1;
	const qv = cross(s, e1), v = f * dot(d, qv);
	if (v < 0 || u + v > 1) return -1;
	const t = f * dot(e2, qv);
	return t >= 0 && t <= 1 ? t : -1;
}
const boxDistance = (B, o, p) => {
	const dx = p[0] < B[o] ? B[o] - p[0] : p[0] > B[o + 3] ? p[0] - B[o + 3] : 0;
	const dy = p[1] < B[o + 1] ? B[o + 1] - p[1] : p[1] > B[o + 4] ? p[1] - B[o + 4] : 0;
	const dz = p[2] < B[o + 2] ? B[o + 2] - p[2] : p[2] > B[o + 5] ? p[2] - B[o + 5] : 0;
	return Math.sqrt(dx * dx + dy * dy + dz * dz);
};
// the nearest primitive to p (Bvh.nearest): distance(primitive) its distance;
// returns { primitive, distance } (primitive -1 if none nearer than 'best')
Bvh.prototype.nearest = function (p, distance, best = Infinity) {
	let found = -1;
	if (!this.count) return { primitive: -1, distance: best };
	const stack = [0];
	while (stack.length) {
		const k = stack.pop();
		if (boxDistance(this.box, 6 * k, p) >= best) continue;
		if (this.primitive[k] >= 0) {
			const d = distance(this.primitive[k]);
			if (d < best) { best = d; found = this.primitive[k]; }
			continue;
		}
		const l = this.left[k], r = this.right[k];
		if (boxDistance(this.box, 6 * l, p) < boxDistance(this.box, 6 * r, p)) stack.push(r, l); else stack.push(l, r);
	}
	return { primitive: found, distance: best };
};

function obstacleContact(i, n, q, thickness, distance, friction) {
	const c = makeContact();
	c.count = 1; c.i[0] = i; c.w[0] = 1;
	c.n = n;
	c.target = [q[0] + thickness * n[0], q[1] + thickness * n[1], q[2] + thickness * n[2]];
	c.distance = distance;
	c.friction = friction;
	return c;
}

// A BVH over a mesh's triangles. collide(i, x0, x1, ...): the particle moving
// from x0 to x1 gets a contact if it ends closer than the thickness or its
// path crossed a triangle (the normal to the side it came from); open meshes too.
export class MeshCollider {
	build(mesh) {
		this.mesh = mesh;
		const V = mesh.vertices, T = mesh.triangles, nt = T.length / 3;
		const boxes = new Float64Array(6 * nt);
		this.normals = [];
		for (let t = 0; t < nt; t++) {
			const a = V[T[3 * t]], b = V[T[3 * t + 1]], c = V[T[3 * t + 2]];
			emptyBox(boxes, 6 * t);
			for (const v of [a, b, c]) addPoint(boxes, 6 * t, v[0], v[1], v[2]);
			const n = cross(sub(b, a), sub(c, a)), l = length(n);
			this.normals.push(l > 0 ? scale(n, 1 / l) : [0, 1, 0]);
		}
		this.tree = new Bvh();
		this.tree.build(boxes, nt);
		this.query = new Float64Array(6);
	}
	corners(t) { const V = this.mesh.vertices, T = this.mesh.triangles; return [V[T[3 * t]], V[T[3 * t + 1]], V[T[3 * t + 2]]]; }
	collide(i, x0, x1, thickness, friction) {
		const Q = this.query;
		emptyBox(Q, 0);
		addPoint(Q, 0, ...x0);
		addPoint(Q, 0, ...x1);
		for (let k = 0; k < 3; k++) { Q[k] -= thickness; Q[k + 3] += thickness; }
		let first = 2, crossed = -1, nearest = thickness, nearT = -1, nearQ = null;
		this.tree.query(Q, 0, (t) => {
			const [a, b, c] = this.corners(t);
			const s = segmentTriangle(x0, x1, a, b, c);
			if (s >= 0 && s < first) { first = s; crossed = t; }
			const q = closestPointOnTriangle(x1, a, b, c), d = length(sub(x1, q));
			if (d < nearest) { nearest = d; nearT = t; nearQ = q; }
		});
		if (crossed < 0 && nearT < 0) return null;
		if (crossed >= 0) {		// through the surface: back to the side it came from
			const [a, b, c] = this.corners(crossed);
			let n = this.normals[crossed];
			if (dot(n, sub(x0, a)) < 0) n = scale(n, -1);
			const q = closestPointOnTriangle(x1, a, b, c);
			return obstacleContact(i, n, q, thickness, -length(sub(x1, q)) - thickness, friction);
		}
		const d = sub(x1, nearQ);
		let n;
		if (nearest > 1e-6 * thickness) n = scale(d, 1 / nearest);
		else { n = this.normals[nearT]; if (dot(n, sub(x0, nearQ)) < 0) n = scale(n, -1); }
		return obstacleContact(i, n, nearQ, thickness, nearest - thickness, friction);
	}
	// every particle's contact (X0, X1: vec arrays; skip: inverse masses, held particles skipped)
	findContacts(X0, X1, n, thickness, friction, out, invMass = null) {
		for (let i = 0; i < n; i++) {
			if (invMass && invMass[i] <= 0) continue;
			const c = this.collide(i, at(X0, i), at(X1, i), thickness, friction);
			if (c) out.push(c);
		}
		return out;
	}
}

// distance functions, negative inside
export const boxSdf = (p, centre, half) => {
	const d = [0, 1, 2].map((k) => Math.abs(p[k] - centre[k]) - half[k]);
	return Math.hypot(Math.max(d[0], 0), Math.max(d[1], 0), Math.max(d[2], 0)) + Math.min(Math.max(d[0], d[1], d[2]), 0);
};
export const torusSdf = (p, centre, R, r) => {
	const x = p[0] - centre[0], y = p[1] - centre[1], z = p[2] - centre[2], ring = Math.sqrt(x * x + z * z) - R;
	return Math.sqrt(ring * ring + y * y) - r;
};
export const sphereSdf = (p, centre, radius) => length(sub(p, centre)) - radius;

// signed distances on a grid, trilinear in between: from a distance function
// over bounds { lo, hi }, or from a closed mesh (nearest triangle, sign from a
// ray's crossings)
export class SdfCollider {
	build(distance, bounds, cell) {
		this.cell = cell;
		this.origin = bounds.lo.slice();
		const size = sub(bounds.hi, bounds.lo);
		this.nx = Math.max(2, Math.ceil(size[0] / cell) + 1);
		this.ny = Math.max(2, Math.ceil(size[1] / cell) + 1);
		this.nz = Math.max(2, Math.ceil(size[2] / cell) + 1);
		this.values = new Float64Array(this.nx * this.ny * this.nz);
		let k = 0;
		for (let z = 0; z < this.nz; z++)
			for (let y = 0; y < this.ny; y++)
				for (let x = 0; x < this.nx; x++) this.values[k++] = distance([this.origin[0] + cell * x, this.origin[1] + cell * y, this.origin[2] + cell * z]);
	}
	buildFromMesh(mesh, cell, margin) {
		const collider = new MeshCollider();
		collider.build(mesh);
		const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
		for (const v of mesh.vertices) for (let k = 0; k < 3; k++) { lo[k] = Math.min(lo[k], v[k] - margin); hi[k] = Math.max(hi[k], v[k] + margin); }
		const dir = (() => { const d = [1, 0.00131, 0.00277], l = length(d); return scale(d, 1 / l); })();		// off the axes
		const reach = 2 * length(sub(hi, lo)), ray = new Float64Array(6);
		this.build((p) => {
			const best = collider.tree.nearest(p, (t) => { const [a, b, c] = collider.corners(t); return length(sub(p, closestPointOnTriangle(p, a, b, c))); }).distance;
			const end = add(p, scale(dir, reach));
			emptyBox(ray, 0); addPoint(ray, 0, ...p); addPoint(ray, 0, ...end);
			let crossings = 0;
			collider.tree.query(ray, 0, (t) => { const [a, b, c] = collider.corners(t); if (segmentTriangle(p, end, a, b, c) >= 0) crossings++; });
			return crossings % 2 ? -best : best;
		}, { lo, hi }, cell);
	}
	value(i, j, k) { return this.values[(k * this.ny + j) * this.nx + i]; }
	distance(p) {
		const g = [0, 1, 2].map((k) => (p[k] - this.origin[k]) / this.cell), h = [this.nx - 1, this.ny - 1, this.nz - 1];
		const c = g.map((v, k) => Math.min(Math.max(v, 0), h[k]));
		const away = this.cell * length(sub(g, c));
		const i = Math.min(Math.floor(c[0]), this.nx - 2), j = Math.min(Math.floor(c[1]), this.ny - 2), k = Math.min(Math.floor(c[2]), this.nz - 2);
		const fx = c[0] - i, fy = c[1] - j, fz = c[2] - k, L = (a, b, t) => a + (b - a) * t;
		const c00 = L(this.value(i, j, k), this.value(i + 1, j, k), fx), c10 = L(this.value(i, j + 1, k), this.value(i + 1, j + 1, k), fx);
		const c01 = L(this.value(i, j, k + 1), this.value(i + 1, j, k + 1), fx), c11 = L(this.value(i, j + 1, k + 1), this.value(i + 1, j + 1, k + 1), fx);
		return L(L(c00, c10, fy), L(c01, c11, fy), fz) + away;
	}
	normal(p) {
		const h = 0.5 * this.cell, d = (dx, dy, dz) => this.distance([p[0] + dx, p[1] + dy, p[2] + dz]);
		const g = [d(h, 0, 0) - d(-h, 0, 0), d(0, h, 0) - d(0, -h, 0), d(0, 0, h) - d(0, 0, -h)], l = length(g);
		return l > 1e-12 ? scale(g, 1 / l) : [0, 1, 0];
	}
	collide(i, x, thickness, friction) {
		const phi = this.distance(x);
		if (!(phi < thickness)) return null;
		const n = this.normal(x);
		return obstacleContact(i, n, sub(x, scale(n, phi)), thickness, phi - thickness, friction);
	}
	findContacts(X, n, thickness, friction, out, invMass = null) {
		for (let i = 0; i < n; i++) {
			if (invMass && invMass[i] <= 0) continue;
			const c = this.collide(i, at(X, i), thickness, friction);
			if (c) out.push(c);
		}
		return out;
	}
}

// the Statistics panel's stages (profile.js), with the C++ core's names
profileMethods(SelfCollision, { detect: 'SelfCollision::Detect', gather: 'SelfCollision::Gather', resolve: 'SelfCollision::Resolve' });
profileMethods(CollisionPass, { predict: 'CollisionPass::Predict' });
profileMethods(OgcContactEnergy, { project: 'OgcContactEnergy::Project' });
