// Last modified: 29 December 2026
// ogc_lists.mjs (#91, #96): what the in-solver contacts' search keeps, measured
// on scene 5's layers with CPU XPBD and OGC's contact model. After 'frames'
// frames (node ogc_lists.mjs [frames], default 30), the pairs within twice
// the thickness of the positions then, three ways: the proximity tests (the
// search before #91), OGC's exact sets, and OGC's sets with the edge slack
// (OGC_EDGE_SLACK times the thickness, what the search keeps now): how many,
// the most on one particle, how many particles have more than the lists hold
// (63 on the desktop, 31 in the web app), and how many of the OGC contacts a
// substep later (within the thickness) each misses. A diagnostic, not a
// test; Self-Collision on the GPU in the wiki has its numbers.
import { ClothMethod, Xpbd } from './methods.js';
import { OGC_EDGE_SLACK } from './collision.js';

const frames = +process.argv[2] || 30;
ClothMethod.scene.setup = 5;
Object.assign(ClothMethod.collision, { self: true, ccd: true, ogc: true });
const m = new Xpbd();
m.init();
for (let f = 0; f < frames; f++) m.step(1 / 60);
const p = m.particles, n = p.n, r = ClothMethod.collision.thickness, self = m.pass.self;
const snap = () => ({ x: Float64Array.from(p.x), y: Float64Array.from(p.y), z: Float64Array.from(p.z) });
const key = (c) => c.i.join(',');
const X = snap();
const lists = (ogc, slack) => {
	Object.assign(self, { thickness: r, ogc, ogcEdgeSlack: slack });
	self.gather(X, X, r);		// within 2r
	return self.gathered.map((c) => c.i.slice());
};
const ways = [['the proximity tests', lists(false, 0)], ['OGC exact', lists(true, 0)], [`OGC, edge slack ${OGC_EDGE_SLACK} r`, lists(true, OGC_EDGE_SLACK * r)]];
// a substep later: the OGC contacts within r
const keep = m.substeps;
m.substeps = 1;
m.step(1 / (60 * keep));
m.substeps = keep;
const Y = snap();
Object.assign(self, { thickness: r, ogc: true, ogcEdgeSlack: 0 });
self.gather(Y, Y, r / 2);
const later = self.gathered.map(key);
console.log(`scene 5 after ${frames} frames (${(frames / 60).toFixed(2)} s); ${later.length} OGC contacts a substep later`);
for (const [name, pairs] of ways) {
	const count = new Int32Array(n), set = new Set(pairs.map((i) => i.join(',')));
	for (const i of pairs) for (const k of i) count[k]++;
	const most = count.reduce((a, b) => Math.max(a, b), 0), over = (c) => count.filter((v) => v > c).length;
	console.log(`  ${name}: ${pairs.length} pairs, at most ${most} on a particle, ${over(63)} over 63, ${over(31)} over 31; misses ${later.filter((k) => !set.has(k)).length}`);
}
