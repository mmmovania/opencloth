// Last modified: 22 December 2026
// test_ipc.mjs: the web app's incremental potential contact (ipc.js, #66),
// checked as core/tests/test_ipc.cpp checks the C++: a sheet falls onto the
// ground and rests above it; a sheet falls onto another and onto a sphere and
// never crosses; friction stops a sliding sheet after about v^2 / (2 mu g),
// and a spinning sphere turns a sheet draped on it; a sheet rests on a box
// mesh and on an ellipsoid; the thickness keeps two sheets apart. Run with
// Node.js 18 or later:
//
//   node web/app/test_ipc.mjs
//
// Exit code 1 if a check failed.
import * as core from './core.js';
import * as col from './collision.js';
import { IpcSolver } from './ipc.js';

let checks = 0, failed = 0;
function check(ok, what) {
	checks++;
	if (!ok) { failed++; console.log(`FAILED: ${what}`); } else console.log(`ok: ${what}`);
}
const h = 1 / 60;
const k = { ksStruct: 500, kdStruct: 0, ksShear: 5, kdShear: 0, ksBend: 0.6, kdBend: 0 };
// a level 1 m sheet of 8 x 8 quads at height y, shifted by (dx, dz); positions in double precision
function sheet(y, dx = 0, dz = 0) { return core.makeGrid({ nx: 8, ny: 8, sizeU: 1, sizeV: 1, origin: [-0.5 + dx, y, -0.5 + dz] }); }
function double(c) { const p = c.particles; for (const key of ['x', 'y', 'z', 'vx', 'vy', 'vz']) p[key] = Float64Array.from(p[key]); return c; }
const crossings = (ipc, p) => col.findIntersections(ipc.mesh, p).length;

// 1. a sheet dropped 5 cm onto the ground rests above it, Newton converging
{
	const c = double(sheet(0.05)), p = c.particles, ipc = new IpcSolver();
	ipc.ground = 0;
	ipc.init(c, core.makeSprings(c, k));
	let lowest = 1, converged = 0;
	for (let f = 0; f < 60; f++) {
		converged += ipc.step(p, h).converged ? 1 : 0;
		for (let i = 0; i < p.n; i++) lowest = Math.min(lowest, p.y[i]);
	}
	let speed = 0;
	for (let i = 0; i < p.n; i++) speed = Math.max(speed, Math.abs(p.vy[i]));
	check(lowest > 0 && lowest < ipc.dhat && speed < 0.05 && converged === 60, `ground: lowest ${lowest.toFixed(5)} m, resting at ${speed.toFixed(5)} m/s, ${converged} of 60 steps converged`);
}
// 2. a sheet onto another on the ground, 3. onto a sphere: no crossings, every contact apart
for (const onSphere of [false, true]) {
	let c = sheet(onSphere ? 0.6 : 0.002);
	if (!onSphere) c = core.appendCloth(c, sheet(0.3, 0.013, 0.017));
	double(c);
	const p = c.particles, ipc = new IpcSolver();
	ipc.ground = 0;
	if (onSphere) ipc.spheres.push({ centre: [0, 0.3, 0], radius: 0.25, omega: [0, 0, 0], friction: 0 });
	ipc.init(c, core.makeSprings(c, k));
	let most = 0, closest = 1, low = 1, newton = 0;
	for (let f = 0; f < 90; f++) {
		const s = ipc.step(p, h);
		newton = Math.max(newton, s.newton);
		if (s.contacts) closest = Math.min(closest, s.minDistance);
		most = Math.max(most, crossings(ipc, p));
		for (let i = 0; i < p.n; i++) {
			low = Math.min(low, p.y[i]);
			if (onSphere) low = Math.min(low, Math.hypot(p.x[i], p.y[i] - 0.3, p.z[i]) - 0.25);
		}
	}
	check(most === 0 && closest > 0 && low > 0, `${onSphere ? 'sphere' : 'two sheets'}: most crossings ${most}, closest contact ${closest.toFixed(6)} m, at most ${newton} Newton iterations`);
}
// 4. friction: a sheet sent sliding at 1 m/s stops after about 0.1 m at mu 0.5
for (const mu of [0, 0.5]) {
	const c = double(sheet(0.005)), p = c.particles, ipc = new IpcSolver();
	ipc.ground = 0;
	ipc.groundFriction = mu;
	ipc.init(c, core.makeSprings(c, k));
	for (let f = 0; f < 30; f++) ipc.step(p, h);
	for (let i = 0; i < p.n; i++) p.vx[i] = 1;
	const x0 = p.x[0];
	for (let f = 0; f < 60; f++) ipc.step(p, h);
	const slid = p.x[0] - x0;
	if (mu) check(slid > 0.05 && slid < 0.2 && Math.abs(p.vx[0]) < 0.05, `friction 0.5: slid ${slid.toFixed(3)} m (v^2 / (2 mu g) = 0.102 m), now ${p.vx[0].toFixed(3)} m/s`);
	else check(slid > 0.8, `no friction: slid ${slid.toFixed(3)} m in 1 s`);
}
// 5. a sphere spinning at 2 rad/s under a draped sheet turns its corner
{
	const c = double(sheet(0.56)), p = c.particles, ipc = new IpcSolver();
	ipc.spheres.push({ centre: [0, 0.3, 0], radius: 0.25, omega: [0, 0, 0], friction: 0.8 });
	ipc.init(c, core.makeSprings(c, k));
	for (let f = 0; f < 60; f++) ipc.step(p, h);
	const a0 = Math.atan2(p.z[0], p.x[0]);
	ipc.spheres[0].omega = [0, 2, 0];
	for (let f = 0; f < 60; f++) ipc.step(p, h);
	let turned = Math.atan2(p.z[0], p.x[0]) - a0;
	while (turned > Math.PI) turned -= 2 * Math.PI;
	while (turned < -Math.PI) turned += 2 * Math.PI;
	check(Math.abs(turned) > 0.5, `spinning sphere: the corner turned ${((-turned * 180) / Math.PI).toFixed(0)} degrees of the sphere's 115`);
}
// 6. a sheet onto a box (a triangle mesh) and 7. onto an ellipsoid: resting on it, never inside
for (const shape of ['box mesh', 'ellipsoid']) {
	const c = double(sheet(0.45)), p = c.particles, ipc = new IpcSolver();
	ipc.ground = 0;
	const box = col.boxMesh([-0.2, 0, -0.2], [0.2, 0.3, 0.2]);
	// world -> sphere space: x and z halved, centred at (0, 0.2, 0); radius 0.2
	const e = { inverse: [0.5, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0.5, 0, 0, -0.2, 0, 1], radius: 0.2, friction: 0 };
	if (shape === 'ellipsoid') ipc.ellipsoids.push(e);
	else ipc.setMesh(box, 0.3);
	ipc.init(c, core.makeSprings(c, k));
	let nearest = 1, most = 0;
	for (let f = 0; f < 90; f++) {
		ipc.step(p, h);
		most = Math.max(most, crossings(ipc, p));
		for (let i = 0; i < p.n; i++) {
			const x = [p.x[i], p.y[i], p.z[i]];
			let d;
			if (shape === 'ellipsoid') d = (Math.hypot(0.5 * x[0], x[1] - 0.2, 0.5 * x[2]) - 0.2) * 2;
			else {
				d = 1;
				for (let t = 0; t < box.triangles.length / 3; t++) {
					const q = col.closestPointOnTriangle(x, box.vertices[box.triangles[3 * t]], box.vertices[box.triangles[3 * t + 1]], box.vertices[box.triangles[3 * t + 2]]);
					d = Math.min(d, Math.hypot(x[0] - q[0], x[1] - q[1], x[2] - q[2]));
				}
				if (Math.abs(x[0]) < 0.2 && Math.abs(x[2]) < 0.2 && x[1] < 0.3) d = -d;
			}
			nearest = Math.min(nearest, d);
		}
	}
	let top = -1;
	for (let i = 0; i < p.n; i++) top = Math.max(top, p.y[i]);
	check(nearest > 0 && most === 0 && top > 0.3 && top < 0.45, `${shape}: nearest ${nearest.toFixed(5)} m, the cloth's top at ${top.toFixed(3)} m, most crossings ${most}`);
}
// 8. the thickness (C-IPC's offset): 2 cm keeps a sheet about 2.5 cm above another
{
	const c = double(core.appendCloth(sheet(0.002), sheet(0.3, 0.013, 0.017))), p = c.particles, ipc = new IpcSolver(), half = p.n / 2;
	ipc.ground = 0;
	ipc.thickness = 0.02;
	ipc.init(c, core.makeSprings(c, k));
	let gap = 1;
	for (let f = 0; f < 90; f++) {
		ipc.step(p, h);
		let low = 1, high = -1;
		for (let i = 0; i < half; i++) { high = Math.max(high, p.y[i]); low = Math.min(low, p.y[half + i]); }
		if (f > 60) gap = Math.min(gap, low - high);
	}
	check(gap > 0.019 && gap < 0.03, `thickness 2 cm: the upper sheet rests ${gap.toFixed(4)} m above the lower`);
}

console.log(`test_ipc: ${checks} checks, ${failed} failed`);
process.exit(failed ? 1 : 0);
