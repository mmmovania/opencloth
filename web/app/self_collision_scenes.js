// Last modified: 30 December 2026
// self_collision_scenes.js: the scenes of the C++ demo demos/self_collision
// for the web (#50), and the four contact benchmark scenes (#64, as
// opencloth/contact_scenes.h, which the C++ app runs with every method),
// without rendering (WebGLOpenClothSelfCollision.js draws
// them; Node.js can step them for tests). PBD with self-collision on
// collision.js, as the C++ demo steps it; every substep:
// 1. PBD predicts the positions, and SelfCollision.gather() finds the pairs of
//    cloth closer than twice the thickness.
// 2. Ten iterations of the constraints, the ground and the obstacles (a
//    sphere, the demos' ellipsoid, capsules) and the gathered pairs kept
//    apart, all together, so that layers of cloth stack up.
// 3. Coulomb friction with the ground, the obstacles (whose surfaces may move)
//    and between the gathered pairs.
// 4. SelfCollision.resolve() checks the motion from where the particles were
//    to where PBD put them: pairs meeting on the way are pushed apart, and
//    what still crosses goes back (the fail-safe).
import * as core from './core.js';
import * as collision from './collision.js';

export const SCENES = [
	'a falling ribbon', 'a cloth on a spinning sphere', 'ten sheets', 'a cloth on another', 'a twisting ribbon',
	'a ribbon twisted tight between two cylinders', 'a cylinder winds up a ribbon sling', 'the cloth on the ellipsoid (drag it)',
	'a cloth on a table (triangle mesh)', 'a cloth on a torus (signed distance field)',
	'benchmark 1: drape on a sphere', 'benchmark 2: cloth on a rotating sphere', 'benchmark 3: twisted cloth',
	'benchmark 4: cloth through a funnel', 'benchmark 5: layers on a rotating sphere',
];

// v turned by a about the vertical through the origin
const turnAboutY = (v, a) => {
	const c = Math.cos(a), n = Math.sin(a);
	return [c * v[0] + n * v[2], v[1], -n * v[0] + c * v[2]];
};
const at = (p, i) => [p.x[i], p.y[i], p.z[i]];
const put = (q, i, v) => { q.x[i] = v[0]; q.y[i] = v[1]; q.z[i] = v[2]; };

// a square sheet, level, centred on 'centre', turned by 'turn' about the vertical
function sheet(quads, size, centre, turn = 0) {
	const c = Math.cos(turn), n = Math.sin(turn), h = size / 2;
	return core.makeGrid({ nx: quads, ny: quads, sizeU: size, sizeV: size,
		origin: [centre[0] - h * (c - n), centre[1], centre[2] - h * (n + c)], axisU: [c, 0, n], axisV: [-n, 0, c] });
}
// a ribbon hanging down from 'top' (its middle), 'width' wide and 'length' long
function ribbon(across, along, width, length, top, down = [0, -1, 0]) {
	return core.makeGrid({ nx: across, ny: along, sizeU: width, sizeV: length, origin: [top[0] - width / 2, top[1], top[2]], axisU: [1, 0, 0], axisV: down });
}
function paint(s, from, r, g, b) {
	const n = s.cloth.particles.n, c = new Float32Array(3 * n);
	if (s.colors) c.set(s.colors.subarray(0, Math.min(s.colors.length, 3 * n)));
	for (let i = from; i < n; i++) { c[3 * i] = r; c[3 * i + 1] = g; c[3 * i + 2] = b; }
	s.colors = c;
}

// the demos' ellipsoid (as methods.js): a unit sphere moved to (0, 2, 0),
// turned 45 degrees about x and flattened to half its depth
function demoEllipsoid() {
	const c = Math.cos(Math.PI / 4), s = Math.sin(Math.PI / 4);
	return { transform: [1, 0, 0, 0, 0, c, s, 0, 0, -s * 0.5, c * 0.5, 0, 0, 2, 0, 1],
		inverse: [1, 0, 0, 0, 0, c, -2 * s, 0, 0, s, 2 * c, 0, 0, -2 * c, 4 * s, 1] };
}

// The contact benchmark scenes (#64), 1 to 5, as opencloth::MakeContactScene
// with 20 quads: the same cloths, obstacles, friction and motions, here
// stepped by this page's PBD with self-collision. The cloth keeps 2 cm off
// the sphere and the funnel; the ground has the scene's friction.
function benchmark(s, kind) {
	const quads = 20;
	// the cloth softer than the demos' (opencloth::ContactScene::Soften): PBD's
	// bending 0.5 times bend_scale 0.001 (its shear constraints are its stretch ones)
	Object.assign(s, { benchmark: kind, keepOff: 0.02, shapeMargin: 0.02, kBend: 0.5 * 0.001 });
	if (kind === 1) {
		// a 2 m cloth falls onto a sphere of 0.5 m radius and settles round it
		s.cloth = sheet(quads, 2, [0, 1.7, 0]);
		Object.assign(s, { obstacle: 2, centre: [0, 1, 0], radius: 0.5, friction: 0.3, duration: 5, target: [0, 0.8, 0], distance: 4.2, yaw: 30, pitch: 25 });
	} else if (kind === 2) {
		// a 2 m cloth on a sphere of 0.5 m radius resting on the ground, which
		// spins up after 1.5 s; the sphere grips (0.8), the ground lets it slide (0.3)
		s.cloth = sheet(quads, 2, [0, 1.2, 0]);
		const spin = 3, from = 1.5;
		s.spinAt = (t) => (t <= from ? 0 : spin * Math.min(t - from, 1));		// up to speed over a second
		s.angleAt = (t) => (t <= from ? 0 : t < from + 1 ? (spin * (t - from) ** 2) / 2 : spin * (t - from - 0.5));
		Object.assign(s, { obstacle: 2, centre: [0, 0.5, 0], radius: 0.5, friction: 0.8, groundFriction: 0.3, duration: 8, target: [0, 0.5, 0], distance: 4.2, yaw: 30, pitch: 35 });
	} else if (kind === 3) {
		// a ribbon 1 m long and 25 cm wide held at its ends, which turn the
		// opposite ways about its length where they are (half a turn each in 8 s:
		// a full turn between them)
		const along = 2 * quads, across = quads / 2, row = along + 1, twist = Math.PI / 8;
		s.cloth = core.makeGrid({ nx: along, ny: across, sizeU: 1, sizeV: 0.25, origin: [-0.5, 1.5, -0.125], axisU: [1, 0, 0], axisV: [0, 0, 1] });
		const held = [], start = [];
		for (let j = 0; j <= across; j++)
			for (const i of [0, along]) {
				const k = j * row + i;
				core.pin(s.cloth, k);
				held.push(k);
				start.push(at(s.cloth.particles, k));
			}
		s.animate = (sc, q, time) => held.forEach((k, m) => {
			const [x, y, z] = start[m], side = x < 0 ? -1 : 1, a = side * twist * time, c = Math.cos(a), n = Math.sin(a), dy = y - 1.5;
			put(q, k, [x, 1.5 + c * dy - n * z, c * z + n * dy]);
		});
		Object.assign(s, { twoTone: true, back: [0.93, 0.85, 0.7], friction: 0.3, duration: 8, target: [0, 1.3, 0], distance: 1.8, yaw: 25, pitch: 20 });
	} else if (kind === 5) {
		// three 2 m cloths, each turned 15 degrees from the one below and 6 cm
		// above it, onto scene 2's sphere, which spins up after 1.5 s
		const colors = [[0.86, 0.32, 0.3], [0.3, 0.55, 0.86], [0.93, 0.72, 0.25]];
		for (let k = 0; k < 3; k++) {
			const piece = sheet(quads, 2, [0, 1.2 + 0.06 * k, 0], (Math.PI / 12) * k), from = s.cloth ? s.cloth.particles.n : 0;
			s.cloth = s.cloth ? core.appendCloth(s.cloth, piece) : piece;
			paint(s, from, ...colors[k]);
		}
		const spin = 3, from = 1.5;
		s.spinAt = (t) => (t <= from ? 0 : spin * Math.min(t - from, 1));
		s.angleAt = (t) => (t <= from ? 0 : t < from + 1 ? (spin * (t - from) ** 2) / 2 : spin * (t - from - 0.5));
		Object.assign(s, { obstacle: 2, centre: [0, 0.5, 0], radius: 0.5, friction: 0.8, groundFriction: 0.3, duration: 8, layers: 3, target: [0, 0.5, 0], distance: 4.2, yaw: 30, pitch: 35 });
	} else {
		// a 1 m cloth falls flat into a funnel (1.6 m across, its neck 50 cm),
		// nothing held: it slides down the wall and through the neck
		s.shape = collision.funnelMesh(0.8, 1.6, 0.25, 0.7);
		s.meshCollider = new collision.MeshCollider();
		s.meshCollider.build(s.shape);
		s.cloth = sheet(quads, 1, [0, 2, 0]);
		Object.assign(s, { friction: 0.1, duration: 7, neck: 0.7, target: [0, 1, 0], distance: 3.6, yaw: 30, pitch: 40 });
	}
	if (s.groundFriction === undefined) s.groundFriction = s.friction;
	if (kind !== 5) paint(s, 0, ...[[0.86, 0.45, 0.25], [0.3, 0.55, 0.86], [0.86, 0.32, 0.3], [0.38, 0.74, 0.42]][kind - 1]);
}

// scene 1 to 10, as in demos/self_collision/main.cpp; 11 to 14, the
// benchmark scenes 1 to 5
// what stays across scenes and restarts: scene 6's tightness, how much
// longer than at rest the ribbon is when its turning stops
export const sceneSettings = { tight: 0.04 };

export function makeScene(number) {
	const s = {
		number, name: SCENES[number - 1], twoTone: false, back: [0.9, 0.5, 0.2], substeps: 2, kBend: 0.5, friction: 0, selfFriction: 0.3,
		obstacle: 0, centre: [0, 0, 0], radius: 1, spin: 0, rollers: [], animate: null,
		shape: null, meshCollider: null, sdf: null, shapeMargin: 0.01,		// a still shape (#30), and how far the cloth keeps off it
		target: [0, 1, 0], distance: 7, yaw: 30, pitch: 20,
	};
	if (number === 1) {
		// 8 m of ribbon, hanging from 8.4 m and let go in a loose helix (as the
		// 0.1 demo): it lands on its end and coils into a pile
		const along = 200;
		s.cloth = ribbon(4, along, 0.2, 8, [0, 8.4, 0]);
		const p = s.cloth.particles;
		for (let i = 0; i < p.n; i++) {
			const a = (2 * Math.PI * 1.5 * Math.floor(i / 5)) / along;
			p.x[i] += 0.3 * Math.sin(a);
			p.z[i] += 0.3 * Math.cos(a);
		}
		paint(s, 0, 0.92, 0.92, 0.97);
		Object.assign(s, { twoTone: true, substeps: 2, kBend: 0.3, target: [0, 0.15, 0], distance: 2.4, yaw: 30, pitch: 35 });
	} else if (number === 2) {
		// the ground holds the cloth's border while the spinning sphere, by
		// friction, winds its middle round into spiral folds
		s.cloth = sheet(36, 1.8, [0, 0.9, 0]);
		paint(s, 0, 0.9, 0.35, 0.3);
		Object.assign(s, { obstacle: 2, centre: [0, 0.4, 0], radius: 0.35, spin: 2.5, friction: 0.9, target: [0, 0.3, 0], distance: 3, pitch: 35 });
	} else if (number === 3) {
		// ten sheets, each turned by 9 degrees from the last, fall onto a sphere and the ground
		const colors = [[0.86, 0.32, 0.3], [0.3, 0.55, 0.86], [0.38, 0.74, 0.42], [0.93, 0.72, 0.25], [0.66, 0.44, 0.85],
			[0.3, 0.78, 0.76], [0.9, 0.5, 0.65], [0.6, 0.65, 0.35], [0.55, 0.57, 0.9], [0.85, 0.55, 0.3]];
		for (let k = 0; k < 10; k++) {
			const piece = sheet(12, 1.2, [0, 0.6 + 0.075 * k, 0], 0.157 * k);
			const from = s.cloth ? s.cloth.particles.n : 0;
			s.cloth = s.cloth ? core.appendCloth(s.cloth, piece) : piece;
			paint(s, from, ...colors[k]);
		}
		Object.assign(s, { obstacle: 2, centre: [0, 0.25, 0], radius: 0.3, friction: 0.6, selfFriction: 0.5, kBend: 0.02, substeps: 1,
			target: [0, 0.3, 0], distance: 3.9, pitch: 25 });
	} else if (number === 4) {
		// a sheet held at its corners; a smaller one, turned by 45 degrees, falls onto it
		const held = 16, row = held + 1;
		s.cloth = sheet(held, 1.2, [0, 1, 0]);
		for (const i of [0, held, held * row, held * row + held]) core.pin(s.cloth, i);
		paint(s, 0, 0.3, 0.55, 0.86);
		const from = s.cloth.particles.n;
		s.cloth = core.appendCloth(s.cloth, sheet(held, 0.4, [0, 1.3, 0], Math.PI / 4));
		paint(s, from, 0.93, 0.72, 0.25);
		Object.assign(s, { kBend: 0.2, target: [0, 0.75, 0], distance: 3.2, pitch: 25 });
	} else if (number === 5) {
		// a ribbon held at both ends in place: the top still, the bottom turned
		// round and round about the vertical, until the ribbon twists up
		const across = 3, along = 39, row = across + 1;
		s.cloth = ribbon(across, along, 0.18, 2.37, [0, 2.55, 0]);
		const turned = [], start = [];
		for (let i = 0; i < row; i++) {
			core.pin(s.cloth, i);			// the top row, held
			const b = along * row + i;		// the bottom row, turned
			core.pin(s.cloth, b);
			turned.push(b);
			start.push(at(s.cloth.particles, b));
		}
		const omega = 2.2;
		s.animate = (sc, q, time) => { turned.forEach((i, k) => put(q, i, turnAboutY(start[k], omega * time))); };
		paint(s, 0, 0.86, 0.32, 0.3);
		Object.assign(s, { twoTone: true, back: [0.93, 0.85, 0.7], selfFriction: 0.35, target: [0, 1.35, 0], distance: 3.4, pitch: 10 });
	} else if (number === 6) {
		// a ribbon held at its top and bottom by two cylinders (capsules) turning
		// the opposite ways about the vertical, in place: it winds into a braid
		// between them. As demos/self_collision scene 6: the ends held just off
		// the capsules (on their axes, the particles beside them were pushed out
		// every iteration and those quads stretched without bound); the ribbon
		// short and tight, its ends its length apart. With the ends fixed every
		// turn stretches it, so each substep the scene measures how much longer
		// than at rest the ribbon is (its edges along its length, on average),
		// and once that passes sceneSettings.tight (4 %) the turning eases to a
		// stop over half a second and stays stopped: the braid is tight. Two substeps
		const across = 13, along = 14, row = across + 1, top = 1.45, bottom = 0.36, width = 0.2, radius = 0.09;
		const off = 1.02 * radius + 0.005, length = (top - off) - (bottom + off), dv = length / along;
		s.cloth = ribbon(across, along, width, length, [0, top - off, 0]);
		const held = [], start = [], sense = [];
		for (let i = 0; i < row; i++)
			for (const j of [0, along]) {
				const k = j * row + i;
				core.pin(s.cloth, k);
				held.push(k);
				start.push(at(s.cloth.particles, k));
				sense.push(j === 0 ? 1 : -1);
			}
		const half = width / 2 + 0.04, omega = 2, ease = 0.5;
		for (const y of [top, bottom])
			s.rollers.push({ a: [-half, y, 0], b: [half, y, 0], radius, velocity: [0, 0, 0], pivot: [0, y, 0], spin: 0 });
		const t = { angle: 0, last: 0, tightAt: -1 };
		s.animate = (sc, q, time) => {
			if (time < t.last) Object.assign(t, { angle: 0, last: 0, tightAt: -1 });		// a restart
			// how tight: the edges along the ribbon, stretched on average, and the most any is
			let mean = 0, most = 0;
			for (let j = 0; j < along; j++)
				for (let i = 0; i <= across; i++) {
					const k = j * row + i, n = k + row;
					const e = Math.hypot(q.x[n] - q.x[k], q.y[n] - q.y[k], q.z[n] - q.z[k]) / dv - 1;
					mean += e;
					most = Math.max(most, e);
				}
			mean /= along * row;
			if (t.tightAt < 0 && mean > sceneSettings.tight) t.tightAt = time;
			let rate = omega * Math.min(1, time / ease);		// eased in, and out once tight
			if (t.tightAt >= 0) rate *= Math.max(0, 1 - (time - t.tightAt) / ease);
			t.angle += rate * Math.max(0, time - t.last);
			t.last = time;
			held.forEach((i, k) => put(q, i, turnAboutY(start[k], sense[k] * t.angle)));
			sc.rollers.forEach((r, k) => {
				const turn = (k === 0 ? 1 : -1) * t.angle, y = k === 0 ? top : bottom;
				r.a = turnAboutY([-half, y, 0], turn);
				r.b = turnAboutY([half, y, 0], turn);
				r.spin = (k === 0 ? 1 : -1) * rate;
				r.velocity = [0, 0, 0];
			});
			sc.status = `${(2 * t.angle / (2 * Math.PI)).toFixed(2)} turns, the ribbon ${(mean * 100).toFixed(1)} % longer ` +
				`(tight at ${(sceneSettings.tight * 100).toFixed(0)} %${t.tightAt >= 0 ? ': stopped' : ''}), an edge at most ${(most * 100).toFixed(0)} %`;
		};
		paint(s, 0, 0.9, 0.4, 0.38);
		Object.assign(s, { twoTone: true, back: [0.75, 0.25, 0.25], friction: 0.6, selfFriction: 0.4, substeps: 2,
			target: [0, 0.9, 0], distance: 2.4, pitch: 12 });
	} else if (number === 7) {
		// a ribbon hangs as a deep U from two anchors; a cylinder drops into the
		// sling, settles, then turns about the vertical, the band of ribbon under
		// it held, and winds the two strands round each other (a swing wound up);
		// the anchors move in to give slack
		const across = 11, along = 79, row = across + 1, spacing = 0.024, span = 1, top = 1.9, dip = 0.76;
		s.cloth = core.makeGrid({ nx: across, ny: along, sizeU: 1, sizeV: 1 });
		const p = s.cloth.particles;
		for (let j = 0; j <= along; j++)
			for (let i = 0; i < row; i++) {
				const u = j / along, k = j * row + i;
				p.x[k] = -span / 2 + span * u; p.y[k] = top - dip * Math.sin(Math.PI * u); p.z[k] = (i - across / 2) * spacing;
			}
		core.computeRestLengths(s.cloth);		// the U at rest
		const ends = [];
		for (let i = 0; i < row; i++)
			for (const j of [0, along]) { core.pin(s.cloth, j * row + i); ends.push(j * row + i); }
		const radius = 0.09, half = 0.3, dropFrom = 1.75, rest = 1.16;
		s.rollers.push({ a: [0, dropFrom, -half], b: [0, dropFrom, half], radius, velocity: [0, 0, 0], pivot: [0, 0, 0], spin: 0 });
		const w = { phase: 0, landed: 0, started: 0, band: [], bandStart: [] };
		const middle = Math.floor(along / 2), grip = 3, omega = 2, rise = 0.02, mostRise = 0.25, drawIn = 0.04, leastSpan = 0.36;
		s.animate = (sc, q, time) => {
			const c = sc.rollers[0], pd = sc.cloth.particles;
			if (w.phase === 0) {		// falling (scripted)
				let y = dropFrom - 4.9 * time * time;
				if (y <= rest) { y = rest; w.phase = 1; w.landed = time; }
				c.a = [0, y, -half]; c.b = [0, y, half];
				c.velocity = [0, y > rest ? -9.8 * time : 0, 0];
			} else if (w.phase === 1) {		// settling in the sling
				c.velocity = [0, 0, 0];
				if (time - w.landed > 0.5) {
					w.phase = 2;
					w.started = time;
					for (let j = middle - grip; j <= middle + grip; j++)
						for (let i = 0; i < row; i++) {
							const k = j * row + i;
							pd.invMass[k] = 0;
							w.band.push(k);
							w.bandStart.push(at(pd, k));
						}
				}
			} else {		// winding, about the vertical
				const t = time - w.started, a = omega * t, up = Math.min(rise * t, mostRise);
				w.band.forEach((k, m) => { const v = turnAboutY(w.bandStart[m], a); put(q, k, [v[0], v[1] + up, v[2]]); });
				const y = rest + up;
				c.a = turnAboutY([0, y, -half], a);
				c.b = turnAboutY([0, y, half], a);
				c.pivot = [0, y, 0];
				c.spin = omega;
				c.velocity = [0, rise * t < mostRise ? rise : 0, 0];
				const x = Math.max(span / 2 - drawIn * t, leastSpan / 2);
				for (const k of ends) put(q, k, [pd.x[k] < 0 ? -x : x, top, pd.z[k]]);
			}
		};
		paint(s, 0, 0.92, 0.42, 0.4);
		Object.assign(s, { twoTone: true, back: [0.7, 0.22, 0.22], friction: 0.9, selfFriction: 0.4, target: [0, 1.3, 0], distance: 2.8, pitch: 12 });
	} else if (number === 9) {
		// a cloth falls onto a table, a triangle mesh (its top and legs are boxes)
		const top = 0.75, w = 0.6, d = 0.4, leg = 0.03;
		let shape = collision.boxMesh([-w, top - 0.04, -d], [w, top, d]);
		for (const x of [-w + 0.05, w - 0.05 - 2 * leg])
			for (const z of [-d + 0.05, d - 0.05 - 2 * leg]) shape = collision.appendMesh(shape, collision.boxMesh([x, 0, z], [x + 2 * leg, top - 0.04, z + 2 * leg]));
		s.shape = shape;
		s.meshCollider = new collision.MeshCollider();
		s.meshCollider.build(shape);
		s.cloth = sheet(40, 2, [0, 1.1, 0], 0.35);
		paint(s, 0, 0.35, 0.62, 0.5);
		Object.assign(s, { shapeMargin: 0.025, friction: 0.5, target: [0, 0.55, 0], distance: 3.2, yaw: 35, pitch: 28 });
	} else if (number === 10) {
		// a cloth falls onto a torus, a signed distance field built from its mesh
		s.shape = collision.torusMesh([0, 0.25, 0], 0.45, 0.2, 64, 32);
		s.sdf = new collision.SdfCollider();
		s.sdf.buildFromMesh(s.shape, 0.02, 0.1);
		s.cloth = sheet(30, 1.2, [0, 0.8, 0], 0.2);
		paint(s, 0, 0.62, 0.45, 0.85);
		Object.assign(s, { shapeMargin: 0.015, friction: 0.4, target: [0, 0.3, 0], distance: 2.6, yaw: 30, pitch: 35 });
	} else if (number >= 11) {
		benchmark(s, number - 10);
	} else {
		// the 0.1 demos' cloth on the ellipsoid, to fold over by dragging
		s.cloth = core.makeGrid({ quads: 20, size: 4, origin: [-2, 5, 0] });
		core.pin(s.cloth, 0);
		core.pin(s.cloth, 20);
		paint(s, 0, 0.9, 0.5, 0.3);
		Object.assign(s, { obstacle: 1, ellipsoid: demoEllipsoid(), target: [0, 2.2, 0.8], distance: 10, yaw: 55, pitch: 18 });
	}
	return s;
}

// a sphere's contact: particle i at x inside radius r of the centre
function sphereContact(centre, r, i, x, friction) {
	const d = [x[0] - centre[0], x[1] - centre[1], x[2] - centre[2]], len = Math.hypot(...d);
	if (!(len < r) || len === 0) return null;
	const c = collision.makeContact(), n = d.map((v) => v / len);
	Object.assign(c, { count: 1, i: [i, -1, -1, -1], w: [1, 0, 0, 0], n, target: centre.map((v, k) => v + r * n[k]), distance: len - r, friction });
	return c;
}
// the velocity of a surface spinning at 'spin' rad/s about the vertical through 'pivot', at point t
const spinVelocity = (spin, pivot, t) => [spin * (t[2] - pivot[2]), 0, -spin * (t[0] - pivot[0])];

// A scene and its simulation: step() moves it on by 1/60 s
export class SelfCollisionDemo {
	constructor(number) {
		this.scene = makeScene(number);
		const s = this.scene;
		this.iterations = 10;
		this.solver = new core.PbdSolver();
		this.solver.iterations = this.iterations;		// the stiffness for 10 iterations...
		if (s.obstacle !== 1) this.solver.kDamp = 0;		// no global damping across separate pieces
		this.solver.init(s.cloth, 1, s.kBend);
		this.solver.iterations = 1;						// ...done one at a time, with the contacts in between
		this.self = new collision.SelfCollision();
		this.self.init(s.cloth);
		this.self.thickness = 0.01;
		this.self.maxCorrection = 0.02;
		this.groundFriction = s.groundFriction ?? 0.8;
		this.time = 0;
		this.mouse = { index: -1, target: [0, 0, 0], kPrime: core.iterationStiffness(0.5, this.iterations) };
		this.stats = { contacts: 0, passes: 0, frozen: 0 };
		this.stepMs = 0;
		this.resolveMs = 0;
	}

	// the obstacles' contacts of the particles at q (not the held ones); x0:
	// where they started the step (the table's mesh catches a path through it)
	obstacleContacts(q, invMass, x0) {
		const s = this.scene, out = [];
		if (s.meshCollider) s.meshCollider.findContacts(x0, q, q.x.length, s.shapeMargin, s.friction, out, invMass);
		if (s.sdf) s.sdf.findContacts(q, q.x.length, s.shapeMargin, s.friction, out, invMass);
		for (let i = 0; i < q.x.length; i++) {
			if (invMass[i] <= 0) continue;
			const x = [q.x[i], q.y[i], q.z[i]];
			if (x[1] < 0) {
				const c = collision.makeContact();
				Object.assign(c, { count: 1, i: [i, -1, -1, -1], w: [1, 0, 0, 0], n: [0, 1, 0], target: [x[0], 0, x[2]], distance: x[1], friction: this.groundFriction, ground: true });
				out.push(c);
				x[1] = 0;
			}
			if (s.obstacle === 2) {
				const keep = s.keepOff !== undefined ? s.radius + s.keepOff : 1.02 * s.radius;
				const c = sphereContact(s.centre, keep, i, x, s.friction);
				if (c) { c.velocity = spinVelocity(s.spinAt ? s.spinAt(this.time) : s.spin, s.centre, c.target); out.push(c); }
			}
			for (const r of s.rollers) {
				const c = collision.capsuleContact({ a: r.a, b: r.b, radius: 1.02 * r.radius }, i, x, s.friction);
				if (c) {
					const v = spinVelocity(r.spin, r.pivot, c.target);
					c.velocity = [r.velocity[0] + v[0], r.velocity[1] + v[1], r.velocity[2] + v[2]];
					out.push(c);
				}
			}
		}
		return out;
	}

	step(dt = 1 / 60) {
		const s = this.scene, p = s.cloth.particles, h = dt / s.substeps, t0 = performance.now();
		const xs = { x: p.x, y: p.y, z: p.z };
		this.resolveMs = 0;
		for (let sub = 0; sub < s.substeps; sub++) {
			this.time += h;
			this.solver.predict(p, h);
			const q = this.solver.predicted;
			if (s.animate) s.animate(s, q, this.time);		// held particles where they go, the rollers
			this.self.gather(xs, q, this.self.thickness);
			// the iterations; every particle that touched the ground or an obstacle
			// keeps its contact (with how far it was pushed, over all of them) for the friction
			const touching = new Map();
			for (let it = 0; it < this.iterations; it++) {
				this.solver.project(p, this.mouse, -1e30);
				for (const c of this.obstacleContacts(q, p.invMass, xs)) {
					collision.applyContactPosition(c, q, p.invMass);
					const key = 2 * c.i[0] + (c.ground ? 0 : 1), t = touching.get(key);
					if (t) c.distance += t.distance;
					touching.set(key, c);
				}
				if (s.obstacle === 1)
					core.collideEllipsoid(s.ellipsoid.transform, s.ellipsoid.inverse, q, p.n, () => {}, 1.02);
				this.self.applyGathered(q, p.invMass);
			}
			for (const c of touching.values()) collision.applyContactPositionFriction(c, xs, h, q);
			this.self.applyGatheredFriction(xs, s.selfFriction, q, p.invMass);
			const r0 = performance.now();
			this.stats = this.self.resolve(xs, q, p.invMass);
			this.resolveMs += performance.now() - r0;
			this.solver.finish(p, h);
		}
		this.stepMs = performance.now() - t0;
	}
}
