// Last modified: 15 December 2026
// cloth.js: mass-spring cloth (semi-implicit Euler), simulation only, no rendering.
//
// Particle i is vertex i of a THREE.PlaneGeometry with numX x numY segments:
// row iy, column ix -> i = iy * (numX + 1) + ix. The simulation writes straight
// into the geometry's position array, so nothing has to be copied for drawing.
//
// Units are SI: metres, kilograms, seconds, newtons.

export class Cloth {
	constructor(positions, numX, numY, size, options = {}) {
		this.x = positions;					// Float32Array (x, y, z per particle), shared with the geometry
		this.x0 = positions.slice();		// rest pose, for reset()
		this.numX = numX;
		this.numY = numY;
		this.size = size;					// the cloth is size x size metres
		this.count = (numX + 1) * (numY + 1);
		this.v = new Float32Array(3 * this.count);	// velocities
		this.f = new Float32Array(3 * this.count);	// forces

		this.gsm = options.gsm ?? 200;			// fabric weight in grams per square metre
		this.gravity = options.gravity ?? -9.81;	// m/s^2
		this.airDamping = options.airDamping ?? 1.25;	// air drag per kg (1/s)
		this.substeps = options.substeps ?? 24;	// semi-implicit Euler needs small steps
		this.stiffness = { struct: 500, shear: 500, bend: 600 };	// N/m
		this.damping = { struct: 0.25, shear: 0.25, bend: 0.25 };	// N*s/m along each spring

		// the two corners of the first row are pinned
		this.pinned = new Uint8Array(this.count);
		this.pinned[0] = 1;
		this.pinned[numX] = 1;

		// mouse spring: pulls particle mouse.index towards mouse.target
		this.mouse = { index: -1, target: [0, 0, 0], ks: 200, kd: 1, maxForce: 100 };

		this.computeMasses();
		this.buildSprings();
	}

	index(ix, iy) {
		return iy * (this.numX + 1) + ix;
	}

	// Lumped masses: every quad gives a quarter of its mass to each of its four
	// corners, so an interior particle carries one quad, an edge particle half
	// and a corner a quarter. Together they weigh gsm/1000 * size^2 kg.
	computeMasses() {
		const quadMass = this.gsm / 1000 * (this.size / this.numX) * (this.size / this.numY);
		this.m = new Float32Array(this.count);
		for (let iy = 0; iy < this.numY; iy++) {
			for (let ix = 0; ix < this.numX; ix++) {
				const i0 = this.index(ix, iy);
				for (const i of [i0, i0 + 1, i0 + this.numX + 1, i0 + this.numX + 2])
					this.m[i] += 0.25 * quadMass;
			}
		}
	}

	buildSprings() {
		const list = [];
		const add = (a, b, type) => list.push([a, b, type]);
		const nx = this.numX, ny = this.numY;
		for (let iy = 0; iy <= ny; iy++) {
			for (let ix = 0; ix <= nx; ix++) {
				const i = this.index(ix, iy);
				if (ix < nx) add(i, i + 1, 'struct');						// horizontal
				if (iy < ny) add(i, i + nx + 1, 'struct');				// vertical
				if (ix < nx && iy < ny) {
					add(i, i + nx + 2, 'shear');							// diagonals
					add(i + 1, i + nx + 1, 'shear');
				}
				if (ix < nx - 1) add(i, i + 2, 'bend');					// skip one particle
				if (iy < ny - 1) add(i, i + 2 * (nx + 1), 'bend');
			}
		}
		const n = list.length;
		this.springs = {
			count: n,
			a: new Int32Array(n), b: new Int32Array(n),
			rest: new Float32Array(n), ks: new Float32Array(n), kd: new Float32Array(n),
		};
		const s = this.springs, x = this.x;
		list.forEach(([a, b, type], k) => {
			s.a[k] = a; s.b[k] = b;
			s.rest[k] = Math.hypot(x[3 * a] - x[3 * b], x[3 * a + 1] - x[3 * b + 1], x[3 * a + 2] - x[3 * b + 2]);
			s.ks[k] = this.stiffness[type];
			s.kd[k] = this.damping[type];
		});
	}

	computeForces() {
		const { x, v, f, m } = this;
		for (let i = 0; i < this.count; i++) {
			const k = 3 * i;
			f[k]     = -this.airDamping * m[i] * v[k];
			f[k + 1] = -this.airDamping * m[i] * v[k + 1] + this.gravity * m[i];	// gravity is an acceleration: weight = m*g
			f[k + 2] = -this.airDamping * m[i] * v[k + 2];
		}

		const s = this.springs;
		for (let k = 0; k < s.count; k++) {
			const a = 3 * s.a[k], b = 3 * s.b[k];
			const dx = x[a] - x[b], dy = x[a + 1] - x[b + 1], dz = x[a + 2] - x[b + 2];
			const len = Math.hypot(dx, dy, dz);
			if (len < 1e-9) continue;
			const nx = dx / len, ny = dy / len, nz = dz / len;
			const stretchRate = (v[a] - v[b]) * nx + (v[a + 1] - v[b + 1]) * ny + (v[a + 2] - v[b + 2]) * nz;
			const t = -s.ks[k] * (len - s.rest[k]) - s.kd[k] * stretchRate;	// Hooke + damping along the spring
			f[a] += t * nx; f[a + 1] += t * ny; f[a + 2] += t * nz;
			f[b] -= t * nx; f[b + 1] -= t * ny; f[b + 2] -= t * nz;
		}

		// mouse spring: zero rest length, damped, force limited to maxForce
		const ms = this.mouse;
		if (ms.index >= 0) {
			const p = 3 * ms.index;
			const dx = x[p] - ms.target[0], dy = x[p + 1] - ms.target[1], dz = x[p + 2] - ms.target[2];
			const len = Math.hypot(dx, dy, dz);
			if (len > 1e-6) {
				const nx = dx / len, ny = dy / len, nz = dz / len;
				const stretch = Math.min(len, ms.maxForce / ms.ks);
				const t = -ms.ks * stretch - ms.kd * (v[p] * nx + v[p + 1] * ny + v[p + 2] * nz);
				f[p] += t * nx; f[p + 1] += t * ny; f[p + 2] += t * nz;
			}
		}
	}

	// semi-implicit (symplectic) Euler: new velocity first, then move with it
	integrate(h) {
		const { x, v, f, m, pinned } = this;
		for (let i = 0; i < this.count; i++) {
			if (pinned[i]) continue;
			const k = 3 * i;
			for (let c = 0; c < 3; c++) {
				v[k + c] += f[k + c] * (h / m[i]);
				x[k + c] += v[k + c] * h;
			}
			if (x[k + 1] < 0) {			// ground
				x[k + 1] = 0;
				if (v[k + 1] < 0) v[k + 1] = 0;
			}
		}
	}

	// advances the cloth by dt seconds
	step(dt) {
		const h = dt / this.substeps;
		for (let s = 0; s < this.substeps; s++) {
			this.computeForces();
			this.integrate(h);
		}
	}

	reset() {
		this.x.set(this.x0);
		this.v.fill(0);
		this.mouse.index = -1;
	}
}
