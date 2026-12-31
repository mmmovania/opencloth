// Last modified: 31 December 2026
// web/app/profile.js: the Statistics panel's stage times (the C++
// opencloth/profile.h's twin). A stage is timed between begin(name) and end()
// (or by a function wrapped with profiled()); stages begun inside another are
// nested one level deeper. Each frame's stages, in the order they first ran,
// with their times summed over the frame's steps; frameEnd() makes them the
// last frame's and updates each one's mean (exponential, over about 60
// frames). Off by default: the panel turns it on while its table is open.
//
// The GPU methods' passes are timed by the GPU (gpuPass(): a TIME_ELAPSED
// query round each pass, EXT_disjoint_timer_query_webgl2), summed under the
// pass's shader file; their results come a few frames late (the GPU runs
// behind), and go into the frame in which they arrive.

export const profile = {
	enabled: false,
	frame: [],			// this frame's stages: { name, depth, ms, mean }
	last: [],			// the last frame's
	open: [],			// the stages begun and not ended: { stage, start }
	means: new Map(),	// depth + name -> mean (ms)
	enable(on) {
		this.enabled = on;
		if (!on) this.clear();
	},
	stage(name, depth) {
		let s = this.frame.find((t) => t.depth === depth && t.name === name);
		if (!s) { s = { name, depth, ms: 0, mean: 0 }; this.frame.push(s); }
		return s;
	},
	begin(name) {
		if (!this.enabled) return;
		this.open.push({ stage: this.stage(name, this.open.length), start: performance.now() });
	},
	end() {
		if (!this.enabled) return;
		const o = this.open.pop();
		if (o) o.stage.ms += performance.now() - o.start;
	},
	// a time measured elsewhere (a GPU pass's), as a top-level stage
	add(name, ms) { if (this.enabled) this.stage(name, 0).ms += ms; },
	// the frame's end: 'steps' of the solver ran in it
	frameEnd(steps = 1) {
		gpuProfile.collect(steps);
		this.open = [];
		for (const s of this.frame) {
			const key = s.depth + s.name, m = this.means.get(key);
			s.mean = m === undefined ? s.ms : m + (s.ms - m) / 60;
			this.means.set(key, s.mean);
		}
		if (this.frame.length) this.last = this.frame;		// a frame without steps keeps the last one's
		this.frame = [];
	},
	clear() {
		this.frame = []; this.last = []; this.open = []; this.means.clear();
		gpuProfile.clear();
	},
};

// f, timed as the stage 'name' while profiling is on
export function profiled(name, f) {
	return function (...args) {
		if (!profile.enabled) return f.apply(this, args);
		profile.begin(name);
		try { return f.apply(this, args); } finally { profile.end(); }
	};
}
// a class's methods timed as stages: { method: 'Stage name', ... }
export function profileMethods(cls, stages) {
	for (const [method, name] of Object.entries(stages)) cls.prototype[method] = profiled(name, cls.prototype[method]);
}

// the GPU passes' times: one TIME_ELAPSED query round each pass (queries cannot
// nest, so a method's own query round its step is skipped meanwhile)
export const gpuProfile = {
	gl: null, ext: null,
	pool: [],			// queries, reused
	marks: [],			// this frame's [name, query]
	pending: [],		// earlier frames' marks, waiting for the GPU
	active: false,		// a query is open
	stepMs: 0,			// the GPU time per step of the last frame collected (ms), 0 until one is
	// whether passes are timed now: profiling on and the browser has the timer
	on(gl) {
		return profile.enabled && this.available(gl);
	},
	// whether the browser has the timer
	available(gl) {
		if (this.gl !== gl) { this.clear(); this.gl = gl; this.ext = gl.getExtension('EXT_disjoint_timer_query_webgl2'); }
		return !!this.ext;
	},
	// round a pass: begin(gl) before its draw, end(name) after
	begin(gl) {
		if (this.active || !this.on(gl)) return false;
		const q = this.pool.pop() || gl.createQuery();
		gl.beginQuery(this.ext.TIME_ELAPSED_EXT, q);
		this.active = q;
		return true;
	},
	end(name) {
		if (!this.active) return;
		this.gl.endQuery(this.ext.TIME_ELAPSED_EXT);
		this.marks.push([name, this.active]);
		this.active = false;
	},
	// the frames whose queries have all finished, into this frame's stages
	collect(steps) {
		const gl = this.gl;
		if (this.marks.length) { this.pending.push({ marks: this.marks, steps: Math.max(steps, 1) }); this.marks = []; }
		if (!gl || !this.pending.length) return;
		const disjoint = gl.getParameter(this.ext.GPU_DISJOINT_EXT);
		while (this.pending.length) {
			const { marks, steps: n } = this.pending[0];
			if (!gl.getQueryParameter(marks[marks.length - 1][1], gl.QUERY_RESULT_AVAILABLE)) break;
			this.pending.shift();
			let sum = 0;
			for (const [name, q] of marks) {
				const ms = gl.getQueryParameter(q, gl.QUERY_RESULT) / 1e6;
				if (!disjoint) { profile.add(name, ms); sum += ms; }
				this.pool.push(q);
			}
			if (!disjoint) this.stepMs = sum / n;
		}
		if (this.pending.length > 8) this.pending.shift().marks.forEach(([, q]) => this.pool.push(q));		// never answered: given up
	},
	clear() {
		if (this.gl) {
			for (const { marks } of this.pending) for (const [, q] of marks) this.gl.deleteQuery(q);
			for (const [, q] of this.marks) this.gl.deleteQuery(q);
			for (const q of this.pool) this.gl.deleteQuery(q);
		}
		this.pool = []; this.marks = []; this.pending = []; this.active = false; this.stepMs = 0;
	},
};

// a pass's name: its shader file under shaders/ (the C++ app's ShaderName())
export function shaderName(source) {
	const m = /shaders\/([\w/]+)\.frag/.exec(source || '');
	return m ? m[1] : 'pass';
}
