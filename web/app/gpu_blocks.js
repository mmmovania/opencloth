// Last modified: 31 December 2026
// web/app/gpu_blocks.js: the building blocks of the GPU collision and solvers
// of 0.6 (#74) in WebGL2, as demos/common/gpu_blocks.h in OpenGL 3.3:
//   - scatterAdd: contributions added into the texels they name, drawn as
//     points with additive blending into a float texture where the browser can
//     blend float textures (EXT_float_blend), and otherwise by the fallback,
//     gather: sorted by their texel, each texel summing its run
//   - sort: a bitonic sort of (key, value) pairs (Batcher 1968), and
//     lowerBound: for each texel k of a table, the first pair with key >= k
//   - BoxHash (#76): the self-collision's broad phase (HashBroadPhase on the
//     GPU): the cloth's vertices, triangles and edges in the cells their
//     boxes overlap (shaders/collision/box_hash.glsl, box_keys.frag).
//   - BoxBvh (#40): the other broad phase, a linear BVH over the same
//     primitives built after Karras (HPG 2012): Morton codes, the sort, every
//     internal node on its own, the nodes' boxes from a sparse table
//     (shaders/collision/bvh.glsl, bvh_*.frag); refit() keeps the tree
//   - SpatialHash (#76): the particles in cubic cells, hashed to slots, sorted
//     by slot with each slot's first: for each particle the others near it, in
//     the 27 cells around it (shaders/collision/hash.glsl)
//   - Field3D: a grid of samples (SdfCollider's) in a 3D texture, interpolated
//     by hand from texelFetch (shaders/collision/field3d.glsl): WebGL2 does not filter
//     float textures without OES_texture_float_linear
// The shaders are the files of shaders/ (blocks/, collision/field3d.glsl), the same as the C++ app's, through gpu_shaders.js.
// Plain WebGL2, no three.js; web/test_gpu_blocks.html checks each against the
// CPU (tools/check_gpu_web.sh runs it in a headless browser).

import * as S from './gpu_shaders.js';
import { gpuProfile, shaderName } from './profile.js';

const PASS_VERTEX = `#version 300 es
void main() { gl_Position = vec4(vec2((gl_VertexID << 1) & 2, gl_VertexID & 2) * 2.0 - 1.0, 0.0, 1.0); }`;

// the version and precision lines every shader of shaders/ gets here
const HEADER = `#version 300 es
precision highp float;
precision highp int;
precision highp sampler2D;
precision highp sampler3D;
`;

export const GLSL_HEADER = HEADER;
export const FIELD_3D_GLSL = S.COLLISION_FIELD3D;
export const GLSL_PASS_VERTEX = PASS_VERTEX;

export function program(gl, vertex, fragment) {
	const compile = (type, source) => {
		const s = gl.createShader(type);
		gl.shaderSource(s, source);
		gl.compileShader(s);
		if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s));
		return s;
	};
	const p = gl.createProgram();
	gl.attachShader(p, compile(gl.VERTEX_SHADER, vertex));
	gl.attachShader(p, compile(gl.FRAGMENT_SHADER, fragment));
	gl.linkProgram(p);
	if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
	programNames.set(p, shaderName(fragment));
	return p;
}
// each program's shader file, for the Statistics panel's rows (profile.js)
const programNames = new WeakMap();

// a w x h texture of float texels (1, 2 or 4 channels) with a framebuffer
export class Texture {
	constructor(gl, w, h, channels, data = null) {
		const internal = [gl.R32F, gl.RG32F, null, gl.RGBA32F][channels - 1], format = [gl.RED, gl.RG, null, gl.RGBA][channels - 1];
		Object.assign(this, { gl, w, h, channels });
		this.texture = gl.createTexture();
		gl.bindTexture(gl.TEXTURE_2D, this.texture);
		gl.texImage2D(gl.TEXTURE_2D, 0, internal, w, h, 0, format, gl.FLOAT, data);
		gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
		gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
		this.framebuffer = gl.createFramebuffer();
		gl.bindFramebuffer(gl.FRAMEBUFFER, this.framebuffer);
		gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, this.texture, 0);
		gl.bindFramebuffer(gl.FRAMEBUFFER, null);
	}
	// the texels back, 'channels' floats each (read as RGBA, which WebGL2 always allows)
	read() {
		const { gl, w, h, channels } = this, rgba = new Float32Array(4 * w * h);
		gl.bindFramebuffer(gl.FRAMEBUFFER, this.framebuffer);
		gl.readPixels(0, 0, w, h, gl.RGBA, gl.FLOAT, rgba);
		gl.bindFramebuffer(gl.FRAMEBUFFER, null);
		if (channels === 4) return rgba;
		const out = new Float32Array(channels * w * h);
		for (let k = 0; k < w * h; k++) for (let c = 0; c < channels; c++) out[channels * k + c] = rgba[4 * k + c];
		return out;
	}
	release() { this.gl.deleteTexture(this.texture); this.gl.deleteFramebuffer(this.framebuffer); }
}

// the smallest square power-of-two texture side holding n texels
export function sideFor(n) { let s = 1; while (s * s < n) s <<= 1; return s; }

export function bind(gl, prog, name, unit, texture, kind = gl.TEXTURE_2D) {
	gl.activeTexture(gl.TEXTURE0 + unit);
	gl.bindTexture(kind, texture);
	gl.uniform1i(gl.getUniformLocation(prog, name), unit);
}

// a grid of samples (an SdfCollider) in a 3D texture
export class Field3D {
	constructor(gl, sdf) {
		Object.assign(this, { gl, nx: sdf.nx, ny: sdf.ny, nz: sdf.nz, cell: sdf.cell, origin: sdf.origin.slice() });
		this.texture = gl.createTexture();
		gl.bindTexture(gl.TEXTURE_3D, this.texture);
		gl.pixelStorei(gl.UNPACK_ALIGNMENT, 1);
		gl.texImage3D(gl.TEXTURE_3D, 0, gl.R32F, sdf.nx, sdf.ny, sdf.nz, 0, gl.RED, gl.FLOAT, Float32Array.from(sdf.values));
		gl.texParameteri(gl.TEXTURE_3D, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
		gl.texParameteri(gl.TEXTURE_3D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
		gl.bindTexture(gl.TEXTURE_3D, null);
	}
	// binds it to 'unit' and sets FIELD_3D_GLSL's uniforms of 'prog'
	use(prog, unit) {
		const gl = this.gl;
		bind(gl, prog, 'field_tex', unit, this.texture, gl.TEXTURE_3D);
		gl.uniform3f(gl.getUniformLocation(prog, 'field_origin'), ...this.origin);
		gl.uniform1f(gl.getUniformLocation(prog, 'field_cell'), this.cell);
		gl.uniform3i(gl.getUniformLocation(prog, 'field_dims'), this.nx, this.ny, this.nz);
	}
	release() { this.gl.deleteTexture(this.texture); }
}

export class Blocks {
	constructor(gl) {
		this.gl = gl;
		if (!gl.getExtension('EXT_color_buffer_float')) throw new Error('WebGL2 cannot render into float textures (EXT_color_buffer_float)');
		this.canBlend = !!gl.getExtension('EXT_float_blend');		// scatter-add by blending
		this.vao = gl.createVertexArray();
		this.scatter = program(gl, HEADER + S.BLOCKS_SCATTER_VERTEX, HEADER + S.BLOCKS_SCATTER_FRAGMENT);
		this.gatherProgram = program(gl, PASS_VERTEX, HEADER + S.BLOCKS_GATHER);
		this.bitonic = program(gl, PASS_VERTEX, HEADER + S.BLOCKS_BITONIC);
		this.lowerBoundProgram = program(gl, PASS_VERTEX, HEADER + S.BLOCKS_LOWER_BOUND);
		this.spare = null;
	}
	pass(prog, target) {
		const gl = this.gl;
		gl.bindFramebuffer(gl.FRAMEBUFFER, target.framebuffer);
		gl.viewport(0, 0, target.w, target.h);
		gl.useProgram(prog);
		gl.bindVertexArray(this.vao);
		const timed = gpuProfile.begin(gl);
		gl.drawArrays(gl.TRIANGLES, 0, 3);
		if (timed) gpuProfile.end(programNames.get(prog) || 'pass');
	}
	// adds the 'count' contributions of 'values' (RGBA) into the texels of
	// 'target' (RGBA) that 'targets' (r) names; 'clear' first. By blending
	// (needs canBlend).
	scatterAdd(target, values, targets, count, clear) {
		const gl = this.gl;
		gl.bindFramebuffer(gl.FRAMEBUFFER, target.framebuffer);
		gl.viewport(0, 0, target.w, target.h);
		if (clear) { gl.clearColor(0, 0, 0, 0); gl.clear(gl.COLOR_BUFFER_BIT); }
		gl.useProgram(this.scatter);
		bind(gl, this.scatter, 'values', 0, values.texture);
		bind(gl, this.scatter, 'targets', 1, targets.texture);
		gl.uniform1i(gl.getUniformLocation(this.scatter, 'source_w'), values.w);
		gl.uniform2i(gl.getUniformLocation(this.scatter, 'target_size'), target.w, target.h);
		gl.enable(gl.BLEND);
		gl.blendFunc(gl.ONE, gl.ONE);
		gl.blendEquation(gl.FUNC_ADD);
		gl.bindVertexArray(this.vao);
		const timed = gpuProfile.begin(gl);
		gl.drawArrays(gl.POINTS, 0, count);
		if (timed) gpuProfile.end(programNames.get(this.scatter));
		gl.disable(gl.BLEND);
	}
	// sorts 'pairs' (RG, a power of two texels; padding keys above every real
	// one) by key, then value; returns the sorted texture (the other is kept
	// as the spare) and the passes
	sort(pairs) {
		const gl = this.gl, n = pairs.w * pairs.h;
		if (!this.spare || this.spare.w !== pairs.w || this.spare.h !== pairs.h) {
			if (this.spare) this.spare.release();
			this.spare = new Texture(gl, pairs.w, pairs.h, 2);
		}
		let a = pairs, b = this.spare, passes = 0;
		const lk = gl.getUniformLocation(this.bitonic, 'k'), lj = gl.getUniformLocation(this.bitonic, 'j');
		for (let k = 2; k <= n; k <<= 1)
			for (let j = k >> 1; j > 0; j >>= 1) {
				gl.useProgram(this.bitonic);
				bind(gl, this.bitonic, 'pairs', 0, a.texture);
				gl.uniform1i(lk, k);
				gl.uniform1i(lj, j);
				this.pass(this.bitonic, b);
				[a, b] = [b, a];
				passes++;
			}
		this.spare = b;
		return { sorted: a, passes };
	}
	// texel k of 'table' (R): the first of the 'count' sorted pairs with key >= k
	lowerBound(table, sorted, count) {
		const gl = this.gl, p = this.lowerBoundProgram;
		gl.useProgram(p);
		bind(gl, p, 'sorted', 0, sorted.texture);
		gl.uniform1i(gl.getUniformLocation(p, 'count'), count);
		gl.uniform1i(gl.getUniformLocation(p, 'table_w'), table.w);
		this.pass(p, table);
	}
	// scatterAdd's fallback: 'sorted' (target, contribution) pairs sorted by
	// target, 'starts' their lowerBound over 'target's texels
	gather(target, values, sorted, starts, count, maxRun) {
		const gl = this.gl, p = this.gatherProgram;
		gl.useProgram(p);
		bind(gl, p, 'values', 0, values.texture);
		bind(gl, p, 'sorted', 1, sorted.texture);
		bind(gl, p, 'starts', 2, starts.texture);
		gl.uniform1i(gl.getUniformLocation(p, 'source_w'), values.w);
		gl.uniform1i(gl.getUniformLocation(p, 'count'), count);
		gl.uniform1i(gl.getUniformLocation(p, 'max_run'), maxRun);
		this.pass(p, target);
	}
	release() {
		const gl = this.gl;
		for (const p of [this.scatter, this.gatherProgram, this.bitonic, this.lowerBoundProgram]) gl.deleteProgram(p);
		gl.deleteVertexArray(this.vao);
		if (this.spare) this.spare.release();
	}
}

// the particles of a positions texture (xyz, particle j * width + i at texel
// (i, j)) in cubic cells of side 'cell', each cell hashed to one of 'slots'
// slots (the pairs texture's texels): the (slot, particle) pairs sorted by
// slot, and each slot's first (starts); as demos/common/gpu_blocks.h
export class SpatialHash {
	constructor(gl, particles) {
		const side = sideFor(particles), table = sideFor(side * side + 1);	// slot s's run ends at slot s + 1's start
		Object.assign(this, { gl, count: particles, slots: side * side, cell: 1 });
		this.pairs = new Texture(gl, side, side, 2);
		this.starts = new Texture(gl, table, table, 1);
		this.keys = program(gl, PASS_VERTEX, HEADER + S.COLLISION_HASH_KEYS);
	}
	// the pairs and starts of the positions in texture 'x'; returns the passes
	build(blocks, x, cell) {
		const gl = this.gl, p = this.keys;
		this.cell = cell;
		gl.useProgram(p);
		bind(gl, p, 'x_tex', 0, x);
		gl.uniform1i(gl.getUniformLocation(p, 'count'), this.count);
		gl.uniform1i(gl.getUniformLocation(p, 'pairs_w'), this.pairs.w);
		this.uniforms(p);
		blocks.pass(p, this.pairs);
		const { sorted, passes } = blocks.sort(this.pairs);
		this.pairs = sorted;
		blocks.lowerBound(this.starts, this.pairs, this.slots);
		return passes + 2;
	}
	// collision/hash.glsl's uniforms in 'prog' (in use), its textures on units 'unit' and 'unit' + 1
	// (and if given the positions it was built from, hash_x, on unit + 2: a query's own cell)
	use(prog, unit, x = null) {
		bind(this.gl, prog, 'hash_pairs', unit, this.pairs.texture);
		bind(this.gl, prog, 'hash_starts', unit + 1, this.starts.texture);
		if (x) bind(this.gl, prog, 'hash_x', unit + 2, x);
		this.uniforms(prog);
	}
	uniforms(prog) {
		this.gl.uniform1f(this.gl.getUniformLocation(prog, 'hash_cell'), this.cell);
		this.gl.uniform1i(this.gl.getUniformLocation(prog, 'hash_size'), this.slots);
	}
	release() {
		this.pairs.release();
		this.starts.release();
		this.gl.deleteProgram(this.keys);
	}
}

// The self-collision's broad phase (#76; gpu_blocks.h BoxHash): the
// particles' boxes (spanning their positions in two textures, grown by a
// margin), the triangles' and the edges', each entered into the at most
// 2 x 2 x 2 cells of side 'cell' it overlaps, 48 entries a particle
export class BoxHash {
	constructor(gl, particles) {
		const side = sideFor(48 * particles), slots = side * side, table = sideFor(3 * slots + 1);	// key slot * 3 + kind
		Object.assign(this, { gl, particles, slots, cell: 1 });
		this.pairs = new Texture(gl, side, side, 2);
		this.starts = new Texture(gl, table, table, 1);
		this.keys = program(gl, PASS_VERTEX, HEADER + S.COLLISION_BOX_KEYS);
	}
	// the boxes of the positions in textures a and b (b may be a) grown by
	// 'margin', of the cloth's grids of columns x rows; returns the passes
	build(blocks, a, b, columns, rows, margin, cell) {
		const gl = this.gl, p = this.keys;
		this.cell = cell;
		gl.useProgram(p);
		bind(gl, p, 'box_a', 0, a);
		bind(gl, p, 'box_b', 1, b);
		gl.uniform1f(gl.getUniformLocation(p, 'box_margin'), margin);
		gl.uniform2i(gl.getUniformLocation(p, 'grid'), columns, rows);
		gl.uniform1i(gl.getUniformLocation(p, 'particles'), this.particles);
		gl.uniform1i(gl.getUniformLocation(p, 'pairs_w'), this.pairs.w);
		this.uniforms(p);
		blocks.pass(p, this.pairs);
		const { sorted, passes } = blocks.sort(this.pairs);
		this.pairs = sorted;
		blocks.lowerBound(this.starts, this.pairs, this.slots);
		return passes + 2;
	}
	// its uniforms in 'prog' (in use): its textures on units 'unit' and
	// 'unit' + 1, the boxes' textures on units unitA and unitB (bound by the
	// caller), their margin
	use(prog, unit, unitA, unitB, margin) {
		const gl = this.gl;
		bind(gl, prog, 'hash_pairs', unit, this.pairs.texture);
		bind(gl, prog, 'hash_starts', unit + 1, this.starts.texture);
		gl.uniform1i(gl.getUniformLocation(prog, 'box_a'), unitA);
		gl.uniform1i(gl.getUniformLocation(prog, 'box_b'), unitB);
		gl.uniform1f(gl.getUniformLocation(prog, 'box_margin'), margin);
		this.uniforms(prog);
	}
	uniforms(prog) {
		this.gl.uniform1f(this.gl.getUniformLocation(prog, 'hash_cell'), this.cell);
		this.gl.uniform1i(this.gl.getUniformLocation(prog, 'hash_size'), this.slots);
	}
	release() {
		this.pairs.release();
		this.starts.release();
		this.gl.deleteProgram(this.keys);
	}
}

// The self-collision's other broad phase (#40; gpu_blocks.h BoxBvh): a
// linear BVH over the particles' boxes (as BoxHash's), the triangles' and
// the edges', 6 leaves a particle: the leaves' Morton codes, the sort, the
// internal nodes (Karras 2012), the sparse table of the sorted leaves'
// boxes and the nodes' boxes; refit() gives the same tree new boxes
export class BoxBvh {
	constructor(gl, particles) {
		const leaves = 6 * particles;
		let levels = 1;
		while ((1 << levels) <= leaves) levels++;
		Object.assign(this, { gl, particles, leaves, levels, finalTable: 0 });
		this.pairs = new Texture(gl, sideFor(leaves), sideFor(leaves), 2);
		this.nodes = new Texture(gl, sideFor(leaves), sideFor(leaves), 4);
		this.boxes = new Texture(gl, sideFor(2 * leaves), sideFor(2 * leaves), 4);
		this.table = [0, 1].map(() => new Texture(gl, sideFor(2 * leaves * levels), sideFor(2 * leaves * levels), 4));
		this.keys = program(gl, PASS_VERTEX, HEADER + S.COLLISION_BVH_KEYS);
		this.build_ = program(gl, PASS_VERTEX, HEADER + S.COLLISION_BVH_NODES);
		this.level = program(gl, PASS_VERTEX, HEADER + S.COLLISION_BVH_TABLE);
		this.join = program(gl, PASS_VERTEX, HEADER + S.COLLISION_BVH_BOXES);
	}
	boxesOf(p, a, b, columns, rows, margin) {
		const gl = this.gl;
		bind(gl, p, 'box_a', 0, a);
		bind(gl, p, 'box_b', 1, b);
		gl.uniform1f(gl.getUniformLocation(p, 'box_margin'), margin);
		gl.uniform2i(gl.getUniformLocation(p, 'grid'), columns, rows);
	}
	// the tree of the boxes of the positions in textures a and b (as
	// BoxHash.build), the codes in cells of 'quantum'; returns the passes
	build(blocks, a, b, columns, rows, margin, quantum) {
		const gl = this.gl, k = this.keys, n = this.build_;
		gl.useProgram(k);
		this.boxesOf(k, a, b, columns, rows, margin);
		gl.uniform1i(gl.getUniformLocation(k, 'particles'), this.particles);
		gl.uniform1i(gl.getUniformLocation(k, 'pairs_w'), this.pairs.w);
		gl.uniform1f(gl.getUniformLocation(k, 'bvh_quantum'), quantum);
		blocks.pass(k, this.pairs);
		const { sorted, passes } = blocks.sort(this.pairs);
		this.pairs = sorted;
		gl.useProgram(n);
		bind(gl, n, 'bvh_pairs', 2, this.pairs.texture);
		gl.uniform1i(gl.getUniformLocation(n, 'bvh_count'), this.leaves);
		gl.uniform1i(gl.getUniformLocation(n, 'out_w'), this.nodes.w);
		blocks.pass(n, this.nodes);
		return 2 + passes + this.refit(blocks, a, b, columns, rows, margin);
	}
	// the same tree with the boxes of new positions; returns the passes
	refit(blocks, a, b, columns, rows, margin) {
		const gl = this.gl, l = this.level, j = this.join;
		for (let k = 0; k < this.levels; k++) {
			gl.useProgram(l);
			this.boxesOf(l, a, b, columns, rows, margin);
			bind(gl, l, 'bvh_pairs', 2, this.pairs.texture);
			bind(gl, l, 'bvh_table', 3, this.table[(k + 1) % 2].texture);
			gl.uniform1i(gl.getUniformLocation(l, 'bvh_count'), this.leaves);
			gl.uniform1i(gl.getUniformLocation(l, 'level'), k);
			gl.uniform1i(gl.getUniformLocation(l, 'out_w'), this.table[0].w);
			blocks.pass(l, this.table[k % 2]);
		}
		this.finalTable = (this.levels - 1) % 2;
		gl.useProgram(j);
		bind(gl, j, 'bvh_nodes', 2, this.nodes.texture);
		bind(gl, j, 'bvh_table', 3, this.table[this.finalTable].texture);
		gl.uniform1i(gl.getUniformLocation(j, 'bvh_count'), this.leaves);
		gl.uniform1i(gl.getUniformLocation(j, 'out_w'), this.boxes.w);
		blocks.pass(j, this.boxes);
		return this.levels + 1;
	}
	// its uniforms in 'prog' (in use): its textures on units 'unit' to
	// 'unit' + 3, the boxes' textures on unitA and unitB (bound by the caller)
	use(prog, unit, unitA, unitB, margin) {
		const gl = this.gl;
		bind(gl, prog, 'bvh_pairs', unit, this.pairs.texture);
		bind(gl, prog, 'bvh_nodes', unit + 1, this.nodes.texture);
		bind(gl, prog, 'bvh_table', unit + 2, this.table[this.finalTable].texture);
		bind(gl, prog, 'bvh_boxes', unit + 3, this.boxes.texture);
		gl.uniform1i(gl.getUniformLocation(prog, 'bvh_count'), this.leaves);
		gl.uniform1i(gl.getUniformLocation(prog, 'box_a'), unitA);
		gl.uniform1i(gl.getUniformLocation(prog, 'box_b'), unitB);
		gl.uniform1f(gl.getUniformLocation(prog, 'box_margin'), margin);
	}
	release() {
		for (const t of [this.pairs, this.nodes, this.boxes, ...this.table]) t.release();
		for (const p of [this.keys, this.build_, this.level, this.join]) this.gl.deleteProgram(p);
	}
}
