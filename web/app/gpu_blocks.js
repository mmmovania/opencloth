// Last modified: 23 December 2026
// web/app/gpu_blocks.js: the building blocks of the GPU collision and solvers
// of 0.6 (#74) in WebGL2, as demos/common/gpu_blocks.h in OpenGL 3.3:
//   - scatterAdd: contributions added into the texels they name, drawn as
//     points with additive blending into a float texture where the browser can
//     blend float textures (EXT_float_blend), and otherwise by the fallback,
//     gather: sorted by their texel, each texel summing its run
//   - sort: a bitonic sort of (key, value) pairs (Batcher 1968), and
//     lowerBound: for each texel k of a table, the first pair with key >= k
//   - Field3D: a grid of samples (SdfCollider's) in a 3D texture, interpolated
//     by hand from texelFetch (FIELD_3D_GLSL): WebGL2 does not filter float
//     textures without OES_texture_float_linear
// Plain WebGL2, no three.js; web/test_gpu_blocks.html checks each against the
// CPU (tools/check_gpu_web.sh runs it in a headless browser).

const PASS_VERTEX = `#version 300 es
void main() { gl_Position = vec4(vec2((gl_VertexID << 1) & 2, gl_VertexID & 2) * 2.0 - 1.0, 0.0, 1.0); }`;

const HEADER = `#version 300 es
precision highp float;
precision highp int;
precision highp sampler2D;
precision highp sampler3D;
`;

const SCATTER_VERTEX = HEADER + `
uniform sampler2D values, targets;
uniform int source_w;
uniform ivec2 target_size;
out vec4 value;
void main() {
	ivec2 s = ivec2(gl_VertexID % source_w, gl_VertexID / source_w);
	float t = texelFetch(targets, s, 0).r;
	value = texelFetch(values, s, 0);
	int i = int(t);
	vec2 texel = vec2(float(i % target_size.x), float(i / target_size.x)) + 0.5;
	gl_Position = t < 0.0 ? vec4(2.0, 2.0, 2.0, 1.0) : vec4(texel / vec2(target_size) * 2.0 - 1.0, 0.0, 1.0);
	gl_PointSize = 1.0;
}`;
const SCATTER_FRAGMENT = HEADER + `
in vec4 value;
out vec4 frag;
void main() { frag = value; }`;

const GATHER = HEADER + `
uniform sampler2D values, sorted, starts;
uniform int source_w, count, max_run;
out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int w = textureSize(starts, 0).x;
	int me = c.y * w + c.x;
	int sw = textureSize(sorted, 0).x;
	int k = int(texelFetch(starts, c, 0).r);
	vec4 sum = vec4(0.0);
	for (int n = 0; n < max_run && k < count; n++, k++) {
		vec2 pair = texelFetch(sorted, ivec2(k % sw, k / sw), 0).rg;
		if (int(pair.x) != me) break;
		int j = int(pair.y);
		sum += texelFetch(values, ivec2(j % source_w, j / source_w), 0);
	}
	frag = sum;
}`;

const BITONIC = HEADER + `
uniform sampler2D pairs;
uniform int k, j;
out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int w = textureSize(pairs, 0).x;
	int i = c.y * w + c.x, p = i ^ j;
	vec2 a = texelFetch(pairs, c, 0).rg, b = texelFetch(pairs, ivec2(p % w, p / w), 0).rg;
	bool b_less = b.x < a.x || (b.x == a.x && b.y < a.y);
	bool ascending = (i & k) == 0, lower = i < p;
	bool keep_smaller = ascending == lower;
	frag = vec4((keep_smaller == b_less) ? b : a, 0.0, 0.0);
}`;

const LOWER_BOUND = HEADER + `
uniform sampler2D sorted;
uniform int count, table_w;
out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	float key = float(c.y * table_w + c.x);
	int w = textureSize(sorted, 0).x;
	int lo = 0, hi = count;
	while (lo < hi) {
		int mid = (lo + hi) / 2;
		if (texelFetch(sorted, ivec2(mid % w, mid / w), 0).r < key) lo = mid + 1;
		else hi = mid;
	}
	frag = vec4(float(lo), 0.0, 0.0, 0.0);
}`;

// a grid of samples in a 3D texture: field(p), field_gradient(p), as
// SdfCollider.distance and normal
export const FIELD_3D_GLSL = `
uniform sampler3D field_tex;
uniform vec3 field_origin;
uniform float field_cell;
uniform ivec3 field_dims;
float field_at(ivec3 i) { return texelFetch(field_tex, i, 0).r; }
float field(vec3 p) {
	vec3 g = (p - field_origin) / field_cell;
	vec3 hi = vec3(field_dims - 1);
	vec3 c = clamp(g, vec3(0.0), hi);
	float away = field_cell * length(g - c);
	ivec3 i = min(ivec3(c), field_dims - 2);
	vec3 f = c - vec3(i);
	float c00 = mix(field_at(i), field_at(i + ivec3(1, 0, 0)), f.x);
	float c10 = mix(field_at(i + ivec3(0, 1, 0)), field_at(i + ivec3(1, 1, 0)), f.x);
	float c01 = mix(field_at(i + ivec3(0, 0, 1)), field_at(i + ivec3(1, 0, 1)), f.x);
	float c11 = mix(field_at(i + ivec3(0, 1, 1)), field_at(i + ivec3(1, 1, 1)), f.x);
	return mix(mix(c00, c10, f.y), mix(c01, c11, f.y), f.z) + away;
}
vec3 field_gradient(vec3 p) {
	float h = 0.5 * field_cell;
	vec3 g = vec3(field(p + vec3(h, 0, 0)) - field(p - vec3(h, 0, 0)),
	              field(p + vec3(0, h, 0)) - field(p - vec3(0, h, 0)),
	              field(p + vec3(0, 0, h)) - field(p - vec3(0, 0, h)));
	float l = length(g);
	return l > 1e-12 ? g / l : vec3(0.0, 1.0, 0.0);
}`;
export const GLSL_HEADER = HEADER;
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
	return p;
}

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

function bind(gl, prog, name, unit, texture, kind = gl.TEXTURE_2D) {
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
		this.scatter = program(gl, SCATTER_VERTEX, SCATTER_FRAGMENT);
		this.gatherProgram = program(gl, PASS_VERTEX, GATHER);
		this.bitonic = program(gl, PASS_VERTEX, BITONIC);
		this.lowerBoundProgram = program(gl, PASS_VERTEX, LOWER_BOUND);
		this.spare = null;
	}
	pass(prog, target) {
		const gl = this.gl;
		gl.bindFramebuffer(gl.FRAMEBUFFER, target.framebuffer);
		gl.viewport(0, 0, target.w, target.h);
		gl.useProgram(prog);
		gl.bindVertexArray(this.vao);
		gl.drawArrays(gl.TRIANGLES, 0, 3);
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
		gl.drawArrays(gl.POINTS, 0, count);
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
