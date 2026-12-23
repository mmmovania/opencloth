// Last modified: 23 December 2026
// web/app/gpu_debug.js: the GPU methods' textures window, as the C++ app's
// (demos/common/gpu_debug.h): a method's float textures (positions,
// velocities, the solvers' vectors; later the sort keys and distance fields of
// 0.6), read back and coloured on a canvas, with each texel's values on hover.
// Texel row 0 is drawn at the top, rows going down, so the picture reads in
// the order of the particles (particle j * width + i at texel (i, j)), with
// the texel column's axis below it and the row's on its left (and the layers
// of contact scene 5's three cloths). The colourings:
//   - xyz as rgb: each of the first three channels from its own range to [0, 1]
//   - length of xyz on a colour map (viridis)
//   - one channel on the colour map
//   - signed (one channel): blue below zero, red above, white at zero, to
//     +-max(|lo|, |hi|), the zero level black (distance fields)
// A GPU method lists its textures with debugTextures(): [{ name, w, h,
// channels, note, read() -> Float32Array of w * h RGBA texels }]. Reading
// back stalls the GPU, so the window redraws a few times a second, not every
// frame: a debug tool, not for timing runs.

const VIRIDIS = [[0.267, 0.005, 0.329], [0.230, 0.322, 0.546], [0.128, 0.567, 0.551], [0.369, 0.789, 0.383], [0.993, 0.906, 0.144]];
function viridis(t) {
	t = Math.min(Math.max(t, 0), 1) * 4;
	const i = Math.min(Math.floor(t), 3), f = t - i;
	return VIRIDIS[i].map((c, k) => c + (VIRIDIS[i + 1][k] - c) * f);
}
export const COLOURINGS = ['xyz as rgb', 'length of xyz', 'one channel', 'signed (one channel)'];

const STYLE = `
#gpu-textures { position: absolute; left: 380px; top: 10px; width: 400px; padding: 8px; background: rgba(31, 31, 31, 0.94);
	color: #ddd; font: 12px system-ui, sans-serif; border-radius: 4px; }
#gpu-textures[hidden] { display: none; }
#gpu-textures h3 { margin: 0 0 6px; font-size: 12px; font-weight: 600; color: #eee; display: flex; }
#gpu-textures h3 button { margin-left: auto; background: none; border: 0; color: #ccc; font-size: 16px; cursor: pointer; padding: 0 4px; }
#gpu-textures .row { display: flex; align-items: center; gap: 6px; margin: 3px 0; }
#gpu-textures .row[hidden] { display: none; }
#gpu-textures .row label { width: 90px; color: #aaa; }
#gpu-textures select, #gpu-textures input[type=number] { background: #2a2a2a; color: #eee; border: 1px solid #444; border-radius: 2px; }
#gpu-textures input[type=number] { width: 70px; }
#gpu-textures .note { color: #999; margin: 2px 0 4px; line-height: 1.35; }
#gpu-textures .plot { position: relative; margin-top: 6px; }
#gpu-textures .plot canvas.image { display: block; image-rendering: pixelated; background: #1a1a1a; }
#gpu-textures .plot canvas.axes { position: absolute; left: 0; top: 0; pointer-events: none; }
#gpu-textures .tip { position: fixed; pointer-events: none; background: #111; color: #eee; padding: 4px 6px; border-radius: 3px; white-space: pre; font: 11px monospace; }
`;

export class TexturesWindow {
	constructor() {
		const style = document.createElement('style');
		style.textContent = STYLE;
		document.head.appendChild(style);
		const el = (this.el = document.createElement('div'));
		el.id = 'gpu-textures';
		el.hidden = true;
		el.innerHTML = `<h3>GPU textures<button title="Close" aria-label="Close">×</button></h3>
			<div class="row"><label>texture</label><select data-k="texture"></select></div>
			<div class="note" data-k="note"></div>
			<div class="row"><label>colouring</label><select data-k="colouring">${COLOURINGS.map((c, i) => `<option value="${i}">${c}</option>`).join('')}</select></div>
			<div class="row" data-k="channel-row"><label>channel</label><select data-k="channel"><option value="0">r (x)</option><option value="1">g (y)</option><option value="2">b (z)</option><option value="3">a (w)</option></select></div>
			<div class="row"><label><input type="checkbox" data-k="auto" checked> range</label>lo <input type="number" step="any" data-k="lo" value="0"> hi <input type="number" step="any" data-k="hi" value="1"></div>
			<div class="note" data-k="legend"></div>
			<div class="row"><label>zoom</label><input type="range" min="1" max="16" value="8" data-k="zoom"></div>
			<div class="plot"><canvas class="image"></canvas><canvas class="axes"></canvas></div><div class="tip" hidden></div>`;
		document.body.appendChild(el);
		const q = (k) => el.querySelector(`[data-k="${k}"]`);
		this.ui = { texture: q('texture'), note: q('note'), colouring: q('colouring'), channelRow: q('channel-row'), channel: q('channel'),
			auto: q('auto'), lo: q('lo'), hi: q('hi'), legend: q('legend'), zoom: q('zoom') };
		this.canvas = el.querySelector('canvas.image');
		this.axes = el.querySelector('canvas.axes');
		this.tip = el.querySelector('.tip');
		this.onClose = null;
		el.querySelector('h3 button').addEventListener('click', () => { this.hide(); if (this.onClose) this.onClose(); });
		for (const k of ['texture', 'colouring', 'channel', 'auto', 'lo', 'hi', 'zoom']) this.ui[k].addEventListener('input', () => this.draw(true));
		this.canvas.addEventListener('mousemove', (e) => this.hover(e));
		this.canvas.addEventListener('mouseleave', () => { this.tip.hidden = true; });
		this.method = null;
		this.last = 0;
		this.values = null;
	}
	get open() { return !this.el.hidden; }
	show() { this.el.hidden = false; this.draw(true); }
	hide() { this.el.hidden = true; this.tip.hidden = true; }

	// the method whose textures are shown (null: none)
	setMethod(method) {
		this.method = method && method.debugTextures ? method : null;
		const list = this.method ? this.method.debugTextures() : [];
		const keep = this.ui.texture.value;
		this.ui.texture.innerHTML = list.map((t, i) => `<option value="${i}">${t.name}</option>`).join('');
		if (keep && Number(keep) < list.length) this.ui.texture.value = keep;
		this.draw(true);
	}

	// called every frame; redraws a few times a second while open
	update() {
		if (!this.open || !this.method) return;
		const now = performance.now();
		if (now - this.last > 250) this.draw(false);
	}

	draw() {
		this.last = performance.now();
		const ui = this.ui, list = this.method ? this.method.debugTextures() : [];
		if (!this.open) return;
		if (!list.length) {
			ui.note.textContent = 'This method has no GPU textures (the GPU methods do).';
			this.canvas.width = this.canvas.height = 0;
			return;
		}
		const t = list[Math.min(Number(ui.texture.value) || 0, list.length - 1)];
		const colouring = Number(ui.colouring.value), channel = Math.min(Number(ui.channel.value), t.channels - 1);
		ui.channelRow.hidden = colouring < 2;
		ui.note.textContent = `${t.w}x${t.h}, ${t.note}`;
		const v = (this.values = t.read()), n = t.w * t.h;
		this.shown = t;
		// the range
		let lo = Number(ui.lo.value), hi = Number(ui.hi.value);
		const lo3 = [0, 0, 0], hi3 = [1, 1, 1];
		const value = (k) => colouring === 1 ? Math.hypot(v[4 * k], v[4 * k + 1], v[4 * k + 2]) : v[4 * k + channel];
		if (ui.auto.checked) {
			if (colouring === 0) {
				for (let c = 0; c < 3; c++) {
					let a = Infinity, b = -Infinity;
					for (let k = 0; k < n; k++) if (Number.isFinite(v[4 * k + c])) { a = Math.min(a, v[4 * k + c]); b = Math.max(b, v[4 * k + c]); }
					if (a <= b) { lo3[c] = a; hi3[c] = b > a ? b : a + 1; }
				}
			} else {
				let a = Infinity, b = -Infinity;
				for (let k = 0; k < n; k++) { const x = value(k); if (Number.isFinite(x)) { a = Math.min(a, x); b = Math.max(b, x); } }
				if (a <= b) { lo = a; hi = b > a ? b : a + 1; }
				ui.lo.value = lo.toPrecision(4);
				ui.hi.value = hi.toPrecision(4);
			}
		} else if (colouring === 0) { lo3.fill(lo); hi3.fill(hi); }
		ui.lo.disabled = ui.hi.disabled = ui.auto.checked;
		ui.legend.textContent = colouring === 0 ? `r ${lo3[0].toPrecision(3)} to ${hi3[0].toPrecision(3)}, g ${lo3[1].toPrecision(3)} to ${hi3[1].toPrecision(3)}, b ${lo3[2].toPrecision(3)} to ${hi3[2].toPrecision(3)}`
			: colouring === 3 ? `blue below 0, red above, to ${Math.max(Math.abs(lo), Math.abs(hi)).toPrecision(3)}; black: the zero level`
				: `dark purple ${lo.toPrecision(3)}, yellow ${hi.toPrecision(3)} (viridis)`;
		// the pixels: texel row 0 at the top, as the particles are numbered
		const zoom = Number(ui.zoom.value), c = this.canvas;
		c.width = t.w; c.height = t.h;
		c.style.width = `${t.w * zoom}px`; c.style.height = `${t.h * zoom}px`;
		const M = this.method, layer = M.height && t.h === M.height && M.rows < M.height ? M.rows : 0;
		c.style.marginLeft = `${this.drawAxes(t.w, t.h, zoom, layer)}px`;
		const g = c.getContext('2d'), img = g.createImageData(t.w, t.h), m = Math.max(Math.abs(lo), Math.abs(hi), 1e-30);
		for (let y = 0; y < t.h; y++)
			for (let x = 0; x < t.w; x++) {
				const k = y * t.w + x;
				let rgb;
				if (colouring === 0) rgb = [0, 1, 2].map((q) => Math.min(Math.max((v[4 * k + q] - lo3[q]) / (hi3[q] - lo3[q]), 0), 1));
				else if (colouring < 3) rgb = viridis((value(k) - lo) / (hi - lo || 1));
				else {
					const s = Math.min(Math.max(value(k) / m, -1), 1), w = Math.abs(s);
					rgb = s < 0 ? [1 - w * 0.85, 1 - w * 0.65, 1 - w * 0.15] : [1 - w * 0.15, 1 - w * 0.8, 1 - w * 0.85];
					const r = value(y * t.w + Math.min(x + 1, t.w - 1)), u = value(Math.min(y + 1, t.h - 1) * t.w + x);
					if (value(k) * r < 0 || value(k) * u < 0 || value(k) === 0) rgb = [0, 0, 0];
				}
				const o = 4 * k;
				img.data[o] = 255 * rgb[0]; img.data[o + 1] = 255 * rgb[1]; img.data[o + 2] = 255 * rgb[2]; img.data[o + 3] = 255;
			}
		g.putImageData(img, 0, 0);
	}

	// the axes around the image of w x h texels, 'zoom' pixels each: the texel
	// column below, the row on the left, ticks every 5 texels (10 above 40,
	// doubled until the labels fit), each layer's first row labelled; returns
	// the left margin
	drawAxes(w, h, zoom, layer) {
		const a = this.axes, dpr = window.devicePixelRatio || 1, font = '11px system-ui, sans-serif';
		const g = a.getContext('2d');
		g.font = font;
		const tick = 4, gap = 2, textH = 12, left = Math.ceil(g.measureText(layer ? 'L3 999' : '9999').width) + tick + 2 * gap + 4;
		const W = left + w * zoom + 8, H = h * zoom + gap + tick + textH + 2;
		a.width = Math.round(W * dpr); a.height = Math.round(H * dpr);		// resets the context
		a.style.width = `${W}px`; a.style.height = `${H}px`;
		g.setTransform(dpr, 0, 0, dpr, 0, 0);
		g.font = font; g.lineWidth = 1;
		const ink = '#999', strong = '#eee', x0 = left, y1 = h * zoom;
		const line = (xa, ya, xb, yb, colour) => { g.strokeStyle = colour; g.beginPath(); g.moveTo(xa, ya); g.lineTo(xb, yb); g.stroke(); };
		const step = (n, minPx) => { let s = n > 40 ? 10 : 5; while (s * zoom < minPx) s *= 2; return s; };
		line(x0, y1 + gap + 0.5, x0 + w * zoom, y1 + gap + 0.5, ink);		// x axis
		line(x0 - gap - 0.5, 0, x0 - gap - 0.5, y1, ink);				// y axis
		g.textAlign = 'center'; g.textBaseline = 'top'; g.fillStyle = ink;
		for (let i = 0, s = step(w, g.measureText('999').width + 6); i < w; i += s) {
			const x = x0 + (i + 0.5) * zoom;
			line(x, y1 + gap, x, y1 + gap + tick, ink);
			g.fillText(String(i), x, y1 + gap + tick);
		}
		g.textAlign = 'right'; g.textBaseline = 'middle';
		for (let j = 0, s = step(h, textH + 2); j < h; j++) {
			const first = layer && j % layer === 0;
			if (j % s && !first) continue;
			const y = (j + 0.5) * zoom;
			line(x0 - gap - tick, y, x0 - gap, y, first ? strong : ink);
			if (!first && layer && (j % layer) * zoom < textH) continue;	// too close to the layer's label
			g.fillStyle = first ? strong : ink;
			g.fillText(first ? `L${j / layer + 1} ${j}` : String(j), x0 - 2 * gap - tick, y);
		}
		for (let l = layer; layer && l < h; l += layer) line(x0, l * zoom, x0 + w * zoom, l * zoom, strong);	// the layers' boundaries
		return left;
	}

	hover(e) {
		const t = this.shown, v = this.values;
		if (!t || !v) return;
		const r = this.canvas.getBoundingClientRect();
		const x = Math.min(t.w - 1, Math.floor(((e.clientX - r.left) / r.width) * t.w));
		const y = Math.min(t.h - 1, Math.floor(((e.clientY - r.top) / r.height) * t.h));
		const k = y * t.w + x, f = (a) => (Math.abs(a) < 1e-3 && a !== 0 ? a.toExponential(3) : a.toFixed(4));
		this.tip.textContent = `texel (${x}, ${y}): particle ${k}\n${[0, 1, 2, 3].map((c) => f(v[4 * k + c])).join('  ')}`;
		this.tip.style.left = `${e.clientX + 14}px`;
		this.tip.style.top = `${e.clientY + 14}px`;
		this.tip.hidden = false;
	}
}
