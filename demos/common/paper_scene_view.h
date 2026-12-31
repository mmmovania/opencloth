// Last modified: 31 December 2026
// demos/common/paper_scene_view.h: the scenes after the papers' figures
// (opencloth/paper_scenes.h, #97) in a demo. PaperSceneView draws one, in
// one of two views:
//   * as the paper's figure (the default): a piece with texture coordinates
//     in a dark blue fabric printed with rows of "inextensibility of cloth"
//     and its label large in yellow (ESIC figure 1's patches); one without,
//     a light grey mesh with its warp and weft drawn (Provot's figures)
//   * stretch: each piece coloured by its stretch, blue (none) through cream
//     (half of the scene's colour_scale) to red (colour_scale or more)
// with the ground, the scene's lines (the flags' poles) and each piece's
// pinned particles as small red crosses.
// PaperSceneRunner runs a demo's paper scenes before its own: P the next
// (after the last, the demo's own scene, then the first again), R restarts,
// V the view, N the next resolution (a scene that offers one: XPBD's figure),
// the left mouse button drags a piece (PaperScene::Grab) or turns the camera,
// the title the scene and its status. One step a frame at most: a heavy scene
// (XPBD's figure at 64 x 64) runs in slow motion rather than falling behind
// (catching up five steps a frame, it fell ever further behind).
//
//   PaperSceneRunner papers(viewer, { kProvotSheets, kProvotFlags }, PaperIntegrator::kVerlet);
//   while (viewer.NextFrame()) {
//       if (papers.Frame(viewer, "explicit Euler")) continue;   // a paper scene had the frame
//       if (papers.Left()) restart();                            // back to the demo's own
//       ... the demo's own scene ...
#pragma once

#include "viewer.h"

#include "opencloth/paper_scenes.h"
#include "opencloth/stepping.h"

#include <algorithm>
#include <cmath>
#include <cctype>
#include <cstdio>
#include <memory>
#include <cstring>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

// looks at the scene from its own camera
inline void ShowPaperScene(Viewer& viewer, const opencloth::PaperScene& s) { viewer.SetView(s.look_at, s.distance, s.yaw, s.pitch); }

// the colour of a stretch t of the scale (0..1 and more): blue, cream, red
inline void StretchColor(float t, float* rgb) {
	static const float kBlue[3] = { 0x1d / 255.0f, 0x2b / 255.0f, 0xd8 / 255.0f };
	static const float kCream[3] = { 0xe8 / 255.0f, 0xe4 / 255.0f, 0xdc / 255.0f };
	static const float kRed[3] = { 0xe0 / 255.0f, 0x33 / 255.0f, 0x1f / 255.0f };
	t = std::min(std::max(t, 0.0f), 1.0f);
	const float* a = t < 0.5f ? kBlue : kCream;
	const float* b = t < 0.5f ? kCream : kRed;
	const float u = t < 0.5f ? 2 * t : 2 * t - 1;
	for (int c = 0; c < 3; c++) rgb[c] = a[c] + (b[c] - a[c]) * u;
}

// The fabric of ESIC's figure 1: size x size texels (rgb, the top row
// first), dark blue, rows of "inextensibility of cloth" in light blue, the
// label large in the middle in yellow; letters from a 5 x 8 pixel font
inline std::vector<unsigned char> FabricTexture(const std::string& label, int size = 512) {
	struct Glyph { char c; const char* rows[8]; };		// 7 rows above the baseline, 1 below
	static const Glyph kGlyphs[] = {
		{ 'i', { "00100", "00000", "01100", "00100", "00100", "00100", "01110", "00000" } },
		{ 'n', { "00000", "00000", "10110", "11001", "10001", "10001", "10001", "00000" } },
		{ 'e', { "00000", "00000", "01110", "10001", "11111", "10000", "01110", "00000" } },
		{ 'x', { "00000", "00000", "10001", "01010", "00100", "01010", "10001", "00000" } },
		{ 't', { "01000", "01000", "11100", "01000", "01000", "01001", "00110", "00000" } },
		{ 's', { "00000", "00000", "01111", "10000", "01110", "00001", "11110", "00000" } },
		{ 'b', { "10000", "10000", "10110", "11001", "10001", "10001", "11110", "00000" } },
		{ 'l', { "01100", "00100", "00100", "00100", "00100", "00100", "01110", "00000" } },
		{ 'y', { "00000", "00000", "10001", "10001", "10001", "01111", "00001", "01110" } },
		{ 'o', { "00000", "00000", "01110", "10001", "10001", "10001", "01110", "00000" } },
		{ 'f', { "00110", "01001", "01000", "11100", "01000", "01000", "01000", "00000" } },
		{ 'c', { "00000", "00000", "01110", "10000", "10000", "10001", "01110", "00000" } },
		{ 'h', { "10000", "10000", "10110", "11001", "10001", "10001", "10001", "00000" } },
		{ '0', { "01110", "10001", "10011", "10101", "11001", "10001", "01110", "00000" } },
		{ '1', { "00100", "01100", "00100", "00100", "00100", "00100", "01110", "00000" } },
		{ '.', { "00000", "00000", "00000", "00000", "00000", "01100", "01100", "00000" } },
		{ '%', { "11000", "11001", "00010", "00100", "01000", "10011", "00011", "00000" } },
	};
	std::vector<unsigned char> rgb(std::size_t(3 * size * size));
	auto fill = [&](int x0, int y0, int w, int h, const unsigned char* c) {
		for (int y = std::max(0, y0); y < std::min(size, y0 + h); y++)
			for (int x = std::max(0, x0); x < std::min(size, x0 + w); x++)
				std::memcpy(&rgb[std::size_t(3 * (y * size + x))], c, 3);
	};
	// a stroke of half width r from (ax, ay) to (bx, by), round ended
	auto stroke = [&](float ax, float ay, float bx, float by, float r, const unsigned char* c) {
		const float dx = bx - ax, dy = by - ay, d2 = dx * dx + dy * dy;
		for (int y = std::max(0, int(std::min(ay, by) - r)); y <= std::min(size - 1, int(std::max(ay, by) + r)); y++)
			for (int x = std::max(0, int(std::min(ax, bx) - r)); x <= std::min(size - 1, int(std::max(ax, bx) + r)); x++) {
				const float px = float(x) + 0.5f - ax, py = float(y) + 0.5f - ay;
				const float t = d2 > 0 ? std::min(std::max((px * dx + py * dy) / d2, 0.0f), 1.0f) : 0.0f;
				const float ex = px - t * dx, ey = py - t * dy;
				if (ex * ex + ey * ey <= r * r) std::memcpy(&rgb[std::size_t(3 * (y * size + x))], c, 3);
			}
	};
	// text from (x, y), its top left corner, 'scale' texels a font pixel:
	// small text in squares; large text as strokes joining each lit pixel to
	// its lit neighbours (right, below, and diagonally where no corner joins
	// them), so the large letters are drawn as lines rather than blocks
	auto text = [&](const char* s, int x, int y, int scale, const unsigned char* c) {
		for (int k = 0; s[k]; k++, x += 6 * scale)
			for (const Glyph& g : kGlyphs) {
				if (g.c != s[k]) continue;
				auto lit = [&](int row, int col) { return row >= 0 && row < 8 && col >= 0 && col < 5 && g.rows[row][col] == '1'; };
				for (int row = 0; row < 8; row++)
					for (int col = 0; col < 5; col++) {
						if (!lit(row, col)) continue;
						if (scale < 4) { fill(x + col * scale, y + row * scale, scale, scale, c); continue; }
						const float f = float(scale), cx = float(x) + (float(col) + 0.5f) * f, cy = float(y) + (float(row) + 0.5f) * f, r = 0.55f * f;
						stroke(cx, cy, cx, cy, r, c);
						if (lit(row, col + 1)) stroke(cx, cy, cx + f, cy, r, c);
						if (lit(row + 1, col)) stroke(cx, cy, cx, cy + f, r, c);
						if (lit(row + 1, col + 1) && !lit(row, col + 1) && !lit(row + 1, col)) stroke(cx, cy, cx + f, cy + f, r, c);
						if (lit(row + 1, col - 1) && !lit(row, col - 1) && !lit(row + 1, col)) stroke(cx, cy, cx - f, cy + f, r, c);
					}
			}
	};
	static const unsigned char kNavy[3] = { 0x22, 0x34, 0x63 }, kLight[3] = { 0xa9, 0xd3, 0xf5 }, kYellow[3] = { 0xf2, 0xc2, 0x30 };
	fill(0, 0, size, size, kNavy);
	const int small = std::max(1, size / 256), line = 6 * small * 25;		// "inextensibility of cloth " is 25 letters
	for (int r = 0; r * 16 * small < size; r++)
		for (int x = (r % 2 ? -line / 2 : 0); x < size; x += line)
			text("inextensibility of cloth", x + 2 * small, r * 16 * small + 4 * small, small, kLight);
	// the label: about 70 % of the width, centred
	const int n = int(label.size()), big = std::max(1, int(0.7f * float(size) / float(6 * n - 1)));
	text(label.c_str(), (size - (6 * n - 1) * big) / 2, (size - 7 * big) / 2, big, kYellow);
	return rgb;
}

class PaperSceneView {
public:
	bool stretch = false;		// false: the fabric
	// the flag's picture in place of the emblem (AVBD's figure 5): a binary
	// PPM file (P6, 8 bits), from the demos' --flag-texture (a function's
	// static: the Visual Studio projects build as C++14, without inline variables)
	static std::string& FlagTexture() { static std::string path; return path; }
	static bool ReadPpm(const std::string& path, std::vector<unsigned char>& rgb, int& w, int& h) {
		std::FILE* f = std::fopen(path.c_str(), "rb");
		if (!f) { std::fprintf(stderr, "cannot open %s\n", path.c_str()); return false; }
		char magic[3] = { 0 };
		int maxval = 0;
		const bool ok = std::fscanf(f, "%2s", magic) == 1 && std::string(magic) == "P6";
		auto number = [&](int& out) {		// skips white space and # comments
			int c = std::fgetc(f);
			while (c == '#' || std::isspace(c)) {
				if (c == '#') while (c != '\n' && c != EOF) c = std::fgetc(f);
				c = std::fgetc(f);
			}
			std::ungetc(c, f);
			return std::fscanf(f, "%d", &out) == 1;
		};
		bool good = ok && number(w) && number(h) && number(maxval) && maxval == 255 && w > 0 && h > 0;
		if (good) {
			std::fgetc(f);		// the one white space before the pixels
			rgb.resize(std::size_t(3 * w * h));
			good = std::fread(rgb.data(), 1, rgb.size(), f) == rgb.size();
		}
		std::fclose(f);
		if (!good) std::fprintf(stderr, "%s: not an 8-bit binary PPM (P6)\n", path.c_str());
		return good;
	}
	// The flag's emblem (an original design, OpenCloth's own): on white, a
	// red ring at the right and a blue wave across, both softly shaded
	static std::vector<unsigned char> EmblemTexture(int size = 512) {
		std::vector<unsigned char> rgb(std::size_t(3 * size * size));
		const float aspect = 1.5f / 0.9f;		// the flag's width over its height: round on the flag
		for (int y = 0; y < size; y++)
			for (int x = 0; x < size; x++) {
				const float u = (float(x) + 0.5f) / float(size), v = (float(y) + 0.5f) / float(size);
				float c[3] = { 0.97f, 0.97f, 0.96f };
				// the ring: about (0.62, 0.5), radius 0.27 of the height, 0.07 thick
				const float rx = (u - 0.62f) * aspect, ry = v - 0.5f, r = std::sqrt(rx * rx + ry * ry), dr = std::fabs(r - 0.27f);
				if (dr < 0.07f) {
					const float t = dr / 0.07f, shade = 1.0f - 0.35f * t * t;
					c[0] = 0.80f * shade; c[1] = 0.10f * shade; c[2] = 0.18f * shade;
				}
				// the wave: from u 0.12 to 0.9, a sine of 1.3 periods, 0.06 thick, over the ring
				if (u > 0.12f && u < 0.9f) {
					const float wave = 0.5f + 0.16f * std::sin(6.2831853f * 1.3f * (u - 0.12f)), dw = std::fabs(v - wave);
					const float taper = std::min(std::min((u - 0.12f) / 0.08f, (0.9f - u) / 0.08f), 1.0f);
					if (dw < 0.06f * taper) {
						const float t = dw / (0.06f * taper), shade = 1.0f - 0.35f * t * t;
						c[0] = 0.18f * shade; c[1] = 0.40f * shade; c[2] = 0.82f * shade;
					}
				}
				for (int k = 0; k < 3; k++) rgb[std::size_t(3 * (y * size + x) + k)] = (unsigned char)(std::min(c[k], 1.0f) * 255.0f);
			}
		return rgb;
	}
	// The meshless sleeve's fabric: a tartan, one repeat of the sett over the
	// texture (the scene repeats it), warp and weft stripes alike, each
	// thread's colour where warp and weft cross in a 2/2 twill
	static std::vector<unsigned char> TartanTexture(int size = 512) {
		// the sett: bands of (colour, width in 1/64 of the repeat), mirrored
		static const float colours[5][3] = { { 0.80f, 0.62f, 0.36f }, { 0.55f, 0.36f, 0.18f }, { 0.93f, 0.86f, 0.70f }, { 0.36f, 0.42f, 0.55f }, { 0.70f, 0.30f, 0.16f } };
		static const int bands[][2] = { { 0, 12 }, { 1, 6 }, { 2, 2 }, { 1, 6 }, { 0, 4 }, { 3, 1 }, { 0, 4 }, { 4, 1 } };		// half the sett: 36 of 64, mirrored
		auto colour = [&](float t) {		// t in 0..1 across the repeat
			float x = std::fmod(t, 1.0f) * 72.0f;
			if (x >= 36.0f) x = 72.0f - x;
			for (const auto& b : bands) {
				if (x < float(b[1])) return colours[b[0]];
				x -= float(b[1]);
			}
			return colours[0];
		};
		std::vector<unsigned char> rgb(std::size_t(3 * size * size));
		for (int y = 0; y < size; y++)
			for (int x = 0; x < size; x++) {
				const float u = (float(x) + 0.5f) / float(size), v = (float(y) + 0.5f) / float(size);
				const bool warp_on_top = (((x / 2) + (y / 2)) % 4) < 2;		// the twill's diagonal ribs
				const float* a = colour(u);
				const float* b = colour(v);
				const float* top = warp_on_top ? a : b;
				const float shade = warp_on_top ? 1.0f : 0.92f;
				for (int c = 0; c < 3; c++) rgb[std::size_t(3 * (y * size + x) + c)] = (unsigned char)(std::min(0.6f * top[c] * shade + 0.4f * 0.5f * (a[c] + b[c]), 1.0f) * 255.0f);
			}
		return rgb;
	}
	// OGC's figure 10's floor: 16 m of half-metre squares, two greys, fading into
	// the backdrop's colour towards the edges
	static std::vector<unsigned char> GreyFloorTexture(const float* back, int size = 512) {
		std::vector<unsigned char> rgb(std::size_t(3 * size * size));
		for (int y = 0; y < size; y++)
			for (int x = 0; x < size; x++) {
				const float u = (float(x) + 0.5f) / float(size) * 16 - 8, v = (float(y) + 0.5f) / float(size) * 16 - 8;
				const bool light = ((int(std::floor(2 * u)) + int(std::floor(2 * v))) & 1) != 0;
				const float r = std::sqrt(u * u + v * v), t = std::min(std::max((r - 3.0f) / 5.0f, 0.0f), 1.0f), fade = t * t * (3 - 2 * t);
				const float check = light ? 0.86f : 0.58f;
				for (int c = 0; c < 3; c++) rgb[std::size_t(3 * (y * size + x) + c)] = (unsigned char)(std::min(check + (back[c] - check) * fade, 1.0f) * 255.0f);
			}
		return rgb;
	}
	// AVBD's figure 5's floor: 16 m of 1 m squares, blue grey and pale blue,
	// fading into the sky's colour towards the edges
	static std::vector<unsigned char> SkyFloorTexture(int size = 512) {
		std::vector<unsigned char> rgb(std::size_t(3 * size * size));
		const float sky[3] = { 0.70f, 0.78f, 0.95f };
		for (int y = 0; y < size; y++)
			for (int x = 0; x < size; x++) {
				const float u = (float(x) + 0.5f) / float(size) * 16 - 8, v = (float(y) + 0.5f) / float(size) * 16 - 8;
				const bool light = ((int(std::floor(u)) + int(std::floor(v))) & 1) != 0;
				const float r = std::sqrt(u * u + v * v), t = std::min(std::max((r - 3.0f) / 5.0f, 0.0f), 1.0f), fade = t * t * (3 - 2 * t);
				const float check[3] = { light ? 0.86f : 0.52f, light ? 0.88f : 0.56f, light ? 0.97f : 0.78f };
				for (int c = 0; c < 3; c++) rgb[std::size_t(3 * (y * size + x) + c)] = (unsigned char)(std::min(check[c] + (sky[c] - check[c]) * fade, 1.0f) * 255.0f);
			}
		return rgb;
	}

	~PaperSceneView() {
		if (!textures_.empty()) glDeleteTextures(GLsizei(textures_.size()), textures_.data());
		if (floor_texture_) glDeleteTextures(1, &floor_texture_);
	}

	void Draw(Viewer& viewer, const opencloth::PaperScene& s) {
		if (s.panel_columns > 0) {
			DrawPanels(viewer, s);
			return;
		}
		Textures(viewer, s);
		if (s.backdrop) {
			DrawBackdrop(viewer, s);
			return;
		}
		viewer.DrawScene(DemoEllipsoid(), false);
		std::vector<float> pins;
		for (std::size_t k = 0; k < s.pieces.size(); k++) {
			const opencloth::Cloth& cloth = s.pieces[k];
			const opencloth::ParticleData& p = cloth.particles;
			colors_.resize(3 * p.size());
			const bool fabric = !stretch && k < s.uvs.size();
			const bool mesh = !stretch && !fabric;
			if (fabric) {
				std::fill(colors_.begin(), colors_.end(), 1.0f);
			} else if (mesh) {
				for (std::size_t i = 0; i < p.size(); i++)
					for (int c = 0; c < 3; c++) colors_[3 * i + std::size_t(c)] = s.PieceColor(k)[c];
				if (s.warp_and_weft) AddWarpAndWeft(cloth, edges_);
			} else {
				opencloth::ParticleStretch(cloth, stretch_);
				for (std::size_t i = 0; i < p.size(); i++) StretchColor(stretch_[i] / float(s.color_scale), &colors_[3 * i]);
			}
			viewer.DrawSurface(cloth, colors_, nullptr, fabric ? textures_[k] : 0, fabric ? s.uvs[k].data() : nullptr);
			const float r = 0.03f;
			for (std::uint32_t i : cloth.pinned) {
				const float x = float(p.x[i]), y = float(p.y[i]), z = float(p.z[i]);
				pins.insert(pins.end(), { x - r, y, z, x + r, y, z, x, y - r, z, x, y + r, z, x, y, z - r, x, y, z + r });
			}
		}
		viewer.DrawLineList(pins, 0.88f, 0.2f, 0.12f);
		if (!edges_.empty()) viewer.DrawLineList(edges_, 0.25f, 0.27f, 0.32f);
		edges_.clear();
		DrawSceneLines(viewer, s);
	}

private:
	// the scene's lines (the flags' poles, SBD's handles) in their colour
	static void DrawSceneLines(Viewer& viewer, const opencloth::PaperScene& s) {
		if (s.lines.empty()) return;
		std::vector<float> lines;
		for (const opencloth::Vec3& v : s.lines) lines.insert(lines.end(), { float(v.x), float(v.y), float(v.z) });
		viewer.DrawLineList(lines, s.line_color[0], s.line_color[1], s.line_color[2]);
	}
	// a texture for each piece: its fabric, by the scene's name for it
	void Textures(Viewer& viewer, const opencloth::PaperScene& s) {
		if (labels_ == s.labels && fabric_ == s.fabric) return;
		if (!textures_.empty()) glDeleteTextures(GLsizei(textures_.size()), textures_.data());
		textures_.clear();
		for (const std::string& label : s.labels) {
			if (s.fabric == "tiles") textures_.push_back(viewer.CreateTexture(TilesTexture(), 1024, 1024));
			else if (s.fabric == "speckle") textures_.push_back(viewer.CreateTexture(SpeckleTexture(), 512, 512));
			else if (s.fabric == "tartan") textures_.push_back(viewer.CreateTexture(TartanTexture(), 512, 512));
			else if (s.fabric == "emblem") {		// AVBD's flag: an image of the user's (--flag-texture), else the emblem
				int w = 0, h = 0;
				std::vector<unsigned char> image;
				if (!FlagTexture().empty() && ReadPpm(FlagTexture(), image, w, h)) textures_.push_back(viewer.CreateTexture(image, w, h));
				else textures_.push_back(viewer.CreateTexture(EmblemTexture(), 512, 512));
			}
			else {
				std::string text;		// "10 %" -> "10%", as on the figure's patches
				for (char c : label) if (c != ' ') text += c;
				textures_.push_back(viewer.CreateTexture(FabricTexture(text), 512, 512));
			}
		}
		labels_ = s.labels;
		fabric_ = s.fabric;
	}
	// Baraff and Witkin's figures' look (backdrop): one picture filling the
	// window in the backdrop's colour from the scene's camera, the solids, the
	// pieces in their fabric (or the stretch colours); no floor, no labels
	void DrawBackdrop(Viewer& viewer, const opencloth::PaperScene& s) {
		const float* b = s.backdrop_color;
		viewer.ClearWindow(b[0], b[1], b[2]);
		viewer.Panel(0, 1, 1, viewer.WindowAspect(), s.look_at, b[0], b[1], b[2]);
		std::vector<float> key;		// the solids' meshes, made again when the solids change
		for (const opencloth::PaperScene::Solid& c : s.solids)
			key.insert(key.end(), { float(c.base.x), float(c.base.y), float(c.base.z), float(c.radius), float(c.height), float(c.rounding), c.lying ? 1.0f : 0.0f });
		if (key != solids_key_) {
			solids_.clear();
			for (const opencloth::PaperScene::Solid& c : s.solids) solids_.push_back(SolidMesh(c));
			solids_key_ = key;
		}
		if (s.backdrop_floor) {		// OGC's figure 10's: grey squares to the backdrop's colour far off
			if (!grey_floor_texture_) grey_floor_texture_ = viewer.CreateTexture(GreyFloorTexture(s.backdrop_color), 512, 512);
			if (floor_.particles.size() == 0) {
				floor_ = opencloth::MakeGrid(FloorGrid());
				floor_uv_ = { 0, 0, 1, 0, 0, 1, 1, 1 };
			}
			const float half = 8.0f;
			floor_.particles.set_position(0, -half, 0, -half);
			floor_.particles.set_position(1, half, 0, -half);
			floor_.particles.set_position(2, -half, 0, half);
			floor_.particles.set_position(3, half, 0, half);
			viewer.DrawSurface(floor_, std::vector<float>(12, 1.0f), nullptr, grey_floor_texture_, floor_uv_.data());
		}
		for (std::size_t k = 0; k < solids_.size(); k++) {
			const float* c = s.solids[k].color;
			std::vector<float> colors(3 * solids_[k].num_particles());
			for (std::size_t i = 0; i < colors.size(); i++) colors[i] = c[i % 3];
			viewer.DrawSurface(solids_[k], colors);
		}
		for (std::size_t k = 0; k < s.pieces.size(); k++) {
			const opencloth::Cloth& cloth = s.pieces[k];
			const opencloth::ParticleData& p = cloth.particles;
			colors_.resize(3 * p.size());
			const bool fabric = !stretch && k < s.uvs.size();
			if (fabric) std::fill(colors_.begin(), colors_.end(), 1.0f);
			else if (!stretch) {		// the figure's colour (SBD's red), its edges drawn over it
				for (std::size_t i = 0; i < p.size(); i++)
					for (int c = 0; c < 3; c++) colors_[3 * i + std::size_t(c)] = s.PieceColor(k)[c];
				if (s.warp_and_weft) AddWarpAndWeft(cloth, edges_);
			} else {
				opencloth::ParticleStretch(cloth, stretch_);
				for (std::size_t i = 0; i < p.size(); i++) StretchColor(stretch_[i] / float(s.color_scale), &colors_[3 * i]);
			}
			viewer.DrawSurface(cloth, colors_, nullptr, fabric ? textures_[k] : 0, fabric ? s.uvs[k].data() : nullptr);
		}
		if (!edges_.empty()) viewer.DrawLineList(edges_, 0.12f, 0.0f, 0.0f);
		edges_.clear();
		DrawSceneLines(viewer, s);
		viewer.EndPanels();
	}
	// an upright cylinder with rounded edges, as a grid of particles revolved
	// about its axis (for DrawSurface): the bottom's centre, out to the edge,
	// round it, up the side, round the top edge, in to the top's centre
	static opencloth::Cloth SolidMesh(const opencloth::PaperScene::Solid& c) {
		std::vector<std::pair<float, float>> profile;		// (distance from the axis, height)
		const float R = float(c.radius), H = float(c.height), r = std::max(float(c.rounding), 1e-4f);
		profile.push_back({ 0.0f, 0.0f });
		for (int k = 0; k <= 6; k++) {		// the bottom edge's quarter circle
			const float a = -1.5707963f + 1.5707963f * float(k) / 6;
			profile.push_back({ R - r + r * std::cos(a), r + r * std::sin(a) });
		}
		for (int k = 0; k <= 6; k++) {		// the top edge's
			const float a = 1.5707963f * float(k) / 6;
			profile.push_back({ R - r + r * std::cos(a), H - r + r * std::sin(a) });
		}
		profile.push_back({ 0.0f, H });
		opencloth::GridDesc g;
		g.nx = 40;
		g.ny = int(profile.size()) - 1;
		opencloth::Cloth mesh = opencloth::MakeGrid(g);
		for (int j = 0; j <= g.ny; j++)
			for (int i = 0; i <= g.nx; i++) {
				const float t = 6.2831853f * float(i) / float(g.nx);
				const float d = profile[std::size_t(j)].first;
				const float along = profile[std::size_t(j)].second;
				if (c.lying)		// its axis along +z (OGC's cylinder)
					mesh.particles.set_position(std::size_t(j * (g.nx + 1) + i), float(c.base.x) + d * std::cos(t), float(c.base.y) + d * std::sin(t), float(c.base.z) + along);
				else
					mesh.particles.set_position(std::size_t(j * (g.nx + 1) + i), float(c.base.x) + d * std::cos(t), float(c.base.y) + along, float(c.base.z) + d * std::sin(t));
			}
		return mesh;
	}
	// Baraff and Witkin's figure 1's fabric: 5 x 5 tiles on the cloth, each
	// a light square with a soft grey edge and four blue drops in a ring
	static std::vector<unsigned char> TilesTexture(int size = 1024) {
		std::vector<unsigned char> rgb(std::size_t(3 * size * size));
		const int tiles = 5;
		const float tile = float(size) / float(tiles);
		for (int y = 0; y < size; y++)
			for (int x = 0; x < size; x++) {
				float u = std::fmod(float(x) + 0.5f, tile) / tile, v = std::fmod(float(y) + 0.5f, tile) / tile;		// 0..1 in the tile
				const float edge = std::min(std::min(u, 1 - u), std::min(v, 1 - v));		// to the tile's edge
				float c[3] = { 0.80f, 0.80f, 0.82f };
				if (edge > 0.06f) { c[0] = c[1] = 0.93f; c[2] = 0.94f; }		// the light square
				else if (edge > 0.035f) { c[0] = c[1] = 0.70f; c[2] = 0.72f; }	// its grey rim
				// the motif: four drops about the middle, blue, dark rimmed
				for (int k = 0; k < 4; k++) {
					const float cx = 0.5f + ((k & 1) ? 0.09f : -0.09f), cy = 0.5f + ((k & 2) ? 0.10f : -0.10f);
					const float d = std::sqrt((u - cx) * (u - cx) + (v - cy) * (v - cy));
					if (d < 0.085f) {
						const float t = d / 0.085f;
						const float shade = t > 0.8f ? 0.35f : 0.75f - 0.3f * t;		// rim darker, a highlight inside
						c[0] = 0.25f * shade + 0.05f; c[1] = 0.25f * shade + 0.08f; c[2] = 0.55f + 0.4f * shade;
						if (t < 0.35f && (u - cx) < 0 && (v - cy) < 0) { c[0] = 0.65f; c[1] = 0.7f; c[2] = 0.95f; }
					}
				}
				for (int k = 0; k < 3; k++) rgb[std::size_t(3 * (y * size + x) + k)] = (unsigned char)(std::min(c[k], 1.0f) * 255.0f);
			}
		return rgb;
	}
	// Baraff and Witkin's figure 2's fabric: a fine speckle of navy, blue-grey
	// and white (xorshift32, the same in every run and in the web page)
	static std::vector<unsigned char> SpeckleTexture(int size = 512) {
		std::vector<unsigned char> rgb(std::size_t(3 * size * size));
		std::uint32_t state = 12345u;
		const unsigned char colors[4][3] = { { 0x3a, 0x40, 0x70 }, { 0x7c, 0x84, 0xa8 }, { 0xb0, 0xb6, 0xcc }, { 0x5a, 0x60, 0x8c } };
		for (int y = 0; y < size; y += 2)
			for (int x = 0; x < size; x += 2) {
				state ^= state << 13; state ^= state >> 17; state ^= state << 5;
				const unsigned char* c = colors[state % 4];
				for (int dy = 0; dy < 2; dy++)
					for (int dx = 0; dx < 2; dx++)
						for (int k = 0; k < 3; k++) rgb[std::size_t(3 * ((y + dy) * size + x + dx) + k)] = c[k];
			}
		return rgb;
	}

	std::string fabric_;
	std::vector<opencloth::Cloth> solids_;
	std::vector<float> solids_key_;

	// XPBD's figure 6's look (panel_columns > 0): each piece in its own panel
	// on black, on a checkered floor with a spotlight's circle, its flat
	// shadow from the light above and in front, its rod; the window white
	// between the panels, as a page
	void DrawPanels(Viewer& viewer, const opencloth::PaperScene& s) {
		using opencloth::Vec3;
		if (s.panel_wireframe) {
			DrawWirePanels(viewer, s);
			return;
		}
		if (!floor_texture_) {
			floor_texture_ = viewer.CreateTexture(FloorTexture(), 512, 512);
			floor_ = opencloth::MakeGrid(FloorGrid());
			floor_uv_ = { 0, 0, 1, 0, 0, 1, 1, 1 };
		}
		// the rods: made again every frame when they move with the scene (a
		// rod given its panel: AVBD's poles), else once
		const bool moving = !s.rods.empty() && s.rods[0].panel >= 0;
		if (rods_.size() != s.rods.size() || moving) {
			rods_.clear();
			for (const opencloth::PaperScene::Rod& r : s.rods) rods_.push_back(Tube(r.a, r.b, r.radius));
		}
		const bool flag_look = s.panel_look == "flag";
		if (!s.uvs.empty()) Textures(viewer, s);		// the pieces' fabric (AVBD's flag, the meshless sleeve's tartan)
		if (flag_look && !sky_floor_texture_) sky_floor_texture_ = viewer.CreateTexture(SkyFloorTexture(), 512, 512);
		const int rows = int((s.pieces.size() + std::size_t(s.panel_columns) - 1) / std::size_t(s.panel_columns));
		// the look: XPBD's spotlight (black, a checkered floor in a circle of
		// light), PD's figure 4's sky (light blue over a white floor) or its
		// figure 5's studio (pale grey, the triangles' edges drawn)
		const bool spotlight = s.panel_look != "sky" && s.panel_look != "studio" && !flag_look, studio = s.panel_look == "studio";
		const float sky[3] = { 0.55f, 0.71f, 0.87f }, room[3] = { 0.90f, 0.91f, 0.92f }, flag_sky[3] = { 0.70f, 0.78f, 0.95f };
		const float* back = studio ? room : flag_look ? flag_sky : sky;
		viewer.ClearWindow(0.97f, 0.97f, 0.97f);
		for (std::size_t k = 0; k < s.pieces.size(); k++) {
			const opencloth::Cloth& cloth = s.pieces[k];
			const opencloth::ParticleData& p = cloth.particles;
			Vec3 held(0, 0, 0);
			for (std::uint32_t i : cloth.pinned) held = held + Vec3(p.x[i], p.y[i], p.z[i]);
			if (!cloth.pinned.empty()) held = held * (opencloth::Real(1) / opencloth::Real(cloth.pinned.size()));
			if (k < s.panel_centres.size()) held = s.panel_centres[k];
			if (spotlight) viewer.Panel(int(k), s.panel_columns, rows, s.panel_aspect, held + s.panel_target, 0.03f, 0.03f, 0.035f);
			else viewer.Panel(int(k), s.panel_columns, rows, s.panel_aspect, held + s.panel_target, back[0], back[1], back[2]);
			// the floor under the piece: the spotlight's circle about it, or plain
			opencloth::ParticleData& f = floor_.particles;
			const float half = spotlight ? 4.0f : flag_look ? 8.0f : 40.0f;
			const float corners[4][2] = { { -half, -half }, { half, -half }, { -half, half }, { half, half } };
			for (int c = 0; c < 4; c++) f.set_position(std::size_t(c), held.x + corners[c][0], 0, held.z + corners[c][1]);
			if (spotlight) viewer.DrawSurface(floor_, std::vector<float>(12, 1.0f), nullptr, floor_texture_, floor_uv_.data());
			else if (flag_look) viewer.DrawSurface(floor_, std::vector<float>(12, 1.0f), nullptr, sky_floor_texture_, floor_uv_.data());
			else viewer.DrawSurface(floor_, std::vector<float>(12, studio ? 0.97f : 0.94f));
			// the shadow: the piece flattened onto the floor from the light
			const Vec3 light = held + Vec3(0.4f, 3.0f, 1.6f);
			shadow_ = cloth;
			opencloth::ParticleData& q = shadow_.particles;
			for (std::size_t i = 0; i < q.size(); i++) {
				const Vec3 x(p.x[i], p.y[i], p.z[i]);
				const opencloth::Real t = light.y / std::max(light.y - x.y, opencloth::Real(1e-3));
				const Vec3 on = light + (x - light) * t;
				q.set_position(i, on.x, 0.012f, on.z);		// clear of the floor in the depth buffer
			}
			// each flattened triangle turned to face up: a closed piece (Meshless
			// FEM's bars) flattens into triangles facing both ways, whose normals
			// cancel and left the shadow speckled
			for (std::size_t t = 0; t < shadow_.num_triangles(); t++) {
				std::uint32_t* tri = &shadow_.triangles[3 * t];
				const Vec3 a(q.x[tri[0]], 0, q.z[tri[0]]), b(q.x[tri[1]], 0, q.z[tri[1]]), c(q.x[tri[2]], 0, q.z[tri[2]]);
				if (opencloth::Cross(b - a, c - a).y < 0) std::swap(tri[1], tri[2]);
			}
			if (s.panel_look != "sky" && !flag_look && s.uvs.empty()) viewer.DrawSurface(shadow_, std::vector<float>(3 * q.size(), spotlight ? 0.5f : 0.72f));		// the sky's figure shows none
			// the rod (XPBD's), or the panel's rods (AVBD's pole, dark)
			if (moving) {
				for (std::size_t r = 0; r < rods_.size(); r++)
					if (s.rods[r].panel == int(k)) viewer.DrawSurface(rods_[r], std::vector<float>(3 * rods_[r].num_particles(), 0.18f));
			} else if (k < rods_.size()) {
				viewer.DrawSurface(rods_[k], std::vector<float>(3 * rods_[k].num_particles(), 0.8f));
			}
			// the cloth
			colors_.resize(3 * p.size());
			if (stretch) {
				opencloth::ParticleStretch(cloth, stretch_);
				for (std::size_t i = 0; i < p.size(); i++) StretchColor(stretch_[i] / float(s.color_scale), &colors_[3 * i]);
			} else {
				for (std::size_t i = 0; i < p.size(); i++)
					for (int c = 0; c < 3; c++) colors_[3 * i + std::size_t(c)] = s.PieceColor(k)[c];
			}
			const float back_side[3] = { 0.8f * colors_[0], 0.8f * colors_[1], 0.8f * colors_[2] };
			const bool fabric = !stretch && k < s.uvs.size() && k < textures_.size();
			if (fabric) std::fill(colors_.begin(), colors_.end(), 1.0f);
			if (fabric) viewer.DrawSurface(cloth, colors_, nullptr, textures_[k], s.uvs[k].data());
			else viewer.DrawSurface(cloth, colors_, stretch ? nullptr : back_side);
			if (studio && !stretch && s.warp_and_weft) {		// the triangles' edges, as PD's figure 5
				AddWarpAndWeft(cloth, edges_);
				viewer.DrawLineList(edges_, 0.25f, 0.27f, 0.3f);
				edges_.clear();
			}
			// its label and how far it hangs, at the top of the panel
			std::string label = k < s.labels.size() ? s.labels[k] : std::string();
			opencloth::Real low = p.y[0];
			for (std::size_t i = 0; i < p.size(); i++) low = std::min(low, p.y[i]);
			char text[128];
			std::snprintf(text, sizeof(text), "%s: %.2f m", label.c_str(), double(held.y - low));
			if (k < s.panel_labels.size()) std::snprintf(text, sizeof(text), "%s", s.panel_labels[k].c_str());
			if (spotlight) viewer.PanelLabel(text);
			else viewer.PanelLabel(text, 0.1f, 0.1f, 0.12f);
		}
		viewer.EndPanels();
	}
	// Desbrun et al.'s figure 7's look (panel_wireframe): white panels framed
	// in black, each piece's springs (structural and both shear diagonals) as
	// black lines, or its surface in the stretch colours (V); its label and
	// largest stretch at the top
	void DrawWirePanels(Viewer& viewer, const opencloth::PaperScene& s) {
		using opencloth::Vec3;
		const int rows = int((s.pieces.size() + std::size_t(s.panel_columns) - 1) / std::size_t(s.panel_columns));
		viewer.ClearWindow(1.0f, 1.0f, 1.0f);
		for (std::size_t k = 0; k < s.pieces.size(); k++) {
			const opencloth::Cloth& cloth = s.pieces[k];
			const opencloth::ParticleData& p = cloth.particles;
			Vec3 held(0, 0, 0);
			for (std::uint32_t i : cloth.pinned) held = held + Vec3(p.x[i], p.y[i], p.z[i]);
			if (!cloth.pinned.empty()) held = held * (opencloth::Real(1) / opencloth::Real(cloth.pinned.size()));
			viewer.Panel(int(k), s.panel_columns, rows, s.panel_aspect, held + s.panel_target, 1.0f, 1.0f, 1.0f);
			if (stretch) {
				colors_.resize(3 * p.size());
				opencloth::ParticleStretch(cloth, stretch_);
				for (std::size_t i = 0; i < p.size(); i++) StretchColor(stretch_[i] / float(s.color_scale), &colors_[3 * i]);
				viewer.DrawSurface(cloth, colors_);
			} else {
				edges_.clear();
				for (std::size_t e = 0; e < cloth.num_edges(); e++)
					for (int end = 0; end < 2; end++) {
						const std::uint32_t i = cloth.edges[2 * e + std::size_t(end)];
						edges_.insert(edges_.end(), { float(p.x[i]), float(p.y[i]), float(p.z[i]) });
					}
				viewer.DrawLineList(edges_, 0.0f, 0.0f, 0.0f);
				edges_.clear();
			}
			char text[64];
			std::snprintf(text, sizeof(text), "%s: %.1f %%", k < s.labels.size() ? s.labels[k].c_str() : "",
			              double(100 * opencloth::MaxStructuralStretch(cloth)));
			viewer.PanelLabel(text, 0.1f, 0.1f, 0.1f);
			viewer.PanelFrame(0.0f, 0.0f, 0.0f);
		}
		viewer.EndPanels();
	}
	static opencloth::GridDesc FloorGrid() {
		opencloth::GridDesc g;
		g.nx = g.ny = 1;
		g.size_u = g.size_v = 8;
		return g;
	}
	// 8 m of floor: 0.5 m squares, light grey and white within the
	// spotlight's circle (1.1 m, fading out to 1.7 m), dark outside
	static std::vector<unsigned char> FloorTexture(int size = 512) {
		std::vector<unsigned char> rgb(std::size_t(3 * size * size));
		for (int y = 0; y < size; y++)
			for (int x = 0; x < size; x++) {
				const float u = (float(x) + 0.5f) / float(size) * 8 - 4, v = (float(y) + 0.5f) / float(size) * 8 - 4;
				const bool light = ((int(std::floor(u / 0.5f)) + int(std::floor(v / 0.5f))) & 1) != 0;
				const float r = std::sqrt(u * u + v * v), t = std::min(std::max((r - 1.1f) / 0.6f, 0.0f), 1.0f);
				const float spot = 1.0f - t * t * (3 - 2 * t);		// smoothstep down
				const float base = light ? 0.97f : 0.80f, value = base * (0.16f + 0.84f * spot);
				for (int c = 0; c < 3; c++) rgb[std::size_t(3 * (y * size + x) + c)] = (unsigned char)(std::min(value, 1.0f) * 255.0f);
			}
		return rgb;
	}
	// a closed tube from a to b of radius r, as a grid of particles (for DrawSurface)
	static opencloth::Cloth Tube(const opencloth::Vec3& a, const opencloth::Vec3& b, opencloth::Real r) {
		using opencloth::Vec3;
		opencloth::GridDesc g;
		g.nx = 16;
		g.ny = 1;
		opencloth::Cloth tube = opencloth::MakeGrid(g);
		const Vec3 axis = opencloth::Normalize(b - a);
		const Vec3 side = opencloth::Normalize(opencloth::Cross(axis, std::fabs(axis.y) < 0.9f ? Vec3(0, 1, 0) : Vec3(1, 0, 0)));
		const Vec3 other = opencloth::Cross(axis, side);
		for (int j = 0; j <= 1; j++)
			for (int i = 0; i <= 16; i++) {
				const float t = 2 * 3.14159265f * float(i) / 16;
				const Vec3 x = (j ? b : a) + side * (r * std::cos(t)) + other * (r * std::sin(t));
				tube.particles.set_position(std::size_t(j * 17 + i), x.x, x.y, x.z);
			}
		return tube;
	}

	GLuint floor_texture_ = 0, sky_floor_texture_ = 0, grey_floor_texture_ = 0;
	opencloth::Cloth floor_, shadow_;
	std::vector<float> floor_uv_;
	std::vector<opencloth::Cloth> rods_;

	// the structural edges, a copy a little off each side of the cloth (along
	// the particles' normals), so that the surface does not hide them
	void AddWarpAndWeft(const opencloth::Cloth& cloth, std::vector<float>& out) {
		const opencloth::ParticleData& p = cloth.particles;
		normals_.assign(3 * p.size(), 0.0f);
		for (std::size_t t = 0; t + 2 < cloth.triangles.size(); t += 3) {
			const std::uint32_t a = cloth.triangles[t], b = cloth.triangles[t + 1], c = cloth.triangles[t + 2];
			const float ex = float(p.x[b] - p.x[a]), ey = float(p.y[b] - p.y[a]), ez = float(p.z[b] - p.z[a]);
			const float gx = float(p.x[c] - p.x[a]), gy = float(p.y[c] - p.y[a]), gz = float(p.z[c] - p.z[a]);
			const float n[3] = { ey * gz - ez * gy, ez * gx - ex * gz, ex * gy - ey * gx };
			for (std::uint32_t i : { a, b, c })
				for (int d = 0; d < 3; d++) normals_[3 * i + std::size_t(d)] += n[d];
		}
		for (std::size_t i = 0; i < p.size(); i++) {
			float* n = &normals_[3 * i];
			const float len = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
			for (int d = 0; d < 3; d++) n[d] = len > 0 ? 0.004f * n[d] / len : 0.0f;		// 4 mm
		}
		for (float side : { 1.0f, -1.0f })
			for (std::size_t e = 0; e < cloth.num_edges(); e++) {
				if (cloth.edge_kind[e] != opencloth::EdgeKind::Structural) continue;
				for (std::uint32_t i : { cloth.edges[2 * e], cloth.edges[2 * e + 1] })
					out.insert(out.end(), { float(p.x[i]) + side * normals_[3 * i], float(p.y[i]) + side * normals_[3 * i + 1],
					                        float(p.z[i]) + side * normals_[3 * i + 2] });
			}
	}

	std::vector<float> edges_, normals_;
	std::vector<std::string> labels_;
	std::vector<GLuint> textures_;
	std::vector<float> stretch_, colors_;
};

class PaperSceneRunner {
public:
	PaperSceneRunner(Viewer& viewer, std::vector<int> ids, opencloth::PaperIntegrator integrator = opencloth::PaperIntegrator::kExplicitEuler)
	    : ids_(std::move(ids)), integrator_(integrator) {
		viewer.GetView(view_target_, view_distance_, view_yaw_, view_pitch_);		// the demo's own camera
		Start(viewer);
	}
	bool Active() const { return current_ < ids_.size(); }
	// true the frame P went back to the demo's own scene (restart it)
	bool Left() const { return left_; }
	const opencloth::PaperScene* Scene() const { return scene_.get(); }

	// call first each frame: true if a paper scene had the frame (stepped,
	// drawn, titled), false if the demo's own scene should have it
	bool Frame(Viewer& viewer, const char* demo) {
		left_ = false;
		if (viewer.KeyPressed(GLFW_KEY_P)) {
			current_ = (current_ + 1) % (ids_.size() + 1);
			if (Active()) {
				Start(viewer);
			} else {
				scene_.reset();
				viewer.SetView(view_target_, view_distance_, view_yaw_, view_pitch_);
				left_ = true;
				return false;
			}
		}
		if (!Active()) return false;
		if (viewer.KeyPressed(GLFW_KEY_R)) Restart();
		if (viewer.KeyPressed(GLFW_KEY_V)) view_.stretch = !view_.stretch;
		if (viewer.KeyPressed(GLFW_KEY_N) && !scene_->resolutions.empty()) {		// the next resolution the scene offers
			const std::vector<int>& r = scene_->resolutions;
			std::size_t k = 0;
			while (k < r.size() && r[k] != scene_->resolution) k++;
			resolution_ = r[(k + 1) % r.size()];
			Restart();
		}
		// the mouse: the nearest particle of any piece under it, moved towards
		// the mouse while the button is held; empty space turns the camera
		std::vector<const opencloth::ParticleData*> parts;
		for (const opencloth::Cloth& c : scene_->pieces) parts.push_back(&c.particles);
		const Drag& grab = viewer.UpdateDrag(parts.data(), parts.size(), 0.05f);
		if (grab.index != -1) scene_->Grab(grab.piece, grab.index, grab.target);
		else scene_->Release();
		stepper_.AddTime(viewer.FrameSeconds());
		while (stepper_.TakeStep()) scene_->Step(stepper_.step);
		view_.Draw(viewer, *scene_);
		if (scene_->GrabbedPiece() >= 0 && scene_->panel_columns == 0) {		// (in panels, the grabbed particle follows the mouse alone)
			const opencloth::ParticleData& q = scene_->pieces[std::size_t(scene_->GrabbedPiece())].particles;
			const std::size_t i = std::size_t(scene_->GrabbedIndex());
			viewer.DrawMouseSpring(opencloth::Vec3(q.x[i], q.y[i], q.z[i]));
		}
		char title[640], grid[64] = "";
		if (scene_->resolution && !scene_->resolution_unit.empty()) std::snprintf(grid, sizeof(grid), ", %d %s (N)", scene_->resolution, scene_->resolution_unit.c_str());
		else if (scene_->resolution) std::snprintf(grid, sizeof(grid), ", %d x %d (N)", scene_->resolution, scene_->resolution);
		std::snprintf(title, sizeof(title), "OpenCloth demo: %s: %s%s, %s (V %s, P %s, R)", demo,
		              opencloth::PaperSceneName(ids_[current_]), grid, scene_->Status().c_str(), view_.stretch ? "the figure" : "the stretch",
		              current_ + 1 < ids_.size() ? "the next scene" : "the demo's own scene");
		viewer.SetTitle(title);
		return true;
	}

private:
	void Restart() { scene_ = opencloth::MakePaperScene(ids_[current_], integrator_, resolution_); }
	void Start(Viewer& viewer) {
		Restart();
		ShowPaperScene(viewer, *scene_);
	}

	std::vector<int> ids_;
	opencloth::PaperIntegrator integrator_;
	std::size_t current_ = 0;
	bool left_ = false;
	int resolution_ = 0;		// N's choice; 0 the scene's default
	std::unique_ptr<opencloth::PaperScene> scene_;
	PaperSceneView view_;
	opencloth::FixedTimeStep stepper_ = opencloth::FixedTimeStep(opencloth::Real(1) / 60, 1);
	opencloth::Vec3 view_target_;
	float view_distance_ = 10, view_yaw_ = 0, view_pitch_ = 0;
};
