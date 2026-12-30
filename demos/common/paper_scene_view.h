// Last modified: 30 December 2026
// demos/common/paper_scene_view.h: drawing a scene after a paper's figure
// (opencloth/paper_scenes.h, #97) in a demo, in one of two views:
//   * fabric (the default), as the paper's figure: each piece in a dark blue
//     fabric printed with rows of "inextensibility of cloth" and its label
//     large in yellow (ESIC figure 1's patches), lit
//   * stretch: each piece coloured by its stretch, blue (none) through cream
//     (half of the scene's colour_scale) to red (colour_scale or more)
// with the ground and each piece's pinned particles as small red crosses.
//
//   PaperSceneView view;
//   view.Draw(viewer, scene);          // after the steps, each frame
//   view.stretch = !view.stretch;      // switch the view
#pragma once

#include "viewer.h"

#include "opencloth/paper_scenes.h"

#include <algorithm>
#include <cstring>
#include <string>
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

	~PaperSceneView() {
		if (!textures_.empty()) glDeleteTextures(GLsizei(textures_.size()), textures_.data());
	}

	void Draw(Viewer& viewer, const opencloth::PaperScene& s) {
		viewer.DrawScene(DemoEllipsoid(), false);
		if (labels_ != s.labels) {		// a texture for each label
			if (!textures_.empty()) glDeleteTextures(GLsizei(textures_.size()), textures_.data());
			textures_.clear();
			for (const std::string& label : s.labels) {
				std::string text;		// "10 %" -> "10%", as on the figure's patches
				for (char c : label) if (c != ' ') text += c;
				textures_.push_back(viewer.CreateTexture(FabricTexture(text), 512, 512));
			}
			labels_ = s.labels;
		}
		std::vector<float> pins;
		for (std::size_t k = 0; k < s.pieces.size(); k++) {
			const opencloth::Cloth& cloth = s.pieces[k];
			const opencloth::ParticleData& p = cloth.particles;
			colors_.resize(3 * p.size());
			const bool fabric = !stretch && k < s.uvs.size();
			if (fabric) {
				std::fill(colors_.begin(), colors_.end(), 1.0f);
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
	}

private:
	std::vector<std::string> labels_;
	std::vector<GLuint> textures_;
	std::vector<float> stretch_, colors_;
};
