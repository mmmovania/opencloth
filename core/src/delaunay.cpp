// Last modified: 30 December 2026
#include "opencloth/delaunay.h"

#include <algorithm>
#include <cmath>

namespace opencloth {

namespace {

// xorshift32, a number in [0, 1) from its top 24 bits (exactly as core.js)
struct Random {
	std::uint32_t s;
	double Next() {
		s ^= s << 13;
		s ^= s >> 17;
		s ^= s << 5;
		return double(s >> 8) / 16777216.0;
	}
};

struct Triangle {
	std::uint32_t a, b, c;		// counterclockwise
};

Triangle MakeTriangle(const std::vector<double>& p, std::uint32_t a, std::uint32_t b, std::uint32_t c) {
	const double ax = p[2 * a], ay = p[2 * a + 1];
	if ((p[2 * b] - ax) * (p[2 * c + 1] - ay) - (p[2 * b + 1] - ay) * (p[2 * c] - ax) < 0) std::swap(b, c);		// counterclockwise
	return Triangle{ a, b, c };
}

// whether (x, y) is inside the circumcircle of t: the in-circle determinant,
// from the point (so that the far triangle round all the points loses no
// precision; a circumcentre and radius did, and the holes came out in pieces)
bool InCircle(const std::vector<double>& p, const Triangle& t, double x, double y) {
	const double ax = p[2 * t.a] - x, ay = p[2 * t.a + 1] - y;
	const double bx = p[2 * t.b] - x, by = p[2 * t.b + 1] - y;
	const double cx = p[2 * t.c] - x, cy = p[2 * t.c + 1] - y;
	const double a2 = ax * ax + ay * ay, b2 = bx * bx + by * by, c2 = cx * cx + cy * cy;
	// a point on the circle is outside, with a margin for the rounding: the
	// sides' points are cocircular in many fours (the square's symmetry), and
	// a bare > 0 decided some of those ties one way and some the other
	const double scale = (a2 + b2 + c2) * (a2 + b2 + c2);
	return ax * (by * c2 - b2 * cy) - ay * (bx * c2 - b2 * cx) + a2 * (bx * cy - by * cx) > 1e-12 * scale;
}

}	// namespace

std::vector<double> DelaunaySheetPoints(const DelaunaySheetDesc& d) {
	std::vector<double> pts;
	const double size = d.size, r = d.spacing, rb = d.boundary_spacing > 0 ? d.boundary_spacing : d.spacing;
	const int sides = std::max(1, int(std::lround(size / rb)));
	// the corners and the sides: (0,0) to (size,0) to (size,size) to (0,size)
	for (int k = 0; k < sides; k++) {
		const double t = size * double(k) / double(sides);
		pts.insert(pts.end(), { t, 0.0 });
		pts.insert(pts.end(), { size, t });
		pts.insert(pts.end(), { size - t, size });
		pts.insert(pts.end(), { 0.0, size - t });
	}
	// darts at least r from every point so far (and from the sides' points),
	// found through a grid of cells r / sqrt(2) wide
	const double cell = r / std::sqrt(2.0);
	const int g = int(std::ceil(size / cell)) + 1;
	std::vector<std::vector<std::uint32_t>> grid(std::size_t(g) * std::size_t(g));
	auto cell_of = [&](double v) { return std::min(g - 1, std::max(0, int(v / cell))); };
	for (std::uint32_t i = 0; i < pts.size() / 2; i++)
		grid[std::size_t(cell_of(pts[2 * i + 1])) * std::size_t(g) + std::size_t(cell_of(pts[2 * i]))].push_back(i);
	Random random{ d.seed ? d.seed : 1u };
	const int darts = int(30 * size * size / (r * r));
	for (int k = 0; k < darts; k++) {
		const double u = random.Next() * size, v = random.Next() * size;
		const int ci = cell_of(u), cj = cell_of(v);
		bool free = true;
		for (int j = std::max(0, cj - 2); free && j <= std::min(g - 1, cj + 2); j++)
			for (int i = std::max(0, ci - 2); free && i <= std::min(g - 1, ci + 2); i++)
				for (std::uint32_t q : grid[std::size_t(j) * std::size_t(g) + std::size_t(i)]) {
					const double du = pts[2 * q] - u, dv = pts[2 * q + 1] - v;
					if (du * du + dv * dv < r * r) { free = false; break; }
				}
		if (!free) continue;
		grid[std::size_t(cj) * std::size_t(g) + std::size_t(ci)].push_back(std::uint32_t(pts.size() / 2));
		pts.insert(pts.end(), { u, v });
	}
	return pts;
}

std::vector<std::uint32_t> DelaunayTriangulate(const std::vector<double>& xy) {
	const std::uint32_t n = std::uint32_t(xy.size() / 2);
	if (n < 3) return {};
	double lox = xy[0], hix = xy[0], loy = xy[1], hiy = xy[1];
	for (std::uint32_t i = 0; i < n; i++) {
		lox = std::min(lox, xy[2 * i]); hix = std::max(hix, xy[2 * i]);
		loy = std::min(loy, xy[2 * i + 1]); hiy = std::max(hiy, xy[2 * i + 1]);
	}
	const double mx = (lox + hix) / 2, my = (loy + hiy) / 2, s = std::max(hix - lox, hiy - loy) + 1e-9;
	std::vector<double> p = xy;		// with a triangle round them all, far out
	p.insert(p.end(), { mx - 20 * s, my - 10 * s, mx + 20 * s, my - 10 * s, mx, my + 20 * s });
	std::vector<Triangle> tris = { MakeTriangle(p, n, n + 1, n + 2) }, keep;
	std::vector<std::uint32_t> edges;		// the hole's boundary: pairs
	for (std::uint32_t i = 0; i < n; i++) {
		const double x = p[2 * i], y = p[2 * i + 1];
		// the triangles whose circumcircle holds the point go; the hole's
		// edges (those of one such triangle only) each make one with it
		edges.clear();
		keep.clear();
		for (const Triangle& t : tris) {
			if (InCircle(p, t, x, y)) edges.insert(edges.end(), { t.a, t.b, t.b, t.c, t.c, t.a });
			else keep.push_back(t);
		}
		tris.swap(keep);
		const std::size_t m = edges.size() / 2;
		for (std::size_t e = 0; e < m; e++) {
			bool shared = false;
			for (std::size_t f = 0; f < m && !shared; f++)
				shared = f != e && edges[2 * f] == edges[2 * e + 1] && edges[2 * f + 1] == edges[2 * e];
			if (!shared) tris.push_back(MakeTriangle(p, edges[2 * e], edges[2 * e + 1], i));
		}
	}
	std::vector<std::uint32_t> out;
	for (const Triangle& t : tris)
		if (t.a < n && t.b < n && t.c < n) out.insert(out.end(), { t.a, t.b, t.c });
	return out;
}

Cloth MakeDelaunaySheet(const DelaunaySheetDesc& d) {
	const std::vector<double> uv = DelaunaySheetPoints(d);
	const std::vector<std::uint32_t> tri = DelaunayTriangulate(uv);
	const std::size_t n = uv.size() / 2;
	Cloth cloth;
	ParticleData& p = cloth.particles;
	p.resize(n);
	for (std::size_t i = 0; i < n; i++) {
		const double u = uv[2 * i], v = uv[2 * i + 1];
		p.set_position(i, Real(d.origin[0] + u * d.axis_u[0] + v * d.axis_v[0]), Real(d.origin[1] + u * d.axis_u[1] + v * d.axis_v[1]),
		               Real(d.origin[2] + u * d.axis_u[2] + v * d.axis_v[2]));
	}
	// the triangles clockwise in (u, v), as MakeGrid's, each a third of its mass to its corners
	std::vector<double> mass(n, 0.0);
	for (std::size_t t = 0; t < tri.size() / 3; t++) {
		const std::uint32_t a = tri[3 * t], b = tri[3 * t + 1], c = tri[3 * t + 2];
		cloth.triangles.insert(cloth.triangles.end(), { a, c, b });
		const double area = 0.5 * ((uv[2 * b] - uv[2 * a]) * (uv[2 * c + 1] - uv[2 * a + 1]) - (uv[2 * b + 1] - uv[2 * a + 1]) * (uv[2 * c] - uv[2 * a]));
		for (std::uint32_t k : { a, b, c }) mass[k] += double(d.gsm) / 1000 * area / 3;
	}
	for (std::size_t i = 0; i < n; i++) p.set_mass(i, Real(mass[i]));
	// the edges, in order of first appearance; each vertex's neighbours
	cloth.edges = UniqueTriangleEdges(cloth.triangles);
	cloth.edge_kind.assign(cloth.edges.size() / 2, EdgeKind::Structural);
	std::vector<std::vector<std::uint32_t>> around(n);
	for (std::size_t e = 0; e < cloth.edges.size() / 2; e++) {
		around[cloth.edges[2 * e]].push_back(cloth.edges[2 * e + 1]);
		around[cloth.edges[2 * e + 1]].push_back(cloth.edges[2 * e]);
	}
	// bending triples: at each vertex, each neighbour with the neighbour most
	// nearly opposite it, if within about 25 degrees of a straight line
	for (std::uint32_t v = 0; v < n; v++) {
		std::vector<std::uint32_t> done;		// pairs at this vertex, lower index first
		for (std::uint32_t a : around[v]) {
			const double ax = uv[2 * a] - uv[2 * v], ay = uv[2 * a + 1] - uv[2 * v + 1];
			double best = -0.9;
			std::uint32_t pick = v;
			for (std::uint32_t b : around[v]) {
				if (b == a) continue;
				const double bx = uv[2 * b] - uv[2 * v], by = uv[2 * b + 1] - uv[2 * v + 1];
				const double c = (ax * bx + ay * by) / std::sqrt((ax * ax + ay * ay) * (bx * bx + by * by));
				if (c < best) { best = c; pick = b; }
			}
			if (pick == v) continue;
			const std::uint32_t lo = std::min(a, pick), hi = std::max(a, pick);
			bool seen = false;
			for (std::size_t k = 0; k < done.size(); k += 2) seen = seen || (done[k] == lo && done[k + 1] == hi);
			if (seen) continue;
			done.insert(done.end(), { lo, hi });
			cloth.bending.insert(cloth.bending.end(), { lo, hi, v });
		}
	}
	cloth.ComputeRestLengths();
	return cloth;
}

}	// namespace opencloth
