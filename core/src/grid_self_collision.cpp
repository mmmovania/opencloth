// Last modified: 23 December 2026
// core/src/grid_self_collision.cpp: see opencloth/grid_self_collision.h
#include "opencloth/grid_self_collision.h"

#include <algorithm>
#include <cmath>

namespace opencloth {

bool GridSelfCollision::QuadTriangles(int k, int tri[2][3]) const {
	const int i = k % columns, j = k / columns, local = j % rows;
	if (i + 1 >= columns || local + 1 >= rows) return false;
	const int i0 = k, i1 = k + 1, i2 = k + columns, i3 = i2 + 1;
	if ((i + local) % 2 != 0) {		// along i1-i2
		const int t[2][3] = { { i0, i2, i1 }, { i1, i2, i3 } };
		std::copy(&t[0][0], &t[0][0] + 6, &tri[0][0]);
	} else {						// along i0-i3
		const int t[2][3] = { { i0, i2, i3 }, { i0, i3, i1 } };
		std::copy(&t[0][0], &t[0][0] + 6, &tri[0][0]);
	}
	return true;
}

Real GridSelfCollision::Reach(Real spacing, Real motion) const {
	return Real(1.2) * std::sqrt(Real(2)) * spacing + std::max(thickness, max_depth) + 2 * motion;
}

namespace {
// whether q lies over triangle a b c (its projection inside), with the
// projection's barycentric coordinates b1, b2 (of b and c) and the unit normal
bool Over(const Vec3& q, const Vec3& a, const Vec3& b, const Vec3& c, Real& b1, Real& b2, Vec3& n) {
	const Vec3 e1 = b - a, e2 = c - a, r = q - a, m = Cross(e1, e2);
	const Real area2 = Length(m);
	b1 = b2 = -1;
	if (area2 == 0) return false;
	n = m / area2;
	const Real d00 = Dot(e1, e1), d01 = Dot(e1, e2), d11 = Dot(e2, e2), d20 = Dot(r, e1), d21 = Dot(r, e2);
	const Real den = d00 * d11 - d01 * d01;
	b1 = (d11 * d20 - d01 * d21) / den;
	b2 = (d00 * d21 - d01 * d20) / den;
	return b1 >= 0 && b2 >= 0 && b1 + b2 <= 1;
}

// the contact of particle r with triangle t, if any: the push P and the
// velocity change V that r alone would take, b its projection's barycentric
// coordinates
struct Contacts {
	const GridSelfCollision& s;
	const std::vector<Vec3>& prev;
	const std::vector<Vec3>& x;
	bool operator()(int r, const int* t, Vec3& P, Vec3& V, Real b[3]) const {
		const std::size_t i0 = std::size_t(t[0]), i1 = std::size_t(t[1]), i2 = std::size_t(t[2]);
		const Vec3 q = x[std::size_t(r)], q1 = prev[std::size_t(r)];
		Real b1, b2, c1, c2;
		Vec3 n, then;
		if (!Over(q, x[i0], x[i1], x[i2], b1, b2, n)) return false;
		const Real d = Dot(q - x[i0], n);
		Real side = d >= 0 ? Real(1) : Real(-1);
		if (Over(q1, prev[i0], prev[i1], prev[i2], c1, c2, then))
			side = Dot(q1 - prev[i0], then) >= 0 ? Real(1) : Real(-1);
		const Real depth = side * d;
		if (depth >= s.thickness || depth < -s.max_depth) return false;
		b[0] = Real(1) - b1 - b2; b[1] = b1; b[2] = b2;
		P = (side * s.thickness - d) * n;
		// the velocity towards the triangle, relative to its point under r; and
		// Coulomb's friction along it
		const Vec3 u = b[0] * (x[i0] - prev[i0]) + b[1] * (x[i1] - prev[i1]) + b[2] * (x[i2] - prev[i2]);
		const Vec3 rel = (q - q1) - u, along = rel - Dot(rel, n) * n;
		const Real away = side * Dot(rel, n), pressed = std::fabs(side * s.thickness - d) + std::max(-away, Real(0));
		V = Vec3(0, 0, 0);
		if (away < 0) V = V - (away * side) * n;
		const Real l = Length(along), most = s.friction * pressed;
		if (l > 0) V = V - std::min(Real(1), most / l) * along;
		return true;
	}
};
}	// namespace

void GridSelfCollision::Pass(const std::vector<Vec3>& prev, const std::vector<Vec3>& x,
                             const std::vector<unsigned char>& pinned, std::vector<Vec3>& out, std::vector<Vec3>& out_prev) const {
	const int n = int(x.size());
	out = x;
	out_prev = prev;
	const Contacts contact{ *this, prev, x };
	auto weight = [&](int k) { return pinned[std::size_t(k)] ? Real(0) : Real(1); };
	auto has = [](const int* t, int k) { return t[0] == k || t[1] == k || t[2] == k; };
	for (int p = 0; p < n; p++) {
		if (pinned[std::size_t(p)]) continue;
		Vec3 sum(0, 0, 0), dv(0, 0, 0), P, V;
		Real b[3];
		int count = 0;
		for (int k = 0; k < n; k++) {
			int tri[2][3];
			if (!QuadTriangles(k, tri)) continue;
			for (const int* t : tri) {
				if (has(t, p)) {
					// 2. p as a corner: every other particle against this triangle of p's
					for (int r = 0; r < n; r++) {
						if (has(t, r) || !contact(r, t, P, V, b)) continue;
						const Real D = weight(r) + b[0] * b[0] * weight(t[0]) + b[1] * b[1] * weight(t[1]) + b[2] * b[2] * weight(t[2]);
						if (D <= 0) continue;
						const Real share = t[0] == p ? b[0] : t[1] == p ? b[1] : b[2];
						sum = sum - (share / D) * P;
						dv = dv - (share / D) * V;
						count++;
					}
				} else if (contact(p, t, P, V, b)) {
					// 1. p against the triangle
					const Real D = Real(1) + b[0] * b[0] * weight(t[0]) + b[1] * b[1] * weight(t[1]) + b[2] * b[2] * weight(t[2]);
					sum = sum + P / D;
					dv = dv + V / D;
					count++;
				}
			}
		}
		if (count) {
			Vec3 move = sum / Real(count);
			const Real l = Length(move);
			if (l > thickness) move = (thickness / l) * move;		// at most the thickness a pass
			out[std::size_t(p)] = x[std::size_t(p)] + move;
			out_prev[std::size_t(p)] = out[std::size_t(p)] - ((x[std::size_t(p)] - prev[std::size_t(p)]) + dv / Real(count));
		}
	}
}

}	// namespace opencloth
