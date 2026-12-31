// Last modified: 31 December 2026
// opencloth/meshless_cloth.cpp: see opencloth/meshless_cloth.h.
#include "opencloth/meshless_cloth.h"
#include "opencloth/profile.h"

#include "opencloth/grid_explicit_euler.h"		// GridEndStep
#include "opencloth/grid_implicit_euler.h"		// GpuConjugateGradients, MouseBlockTimes

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

namespace opencloth {

namespace {
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
inline Vec3 Vel(const ParticleData& p, std::size_t i) { return Vec3(p.vx[i], p.vy[i], p.vz[i]); }

// Solves M Y = B in place (M m x m, row-major; B m x k, row-major) by
// Gaussian elimination with partial pivoting; false if M is singular
bool Solve(std::vector<Real>& m, std::vector<Real>& b, int size, int k) {
	for (int c = 0; c < size; c++) {
		int pivot = c;
		for (int r = c + 1; r < size; r++)
			if (std::fabs(m[std::size_t(r * size + c)]) > std::fabs(m[std::size_t(pivot * size + c)])) pivot = r;
		const Real big = m[std::size_t(pivot * size + c)];
		if (!(std::fabs(big) > Real(1e-300)))
			return false;
		if (pivot != c) {
			for (int j = 0; j < size; j++) std::swap(m[std::size_t(c * size + j)], m[std::size_t(pivot * size + j)]);
			for (int j = 0; j < k; j++) std::swap(b[std::size_t(c * k + j)], b[std::size_t(pivot * k + j)]);
		}
		for (int r = c + 1; r < size; r++) {
			const Real f = m[std::size_t(r * size + c)] / big;
			if (f == 0) continue;
			for (int j = c; j < size; j++) m[std::size_t(r * size + j)] -= f * m[std::size_t(c * size + j)];
			for (int j = 0; j < k; j++) b[std::size_t(r * k + j)] -= f * b[std::size_t(c * k + j)];
		}
	}
	for (int c = size - 1; c >= 0; c--) {
		const Real d = m[std::size_t(c * size + c)];
		for (int j = 0; j < k; j++) {
			Real s = b[std::size_t(c * k + j)];
			for (int r = c + 1; r < size; r++) s -= m[std::size_t(c * size + r)] * b[std::size_t(r * k + j)];
			b[std::size_t(c * k + j)] = s / d;
		}
	}
	return true;
}

// Gauss-Legendre points and weights on [-1, 1]
void GaussRule(int n, std::vector<Real>& x, std::vector<Real>& w) {
	switch (n) {
	case 1: x = { 0 }; w = { 2 }; break;
	case 2: x = { -Real(0.5773502691896258), Real(0.5773502691896258) }; w = { 1, 1 }; break;
	case 4:
		x = { -Real(0.8611363115940526), -Real(0.3399810435848563), Real(0.3399810435848563), Real(0.8611363115940526) };
		w = { Real(0.3478548451374538), Real(0.6521451548625461), Real(0.6521451548625461), Real(0.3478548451374538) };
		break;
	default: x = { -Real(0.7745966692414834), 0, Real(0.7745966692414834) }; w = { Real(5.0 / 9), Real(8.0 / 9), Real(5.0 / 9) }; break;
	}
}

// the polar decomposition's rotation by Higham's iteration R <- (R + R^-T) / 2
Mat3 HighamRotation(const Mat3& f) {
	Mat3 r = f;
	for (int it = 0; it < 40; it++) {
		const Mat3 next = Real(0.5) * (r + Transpose(Inverse(r)));
		const Mat3 d = next - r;
		r = next;
		if (Dot(d.c[0], d.c[0]) + Dot(d.c[1], d.c[1]) + Dot(d.c[2], d.c[2]) < Real(1e-24))
			break;
	}
	return r;
}

// the cells' K in packets of kPacket blocks (see cell_k_ in the header):
// element e of a cell's block k is at Element(k, e) from the cell's start
const std::size_t kPacket = 4;
inline std::size_t Element(std::size_t k, std::size_t e) { return 9 * kPacket * (k / kPacket) + kPacket * e + k % kPacket; }
inline std::size_t Padded(std::size_t ns) { return (ns + kPacket - 1) / kPacket * kPacket; }
// the block whose first element is at b
inline Mat3 Block(const Real* b) {
	return Mat3(b[0], b[kPacket], b[2 * kPacket], b[3 * kPacket], b[4 * kPacket], b[5 * kPacket], b[6 * kPacket], b[7 * kPacket],
	            b[8 * kPacket]);
}

// t = c R K R^T for the 'blocks' blocks (a multiple of kPacket) of a cell's K
// kc, both in packets: operation for operation as c * (r * k * Transpose(r))
// with Mat3's. kc and t do not overlap (__restrict), so the compiler
// vectorises the packets' loop without checking.
void TurnBlocks(const Real* __restrict kc, Real* __restrict t, std::size_t blocks, const Mat3& r, Real c) {
	Real rm[3][3];		// rm[m][l]: R's row m, column l
	for (int l = 0; l < 3; l++) { rm[0][l] = r.c[l].x; rm[1][l] = r.c[l].y; rm[2][l] = r.c[l].z; }
	for (std::size_t k0 = 0; k0 < blocks; k0 += kPacket) {
		const Real* kp = kc + 9 * k0;
		Real* tp = t + 9 * k0;
		for (std::size_t w = 0; w < kPacket; w++) {
			Real km[3][3], rk[3][3];		// K's and R K's [row][column]
			for (int j = 0; j < 3; j++)
				for (int l = 0; l < 3; l++) km[l][j] = kp[kPacket * std::size_t(3 * j + l) + w];
			for (int m = 0; m < 3; m++)
				for (int j = 0; j < 3; j++) rk[m][j] = rm[m][0] * km[0][j] + rm[m][1] * km[1][j] + rm[m][2] * km[2][j];
			for (int m = 0; m < 3; m++)
				for (int j = 0; j < 3; j++)		// (R K R^T)[m][j], R^T[l][j] = R[j][l]
					tp[kPacket * std::size_t(3 * j + m) + w] = c * (rk[m][0] * rm[j][0] + rk[m][1] * rm[j][1] + rk[m][2] * rm[j][2]);
		}
	}
}
}	// namespace

bool MeshlessCloth::ShapeFunctions(const std::vector<Real>& uv, const Real at[2], Real c, std::vector<Real>& phi,
                                   std::vector<Real>& d1, std::vector<Real>& d2) {
	const int n = int(uv.size() / 2), size = n + 6, k = 6;
	std::vector<Real> m(std::size_t(size * size), Real(0)), b(std::size_t(size * k), Real(0));
	const Real l = c;		// the polynomial's length scale; its origin is 'at' (Phi does not depend on either)
	for (int i = 0; i < n; i++) {
		const Real ui = uv[std::size_t(2 * i)], vi = uv[std::size_t(2 * i + 1)];
		for (int j = 0; j < n; j++) {
			const Real du = ui - uv[std::size_t(2 * j)], dv = vi - uv[std::size_t(2 * j + 1)];
			m[std::size_t(i * size + j)] = std::sqrt(du * du + dv * dv + c * c);
		}
		const Real x = (ui - at[0]) / l, y = (vi - at[1]) / l;
		const Real pi[6] = { 1, x, y, x * x, x * y, y * y };
		for (int q = 0; q < 6; q++) {
			m[std::size_t(i * size + n + q)] = pi[q];
			m[std::size_t((n + q) * size + i)] = pi[q];
		}
		// the right-hand sides: r and its derivatives at 'at'
		const Real du = at[0] - ui, dv = at[1] - vi, r = std::sqrt(du * du + dv * dv + c * c), r3 = r * r * r;
		const Real rhs[6] = { r, du / r, dv / r, 1 / r - du * du / r3, -du * dv / r3, 1 / r - dv * dv / r3 };
		for (int q = 0; q < 6; q++) b[std::size_t(i * k + q)] = rhs[q];
	}
	// p and its derivatives at 'at' (x = y = 0 there)
	b[std::size_t(n * k + 0)] = 1;
	b[std::size_t((n + 1) * k + 1)] = 1 / l;
	b[std::size_t((n + 2) * k + 2)] = 1 / l;
	b[std::size_t((n + 3) * k + 3)] = 2 / (l * l);
	b[std::size_t((n + 4) * k + 4)] = 1 / (l * l);
	b[std::size_t((n + 5) * k + 5)] = 2 / (l * l);
	if (!Solve(m, b, size, k))
		return false;
	phi.resize(std::size_t(n));
	d1.resize(std::size_t(2 * n));
	d2.resize(std::size_t(3 * n));
	for (int i = 0; i < n; i++) {
		phi[std::size_t(i)] = b[std::size_t(i * k)];
		d1[std::size_t(2 * i)] = b[std::size_t(i * k + 1)];
		d1[std::size_t(2 * i + 1)] = b[std::size_t(i * k + 2)];
		for (int q = 0; q < 3; q++) d2[std::size_t(3 * i + q)] = b[std::size_t(i * k + 3 + q)];
	}
	return true;
}

void MeshlessCloth::Init(const ParticleData& p, int columns, int rows, Real spacing) {
	const std::size_t n = p.size(), per_layer = std::size_t(columns) * std::size_t(rows);
	if (columns < 3 || rows < 3 || per_layer == 0 || n % per_layer != 0)
		throw std::invalid_argument("opencloth::MeshlessCloth: the particles are not grids of columns x rows (3 or more each)");
	columns_ = columns;
	rows_ = rows;
	spacing_ = spacing;
	const Real c = shape * spacing;
	auto u_of = [&](std::size_t i) { return Real(i % std::size_t(columns)) * spacing; };
	auto v_of = [&](std::size_t i) { return Real((i / std::size_t(columns)) % std::size_t(rows)) * spacing; };
	rest_.resize(n);
	for (std::size_t i = 0; i < n; i++) rest_[i] = Pos(p, i);

	// each node's support: its layer's nodes within the radius (wider where too
	// few), and their parameter coordinates from the node's (with wrap_columns
	// across the seam the short way, so a column past the last is the first)
	support_.assign(n, {});
	std::vector<std::vector<Real>> support_uv_all(n);
	for (std::size_t i = 0; i < n; i++) {
		const std::size_t layer = i / per_layer;
		const int ci = int(i % std::size_t(columns)), cj = int((i / std::size_t(columns)) % std::size_t(rows));
		for (Real radius = support; support_[i].size() < 10; radius += Real(0.5)) {
			support_[i].clear();
			support_uv_all[i].clear();
			const int reach = int(std::floor(radius));
			for (int dj = -reach; dj <= reach; dj++)
				for (int di = -reach; di <= reach; di++) {
					int ni = ci + di;
					const int nj = cj + dj;
					if (wrap_columns) ni = (ni % columns + columns) % columns;
					if (ni < 0 || nj < 0 || ni >= columns || nj >= rows || Real(di * di + dj * dj) > radius * radius + Real(1e-9))
						continue;
					support_[i].push_back(std::uint32_t(layer * per_layer + std::size_t(nj) * std::size_t(columns) + std::size_t(ni)));
					support_uv_all[i].push_back(Real(ci + di) * spacing);
					support_uv_all[i].push_back(Real(nj) * spacing);
				}
		}
	}
	auto support_uv = [&](std::size_t i) { return support_uv_all[i]; };

	// the rest frames at the nodes, and the shape functions' gradients there (for the rotations)
	grad_.assign(n, {});
	rest_frame_inv_.resize(n);
	std::vector<Real> phi, d1, d2;
	for (std::size_t i = 0; i < n; i++) {
		const Real at[2] = { u_of(i), v_of(i) };
		if (!ShapeFunctions(support_uv(i), at, c, phi, d1, d2))
			throw std::runtime_error("opencloth::MeshlessCloth: singular shape functions");
		grad_[i] = d1;
		Vec3 a1(0, 0, 0), a2(0, 0, 0);
		for (std::size_t q = 0; q < support_[i].size(); q++) {
			a1 += d1[2 * q] * rest_[support_[i][q]];
			a2 += d1[2 * q + 1] * rest_[support_[i][q]];
		}
		rest_frame_inv_[i] = Inverse(Mat3(a1, a2, Normalize(Cross(a1, a2))));
	}

	// the pattern: every pair of nodes in a cell's support
	std::vector<std::set<std::uint32_t>> cols(n);
	for (std::size_t i = 0; i < n; i++)
		for (std::uint32_t a : support_[i])
			cols[a].insert(support_[i].begin(), support_[i].end());
	pattern_.Build(cols);
	a_.assign(pattern_.Blocks(), Mat3());
	cell_start_.assign(n + 1, 0);
	std::size_t most = 0, most_support = 0;		// the most blocks of a cell, the largest support
	for (std::size_t i = 0; i < n; i++) {
		const std::size_t nb = support_[i].size() * Padded(support_[i].size());
		cell_start_[i + 1] = cell_start_[i] + nb;
		most = std::max(most, nb);
		most_support = std::max(most_support, support_[i].size());
	}
	cell_k_.assign(9 * cell_start_[n], Real(0));		// the padding's blocks stay 0
	cell_slot_.assign(cell_start_[n], 0);
	turned_.assign(9 * most, Real(0));

	// K: over each node's cell, its Gauss points
	const Real dm = young / (1 - poisson * poisson), db = dm * thickness * thickness / 12;
	std::vector<Real> gx, gw;
	GaussRule(gauss, gx, gw);
	const Real umax = Real(columns - 1) * spacing, vmax = Real(rows - 1) * spacing;
	const Real ulow = wrap_columns ? -Real(1e30) : Real(0), uhigh = wrap_columns ? Real(1e30) : umax;		// a sleeve's cells whole
	std::vector<Vec3> bm, bb;
	std::vector<Mat3> kc;		// a cell's K, row-major, before it goes into its packets
	for (std::size_t i = 0; i < n; i++) {
		const std::vector<std::uint32_t>& s = support_[i];
		const std::size_t ns = s.size();
		const std::vector<Real> uv = support_uv(i);
		kc.assign(ns * ns, Mat3());
		const Real u0 = std::max(ulow, u_of(i) - spacing / 2), u1 = std::min(uhigh, u_of(i) + spacing / 2);
		const Real v0 = std::max(Real(0), v_of(i) - spacing / 2), v1 = std::min(vmax, v_of(i) + spacing / 2);
		for (std::size_t gu = 0; gu < gx.size(); gu++)
			for (std::size_t gv = 0; gv < gx.size(); gv++) {
				const Real at[2] = { (u0 + u1) / 2 + gx[gu] * (u1 - u0) / 2, (v0 + v1) / 2 + gx[gv] * (v1 - v0) / 2 };
				const Real weight = gw[gu] * gw[gv] * (u1 - u0) * (v1 - v0) / 4;
				if (!ShapeFunctions(uv, at, c, phi, d1, d2))
					throw std::runtime_error("opencloth::MeshlessCloth: singular shape functions");
				// the rest surface here
				Vec3 a1(0, 0, 0), a2(0, 0, 0), a11(0, 0, 0), a12(0, 0, 0), a22(0, 0, 0);
				for (std::size_t q = 0; q < ns; q++) {
					const Vec3 x = rest_[s[q]];
					a1 += d1[2 * q] * x; a2 += d1[2 * q + 1] * x;
					a11 += d2[3 * q] * x; a12 += d2[3 * q + 1] * x; a22 += d2[3 * q + 2] * x;
				}
				const Vec3 normal = Cross(a1, a2);
				const Real j = Length(normal);
				const Vec3 a3 = normal / j;
				// the inverse metric and the material (Voigt: 11, 22, 2 x 12)
				const Real g11 = Dot(a1, a1), g12 = Dot(a1, a2), g22 = Dot(a2, a2), det = g11 * g22 - g12 * g12;
				const Real gi[2][2] = { { g22 / det, -g12 / det }, { -g12 / det, g11 / det } };
				const int ia[3] = { 0, 1, 0 }, ib[3] = { 0, 1, 1 };
				Real h[3][3];
				for (int x = 0; x < 3; x++)
					for (int y = 0; y < 3; y++) {
						const int a = ia[x], b = ib[x], cc = ia[y], d = ib[y];
						h[x][y] = poisson * gi[a][b] * gi[cc][d] + (1 - poisson) / 2 * (gi[a][cc] * gi[b][d] + gi[a][d] * gi[b][cc]);
					}
				// each support node's strain rows (B: 3 rows of a 3 x 3)
				const Vec3 aab[3] = { a11, a22, a12 };
				const Vec3 t1 = Cross(a2, a3), t2 = Cross(a3, a1);
				bm.resize(3 * ns);
				bb.resize(3 * ns);
				for (std::size_t q = 0; q < ns; q++) {
					const Real p1 = d1[2 * q], p2 = d1[2 * q + 1];
					bm[3 * q] = p1 * a1;
					bm[3 * q + 1] = p2 * a2;
					bm[3 * q + 2] = p1 * a2 + p2 * a1;
					for (int x = 0; x < 3; x++) {
						const Vec3& ab = aab[x];
						Vec3 row = d2[3 * q + std::size_t(x == 0 ? 0 : x == 1 ? 2 : 1)] * a3
						           + (p1 * Cross(a2, ab) + p2 * Cross(ab, a1)) / j - (Dot(ab, a3) / j) * (p1 * t1 + p2 * t2);
						bb[3 * q + std::size_t(x)] = x == 2 ? 2 * row : row;
					}
				}
				const Real wj = weight * j;
				for (std::size_t a = 0; a < ns; a++)
					for (std::size_t q = 0; q < ns; q++) {
						Mat3 block;
						for (int x = 0; x < 3; x++)
							for (int y = 0; y < 3; y++)
								block += (wj * h[x][y]) * (dm * OuterProduct(bm[3 * a + std::size_t(x)], bm[3 * q + std::size_t(y)])
								                           + db * OuterProduct(bb[3 * a + std::size_t(x)], bb[3 * q + std::size_t(y)]));
						kc[a * ns + q] += block;
					}
			}
		// into its packets (see cell_k_), block (a, q) at q Padded(ns) + a
		const std::size_t nsp = Padded(ns);
		Real* packets = &cell_k_[9 * cell_start_[i]];
		std::uint32_t* slot = &cell_slot_[cell_start_[i]];
		for (std::size_t a = 0; a < ns; a++)
			for (std::size_t q = 0; q < ns; q++) {
				const Mat3& m = kc[a * ns + q];
				const std::size_t k = q * nsp + a;
				for (std::size_t col = 0; col < 3; col++) {
					packets[Element(k, 3 * col)] = m.c[col].x;
					packets[Element(k, 3 * col + 1)] = m.c[col].y;
					packets[Element(k, 3 * col + 2)] = m.c[col].z;
				}
				slot[k] = pattern_.Slot(s[a], s[q]);
			}
	}
	sum_.assign(3 * Padded(most_support), Real(0));
	rot_.assign(n, Mat3(Real(1.0)));
	f_.assign(n, Vec3(0, 0, 0));
	cells_.assign(n, {});
	for (std::size_t i = 0; i < n; i++)		// i increasing: the GPU's order
		for (std::size_t a = 0; a < support_[i].size(); a++)
			cells_[support_[i][a]].push_back(Holder{ std::uint32_t(i), std::uint32_t(a) });
}

void MeshlessCloth::UpdateRotations(const ParticleData& p) {
	for (std::size_t i = 0; i < rot_.size(); i++) {
		if (!corotated) { rot_[i] = Mat3(Real(1.0)); continue; }
		Vec3 a1(0, 0, 0), a2(0, 0, 0);
		const std::vector<std::uint32_t>& s = support_[i];
		for (std::size_t q = 0; q < s.size(); q++) {
			const Vec3 x = Pos(p, s[q]);
			a1 += grad_[i][2 * q] * x;
			a2 += grad_[i][2 * q + 1] * x;
		}
		const Vec3 normal = Cross(a1, a2);
		const Real l = Length(normal);
		if (!(l > Real(1e-12) * (Dot(a1, a1) + Dot(a2, a2))))
			continue;		// crumpled to a line: keep the last rotation
		rot_[i] = HighamRotation(Mat3(a1, a2, normal / l) * rest_frame_inv_[i]);
	}
}

void MeshlessCloth::ElasticForces(const ParticleData& p, std::vector<Vec3>& f) {
	UpdateRotations(p);
	const std::size_t n = p.size();
	f.assign(n, Vec3(0, 0, 0));
	std::vector<Vec3>& u = u_;
	for (std::size_t i = 0; i < n; i++) {		// each cell, turned by its node's rotation
		const std::vector<std::uint32_t>& s = support_[i];
		const std::size_t ns = s.size();
		const Mat3& r = rot_[i];
		const Mat3 rt = Transpose(r);
		const Vec3 xi = Pos(p, i), ri = rest_[i];
		u.resize(ns);
		for (std::size_t q = 0; q < ns; q++) u[q] = rt * (Pos(p, s[q]) - xi) - (rest_[s[q]] - ri);
		// K u, row a summed over q in order (as sum += K_aq u_q), all the rows
		// at once: row q's blocks (a, q) are a's packets, from 9 q nsp on
		const std::size_t nsp = Padded(ns);
		const Real* kc = &cell_k_[9 * cell_start_[i]];
		Real* sx = sum_.data();
		Real* sy = sx + nsp;
		Real* sz = sy + nsp;
		std::fill(sx, sx + 3 * nsp, Real(0));
		for (std::size_t q = 0; q < ns; q++) {
			const Real ux = u[q].x, uy = u[q].y, uz = u[q].z;
			for (std::size_t a0 = 0; a0 < nsp; a0 += kPacket) {
				const Real* k = kc + 9 * (q * nsp + a0);		// the packet of blocks (a0 .. a0 + 3, q)
				for (std::size_t w = 0; w < kPacket; w++) {
					sx[a0 + w] += k[w] * ux + k[3 * kPacket + w] * uy + k[6 * kPacket + w] * uz;
					sy[a0 + w] += k[kPacket + w] * ux + k[4 * kPacket + w] * uy + k[7 * kPacket + w] * uz;
					sz[a0 + w] += k[2 * kPacket + w] * ux + k[5 * kPacket + w] * uy + k[8 * kPacket + w] * uz;
				}
			}
		}
		for (std::size_t a = 0; a < ns; a++)
			f[s[a]] -= r * Vec3(sx[a], sy[a], sz[a]);
	}
}

void MeshlessCloth::Step(ParticleData& p, const Vec3& gravity, const MouseDrag& mouse, Real h, const Vec3Array* external) {
	OPENCLOTH_PROFILE("MeshlessCloth::Step");
	const std::size_t n = p.size();
	ElasticForces(p, f_);		// the rotations too
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] > 0) f_[i] += p.mass[i] * gravity;
		if (external && p.inv_mass[i] > 0) f_[i] += Vec3(external->x[i], external->y[i], external->z[i]);
	}
	// A = M (1 + h alpha) + (h beta + h^2) R K R^T
	const Real c = h * stiffness_damping + h * h;
	std::fill(a_.begin(), a_.end(), Mat3());
	for (std::size_t i = 0; i < n; i++) {
		// c (R K R^T) for each of the cell's blocks into turned_ (in packets as
		// the cell's K), then added to A
		const std::size_t ns = support_[i].size(), nsp = Padded(ns);
		const Real* t = turned_.data();
		const std::uint32_t* slot = &cell_slot_[cell_start_[i]];
		TurnBlocks(&cell_k_[9 * cell_start_[i]], turned_.data(), cell_start_[i + 1] - cell_start_[i], rot_[i], c);
		for (std::size_t q = 0; q < ns; q++)
			for (std::size_t a0 = 0; a0 < ns; a0 += kPacket) {
				const std::size_t k0 = q * nsp + a0;		// the packet of blocks (a0 .. a0 + 3, q)
				for (std::size_t w = 0; w < kPacket && a0 + w < ns; w++) {		// not the padding
					const Real* b = t + 9 * k0 + w;
					Mat3& d = a_[slot[k0 + w]];
					d.c[0].x += b[0];           d.c[0].y += b[kPacket];     d.c[0].z += b[2 * kPacket];
					d.c[1].x += b[3 * kPacket]; d.c[1].y += b[4 * kPacket]; d.c[1].z += b[5 * kPacket];
					d.c[2].x += b[6 * kPacket]; d.c[2].y += b[7 * kPacket]; d.c[2].z += b[8 * kPacket];
				}
			}
	}
	for (std::size_t i = 0; i < n; i++)
		a_[pattern_.diag[i]] += Mat3(p.mass[i] * (1 + h * mass_damping));
	dv_.assign(n, Vec3(0, 0, 0));
	if (mouse.index != -1) {
		const std::size_t m = std::size_t(mouse.index);
		f_[m] += mouse.spring.Force(Pos(p, m), Vel(p, m), mouse.target);
		Mat3 kx, kv;
		MouseJacobians(mouse, Pos(p, m), kx, kv);
		a_[pattern_.diag[m]] -= h * kv + h * h * kx;
		dv_[m] -= h * (kv * Vel(p, m));
	}
	b_.resize(n);
	v_.resize(n);
	for (std::size_t i = 0; i < n; i++) {
		const bool free = p.inv_mass[i] > 0;
		b_[i] = free ? p.mass[i] * Vel(p, i) + h * f_[i] + dv_[i] : Vec3(0, 0, 0);
		v_[i] = free ? Vel(p, i) : Vec3(0, 0, 0);
	}
	// the self-contacts (#96): their push in b, their blocks beside the pattern's
	terms_.clear();
	if (self_contacts)
		self_contacts->ImplicitTerms(Points{ p.x.data(), p.y.data(), p.z.data() }, Points{ p.vx.data(), p.vy.data(), p.vz.data() }, h, terms_);
	OgcAddForces(terms_, h, p.inv_mass.data(), b_);
	BlockExtra extra;
	if (!terms_.empty()) OgcImplicitExtra(terms_, h, p.inv_mass.data(), n, extra);
	iterations_ = BlockJacobiPcg(pattern_, a_, p.inv_mass, b_, v_, tolerance, max_iterations, pcg_, terms_.empty() ? nullptr : &extra);
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) continue;
		p.vx[i] = v_[i].x; p.vy[i] = v_[i].y; p.vz[i] = v_[i].z;
		p.x[i] += h * v_[i].x; p.y[i] += h * v_[i].y; p.z[i] += h * v_[i].z;
	}
}

std::vector<Mat3> MeshlessCloth::CellStiffness(std::size_t i) const {
	const std::size_t ns = support_[i].size(), nsp = Padded(ns);
	const Real* kc = &cell_k_[9 * cell_start_[i]];
	std::vector<Mat3> out(ns * ns);
	for (std::size_t a = 0; a < ns; a++)
		for (std::size_t q = 0; q < ns; q++) out[a * ns + q] = Block(kc + Element(q * nsp + a, 0));
	return out;
}

Vec3 MeshlessCloth::Gather(const ParticleData& p, std::size_t j, const std::vector<Vec3>* w) const {
	Vec3 sum(0, 0, 0);
	for (const Holder& hd : cells_[j]) {
		const std::size_t i = hd.cell;
		const std::vector<std::uint32_t>& s = support_[i];
		const std::size_t ns = s.size();
		const Mat3& r = rot_[i];
		const Mat3 rt = Transpose(r);
		const Vec3 xi = Pos(p, i), ri = rest_[i];
		// K (place, q): block q nsp + place, 9 nsp values after K (place, q - 1)
		const std::size_t nsp = Padded(ns);
		const Real* row = &cell_k_[9 * cell_start_[i] + Element(hd.place, 0)];
		Vec3 acc(0, 0, 0);
		for (std::size_t q = 0; q < ns; q++) {
			const std::uint32_t k = s[q];
			const Vec3 u = w ? rt * (*w)[k] : rt * (Pos(p, k) - xi) - (rest_[k] - ri);
			acc += Block(row + 9 * nsp * q) * u;
		}
		sum += r * acc;
	}
	return w ? sum : -sum;
}

void MeshlessCloth::StepGpu(ParticleData& p, const Vec3& gravity, const MouseSpring& mouse, Real h, int drag, const Vec3& target,
                            const std::function<void(Real*, Real*, Real*, std::size_t)>& collide) {
	const std::size_t n = p.size();
	b_.resize(n); v_.resize(n); r_.resize(n); p_.resize(n); w_.resize(n); vel_.resize(n); x0_.resize(n);
	UpdateRotations(p);		// meshless_cloth/rotation.frag
	// b = M v + h f - h (df/dv) v (implicit_euler/b.frag with CELLS)
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] == 0) { b_[i] = Vec3(0, 0, 0); continue; }
		const Vec3 xi = Pos(p, i), vi = Vel(p, i);
		Vec3 f = p.mass[i] * gravity + Gather(p, i, nullptr), dv(0, 0, 0);
		if (int(i) == drag) {
			f += mouse.Force(xi, vi, target);
			const Vec3 dm = xi - target;
			const Real len = Length(dm);
			if (len >= Real(1e-6))
				dv += (mouse.kd * Dot(dm / len, vi)) * (dm / len);
		}
		b_[i] = p.mass[i] * vi + h * f - h * dv;
	}
	// A w (implicit_euler/multiply.frag with CELLS)
	const Real c = h * stiffness_damping + h * h;
	auto multiply = [&](const std::vector<Vec3>& w, std::vector<Vec3>& y) {
		for (std::size_t i = 0; i < n; i++) {
			if (p.inv_mass[i] == 0) { y[i] = Vec3(0, 0, 0); continue; }
			y[i] = p.mass[i] * (1 + h * mass_damping) * w[i] + c * Gather(p, i, &w);
			if (int(i) == drag)
				y[i] -= MouseBlockTimes(mouse, Pos(p, i), target, h, w[i]);
		}
	};
	for (std::size_t i = 0; i < n; i++)
		v_[i] = p.inv_mass[i] == 0 ? Vec3(0, 0, 0) : Vel(p, i);
	residual_ = GpuConjugateGradients(b_, v_, r_, p_, w_, iterations, tolerance, multiply);
	// x' = x + h v'; a pinned particle stays or follows the mouse (implicit_euler/integrate.frag)
	for (std::size_t i = 0; i < n; i++) {
		Vec3 x = Pos(p, i);
		if (p.inv_mass[i] != 0) {
			x += h * v_[i];
			vel_[i] = v_[i];
		} else {
			if (int(i) == drag) x = target;
			vel_[i] = Vec3(0, 0, 0);
		}
		p.x[i] = x.x; p.y[i] = x.y; p.z[i] = x.z;
	}
	const Real rest[3] = { 0, 0, 0 };
	GridEndStep(p, 0, rest, h, collide, friction, false, 1, 0, vel_, x0_, b_);
	for (std::size_t i = 0; i < n; i++) { p.vx[i] = vel_[i].x; p.vy[i] = vel_[i].y; p.vz[i] = vel_[i].z; }
}

}	// namespace opencloth
