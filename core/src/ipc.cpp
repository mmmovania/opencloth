// Last modified: 31 December 2026
// opencloth/ipc.cpp: see opencloth/ipc.h.
#include "opencloth/ipc.h"
#include "opencloth/profile.h"

#include "opencloth/proximity.h"

#include <algorithm>
#include <cmath>

namespace opencloth {

namespace {

inline Vec3 Get(const Vec3Array& a, std::size_t i) { return Vec3(a.x[i], a.y[i], a.z[i]); }
inline void Set(Vec3Array& a, std::size_t i, const Vec3& v) { a.x[i] = v.x; a.y[i] = v.y; a.z[i] = v.z; }
inline void Add(Vec3Array& a, std::size_t i, const Vec3& v) { a.x[i] += v.x; a.y[i] += v.y; a.z[i] += v.z; }
inline Points At(const Vec3Array& a) { return Points{ a.x.data(), a.y.data(), a.z.data() }; }

Real Dot(const Vec3Array& a, const Vec3Array& b) {
	Real s = 0;
	for (std::size_t i = 0; i < a.size(); i++) s += a.x[i] * b.x[i] + a.y[i] * b.y[i] + a.z[i] * b.z[i];
	return s;
}

// the barrier and its first two derivatives, for 0 < d < dhat
Real Barrier(Real d, Real dhat) {
	const Real u = d - dhat;
	return -u * u * std::log(d / dhat);
}
Real Barrier1(Real d, Real dhat) {
	const Real u = d - dhat;
	return -2 * u * std::log(d / dhat) - u * u / d;
}
Real Barrier2(Real d, Real dhat) {
	const Real u = d - dhat;
	return -2 * std::log(d / dhat) - 4 * u / d + u * u / (d * d);
}

}	// namespace

void IpcSolver::Init(const Cloth& cloth, const std::vector<Spring>& springs) {
	springs_ = springs;
	mesh_ = MakeCollisionMesh(cloth);
	broad_.reset(new BvhBroadPhase());
	const ParticleData& p = cloth.particles;
	// the barrier's stiffness: a particle at dhat / 2 is pushed off with ten
	// times its weight
	Real mass = 0;
	std::size_t free = 0;
	for (std::size_t i = 0; i < p.size(); i++)
		if (p.inv_mass[i] > 0) { mass += p.mass[i]; free++; }
	const Real m = free ? mass / Real(free) : Real(1);
	// (with no gravity, the earth's: a weight of 0 had left the barrier with no stiffness at all)
	const Real g = Length(gravity) > 0 ? Length(gravity) : Real(9.81);
	kappa_ = kappa > 0 ? kappa : 10 * m * g / (std::fabs(Barrier1(dhat / 2, dhat)) + Real(1e-12));
}

void IpcSolver::SetMesh(const TriangleMesh* mesh, Real friction) {
	mesh_friction_ = friction;
	if (mesh == obstacle_mesh_) return;
	obstacle_mesh_ = mesh;
	if (!mesh) return;
	std::vector<Box> boxes(mesh->num_triangles());
	for (std::size_t t = 0; t < boxes.size(); t++)
		for (int k = 0; k < 3; k++) boxes[t].Add(mesh->vertices[mesh->triangles[3 * t + std::size_t(k)]]);
	mesh_tree_.Build(boxes);
}

Real IpcSolver::ObstacleFriction(int obstacle) const {
	if (obstacle == -2) return self_friction;
	if (obstacle == -1) return ground_friction;
	if (obstacle == -3) return mesh_friction_;
	const std::size_t k = std::size_t(obstacle);
	return k < spheres.size() ? spheres[k].friction : ellipsoids[k - spheres.size()].friction;
}

bool IpcSolver::EllipsoidDistance(std::size_t k, const Vec3& x, Real& d, Vec3& n) const {
	const IpcEllipsoid& e = ellipsoids[k];
	const Vec3 q = e.inverse.Transform(x, 1);
	const Real len = Length(q);
	if (len < Real(1e-12)) return false;
	const Vec3 u = q / len;
	// grad (|q| - radius) = J^T u, J the inverse's linear part
	const Vec3 jx = e.inverse.Transform(Vec3(1, 0, 0), 0), jy = e.inverse.Transform(Vec3(0, 1, 0), 0),
	           jz = e.inverse.Transform(Vec3(0, 0, 1), 0);
	const Vec3 g(Dot(u, jx), Dot(u, jy), Dot(u, jz));
	const Real gl = Length(g);
	if (gl < Real(1e-12)) return false;
	d = (len - e.radius) / gl;
	n = g / gl;
	return true;
}

void IpcSolver::FindPairs(const ParticleData& p, const Vec3Array& x, bool reuse) {
	pairs_.clear();
	const Points at = At(x);
	const std::size_t n = p.size();
	// the obstacles
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] <= 0) continue;
		const Vec3 xi = Get(x, i);
		Pair c;
		c.count = 1;
		c.i[0] = int(i);
		c.w[0] = 1;
		const Real dg = xi.y - ground;
		if (dg < dhat && dg > 0) {
			c.n = Vec3(0, 1, 0);
			c.d = dg;
			c.obstacle = -1;
			pairs_.push_back(c);
		}
		for (std::size_t k = 0; k < spheres.size(); k++) {
			const IpcSphere& s = spheres[k];
			const Vec3 r = xi - s.centre;
			const Real len = Length(r), ds = len - s.radius;
			if (ds < dhat && ds > 0 && len > Real(1e-12)) {
				c.n = r / len;
				c.d = ds;
				c.obstacle = int(k);
				pairs_.push_back(c);
			}
		}
		for (std::size_t k = 0; k < ellipsoids.size(); k++) {
			Real de;
			Vec3 ne;
			if (EllipsoidDistance(k, xi, de, ne) && de < dhat && de > 0) {
				c.n = ne;
				c.d = de;
				c.obstacle = int(spheres.size() + k);
				pairs_.push_back(c);
			}
		}
		// the mesh: the particle and each triangle closer than dhat
		if (obstacle_mesh_) {
			Box b;
			b.Add(xi);
			b.Grow(dhat);
			const TriangleMesh& m = *obstacle_mesh_;
			mesh_tree_.Query(b, [&](int t) {
				const std::size_t tt = std::size_t(t);
				const Vec3 cp = ClosestPointOnTriangle(xi, m.vertices[m.triangles[3 * tt]], m.vertices[m.triangles[3 * tt + 1]],
				                                       m.vertices[m.triangles[3 * tt + 2]]);
				const Vec3 r = xi - cp;
				const Real dm = Length(r);
				if (dm < dhat && dm > Real(1e-12)) {
					c.n = r / dm;
					c.d = dm;
					c.obstacle = -3;
					pairs_.push_back(c);
				}
			});
		}
	}
	// the cloth's own: the pairs whose boxes, grown by dhat, overlap
	if (!reuse) {
		ParticleBoxes(at, nullptr, n, dhat + thickness, boxes_);
		broad_->Find(mesh_, boxes_, candidates_);
	}
	Contact c;
	auto take = [&](const Contact& k) {
		Pair q;
		q.count = k.count;
		for (int m = 0; m < k.count; m++) { q.i[m] = k.i[m]; q.w[m] = k.w[m]; }
		q.n = k.n;
		q.d = k.distance - thickness;		// (C-IPC's offset: the barrier beyond the cloth's thickness)
		if (q.d > 0 && q.d < dhat) pairs_.push_back(q);
	};
	const std::vector<int>& vt = candidates_.vt;
	for (std::size_t k = 0; k + 1 < vt.size(); k += 2) {
		const std::size_t t = std::size_t(vt[k + 1]);
		if (VertexTriangleProximity(vt[k], int(mesh_.triangles[3 * t]), int(mesh_.triangles[3 * t + 1]), int(mesh_.triangles[3 * t + 2]), at,
		                            dhat + thickness, c))
			take(c);
	}
	const std::vector<int>& ee = candidates_.ee;
	for (std::size_t k = 0; k + 1 < ee.size(); k += 2) {
		const std::size_t e = std::size_t(ee[k]), f = std::size_t(ee[k + 1]);
		if (EdgeEdgeProximity(int(mesh_.edges[2 * e]), int(mesh_.edges[2 * e + 1]), int(mesh_.edges[2 * f]), int(mesh_.edges[2 * f + 1]), at,
		                      dhat + thickness, c))
			take(c);
	}
}

Real IpcSolver::EnergyAt(const ParticleData& p, const Vec3Array& x) {
	Real e = 0;
	for (std::size_t i = 0; i < p.size(); i++) {
		if (p.inv_mass[i] <= 0) continue;
		const Vec3 d = Get(x, i) - Get(hat_, i);
		e += p.mass[i] / (2 * h2_) * Dot(d, d);
	}
	for (const Spring& s : springs_) {
		const Real l = Length(Get(x, std::size_t(s.a)) - Get(x, std::size_t(s.b))) - s.rest;
		e += s.ks / 2 * l * l;
	}
	for (const Pair& c : pairs_) e += kappa_ * Barrier(c.d, dhat);
	// friction: mu lambda f0(|u|)
	for (const Friction& f : friction_) {
		Real scale;
		const Real y = Length(Slide(f, x, scale));
		e += f.k * (y < eps_ ? -y * y * y / (3 * eps_ * eps_) + y * y / eps_ + eps_ / 3 : y);
	}
	return e;
}

Vec3 IpcSolver::Slide(const Friction& f, const Vec3Array& x, Real& scale) const {
	Vec3 d(0, 0, 0);
	for (int m = 0; m < f.count; m++) d += f.w[m] * (Get(x, std::size_t(f.i[m])) - Get(start_, std::size_t(f.i[m])));
	d -= f.moved;
	const Vec3 u = d - Dot(d, f.n) * f.n;
	const Real y = Length(u);
	scale = y < eps_ ? 2 / eps_ - y / (eps_ * eps_) : 1 / y;		// f1(y) / y
	return u;
}

Real IpcSolver::Energy(const ParticleData& p, const Vec3Array& x, Real h) {
	h2_ = h * h;
	if (hat_.size() != p.size()) {
		hat_.resize(p.size());
		for (std::size_t i = 0; i < p.size(); i++) Set(hat_, i, Vec3(p.x[i], p.y[i], p.z[i]) + h * Vec3(p.vx[i], p.vy[i], p.vz[i]) + h2_ * gravity);
	}
	FindPairs(p, x);
	return EnergyAt(p, x);
}

void IpcSolver::Gradient(const ParticleData& p, const Vec3Array& x, Vec3Array& g) {
	const std::size_t n = p.size();
	g.resize(n);
	for (std::size_t i = 0; i < n; i++)
		if (p.inv_mass[i] > 0) Set(g, i, (p.mass[i] / h2_) * (Get(x, i) - Get(hat_, i)));
	for (const Spring& s : springs_) {
		const Vec3 d = Get(x, std::size_t(s.a)) - Get(x, std::size_t(s.b));
		const Real len = Length(d);
		if (len < Real(1e-12)) continue;
		const Vec3 f = (s.ks * (len - s.rest) / len) * d;
		Add(g, std::size_t(s.a), f);
		Add(g, std::size_t(s.b), -f);
	}
	for (const Pair& c : pairs_) {
		const Real b1 = kappa_ * Barrier1(c.d, dhat);
		for (int m = 0; m < c.count; m++) Add(g, std::size_t(c.i[m]), (b1 * c.w[m]) * c.n);
	}
	for (const Friction& f : friction_) {
		Real scale;
		const Vec3 u = Slide(f, x, scale);
		for (int m = 0; m < f.count; m++) Add(g, std::size_t(f.i[m]), (f.k * scale * f.w[m]) * u);
	}
	for (std::size_t i = 0; i < n; i++)
		if (p.inv_mass[i] <= 0) Set(g, i, Vec3(0, 0, 0));
}

// H v: the masses, the springs' Hessians projected to their positive parts,
// the contacts' Gauss-Newton parts kappa b'' (g . v) g
void IpcSolver::Prepare(const Vec3Array& x) {
	spring_u_.resize(springs_.size());
	spring_across_.resize(springs_.size());
	for (std::size_t k = 0; k < springs_.size(); k++) {
		const Spring& s = springs_[k];
		const Vec3 d = Get(x, std::size_t(s.a)) - Get(x, std::size_t(s.b));
		const Real len = Length(d);
		spring_u_[k] = len < Real(1e-12) ? Vec3(0, 0, 0) : d / len;
		spring_across_[k] = len < Real(1e-12) ? Real(0) : std::max(Real(0), Real(1) - s.rest / len);
	}
	pair_k_.resize(pairs_.size());
	for (std::size_t j = 0; j < pairs_.size(); j++) pair_k_[j] = kappa_ * Barrier2(pairs_[j].d, dhat);
	// friction: mu lambda f1(y) / y across the motion u, mu lambda f1'(y)
	// along it (f1'(y) = 2 / eps - 2 y / eps^2 sticking, 0 sliding)
	friction_k_.resize(friction_.size());
	friction_along_.resize(friction_.size());
	friction_dir_.resize(friction_.size());
	for (std::size_t j = 0; j < friction_.size(); j++) {
		Real scale;
		const Vec3 u = Slide(friction_[j], x, scale);
		const Real y = Length(u);
		friction_k_[j] = friction_[j].k * scale;
		friction_along_[j] = friction_[j].k * (y < eps_ ? 2 / eps_ - 2 * y / (eps_ * eps_) : Real(0));
		friction_dir_[j] = y > Real(1e-12) ? u / y : Vec3(0, 0, 0);
	}
}

void IpcSolver::Multiply(const ParticleData& p, const Vec3Array& x, const Vec3Array& v, Vec3Array& out) {
	const std::size_t n = p.size();
	out.resize(n);
	for (std::size_t i = 0; i < n; i++)
		if (p.inv_mass[i] > 0) Set(out, i, mass_h2_[i] * Get(v, i));
	(void)x;		// (its parts are Prepare()'s)
	for (std::size_t k = 0; k < springs_.size(); k++) {
		const Spring& s = springs_[k];
		const Vec3& u = spring_u_[k];
		const Vec3 dv = Get(v, std::size_t(s.a)) - Get(v, std::size_t(s.b));
		const Real along = Dot(u, dv);
		const Vec3 f = s.ks * (along * u + spring_across_[k] * (dv - along * u));
		Add(out, std::size_t(s.a), f);
		Add(out, std::size_t(s.b), -f);
	}
	for (std::size_t j = 0; j < pairs_.size(); j++) {
		const Pair& c = pairs_[j];
		Real gv = 0;
		for (int m = 0; m < c.count; m++) gv += c.w[m] * Dot(c.n, Get(v, std::size_t(c.i[m])));
		const Real k = pair_k_[j] * gv;
		for (int m = 0; m < c.count; m++) Add(out, std::size_t(c.i[m]), (k * c.w[m]) * c.n);
	}
	// friction: mu lambda f1(y) / y P (sum w v), P the tangent plane's projector
	for (std::size_t j = 0; j < friction_.size(); j++) {
		const Friction& f = friction_[j];
		Vec3 sv(0, 0, 0);
		for (int m = 0; m < f.count; m++) sv += f.w[m] * Get(v, std::size_t(f.i[m]));
		const Vec3 pv = sv - Dot(sv, f.n) * f.n, e = friction_dir_[j];
		const Vec3 t = friction_k_[j] * pv + ((friction_along_[j] - friction_k_[j]) * Dot(e, pv)) * e;
		for (int m = 0; m < f.count; m++) Add(out, std::size_t(f.i[m]), f.w[m] * t);
	}
	for (std::size_t i = 0; i < n; i++)
		if (p.inv_mass[i] <= 0) Set(out, i, Vec3(0, 0, 0));
}

void IpcSolver::Diagonal(const ParticleData& p, const Vec3Array& x, Vec3Array& dg) {
	const std::size_t n = p.size();
	dg.resize(n);
	for (std::size_t i = 0; i < n; i++) {
		const Real m = p.inv_mass[i] > 0 ? p.mass[i] / h2_ : Real(1);
		Set(dg, i, Vec3(m, m, m));
	}
	for (const Spring& s : springs_) {
		const Vec3 d = Get(x, std::size_t(s.a)) - Get(x, std::size_t(s.b));
		const Real len = Length(d);
		if (len < Real(1e-12)) continue;
		const Vec3 u = d / len;
		const Real across = std::max(Real(0), Real(1) - s.rest / len);
		const Vec3 k = s.ks * Vec3(u.x * u.x + across * (1 - u.x * u.x), u.y * u.y + across * (1 - u.y * u.y), u.z * u.z + across * (1 - u.z * u.z));
		Add(dg, std::size_t(s.a), k);
		Add(dg, std::size_t(s.b), k);
	}
	for (const Pair& c : pairs_) {
		const Real k = kappa_ * Barrier2(c.d, dhat);
		for (int m = 0; m < c.count; m++)
			Add(dg, std::size_t(c.i[m]), (k * c.w[m] * c.w[m]) * Vec3(c.n.x * c.n.x, c.n.y * c.n.y, c.n.z * c.n.z));
	}
	for (std::size_t j = 0; j < friction_.size(); j++) {		// (Prepare()'s parts)
		const Friction& f = friction_[j];
		const Vec3 e = friction_dir_[j];
		const Real k = friction_k_[j], a = friction_along_[j] - k;
		const Vec3 pd(k * (1 - f.n.x * f.n.x) + a * e.x * e.x, k * (1 - f.n.y * f.n.y) + a * e.y * e.y, k * (1 - f.n.z * f.n.z) + a * e.z * e.z);
		for (int m = 0; m < f.count; m++) Add(dg, std::size_t(f.i[m]), (f.w[m] * f.w[m]) * pd);
	}
}

// H dir = -g by conjugate gradients with the diagonal as preconditioner
int IpcSolver::Solve(const ParticleData& p, const Vec3Array& x, const Vec3Array& g, Vec3Array& dir) {
	const std::size_t n = p.size();
	Prepare(x);
	mass_h2_.resize(n);		// (Multiply()'s m / h^2, once)
	for (std::size_t i = 0; i < n; i++) mass_h2_[i] = p.mass[i] / h2_;
	Diagonal(p, x, diag_);
	dir.resize(n);
	r_.resize(n);
	z_.resize(n);
	for (std::size_t i = 0; i < n; i++) Set(r_, i, -Get(g, i));
	auto precondition = [&]() {
		for (std::size_t i = 0; i < n; i++) {
			z_.x[i] = r_.x[i] / diag_.x[i]; z_.y[i] = r_.y[i] / diag_.y[i]; z_.z[i] = r_.z[i] / diag_.z[i];
		}
	};
	precondition();
	s_ = z_;
	Real rz = Dot(r_, z_);
	const Real stop = cg_tolerance * cg_tolerance * Dot(r_, r_);
	int it = 0;
	for (; it < max_cg; it++) {
		if (Dot(r_, r_) <= stop) break;
		Multiply(p, x, s_, q_);
		const Real sq = Dot(s_, q_);
		if (!(sq > 0)) break;
		const Real a = rz / sq;
		for (std::size_t i = 0; i < n; i++) {
			Add(dir, i, a * Get(s_, i));
			Add(r_, i, -a * Get(q_, i));
		}
		precondition();
		const Real rz2 = Dot(r_, z_);
		const Real beta = rz2 / rz;
		rz = rz2;
		for (std::size_t i = 0; i < n; i++) Set(s_, i, Get(z_, i) + beta * Get(s_, i));
	}
	return it;
}

// the largest step along dir that keeps every pair 10 % of its distance
// apart: a pair's distance falls by at most the largest relative motion of
// a vertex of one side and one of the other (an obstacle's: the particle's
// motion)
Real IpcSolver::MaxStep(const ParticleData& p, const Vec3Array& x, const Vec3Array& dir) {
	const std::size_t n = p.size();
	Real alpha = 1;
	std::vector<Real>& speed = speed_;
	speed.resize(n);
	for (std::size_t i = 0; i < n; i++) speed[i] = Length(Get(dir, i));
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] <= 0 || speed[i] <= 0) continue;
		const Vec3 xi = Get(x, i), di = Get(dir, i);
		const Real dg = xi.y - ground;
		if (di.y < 0 && dg > 0) alpha = std::min(alpha, Real(0.9) * dg / -di.y);
		for (const IpcSphere& s : spheres) {
			const Real ds = Length(xi - s.centre) - s.radius;
			if (ds > 0 && ds < speed[i]) alpha = std::min(alpha, Real(0.9) * ds / speed[i]);
		}
		for (std::size_t k = 0; k < ellipsoids.size(); k++) {
			Real de;
			Vec3 ne;
			if (EllipsoidDistance(k, xi, de, ne) && de > 0 && de < speed[i]) alpha = std::min(alpha, Real(0.9) * de / speed[i]);
		}
		// the mesh: its triangles near the particle's path
		if (obstacle_mesh_) {
			Box b;
			b.Add(xi);
			b.Add(xi + di);
			b.Grow(dhat);
			const TriangleMesh& m = *obstacle_mesh_;
			mesh_tree_.Query(b, [&](int t) {
				const std::size_t tt = std::size_t(t);
				const Real dm = Length(xi - ClosestPointOnTriangle(xi, m.vertices[m.triangles[3 * tt]], m.vertices[m.triangles[3 * tt + 1]],
				                                                   m.vertices[m.triangles[3 * tt + 2]]));
				if (dm > 0 && dm < speed[i]) alpha = std::min(alpha, Real(0.9) * dm / speed[i]);
			});
		}
	}
	// the cloth's pairs that the motion could bring together
	trial_ = x;
	for (std::size_t i = 0; i < n; i++) Add(trial_, i, Get(dir, i));
	const Points at = At(x), end = At(trial_);
	ParticleBoxes(at, &end, n, dhat + thickness, boxes_);
	broad_->Find(mesh_, boxes_, candidates_);
	Contact c;		// (the proximity tests' reach is the motion: a pair further apart cannot close)
	const std::vector<int>& vt = candidates_.vt;
	for (std::size_t k = 0; k + 1 < vt.size(); k += 2) {
		const std::size_t t = std::size_t(vt[k + 1]);
		const int a = int(mesh_.triangles[3 * t]), b = int(mesh_.triangles[3 * t + 1]), cc = int(mesh_.triangles[3 * t + 2]);
		// how fast the two sides can close: the largest relative motion of a
		// vertex of one and one of the other (a convex combination of the
		// differences), not the sum of their speeds, which held a sheet
		// falling as a whole to small steps
		const Vec3 dp = Get(dir, std::size_t(vt[k]));
		const Real move = std::max(Length(dp - Get(dir, std::size_t(a))), std::max(Length(dp - Get(dir, std::size_t(b))), Length(dp - Get(dir, std::size_t(cc)))));
		if (move <= 0) continue;
		if (VertexTriangleProximity(vt[k], a, b, cc, at, move + thickness, c) && c.distance - thickness < move)
			alpha = std::min(alpha, Real(0.9) * std::max(Real(0), c.distance - thickness) / move);
	}
	const std::vector<int>& ee = candidates_.ee;
	for (std::size_t k = 0; k + 1 < ee.size(); k += 2) {
		const std::size_t e = std::size_t(ee[k]), f = std::size_t(ee[k + 1]);
		const int a = int(mesh_.edges[2 * e]), b = int(mesh_.edges[2 * e + 1]), q1 = int(mesh_.edges[2 * f]), q2 = int(mesh_.edges[2 * f + 1]);
		const Vec3 da = Get(dir, std::size_t(a)), db = Get(dir, std::size_t(b)), d1 = Get(dir, std::size_t(q1)), d2 = Get(dir, std::size_t(q2));
		const Real move = std::max(std::max(Length(da - d1), Length(da - d2)), std::max(Length(db - d1), Length(db - d2)));
		if (move <= 0) continue;
		if (EdgeEdgeProximity(a, b, q1, q2, at, move + thickness, c) && c.distance - thickness < move)
			alpha = std::min(alpha, Real(0.9) * std::max(Real(0), c.distance - thickness) / move);
	}
	return std::max(alpha, Real(0));
}

IpcStats IpcSolver::Step(ParticleData& p, Real h, const Vec3Array* external) {
	OPENCLOTH_PROFILE("IpcSolver::Step");
	IpcStats stats;
	const std::size_t n = p.size();
	h2_ = h * h;
	// x^: the inertial positions (and the external forces' share)
	hat_.resize(n);
	x_.resize(n);
	for (std::size_t i = 0; i < n; i++) {
		const Vec3 xi(p.x[i], p.y[i], p.z[i]);
		Set(x_, i, xi);
		if (p.inv_mass[i] <= 0) { Set(hat_, i, xi); continue; }
		Vec3 a = gravity;
		if (external) a += p.inv_mass[i] * Get(*external, i);
		Set(hat_, i, xi + h * Vec3(p.vx[i], p.vy[i], p.vz[i]) + h2_ * a);
	}
	// Newton from the start positions, which are free of intersections
	start_ = x_;
	eps_ = epsilon_v * h;
	friction_.clear();
	FindPairs(p, x_);
	// the lagged friction: each contact now, its normal force and normal for the step
	for (const Pair& c : pairs_) {
		const Real mu = ObstacleFriction(c.obstacle);
		if (mu <= 0) continue;
		Friction f;
		f.count = c.count;
		for (int m = 0; m < c.count; m++) { f.i[m] = c.i[m]; f.w[m] = c.w[m]; }
		f.n = c.n;
		f.k = mu * kappa_ * std::fabs(Barrier1(c.d, dhat));
		if (c.obstacle >= 0 && std::size_t(c.obstacle) < spheres.size()) {
			const IpcSphere& s = spheres[std::size_t(c.obstacle)];
			f.moved = h * Cross(s.omega, Get(x_, std::size_t(c.i[0])) - s.centre);
		}
		friction_.push_back(f);
	}
	Real energy = EnergyAt(p, x_);
	for (int it = 0; it < max_newton; it++) {
		stats.newton = it + 1;
		Gradient(p, x_, grad_);
		stats.cg += Solve(p, x_, grad_, dir_);
		Real biggest = 0;
		for (std::size_t i = 0; i < n; i++) biggest = std::max(biggest, Length(Get(dir_, i)));
		if (biggest / h < tolerance) { stats.converged = true; break; }
		// the line search: no closer than 10 % of any distance, then backtracking
		Real alpha = MaxStep(p, x_, dir_);
		const Real slope = Dot(grad_, dir_);
		for (int k = 0; k < 30; k++) {
			trial_ = x_;
			for (std::size_t i = 0; i < n; i++) Add(trial_, i, alpha * Get(dir_, i));
			FindPairs(p, trial_, true);
			const Real e = EnergyAt(p, trial_);
			if (e <= energy + Real(1e-4) * alpha * slope || alpha < Real(1e-6)) {
				energy = e;
				break;
			}
			alpha /= 2;
		}
		stats.min_step = std::min(stats.min_step, alpha);
		x_ = trial_;
		if (alpha * biggest / h < tolerance) break;		// stalled: the line search makes no headway
	}
	// the velocities from the motion
	stats.contacts = pairs_.size();
	stats.min_distance = 0;
	for (const Pair& c : pairs_)
		if (stats.min_distance == 0 || c.d < stats.min_distance) stats.min_distance = c.d;
	for (std::size_t i = 0; i < n; i++) {
		if (p.inv_mass[i] <= 0) continue;
		p.vx[i] = (x_.x[i] - p.x[i]) / h; p.vy[i] = (x_.y[i] - p.y[i]) / h; p.vz[i] = (x_.z[i] - p.z[i]) / h;
		p.x[i] = x_.x[i]; p.y[i] = x_.y[i]; p.z[i] = x_.z[i];
	}
	return stats;
}

}	// namespace opencloth
