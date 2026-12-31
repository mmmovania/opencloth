// Last modified: 31 December 2026
// src/ogc.cpp: see opencloth/ogc.h
#include "opencloth/ogc.h"
#include "opencloth/profile.h"

#include "opencloth/proximity.h"

#include <algorithm>
#include <cmath>
#include <set>

namespace opencloth {

void OgcTopology::Build(const CollisionMesh& mesh) {
	const int n = int(mesh.num_particles);
	edge_of.clear();
	triangle_of.clear();
	std::vector<std::set<int>> around(static_cast<std::size_t>(n));
	for (std::size_t e = 0; e < mesh.num_edges(); e++) {
		const int a = int(mesh.edges[2 * e]), b = int(mesh.edges[2 * e + 1]);
		edge_of[std::make_pair(std::min(a, b), std::max(a, b))] = int(e);
		around[std::size_t(a)].insert(b);
		around[std::size_t(b)].insert(a);
	}
	first.assign(std::size_t(n) + 1, 0);
	neighbours.clear();
	for (int i = 0; i < n; i++) {
		first[std::size_t(i)] = int(neighbours.size());
		neighbours.insert(neighbours.end(), around[std::size_t(i)].begin(), around[std::size_t(i)].end());
	}
	first[std::size_t(n)] = int(neighbours.size());
	far0.assign(mesh.num_edges(), -1);
	far1.assign(mesh.num_edges(), -1);
	vertex_owner.assign(std::size_t(n), -1);
	edge_owner.assign(mesh.num_edges(), -1);
	for (std::size_t t = 0; t < mesh.num_triangles(); t++) {		// in increasing order: the first is the owner
		const int v[3] = { int(mesh.triangles[3 * t]), int(mesh.triangles[3 * t + 1]), int(mesh.triangles[3 * t + 2]) };
		int sorted[3] = { v[0], v[1], v[2] };
		std::sort(sorted, sorted + 3);
		triangle_of[std::make_tuple(sorted[0], sorted[1], sorted[2])] = int(t);
		for (int k = 0; k < 3; k++) {
			if (vertex_owner[std::size_t(v[k])] < 0) vertex_owner[std::size_t(v[k])] = int(t);
			const int e = Edge(v[k], v[(k + 1) % 3]);
			if (e < 0) continue;
			if (edge_owner[std::size_t(e)] < 0) edge_owner[std::size_t(e)] = int(t);
			const int far = v[(k + 2) % 3];
			if (far0[std::size_t(e)] < 0) far0[std::size_t(e)] = far;
			else if (far1[std::size_t(e)] < 0 && far != far0[std::size_t(e)]) far1[std::size_t(e)] = far;
		}
	}
}

int OgcTopology::Edge(int a, int b) const {
	const auto it = edge_of.find(std::make_pair(std::min(a, b), std::max(a, b)));
	return it == edge_of.end() ? -1 : it->second;
}

int OgcTopology::Triangle(int a, int b, int c) const {
	int s[3] = { a, b, c };
	std::sort(s, s + 3);
	const auto it = triangle_of.find(std::make_tuple(s[0], s[1], s[2]));
	return it == triangle_of.end() ? -1 : it->second;
}

bool InVertexBlock(const OgcTopology& topology, int u, const Points& x, const Vec3& point) {
	const Vec3 xu = x(u), d = point - xu;
	for (int k = topology.first[std::size_t(u)]; k < topology.first[std::size_t(u) + 1]; k++)
		if (Dot(d, xu - x(topology.neighbours[std::size_t(k)])) < 0) return false;
	return true;
}

bool InEdgeBlock(const OgcTopology& topology, int e, const Points& x, const Vec3& point, const Vec3& foot) {
	const Vec3 d = point - foot;
	for (int far : { topology.far0[std::size_t(e)], topology.far1[std::size_t(e)] })
		if (far >= 0 && Dot(d, foot - x(far)) < 0) return false;
	return true;
}

bool OgcVertexTriangle(const OgcTopology& topology, int p, int t, int a, int b, int c, const Points& x, Real reach,
                       Contact& out, const Points* start) {
	if (!VertexTriangleProximity(p, a, b, c, x, reach, out, start))
		return false;
	// the piece of t closest to p: the corners with a weight (Ericson's
	// regions give exact zeros), a corner, an edge or the inside
	int piece[3], count = 0;
	for (int k = 1; k < 4; k++)
		if (out.w[k] != 0) piece[count++] = out.i[k];
	const Vec3 xp = x(p);
	if (count == 1)
		return topology.vertex_owner[std::size_t(piece[0])] == t && InVertexBlock(topology, piece[0], x, xp);
	if (count == 2) {
		const int e = topology.Edge(piece[0], piece[1]);
		if (e < 0 || topology.edge_owner[std::size_t(e)] != t) return false;
		Vec3 foot(0, 0, 0);
		for (int k = 1; k < 4; k++) foot -= out.w[k] * x(out.i[k]);
		return InEdgeBlock(topology, e, x, xp, foot);
	}
	return true;		// the inside: its own block, t its only triangle
}

bool OgcEdgeEdge(int p1, int p2, int q1, int q2, const Points& x, Real reach, Contact& out, const Points* start, Real slack) {
	if (!EdgeEdgeProximity(p1, p2, q1, q2, x, reach, out, start))
		return false;
	if (out.w[0] != 0 && out.w[1] != 0 && out.w[2] != 0 && out.w[3] != 0)		// both closest points inside their edges
		return true;
	if (!(slack > 0))
		return false;
	// the lines' closest points: within slack of both edges, along each
	const Vec3 d1 = x(p2) - x(p1), d2 = x(q2) - x(q1), r0 = x(p1) - x(q1);
	const Real a11 = Dot(d1, d1), a22 = Dot(d2, d2), a12 = Dot(d1, d2), den = a11 * a22 - a12 * a12;
	if (den <= Real(1e-6) * a11 * a22) return true;		// nearly parallel
	const Real s = (a12 * Dot(d2, r0) - a22 * Dot(d1, r0)) / den, t = (a11 * Dot(d2, r0) - a12 * Dot(d1, r0)) / den;
	const Real m1 = slack / std::sqrt(a11), m2 = slack / std::sqrt(a22);
	return s >= -m1 && s <= 1 + m1 && t >= -m2 && t <= 1 + m2;
}

void OgcEvaluate(const Contact& gathered, const Points& x, Contact& out, const Points* start) {
	const Real far = Real(1e30);
	if (gathered.w[0] != 1) {		// two edges
		EdgeEdgeProximity(gathered.i[0], gathered.i[1], gathered.i[2], gathered.i[3], x, far, out, start);
		return;
	}
	int piece[3], count = 0;
	for (int k = 1; k < 4; k++)
		if (gathered.w[k] != 0) piece[count++] = gathered.i[k];
	if (count == 3) {
		VertexTriangleProximity(gathered.i[0], piece[0], piece[1], piece[2], x, far, out, start);
		return;
	}
	// a corner or an edge: the closest point on it, the weights in the
	// gathered contact's places (the other corners 0)
	const int p = gathered.i[0];
	const Vec3 xp = x(p);
	Real s = 0;
	Vec3 q = x(piece[0]);
	if (count == 2) {
		const Vec3 a = x(piece[0]), ab = x(piece[1]) - a;
		const Real len2 = Dot(ab, ab);
		s = len2 > Real(1e-20) ? std::min(Real(1), std::max(Real(0), Dot(xp - a, ab) / len2)) : Real(0);
		q = a + s * ab;
	}
	out = gathered;
	for (int k = 1; k < 4; k++) {
		const int i = gathered.i[k];
		out.w[k] = gathered.w[k] == 0 ? Real(0) : i == piece[0] ? -(count == 2 ? 1 - s : Real(1)) : -s;
	}
	const Vec3 d = xp - q;
	const Real len = Length(d);
	Vec3 n = gathered.n;		// they touch: the gathered normal
	if (len > Real(1e-12)) n = d / len;
	if (start) {
		Vec3 s0(0, 0, 0);
		for (int k = 0; k < out.count; k++) s0 += out.w[k] * (*start)(out.i[k]);
		if (len <= Real(1e-12) && Dot(n, s0) < 0) n = -n;
	}
	out.n = n;
	out.distance = Dot(n, d);
}

void OgcEnergyDerivatives(Real d, Real k, Real r, Real& g1, Real& g2) {
	const Real tau = Real(0.5) * r;
	d = std::max(d, Real(0.001) * r);
	if (d >= tau) {
		g1 = -k * (r - d);
		g2 = k;
	} else {
		const Real kp = tau * k * (r - tau);
		g1 = -kp / d;
		g2 = kp / (d * d);
	}
}

void OgcContactEnergy::Build(const CollisionMesh& mesh, const OgcTopology& topology, const std::vector<Contact>& pairs) {
	topology_ = &topology;
	pairs_.clear();
	for (const Contact& c : pairs) {
		Pair q;
		for (int k = 0; k < 4; k++) q.i[k] = c.i[k];
		q.triangle = c.w[0] == 1 ? topology.Triangle(c.i[1], c.i[2], c.i[3]) : -1;
		pairs_.push_back(q);
	}
	const std::size_t n = mesh.num_particles;
	first_.assign(n + 1, 0);
	for (const Pair& q : pairs_)
		for (int k = 0; k < 4; k++) first_[std::size_t(q.i[k]) + 1]++;
	for (std::size_t i = 0; i < n; i++) first_[i + 1] += first_[i];
	list_.assign(std::size_t(first_[n]), 0);
	std::vector<int> fill(first_.begin(), first_.end() - 1);
	for (std::size_t k = 0; k < pairs_.size(); k++)
		for (int m = 0; m < 4; m++) list_[std::size_t(fill[std::size_t(pairs_[k].i[m])]++)] = int(k);
}

bool OgcContactEnergy::Evaluate(const Pair& q, const Points& x, const Points& start, Contact& c) const {
	const bool on = q.triangle >= 0 ? OgcVertexTriangle(*topology_, q.i[0], q.triangle, q.i[1], q.i[2], q.i[3], x, radius, c, &start)
	                                : OgcEdgeEdge(q.i[0], q.i[1], q.i[2], q.i[3], x, radius, c, &start);
	if (!on) return false;
	// a pair that has crossed since the start (where nothing bounds the
	// moves, as on the CPU): the normal to the side it started on, the
	// distance negative, the strongest push back
	Real s0 = 0;
	for (int m = 0; m < 4; m++) s0 += c.w[m] * Dot(c.n, start(c.i[m]));
	if (s0 < 0) { c.n = -c.n; c.distance = -c.distance; }
	return true;
}

bool OgcContactEnergy::Evaluate(const Pair& q, int v, const Points& x, const Points& start, Contact& c, Real& w) const {
	if (!Evaluate(q, x, start, c)) return false;
	w = 0;
	for (int m = 0; m < 4; m++)
		if (c.i[m] == v) w = c.w[m];
	return w != 0;
}

void OgcContactEnergy::Contacts(const Points& x, const Points& start, std::vector<Contact>& out, std::vector<int>& kinds) const {
	out.clear();
	kinds.clear();
	if (!topology_) return;
	for (const Pair& q : pairs_) {
		Contact c;
		if (!Evaluate(q, x, start, c)) continue;
		int kind = kOgcEdgeEdge;
		if (q.triangle >= 0) {		// the triangle's corners with a weight: 3 its inside, 2 an edge, 1 a corner
			int on = 0;
			for (int m = 1; m < 4; m++) on += c.w[m] != 0 ? 1 : 0;
			kind = on == 3 ? kOgcVertexFace : on == 2 ? kOgcVertexEdge : kOgcVertexVertex;
		}
		out.push_back(c);
		kinds.push_back(kind);
	}
}

int OgcContactEnergy::Add(int v, const Points& x, const Points& start, Vec3& f, Mat3& H) const {
	int count = 0;
	if (!topology_ || std::size_t(v) + 1 >= first_.size()) return 0;
	for (int k = first_[std::size_t(v)]; k < first_[std::size_t(v) + 1]; k++) {
		Contact c;
		Real w;
		if (!Evaluate(pairs_[std::size_t(list_[std::size_t(k)])], v, x, start, c, w)) continue;
		Real g1, g2;
		OgcEnergyDerivatives(c.distance, stiffness, radius, g1, g2);
		const Mat3 nn = OuterProduct(c.n, c.n);
		f -= (g1 * w) * c.n;
		H += (g2 * w * w) * nn;
		if (friction > 0 && g1 < 0) {		// the friction, on the pair's sliding since the start
			Vec3 rel(0, 0, 0);
			for (int m = 0; m < 4; m++) rel += c.w[m] * (x(c.i[m]) - start(c.i[m]));
			const Vec3 u = rel - Dot(rel, c.n) * c.n;
			const Real ul = Length(u), eps = friction_epsilon;
			const Real f1_over = ul >= eps ? Real(1) / ul : Real(2) / eps - ul / (eps * eps);
			const Real kf = friction * (-g1) * f1_over;
			f -= (kf * w) * u;
			H += (kf * w * w) * (Mat3(Real(1)) - nn);
		}
		count++;
	}
	return count;
}

int OgcContactEnergy::Correct(int v, const Points& x, const Points& start, const Real* inv_mass, Vec3& dx) const {
	dx = Vec3(0, 0, 0);
	if (!topology_ || std::size_t(v) + 1 >= first_.size() || inv_mass[v] <= 0) return 0;
	int count = 0;
	Vec3 sum(0, 0, 0);
	for (int k = first_[std::size_t(v)]; k < first_[std::size_t(v) + 1]; k++) {
		Contact c;
		Real w;
		if (!Evaluate(pairs_[std::size_t(list_[std::size_t(k)])], v, x, start, c, w)) continue;
		const Real violation = c.distance - radius;		// C
		if (violation >= 0) continue;
		Real s = 0;
		for (int m = 0; m < 4; m++) s += c.w[m] * c.w[m] * inv_mass[c.i[m]];
		if (s <= Real(1e-12)) continue;
		const Real dlambda = -violation / s;
		Vec3 d = (inv_mass[v] * w * dlambda) * c.n;
		if (friction > 0) {		// the pair's sliding since the start, taken back up to mu dlambda
			Vec3 rel(0, 0, 0);
			for (int m = 0; m < 4; m++) rel += c.w[m] * (x(c.i[m]) - start(c.i[m]));
			const Vec3 u = rel - Dot(rel, c.n) * c.n;
			const Real ul = Length(u);
			if (ul > Real(1e-12)) d -= (inv_mass[v] * w * std::fmin(ul / s, friction * dlambda) / ul) * u;
		}
		sum += d;
		count++;
	}
	if (count > 0) dx = sum / Real(count);
	return count;
}

void OgcContactEnergy::Project(const Points& x, const Points& start, const Real* inv_mass, std::vector<Vec3>& dx) const {
	OPENCLOTH_PROFILE("OgcContactEnergy::Project");
	const std::size_t n = first_.empty() ? 0 : first_.size() - 1;
	dx.assign(n, Vec3(0, 0, 0));
	for (std::size_t v = 0; v < n; v++)
		if (first_[v] < first_[v + 1]) Correct(int(v), x, start, inv_mass, dx[v]);
}

void OgcContactEnergy::Projection(const Contact& c, const Points& x, const Points& start, Mat3& m, Vec3& target) const {
	const Mat3 nn = OuterProduct(c.n, c.n);
	Vec3 from(0, 0, 0);
	for (int k = 0; k < 4; k++) from += c.w[k] * start(c.i[k]);
	target = radius * c.n + (from - Dot(from, c.n) * c.n);
	m = stiffness * nn;
	if (friction > 0) {		// the lagged friction's stiffness, on the pair's sliding since the start
		const Real lambda = stiffness * (radius - c.distance);
		Vec3 rel(0, 0, 0);
		for (int k = 0; k < 4; k++) rel += c.w[k] * (x(c.i[k]) - start(c.i[k]));
		const Vec3 u = rel - Dot(rel, c.n) * c.n;
		const Real ul = Length(u), eps = friction_epsilon;
		const Real f1_over = ul >= eps ? Real(1) / ul : Real(2) / eps - ul / (eps * eps);
		m += (friction * lambda * f1_over) * (Mat3(Real(1)) - nn);
	}
}

void OgcContactEnergy::Projections(const Points& x, const Points& start, std::vector<OgcProjection>& out) const {
	out.clear();
	if (!topology_) return;
	for (const Pair& q : pairs_) {
		Contact c;
		if (!Evaluate(q, x, start, c)) continue;
		OgcProjection t;
		for (int k = 0; k < 4; k++) { t.i[k] = c.i[k]; t.w[k] = c.w[k]; }
		Projection(c, x, start, t.m, t.target);
		out.push_back(t);
	}
}

int OgcContactEnergy::AddProjection(int v, const Points& x, const Points& start, const Points& y, const Real* inv_mass, Mat3& a, Vec3& b,
                                    Vec3& off) const {
	int count = 0;
	if (!topology_ || std::size_t(v) + 1 >= first_.size()) return 0;
	for (int k = first_[std::size_t(v)]; k < first_[std::size_t(v) + 1]; k++) {
		Contact c;
		Real w;
		if (!Evaluate(pairs_[std::size_t(list_[std::size_t(k)])], v, x, start, c, w)) continue;
		Mat3 m;
		Vec3 target, zy(0, 0, 0);
		Projection(c, x, start, m, target);
		for (int l = 0; l < 4; l++) zy += c.w[l] * y(c.i[l]);
		a += (w * w) * m;
		b += w * (m * (target - zy));
		for (int l = 0; l < 4; l++)
			if (c.i[l] != v && inv_mass[c.i[l]] > 0) off += (w * c.w[l]) * (m * (x(c.i[l]) - y(c.i[l])));
		count++;
	}
	return count;
}

void OgcContactEnergy::Implicit(const Contact& c, const Points& v, Real h, Vec3& force, Mat3& m) const {
	Real g1, g2;
	OgcEnergyDerivatives(c.distance, stiffness, radius, g1, g2);
	force = -g1 * c.n;
	const Mat3 nn = OuterProduct(c.n, c.n);
	m = g2 * nn;
	if (friction > 0 && g1 < 0) {		// the lagged friction, on the sliding the velocities predict
		Vec3 rel(0, 0, 0);
		for (int k = 0; k < 4; k++) rel += c.w[k] * v(c.i[k]);
		const Vec3 u = h * (rel - Dot(rel, c.n) * c.n);
		const Real ul = Length(u), eps = friction_epsilon;
		const Real f1_over = ul >= eps ? Real(1) / ul : Real(2) / eps - ul / (eps * eps);
		m += (friction * (-g1) * f1_over) * (Mat3(Real(1)) - nn);
	}
}

void OgcContactEnergy::ImplicitTerms(const Points& x, const Points& v, Real h, std::vector<OgcImplicitTerm>& out) const {
	out.clear();
	if (!topology_) return;
	for (const Pair& q : pairs_) {
		Contact c;
		if (!Evaluate(q, x, x, c)) continue;
		OgcImplicitTerm t;
		for (int k = 0; k < 4; k++) { t.i[k] = c.i[k]; t.w[k] = c.w[k]; }
		Implicit(c, v, h, t.force, t.m);
		out.push_back(t);
	}
}

int OgcContactEnergy::AddImplicit(int p, const Points& x, const Points& v, Real h, const Points* w, Vec3& out) const {
	int count = 0;
	if (!topology_ || std::size_t(p) + 1 >= first_.size()) return 0;
	for (int k = first_[std::size_t(p)]; k < first_[std::size_t(p) + 1]; k++) {
		Contact c;
		Real share;
		if (!Evaluate(pairs_[std::size_t(list_[std::size_t(k)])], p, x, x, c, share)) continue;
		Vec3 force;
		Mat3 m;
		Implicit(c, v, h, force, m);
		if (w) {
			Vec3 z(0, 0, 0);
			for (int l = 0; l < 4; l++) z += c.w[l] * (*w)(c.i[l]);
			out += share * (m * z);
		} else {
			out += share * force;
		}
		count++;
	}
	return count;
}

int OgcContactEnergy::AddLocalImplicit(int p, const Points& x, const Points& v, Real h, Vec3& f, Mat3& d, Vec3& off) const {
	int count = 0;
	if (!topology_ || std::size_t(p) + 1 >= first_.size()) return 0;
	for (int k = first_[std::size_t(p)]; k < first_[std::size_t(p) + 1]; k++) {
		Contact c;
		Real share;
		if (!Evaluate(pairs_[std::size_t(list_[std::size_t(k)])], p, x, x, c, share)) continue;
		Vec3 force;
		Mat3 m;
		Implicit(c, v, h, force, m);
		f += share * force;
		d += (share * share) * m;
		Vec3 z(0, 0, 0);
		for (int l = 0; l < 4; l++)
			if (c.i[l] != p) z += c.w[l] * v(c.i[l]);
		off += share * (m * z);
		count++;
	}
	return count;
}

int OgcContactEnergy::AddExplicit(int p, const Points& x, const Points& v, Real h, Real mass, Vec3& f) const {
	int count = 0;
	if (!topology_ || std::size_t(p) + 1 >= first_.size()) return 0;
	const Real cap = Real(kOgcExplicitCap) * mass / (h * h);
	for (int k = first_[std::size_t(p)]; k < first_[std::size_t(p) + 1]; k++) {
		Contact c;
		Real share;
		if (!Evaluate(pairs_[std::size_t(list_[std::size_t(k)])], p, x, x, c, share)) continue;
		Real g1, g2;
		OgcEnergyDerivatives(c.distance, stiffness, radius, g1, g2);
		const Real s2 = share * share;
		const Real lambda = std::min(-g1, cap / s2 * (radius - c.distance));		// a force the step can take
		Vec3 rel(0, 0, 0);
		for (int l = 0; l < 4; l++) rel += c.w[l] * v(c.i[l]);
		const Real vn = Dot(rel, c.n), damping = Real(kOgcExplicitDamping) * 2 * std::sqrt(Real(kOgcExplicitCap)) * mass / (h * s2);
		f += (share * std::max(lambda - damping * vn, Real(0))) * c.n;		// damped, never pulling
		if (friction > 0 && lambda > 0) {		// the lagged friction, at most what stops p's part of the sliding
			const Vec3 t = rel - vn * c.n;
			const Real tl = Length(t), ul = h * tl, eps = friction_epsilon;
			const Real f1 = ul >= eps ? Real(1) : (Real(2) - ul / eps) * ul / eps;
			const Real force = std::min(friction * lambda * f1, cap * h / s2 * tl);
			if (tl > 0) f -= (share * force / tl) * t;
		}
		count++;
	}
	return count;
}

void OgcAddForces(const std::vector<OgcImplicitTerm>& terms, Real scale, const Real* inv_mass, std::vector<Vec3>& b) {
	for (const OgcImplicitTerm& t : terms)
		for (int k = 0; k < 4; k++)
			if (inv_mass[t.i[k]] > 0) b[std::size_t(t.i[k])] += (scale * t.w[k]) * t.force;
}

void OgcAddProduct(const std::vector<OgcImplicitTerm>& terms, Real scale, const Real* inv_mass, const std::vector<Vec3>& x, std::vector<Vec3>& y) {
	for (const OgcImplicitTerm& t : terms) {
		Vec3 z(0, 0, 0);
		for (int l = 0; l < 4; l++) z += t.w[l] * x[std::size_t(t.i[l])];
		const Vec3 mz = t.m * z;
		for (int k = 0; k < 4; k++)
			if (inv_mass[t.i[k]] > 0) y[std::size_t(t.i[k])] += (scale * t.w[k]) * mz;
	}
}

void OgcAddDiagonal(const std::vector<OgcImplicitTerm>& terms, Real scale, const Real* inv_mass, std::vector<Mat3>& diag) {
	for (const OgcImplicitTerm& t : terms)
		for (int k = 0; k < 4; k++)
			if (inv_mass[t.i[k]] > 0) diag[std::size_t(t.i[k])] += (scale * t.w[k] * t.w[k]) * t.m;
}

void OgcImplicitExtra(const std::vector<OgcImplicitTerm>& terms, Real h, const Real* inv_mass, std::size_t n, BlockExtra& extra) {
	extra.diag.assign(n, Mat3());
	OgcAddDiagonal(terms, h * h, inv_mass, extra.diag);
	extra.add = [&terms, h, inv_mass](const std::vector<Vec3>& x, std::vector<Vec3>& y) { OgcAddProduct(terms, h * h, inv_mass, x, y); };
}

}	// namespace opencloth
