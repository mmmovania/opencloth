// Last modified: 31 December 2026
// opencloth/vbd.cpp: see opencloth/vbd.h.
#include "opencloth/vbd.h"
#include "opencloth/profile.h"

#include <algorithm>
#include <cmath>

namespace opencloth {

namespace {
inline Vec3 Get(const Vec3Array& a, std::size_t i) { return Vec3(a.x[i], a.y[i], a.z[i]); }
inline void Set(Vec3Array& a, std::size_t i, const Vec3& v) { a.x[i] = v.x; a.y[i] = v.y; a.z[i] = v.z; }
inline Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
inline Vec3 Vel(const ParticleData& p, std::size_t i) { return Vec3(p.vx[i], p.vy[i], p.vz[i]); }

// std::fmax and std::fmin, inline (std:: calls the maths library for them,
// a call each in the hot loops), with the same results: NaN gives the other
// argument, and of two equal values (0 and -0) the first
inline Real Fmax(Real a, Real b) { return (a >= b || b != b) ? a : b; }
inline Real Fmin(Real a, Real b) { return (a <= b || b != b) ? a : b; }
}	// namespace

void VbdSolver::Clear() {
	springs.clear();
	triangles.clear();
	tets.clear();
	contacts.clear();
	colours.clear();
	refs_.clear();
	start_.clear();
	colour_.clear();
	has_last_v_ = false;
	n_ = 0;
	spring_k_.clear(); spring_lambda_.clear(); spring_c0_.clear();
	contact_state_.clear(); last_contact_state_.clear(); last_contact_start_.clear();
}

void VbdSolver::AddSprings(const std::vector<Spring>& s) {
	for (const Spring& sp : s) {
		VbdSpring v;
		v.a = sp.a;
		v.b = sp.b;
		v.rest = sp.rest;
		v.ks = sp.ks;
		v.beta = sp.ks > 0 ? -sp.kd / sp.ks : Real(0.0);
		springs.push_back(v);
	}
}

void VbdSolver::AddTriangles(const Cloth& cloth, const Lame& lame, Real beta) {
	const ParticleData& p = cloth.particles;
	for (std::size_t t = 0; t < cloth.num_triangles(); t++) {
		VbdTriangle e;
		for (int k = 0; k < 3; k++)
			e.v[k] = int(cloth.triangles[3 * t + std::size_t(k)]);
		if (!MakeTriangleRest(Pos(p, std::size_t(e.v[0])), Pos(p, std::size_t(e.v[1])), Pos(p, std::size_t(e.v[2])), e.rest))
			continue;
		e.lame = lame;
		e.beta = beta;
		triangles.push_back(e);
	}
}

void VbdSolver::AddTets(const Cloth& cloth, const Lame& lame, Real beta) {
	const ParticleData& p = cloth.particles;
	for (std::size_t t = 0; t < cloth.num_tets(); t++) {
		VbdTet e;
		for (int k = 0; k < 4; k++)
			e.v[k] = int(cloth.tets[4 * t + std::size_t(k)]);
		if (!MakeTetRest(Pos(p, std::size_t(e.v[0])), Pos(p, std::size_t(e.v[1])), Pos(p, std::size_t(e.v[2])),
		                 Pos(p, std::size_t(e.v[3])), e.rest))
			continue;
		e.lame = lame;
		e.beta = beta;
		tets.push_back(e);
	}
}

void VbdSolver::Build(std::size_t n) {
	n_ = n;
	// each particle's energies
	std::vector<std::vector<Ref>> refs(n);
	std::vector<std::vector<int>> neighbours(n);
	auto add = [&](int kind, int index, const int* v, int count) {
		for (int k = 0; k < count; k++) {
			refs[std::size_t(v[k])].push_back(Ref{ kind, index, k });
			for (int l = 0; l < count; l++)
				if (l != k) neighbours[std::size_t(v[k])].push_back(v[l]);
		}
	};
	for (std::size_t s = 0; s < springs.size(); s++) {
		const int v[2] = { springs[s].a, springs[s].b };
		add(0, int(s), v, 2);
	}
	for (std::size_t t = 0; t < triangles.size(); t++)
		add(1, int(t), triangles[t].v, 3);
	for (std::size_t t = 0; t < tets.size(); t++)
		add(2, int(t), tets[t].v, 4);
	refs_.clear();
	start_.assign(n + 1, 0);
	for (std::size_t i = 0; i < n; i++) {
		start_[i] = int(refs_.size());
		refs_.insert(refs_.end(), refs[i].begin(), refs[i].end());
	}
	start_[n] = int(refs_.size());
	// greedy colouring, in the particles' order: each gets the lowest colour
	// none of its neighbours has
	colour_.assign(n, -1);
	colours.clear();
	std::vector<int> used;		// used[c] == i: a neighbour of i has colour c
	for (std::size_t i = 0; i < n; i++) {
		for (int j : neighbours[i])
			if (colour_[std::size_t(j)] >= 0) {
				if (used.size() <= std::size_t(colour_[std::size_t(j)])) used.resize(std::size_t(colour_[std::size_t(j)]) + 1, -1);
				used[std::size_t(colour_[std::size_t(j)])] = int(i);
			}
		int c = 0;
		while (std::size_t(c) < used.size() && used[std::size_t(c)] == int(i))
			c++;
		colour_[i] = c;
		if (colours.size() <= std::size_t(c)) colours.resize(std::size_t(c) + 1);
		colours[std::size_t(c)].push_back(int(i));
	}
	// AVBD: the springs' penalties start in Predict(), from k_start
	spring_k_.assign(springs.size(), Real(0.0));
	spring_lambda_.assign(springs.size(), Real(0.0));
	spring_c0_.assign(springs.size(), Real(0.0));
	last_contact_state_.clear();
	last_contact_start_.clear();
}

void VbdSolver::Predict(const ParticleData& p, Real h, const Vec3Array* external) {
	OPENCLOTH_PROFILE("VbdSolver::Predict");
	const std::size_t n = p.size();
	if (n != n_) Build(n);
	y_.resize(n);
	positions.resize(n);
	const bool adaptive = init == VbdInit::Adaptive && has_last_v_ && last_v_.size() == n;
	for (std::size_t i = 0; i < n; i++) {
		const Vec3 x = Pos(p, i), v = Vel(p, i);
		if (!(p.inv_mass[i] > 0)) {
			Set(y_, i, x);
			Set(positions, i, x);
			continue;
		}
		Vec3 a = gravity;
		if (external) a += Get(*external, i) * p.inv_mass[i];
		Set(y_, i, x + h * v + (h * h) * a);
		Vec3 guess;
		switch (init) {
		case VbdInit::Previous: guess = x; break;
		case VbdInit::Inertia: guess = x + h * v; break;
		case VbdInit::InertiaAcceleration: guess = Get(y_, i); break;
		case VbdInit::Adaptive: {
			// a~ = a_ext times the part of the last step's acceleration along it (0..1)
			Real s = 1;
			const Real la = Length(a);
			if (adaptive && la > 0) {
				const Real along = Dot((v - Get(last_v_, i)) / h, a / la);
				s = along > la ? Real(1.0) : (along < 0 ? Real(0.0) : along / la);
			}
			guess = x + h * v + (h * h * s) * a;
			break;
		}
		}
		Set(positions, i, guess);
	}
	last_v_.resize(n);
	for (std::size_t i = 0; i < n; i++)
		Set(last_v_, i, Vel(p, i));
	has_last_v_ = true;
	if (!augmented)
		return;
	// AVBD's warm start (the paper's eq. 19): lambda = alpha gamma lambda,
	// k = max(gamma k, k_start m / h^2), m the ends' mean mass; and each hard
	// spring's error at the start
	if (spring_k_.size() != springs.size()) Build(n);
	for (std::size_t k = 0; k < springs.size(); k++) {
		const VbdSpring& sp = springs[k];
		const Real k0 = avbd.k_start * Real(0.5) * (p.mass[std::size_t(sp.a)] + p.mass[std::size_t(sp.b)]) / (h * h);
		if (sp.hard) {
			spring_lambda_[k] *= avbd.alpha * avbd.gamma;
			spring_k_[k] = Fmin(avbd.k_max, Fmax(avbd.gamma * spring_k_[k], k0));
			spring_c0_[k] = Length(Pos(p, std::size_t(sp.a)) - Pos(p, std::size_t(sp.b))) - sp.rest;
		} else {
			spring_lambda_[k] = 0;
			spring_k_[k] = Fmin(sp.ks, Fmax(avbd.gamma * spring_k_[k], k0));
		}
	}
}

void VbdSolver::UpdateVertex(const ParticleData& p, const MouseDrag& mouse, Real h, int i) {
	const std::size_t ui = std::size_t(i);
	const Vec3 x = Get(positions, ui), xt = Pos(p, ui);
	const Real inertia = p.mass[ui] / (h * h);
	Vec3 f = -inertia * (x - Get(y_, ui));
	Mat3 hess(inertia);
	const Vec3 dx = x - xt;
	// each energy's gradient and Hessian block, added to f and H as they come
	// (no zeroed temporaries per energy: this loop is most of VBD's time)
	for (int r = start_[ui]; r < start_[ui + 1]; r++) {
		const Ref& ref = refs_[std::size_t(r)];
		if (ref.kind == 0) {
			const VbdSpring& s = springs[std::size_t(ref.index)];
			const std::size_t other = std::size_t(ref.corner == 0 ? s.b : s.a);
			const Vec3 xo = Get(positions, other);
			const Vec3 u = x - xo;
			if (augmented && s.hard) {
				// AVBD's hard constraint C = |x - x_o| - rest - alpha C_start, its
				// energy k/2 C^2 + lambda C: the gradient (k C + lambda) n, the Hessian
				// k n n^T plus the geometric term |k C + lambda| (I - n n^T) / l,
				// each column replaced by its norm on the diagonal (eq. 17)
				const Real l = Length(u);
				if (!(l > Real(1e-9))) continue;
				const Vec3 n = u / l;
				const std::size_t k = std::size_t(ref.index);
				const Real c = l - s.rest - avbd.alpha * spring_c0_[k];
				const Real lam = spring_k_[k] * c + spring_lambda_[k];
				if (!(lam > 0) && !s.equality) continue;		// it pulls only: slack, it lets the cloth buckle (an equality pushes too)
				f -= lam * n;
				Mat3 he = spring_k_[k] * OuterProduct(n, n);
				const Real geo = std::fabs(lam) / l;
				he.c[0].x += geo * std::sqrt(Fmax(Real(0.0), 1 - n.x * n.x));
				he.c[1].y += geo * std::sqrt(Fmax(Real(0.0), 1 - n.y * n.y));
				he.c[2].z += geo * std::sqrt(Fmax(Real(0.0), 1 - n.z * n.z));
				hess += he;
				continue;
			}
			// the spring's gradient and its clamped Hessian block (AVBD: a finite
			// spring's stiffness ramps up to its ks, eq. 16)
			const DistanceTerm t = EvalDistance(u, s.rest);
			const Real ks = augmented ? spring_k_[std::size_t(ref.index)] : s.ks;
			f -= (ks * t.c) * t.n;
			hess += DistanceHessian(u, s.rest, ks, true);
			if (s.beta > 0) {
				// Rayleigh damping along the spring only, as the spring's own damping
				// kd: D = ks n n^T on the two ends' relative displacement this step,
				// -beta/h D (dx - dx_o), and beta/h D in H_i
				const Vec3 n = t.length > 0 ? t.n : Vec3(0, 0, 0);
				const Mat3 damp = s.ks * OuterProduct(n, n);
				const Real bh = s.beta / h;
				f -= bh * (damp * (dx - (xo - Pos(p, other))));
				hess += bh * damp;
			}
			continue;
		}
		const bool tri = ref.kind == 1;
		const int corners = tri ? 3 : 4;
		const int* v = tri ? triangles[std::size_t(ref.index)].v : tets[std::size_t(ref.index)].v;
		const Real beta = tri ? triangles[std::size_t(ref.index)].beta : tets[std::size_t(ref.index)].beta;
		Vec3 g, xs[4], ds[4];
		Mat3 he, damp;		// the energy's block, and the damping's
		Vec3 damp_dx;		// its damping matrix's row times this step's displacements
		for (int k = 0; k < corners; k++) {
			xs[k] = Get(positions, std::size_t(v[k]));
			ds[k] = xs[k] - Pos(p, std::size_t(v[k]));
		}
		const Vec3* dxs = beta > 0 ? ds : nullptr;
		if (tri) {
			const VbdTriangle& e = triangles[std::size_t(ref.index)];
			StvkVertex(e.rest, e.lame, xs, ref.corner, g, he, dxs, &damp_dx, &damp);
		} else {
			const VbdTet& e = tets[std::size_t(ref.index)];
			StvkVertex(e.rest, e.lame, xs, ref.corner, g, he, dxs, &damp_dx, &damp);
		}
		if (project_hessians) he = ProjectPositiveSemidefinite(he);
		f -= g;
		hess += he;
		if (beta > 0) {
			// Rayleigh damping of the relative motion: -beta/h D dx, D the
			// material part of the energy's Hessian, its row times every
			// corner's displacement this step, so that a rigid motion is not
			// damped; and its own block in H_i
			f -= (beta / h) * damp_dx;
			hess += (beta / h) * damp;
		}
	}
	// the mouse: a zero-length spring, its force at most max_force
	if (i == mouse.index) {
		const Vec3 d = x - mouse.target;
		const Real len = Length(d), ks = mouse.spring.ks;
		if (ks * len <= mouse.spring.max_force) {
			f -= ks * d;
			hess += Mat3(ks);
		} else {
			const Vec3 nrm = d / len;
			const Real k = mouse.spring.max_force / len;
			f -= mouse.spring.max_force * nrm;
			hess += k * (Mat3(Real(1.0)) - OuterProduct(nrm, nrm));
		}
	}
	// the obstacles: penalty energies with friction
	for (int k = contact_start_[ui]; k < contact_start_[ui + 1]; k++) {
		const Contact& c = contacts[std::size_t(contact_list_[std::size_t(k)])];
		if (augmented) {
			// AVBD: a hard inequality C = n . (x - target) - alpha C_start >= 0,
			// lambda <= 0 pushing out; friction a hard constraint on the sliding
			// u, its lambda in the cone |lambda_t| <= mu |lambda_n|
			const ContactState& st = contact_state_[std::size_t(k)];
			const Real cn = Dot(c.n, x - c.target) - avbd.alpha * st.c0;
			const Real lam_n = st.k_n * cn + st.lambda_n;
			if (!(lam_n < 0)) continue;		// letting go
			const Mat3 nn = OuterProduct(c.n, c.n), tangent = Mat3(Real(1.0)) - nn;
			f -= lam_n * c.n;
			hess += st.k_n * nn;
			if (!(c.friction > 0) && !c.stop) continue;
			const Vec3 u = tangent * (dx - h * c.velocity);
			Vec3 lam_t = st.k_t * u + st.lambda_t;
			const Real bound = c.stop ? Real(1e30) : -c.friction * lam_n, lt = Length(lam_t);
			Real kt = st.k_t;
			if (lt > bound) {
				// sliding: the force on the cone, and in the Hessian its secant
				// stiffness |lambda_t| / |u| (the paper's rescaling, eq. 14), so the
				// step is not held back as if it were sticking
				lam_t = (bound / lt) * lam_t;
				const Real ul = Length(u);
				kt = ul > Real(1e-12) ? Fmin(st.k_t, bound / ul) : st.k_t;
			}
			f -= lam_t;
			hess += kt * tangent;
			continue;
		}
		const Real depth = Dot(c.n, c.target - x);
		if (!(depth > 0)) continue;
		const Real kc = contact_stiffness, lambda = kc * depth;
		const Mat3 nn = OuterProduct(c.n, c.n), tangent = Mat3(Real(1.0)) - nn;
		f += lambda * c.n;
		hess += kc * nn;
		const Vec3 rel = dx - h * c.velocity;
		const Vec3 u = tangent * rel;
		if (c.stop) {
			f -= kc * u;
			hess += kc * tangent;
		} else if (c.friction > 0) {
			const Real ul = Length(u), eps = friction_epsilon * h;
			// f1(|u|) / |u|: 1/|u| when sliding, 2/eps - |u|/eps^2 below eps
			const Real f1_over = ul >= eps ? Real(1.0) / ul : Real(2.0) / eps - ul / (eps * eps);
			const Real k = c.friction * lambda * f1_over;
			f -= k * u;
			hess += k * tangent;
		}
	}
	// the self-contacts (OGC's energy, #96)
	if (self_contacts)
		self_contacts->Add(i, Points{ positions.x.data(), positions.y.data(), positions.z.data() },
		                   Points{ p.x.data(), p.y.data(), p.z.data() }, f, hess);
	const Real det = Determinant(hess);
	if (!(std::fabs(det) > Real(1e-20) * inertia * inertia * inertia))
		return;
	Set(positions, ui, x + Inverse(hess) * f);
}

void VbdSolver::Solve(const ParticleData& p, const MouseDrag& mouse, Real h) {
	OPENCLOTH_PROFILE("VbdSolver::Solve");
	const std::size_t n = p.size();
	// each particle's contacts
	contact_start_.assign(n + 1, 0);
	for (const Contact& c : contacts)
		if (c.count == 1 && c.i[0] >= 0 && std::size_t(c.i[0]) < n) contact_start_[std::size_t(c.i[0]) + 1]++;
	for (std::size_t i = 0; i < n; i++)
		contact_start_[i + 1] += contact_start_[i];
	contact_list_.assign(std::size_t(contact_start_[n]), 0);
	{
		std::vector<int> fill(contact_start_.begin(), contact_start_.end() - 1);
		for (std::size_t k = 0; k < contacts.size(); k++) {
			const Contact& c = contacts[k];
			if (c.count == 1 && c.i[0] >= 0 && std::size_t(c.i[0]) < n)
				contact_list_[std::size_t(fill[std::size_t(c.i[0])]++)] = int(k);
		}
	}
	if (augmented) {
		// each contact's state, warm started from the same particle's contact
		// of the last step (the k-th of its contacts), else from k_start m / h^2
		contact_state_.assign(contact_list_.size(), ContactState());
		const bool warm = last_contact_start_.size() == n + 1;
		for (std::size_t i = 0; i < n; i++)
			for (int k = contact_start_[i]; k < contact_start_[i + 1]; k++) {
				ContactState& st = contact_state_[std::size_t(k)];
				const Real k0 = avbd.k_start * p.mass[i] / (h * h);
				const int slot = k - contact_start_[i], old = warm ? last_contact_start_[i] + slot : -1;
				if (warm && old < last_contact_start_[i + 1]) {
					const ContactState& o = last_contact_state_[std::size_t(old)];
					// gamma only, not alpha gamma as the paper's eq. 19: a contact has
					// no error from before the step to keep (its C_start is 0 unless the
					// particle starts inside), and alpha would drop half of the weight a
					// resting particle needs, so that it sinks until k C makes it up
					st.lambda_n = avbd.gamma * o.lambda_n;
					st.lambda_t = avbd.gamma * o.lambda_t;
					st.k_n = Fmax(avbd.gamma * o.k_n, k0);
					st.k_t = Fmax(avbd.gamma * o.k_t, k0);
				} else {
					st.k_n = st.k_t = k0;
				}
				const Contact& c = contacts[std::size_t(contact_list_[std::size_t(k)])];
				st.c0 = Fmin(Real(0.0), Dot(c.n, Pos(p, i) - c.target));		// already inside at the start
			}
	}
	const bool chebyshev = rho > 0 && !augmented;
	if (chebyshev) {
		prev1_ = positions;
		prev2_ = positions;
	}
	Real omega = 1;
	for (int it = 0; it < iterations; it++) {
		for (const std::vector<int>& colour : colours)
			for (int i : colour)
				if (p.inv_mass[std::size_t(i)] > 0)
					UpdateVertex(p, mouse, h, i);
		if (augmented) DualUpdate(p, h);
		if (!chebyshev) continue;
		omega = it == 0 ? Real(1.0) : (it == 1 ? Real(2.0) / (Real(2.0) - rho * rho) : Real(4.0) / (Real(4.0) - rho * rho * omega));
		for (std::size_t i = 0; i < n; i++) {
			if (!(p.inv_mass[i] > 0)) continue;
			const Vec3 x = omega * (Get(positions, i) - Get(prev2_, i)) + Get(prev2_, i);
			Set(prev2_, i, Get(prev1_, i));
			Set(prev1_, i, x);
			Set(positions, i, x);
		}
	}
	if (augmented) {
		last_contact_state_ = contact_state_;
		last_contact_start_ = contact_start_;
	}
}

// AVBD's dual step (eqs. 11 to 13, 16), after each iteration: a hard
// constraint's lambda = k C + lambda (a contact's clamped to pushing, its
// friction to the cone), and its k += beta |C| while lambda is inside its
// bounds; a finite spring's k += beta |C|, up to its ks
void VbdSolver::DualUpdate(const ParticleData& p, Real h) {
	for (std::size_t k = 0; k < springs.size(); k++) {
		const VbdSpring& sp = springs[k];
		const Real l = Length(Get(positions, std::size_t(sp.a)) - Get(positions, std::size_t(sp.b)));
		if (sp.hard) {
			// an inequality, l <= rest: lambda >= 0, tension only; an equality
			// (a joint): lambda either way
			const Real c = l - sp.rest - avbd.alpha * spring_c0_[k];
			const Real lam = spring_k_[k] * c + spring_lambda_[k];
			spring_lambda_[k] = sp.equality ? lam : Fmax(Real(0.0), lam);
			if (lam > 0 || sp.equality) spring_k_[k] = Fmin(avbd.k_max, spring_k_[k] + avbd.beta * std::fabs(c));
		} else if (spring_k_[k] < sp.ks) {
			spring_k_[k] = Fmin(sp.ks, spring_k_[k] + avbd.beta * std::fabs(l - sp.rest));
		}
	}
	const std::size_t n = p.size();
	for (std::size_t i = 0; i < n; i++)
		for (int k = contact_start_[i]; k < contact_start_[i + 1]; k++) {
			ContactState& st = contact_state_[std::size_t(k)];
			const Contact& c = contacts[std::size_t(contact_list_[std::size_t(k)])];
			const Vec3 x = Get(positions, i);
			const Real cn = Dot(c.n, x - c.target) - avbd.alpha * st.c0;
			const Real lam_n = st.k_n * cn + st.lambda_n;
			st.lambda_n = Fmin(Real(0.0), lam_n);
			if (lam_n < 0) st.k_n = Fmin(avbd.k_max, st.k_n + avbd.beta * std::fabs(cn));
			if (!(c.friction > 0) && !c.stop) continue;
			const Mat3 tangent = Mat3(Real(1.0)) - OuterProduct(c.n, c.n);
			const Vec3 u = tangent * (x - Pos(p, i) - h * c.velocity);
			Vec3 lam_t = st.k_t * u + st.lambda_t;
			const Real bound = c.stop ? Real(1e30) : -c.friction * st.lambda_n, lt = Length(lam_t);
			if (lt > bound) {
				lam_t = lt > 0 ? (bound / lt) * lam_t : Vec3(0, 0, 0);		// sliding: on the cone
			} else {
				st.k_t = Fmin(avbd.k_max, st.k_t + avbd.beta * Length(u));		// sticking
			}
			st.lambda_t = lam_t;
		}
}

Real VbdSolver::ContactForce(std::size_t c) const {
	for (std::size_t k = 0; k < contact_list_.size() && k < contact_state_.size(); k++)
		if (std::size_t(contact_list_[k]) == c) return -contact_state_[k].lambda_n;
	return 0;
}

void VbdSolver::Finish(ParticleData& p, Real h) {
	OPENCLOTH_PROFILE("VbdSolver::Finish");
	const Real inv_h = Real(1.0) / h;
	for (std::size_t i = 0; i < p.size(); i++) {
		if (p.inv_mass[i] > 0) {
			p.vx[i] = (positions.x[i] - p.x[i]) * inv_h;
			p.vy[i] = (positions.y[i] - p.y[i]) * inv_h;
			p.vz[i] = (positions.z[i] - p.z[i]) * inv_h;
		}
		p.x[i] = positions.x[i]; p.y[i] = positions.y[i]; p.z[i] = positions.z[i];
	}
}

Real VbdSolver::IncrementalPotential(const ParticleData& p, const Vec3Array& x, Real h) const {
	Real g = 0;
	for (std::size_t i = 0; i < p.size(); i++)
		if (p.inv_mass[i] > 0) {
			const Vec3 d = Get(x, i) - Get(y_, i);
			g += p.mass[i] / (2 * h * h) * Dot(d, d);
		}
	for (const VbdSpring& s : springs)
		g += SpringEnergy(Get(x, std::size_t(s.a)), Get(x, std::size_t(s.b)), s.rest, s.ks);
	for (const VbdTriangle& e : triangles) {
		const Vec3 xs[3] = { Get(x, std::size_t(e.v[0])), Get(x, std::size_t(e.v[1])), Get(x, std::size_t(e.v[2])) };
		g += StvkEnergy(e.rest, e.lame, xs);
	}
	for (const VbdTet& e : tets) {
		const Vec3 xs[4] = { Get(x, std::size_t(e.v[0])), Get(x, std::size_t(e.v[1])), Get(x, std::size_t(e.v[2])), Get(x, std::size_t(e.v[3])) };
		g += StvkEnergy(e.rest, e.lame, xs);
	}
	return g;
}

void VbdSolver::PotentialGradient(const ParticleData& p, const Vec3Array& x, Real h, Vec3Array& out) const {
	const std::size_t n = p.size();
	out.resize(n);
	auto add = [&](int i, const Vec3& v) { Set(out, std::size_t(i), Get(out, std::size_t(i)) + v); };
	for (std::size_t i = 0; i < n; i++)
		if (p.inv_mass[i] > 0) Set(out, i, (p.mass[i] / (h * h)) * (Get(x, i) - Get(y_, i)));
	for (const VbdSpring& s : springs) {
		Vec3 g[2];
		SpringGradient(Get(x, std::size_t(s.a)), Get(x, std::size_t(s.b)), s.rest, s.ks, g);
		add(s.a, g[0]); add(s.b, g[1]);
	}
	for (const VbdTriangle& e : triangles) {
		const Vec3 xs[3] = { Get(x, std::size_t(e.v[0])), Get(x, std::size_t(e.v[1])), Get(x, std::size_t(e.v[2])) };
		Vec3 g[3];
		StvkGradient(e.rest, e.lame, xs, g);
		for (int k = 0; k < 3; k++) add(e.v[k], g[k]);
	}
	for (const VbdTet& e : tets) {
		const Vec3 xs[4] = { Get(x, std::size_t(e.v[0])), Get(x, std::size_t(e.v[1])), Get(x, std::size_t(e.v[2])), Get(x, std::size_t(e.v[3])) };
		Vec3 g[4];
		StvkGradient(e.rest, e.lame, xs, g);
		for (int k = 0; k < 4; k++) add(e.v[k], g[k]);
	}
	for (std::size_t i = 0; i < n; i++)		// the pinned particles do not move
		if (!(p.inv_mass[i] > 0)) Set(out, i, Vec3(0, 0, 0));
}

Real VbdSolver::MaxStretch(const ParticleData& p) const {
	Real most = 0;
	for (const VbdSpring& s : springs)
		if (s.rest > 0) most = Fmax(most, (Length(Pos(p, std::size_t(s.a)) - Pos(p, std::size_t(s.b))) - s.rest) / s.rest);
	return most;
}

}	// namespace opencloth
