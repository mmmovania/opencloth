// Last modified: 31 December 2026
// opencloth/paper_scenes.cpp: see paper_scenes.h
#include "opencloth/paper_scenes.h"

#include "opencloth/ccd.h"
#include "opencloth/colliders.h"
#include "opencloth/contact.h"
#include "opencloth/delaunay.h"
#include "opencloth/fast_projection.h"
#include "opencloth/imex.h"
#include "opencloth/ipc.h"
#include "opencloth/mass_spring.h"
#include "opencloth/meshless_cloth.h"
#include "opencloth/meshless_fem.h"
#include "opencloth/pbd.h"
#include "opencloth/pd.h"
#include "opencloth/ogc.h"
#include "opencloth/sbd.h"
#include "opencloth/tet_mesh.h"
#include "opencloth/vbd.h"
#include "opencloth/wind.h"
#include "opencloth/xpbd.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace opencloth {

const char* PaperSceneName(int id) {
	switch (id) {
	case kEsicPatches: return "ESIC figure 1: patches at 10 %, 1 % and 0.1 % strain";
	case kProvotSheets: return "Provot figures 2 and 4: sheets hanging by two corners";
	case kProvotFlags: return "Provot figure 6: an elastic and a semi-rigid flag";
	case kXpbdIterations: return "XPBD figure 6: PBD and XPBD at 20, 40, 80 and 160 iterations";
	case kBaraffTable: return "Baraff and Witkin figure 1: cloth falling on a round table";
	case kBaraffCylinder: return "Baraff and Witkin figure 2: a sheet with two fixed particles falling on a cylinder";
	case kImexPostures: return "IMEX figure 7: hanging postures from soft to stiff springs";
	case kSbdStrains: return "SBD figure 3: x-stretch, y-stretch and shear stiffness varied";
	case kPdIterations: return "PD figure 4: PBD and PD at 4, 20, 40 and 80 iterations";
	case kPdMeshes: return "PD figure 5: one surface on four meshes";
	case kVbdRibbons: return "VBD figure 2: two ribbons twisted together";
	case kAvbdFlag: return "AVBD figure 5: a flag, VBD at 20 iterations, AVBD at 5 and 20";
	case kMeshlessSleeve: return "Meshless cloth: a sleeve twisted";
	case kOgcLayers: return "OGC figure 10: layers dropped onto a cylinder";
	case kIpcTwist: return "IPC figure 14: a mat twisted by its ends";
	case kMeshlessPoisson: return "Meshless FEM figure 6: the effect of Poisson's ratio";
	default: return "";
	}
}

const char* PaperSceneReference(int id) {
	switch (id) {
	case kEsicPatches:
		return "Goldenthal, Harmon, Fattal, Bercovier and Grinspun, Efficient Simulation of Inextensible Cloth, SIGGRAPH 2007";
	case kProvotSheets:
	case kProvotFlags:
		return "Provot, Deformation Constraints in a Mass-Spring Model to Describe Rigid Cloth Behavior, Graphics Interface 1995";
	case kXpbdIterations:
		return "Macklin, Mueller and Chentanez, XPBD: Position-Based Simulation of Compliant Constrained Dynamics, MIG 2016";
	case kBaraffTable:
	case kBaraffCylinder:
		return "Baraff and Witkin, Large Steps in Cloth Simulation, SIGGRAPH 1998";
	case kImexPostures:
		return "Desbrun, Schroeder and Barr, Interactive Animation of Structured Deformable Objects, Graphics Interface 1999";
	case kSbdStrains:
		return "Mueller, Chentanez, Kim and Macklin, Strain Based Dynamics, SCA 2014";
	case kPdIterations:
	case kPdMeshes:
		return "Bouaziz, Martin, Liu, Kavan and Pauly, Projective Dynamics: Fusing Constraint Projections for Fast Simulation, SIGGRAPH 2014";
	case kVbdRibbons:
		return "Chen, Liu, Yang and Yuksel, Vertex Block Descent, SIGGRAPH 2024";
	case kAvbdFlag:
		return "Giles, Diaz and Yuksel, Augmented Vertex Block Descent, SIGGRAPH 2025";
	case kMeshlessSleeve:
		return "Yuan, Chen and Gagalowicz, Meshless Virtual Cloth, MIRAGE 2009";
	case kOgcLayers:
		return "Chen, Hsu, Liu, Macklin, Yang and Yuksel, Offset Geometric Contact, SIGGRAPH 2025";
	case kMeshlessPoisson:
		return "Mueller, Keiser, Nealen, Pauly, Gross and Alexa, Point Based Animation of Elastic, Plastic and Melting Objects, SCA 2004";
	case kIpcTwist:
		return "Li, Ferguson, Schneider, Langlois, Zorin, Panozzo, Jiang and Kaufman, Incremental Potential Contact, SIGGRAPH 2020";
	default: return "";
	}
}

Cloth MakeHangingSheet(const Vec3& corner, Real size, int quads, Real gsm) {
	GridDesc g;
	g.nx = g.ny = quads;
	g.size_u = g.size_v = size;
	g.origin[0] = corner.x; g.origin[1] = corner.y; g.origin[2] = corner.z;
	g.axis_u[0] = 1; g.axis_u[1] = 0; g.axis_u[2] = 0;
	g.axis_v[0] = 0; g.axis_v[1] = 0; g.axis_v[2] = 1;
	g.gsm = gsm;
	Cloth cloth = MakeGrid(g);
	cloth.Pin(0);
	cloth.Pin(std::uint32_t(quads));
	return cloth;
}

Cloth MakeHangingCurtain(const Vec3& corner, Real size, int quads, Real gsm) {
	GridDesc g;
	g.nx = g.ny = quads;
	g.size_u = g.size_v = size;
	g.origin[0] = corner.x; g.origin[1] = corner.y; g.origin[2] = corner.z;
	g.axis_u[0] = 1; g.axis_u[1] = 0; g.axis_u[2] = 0;
	g.axis_v[0] = 0; g.axis_v[1] = -1; g.axis_v[2] = 0;
	g.gsm = gsm;
	Cloth cloth = MakeGrid(g);
	cloth.Pin(0);
	cloth.Pin(std::uint32_t(quads));
	return cloth;
}

Cloth MakeFlag(const Vec3& top, Real width, Real height, int nu, int nv, Real gsm) {
	GridDesc g;
	g.nx = nu;
	g.ny = nv;
	g.size_u = width;
	g.size_v = height;
	g.origin[0] = top.x; g.origin[1] = top.y; g.origin[2] = top.z;
	g.axis_u[0] = 1; g.axis_u[1] = 0; g.axis_u[2] = 0;
	g.axis_v[0] = 0; g.axis_v[1] = -1; g.axis_v[2] = 0;
	g.gsm = gsm;
	Cloth cloth = MakeGrid(g);
	for (int j = 0; j <= nv; j++)
		cloth.Pin(std::uint32_t(j * (nu + 1)));
	return cloth;
}

Cloth MakeEsicPatch(const Vec3& top, int quads, Real gsm, Real strain, Real gap) {
	const int n = quads + 1;
	GridDesc g;
	g.nx = g.ny = quads;
	g.size_u = g.size_v = 1;
	g.origin[0] = top.x - Real(0.5); g.origin[1] = top.y; g.origin[2] = top.z;
	g.axis_u[0] = 1; g.axis_u[1] = 0; g.axis_u[2] = 0;
	g.axis_v[0] = 0; g.axis_v[1] = -1; g.axis_v[2] = 0;
	g.gsm = gsm;
	Cloth cloth = MakeGrid(g);		// the rest lengths of the flat 1 m square
	// the top row bowed out of the plane, x = t gap, z = A sin(pi t), with A
	// such that its length is 1 + strain: every edge starts at l (1 + strain)
	const Real pi = Real(3.14159265358979), arc = 1 + strain;
	auto length = [&](Real a) {
		Real s = 0, px = 0, pz = 0;
		for (int k = 1; k <= 400; k++) {
			const Real t = Real(k) / 400, x = t * gap, z = a * std::sin(pi * t);
			s += std::sqrt((x - px) * (x - px) + (z - pz) * (z - pz));
			px = x; pz = z;
		}
		return s;
	};
	Real lo = 0, hi = 1;
	for (int it = 0; it < 50; it++) {
		const Real mid = (lo + hi) / 2;
		(length(mid) < arc ? lo : hi) = mid;
	}
	const int samples = 2000;
	std::vector<Real> px(samples + 1), pz(samples + 1), cum(samples + 1, 0);
	for (int k = 0; k <= samples; k++) {
		const Real t = Real(k) / samples;
		px[std::size_t(k)] = t * gap;
		pz[std::size_t(k)] = lo * std::sin(pi * t);
		if (k)
			cum[std::size_t(k)] = cum[std::size_t(k - 1)] + std::sqrt((px[std::size_t(k)] - px[std::size_t(k - 1)]) * (px[std::size_t(k)] - px[std::size_t(k - 1)]) +
			                                                         (pz[std::size_t(k)] - pz[std::size_t(k - 1)]) * (pz[std::size_t(k)] - pz[std::size_t(k - 1)]));
	}
	ParticleData& p = cloth.particles;
	for (int i = 0; i < n; i++) {
		const Real target = Real(i) / Real(quads) * cum[samples];
		const std::size_t k = std::size_t(std::lower_bound(cum.begin(), cum.end(), target) - cum.begin());
		const std::size_t s = std::min(k, std::size_t(samples));
		for (int j = 0; j < n; j++) {
			const std::size_t q = std::size_t(j * n + i);
			p.set_position(q, top.x - gap / 2 + px[s], top.y - Real(j) / Real(quads) * arc, top.z + pz[s]);
		}
	}
	cloth.Pin(0);
	cloth.Pin(std::uint32_t(quads));
	return cloth;
}

Real EdgeStretch(const Cloth& cloth, std::size_t e) {
	const ParticleData& p = cloth.particles;
	const std::uint32_t a = cloth.edges[2 * e], b = cloth.edges[2 * e + 1];
	const Real len = Length(Vec3(p.x[a] - p.x[b], p.y[a] - p.y[b], p.z[a] - p.z[b]));
	return std::max(Real(0), len / cloth.edge_rest[e] - 1);
}

Real MaxStructuralStretch(const Cloth& cloth) {
	Real m = 0;
	for (std::size_t e = 0; e < cloth.num_edges(); e++) {
		if (cloth.edge_kind[e] != EdgeKind::Structural) continue;
		if (cloth.IsPinned(cloth.edges[2 * e]) && cloth.IsPinned(cloth.edges[2 * e + 1])) continue;
		m = std::max(m, EdgeStretch(cloth, e));
	}
	return m;
}

SheetStrain MeanSheetStrain(const Cloth& rest, const Cloth& now) {
	SheetStrain m = { 0, 0, 0 };
	const ParticleData& q = rest.particles;
	const ParticleData& p = now.particles;
	const std::size_t n = rest.num_triangles();
	for (std::size_t t = 0; t < n; t++) {
		const std::uint32_t a = rest.triangles[3 * t], b = rest.triangles[3 * t + 1], c = rest.triangles[3 * t + 2];
		// Q, the rest edges in x and y, and its inverse; F = P Q^-1 = [f_x f_y]
		const Real q1x = q.x[b] - q.x[a], q1y = q.y[b] - q.y[a], q2x = q.x[c] - q.x[a], q2y = q.y[c] - q.y[a];
		const Real det = q1x * q2y - q2x * q1y;
		if (!(std::fabs(det) > Real(1e-12))) continue;
		const Vec3 e1(p.x[b] - p.x[a], p.y[b] - p.y[a], p.z[b] - p.z[a]), e2(p.x[c] - p.x[a], p.y[c] - p.y[a], p.z[c] - p.z[a]);
		const Vec3 fx = e1 * (q2y / det) + e2 * (-q1y / det), fy = e1 * (-q2x / det) + e2 * (q1x / det);
		const Real lx = Length(fx), ly = Length(fy);
		m.stretch_x += lx;
		m.stretch_y += ly;
		if (lx > 0 && ly > 0) m.shear += std::fabs(Dot(fx, fy)) / (lx * ly);
	}
	if (n) { m.stretch_x /= Real(n); m.stretch_y /= Real(n); m.shear /= Real(n); }
	return m;
}

void ParticleStretch(const Cloth& cloth, std::vector<float>& out) {
	out.assign(cloth.num_particles(), 0.0f);
	for (std::size_t e = 0; e < cloth.num_edges(); e++) {
		if (cloth.edge_kind[e] != EdgeKind::Structural) continue;
		const float s = float(EdgeStretch(cloth, e));
		float& a = out[cloth.edges[2 * e]];
		float& b = out[cloth.edges[2 * e + 1]];
		a = std::max(a, s);
		b = std::max(b, s);
	}
}

std::string PaperScene::Status() const {
	std::string s = "largest stretch ";
	char buf[96];
	for (std::size_t k = 0; k < pieces.size(); k++) {
		std::snprintf(buf, sizeof(buf), "%s%s: %.1f %%", k ? ", " : "", labels[k].c_str(), double(MaxStructuralStretch(pieces[k])) * 100.0);
		s += buf;
	}
	return s;
}

void PaperScene::Grab(int piece, int index, const Vec3& target) {
	if (piece != grab_piece_ || index != grab_index_) {
		Release();
		if (piece < 0 || std::size_t(piece) >= pieces.size() || index < 0 || std::size_t(index) >= pieces[std::size_t(piece)].num_particles()) return;
		ParticleData& p = pieces[std::size_t(piece)].particles;
		grab_piece_ = piece;
		grab_index_ = index;
		grab_inv_mass_ = p.inv_mass[std::size_t(index)];
		// heavy, not pinned: where the cloth cannot reach the target, the
		// constraints hold it back rather than stretch
		p.inv_mass[std::size_t(index)] /= grab_mass_scale;
	}
	grab_target_ = target;
}

void PaperScene::Release() {
	if (grab_piece_ >= 0) pieces[std::size_t(grab_piece_)].particles.inv_mass[std::size_t(grab_index_)] = grab_inv_mass_;
	grab_piece_ = grab_index_ = -1;
}

void PaperScene::MoveGrabbed(std::size_t k, Real h) {
	if (grab_piece_ != int(k)) return;
	ParticleData& p = pieces[k].particles;
	const std::size_t i = std::size_t(grab_index_);
	const Vec3 x(p.x[i], p.y[i], p.z[i]), d = grab_target_ - x;
	const Real len = Length(d), most = max_grab_speed * h;
	const Vec3 step = len > most ? d * (most / len) : d;
	if (p.inv_mass[i] > 0)
		p.set_velocity(i, step.x / h, step.y / h, step.z / h);
	else		// a pinned particle: moved there
		p.set_position(i, x.x + step.x, x.y + step.y, x.z + step.z);
}

namespace {

// ---------------------------------------------------------------- ESIC figure 1
// After the OpenCloth fast projection page (fastProjection.js): 17 x 17
// particles, 0.25 kg, shear and bending springs of 800 and 150 1/s^2 per unit
// mass, explicit, two steps of 1/120 s a frame; every edge held at l (1 + e)
class EsicPatches : public PaperScene {
public:
	EsicPatches() {
		const Real strain[3] = { Real(0.1), Real(0.01), Real(0.001) };
		const char* names[3] = { "10 %", "1 %", "0.1 %" };
		const int quads = 16;
		const Real m = Real(0.25) / Real((quads + 1) * (quads + 1));		// the page's particle mass
		SpringStiffness k;
		k.ks_shear = 800 * m;
		k.ks_bend = 150 * m;
		k.kd_shear = k.kd_bend = -4 * m;
		for (int c = 0; c < 3; c++) {
			pieces.push_back(MakeEsicPatch(Vec3(Real(1.35) * Real(c - 1), Real(2.2), 0), quads, 250, strain[c], 1));
			labels.push_back(names[c]);
			std::vector<float> uv;
			for (int j = 0; j <= quads; j++)
				for (int i = 0; i <= quads; i++) uv.insert(uv.end(), { float(i) / float(quads), float(j) / float(quads) });
			uvs.push_back(uv);
			FastProjectionSolver& s = solvers_[c];
			s.AddCloth(pieces.back(), k);
			s.implicit = false;
			s.damping = -Real(0.15);
			s.strain_limit = strain[c];
			s.max_iterations = 30;		// the near-taut top rows (case Q3) converge slowly: 8 left the 1 % patch jittering
		}
		look_at = Vec3(0, Real(1.5), 0);
		distance = 4.5f;
		color_scale = Real(0.1);
	}
	void Step(Real dt) override {
		const Real h = dt / 2;
		for (int c = 0; c < 3; c++)
			for (int s = 0; s < 2; s++) {
				MoveGrabbed(std::size_t(c), h);
				solvers_[c].Step(pieces[std::size_t(c)].particles, h);
			}
		time += dt;
	}

private:
	FastProjectionSolver solvers_[3];
};

// ---------------------------------------------------------------- Provot
// Provot's deformation constraints: after each substep of the integrator, a
// spring of the limited set longer than (1 + tau_c) of its rest length has
// its ends moved back together, its velocities changed to match (LimitStrain;
// Verlet: LimitStrainPositions), one pass over the springs. 20 substeps a
// frame, air drag 0.5 per kg.
// Soft springs (4 N/m), so that the elastic model shows the super-elastic
// effect: Provot's figure 2's corner springs stretched by more than 100 %
SpringStiffness ProvotStiffness() {
	SpringStiffness k;
	k.ks_struct = k.ks_shear = Real(4.0);
	k.ks_bend = Real(2.0);
	k.kd_struct = k.kd_shear = k.kd_bend = -Real(0.05);
	return k;
}

// the springs of the structural edges, and of the structural and shear edges
std::vector<Spring> EdgeSprings(const Cloth& cloth, const std::vector<Spring>& springs, bool shear) {
	std::vector<Spring> out;
	for (std::size_t e = 0; e < cloth.num_edges(); e++)
		if (shear || cloth.edge_kind[e] == EdgeKind::Structural)
			out.push_back(springs[e]);
	return out;
}

class ProvotScene : public PaperScene {
protected:
	struct Piece {
		std::vector<Spring> springs, limited;
		Real max_stretch = 0;		// 0: elastic
		Vec3Array f, v, x_last, wind;
	};
	PaperIntegrator integrator_;
	std::vector<Piece> data_;
	ForceParams params_;
	int substeps_ = 20;

	ProvotScene(PaperIntegrator integrator) : integrator_(integrator) { params_.damping = -Real(0.5); }

	void Add(Cloth cloth, const char* label, Real max_stretch, bool shear) {
		Piece d;
		d.springs = MakeSprings(cloth, ProvotStiffness());
		d.limited = EdgeSprings(cloth, d.springs, shear);
		d.max_stretch = max_stretch;
		d.x_last.resize(cloth.particles.size());
		for (std::size_t i = 0; i < cloth.particles.size(); i++)
			d.x_last.set(i, cloth.particles.x[i], cloth.particles.y[i], cloth.particles.z[i]);
		pieces.push_back(std::move(cloth));
		labels.push_back(label);
		data_.push_back(std::move(d));
	}

	// one substep of h of piece k, with 'air' blowing if it is not null
	void Substep(std::size_t k, Real h, const Wind* wind, const Vec3& air) {
		Piece& d = data_[k];
		Cloth& cloth = pieces[k];
		ParticleData& p = cloth.particles;
		const bool verlet = integrator_ == PaperIntegrator::kVerlet;
		MoveGrabbed(k, h);
		if (verlet && GrabbedPiece() == int(k)) {		// Verlet's velocity is in x - x_last
			const std::size_t i = std::size_t(GrabbedIndex());
			d.x_last.set(i, p.x[i] - h * p.vx[i], p.y[i] - h * p.vy[i], p.z[i] - h * p.vz[i]);
		}
		if (verlet)
			VerletVelocities(p, d.x_last, h, d.v);
		ForceParams params = params_;
		if (wind) {
			ComputeWindForces(cloth.triangles, p, verlet ? &d.v : nullptr, air, *wind, d.wind);
			params.external = &d.wind;
		}
		if (verlet)
			ComputeForces(p, d.v, d.springs, params, MouseDrag(), d.f);
		else
			ComputeForces(p, d.springs, params, MouseDrag(), d.f);
		switch (integrator_) {
		case PaperIntegrator::kExplicitEuler: IntegrateExplicitEuler(p, d.f, h); break;
		case PaperIntegrator::kSemiImplicitEuler: IntegrateSemiImplicitEuler(p, d.f, h); break;
		case PaperIntegrator::kVerlet: IntegrateVerlet(p, d.x_last, d.f, h); break;
		}
		if (d.max_stretch > 0) {
			if (verlet)
				LimitStrainPositions(p, d.limited, 1 + d.max_stretch);
			else
				LimitStrain(p, d.limited, h, 1 + d.max_stretch);
		}
	}
};

class ProvotSheets : public ProvotScene {
public:
	explicit ProvotSheets(PaperIntegrator integrator) : ProvotScene(integrator) {
		// 17 x 17 particles, as the paper's sheet
		const char* names[3] = { "elastic", "10 % structural", "10 % structural and shear" };
		for (int k = 0; k < 3; k++)
			Add(MakeHangingSheet(Vec3(Real(-2.25) + Real(1.75) * Real(k), Real(2.6), 0), 1, 16, 200), names[k], k ? Real(0.1) : 0, k == 2);
		look_at = Vec3(0, Real(1.8), 0);
		distance = 5.5f;
		color_scale = Real(1.0);
	}
	void Step(Real dt) override {
		const Real h = dt / substeps_;
		for (std::size_t k = 0; k < pieces.size(); k++)
			for (int s = 0; s < substeps_; s++)
				Substep(k, h, nullptr, Vec3(0, 0, 0));
		time += dt;
	}
};

class ProvotFlags : public ProvotScene {
public:
	explicit ProvotFlags(PaperIntegrator integrator) : ProvotScene(integrator) {
		const char* names[2] = { "elastic", "5 % structural and shear" };
		for (int k = 0; k < 2; k++)
			Add(MakeFlag(Vec3(Real(-2.0) + Real(2.5) * Real(k), Real(3.0), 0), Real(1.5), Real(1.0), 24, 16, 200), names[k],
			    k ? Real(0.05) : 0, true);
		for (int k = 0; k < 2; k++) {		// the poles, from a little above the flags to the ground
			const Real x = Real(-2.0) + Real(2.5) * Real(k);
			lines.insert(lines.end(), { Vec3(x, Real(3.1), 0), Vec3(x, 0, 0) });
		}
		const Real a = Real(20.0) * Real(3.14159265) / 180;
		wind_.velocity = Vec3(Real(10.0) * std::cos(a), 0, Real(10.0) * std::sin(a));		// 10 m/s, 20 degrees off the flags' plane
		wind_.gust_strength = Real(1.5);
		look_at = Vec3(0, Real(2.4), 0);
		distance = 6.0f;
		yaw = -20.0f;		// facing the flags as the wind holds them
		color_scale = Real(0.5);
	}
	void Step(Real dt) override {
		const Vec3 air = gusts_.Advance(wind_, dt);		// the gusts move on once a step
		const Real h = dt / substeps_;
		for (std::size_t k = 0; k < pieces.size(); k++)
			for (int s = 0; s < substeps_; s++)
				Substep(k, h, &wind_, air);
		time += dt;
	}

private:
	Wind wind_;
	Gusts gusts_;
};

// ---------------------------------------------------------------- XPBD figure 6
// One step a frame, 21 x 21 particles (or 32 or 64), 1 m, hanging by its top
// corners. PBD takes the same springs as distance constraints, each closing a
// fixed fraction of its error per iteration whatever the count (0.05 at 21,
// 0.12 at 32, 0.5 at 64, so that its rows sag alike at each: 1.6, 1.3, 1.2
// and 1.1 m; so its cloth stiffens as the iterations grow); XPBD takes them
// with their compliance 1 / ks. At 64 x 64, 20 and 40 of XPBD's iterations
// no longer converge (it hangs 1.22 m at 20, 1.09 m at 160), and a frame
// takes ten times as long: 21 is the default, the finer ones the figure's
// finer folds.
// Soft springs (30 N/m), so that XPBD's cloth sags visibly and 20 of its
// iterations converge.
// "Hanging cloth with 20, 40, 80, and 160 iterations respectively (left to
// right). Top row: PBD, Bottom row: XPBD." Drawn as the figure: each cloth in
// its own panel, hanging by its top corners from the ends of a rod, teal and
// smooth, on a checkered floor under a spotlight.
const Real kHold = Real(1.9);		// the rods' height
const Real kSpacing = Real(4.0);	// between the cloths, out of each other's panels

class XpbdIterations : public PaperScene {
public:
	explicit XpbdIterations(int asked) {
		// 21 x 21 particles by default; 32 and 64 for finer folds. PBD's fixed
		// stiffness per iteration for each, so that its rows sag alike at
		// every resolution (finer, PBD's cloth is softer at the same iterations)
		const int choices[3] = { 21, 32, 64 };
		const Real stiffness[3] = { Real(0.05), Real(0.12), Real(0.5) };
		int pick = 0;
		for (int k = 0; k < 3; k++)
			if (choices[k] == asked) pick = k;
		resolutions.assign(choices, choices + 3);
		resolution = choices[pick];
		const Real pbd_stiffness = stiffness[pick];
		// soft springs, so that 20 XPBD iterations a step converge
		SpringStiffness k;
		k.ks_struct = k.ks_shear = Real(30.0);
		k.ks_bend = Real(3.0);		// soft in bending, so that it folds as the figure's
		k.kd_struct = k.kd_shear = k.kd_bend = -Real(0.015);
		const int iterations[4] = { 20, 40, 80, 160 };
		for (int row = 0; row < 2; row++)
			for (int c = 0; c < 4; c++) {
				const Real x = (Real(4 * row + c) - Real(3.5)) * kSpacing - Real(0.5);
				Cloth cloth = MakeHangingCurtain(Vec3(x, kHold, 0), 1, resolution - 1, 200);
				const std::vector<Spring> springs = MakeSprings(cloth, k);		// from the flat rest shape
				ParticleData& p = cloth.particles;
				for (std::size_t i = 0; i < p.size(); i++)		// 2 mm out of the plane, the same in every panel, for the folds to start from
					if (!cloth.IsPinned(std::uint32_t(i))) p.z[i] += Real(0.002) * std::sin(Real(12.9898) * Real(i)) * std::cos(Real(4.1414) * Real(i));
				char name[32];
				std::snprintf(name, sizeof(name), "%s %d", row ? "XPBD" : "PBD", iterations[c]);
				if (row) {
					xpbd_[c].iterations = iterations[c];
					xpbd_[c].Init(springs);
				} else {
					// classic PBD: the same constraints, each closing a fixed
					// fraction of its error per iteration, whatever the count
					pbd_[c].iterations = iterations[c];
					pbd_[c].InitSprings(cloth, springs, kStep);
					for (DistanceConstraint& d : pbd_[c].distance) d.k_prime = pbd_stiffness;
				}
				pieces.push_back(std::move(cloth));
				labels.push_back(name);
				const Real r = Real(0.02);		// the rod, a little wider than the cloth, the corners on its underside
				rods.push_back({ Vec3(x - Real(0.1), kHold + r, 0), Vec3(x + Real(1.1), kHold + r, 0), r });
			}
		cloth_color[0] = 0.24f; cloth_color[1] = 0.70f; cloth_color[2] = 0.55f;		// the figure's teal
		warp_and_weft = false;
		panel_columns = 4;
		panel_aspect = 1.1f;
		panel_target = Vec3(0, -Real(0.62), 0);
		distance = 2.4f;
		yaw = 0.0f;
		pitch = 12.0f;
		color_scale = Real(0.2);
	}
	void Step(Real dt) override {
		const Ground ground;
		for (int c = 0; c < 4; c++) {
			ParticleData& p = pieces[std::size_t(c)].particles;
			MoveGrabbed(std::size_t(c), dt);
			pbd_[c].Predict(p, dt);
			pbd_[c].Project(p, PbdMouse(), ground);
			pbd_[c].Finish(p, dt);
			ParticleData& q = pieces[std::size_t(4 + c)].particles;
			MoveGrabbed(std::size_t(4 + c), dt);
			xpbd_[c].Predict(q, dt);
			xpbd_[c].Project(q, MouseDrag(), ground, dt);
			xpbd_[c].Finish(q, dt);
		}
		time += dt;
	}
	// how far each cloth hangs below its held corners: PBD's depends on the
	// iterations, XPBD's does not
	std::string Status() const override {
		std::string s;
		char buf[64];
		for (std::size_t k = 0; k < pieces.size(); k++) {
			const ParticleData& p = pieces[k].particles;
			Real low = p.y[0];
			for (std::size_t i = 0; i < p.size(); i++) low = std::min(low, p.y[i]);
			std::snprintf(buf, sizeof(buf), "%s%s: %.2f m", k ? ", " : "", labels[k].c_str(), double(kHold - low));
			s += buf;
		}
		return s;
	}

private:
	static constexpr Real kStep = Real(1.0) / Real(60.0);		// one step a frame, as in the paper
	PbdSolver pbd_[4];
	XpbdSolver xpbd_[4];
};

// ---------------------------------------------------------------- Baraff and Witkin
// "Figure 1: Cloth draping on cylinder" (a round table) and "Figure 2: Sheet
// with two fixed particles": 2,602 cloth vertices, steps of 16.5 to 33 ms.
// Here 51 x 51 particles and one implicit Euler step (ImplicitEuler, backward
// Euler by conjugate gradients, as theirs) of 1/60 s a frame, on springs
// (theirs: continuum stretch, shear and bend forces on the triangles); the
// solids as contacts after each step, with friction.

// how far x is outside the rounded cylinder (negative inside), and the
// outward normal there
Real SolidDistance(const PaperScene::Solid& c, const Vec3& x, Vec3& n) {
	const Real half = c.height / 2;
	const Vec3 centre = c.base + Vec3(0, half, 0);
	const Vec3 d = x - centre;
	const Real radial = std::sqrt(d.x * d.x + d.z * d.z);
	const Vec3 out = radial > Real(1e-9) ? Vec3(d.x / radial, 0, d.z / radial) : Vec3(1, 0, 0);
	const Vec3 up(0, d.y >= 0 ? Real(1) : Real(-1), 0);
	const Real qx = radial - (c.radius - c.rounding), qy = std::fabs(d.y) - (half - c.rounding);
	if (qx > 0 && qy > 0) {		// at the rounded edge
		const Real len = std::sqrt(qx * qx + qy * qy);
		n = out * (qx / len) + up * (qy / len);
		return len - c.rounding;
	}
	n = qx > qy ? out : up;
	return std::max(qx, qy) - c.rounding;
}

class BaraffScene : public PaperScene {
public:
	explicit BaraffScene(bool cylinder) {
		const int quads = 50;		// 51 x 51 particles
		Cloth cloth;
		if (cylinder) {
			// the sheet level, held by its two far corners 1.3 m up; it swings
			// down onto a cylinder (0.42 m in radius, 0.3 m tall, its edge
			// rounded) standing on the floor right of the middle, and drapes over it
			cloth = MakeHangingSheet(Vec3(-Real(0.7), Real(1.3), -Real(0.55)), Real(1.4), quads, 150);
			solids.push_back({ Vec3(Real(0.5), 0, Real(-0.15)), Real(0.42), Real(0.3), Real(0.04), { 0.80f, 0.80f, 0.82f } });
			fabric = "speckle";
			look_at = Vec3(Real(0.05), Real(0.6), Real(0.1));
			distance = 3.2f;
			yaw = -28.0f;
			pitch = 12.0f;
		} else {
			// a 1.4 m square a little above a round table (0.4 m in radius,
			// its top at 0.5 m): its corners reach the floor
			GridDesc g;
			g.nx = g.ny = quads;
			g.size_u = g.size_v = Real(1.4);
			g.origin[0] = -Real(0.7); g.origin[1] = Real(1.0); g.origin[2] = -Real(0.7);
			g.gsm = 150;
			cloth = MakeGrid(g);
			solids.push_back({ Vec3(0, 0, 0), Real(0.4), Real(0.5), Real(0.06), { 0.45f, 0.18f, 0.12f } });
			fabric = "tiles";
			look_at = Vec3(0, Real(0.62), 0);
			distance = 2.5f;
			yaw = 38.0f;
			pitch = 32.0f;
		}
		std::vector<float> uv;
		for (int j = 0; j <= quads; j++)
			for (int i = 0; i <= quads; i++) uv.insert(uv.end(), { float(i) / float(quads), float(j) / float(quads) });
		uvs.push_back(uv);
		SpringStiffness k;
		k.ks_struct = k.ks_shear = Real(500.0);
		k.ks_bend = Real(20.0);		// soft in bending, so that it folds over the edge
		k.kd_struct = k.kd_shear = k.kd_bend = -Real(0.5);
		springs_ = MakeSprings(cloth, k);
		f_.resize(cloth.particles.size());
		// 60 conjugate gradient iterations at most: the solve then stops short
		// at the contacts, which are outside it; with 200 the cloth on the
		// table's edge stretched more (15 % against 11 %) and the corners sagged
		solver_.max_iterations = 60;
		pieces.push_back(std::move(cloth));
		labels.push_back(cylinder ? "sheet" : "table cloth");
		backdrop = true;
		warp_and_weft = false;
		color_scale = Real(0.1);
	}
	void Step(Real dt) override {
		Cloth& cloth = pieces[0];
		ParticleData& p = cloth.particles;
		MoveGrabbed(0, dt);
		ForceParams params;
		params.damping = -Real(0.2);		// a little air drag
		ComputeForces(p, springs_, params, MouseDrag(), f_);
		solver_.Step(p, springs_, f_, MouseDrag(), dt);
		// the contacts are outside the solve: three rounds of the strain limit
		// (10 %) and the push out of the solids, which pulled the particles at
		// the table's edge apart when done once
		for (int round = 0; round < 3; round++) {
			LimitStrain(p, springs_, dt, Real(1.1));
			Collide(p);
		}
		time += dt;
	}

private:
	// pushes the particles out of the solids and the floor to 15 mm (the
	// triangles between particles 3 cm apart or less then clear the table's edge),
	// removes their velocity into them and slows their sliding
	void Collide(ParticleData& p) const {
		const Real margin = Real(0.015), friction = Real(0.85);		// cloth on wood: it hardly slides
		for (std::size_t i = 0; i < p.size(); i++) {
			if (!(p.inv_mass[i] > 0)) continue;
			Vec3 x(p.x[i], p.y[i], p.z[i]), v(p.vx[i], p.vy[i], p.vz[i]);
			for (const Solid& c : solids) {
				Vec3 n;
				const Real d = SolidDistance(c, x, n);
				if (d >= margin) continue;
				x = x + n * (margin - d);
				const Real vn = Dot(v, n);
				v = (v - n * vn) * (1 - friction) + n * std::max(vn, Real(0));
			}
			if (x.y < margin) {
				x.y = margin;
				v = Vec3(v.x * (1 - friction), std::max(v.y, Real(0)), v.z * (1 - friction));
			}
			p.set_position(i, x.x, x.y, x.z);
			p.set_velocity(i, v.x, v.y, v.z);
		}
	}

	std::vector<Spring> springs_;
	Vec3Array f_;
	ImplicitEuler solver_;
};

// Desbrun, Schroeder and Barr's figure 7: four 1 m square cloths of 11 x 11
// particles (200 g/m^2), each upright as a diamond held by its top corner,
// a few millimetres out of its plane (differently in each, for the folds to
// start from), from soft to stiff springs; one IMEX step of 1/60 s a frame,
// then the springs held to 10 %, as the paper's inverse dynamics
const Real kImexStep = Real(1) / 60, kImexHold = Real(1.8), kImexSpacing = Real(3);
class ImexPostures : public PaperScene {
public:
	ImexPostures() {
		// the three softer fold as they hang; the stiffest stays a flat diamond
		const Real kStiffness[4] = { 10, 30, 100, 1000 };
		const Real s = Real(0.70710678);
		for (int k = 0; k < 4; k++) {
			const Real x = (Real(k) - Real(1.5)) * kImexSpacing;
			GridDesc g;
			g.nx = g.ny = 10;
			g.size_u = g.size_v = 1;
			g.origin[0] = x; g.origin[1] = kImexHold; g.origin[2] = 0;
			g.axis_u[0] = s; g.axis_u[1] = -s; g.axis_u[2] = 0;		// down to the right
			g.axis_v[0] = -s; g.axis_v[1] = -s; g.axis_v[2] = 0;	// down to the left
			g.gsm = 200;
			Cloth cloth = MakeGrid(g);
			cloth.Pin(0);
			SpringStiffness st;
			st.ks_struct = st.ks_shear = kStiffness[k];
			st.ks_bend = kStiffness[k] / 10;
			st.kd_struct = st.kd_shear = st.kd_bend = -Real(0.02);
			springs_[k] = MakeSprings(cloth, st);
			ParticleData& p = cloth.particles;
			for (std::size_t i = 1; i < p.size(); i++)
				p.z[i] += Real(0.004) * std::sin(Real(12.9898) * Real(i) + Real(k)) * std::cos(Real(4.1414) * Real(i) + Real(2 * k));
			f_[k].resize(p.size());
			// the corrector about the held corner (Imex::rotation_about_held):
			// about the centre of mass the stiff cloths gained energy and blew up
			imex_[k].Init(p, springs_[k], kImexStep);
			char name[32];
			std::snprintf(name, sizeof(name), "ks %d", int(kStiffness[k]));
			pieces.push_back(std::move(cloth));
			labels.push_back(name);
		}
		warp_and_weft = false;
		panel_wireframe = true;
		panel_columns = 2;
		panel_aspect = 0.8f;
		panel_target = Vec3(0, -Real(0.72), 0);
		distance = 2.3f;
		yaw = 0.0f;
		pitch = 0.0f;
		color_scale = Real(0.1);
	}
	void Step(Real dt) override {
		ForceParams params;
		params.damping = -Real(0.1);		// a little air drag
		for (int k = 0; k < 4; k++) {
			ParticleData& p = pieces[std::size_t(k)].particles;
			MoveGrabbed(std::size_t(k), dt);
			ComputeForces(p, springs_[k], params, MouseDrag(), f_[k]);
			imex_[k].Step(p, f_[k], dt);
			for (int round = 0; round < 4; round++) LimitStrain(p, springs_[k], dt, Real(1.1));		// 4 rounds: one left the softest at 35 %
		}
		time += dt;
	}

private:
	std::vector<Spring> springs_[4];
	Vec3Array f_[4];
	Imex imex_[4];
};

// SBD's figure 3: three 1 m cloths on the same irregular Delaunay mesh
// (about 25 points a side, 200 g/m^2), upright, one above the other; each
// held by its two top corners while its bottom left corner is moved over the
// first second out to the left to a handle (the figure's red line), then
// held there; x-stretch (along the warp, x), y-stretch and shear stiffness
const Real kSbdTop = Real(4.2), kSbdRow = Real(1.25), kSbdLow = Real(0.05);
const int kSbdSubsteps = 8;
// the handle, from the corner's rest place: out to the left and up, 0.68 m
// from the top left corner and 1.44 m from the top right (1.41 at rest), so
// that the stiff cloth can reach it with little stretch
const Vec3 kSbdPull(-Real(0.3), Real(0.4), Real(0.1));
class SbdStrains : public PaperScene {
public:
	SbdStrains() {
		const Real k[3][3] = { { 1, 1, 1 }, { 1, 1, kSbdLow }, { kSbdLow, 1, 1 } };
		const char* names[3] = { "high, high, high", "high, high, low", "low, high, high" };
		for (int row = 0; row < 3; row++) {
			DelaunaySheetDesc d;
			d.origin[0] = -Real(0.5); d.origin[1] = kSbdTop - kSbdRow * Real(row); d.origin[2] = 0;
			d.axis_u[0] = 1; d.axis_u[1] = 0; d.axis_u[2] = 0;
			d.axis_v[0] = 0; d.axis_v[1] = -1; d.axis_v[2] = 0;
			Cloth cloth = MakeDelaunaySheet(d);
			cloth.Pin(0);		// the top left corner
			cloth.Pin(1);		// the top right corner
			// the handle holds the bottom left corner's particles within 7 cm:
			// on one particle the cloth's pull went through a single triangle,
			// whose edges stretched 150 %
			const ParticleData& q = cloth.particles;
			for (std::uint32_t i = 0; i < q.size(); i++) {
				const Vec3 d(q.x[i] - q.x[3], q.y[i] - q.y[3], q.z[i] - q.z[3]);
				if (Length(d) < Real(0.07)) {
					cloth.Pin(i);
					handle_[row].push_back(i);
					rest_[row].push_back(Vec3(q.x[i], q.y[i], q.z[i]));
				}
			}
			SbdStiffness st;
			st.stretch_u = k[row][0];
			st.stretch_v = k[row][1];
			st.shear_uv = k[row][2];
			st.bend = Real(0.1);
			solvers_[row].iterations = 5;
			solvers_[row].Init(cloth, st, Vec3(1, 0, 0));
			const Vec3 corner(cloth.particles.x[3], cloth.particles.y[3], cloth.particles.z[3]);
			rest_cloth_[row] = cloth;
			start_[row] = corner;
			pieces.push_back(std::move(cloth));
			labels.push_back(names[row]);
			lines.push_back(corner);
			lines.push_back(corner);
		}
		cloth_color[0] = 0.92f; cloth_color[1] = 0.04f; cloth_color[2] = 0.02f;		// the figure's red
		line_color[0] = 0.9f; line_color[1] = 0.25f; line_color[2] = 0.25f;
		warp_and_weft = true;		// every edge of the mesh, as the figure draws them
		backdrop = true;
		backdrop_color[0] = backdrop_color[1] = backdrop_color[2] = 1.0f;
		look_at = Vec3(-Real(0.2), kSbdTop - kSbdRow - Real(0.4), 0);
		distance = 4.6f;
		yaw = -8.0f;
		pitch = 4.0f;
		color_scale = Real(0.3);
	}
	void Step(Real dt) override {
		const Ground ground(-Real(10));
		const Real h = dt / kSbdSubsteps;
		for (int s = 0; s < kSbdSubsteps; s++) {
			const Real t = std::min(time + h * Real(s + 1), Real(1));		// the handle moves for a second
			const Real ease = t * t * (3 - 2 * t);
			for (int row = 0; row < 3; row++) {
				ParticleData& p = pieces[std::size_t(row)].particles;
				const Vec3 at = start_[row] + kSbdPull * ease;
				for (std::size_t j = 0; j < handle_[row].size(); j++) {
					const Vec3 x = rest_[row][j] + kSbdPull * ease;
					p.set_position(handle_[row][j], x.x, x.y, x.z);
				}
				// the handle's line: from the corner on outwards, down to the
				// left, as the figure's
				lines[std::size_t(2 * row)] = at;
				lines[std::size_t(2 * row + 1)] = at + Vec3(-Real(0.17), -Real(0.06), 0);
				MoveGrabbed(std::size_t(row), h);
				solvers_[row].Predict(p, h);
				solvers_[row].Project(p, PbdMouse(), ground);
				solvers_[row].Finish(p, h);
			}
		}
		time += dt;
	}

	// each cloth's mean x-stretch and shear (MeanSheetStrain), the figure's modes
	std::string Status() const override {
		std::string out;
		char buf[96];
		for (std::size_t k = 0; k < pieces.size(); k++) {
			const SheetStrain m = MeanSheetStrain(rest_cloth_[k], pieces[k]);
			std::snprintf(buf, sizeof(buf), "%s%s: x %.1f %%, shear %.2f", k ? "; " : "", labels[k].c_str(),
			              double(100 * (m.stretch_x - 1)), double(m.shear));
			out += buf;
		}
		return out;
	}

private:
	Cloth rest_cloth_[3];
	SbdSolver solvers_[3];
	Vec3 start_[3];
	std::vector<std::uint32_t> handle_[3];		// the handle's particles
	std::vector<Vec3> rest_[3];					// and where they started
};

// how far a piece hangs below the middle height of its held particles
Real Sag(const Cloth& cloth) {
	const ParticleData& p = cloth.particles;
	Real held = 0, low = p.y[0];
	for (std::uint32_t i : cloth.pinned) held += p.y[i];
	if (!cloth.pinned.empty()) held /= Real(cloth.pinned.size());
	for (std::size_t i = 0; i < p.size(); i++) low = std::min(low, p.y[i]);
	return held - low;
}

// PD's figure 4: eight 1 m cloths of 41 x 41 particles (200 g/m^2), upright,
// held by their two top corners; their triangles' edges (one diagonal a
// square, as the paper's 19,360 edges on 81 x 81) are PBD's distance
// constraints (each closing its whole error every iteration, so stiffer
// with more) above and PD's springs (1,000 N/m) below; 4, 20, 40 and 80
// iterations a step, one step of 1/60 s a frame; the corners held 0.85 m apart
const Real kPdHold = Real(2.6), kPdSpacing = Real(3);
class PdIterations : public PaperScene {
public:
	PdIterations() {
		const int iterations[4] = { 4, 20, 40, 80 };
		for (int row = 0; row < 2; row++)
			for (int c = 0; c < 4; c++) {
				const Real x = (Real(4 * row + c) - Real(3.5)) * kPdSpacing - Real(0.5);
				Cloth cloth = MakeHangingCurtain(Vec3(x, kPdHold, 0), 1, 40, 200);
				// the corners held 0.85 m apart, 7.5 cm in each: the top edge
				// hangs in a U between them, as the figure's
				for (std::uint32_t i : cloth.pinned) cloth.particles.x[i] += cloth.particles.x[i] < x + Real(0.5) ? Real(0.075) : -Real(0.075);
				// the triangles' edges in place of the grid's (both diagonals)
				cloth.edges = UniqueTriangleEdges(cloth.triangles);
				cloth.edge_kind.assign(cloth.edges.size() / 2, EdgeKind::Structural);
				cloth.bending.clear();
				cloth.ComputeRestLengths();
				ParticleData& p = cloth.particles;
				for (std::size_t i = 0; i < p.size(); i++)		// 2 mm out of the plane, for the folds to start from
					if (!cloth.IsPinned(std::uint32_t(i))) p.z[i] += Real(0.002) * std::sin(Real(12.9898) * Real(i)) * std::cos(Real(4.1414) * Real(i));
				if (row == 0) {
					pbd_[c].iterations = iterations[c];
					pbd_[c].Init(cloth, Real(1), Real(0));
					for (DistanceConstraint& d : pbd_[c].distance) d.k_prime = Real(1);
				} else {
					SpringStiffness k;
					k.ks_struct = k.ks_shear = Real(1000);
					k.ks_bend = 0;
					pd_[c].iterations = iterations[c];
					pd_[c].AddSprings(MakeSprings(cloth, k));
				}
				char name[32];
				std::snprintf(name, sizeof(name), "%s %d", row ? "PD" : "PBD", iterations[c]);
				pieces.push_back(std::move(cloth));
				labels.push_back(name);
			}
		cloth_color[0] = 0.62f; cloth_color[1] = 0.65f; cloth_color[2] = 0.64f;		// the figure's grey
		warp_and_weft = false;
		panel_look = "sky";
		panel_columns = 4;
		panel_aspect = 1.0f;
		panel_target = Vec3(0, -Real(0.95), 0);
		distance = 3.6f;
		yaw = 0.0f;
		pitch = 6.0f;
		color_scale = Real(0.2);
	}
	void Step(Real dt) override {
		const Ground ground;
		for (int c = 0; c < 4; c++) {
			ParticleData& p = pieces[std::size_t(c)].particles;
			MoveGrabbed(std::size_t(c), dt);
			pbd_[c].Predict(p, dt);
			pbd_[c].Project(p, PbdMouse(), ground);
			pbd_[c].Finish(p, dt);
			ParticleData& q = pieces[std::size_t(4 + c)].particles;
			MoveGrabbed(std::size_t(4 + c), dt);
			pd_[c].Predict(q, dt);
			pd_[c].Solve(q, dt);
			pd_[c].Finish(q, dt);
		}
		time += dt;
	}
	std::string Status() const override {
		std::string s;
		char buf[64];
		for (std::size_t k = 0; k < pieces.size(); k++) {
			std::snprintf(buf, sizeof(buf), "%s%s: %.2f m", k ? ", " : "", labels[k].c_str(), double(Sag(pieces[k])));
			s += buf;
		}
		return s;
	}

private:
	PbdSolver pbd_[4];
	PdSolver pd_[4];
};

// PD's figure 5: four 1 m square sheets on irregular Delaunay meshes (4 cm,
// 5.5 cm and 7.5 cm triangles; and 3.3 cm along the sides round 20 cm
// inside), level, held along the two sides x = -0.5 and 0.5 m, which move in
// to -0.3 and 0.3 m over the first second, so each sags into a U; PD's
// triangle constraints (mu 300 N/m), 10 iterations, one step a frame
const Real kPdSheetHeight = Real(1.0), kPdSheetSpacing = Real(3);
class PdMeshes : public PaperScene {
public:
	PdMeshes() {
		const double spacing[4] = { 1.0 / 25, 1.0 / 18, 1.0 / 13, 1.0 / 5 }, sides[4] = { 0, 0, 0, 1.0 / 30 };
		for (int k = 0; k < 4; k++) {
			DelaunaySheetDesc d;
			d.spacing = spacing[k];
			d.boundary_spacing = sides[k];
			d.seed = std::uint32_t(k + 1);
			const Real x0 = (Real(k) - Real(1.5)) * kPdSheetSpacing;
			d.origin[0] = x0 - Real(0.5); d.origin[1] = kPdSheetHeight; d.origin[2] = -Real(0.5);
			d.axis_u[0] = 1; d.axis_u[1] = 0; d.axis_u[2] = 0;
			d.axis_v[0] = 0; d.axis_v[1] = 0; d.axis_v[2] = 1;
			Cloth cloth = MakeDelaunaySheet(d);
			const ParticleData& p = cloth.particles;
			for (std::uint32_t i = 0; i < p.size(); i++) {
				const Real u = p.x[i] - d.origin[0];
				if (u < Real(1e-6) || u > Real(1) - Real(1e-6)) {
					cloth.Pin(i);
					held_[k].push_back(i);
					side_[k].push_back(u < Real(0.5) ? -1 : 1);
					rest_x_[k].push_back(p.x[i]);
				}
			}
			pd_[k].iterations = 10;
			pd_[k].AddTriangles(cloth, Real(300));
			char name[48];
			std::snprintf(name, sizeof(name), "%d points", int(p.size()));
			pieces.push_back(std::move(cloth));
			labels.push_back(name);
		}
		cloth_color[0] = 0.86f; cloth_color[1] = 0.87f; cloth_color[2] = 0.88f;		// the figure's light grey
		warp_and_weft = true;		// the triangles' edges, as the figure draws them
		panel_look = "studio";
		panel_columns = 2;
		panel_aspect = 1.3f;
		panel_target = Vec3(0, -Real(0.3), 0);
		distance = 2.4f;
		yaw = -18.0f;
		pitch = 28.0f;
		color_scale = Real(0.2);
	}
	void Step(Real dt) override {
		const Real t = std::min(time + dt, Real(1)), ease = t * t * (3 - 2 * t);		// the sides move in for a second
		for (int k = 0; k < 4; k++) {
			ParticleData& p = pieces[std::size_t(k)].particles;
			for (std::size_t j = 0; j < held_[k].size(); j++)
				p.x[held_[k][j]] = rest_x_[k][j] - Real(side_[k][j]) * Real(0.2) * ease;
			MoveGrabbed(std::size_t(k), dt);
			pd_[k].Predict(p, dt);
			pd_[k].Solve(p, dt);
			pd_[k].Finish(p, dt);
		}
		time += dt;
	}
	std::string Status() const override {
		std::string s;
		char buf[64];
		for (std::size_t k = 0; k < pieces.size(); k++) {
			std::snprintf(buf, sizeof(buf), "%s%s: %.2f m", k ? ", " : "", labels[k].c_str(), double(Sag(pieces[k])));
			s += buf;
		}
		return s;
	}

private:
	PdSolver pd_[4];
	std::vector<std::uint32_t> held_[4];
	std::vector<int> side_[4];
	std::vector<Real> rest_x_[4];
};


// VBD's figure 2 with two ribbons: see paper_scenes.h. Both ribbons are one
// cloth here (the contacts between them are the cloth's with itself), copied
// into the two pieces after each step.
const Real kRibbonLength = 1, kRibbonWidth = Real(0.15), kRibbonCross = Real(10) * Real(3.14159265358979323846) / 180;
const Real kRibbonTurns = 3, kRibbonTwistTime = 6, kRibbonSqueeze = Real(0.1), kRibbonThickness = Real(0.004);
class VbdRibbons : public PaperScene {
public:
	VbdRibbons() {
		const int along = 40, across = 6;
		for (int k = 0; k < 2; k++) {
			// level (facing up, lit from above as the figure), the pink (k 0) 1 cm
			// above, turned +10 degrees about the vertical, the blue below, -10
			const Real a = (k == 0 ? 1 : -1) * kRibbonCross, c = std::cos(a), sn = std::sin(a), y = kRibbonHeight + (k == 0 ? 1 : -1) * Real(0.01);
			GridDesc g;
			g.nx = along;
			g.ny = across;
			g.size_u = kRibbonLength;
			g.size_v = kRibbonWidth;
			g.axis_u[0] = c; g.axis_u[1] = 0; g.axis_u[2] = -sn;
			g.axis_v[0] = -sn; g.axis_v[1] = 0; g.axis_v[2] = -c;
			const Real u0 = -kRibbonLength / 2, v0 = -kRibbonWidth / 2;
			g.origin[0] = u0 * c - v0 * sn; g.origin[1] = y; g.origin[2] = -u0 * sn - v0 * c;
			g.gsm = 200;
			Cloth ribbon = MakeGrid(g);
			for (int j = 0; j <= across; j++)
				for (int i : { 0, along }) ribbon.Pin(GridIndex(along, i, j));
			const std::uint32_t offset = std::uint32_t(whole_.particles.size());
			if (k == 0) whole_ = ribbon;
			else whole_.Append(ribbon);
			sizes_[k] = ribbon.particles.size();
			for (int j = 0; j <= across; j++)
				for (int i : { 0, along }) {
					const std::uint32_t q = offset + GridIndex(along, i, j);
					const ParticleData& p = whole_.particles;
					held_.push_back(q);
					held_start_.push_back(Vec3(p.x[q], p.y[q], p.z[q]));
				}
			pieces.push_back(std::move(ribbon));
			labels.push_back(k == 0 ? "pink" : "blue");
		}
		// stiff along and across, softer in shear and much softer in bending,
		// so that the twist buckles the ribbons into a coil
		SpringStiffness ks;
		ks.ks_shear *= Real(0.1); ks.kd_shear *= Real(0.1);
		ks.ks_bend *= Real(0.02); ks.kd_bend *= Real(0.02);
		vbd_.AddSprings(MakeSprings(whole_, ks));
		vbd_.Build(whole_.particles.size());
		vbd_.iterations = 6;
		vbd_.gravity = Vec3(0, 0, 0);		// as the paper's: none
		self_.Init(whole_);
		self_.thickness = kRibbonThickness;
		self_.ogc = true;
		energy_.radius = kRibbonThickness;
		energy_.stiffness = Real(1e4);
		energy_.friction = Real(0.5);
		piece_colors = { { 0.86f, 0.40f, 0.74f }, { 0.36f, 0.68f, 0.80f } };		// the figure's pink and blue
		warp_and_weft = false;
		backdrop = true;
		backdrop_color[0] = backdrop_color[1] = backdrop_color[2] = 1.0f;
		look_at = Vec3(0, kRibbonHeight, 0);
		distance = 1.15f;
		yaw = 0.0f;
		pitch = 60.0f;		// from above and in front, as the figure
		color_scale = Real(0.1);
	}
	void Step(Real dt) override {
		ParticleData& p = whole_.particles;
		const int substeps = 5;
		// the bounds' reach for particles up to 1 m/s (the clamps' corners move at
		// 0.4 m/s at most; the 10 m/s of the apps' contact scenes reaches 4 cm, a
		// thousand pairs a particle on these 1.5 cm quads)
		const Real h = dt / Real(substeps), gamma = Real(0.45), max_speed = 1;
		Vec3Array& q = vbd_.positions;
		for (int s = 0; s < substeps; s++) {
			const Points start{ p.x.data(), p.y.data(), p.z.data() };
			vbd_.Predict(p, h);
			for (std::size_t k = 0; k < held_.size(); k++) {		// the clamps where they are at the substep's end
				const Vec3 x = Held(k, time + Real(s + 1) * h);
				q.set(held_[k], x.x, x.y, x.z);
			}
			// OGC's contacts among the pairs that may touch on the way to where
			// the particles are headed, and each particle's bound
			self_.ogc_edge_slack = Real(kOgcEdgeSlack) * kRibbonThickness;
			self_.Gather(start, Points{ q.x.data(), q.y.data(), q.z.data() }, kRibbonThickness);
			self_.ogc_edge_slack = 0;
			energy_.friction_epsilon = Real(0.01) * h;
			energy_.Build(self_.mesh(), self_.ogc_topology(), self_.gathered());
			self_.Bounds(start, kRibbonThickness + max_speed * h / gamma, gamma, bounds_);
			vbd_.self_contacts = &energy_;
			vbd_.Solve(p, MouseDrag(), h);
			for (std::size_t i = 0; i < q.size() && i < bounds_.size(); i++) {
				if (!(p.inv_mass[i] > 0)) continue;
				const Vec3 a = start(int(i)), e = Vec3(q.x[i], q.y[i], q.z[i]) - a;
				const Real l = Length(e);
				if (l > bounds_[i] && l > 0) q.set(i, a.x + e.x * bounds_[i] / l, a.y + e.y * bounds_[i] / l, a.z + e.z * bounds_[i] / l);
			}
			vbd_.Finish(p, h);
		}
		time += dt;
		// into the two pieces
		std::size_t at = 0;
		for (int k = 0; k < 2; k++) {
			ParticleData& r = pieces[std::size_t(k)].particles;
			for (std::size_t i = 0; i < sizes_[k]; i++, at++) r.set_position(i, p.x[at], p.y[at], p.z[at]);
		}
		if (++frames_ % 10 == 1) crossings_ = CountIntersections(self_.mesh(), Points{ p.x.data(), p.y.data(), p.z.data() });
	}
	// the turns between the two ends so far
	Real Turns() const { return kRibbonTurns * Ease(time); }
	std::size_t Crossings() const { return CountIntersections(self_.mesh(), Points{ whole_.particles.x.data(), whole_.particles.y.data(), whole_.particles.z.data() }); }
	std::string Status() const override {
		char buf[96];
		std::snprintf(buf, sizeof(buf), "%.2f turns of twist, %d crossings", double(Turns()), int(crossings_));
		return buf;
	}

private:
	static constexpr Real kRibbonHeight = Real(1.2);
	// 0 to 1 over the twist's time, smoothly started and stopped
	static Real Ease(Real t) {
		const Real u = std::min(std::max(t / kRibbonTwistTime, Real(0)), Real(1));
		return u * u * (3 - 2 * u);
	}
	// clamp particle k at time t: turned about the x axis through the middle,
	// the left end (x < 0) by +half the turns, the right by -half, and moved in
	Vec3 Held(std::size_t k, Real t) const {
		const Vec3 x0 = held_start_[k], axis(1, 0, 0), middle(0, kRibbonHeight, 0);
		const Real side = x0.x < 0 ? 1 : -1, e = Ease(t), angle = side * Real(3.14159265358979323846) * kRibbonTurns * e;
		const Vec3 r = x0 - middle;
		const Real d = Dot(r, axis);
		const Vec3 w = r - d * axis, c = std::cos(angle) * w + std::sin(angle) * Cross(axis, w);
		return middle + (d + side * kRibbonSqueeze * e) * axis + c;
	}
	Cloth whole_;
	std::size_t sizes_[2] = { 0, 0 };
	std::vector<std::uint32_t> held_;
	std::vector<Vec3> held_start_;
	VbdSolver vbd_;
	SelfCollision self_;
	OgcContactEnergy energy_;
	std::vector<Real> bounds_;
	std::size_t crossings_ = 0;
	int frames_ = 0;
};

// AVBD's figure 5: see paper_scenes.h. Each panel its own flag and its two
// attachment points (fixed particles on the pole, after the flag's), copied
// into the panel's piece after each step.
const int kFlagU = 50, kFlagV = 30;
const Real kPoleHeight = Real(3.1), kFlagTop = 3, kFlagWidth = Real(1.5), kFlagHeight = Real(0.9), kFlagGap = Real(0.04);
class AvbdFlag : public PaperScene {
public:
	AvbdFlag() {
		const char* names[3] = { "VBD, 20 iterations", "AVBD, 5 iterations", "AVBD, 20 iterations" };
		// the paper's iterations in each of 10 substeps a frame (one step of
		// 1/60 s, or 20 iterations a frame, left the flag hanging from its two
		// corners stretched 20 to 200 %: VBD's and AVBD's sweeps carry its
		// weight from the corners a few particles an iteration)
		const int substeps[3] = { 10, 10, 10 }, iterations[3] = { 20, 5, 20 };
		for (int k = 0; k < 3; k++) {
			const Real x0 = (Real(k) - 1) * kAvbdPanelSpacing;
			// the flag upright in the x-y plane, its left edge kFlagGap right of the pole
			Cloth flag = MakeFlag(Vec3(x0 + kFlagGap, kFlagTop, 0), kFlagWidth, kFlagHeight, kFlagU - 1, kFlagV - 1, 200);
			for (std::uint32_t i : flag.pinned) flag.particles.inv_mass[i] = 1 / flag.particles.mass[i];
			flag.pinned.clear();
			Sim& sim = sims_[k];
			const std::size_t n0 = flag.particles.size();
			sim.p.resize(n0 + 2);
			for (std::size_t i = 0; i < n0; i++) {
				sim.p.set_position(i, flag.particles.x[i], flag.particles.y[i], flag.particles.z[i]);
				sim.p.set_mass(i, flag.particles.mass[i]);
			}
			sim.p.set_position(n0, x0, kFlagTop, 0);					// the attachment points, on the pole
			sim.p.set_position(n0 + 1, x0, kFlagTop - kFlagHeight, 0);
			// the flag's springs (the mass-spring demos'); its top and bottom left
			// corners attached to the points: AVBD's hard (equality) constraints,
			// VBD's very stiff springs
			SpringStiffness ks;		// stiff in the plane (held at two corners, the wind's 10 N on it), soft in bending
			ks.ks_struct = ks.ks_shear = Real(5000);
			ks.ks_bend = Real(20);
			ks.kd_struct = ks.kd_shear = ks.kd_bend = -Real(0.05);
			VbdSolver& v = sim.solver;
			v.AddSprings(MakeSprings(flag, ks));
			const bool augmented = k > 0;
			const std::size_t corners[2] = { 0, std::size_t((kFlagV - 1) * kFlagU) };
			for (int c = 0; c < 2; c++) {
				VbdSpring sp;
				sp.a = int(corners[c]); sp.b = int(n0 + std::size_t(c));
				sp.rest = sim.p.distance(corners[c], n0 + std::size_t(c));
				sp.ks = kAttachmentStiffness;
				sp.beta = 0;
				sp.hard = sp.equality = augmented;
				sim.attachments.push_back(v.springs.size());
				v.springs.push_back(sp);
			}
			v.augmented = augmented;
			// AVBD: each hard constraint's penalty starts at 100 times its ends'
			// m / h^2 (with the default 1 the corners hung a few cm off their
			// points for the first iterations of each step)
			v.avbd.k_start = 100;
			v.iterations = iterations[k];
			sim.substeps = substeps[k];
			v.Build(sim.p.size());
			sim.wind_f.resize(sim.p.size());
			std::vector<float> uv;
			for (int j = 0; j < kFlagV; j++)
				for (int i = 0; i < kFlagU; i++) uv.insert(uv.end(), { float(i) / float(kFlagU - 1), float(j) / float(kFlagV - 1) });
			uvs.push_back(uv);
			pieces.push_back(std::move(flag));
			labels.push_back(names[k]);
			panel_centres.push_back(Vec3(x0, 0, 0));
			Rod pole;		// drawn, not simulated
			pole.a = Vec3(x0, 0, 0);
			pole.b = Vec3(x0, kPoleHeight, 0);
			pole.radius = Real(0.025);
			pole.panel = k;
			rods.push_back(pole);
		}
		wind_.velocity = Vec3(Real(4.0), 0, -Real(1.0));		// along the flag, a little across it
		wind_.gust_strength = Real(1.5);
		fabric = "emblem";
		warp_and_weft = false;
		panel_look = "flag";
		panel_columns = 3;
		panel_aspect = 0.9f;
		panel_target = Vec3(Real(0.75), Real(2.2), 0);		// from the pole's foot
		distance = 3.6f;
		yaw = -25.0f;
		pitch = 8.0f;
		color_scale = Real(0.2);
		Labels();
	}
	void Step(Real dt) override {
		const Vec3 air = gusts_.Advance(wind_, dt);
		for (std::size_t k = 0; k < 3; k++) {
			Sim& sim = sims_[k];
			// the wind on the flag's triangles
			ComputeWindForces(pieces[k].triangles, sim.p, nullptr, air, wind_, sim.wind_f);
			const Real h = dt / Real(sim.substeps);
			for (int s = 0; s < sim.substeps; s++) {
				sim.solver.Predict(sim.p, h, &sim.wind_f);
				sim.solver.Solve(sim.p, MouseDrag(), h);
				sim.solver.Finish(sim.p, h);
			}
			ParticleData& r = pieces[k].particles;
			for (std::size_t i = 0; i < r.size(); i++) r.set_position(i, sim.p.x[i], sim.p.y[i], sim.p.z[i]);
		}
		time += dt;
		Labels();
	}
	// the attachments' largest gap from their rest length (m)
	Real AttachmentGap(std::size_t k) const {
		const Sim& sim = sims_[k];
		Real most = 0;
		for (std::size_t a : sim.attachments) {
			const VbdSpring& sp = sim.solver.springs[a];
			most = std::max(most, std::fabs(sim.p.distance(std::size_t(sp.a), std::size_t(sp.b)) - sp.rest));
		}
		return most;
	}
	std::string Status() const override {
		std::string s;
		char buf[128];
		for (std::size_t k = 0; k < 3; k++) {
			std::snprintf(buf, sizeof(buf), "%s%s: attachments %.2f mm (most %.2f), stretch %.1f %%", k ? ", " : "", labels[k].c_str(),
			              double(1000 * AttachmentGap(k)), double(1000 * most_[k]), double(100 * MaxStructuralStretch(pieces[k])));
			s += buf;
		}
		return s;
	}

private:
	static constexpr Real kAvbdPanelSpacing = 17;		// between the panels' poles: their floors (16 m) apart
	static constexpr Real kAttachmentStiffness = Real(1e8);	// VBD's attachments (N/m)
	struct Sim {
		ParticleData p;
		VbdSolver solver;
		Vec3Array wind_f;
		int substeps = 1;
		std::vector<std::size_t> attachments;
	};
	// each panel's label, as the figure's caption: the method, its
	// iterations, and how far its corners are off their points now
	void Labels() {
		panel_labels.clear();
		const char* names[3] = { "VBD, 20 iter.", "AVBD, 5 iter.", "AVBD, 20 iter." };
		char buf[96];
		for (std::size_t k = 0; k < 3; k++) {
			most_[k] = std::max(most_[k], AttachmentGap(k));
			std::snprintf(buf, sizeof(buf), "%s: %.2f mm", names[k], double(1000 * AttachmentGap(k)));
			panel_labels.push_back(buf);
		}
	}
	Sim sims_[3];
	Real most_[3] = { 0, 0, 0 };		// each flag's largest attachment gap so far
	Wind wind_;
	Gusts gusts_;
};

// The meshless cloth paper's twisted sleeve: see paper_scenes.h. The sleeve
// is simulated as kSleeveAround x kSleeveAlong particles (MeshlessCloth's
// grid with its columns round, wrap_columns) and drawn as a grid of one more
// column, the last on the first (so that the fabric's texture coordinates run
// 0 to 1 round it with no seam); the second panel's piece is the same sleeve
// turned 90 degrees about the vertical, so the shared camera looks down its axis.
const int kSleeveAround = 40, kSleeveAlong = 24;
const Real kSleeveRadius = Real(0.2), kSleeveHeight = Real(1.2), kSleeveTurn = Real(3.14159265358979323846), kSleeveTwistTime = 4;
class MeshlessSleeve : public PaperScene {
public:
	MeshlessSleeve() {
		const Real spacing = 2 * Real(3.14159265358979323846) * kSleeveRadius / kSleeveAround, length = spacing * (kSleeveAlong - 1);
		// the simulated sleeve: particle (i round, j along) at j kSleeveAround + i
		const std::size_t n = std::size_t(kSleeveAround * kSleeveAlong);
		p_.resize(n);
		const Real area = 2 * Real(3.14159265358979323846) * kSleeveRadius * length, mass = Real(0.2) * area / Real(n);		// 200 g/m^2
		for (int j = 0; j < kSleeveAlong; j++)
			for (int i = 0; i < kSleeveAround; i++) {
				const std::size_t k = std::size_t(j * kSleeveAround + i);
				const Real a = 2 * Real(3.14159265358979323846) * Real(i) / kSleeveAround;
				p_.set_position(k, Real(j) * spacing - length / 2, kSleeveHeight + kSleeveRadius * std::cos(a), kSleeveRadius * std::sin(a));
				p_.set_mass(k, mass);
				if (j == 0 || j == kSleeveAlong - 1) {
					p_.inv_mass[k] = 0;		// the rims, held
					held_.push_back(k);
					held_start_.push_back(Vec3(p_.x[k], p_.y[k], p_.z[k]));
				}
			}
		solver_.wrap_columns = true;
		solver_.young = Real(2000);
		solver_.thickness = Real(0.002);
		solver_.mass_damping = Real(1.0);
		solver_.Init(p_, kSleeveAround, kSleeveAlong, spacing);
		// the drawn sleeve: one more column, the first again
		GridDesc g;
		g.nx = kSleeveAround;
		g.ny = kSleeveAlong - 1;
		g.size_u = 1;
		g.size_v = 1;
		const Cloth grid = MakeGrid(g);
		std::vector<float> uv;
		for (int j = 0; j < kSleeveAlong; j++)
			for (int i = 0; i <= kSleeveAround; i++) uv.insert(uv.end(), { 2 * float(i) / float(kSleeveAround), 3 * float(j) / float(kSleeveAlong - 1) });		// the tartan's checks twice round, three times along
		const char* names[2] = { "side", "end on" };		// (the panels' font has these letters)
		for (int k = 0; k < 2; k++) {
			pieces.push_back(grid);
			uvs.push_back(uv);
			labels.push_back(names[k]);
			panel_centres.push_back(Vec3(Real(k) * kSleevePanelSpacing, 0, 0));
		}
		Draw();
		fabric = "tartan";
		warp_and_weft = false;
		panel_look = "studio";
		panel_columns = 2;
		panel_aspect = 1.2f;
		panel_target = Vec3(0, kSleeveHeight, 0);
		distance = 1.9f;
		yaw = 0.0f;
		pitch = 12.0f;
		color_scale = Real(0.2);
	}
	void Step(Real dt) override {
		// the rims where they are at the step's end: turned about the axis (x) by
		// +half the twist at the left rim, -half at the right, eased in and out
		const Real u = std::min((time + dt) / kSleeveTwistTime, Real(1)), e = u * u * (3 - 2 * u);
		for (std::size_t k = 0; k < held_.size(); k++) {
			const Vec3 x0 = held_start_[k];
			const Real angle = (x0.x < 0 ? 1 : -1) * Real(0.5) * kSleeveTurn * e, c = std::cos(angle), sn = std::sin(angle);
			const Real y = x0.y - kSleeveHeight, z = x0.z;
			p_.set_position(held_[k], x0.x, kSleeveHeight + c * y - sn * z, c * z + sn * y);
		}
		solver_.Step(p_, Vec3(0, -Real(9.81), 0), MouseDrag(), dt);
		time += dt;
		Draw();
	}
	// the rims' turn between them (degrees) and the waist: the narrowest
	// ring's mean distance from its middle over the radius
	Real Twist() const {
		const Real u = std::min(time / kSleeveTwistTime, Real(1));
		return kSleeveTurn * u * u * (3 - 2 * u) * Real(180) / Real(3.14159265358979323846);
	}
	Real Waist() const {
		Real least = 1e30f;
		for (int j = 0; j < kSleeveAlong; j++) {
			Vec3 c(0, 0, 0);
			for (int i = 0; i < kSleeveAround; i++) c += Vec3(p_.x[std::size_t(j * kSleeveAround + i)], p_.y[std::size_t(j * kSleeveAround + i)], p_.z[std::size_t(j * kSleeveAround + i)]);
			c = c * (Real(1) / kSleeveAround);
			Real r = 0;
			for (int i = 0; i < kSleeveAround; i++) {
				const std::size_t k = std::size_t(j * kSleeveAround + i);
				r += Length(Vec3(p_.x[k], p_.y[k], p_.z[k]) - c);
			}
			least = std::min(least, r / kSleeveAround);
		}
		return least / kSleeveRadius;
	}
	bool Finite() const {
		for (std::size_t i = 0; i < p_.size(); i++)
			if (!std::isfinite(p_.x[i]) || !std::isfinite(p_.y[i]) || !std::isfinite(p_.z[i])) return false;
		return true;
	}
	std::string Status() const override {
		char buf[96];
		std::snprintf(buf, sizeof(buf), "rims turned %.0f degrees, waist %.0f %% of the radius", double(Twist()), double(100 * Waist()));
		return buf;
	}

private:
	static constexpr Real kSleevePanelSpacing = 4;
	// the drawn pieces from the simulated sleeve: the first as it is, the
	// second turned 90 degrees about the vertical through its middle
	void Draw() {
		panel_labels.clear();
		for (int k = 0; k < 2; k++) {
			ParticleData& d = pieces[std::size_t(k)].particles;
			for (int j = 0; j < kSleeveAlong; j++)
				for (int i = 0; i <= kSleeveAround; i++) {
					const std::size_t from = std::size_t(j * kSleeveAround + i % kSleeveAround), to = std::size_t(j * (kSleeveAround + 1) + i);
					const Real x = p_.x[from], y = p_.y[from], z = p_.z[from];
					if (k == 0) d.set_position(to, x, y, z);
					else d.set_position(to, kSleevePanelSpacing - z, y, x);		// turned: the axis along z, towards the camera
				}
			char buf[96];
			std::snprintf(buf, sizeof(buf), "%s: %.0f degrees", labels[std::size_t(k)].c_str(), double(Twist()));
			panel_labels.push_back(buf);
		}
	}
	ParticleData p_;
	MeshlessCloth solver_;
	std::vector<std::size_t> held_;
	std::vector<Vec3> held_start_;
};

// OGC's figure 10: see paper_scenes.h. All the layers are one cloth in the
// solver (their contacts are the cloth's with itself), copied into a piece
// each after a step.
const Real kLayersCylinder = Real(0.3), kLayersThickness = Real(0.004), kLayersGap = Real(0.012);
class OgcLayers : public PaperScene {
public:
	explicit OgcLayers(int asked) {
		const int choices[3] = { 10, 20, 50 }, sides[3] = { 17, 17, 11 };
		int pick = 0;
		for (int k = 0; k < 3; k++)
			if (choices[k] == asked) pick = k;
		resolutions.assign(choices, choices + 3);
		resolution = choices[pick];
		resolution_unit = "layers";
		const int side = sides[pick];
		static const float colours[7][3] = { { 0.80f, 0.10f, 0.80f }, { 0.35f, 0.50f, 0.85f }, { 0.40f, 0.85f, 0.70f }, { 0.80f, 0.20f, 0.10f },
		                                     { 0.90f, 0.70f, 0.10f }, { 0.40f, 0.85f, 0.15f }, { 0.45f, 0.20f, 0.85f } };
		std::uint32_t seed = 10;
		auto jitter = [&]() { seed ^= seed << 13; seed ^= seed >> 17; seed ^= seed << 5; return Real(seed % 1000) / Real(1000) - Real(0.5); };
		for (int k = 0; k < resolution; k++) {
			// level, the lowest 4 cm above the cylinder's top, a little off its
			// axis (towards +x: they slide off that way) and a centimetre or two apart
			GridDesc g;
			g.nx = g.ny = side - 1;
			g.size_u = g.size_v = 1;
			g.axis_u[0] = 1; g.axis_u[1] = 0; g.axis_u[2] = 0;
			g.axis_v[0] = 0; g.axis_v[1] = 0; g.axis_v[2] = 1;
			g.origin[0] = Real(-0.05) + Real(0.02) * jitter();		// their middle 0.45 m off the axis: more on one side
			g.origin[1] = 2 * kLayersCylinder + Real(0.04) + Real(k) * kLayersGap;
			g.origin[2] = Real(-0.5) + Real(0.02) * jitter();
			g.gsm = 200;
			Cloth layer = MakeGrid(g);
			if (k == 0) whole_ = layer;
			else whole_.Append(layer);
			sizes_.push_back(layer.particles.size());
			pieces.push_back(std::move(layer));
			labels.push_back("layer");
			piece_colors.push_back({ colours[k % 7][0], colours[k % 7][1], colours[k % 7][2] });
		}
		SpringStiffness ks;
		ks.ks_shear *= Real(0.1); ks.kd_shear *= Real(0.1);
		ks.ks_bend *= Real(0.1); ks.kd_bend *= Real(0.1);		// (at 0.02 the layers on the floor rolled up like scrolls)
		vbd_.AddSprings(MakeSprings(whole_, ks));
		vbd_.Build(whole_.particles.size());
		vbd_.iterations = 4;
		self_.Init(whole_);
		self_.thickness = kLayersThickness;
		self_.ogc = true;
		energy_.radius = kLayersThickness;
		energy_.stiffness = Real(1e4);
		energy_.friction = Real(0.3);
		cylinder_.a = Vec3(0, kLayersCylinder, -Real(0.8));
		cylinder_.b = Vec3(0, kLayersCylinder, Real(0.8));
		cylinder_.radius = kLayersCylinder + kLayersThickness;		// the cloth kept its thickness off it
		Solid c;
		c.base = Vec3(0, kLayersCylinder, -Real(0.8));
		c.radius = kLayersCylinder;
		c.height = Real(1.6);
		c.rounding = Real(0.01);
		c.color[0] = 0.93f; c.color[1] = 0.91f; c.color[2] = 0.62f;		// the figure's pale yellow
		c.lying = true;
		solids.push_back(c);
		warp_and_weft = false;
		backdrop = true;
		backdrop_floor = true;
		backdrop_color[0] = 0.92f; backdrop_color[1] = 0.92f; backdrop_color[2] = 0.93f;
		look_at = Vec3(Real(0.3), Real(0.35), 0);
		distance = 3.2f;
		yaw = 35.0f;
		pitch = 22.0f;
		color_scale = Real(0.1);
	}
	void Step(Real dt) override {
		ParticleData& p = whole_.particles;
		const int substeps = 5;
		const Real h = dt / Real(substeps), gamma = Real(0.45), max_speed = Real(1.5);		// the bounds' reach: up to 1.5 m/s
		const Ground floor(kLayersThickness, Real(0.3));
		Vec3Array& q = vbd_.positions;
		for (int s = 0; s < substeps; s++) {
			const Points start{ p.x.data(), p.y.data(), p.z.data() };
			vbd_.Predict(p, h);
			// the cylinder and the floor as contacts at y, with friction
			const Vec3Array& y = vbd_.Inertia();
			vbd_.contacts.clear();
			Contact c;
			for (std::size_t i = 0; i < y.size(); i++) {
				const Vec3 x(y.x[i], y.y[i], y.z[i]);
				if (CapsuleContact(cylinder_, int(i), x, Real(0.1), c)) { c.velocity = Vec3(0, 0, 0); vbd_.contacts.push_back(c); }
				if (GroundContact(floor, int(i), x, c)) { c.friction = Real(0.3); vbd_.contacts.push_back(c); }
			}
			// OGC's contacts among the pairs that may touch on the way, and each particle's bound
			self_.ogc_edge_slack = Real(kOgcEdgeSlack) * kLayersThickness;
			self_.Gather(start, Points{ q.x.data(), q.y.data(), q.z.data() }, kLayersThickness);
			self_.ogc_edge_slack = 0;
			energy_.friction_epsilon = Real(0.01) * h;
			energy_.Build(self_.mesh(), self_.ogc_topology(), self_.gathered());
			self_.Bounds(start, kLayersThickness + max_speed * h / gamma, gamma, bounds_);
			vbd_.self_contacts = &energy_;
			vbd_.Solve(p, MouseDrag(), h);
			for (std::size_t i = 0; i < q.size() && i < bounds_.size(); i++) {
				if (!(p.inv_mass[i] > 0)) continue;
				const Vec3 a = start(int(i)), e = Vec3(q.x[i], q.y[i], q.z[i]) - a;
				const Real l = Length(e);
				if (l > bounds_[i] && l > 0) q.set(i, a.x + e.x * bounds_[i] / l, a.y + e.y * bounds_[i] / l, a.z + e.z * bounds_[i] / l);
			}
			vbd_.Finish(p, h);
		}
		time += dt;
		std::size_t at = 0;
		for (std::size_t k = 0; k < pieces.size(); k++) {
			ParticleData& r = pieces[k].particles;
			for (std::size_t i = 0; i < sizes_[k]; i++, at++) r.set_position(i, p.x[at], p.y[at], p.z[at]);
		}
		if (++frames_ % 10 == 1) crossings_ = Crossings();
	}
	std::size_t Crossings() const {
		const ParticleData& p = whole_.particles;
		return CountIntersections(self_.mesh(), Points{ p.x.data(), p.y.data(), p.z.data() });
	}
	// the share of the particles within 15 cm of the floor
	Real OnTheFloor() const {
		const ParticleData& p = whole_.particles;
		std::size_t low = 0;
		for (std::size_t i = 0; i < p.size(); i++) low += p.y[i] < Real(0.15) ? 1 : 0;
		return Real(low) / Real(p.size());
	}
	std::string Status() const override {
		char buf[128];
		std::snprintf(buf, sizeof(buf), "%d layers, %d crossings, %.0f %% on the floor", resolution, int(crossings_), double(100 * OnTheFloor()));
		return buf;
	}

private:
	Cloth whole_;
	std::vector<std::size_t> sizes_;
	VbdSolver vbd_;
	SelfCollision self_;
	OgcContactEnergy energy_;
	Capsule cylinder_;
	std::vector<Real> bounds_;
	std::size_t crossings_ = 0;
	int frames_ = 0;
};


// IPC's figure 14: see paper_scenes.h. The mat is one cloth; the first
// panel keeps a copy of it from when the clamps reach 2 turns.
const Real kTwistWidth = 1, kTwistDepth = Real(0.6), kTwistTurns = 8, kTwistSqueeze = Real(0.3), kTwistThickness = Real(0.002);
const Real kTwistHeight = Real(0.8), kTwistPanelSpacing = Real(1.6), kTwistFrozenTurns = 2, kTwistClampMass = 1000;
class IpcTwist : public PaperScene {
public:
	explicit IpcTwist(int seconds) {
		resolutions = { 16, 40 };
		resolution = seconds == 40 ? 40 : 16;
		resolution_unit = "s";
		twist_time_ = Real(resolution);
		const int along = 30, across = 18;		// 31 x 19 particles, 3.3 cm apart
		GridDesc g;
		g.nx = along;
		g.ny = across;
		g.size_u = kTwistWidth;
		g.size_v = kTwistDepth;
		g.axis_u[0] = 1; g.axis_u[1] = 0; g.axis_u[2] = 0;
		g.axis_v[0] = 0; g.axis_v[1] = 0; g.axis_v[2] = -1;
		g.origin[0] = -kTwistWidth / 2; g.origin[1] = kTwistHeight; g.origin[2] = kTwistDepth / 2;
		g.gsm = 200;
		mat_ = MakeGrid(g);
		for (int j = 0; j <= across; j++)
			for (int i : { 0, along }) {
				// the clamps: not pinned but a thousand times heavier, sent each
				// substep towards where they should be (x^ = their place), so that
				// the solve moves them with the rest and the barrier keeps the
				// cloth off them (a pinned clamp put at its place could pass through it)
				const std::uint32_t q = GridIndex(along, i, j);
				mat_.particles.mass[q] *= kTwistClampMass;
				mat_.particles.inv_mass[q] /= kTwistClampMass;
				held_.push_back(q);
				held_start_.push_back(Vec3(mat_.particles.x[q], mat_.particles.y[q], mat_.particles.z[q]));
			}
		// stiff in stretch, soft in bending, so the twist buckles the mat into coils
		SpringStiffness ks;
		ks.ks_shear *= Real(0.1); ks.kd_shear *= Real(0.1);
		ks.ks_bend *= Real(0.02); ks.kd_bend *= Real(0.02);
		ipc_.gravity = Vec3(0, 0, 0);		// in the air, as the figure
		ipc_.thickness = kTwistThickness;
		ipc_.dhat = Real(0.003);
		// the barrier as stiff as the springs (about 4 N at dhat / 2): the default,
		// from a particle's weight, is a few mN here, and the twisted springs
		// pressed the layers flat until nothing could move
		ipc_.kappa = Real(1000);
		ipc_.Init(mat_, MakeSprings(mat_, ks));		// (after dhat: the barrier's stiffness from it)
		ipc_.self_friction = Real(0.2);
		ipc_.tolerance = Real(1e-2);
		const char* names[2] = { "2 turns", "8 turns" };
		for (int k = 0; k < 2; k++) {
			pieces.push_back(mat_);
			Copy(pieces.back(), Real(k) * kTwistPanelSpacing);
			labels.push_back(names[k]);
			panel_centres.push_back(Vec3(Real(k) * kTwistPanelSpacing, 0, 0));
		}
		piece_colors = { { 0.33f, 0.52f, 0.85f }, { 0.33f, 0.52f, 0.85f } };		// the figure's flat blue
		warp_and_weft = false;
		panel_look = "studio";
		panel_columns = 2;
		panel_aspect = 1.1f;
		panel_target = Vec3(0, kTwistHeight, 0);
		distance = 1.4f;
		yaw = 0.0f;
		pitch = 20.0f;
		color_scale = Real(0.1);
		Labels();
	}
	void Step(Real dt) override {
		ParticleData& p = mat_.particles;
		const int substeps = 2;
		const Real h = dt / Real(substeps);
		for (int s = 0; s < substeps; s++) {
			const Real t = time + Real(s + 1) * h;
			// each clamp's velocity to reach its place at the substep's end
			for (std::size_t k = 0; k < held_.size(); k++) {
				const std::size_t q = held_[k];
				const Vec3 to = Held(k, t);
				p.vx[q] = (to.x - p.x[q]) / h; p.vy[q] = (to.y - p.y[q]) / h; p.vz[q] = (to.z - p.z[q]) / h;
			}
			stats_ = ipc_.Step(p, h);
		}
		time += dt;
		Copy(pieces[1], kTwistPanelSpacing);
		if (Turns() < kTwistFrozenTurns) Copy(pieces[0], 0);
		if (++frames_ % 10 == 1) crossings_ = Crossings();
		Labels();
	}
	// the turns between the clamps so far
	Real Turns() const { return kTwistTurns * Progress(time); }
	std::size_t Crossings() const { return CountIntersections(ipc_.mesh(), Points{ mat_.particles.x.data(), mat_.particles.y.data(), mat_.particles.z.data() }); }
	// the mat's extent across the axis: its largest distance from the axis (m)
	Real Radius() const {
		const ParticleData& p = mat_.particles;
		Real r = 0;
		for (std::size_t i = 0; i < p.size(); i++) r = std::max(r, std::hypot(p.y[i] - kTwistHeight, p.z[i]));
		return r;
	}
	bool Finite() const {
		const ParticleData& p = mat_.particles;
		for (std::size_t i = 0; i < p.size(); i++)
			if (!std::isfinite(p.x[i]) || !std::isfinite(p.y[i]) || !std::isfinite(p.z[i])) return false;
		return true;
	}
	std::string Status() const override {
		char buf[128];
		std::snprintf(buf, sizeof(buf), "%.2f turns of twist, %d crossings, %d Newton iterations, closest %.1f mm", double(Turns()), int(crossings_), stats_.newton, double(1000 * stats_.min_distance));
		return buf;
	}

private:
	// 0 to 1 over the twist's time, at a steady rate after an eased start
	Real Progress(Real t) const {
		const Real u = std::min(std::max(t / twist_time_, Real(0)), Real(1)), a = Real(0.1);
		return u < a ? u * u / (2 * a * (1 - a / 2)) : (u - a / 2) / (1 - a / 2);
	}
	// clamp particle k at time t: turned about the x axis through the mat's
	// middle, the left edge by +half the turns, the right by -half, and moved in
	Vec3 Held(std::size_t k, Real t) const {
		const Vec3 x0 = held_start_[k], axis(1, 0, 0), middle(0, kTwistHeight, 0);
		const Real side = x0.x < 0 ? 1 : -1, e = Progress(t), angle = side * Real(3.14159265358979323846) * kTwistTurns * e;
		const Vec3 r = x0 - middle;
		const Real d = Dot(r, axis);
		const Vec3 w = r - d * axis, c = std::cos(angle) * w + std::sin(angle) * Cross(axis, w);
		return middle + (d + side * kTwistSqueeze * e) * axis + c;
	}
	// the mat into a panel's piece, moved over to its panel
	void Copy(Cloth& to, Real across) const {
		const ParticleData& p = mat_.particles;
		for (std::size_t i = 0; i < p.size(); i++) to.particles.set_position(i, p.x[i] + across, p.y[i], p.z[i]);
	}
	void Labels() {
		panel_labels.clear();
		char buf[64];
		std::snprintf(buf, sizeof(buf), "%.1f turns", double(std::min(Turns(), kTwistFrozenTurns)));
		panel_labels.push_back(buf);
		std::snprintf(buf, sizeof(buf), "%.1f turns", double(Turns()));
		panel_labels.push_back(buf);
	}
	Real twist_time_ = 16;
	Cloth mat_;
	std::vector<std::uint32_t> held_;
	std::vector<Vec3> held_start_;
	IpcSolver ipc_;
	IpcStats stats_;
	std::size_t crossings_ = 0;
	int frames_ = 0;
};


// Meshless FEM's figure 6: see paper_scenes.h. Two bars of phyxels, one
// with Poisson's ratio 0 and one with 0.49, both ends held and pulled apart.
const int kPoissonAcross = 3, kPoissonAlong = 12;		// cells: 4 x 13 x 4 phyxels
// 20 neighbours a phyxel: with the usual 10 on this lattice the bars had modes
// with no energy, and the float, double and JS builds settled in different shapes
const int kPoissonNeighbours = 20;
const Real kPoissonCell = Real(0.1), kPoissonBottom = Real(0.4), kPoissonStretch = Real(1.2), kPoissonTime = 2, kPoissonPanelSpacing = 3;
class MeshlessPoisson : public PaperScene {
public:
	MeshlessPoisson() {
		desc_.nx = kPoissonAcross; desc_.ny = kPoissonAlong; desc_.nz = kPoissonAcross;
		desc_.cell[0] = desc_.cell[1] = desc_.cell[2] = kPoissonCell;
		desc_.origin[0] = -kPoissonCell * kPoissonAcross / 2; desc_.origin[1] = kPoissonBottom; desc_.origin[2] = -kPoissonCell * kPoissonAcross / 2;
		const Cloth block = MakeTetBlock(desc_);
		const Real ratios[2] = { 0, Real(0.49) };
		const char* names[3] = { "undeformed", "Poisson 0", "Poisson 0.49" };
		for (int b = 0; b < 2; b++) {
			body_[b] = block;
			ParticleData& p = body_[b].particles;
			for (int i = 0; i <= kPoissonAcross; i++)
				for (int j = 0; j <= kPoissonAcross; j++)
					for (int k : { 0, kPoissonAlong }) {		// the ends, held
						const std::uint32_t q = TetBlockIndex(desc_, i, j, k);
						body_[b].Pin(q);
						if (b == 0) { held_.push_back(q); held_start_.push_back(Vec3(p.x[q], p.y[q], p.z[q])); }
					}
			MeshlessFem& f = fem_[b];
			f.young = Real(1e5);
			f.poisson = ratios[b];
			f.volume_stiffness = 0;		// Poisson's ratio alone keeps the volume (or not)
			f.damping = Real(2);
			f.mass_damping = Real(4);
			f.Init(p, 1000, kPoissonNeighbours);
			// the step: half the stable one (the bar stiffens as it stretches)
			const Real stable = SemiImplicitStableStep(f.Rates(p));
			substeps_[b] = std::max(1, int(std::ceil(Real(1) / 60 / (Real(0.5) * stable))));
		}
		for (int k = 0; k < 3; k++) {
			pieces.push_back(block);
			labels.push_back(names[k]);
			panel_centres.push_back(Vec3(Real(k) * kPoissonPanelSpacing, 0, 0));
			piece_colors.push_back({ 0.82f, 0.62f, 0.42f });
		}
		Copy();
		warp_and_weft = false;
		panel_look = "studio";
		panel_columns = 3;
		panel_aspect = 0.6f;
		panel_target = Vec3(0, Middle() + Real(0.1), 0);
		distance = 3.2f;
		yaw = 25.0f;
		pitch = 15.0f;
		color_scale = Real(0.5);
	}
	void Step(Real dt) override {
		for (int b = 0; b < 2; b++) {
			ParticleData& p = body_[b].particles;
			const Real h = dt / Real(substeps_[b]);
			for (int s = 0; s < substeps_[b]; s++) {
				const Real e = Ease(time + Real(s + 1) * h);
				for (std::size_t k = 0; k < held_.size(); k++) {		// the ends moved apart about the middle
					const Vec3 x0 = held_start_[k];
					p.set_position(held_[k], x0.x, Middle() + (x0.y - Middle()) * (1 + (kPoissonStretch - 1) * e), x0.z);
				}
				fem_[b].Step(p, Vec3(0, 0, 0), MouseDrag(), h);
			}
		}
		time += dt;
		Copy();
	}
	// the stretch so far (1 at rest)
	Real Stretch() const { return 1 + (kPoissonStretch - 1) * Ease(time); }
	// bar b's width across its middle over its width at rest
	Real Width(int b) const {
		const ParticleData& p = body_[b].particles;
		Real lo = 1e30f, hi = -1e30f;
		for (int i = 0; i <= kPoissonAcross; i++)
			for (int j = 0; j <= kPoissonAcross; j++) {
				const Real x = p.x[TetBlockIndex(desc_, i, j, kPoissonAlong / 2)];
				lo = std::min(lo, x); hi = std::max(hi, x);
			}
		return (hi - lo) / (kPoissonCell * kPoissonAcross);
	}
	// bar b's volume over its volume at rest: the phyxels' mean det J
	Real Volume(int b) const {
		std::vector<MeshlessFem::PhyxelState> states;
		fem_[b].PhyxelStates(body_[b].particles, states);
		Real sum = 0;
		for (const MeshlessFem::PhyxelState& s : states) sum += s.volume_ratio;
		return sum / Real(states.size());
	}
	bool Finite() const {
		for (int b = 0; b < 2; b++) {
			const ParticleData& p = body_[b].particles;
			for (std::size_t i = 0; i < p.size(); i++)
				if (!std::isfinite(p.x[i]) || !std::isfinite(p.y[i]) || !std::isfinite(p.z[i])) return false;
		}
		return true;
	}
	std::string Status() const override {
		char buf[160];
		std::snprintf(buf, sizeof(buf), "stretched %.0f %%; the middle's width: Poisson 0 %.0f %%, 0.49 %.0f %%; volume %.0f %%, %.0f %%", double(100 * Stretch()),
		              double(100 * Width(0)), double(100 * Width(1)), double(100 * Volume(0)), double(100 * Volume(1)));
		return buf;
	}

private:
	static Real Middle() { return kPoissonBottom + kPoissonCell * kPoissonAlong / 2; }
	static Real Ease(Real t) { const Real u = std::min(std::max(t / kPoissonTime, Real(0)), Real(1)); return u * u * (3 - 2 * u); }
	// the pieces: the block at rest, then the two bars, each over in its panel
	void Copy() {
		for (int k = 1; k < 3; k++) {
			const ParticleData& from = body_[k - 1].particles;
			ParticleData& to = pieces[std::size_t(k)].particles;
			for (std::size_t i = 0; i < from.size(); i++) to.set_position(i, from.x[i] + Real(k) * kPoissonPanelSpacing, from.y[i], from.z[i]);
		}
		panel_labels.clear();
		char buf[64];
		panel_labels.push_back("undeformed");
		for (int b = 0; b < 2; b++) {
			std::snprintf(buf, sizeof(buf), "Poisson %s: volume %.0f %%", b == 0 ? "0" : "0.49", double(100 * Volume(b)));
			panel_labels.push_back(buf);
		}
	}
	TetBlockDesc desc_;
	Cloth body_[2];
	MeshlessFem fem_[2];
	int substeps_[2] = { 1, 1 };
	std::vector<std::uint32_t> held_;
	std::vector<Vec3> held_start_;
};

}	// namespace

Real SagBelowHeld(const Cloth& cloth) { return Sag(cloth); }

std::unique_ptr<PaperScene> MakePaperScene(int id, PaperIntegrator integrator, int resolution) {
	switch (id) {
	case kEsicPatches: return std::unique_ptr<PaperScene>(new EsicPatches());
	case kProvotSheets: return std::unique_ptr<PaperScene>(new ProvotSheets(integrator));
	case kProvotFlags: return std::unique_ptr<PaperScene>(new ProvotFlags(integrator));
	case kXpbdIterations: return std::unique_ptr<PaperScene>(new XpbdIterations(resolution));
	case kBaraffTable: return std::unique_ptr<PaperScene>(new BaraffScene(false));
	case kBaraffCylinder: return std::unique_ptr<PaperScene>(new BaraffScene(true));
	case kImexPostures: return std::unique_ptr<PaperScene>(new ImexPostures());
	case kSbdStrains: return std::unique_ptr<PaperScene>(new SbdStrains());
	case kPdIterations: return std::unique_ptr<PaperScene>(new PdIterations());
	case kPdMeshes: return std::unique_ptr<PaperScene>(new PdMeshes());
	case kVbdRibbons: return std::unique_ptr<PaperScene>(new VbdRibbons());
	case kAvbdFlag: return std::unique_ptr<PaperScene>(new AvbdFlag());
	case kMeshlessSleeve: return std::unique_ptr<PaperScene>(new MeshlessSleeve());
	case kOgcLayers: return std::unique_ptr<PaperScene>(new OgcLayers(resolution));
	case kIpcTwist: return std::unique_ptr<PaperScene>(new IpcTwist(resolution));
	case kMeshlessPoisson: return std::unique_ptr<PaperScene>(new MeshlessPoisson());
	default: return nullptr;
	}
}

}	// namespace opencloth
