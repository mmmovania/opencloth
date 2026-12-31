// Last modified: 31 December 2026
// test_paper_scenes: the scenes after the papers' figures (#97).
//   * ESIC's figure 1 patch: 17 x 17 particles pinned at the two top
//     corners, 1 m apart; every structural edge starts at about l (1 + e)
//     (the top row's edges are chords of its bow, within 1 %)
//   * ESIC figure 1: each patch stays at its permissible strain (fast
//     projection's strain_limit), the 10 % patch reaches it, and the patches
//     hang lower the more they may stretch
//   * Provot figures 2 and 4, with each integrator: the elastic sheet's
//     corner springs stretch by more than 50 % (the super-elastic effect);
//     the critical deformation rate keeps the others under 15 %
//   * Provot figure 6: both flags finite in the wind, the semi-rigid one
//     under 12 %
//   * XPBD figure 6: PBD's cloth hangs less low with more iterations, XPBD's
//     the same to 5 cm
//   * Baraff and Witkin figures 1 and 2: the cloth rests on the table's top,
//     centred, not through the floor; the cylinder's top catches the
//     sheet; both under 15 % and outside the solids
//   * the irregular sheet (opencloth/delaunay.h): Delaunay (no point inside
//     a triangle's circumcircle), covering the square, 425 points and 752
//     triangles as web/app/core.js makes them, every particle with mass
//     and, for other spacings and seeds (fine sides round a coarse inside
//     too), a whole triangulation: 2 n - h - 2 triangles covering the square
//   * PD's rows in reverse Cuthill-McKee order on a Delaunay sheet: a band
//     under 60 (the particles' own order: about 420)
//   * PD figure 4: PBD's cloth hangs higher with more iterations, PD's the
//     same to 2 cm; figure 5: the four meshes sag alike, to 3 cm
//   * SBD figure 3: the low-shear cloth shears and the low x-stretch cloth
//     stretches along x, the stiff one does neither
//   * IMEX figure 7: finite at every stiffness (1,000 N/m in one step of
//     1/60 s), the stiffer the less stretched; the stiffest hangs as a flat
//     diamond, the softest folds
//   * the mouse: a grabbed particle is moved to a target in reach, held back
//     from one out of reach with the patch within its strain, and released
//
// Prints each failed check; returns 1 if any failed.
#include "opencloth/ccd.h"
#include "opencloth/delaunay.h"
#include "opencloth/paper_scenes.h"
#include "opencloth/pd.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <vector>

using namespace opencloth;

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond); failures++; } } while (0)

static void Run(PaperScene& s, Real seconds) {
	for (int f = 0; f < int(seconds * 60); f++) s.Step(Real(1) / 60);
}

static bool Finite(const Cloth& c) {
	const ParticleData& p = c.particles;
	for (std::size_t i = 0; i < p.size(); i++)
		if (!std::isfinite(p.x[i]) || !std::isfinite(p.y[i]) || !std::isfinite(p.z[i])) return false;
	return true;
}

static Real Lowest(const Cloth& c) {
	Real low = c.particles.y[0];
	for (std::size_t i = 0; i < c.particles.size(); i++) low = std::fmin(low, c.particles.y[i]);
	return low;
}

static void TestBuilders() {
	const Cloth sheet = MakeHangingSheet(Vec3(0, 2, 0), 1, 8, 200);
	CHECK(sheet.num_particles() == 81);
	CHECK(sheet.IsPinned(0) && sheet.IsPinned(8) && !sheet.IsPinned(80) && sheet.pinned.size() == 2);
	const Cloth flag = MakeFlag(Vec3(0, 3, 0), Real(1.5), 1, 6, 4, 200);
	CHECK(flag.pinned.size() == 5 && flag.IsPinned(0) && flag.IsPinned(28) && !flag.IsPinned(6));
	CHECK(std::fabs(flag.particles.y[28] - 2) < Real(1e-5));
	for (Real e : { Real(0.1), Real(0.01) }) {
		const Cloth patch = MakeEsicPatch(Vec3(0, 2, 0), 16, 250, e, 1);
		CHECK(patch.num_particles() == 289 && patch.pinned.size() == 2 && patch.IsPinned(0) && patch.IsPinned(16));
		CHECK(std::fabs(patch.particles.distance(0, 16) - 1) < Real(1e-4));
		for (std::size_t k = 0; k < patch.num_edges(); k++)
			if (patch.edge_kind[k] == EdgeKind::Structural) {
				const ParticleData& p = patch.particles;
				const Real s = p.distance(patch.edges[2 * k], patch.edges[2 * k + 1]) / patch.edge_rest[k] - 1;
				if (std::fabs(s - e) > Real(0.01)) { std::printf("edge %zu: strain %g\n", k, double(s)); CHECK(std::fabs(s - e) <= Real(0.01)); break; }
			}
	}
}

static void TestEsic() {
	std::unique_ptr<PaperScene> s = MakePaperScene(kEsicPatches);
	Run(*s, 3);
	const Real e[3] = { Real(0.1), Real(0.01), Real(0.001) };
	for (int k = 0; k < 3; k++) {
		const Real m = MaxStructuralStretch(s->pieces[std::size_t(k)]);
		CHECK(Finite(s->pieces[std::size_t(k)]));
		CHECK(m < Real(1.2) * e[k] + Real(0.002));
	}
	CHECK(MaxStructuralStretch(s->pieces[0]) > Real(0.08));
	CHECK(Lowest(s->pieces[0]) < Lowest(s->pieces[1]) - Real(0.1));
	CHECK(Lowest(s->pieces[1]) < Lowest(s->pieces[2]));
}

// the mouse: a grabbed particle is made heavy and moved towards the target
// at max_grab_speed; one the cloth cannot reach is held back, the patch
// within its strain; released, it is as light as before
static void TestGrab() {
	std::unique_ptr<PaperScene> s = MakePaperScene(kEsicPatches);
	Run(*s, 1);
	Cloth& patch = s->pieces[1];
	ParticleData& p = patch.particles;
	const std::size_t corner = patch.num_particles() - 1;		// a bottom corner
	const Real light = p.inv_mass[corner];
	const Vec3 start(p.x[corner], p.y[corner], p.z[corner]);
	const Vec3 reach = start + Vec3(-Real(0.3), Real(0.3), Real(0.2)), far = start + Vec3(Real(0.5), 0, Real(1.0));
	for (int f = 0; f < 60; f++) {
		s->Grab(1, int(corner), reach);
		s->Step(Real(1) / 60);
	}
	CHECK(p.inv_mass[corner] < light / 100);
	CHECK(Length(Vec3(p.x[corner], p.y[corner], p.z[corner]) - reach) < Real(0.02));
	for (int f = 0; f < 60; f++) {		// beyond the cloth's reach from the other corner
		s->Grab(1, int(corner), far);
		s->Step(Real(1) / 60);
	}
	CHECK(Length(Vec3(p.x[corner], p.y[corner], p.z[corner]) - far) > Real(0.1));
	CHECK(MaxStructuralStretch(patch) < Real(0.015));
	s->Release();
	CHECK(p.inv_mass[corner] == light && patch.pinned.size() == 2);
	Run(*s, 1);
	CHECK(Finite(patch));
	CHECK(MaxStructuralStretch(patch) < Real(0.015));
}

static void TestProvot() {
	for (PaperIntegrator in : { PaperIntegrator::kExplicitEuler, PaperIntegrator::kSemiImplicitEuler, PaperIntegrator::kVerlet }) {
		std::unique_ptr<PaperScene> s = MakePaperScene(kProvotSheets, in);
		Run(*s, 5);
		for (const Cloth& c : s->pieces) CHECK(Finite(c));
		CHECK(MaxStructuralStretch(s->pieces[0]) > Real(0.5));
		CHECK(MaxStructuralStretch(s->pieces[1]) < Real(0.15));
		CHECK(MaxStructuralStretch(s->pieces[2]) < Real(0.15));
	}
	std::unique_ptr<PaperScene> flags = MakePaperScene(kProvotFlags);
	Run(*flags, 3);
	for (const Cloth& c : flags->pieces) CHECK(Finite(c));
	CHECK(MaxStructuralStretch(flags->pieces[1]) < Real(0.12));
	CHECK(MaxStructuralStretch(flags->pieces[0]) > MaxStructuralStretch(flags->pieces[1]));
}

static void TestXpbd() {
	// the resolutions: 21 x 21 by default; 64 x 64 made, and a few steps finite
	std::unique_ptr<PaperScene> fine = MakePaperScene(kXpbdIterations, PaperIntegrator::kExplicitEuler, 64);
	CHECK(fine->resolution == 64 && fine->pieces[0].num_particles() == 64 * 64 && fine->resolutions.size() == 3);
	Run(*fine, Real(0.2));
	for (const Cloth& c : fine->pieces) CHECK(Finite(c));
	// at 32 x 32, PBD's rows sag as at 21 (its stiffness per iteration for each)
	std::unique_ptr<PaperScene> mid = MakePaperScene(kXpbdIterations, PaperIntegrator::kExplicitEuler, 32);
	CHECK(mid->resolution == 32 && mid->pieces[0].num_particles() == 32 * 32);
	Run(*mid, 3);
	std::unique_ptr<PaperScene> s = MakePaperScene(kXpbdIterations);
	CHECK(s->resolution == 21 && s->pieces[0].num_particles() == 21 * 21);
	Run(*s, 3);
	for (int k = 0; k < 4; k++)
		CHECK(std::fabs(Lowest(mid->pieces[std::size_t(k)]) - Lowest(s->pieces[std::size_t(k)])) < Real(0.03));
	Real drop[8];
	for (int k = 0; k < 8; k++) {
		CHECK(Finite(s->pieces[std::size_t(k)]));
		drop[k] = Real(1.9) - Lowest(s->pieces[std::size_t(k)]);		// below the rods
	}
	CHECK(drop[0] > drop[1] && drop[1] > drop[2] && drop[2] > drop[3]);
	CHECK(drop[0] - drop[3] > Real(0.15));
	CHECK(std::fabs(drop[4] - drop[7]) < Real(0.05));
}

// Baraff and Witkin's figures: the cloth comes to rest on the table, its
// not through the floor; the sheet is caught by the cylinder's top; neither
// overstretches nor ends inside a solid
static bool InsideSolid(const PaperScene& s, Real x, Real y, Real z) {
	for (const PaperScene::Solid& c : s.solids) {
		const Real dx = x - c.base.x, dz = z - c.base.z;
		if (std::sqrt(dx * dx + dz * dz) < c.radius - c.rounding && y > c.base.y + c.rounding && y < c.base.y + c.height - c.rounding) return true;
	}
	return false;
}
static void TestBaraff() {
	std::unique_ptr<PaperScene> table = MakePaperScene(kBaraffTable);
	Run(*table, 3);
	const ParticleData& p = table->pieces[0].particles;
	CHECK(Finite(table->pieces[0]));
	CHECK(MaxStructuralStretch(table->pieces[0]) < Real(0.15));
	CHECK(Lowest(table->pieces[0]) > 0);		// on the floor at most
	const std::size_t middle = p.size() / 2;
	const Real top = table->solids[0].base.y + table->solids[0].height;
	CHECK(p.y[middle] > top && p.y[middle] < top + Real(0.05));		// on the table's top
	CHECK(std::fabs(p.x[middle]) < Real(0.05) && std::fabs(p.z[middle]) < Real(0.05));
	std::unique_ptr<PaperScene> cylinder = MakePaperScene(kBaraffCylinder);
	Run(*cylinder, 3);
	const ParticleData& q = cylinder->pieces[0].particles;
	CHECK(Finite(cylinder->pieces[0]));
	CHECK(MaxStructuralStretch(cylinder->pieces[0]) < Real(0.15));
	const PaperScene::Solid& c = cylinder->solids[0];
	int on_top = 0, inside = 0;
	for (std::size_t i = 0; i < q.size(); i++) {
		const Real dx = q.x[i] - c.base.x, dz = q.z[i] - c.base.z;
		if (std::sqrt(dx * dx + dz * dz) < c.radius - c.rounding && std::fabs(q.y[i] - (c.base.y + c.height)) < Real(0.03)) on_top++;
		if (InsideSolid(*cylinder, q.x[i], q.y[i], q.z[i])) inside++;
	}
	CHECK(on_top > 20);
	CHECK(inside == 0);
}

static Real Width(const Cloth& c) {
	Real lo = c.particles.x[0], hi = lo;
	for (std::size_t i = 0; i < c.particles.size(); i++) { lo = std::min(lo, c.particles.x[i]); hi = std::max(hi, c.particles.x[i]); }
	return hi - lo;
}
static void TestImex() {
	std::unique_ptr<PaperScene> s = MakePaperScene(kImexPostures);
	Run(*s, 8);
	Real stretch[4];
	for (int k = 0; k < 4; k++) {
		CHECK(Finite(s->pieces[std::size_t(k)]));
		stretch[k] = MaxStructuralStretch(s->pieces[std::size_t(k)]);
	}
	CHECK(stretch[0] > stretch[1] && stretch[1] > stretch[2] && stretch[2] > stretch[3]);
	CHECK(stretch[0] < Real(0.2) && stretch[3] < Real(0.02));
	CHECK(Width(s->pieces[3]) > Real(1.35));		// the diamond's width, 1.41 m
	CHECK(Width(s->pieces[0]) < Real(1.0));
}

static void TestDelaunay() {
	const DelaunaySheetDesc d;
	const std::vector<double> pts = DelaunaySheetPoints(d);
	const std::vector<std::uint32_t> tri = DelaunayTriangulate(pts);
	const std::size_t n = pts.size() / 2;
	CHECK(n == 425 && tri.size() / 3 == 752);		// as web/app/core.js's
	double area = 0;
	int inside = 0;
	for (std::size_t t = 0; t < tri.size() / 3; t++) {
		const std::uint32_t a = tri[3 * t], b = tri[3 * t + 1], c = tri[3 * t + 2];
		const double ax = pts[2 * a], ay = pts[2 * a + 1], bx = pts[2 * b], by = pts[2 * b + 1], cx = pts[2 * c], cy = pts[2 * c + 1];
		const double twice = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
		CHECK(twice > 0);		// counterclockwise, not degenerate
		area += twice / 2;
		const double dd = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by));
		const double a2 = ax * ax + ay * ay, b2 = bx * bx + by * by, c2 = cx * cx + cy * cy;
		const double ox = (a2 * (by - cy) + b2 * (cy - ay) + c2 * (ay - by)) / dd, oy = (a2 * (cx - bx) + b2 * (ax - cx) + c2 * (bx - ax)) / dd;
		const double r2 = (ax - ox) * (ax - ox) + (ay - oy) * (ay - oy);
		for (std::size_t i = 0; i < n; i++)
			if (i != a && i != b && i != c && (pts[2 * i] - ox) * (pts[2 * i] - ox) + (pts[2 * i + 1] - oy) * (pts[2 * i + 1] - oy) < r2 * (1 - 1e-9)) inside++;
	}
	CHECK(inside == 0);
	CHECK(std::fabs(area - 1) < 1e-9);
	const Cloth cloth = MakeDelaunaySheet(d);
	CHECK(cloth.num_particles() == n && cloth.num_triangles() == tri.size() / 3 && cloth.num_bending() > n);
	for (std::size_t i = 0; i < n; i++) CHECK(cloth.particles.mass[i] > 0);
}

static void TestDelaunayRobust() {
	const double spacing[5] = { 1.0 / 25, 1.0 / 18, 1.0 / 13, 1.0 / 5, 1.0 / 40 }, sides[5] = { 0, 0, 0, 1.0 / 30, 0 };
	for (int k = 0; k < 5; k++)
		for (std::uint32_t seed = 1; seed <= 3; seed++) {
			DelaunaySheetDesc d;
			d.spacing = spacing[k];
			d.boundary_spacing = sides[k];
			d.seed = seed;
			const std::vector<double> pts = DelaunaySheetPoints(d);
			const std::vector<std::uint32_t> tri = DelaunayTriangulate(pts);
			const std::size_t n = pts.size() / 2;
			std::size_t hull = 0;		// the points on the sides
			for (std::size_t i = 0; i < n; i++)
				if (pts[2 * i] == 0 || pts[2 * i] == 1 || pts[2 * i + 1] == 0 || pts[2 * i + 1] == 1) hull++;
			double area = 0;
			for (std::size_t t = 0; t < tri.size() / 3; t++) {
				const std::uint32_t a = tri[3 * t], b = tri[3 * t + 1], c = tri[3 * t + 2];
				area += 0.5 * ((pts[2 * b] - pts[2 * a]) * (pts[2 * c + 1] - pts[2 * a + 1]) - (pts[2 * b + 1] - pts[2 * a + 1]) * (pts[2 * c] - pts[2 * a]));
			}
			CHECK(tri.size() / 3 == 2 * n - hull - 2);
			CHECK(std::fabs(area - 1) < 1e-9);
		}
	// PD's rows on a Delaunay sheet: reordered to a narrow band
	Cloth sheet = MakeDelaunaySheet(DelaunaySheetDesc());
	sheet.Pin(0);
	PdSolver pd;
	pd.AddTriangles(sheet, 100);
	CHECK(pd.Predict(sheet.particles, Real(1) / 60));
	CHECK(pd.MatrixBandwidth() < 60);
}

static void TestPd() {
	std::unique_ptr<PaperScene> s = MakePaperScene(kPdIterations);
	Run(*s, 4);
	Real sag[8];
	for (int k = 0; k < 8; k++) {
		CHECK(Finite(s->pieces[std::size_t(k)]));
		sag[k] = SagBelowHeld(s->pieces[std::size_t(k)]);
	}
	CHECK(sag[0] > sag[1] && sag[1] > sag[2] && sag[2] > sag[3]);
	CHECK(sag[0] - sag[3] > Real(0.5));
	for (int k = 5; k < 8; k++) CHECK(std::fabs(sag[k] - sag[4]) < Real(0.02));
	std::unique_ptr<PaperScene> m = MakePaperScene(kPdMeshes);
	Run(*m, 3);
	for (int k = 0; k < 4; k++) {
		CHECK(Finite(m->pieces[std::size_t(k)]));
		CHECK(std::fabs(SagBelowHeld(m->pieces[std::size_t(k)]) - SagBelowHeld(m->pieces[0])) < Real(0.03));
	}
	CHECK(SagBelowHeld(m->pieces[0]) > Real(0.25));
}

static void TestSbd() {
	std::unique_ptr<PaperScene> rest = MakePaperScene(kSbdStrains), s = MakePaperScene(kSbdStrains);
	Run(*s, 4);
	SheetStrain m[3];
	for (int k = 0; k < 3; k++) {
		CHECK(Finite(s->pieces[std::size_t(k)]));
		m[k] = MeanSheetStrain(rest->pieces[std::size_t(k)], s->pieces[std::size_t(k)]);
	}
	CHECK(m[0].shear < Real(0.05) && m[0].stretch_x < Real(1.02));		// stiff in every mode
	CHECK(m[1].shear > Real(0.1));										// low shear: it shears
	CHECK(m[2].stretch_x > Real(1.05) && m[2].shear < Real(0.05));		// low x-stretch: it stretches along x
}

// VBD's figure 2 with two ribbons: three turns in 6 s, no crossings at any
// time, the ribbons coiled round the axis in the middle
static void TestVbdRibbons() {
	std::unique_ptr<PaperScene> s = MakePaperScene(kVbdRibbons);
	CHECK(s->pieces.size() == 2 && s->piece_colors.size() == 2);
	Cloth both = s->pieces[0];
	both.Append(s->pieces[1]);
	const CollisionMesh mesh = MakeCollisionMesh(both);
	std::size_t most = 0;
	for (int second = 0; second < 7; second++) {
		Run(*s, 1);
		both.particles = s->pieces[0].particles;
		ParticleData& p = both.particles;
		const ParticleData& b = s->pieces[1].particles;
		for (std::size_t i = 0; i < b.size(); i++) { p.x.push_back(b.x[i]); p.y.push_back(b.y[i]); p.z.push_back(b.z[i]); }
		most = std::max(most, CountIntersections(mesh, Points{ p.x.data(), p.y.data(), p.z.data() }));
		CHECK(Finite(s->pieces[0]) && Finite(s->pieces[1]));
	}
	CHECK(most == 0);
	CHECK(s->Status().find("3.00 turns") != std::string::npos);
	// coiled into a rope: the middle columns of both ribbons (15 cm across
	// when flat) drawn in to well under that
	std::vector<Vec3> middle;
	for (int k = 0; k < 2; k++) {
		const ParticleData& p = s->pieces[std::size_t(k)].particles;
		for (int j = 0; j <= 6; j++) {
			const std::size_t i = std::size_t(j * 41 + 20);
			middle.push_back(Vec3(p.x[i], p.y[i], p.z[i]));
		}
	}
	Real across = 0;
	for (const Vec3& a : middle)
		for (const Vec3& b : middle) across = std::max(across, Length(a - b));
	CHECK(across < Real(0.12));
	std::printf("VBD ribbons: the middle %.2f cm across, %d crossings at most\n", double(100 * across), int(most));
}

// AVBD's figure 5 (the flags, no pole): AVBD at 20 iterations holds its
// corners on their points to under a millimetre and stretches least; at 5
// it holds them less well
static void TestAvbdFlag() {
	std::unique_ptr<PaperScene> s = MakePaperScene(kAvbdFlag);
	CHECK(s->pieces.size() == 3 && s->uvs.size() == 3 && s->fabric == "emblem" && s->panel_labels.size() == 3);
	Run(*s, Real(1.5));
	for (const Cloth& c : s->pieces) CHECK(Finite(c));
	const std::string status = s->Status();
	std::printf("AVBD flag: %s\n", status.c_str());
	// "AVBD, 20 iterations: attachments X mm"
	auto gap = [&](const char* name) {
		const std::size_t at = status.find(name);
		return at == std::string::npos ? Real(1e9) : Real(std::atof(status.c_str() + status.find("attachments ", at) + 12));
	};
	CHECK(gap("AVBD, 20 iterations") < Real(1.0));
	CHECK(gap("AVBD, 5 iterations") > gap("AVBD, 20 iterations"));
	CHECK(MaxStructuralStretch(s->pieces[2]) < MaxStructuralStretch(s->pieces[1]));
}

// the meshless sleeve: the rims turned half a turn each, the sleeve
// twisted into an hourglass, finite
static void TestMeshlessSleeve() {
	std::unique_ptr<PaperScene> s = MakePaperScene(kMeshlessSleeve);
	CHECK(s->pieces.size() == 2 && s->fabric == "tartan");
	Run(*s, 5);
	for (const Cloth& c : s->pieces) CHECK(Finite(c));
	const std::string status = s->Status();
	std::printf("meshless sleeve: %s\n", status.c_str());
	CHECK(status.find("rims turned 180 degrees") != std::string::npos);
	const std::size_t at = status.find("waist ");
	CHECK(at != std::string::npos && std::atof(status.c_str() + at + 6) < 60);
}

// OGC's figure 10: the 10 layers fall onto the cylinder and start to slide
// off with no crossings at any time; 50 layers made
static void TestOgcLayers() {
	std::unique_ptr<PaperScene> fifty = MakePaperScene(kOgcLayers, PaperIntegrator::kExplicitEuler, 50);
	CHECK(fifty->resolution == 50 && fifty->pieces.size() == 50 && fifty->resolution_unit == "layers");
	std::unique_ptr<PaperScene> s = MakePaperScene(kOgcLayers);
	CHECK(s->resolution == 10 && s->pieces.size() == 10 && s->solids.size() == 1 && s->solids[0].lying);
	for (int k = 0; k < 4; k++) {		// 2 s, the crossings counted every half second
		Run(*s, Real(0.5));
		CHECK(s->Status().find(" 0 crossings") != std::string::npos);
	}
	for (const Cloth& c : s->pieces) CHECK(Finite(c));
	const std::string status = s->Status();
	std::printf("OGC layers: %s\n", status.c_str());
	const std::size_t at = status.find("crossings, ");
	CHECK(at != std::string::npos && std::atof(status.c_str() + at + 11) > 10);		// some on the floor
}

// IPC's figure 14: 3 s of the 16 s twist (1.2 turns): no crossings every
// half second, and the mat's middle drawn in towards the axis as it coils
// (it starts 0.3 m out at its edges). The 40 s twist made.
static void TestIpcTwist() {
	CHECK(MakePaperScene(kIpcTwist, PaperIntegrator::kExplicitEuler, 40)->resolution == 40);
	std::unique_ptr<PaperScene> s = MakePaperScene(kIpcTwist);
	CHECK(s->resolution == 16 && s->pieces.size() == 2 && s->resolution_unit == "s");
	for (int k = 0; k < 6; k++) {
		Run(*s, Real(0.5));
		CHECK(s->Status().find(" 0 crossings") != std::string::npos);
	}
	for (const Cloth& c : s->pieces) CHECK(Finite(c));
	// the middle column of the live mat (31 x 19 particles): its farthest from the axis (y 0.8, z 0)
	const ParticleData& p = s->pieces[1].particles;
	Real out = 0;
	for (std::size_t j = 0; j < 19; j++) {
		const std::size_t i = j * 31 + 15;
		out = std::max(out, std::hypot(p.y[i] - Real(0.8), p.z[i]));
	}
	std::printf("IPC twist: %s, the middle %.3f m from the axis\n", s->Status().c_str(), double(out));
	CHECK(out < Real(0.25));
}

// Meshless FEM's figure 6: stretched to 1.2 times, the bar with Poisson's
// ratio 0.49 narrows in the middle and keeps most of its volume; with 0 it
// keeps its width and gains volume
static void TestMeshlessPoisson() {
	std::unique_ptr<PaperScene> s = MakePaperScene(kMeshlessPoisson);
	CHECK(s->pieces.size() == 3);
	Run(*s, Real(3));
	for (const Cloth& c : s->pieces) CHECK(Finite(c));
	const std::string status = s->Status();
	std::printf("Meshless FEM Poisson: %s\n", status.c_str());
	double stretched = 0, w0 = 0, w49 = 0, v0 = 0, v49 = 0;
	CHECK(std::sscanf(status.c_str(), "stretched %lf %%; the middle's width: Poisson 0 %lf %%, 0.49 %lf %%; volume %lf %%, %lf %%", &stretched, &w0, &w49, &v0, &v49) == 5);
	CHECK(stretched > 119 && stretched < 121);
	CHECK(w0 > 97 && w49 < 90);
	CHECK(v0 > 110 && v49 > 88 && v49 < 100);
}

int main() {
	TestBuilders();
	TestEsic();
	TestGrab();
	TestProvot();
	TestXpbd();
	TestBaraff();
	TestImex();
	TestDelaunay();
	TestSbd();
	TestDelaunayRobust();
	TestPd();
	TestVbdRibbons();
	TestAvbdFlag();
	TestMeshlessSleeve();
	TestOgcLayers();
	TestIpcTwist();
	TestMeshlessPoisson();
	if (failures) std::printf("%d check(s) failed\n", failures);
	else std::printf("all paper scene checks passed\n");
	return failures ? 1 : 0;
}
