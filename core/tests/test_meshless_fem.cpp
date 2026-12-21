// Last modified: 21 December 2026
// test_meshless_fem: meshless finite elements (#58).
//   * NearestNeighbours: the k nearest, nearest first, ties by index
//   * at rest, and after a rigid rotation and translation, the phyxels have
//     no strain and stay where they are; their volumes add up to the masses
//     over the density
//   * moving least squares reproduces a linear displacement: a uniform
//     stretch gives every phyxel its J, strain and von Mises stress
//   * the forces turn with the body: a squeezed block turned rigidly moves
//     as the unturned one turned (the volume force uses cof J; the 0.1 demo's
//     transpose of it does not)
//   * the 0.1 demo's block (E 1.5 MPa, 250 phyxels) against
//     OpenCloth_MeshlessFEM after one second: with the demo's neighbour lists,
//     within 0.1 mm. With the core's (ties by index) it picks other
//     neighbours among those at the same distance, and sags within 6 cm of it.
//   * the app's beam with its masses scaled to its weight: it settles, with
//     no NaNs, and the scaling does not change its sag
//   * Rates() gives the stable step: for soft, stiff and nearly
//     incompressible beams, leapfrog at the substeps it asks for stays
//     stable for 2 s, and at two thirds of them it blows up (the estimate
//     is neither too optimistic nor needlessly cautious)
//
// Prints each failed check; returns 1 if any failed.
#include "opencloth/meshless_fem.h"
#include "opencloth/energy.h"
#include "opencloth/tet_mesh.h"
#include "reference_0_1.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

using namespace opencloth;

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond); failures++; } } while (0)

#ifdef OPENCLOTH_FLOAT
const Real kEps = Real(1e-4);
#else
const Real kEps = Real(1e-9);
#endif

static Vec3 Pos(const ParticleData& p, std::size_t i) { return Vec3(p.x[i], p.y[i], p.z[i]); }
static Real MaxAbs(const Mat3& m) {
	Real a = 0;
	for (int c = 0; c < 3; c++) a = std::fmax(a, std::fmax(std::fabs(m.c[c].x), std::fmax(std::fabs(m.c[c].y), std::fabs(m.c[c].z))));
	return a;
}

// the 0.1 demo's block: 10 x 5 x 5 phyxels over 4 x 1 x 1 m, its x = 0 end held
static ParticleData DemoBlock() {
	ParticleData p;
	p.resize(250);
	std::size_t n = 0;
	for (int k = 0; k < 5; k++)
		for (int j = 0; j < 5; j++)
			for (int i = 0; i < 10; i++, n++) {
				// as the demo computes them, in float
				const float x = float(i) / 9 * 4, y = ((float(j) / 4) * 2 - 1) * 0.5f + 4, z = ((float(k) / 4) * 2 - 1) * 0.5f;
				p.set_position(n, x, y, z);
				p.set_velocity(n, 0, 0, 0);
				p.set_mass(n, 1);
				if (x == 0) p.inv_mass[n] = 0;
			}
	return p;
}
static void DemoSettings(MeshlessFem& f) {
	f.young = Real(1.5e6);
	f.poisson = Real(0.4);
	f.volume_stiffness = 100;
	f.damping = 500;
	f.mass_damping = 0;
}
static void RunDemo(MeshlessFem& f, ParticleData& p) {
	const MouseDrag mouse;
	for (int s = 0; s < 600; s++) f.Step(p, Vec3(0, Real(-9.81), 0), mouse, Real(1.0) / 600);
}

static void TestNeighbours() {
	ParticleData p;
	p.resize(5);
	const Real xs[5] = { 0, 1, 3, 4, Real(1.5) };
	for (int i = 0; i < 5; i++) p.set_position(std::size_t(i), xs[i], 0, 0);
	const auto nb = NearestNeighbours(p, 2);
	CHECK(nb.size() == 5);
	CHECK(nb[0].size() == 2 && nb[0][0] == 1 && nb[0][1] == 4);
	CHECK(nb[2].size() == 2 && nb[2][0] == 3 && nb[2][1] == 4);		// 4 at 1.5, 1 at 2
	// 0 and 2 are both 1.5 from 4: by index
	const auto nb3 = NearestNeighbours(p, 3);
	CHECK(nb3[4].size() == 3 && nb3[4][0] == 1 && nb3[4][1] == 0 && nb3[4][2] == 2);
	CHECK(NearestNeighbours(p, 10)[0].size() == 4);		// all the others
}

static void TestRestAndRigid() {
	ParticleData p = DemoBlock();
	for (std::size_t i = 0; i < p.size(); i++) p.inv_mass[i] = p.mass[i] = 0;	// all fixed: Init keeps them fixed
	MeshlessFem f;
	DemoSettings(f);
	f.Init(p, 1000);
	CHECK(f.NumPhyxels() == 250);
	Real mass = 0, volume = 0;
	for (std::size_t i = 0; i < p.size(); i++) {
		mass += p.mass[i];
		volume += f.Volume(i);
		CHECK(p.inv_mass[i] == 0);
	}
	CHECK(std::fabs(mass - Real(reference_0_1::kMeshlessTotalMass)) < Real(0.005) * mass);	// other neighbours (TestDemo)
	CHECK(std::fabs(volume * 1000 / mass - 1) < Real(0.1));		// the density estimate is near rho

	// free them; at rest nothing moves
	ParticleData q = DemoBlock();
	MeshlessFem g;
	DemoSettings(g);
	g.Init(q, 1000);
	const ParticleData rest = q;
	const MouseDrag mouse;
	for (int s = 0; s < 10; s++) g.Step(q, Vec3(0, 0, 0), mouse, Real(1.0) / 600);
	Real moved = 0;
	for (std::size_t i = 0; i < q.size(); i++) moved = std::fmax(moved, Length(Pos(q, i) - Pos(rest, i)));
	CHECK(moved < kEps);
	std::vector<MeshlessFem::PhyxelState> st;
	g.PhyxelStates(q, st);
	for (const auto& s : st) {
		CHECK(MaxAbs(s.jacobian - Mat3(Real(1.0))) < kEps);
		CHECK(s.strain < kEps && s.stress < kEps * g.young && std::fabs(s.volume_ratio - 1) < kEps && s.angle < kEps * 100);
	}

	// turned 30 degrees about (1, 2, 3) and moved: no strain, and with all
	// particles free (no gravity) it stays put
	const Real angle = Real(0.5235987755982988);
	Vec3 axis = Normalize(Vec3(1, 2, 3));
	const Real c = std::cos(angle), s = std::sin(angle);
	const Mat3 k(Vec3(0, axis.z, -axis.y), Vec3(-axis.z, 0, axis.x), Vec3(axis.y, -axis.x, 0));
	const Mat3 r = Mat3(Real(1.0)) + s * k + (1 - c) * (k * k);
	for (std::size_t i = 0; i < q.size(); i++) {
		const Vec3 x = r * Pos(rest, i) + Vec3(1, -2, Real(0.5));
		q.set_position(i, x.x, x.y, x.z);
		q.inv_mass[i] = 1 / q.mass[i];
	}
	g.PhyxelStates(q, st);
	for (const auto& e : st) {
		CHECK(MaxAbs(e.jacobian - r) < kEps * 10);
		CHECK(MaxAbs(e.rotation - r) < kEps * 10);
		CHECK(e.strain < kEps * 10 && std::fabs(e.volume_ratio - 1) < kEps * 10);
		CHECK(std::fabs(e.angle - angle) < Real(1e-3));
	}
	const ParticleData turned = q;
	for (int n = 0; n < 10; n++) g.Step(q, Vec3(0, 0, 0), mouse, Real(1.0) / 600);
	moved = 0;
	for (std::size_t i = 0; i < q.size(); i++) moved = std::fmax(moved, Length(Pos(q, i) - Pos(turned, i)));
	if (!(moved < kEps * 10)) std::printf("rigid motion: moved %g\n", double(moved));
	CHECK(moved < kEps * 10);
}

// x -> (1 + e) x: J = diag(1 + e, 1, 1) at every phyxel, the boundary ones too
static void TestStretch() {
	ParticleData p = DemoBlock();
	MeshlessFem f;
	DemoSettings(f);
	f.Init(p, 1000);
	const Real e = Real(0.01);
	for (std::size_t i = 0; i < p.size(); i++) p.x[i] *= 1 + e;
	std::vector<MeshlessFem::PhyxelState> st;
	f.PhyxelStates(p, st);
	const Real g = (1 + e) * (1 + e) - 1;		// J^T J - I's xx entry
	const Real d15 = f.young / (1 + f.poisson) / (1 - 2 * f.poisson);
	const Real sxx = (1 - f.poisson) * d15 * g, syy = f.poisson * d15 * g;		// syy = szz
	const Real von_mises = std::fabs(sxx - syy);
	for (const auto& s : st) {
		CHECK(MaxAbs(s.jacobian - Mat3(1 + e, 0, 0, 0, 1, 0, 0, 0, 1)) < kEps * 10);
		CHECK(std::fabs(s.strain - g / 2) < kEps * 10);
		CHECK(std::fabs(s.stress - von_mises) < kEps * 10 * von_mises + kEps);
		CHECK(std::fabs(s.volume_ratio - (1 + e)) < kEps * 10);
	}
}

// a step from rest of a block squeezed along x (all phyxels free, no gravity,
// a strong volume force), and of the same block turned: the moves turn too
static void TestTurned() {
	const Real angle = Real(1.2);
	const Vec3 axis = Normalize(Vec3(-1, 2, 1));
	const Real c = std::cos(angle), s = std::sin(angle);
	const Mat3 k(Vec3(0, axis.z, -axis.y), Vec3(-axis.z, 0, axis.x), Vec3(axis.y, -axis.x, 0));
	const Mat3 r = Mat3(Real(1.0)) + s * k + (1 - c) * (k * k);
	ParticleData moves[2];
	for (int turn = 0; turn < 2; turn++) {
		ParticleData p = DemoBlock();
		for (std::size_t i = 0; i < p.size(); i++) p.inv_mass[i] = 1;
		MeshlessFem f;
		f.young = Real(1e4);
		f.poisson = Real(0.3);
		f.volume_stiffness = Real(1e5);
		f.damping = 0;
		f.Init(p, 1000);
		ParticleData start = p;
		for (std::size_t i = 0; i < p.size(); i++) {
			Vec3 x = Pos(p, i);
			x.x *= Real(0.8);
			x.y = 4 + (x.y - 4) * Real(1.1);
			if (turn) x = r * x;
			p.set_position(i, x.x, x.y, x.z);
		}
		start = p;
		const MouseDrag mouse;
		f.Step(p, Vec3(0, 0, 0), mouse, Real(1e-2));
		moves[turn] = p;
		for (std::size_t i = 0; i < p.size(); i++) {
			const Vec3 d = Pos(p, i) - Pos(start, i);
			moves[turn].set_position(i, d.x, d.y, d.z);
		}
	}
	Real worst = 0, largest = 0;
	for (std::size_t i = 0; i < moves[0].size(); i++) {
		largest = std::fmax(largest, Length(Pos(moves[0], i)));
		worst = std::fmax(worst, Length(r * Pos(moves[0], i) - Pos(moves[1], i)));
	}
	if (!(worst < kEps * 10 * largest)) std::printf("turned block: moves %g apart, largest %g\n", double(worst), double(largest));
	CHECK(largest > 0);
	CHECK(worst < kEps * 10 * largest);
}

static void TestDemo() {
	using namespace reference_0_1;
	// the demo's neighbours: the same block
	{
		ParticleData p = DemoBlock();
		MeshlessFem f;
		DemoSettings(f);
		std::vector<std::vector<std::uint32_t>> nb(250);
		for (int i = 0; i < 250; i++) nb[std::size_t(i)].assign(kMeshlessNeighbours[i], kMeshlessNeighbours[i] + 10);
		f.Init(p, 1000, nb);
		Real mass = 0;
		for (std::size_t i = 0; i < p.size(); i++) mass += p.mass[i];
		CHECK(std::fabs(mass / Real(kMeshlessTotalMass) - 1) < Real(1e-5));
		RunDemo(f, p);
		Real worst = 0;
		for (int s = 0; s < 10; s++) {
			const std::size_t i = std::size_t(kMeshlessSamples[s]);
			const Vec3 ref(kMeshlessFem[s][0], kMeshlessFem[s][1], kMeshlessFem[s][2]);
			worst = std::fmax(worst, Length(Pos(p, i) - ref));
		}
		if (!(worst < Real(1e-4))) std::printf("demo neighbours: %g m from the 0.1 demo\n", double(worst));
		CHECK(worst < Real(1e-4));
	}
	// the core's own: other neighbours where they tie
	{
		ParticleData p = DemoBlock();
		MeshlessFem f;
		DemoSettings(f);
		f.Init(p, 1000);
		RunDemo(f, p);
		Real worst = 0;
		for (int s = 0; s < 10; s++) {
			const std::size_t i = std::size_t(kMeshlessSamples[s]);
			const Vec3 ref(kMeshlessFem[s][0], kMeshlessFem[s][1], kMeshlessFem[s][2]);
			CHECK(std::isfinite(p.x[i]) && std::isfinite(p.y[i]));
			worst = std::fmax(worst, Length(Pos(p, i) - ref));
		}
		if (!(worst < Real(0.06))) std::printf("core neighbours: %g m from the 0.1 demo\n", double(worst));
		CHECK(worst < Real(0.06));
		// the tip has sagged about half a metre, as in the demo
		CHECK(Real(3.5) - p.y[9] > Real(0.4));
	}
}

// the app's beam: 10 x 3 x 3 cubes of 20 cm, 15 kg/m^3, E 30 kPa
static Real BeamSag(bool scaled, bool* finite, Real* speed) {
	TetBlockDesc d;
	d.cell[0] = d.cell[1] = d.cell[2] = Real(0.2);
	d.origin[0] = -1; d.origin[1] = Real(3.2); d.origin[2] = Real(-0.3);
	d.density = 15;
	Cloth c = MakeTetBlock(d);
	for (int j = 0; j <= d.nz; j++)
		for (int k = 0; k <= d.ny; k++) c.Pin(TetBlockIndex(d, 0, j, k));
	ParticleData& p = c.particles;
	Real total = 0;
	for (std::size_t i = 0; i < p.size(); i++) total += p.mass[i];
	MeshlessFem f;
	f.young = Real(3e4);
	f.poisson = Real(0.33);
	f.damping = 0;
	f.mass_damping = 1;
	f.Init(p, 15, 10, scaled ? total : Real(0.0));
	if (scaled) {
		Real m = 0;
		for (std::size_t i = 0; i < p.size(); i++) m += p.mass[i];
		CHECK(std::fabs(m - total) < kEps * total);
	}
	const std::size_t tip = TetBlockIndex(d, 10, 0, 0);
	const Real y0 = p.y[tip];
	const MouseDrag mouse;
	for (int s = 0; s < 6 * 60 * 16; s++) f.Step(p, Vec3(0, Real(-9.81), 0), mouse, Real(1.0) / (60 * 16));
	*finite = true;
	*speed = 0;
	for (std::size_t i = 0; i < p.size(); i++) {
		*finite = *finite && std::isfinite(p.x[i]) && std::isfinite(p.y[i]) && std::isfinite(p.z[i]);
		*speed = std::fmax(*speed, Length(Vec3(p.vx[i], p.vy[i], p.vz[i])));
	}
	return y0 - p.y[tip];
}

static void TestBeam() {
	bool finite = false;
	Real speed = 0;
	const Real sag = BeamSag(true, &finite, &speed);
	if (!(sag > Real(0.05) && sag < Real(0.15) && speed < Real(0.05)))
		std::printf("beam: sag %g m, speed %g m/s\n", double(sag), double(speed));
	CHECK(finite);
	CHECK(sag > Real(0.05) && sag < Real(0.15));
	CHECK(speed < Real(0.05));
	const Real unscaled = BeamSag(false, &finite, &speed);
	CHECK(finite);
	CHECK(std::fabs(unscaled - sag) < Real(0.01));
}

// the app's beam (as BeamSag) with Young's modulus and Poisson's ratio, for
// 2 s at 'substeps' (0: the substeps Rates() asks for, 5 % inside the
// stable step, as the apps' auto substeps); whether it stayed finite and slow
static bool BeamStable(Real young, Real poisson, int substeps, int* required) {
	TetBlockDesc d;
	d.cell[0] = d.cell[1] = d.cell[2] = Real(0.2);
	d.origin[0] = -1; d.origin[1] = Real(3.2); d.origin[2] = Real(-0.3);
	d.density = 15;
	Cloth c = MakeTetBlock(d);
	for (int j = 0; j <= d.nz; j++)
		for (int k = 0; k <= d.ny; k++) c.Pin(TetBlockIndex(d, 0, j, k));
	ParticleData& p = c.particles;
	Real total = 0;
	for (std::size_t i = 0; i < p.size(); i++) total += p.mass[i];
	MeshlessFem f;
	f.young = young;
	f.poisson = poisson;
	f.damping = 0;
	f.mass_damping = 1;
	f.Init(p, 15, 10, total);
	const Real stable = SemiImplicitStableStep(f.Rates(p));
	*required = std::max(1, int(std::ceil((1.0 / 60) / (0.95 * double(stable)))));
	if (substeps == 0) substeps = *required;
	for (int s = 0; s < 2 * 60 * substeps; s++) f.Step(p, Vec3(0, Real(-9.81), 0), MouseDrag(), Real(1.0) / Real(60 * substeps));
	for (std::size_t i = 0; i < p.size(); i++)
		if (!std::isfinite(p.x[i]) || !std::isfinite(p.y[i]) || !std::isfinite(p.z[i]) ||
		    Length(Vec3(p.vx[i], p.vy[i], p.vz[i])) > Real(50.0))
			return false;
	return true;
}

static void TestStableStep() {
	const Real materials[3][2] = { { Real(3e4), Real(0.33) }, { Real(1e6), Real(0.33) }, { Real(3e4), Real(0.49) } };
	for (const auto& m : materials) {
		int required = 0, ignored = 0;
		const bool at = BeamStable(m[0], m[1], 0, &required);
		const bool below = BeamStable(m[0], m[1], std::max(1, required * 2 / 3), &ignored);
		std::printf("beam, E %g Pa, nu %g: %d substeps; stable at them %s, at two thirds %s\n", double(m[0]), double(m[1]), required,
		            at ? "yes" : "no", below ? "yes" : "no");
		CHECK(at);
		CHECK(!below);
	}
}

int main() {
	TestNeighbours();
	TestRestAndRigid();
	TestStretch();
	TestTurned();
	TestDemo();
	TestBeam();
	TestStableStep();
	if (failures == 0) std::printf("test_meshless_fem: all passed\n");
	return failures ? 1 : 0;
}
