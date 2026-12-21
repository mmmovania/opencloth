// Last modified: 21 December 2026
// test_collision_pass: the generic collision pass (opencloth/collision_pass.h):
// an upper sheet falling through a lower one in one step ends under it
// without CCD and stays above it with CCD; self-collision keeps two sheets the thickness
// apart and slows one sliding over the other by its friction; the obstacles'
// contacts keep a pressed stack out of the ground; the obstacles' friction
// slows a particle sliding on the ground; CCD alone also keeps the sheets
// from crossing. Run by ctest, or on its own; prints each failed check and
// returns 1 if any failed.
#include "opencloth/collision_pass.h"
#include "opencloth/colliders.h"

#include <cmath>
#include <cstdio>
#include <vector>

using namespace opencloth;

static int failures = 0, checks = 0;
#define CHECK(cond) do { checks++; if (!(cond)) { failures++; \
	std::printf("%s:%d: check failed: %s\n", __FILE__, __LINE__, #cond); } } while (0)

// two level 1 m sheets of 8 x 8 quads, the lower at 'y0', the upper 'gap' above it
static Cloth TwoSheets(Real y0, Real gap) {
	auto sheet = [](Real y) {
		GridDesc g;
		g.nx = g.ny = 8;
		g.size_u = g.size_v = 1;
		g.origin[0] = -Real(0.5);
		g.origin[1] = y;
		g.origin[2] = -Real(0.5);
		return MakeGrid(g);
	};
	Cloth c = sheet(y0);
	c.Append(sheet(y0 + gap));
	return c;
}
static Points At(const std::vector<Real>& x, const std::vector<Real>& y, const std::vector<Real>& z) {
	return Points{ x.data(), y.data(), z.data() };
}

int main() {
	const std::size_t half = 81;		// particles per sheet
	const Real h = Real(1.0) / Real(60.0);

	// the upper sheet falls 10 cm through the lower one in one step
	for (int mode = 0; mode < 4; mode++) {		// 0 no pass; 1 CCD only; 2 self-collision only; 3 both
		Cloth c = TwoSheets(1, Real(0.05));
		ParticleData& p = c.particles;
		const std::vector<Real> x0(p.x), y0(p.y), z0(p.z);
		std::vector<Real> x(p.x), y(p.y), z(p.z);
		for (std::size_t i = half; i < p.size(); i++) y[i] -= Real(0.1);
		CollisionPass pass;
		pass.Init(c, Real(0.125));
		pass.ccd = mode & 1;
		pass.self_collision = (mode & 2) != 0;
		if (mode) pass.Apply(At(x0, y0, z0), x.data(), y.data(), z.data(), p.inv_mass.data(), h, nullptr);
		const std::size_t crossings = CountIntersections(pass.self().mesh(), At(x, y, z));
		Real gap = 1;
		for (std::size_t i = 0; i < half; i++) gap = std::min(gap, y[half + i] - y[i]);
		std::printf("mode %d: %zu crossings, smallest gap %.4f m\n", mode, crossings, double(gap));
		// without the pass, and with self-collision alone (it keeps close
		// layers apart, but these are 5 cm apart through the step's end), the
		// upper sheet ends under the lower; with CCD it stays above, the
		// thickness apart
		if (mode == 0 || mode == 2) CHECK(gap < 0);
		if (mode == 1 || mode == 3) CHECK(crossings == 0 && gap > Real(0.009));
	}

	// self-collision friction: the upper sheet slides 5 cm sideways while
	// pressed into the lower: with friction it slides less
	Real slid[2];
	for (int f = 0; f < 2; f++) {
		Cloth c = TwoSheets(1, Real(0.009));
		ParticleData& p = c.particles;
		const std::vector<Real> x0(p.x), y0(p.y), z0(p.z);
		std::vector<Real> x(p.x), y(p.y), z(p.z);
		for (std::size_t i = half; i < p.size(); i++) { x[i] += Real(0.05); y[i] -= Real(0.004); }
		CollisionPass pass;
		pass.Init(c, Real(0.125));
		pass.ccd = false;
		pass.self_friction = f ? Real(0.5) : 0;
		pass.Apply(At(x0, y0, z0), x.data(), y.data(), z.data(), p.inv_mass.data(), h, nullptr);
		Real sum = 0;
		for (std::size_t i = half; i < p.size(); i++) sum += x[i] - x0[i];
		slid[f] = sum / Real(half);
		std::printf("self friction %.1f: the upper sheet slid %.4f m\n", f ? 0.5 : 0.0, double(slid[f]));
	}
	CHECK(slid[0] > Real(0.045) && slid[1] < slid[0] - Real(0.002));

	// a stack pressed onto the ground: the lower sheet just above it, the
	// upper pushed into the lower: the layers come apart without the lower
	// going into the ground
	{
		Cloth c = TwoSheets(Real(0.001), Real(0.02));
		ParticleData& p = c.particles;
		const std::vector<Real> x0(p.x), y0(p.y), z0(p.z);
		std::vector<Real> x(p.x), y(p.y), z(p.z);
		for (std::size_t i = half; i < p.size(); i++) y[i] = Real(0.004);
		const Ground ground(0, Real(0.5));
		CollisionPass pass;
		pass.Init(c, Real(0.125));
		auto obstacles = [&](const Points& at, const Points*, std::vector<Contact>& out) {
			Contact k;
			for (std::size_t i = 0; i < p.size(); i++)
				if (GroundContact(ground, int(i), at(int(i)), k)) out.push_back(k);
				else {		// resting on the ground within a millimetre: a contact too
					k = Contact(); k.count = 1; k.i[0] = int(i); k.w[0] = 1; k.n = Vec3(0, 1, 0);
					k.target = Vec3(at(int(i)).x, 0, at(int(i)).z); k.distance = at(int(i)).y; k.friction = ground.friction;
					if (at(int(i)).y < Real(0.002)) out.push_back(k);
				}
		};
		pass.Apply(At(x0, y0, z0), x.data(), y.data(), z.data(), p.inv_mass.data(), h, obstacles);
		Real lowest = 1, gap = 1;
		for (std::size_t i = 0; i < p.size(); i++) lowest = std::min(lowest, y[i]);
		for (std::size_t i = 0; i < half; i++) gap = std::min(gap, y[half + i] - y[i]);
		std::printf("stack on the ground: lowest %.4f m, smallest gap %.4f m\n", double(lowest), double(gap));
		CHECK(lowest > -Real(1e-3) && gap > Real(0.005) && CountIntersections(pass.self().mesh(), At(x, y, z)) == 0);
	}

	// the obstacles' friction: a particle sliding 10 cm along the ground while
	// pressed 1 cm into it slides less with friction 0.5 than with none
	{
		Real moved[2];
		for (int f = 0; f < 2; f++) {
			Cloth c = TwoSheets(Real(0.0), Real(0.5));
			ParticleData& p = c.particles;
			const std::vector<Real> x0(p.x), y0(p.y), z0(p.z);
			std::vector<Real> x(p.x), y(p.y), z(p.z);
			x[0] += Real(0.1); y[0] -= Real(0.01);
			const Ground ground(0, f ? Real(0.5) : 0);
			CollisionPass pass;
			pass.Init(c, Real(0.125));
			pass.self_collision = pass.ccd = false;
			pass.Apply(At(x0, y0, z0), x.data(), y.data(), z.data(), p.inv_mass.data(), h,
			           [&](const Points& at, const Points*, std::vector<Contact>& out) {
				           Contact k;
				           if (GroundContact(ground, 0, at(0), k)) out.push_back(k);
			           });
			moved[f] = x[0] - x0[0];
			CHECK(std::fabs(y[0]) < Real(1e-6));
		}
		std::printf("ground friction: slid %.4f m without, %.4f m with\n", double(moved[0]), double(moved[1]));
		CHECK(std::fabs(moved[0] - Real(0.1)) < Real(1e-6) && moved[1] < Real(0.096));
	}

	std::printf("test_collision_pass: %d checks, %d failed\n", checks, failures);
	return failures ? 1 : 0;
}
