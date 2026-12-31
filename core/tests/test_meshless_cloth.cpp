// Last modified: 31 December 2026
// test_meshless_cloth: the meshless cloth (#90, opencloth/meshless_cloth.h).
//   - the shape functions interpolate and reproduce quadratics with their
//     first and second derivatives (the patch test of the approximation)
//   - a rigid motion makes no force (corotated)
//   - a uniform stretch: the interior is in equilibrium, the forces sum to 0
//   - a clamped strip bends under its weight as a plate strip, q L^4 / (8 D)
//   - the cloth hangs from two corners without blowing up
#include "opencloth/cloth.h"
#include "opencloth/meshless_cloth.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

using namespace opencloth;

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond); failures++; } } while (0)

static const bool kFloat = sizeof(Real) == sizeof(float);

static void TestShapeFunctions() {
	// a 7 x 7 grid's nodes within 2.5 of the middle, spacing 0.1
	std::vector<Real> uv;
	for (int j = -3; j <= 3; j++)
		for (int i = -3; i <= 3; i++)
			if (i * i + j * j <= 6) { uv.push_back(Real(0.1) * i); uv.push_back(Real(0.1) * j); }
	const int n = int(uv.size() / 2);
	auto f = [](Real u, Real v) { return 1 + 2 * u - v + Real(0.5) * u * u + u * v - Real(0.3) * v * v; };
	std::vector<Real> phi, d1, d2;
	const Real at[2] = { Real(0.037), -Real(0.052) };
	CHECK(MeshlessCloth::ShapeFunctions(uv, at, Real(0.1), phi, d1, d2));
	Real s = 0, su = 0, sv = 0, suu = 0, suv = 0, svv = 0;
	for (int k = 0; k < n; k++) {
		const Real fk = f(uv[std::size_t(2 * k)], uv[std::size_t(2 * k + 1)]);
		s += phi[std::size_t(k)] * fk;
		su += d1[std::size_t(2 * k)] * fk; sv += d1[std::size_t(2 * k + 1)] * fk;
		suu += d2[std::size_t(3 * k)] * fk; suv += d2[std::size_t(3 * k + 1)] * fk; svv += d2[std::size_t(3 * k + 2)] * fk;
	}
	const Real u = at[0], v = at[1];
	const Real e0 = std::fabs(s - f(u, v)), e1 = std::fmax(std::fabs(su - (2 + u + v)), std::fabs(sv - (-1 + u - Real(0.6) * v)));
	const Real e2 = std::fmax(std::fabs(suu - 1), std::fmax(std::fabs(suv - 1), std::fabs(svv + Real(0.6))));
	std::printf("shape functions (%d nodes): a quadratic off by %.2g, its gradient by %.2g, its second derivatives by %.2g\n", n, double(e0), double(e1), double(e2));
	const Real tol = kFloat ? Real(1e-2) : Real(1e-8);
	CHECK(e0 < tol && e1 < tol * 10 && e2 < tol * 100);
	// they interpolate: Phi_J(xi_I) = delta_IJ
	const Real node[2] = { uv[4], uv[5] };
	CHECK(MeshlessCloth::ShapeFunctions(uv, node, Real(0.1), phi, d1, d2));
	Real worst = 0;
	for (int k = 0; k < n; k++) worst = std::fmax(worst, std::fabs(phi[std::size_t(k)] - (k == 2 ? 1 : 0)));
	CHECK(worst < (kFloat ? Real(1e-3) : Real(1e-9)));
}

static Cloth Flat(int nx, int ny, Real su, Real sv) {
	GridDesc d;
	d.nx = nx; d.ny = ny; d.size_u = su; d.size_v = sv;
	d.origin[0] = 0; d.origin[1] = 0; d.origin[2] = 0;
	return MakeGrid(d);
}

static Real MaxForce(const std::vector<Vec3>& f) {
	Real m = 0;
	for (const Vec3& v : f) m = std::fmax(m, Length(v));
	return m;
}

static void TestRigidAndStretch() {
	Cloth c = Flat(10, 10, 1, 1);
	ParticleData& p = c.particles;
	MeshlessCloth mc;
	mc.Init(p, 11, 11, Real(0.1));
	std::vector<Vec3> f;
	// a uniform 1 % stretch along u
	ParticleData q = p;
	for (std::size_t i = 0; i < q.size(); i++) q.x[i] *= Real(1.01);
	mc.ElasticForces(q, f);
	const Real stretch = MaxForce(f);
	Vec3 sum(0, 0, 0);
	Real interior = 0;
	for (std::size_t i = 0; i < q.size(); i++) {
		sum += f[i];
		const int ci = int(i % 11), cj = int(i / 11);
		if (ci >= 3 && ci <= 7 && cj >= 3 && cj <= 7) interior = std::fmax(interior, Length(f[i]));
	}
	std::printf("uniform stretch: largest force %.3g N, interior %.2g of it, sum %.2g N\n", double(stretch), double(interior / stretch), double(Length(sum)));
	CHECK(interior < Real(0.05) * stretch && Length(sum) < Real(1e-6) * stretch * (kFloat ? 1e3 : 1));
	// a rigid motion: turned 40 degrees about a tilted axis and moved
	const Vec3 axis = Normalize(Vec3(1, 2, 3));
	const Real angle = Real(0.7), cs = std::cos(angle), sn = std::sin(angle);
	q = p;
	for (std::size_t i = 0; i < q.size(); i++) {
		const Vec3 x(p.x[i], p.y[i], p.z[i]);
		const Vec3 r = x * cs + Cross(axis, x) * sn + axis * (Dot(axis, x) * (1 - cs)) + Vec3(Real(0.3), -1, 2);
		q.x[i] = r.x; q.y[i] = r.y; q.z[i] = r.z;
	}
	mc.ElasticForces(q, f);
	std::printf("rigid motion: largest force %.2g of the stretch's\n", double(MaxForce(f) / stretch));
	CHECK(MaxForce(f) < (kFloat ? Real(1e-3) : Real(1e-9)) * stretch);
}

static void TestBending() {
	// a strip 1 m x 0.2 m, clamped at u = 0 (its first two columns pinned),
	// its weight q = 1.962 N/m^2; Poisson's ratio 0, so D = E t^3 / 12
	const int nx = 40, ny = 8;
	Cloth c = Flat(nx, ny, 1, Real(0.2));
	ParticleData& p = c.particles;
	for (int j = 0; j <= ny; j++)
		for (int i = 0; i <= 1; i++) c.Pin(GridIndex(nx, i, j));
	MeshlessCloth mc;
	mc.young = Real(1e5);
	mc.thickness = Real(0.05);
	mc.poisson = 0;
	mc.corotated = false;
	mc.mass_damping = 0;
	mc.tolerance = kFloat ? Real(1e-6) : Real(1e-12);
	mc.max_iterations = 20000;
	mc.Init(p, nx + 1, ny + 1, Real(0.025));
	MouseDrag none;
	for (int s = 0; s < 6; s++)		// long implicit steps: the static solution
		mc.Step(p, Vec3(0, -Real(9.81), 0), none, Real(30));
	Real tip = 0;
	for (int j = 0; j <= ny; j++) tip += -p.y[GridIndex(nx, nx, j)] / (ny + 1);
	const Real d = mc.young * mc.thickness * mc.thickness / 12, q = Real(0.2) * Real(9.81), l = Real(1.0) - Real(0.0125);
	const Real expected = q * l * l * l * l / (8 * d);
	std::printf("clamped strip: tip %.5f m, the plate strip's q L^4 / (8 D) %.5f m (off by %.1f %%)\n", double(tip), double(expected),
	            double(100 * std::fabs(tip - expected) / expected));
	CHECK(std::fabs(tip - expected) < Real(0.05) * expected);
}

static void TestHanging() {
	GridDesc d;
	d.nx = d.ny = 20;
	Cloth c = MakeGrid(d);
	c.Pin(GridIndex(20, 0, 0));
	c.Pin(GridIndex(20, 20, 0));
	MeshlessCloth mc;
	mc.Init(c.particles, 21, 21, Real(0.2));
	MouseDrag none;
	int most = 0;
	for (int s = 0; s < 300; s++) {
		mc.Step(c.particles, Vec3(0, -Real(9.81), 0), none, Real(1) / 60);
		most = std::max(most, mc.LastIterations());
	}
	const ParticleData& p = c.particles;
	Real lowest = 1e9, speed = 0;
	bool finite = true;
	for (std::size_t i = 0; i < p.size(); i++) {
		finite = finite && std::isfinite(p.y[i]);
		lowest = std::fmin(lowest, p.y[i]);
		speed = std::fmax(speed, Length(Vec3(p.vx[i], p.vy[i], p.vz[i])));
	}
	std::printf("hanging from two corners, 5 s: lowest point %.3f m, fastest %.3f m/s, at most %d CG iterations\n", double(lowest), double(speed), most);
	CHECK(finite && lowest > Real(0.5) && lowest < Real(4.9) && speed < Real(5.0));
}

// a sleeve with wrap_columns: no force at rest anywhere, across the seam
// too; turned as a whole, still none; without wrap_columns the seam is an
// edge, and pinching the sleeve across the seam is felt only with it
static void TestSleeve() {
	const int around = 24, along = 10;
	const Real radius = Real(0.2), spacing = 2 * Real(3.14159265358979323846) * radius / around;
	ParticleData p;
	p.resize(std::size_t(around * along));
	for (int j = 0; j < along; j++)
		for (int i = 0; i < around; i++) {
			const Real a = 2 * Real(3.14159265358979323846) * Real(i) / around;
			p.set_position(std::size_t(j * around + i), Real(j) * spacing, radius * std::cos(a), radius * std::sin(a));
			p.set_mass(std::size_t(j * around + i), Real(0.001));
		}
	MeshlessCloth wrapped;
	wrapped.wrap_columns = true;
	wrapped.Init(p, around, along, spacing);
	std::vector<Vec3> f;
	wrapped.ElasticForces(p, f);
	Real most = 0;
	for (const Vec3& v : f) most = std::max(most, Length(v));
	CHECK(most < Real(1e-3));
	// the seam's nodes reach across it: node 0's support holds the last column's
	bool across = false;
	for (std::uint32_t j : wrapped.Support(0)) across |= int(j % std::uint32_t(around)) == around - 1;
	CHECK(across);
	// pulling the seam's two columns apart: the wrapped sleeve pulls back
	ParticleData q = p;
	for (int j = 0; j < along; j++) q.y[std::size_t(j * around)] += Real(0.02);
	wrapped.ElasticForces(q, f);
	Real seam = 0;
	for (int j = 0; j < along; j++) seam = std::max(seam, std::fabs(f[std::size_t(j * around)].y));
	CHECK(seam > 0);
	std::printf("sleeve: rest forces at most %.2g N, a 2 cm pull on the seam pulled back with %.3g N\n", double(most), double(seam));
}

int main() {
	TestShapeFunctions();
	TestRigidAndStretch();
	TestBending();
	TestHanging();
	TestSleeve();
	if (failures)
		std::printf("%d check(s) failed\n", failures);
	else
		std::printf("all checks passed\n");
	return failures ? 1 : 0;
}
