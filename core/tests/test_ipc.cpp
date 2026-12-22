// Last modified: 22 December 2026
// core/tests/test_ipc.cpp: incremental potential contact (opencloth/ipc.h,
// #66). A sheet falls onto the ground and comes to rest above it; a sheet
// falls onto another resting on the ground and onto a sphere; nothing ever
// crosses, no contact closes, and the barrier keeps every distance positive.
#include "opencloth/ccd.h"
#include "opencloth/cloth.h"
#include "opencloth/ipc.h"
#include "opencloth/mass_spring.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

using namespace opencloth;

static int failures = 0, checks = 0;
#define CHECK(cond) do { checks++; if (!(cond)) { failures++; \
	std::printf("%s:%d: check failed: %s\n", __FILE__, __LINE__, #cond); } } while (0)

// a level 1 m sheet of 8 x 8 quads at height y, shifted by (dx, dz)
static Cloth Sheet(Real y, Real dx = 0, Real dz = 0) {
	GridDesc g;
	g.nx = g.ny = 8;
	g.size_u = g.size_v = 1;
	g.origin[0] = -Real(0.5) + dx;
	g.origin[1] = y;
	g.origin[2] = -Real(0.5) + dz;
	return MakeGrid(g);
}

int main() {
	const Real h = Real(1.0) / Real(60.0);
	SpringStiffness k;
	k.ks_bend = Real(0.6);
	k.ks_shear = Real(5);

	// 1. a sheet dropped 5 cm onto the ground: it rests above it, closer than
	// dhat, never on or under it, and Newton converges
	{
		Cloth c = Sheet(Real(0.05));
		IpcSolver ipc;
		ipc.ground = 0;
		ipc.Init(c, MakeSprings(c, k));
		ParticleData& p = c.particles;
		Real lowest = 1;
		int converged = 0, frames = 60;
		for (int f = 0; f < frames; f++) {
			const IpcStats s = ipc.Step(p, h);
			converged += s.converged ? 1 : 0;
			for (std::size_t i = 0; i < p.size(); i++) lowest = std::min(lowest, p.y[i]);
		}
		Real speed = 0;
		for (std::size_t i = 0; i < p.size(); i++) speed = std::max(speed, std::fabs(p.vy[i]));
		std::printf("ground: lowest %.5f m, resting at %.5f m/s, %d of %d steps converged\n", double(lowest), double(speed), converged, frames);
		CHECK(lowest > 0 && lowest < ipc.dhat);
		CHECK(speed < Real(0.05));
		CHECK(converged == frames);
	}

	// 2. a sheet dropped from 30 cm onto another lying on the ground, and 3. onto a
	// sphere: never a crossing, every contact apart
	for (int scene = 0; scene < 2; scene++) {
		Cloth c = Sheet(scene ? Real(0.6) : Real(0.002));
		if (!scene) c.Append(Sheet(Real(0.3), Real(0.013), Real(0.017)));
		IpcSolver ipc;
		ipc.ground = 0;
		if (scene) ipc.spheres.push_back(IpcSphere{ Vec3(0, Real(0.3), 0), Real(0.25) });
		ipc.Init(c, MakeSprings(c, k));
		ParticleData& p = c.particles;
		const CollisionMesh& mesh = ipc.mesh();
		std::size_t crossings = 0;
		Real closest = 1, low = 1;
		int newton = 0, frames = 90;
		for (int f = 0; f < frames; f++) {
			const IpcStats s = ipc.Step(p, h);
			newton = std::max(newton, s.newton);
			if (s.contacts) closest = std::min(closest, s.min_distance);
			crossings = std::max(crossings, CountIntersections(mesh, Points{ p.x.data(), p.y.data(), p.z.data() }));
			for (std::size_t i = 0; i < p.size(); i++) {
				low = std::min(low, p.y[i]);
				if (scene) low = std::min(low, Length(Vec3(p.x[i], p.y[i], p.z[i]) - Vec3(0, Real(0.3), 0)) - Real(0.25));
			}
		}
		std::printf("%s: most crossings %zu, closest contact %.6f m, at most %d Newton iterations a step\n",
		            scene ? "sphere" : "two sheets", crossings, double(closest), newton);
		CHECK(crossings == 0);
		CHECK(closest > 0);
		CHECK(low > 0);
	}

	std::printf("test_ipc: %d checks, %d failed\n", checks, failures);
	return failures ? 1 : 0;
}
