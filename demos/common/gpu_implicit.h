// Last modified: 1 January 2027
// demos/common/gpu_implicit.h: implicit (backward) Euler for the mass-spring
// cloth in GLSL fragment shaders, after J. Rodriguez-Navarro and A. Susin,
// "Non structured meshes for Cloth GPU simulation using FEM", VRIPHYS 2006:
// their GPU implicit Euler and conjugate gradients (section 4), here with
// Baraff and Witkin's springs instead of their finite elements. Shared by the
// demo demos/implicit_glsl (glsl_implicit_euler) and the
// OpenCloth app's GPU Implicit Euler method; the web app has the same in
// web/app/gpu_method.js, and opencloth::GridImplicitEuler computes the same on
// the CPU (see its header for the equations). OpenGL 3.3 core, GLEW.
//
// It runs on a gpu_cloth::GpuCloth, which holds the positions (and draws them);
// this adds the velocities and the vectors of the solver, all float textures of
// side x side texels. A step of h seconds is these passes:
//   1. b = M v + h f - h (df/dv) v, from the positions and velocities
//   2. u = A v, then x = v, r = b - u, p = r (one pass into three textures)
//   3. the reduction of r.r and b.b to one texel
//   4. 'iterations' times: u = A p; r.r, p.u, r.u, u.u reduced to one texel
//      together (two passes: each row's sum, then the rows'; log2 side
//      passes of 2 x 2 texels above 16384 particles); x, r and p
//      updated in one pass into three textures, with alpha and beta computed
//      in the shader from that texel, and no change once r.r <= tolerance^2 b.b.
//      A p sums the 3x3 blocks of each particle's 12 springs, computed from the
//      positions in the shader: the matrix is never stored.
//   5. x' = x + h v', then the obstacles (into two textures: x and v)
//   6. 'strain_passes' passes of strain limiting (into x and v)
// and a normals pass. Nothing is read back: the CPU only sends the passes.
//
// GPU Corotated FEM (#52; g.fem, after CreateFem()): the same passes with
// the cloth's triangles as corotated linear membranes, as Rodriguez-Navarro
// and Susin's own GPU FEM: before 1., fem/rotation.frag finds each triangle's
// rotation once a step (four textures: two triangles a quad, two columns
// each); b.frag and multiply.frag are compiled with FEM, adding each
// particle's membranes (fem/membrane.glsl, from the rest shape's textures,
// GPU PD's: each quad's triangles' Dm^-1 and areas); the springs are the
// bending ones alone, and there is no strain limiting.
//
// GPU Corotated FEM on a soft body (#81; after CreateTets(), on a GpuCloth's
// CreateBody(): a particle a texel, not a grid): the same passes with the
// body's tetrahedra as corotated linear elements, as
// opencloth::ListCorotatedFem (its CPU twin) and CorotatedFem's InitTets.
// The tetrahedra are a texel each in textures as wide as the particles'
// (t at (t % width, t / width)): their corners (indices), Dm^-1's columns
// (the volume in the first's w); before 1., fem/tet_rotation.frag finds each
// one's rotation (three textures, R's columns); b.frag and multiply.frag are
// compiled with TETS: no springs, each particle gathering its tetrahedra from
// an index list (items (tet, corner); fem/tetrahedra.glsl). No strain limiting.
//
// GPU Meshless Cloth (#90; after CreateCells(), on the grid): the meshless
// Kirchhoff-Love shell of opencloth::MeshlessCloth (its CPU twin: StepGpu).
// Each node's support (its shape functions' nodes, with their gradients) and
// each particle's cells (the nodes whose support holds it) are index lists;
// the cells' stiffness, 3 x 3 blocks in the rest frame, is in three textures
// of block rows 2048 wide. Before 1., meshless_cloth/rotation.frag finds each
// node's rotation (Higham's iteration; ping-pong, as it starts from the last);
// then meshless_cloth/assemble.frag adds up the matrix's blocks
// A_JQ = sum R_I K^I R_I^T (one per pair of particles sharing a cell; the
// rotations change only between substeps); b.frag and multiply.frag are
// compiled with CELLS: no springs, b's forces gathered from each particle's
// cells, the products from its blocks (meshless_cloth/cells.glsl). No
// strain limiting; GPU self-collision as GPU Implicit Euler's.
// With a SelfInSolver (gpu_cloth.h; #96, OGC's contact model; the grid
// modes) the cloth's contacts with itself are OGC's energy in the step
// instead of the velocity sweeps: at a substep's start its 'begin' searches
// the pairs ahead into the lists, b.frag and multiply.frag compiled with
// SELF_CONTACTS (collision/ogc_implicit.glsl) get them from its 'bind' (b:
// their push; A: their blocks, so the conjugate gradients solve with them),
// and its 'end', after 6., keeps the particles within their displacement
// bounds and finds the next substep's.
//
// GPU ESIC (#99; g.esic, after CreateEsic()): inextensible cloth by fast
// projection (opencloth::GridImplicitEuler's 'esic', Goldenthal et al.
// 2007). 1. to 4. as above with the shear and bending springs alone (the
// structural ones are constraints), giving v~; esic/predict.frag x_0 = x +
// h v~; then 'newton_iterations' projections, each: esic/constraints.frag
// C (into b), the conjugate gradients (cg_start.frag from 0, the reductions,
// cg_update.frag) on (dC W dC^T) y = C with each product two passes,
// esic/gather.frag (g = W dC^T p) and esic/multiply.frag (dC g, each edge),
// and esic/gather.frag with 'apply' (x_j+1 = x_j - W dC^T y); each edge's
// unknown at its lower corner, the edge right's in x, the edge up's in y.
// esic/velocity.frag v = (x_j - x) / h (into b), then 5. as above (x + h v
// = x_j, the obstacles); no strain limiting.
// A pass costs about 10 us of overhead on desktop GPUs, more than the work at
// these sizes, so the passes are few: 4 an iteration, the CG's three textures
// in fixed framebuffers (no reattaching), the uniform locations cached.
#pragma once

#include "gpu_cloth.h"
#include "gpu_reduce.h"
#include "opencloth/grid_implicit_euler.h"
#include "opencloth/grid_triangles.h"
#include "opencloth/list_corotated_fem.h"
#include "opencloth/meshless_cloth.h"

#include <algorithm>
#include <array>
#include <map>
#include <vector>

namespace gpu_cloth {

// the passes' fragment shaders: shaders/implicit_euler/ and
// shaders/linear_algebra/, through gpu_shaders.h (the same files as the web app's)

struct GpuImplicit {
	Target vel, vel_spare, b, u, cg[2][3], norms;	// cg: x, r, p, twice (ping-pong)
	GpuReduction reduction;						// the dot products, down to 1 x 1 (gpu_reduce.h)
	GLuint b_pass = 0, multiply = 0, start = 0, update = 0, integrate = 0, strain = 0;
	Target tri[2], area, rot[4];					// GPU Corotated FEM: the rest shape, the rotations
	GLuint rotation = 0, b_fem = 0, multiply_fem = 0;
	Target tet, dm[3], rest, trot[3];				// GPU Corotated FEM on a soft body: the tetrahedra, their rotations
	IndexLists tets;								// each particle's tetrahedra
	GLuint tet_rotation = 0, b_tets = 0, multiply_tets = 0;
	int tet_rows = 0, tet_count = 0;
	Target frame[3], krow[3], crot[2][3];			// GPU Meshless Cloth: rest frames, the cells' K, the rotations (ping-pong)
	IndexLists support, cells;						// each node's support, each particle's cells
	Target arow[3];									// ... the assembled blocks A_JQ, once a substep (their rows)
	IndexLists pairs, entries;						// ... each particle's blocks (Q, block), each block's cells
	GLuint cell_rotation = 0, b_cells = 0, multiply_cells = 0, assemble = 0;
	int a_rows = 0;
	GLuint self_b[3] = {}, self_multiply[3] = {};		// with SELF_CONTACTS (springs, membranes, cells), made when first used
	Target xp[2], g, zero;							// GPU ESIC: the projected positions (ping-pong), W dC^T w, zeros
	GLuint predict = 0, constraints = 0, gather = 0, edge_multiply = 0, velocity = 0;
	int xp_k = 0;
	int crot_k = 0, k_rows = 0;
	static const int kBlocksWidth = 2048;			// meshless_cloth/cells.glsl's
	GLuint cg_framebuffer[2] = { 0, 0 };				// x, r, p of each set attached once
	int width = 0, height = 0, rows = 0;			// as the GpuCloth's

	// the velocities start at 0
	void Create(const GpuCloth& gpu) {
		width = gpu.width;
		height = gpu.height;
		rows = gpu.rows;
		const std::vector<float> zero(4 * std::size_t(width) * std::size_t(height), 0.0f);
		for (Target* t : { &vel, &vel_spare, &b, &u })
			t->Create(width, height, zero.data());
		for (auto& set : cg)
			for (Target& t : set)
				t.Create(width, height, zero.data());
		reduction.Create(width, height);
		norms.Create(1, 1, nullptr);
		b_pass = Program(kPassVertex, gpu_shaders::kImplicitEulerB);
		multiply = Program(kPassVertex, gpu_shaders::kImplicitEulerMultiply);
		start = Program(kPassVertex, gpu_shaders::kLinearAlgebraCgStart);
		glGenFramebuffers(2, cg_framebuffer);
		for (int k = 0; k < 2; k++) {
			glBindFramebuffer(GL_FRAMEBUFFER, cg_framebuffer[k]);
			for (int m = 0; m < 3; m++)
				glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + m), GL_TEXTURE_2D, cg[k][m].texture, 0);
		}
		glBindFramebuffer(GL_FRAMEBUFFER, 0);
		update = Program(kPassVertex, gpu_shaders::kLinearAlgebraCgUpdate);
		integrate = Program(kPassVertex, gpu_shaders::kImplicitEulerIntegrate);
		strain = Program(kPassVertex, gpu_shaders::kImplicitEulerStrainLimit);
	}

	// GPU Corotated FEM's textures and passes, the rest shape from the
	// positions p (the GpuCloth's grids, any rectangle and layers: as
	// opencloth::GridImplicitEuler's for one square grid)
	void CreateFem(const opencloth::ParticleData& p) {
		const std::size_t n = std::size_t(width) * std::size_t(height);
		std::vector<opencloth::Real> dm, ar;
		opencloth::GridTriangleRests(p, width, rows, rows > 0 ? height / rows : 1, dm, ar);
		std::vector<float> t0(4 * n, 0.0f), t1(4 * n, 0.0f), a(4 * n, 0.0f);
		for (std::size_t k = 0; k < n && k < p.size(); k++) {
			for (int c = 0; c < 4; c++) {
				t0[4 * k + std::size_t(c)] = float(dm[8 * k + std::size_t(c)]);
				t1[4 * k + std::size_t(c)] = float(dm[8 * k + 4 + std::size_t(c)]);
			}
			a[4 * k] = float(ar[2 * k]);
			a[4 * k + 1] = float(ar[2 * k + 1]);
		}
		tri[0].Create(width, height, t0.data());
		tri[1].Create(width, height, t1.data());
		area.Create(width, height, a.data());
		for (Target& t : rot) t.Create(width, height, nullptr);
		rotation = Program(kPassVertex, gpu_shaders::kFemRotation);
		b_fem = Program(kPassVertex, WithDefine(gpu_shaders::kImplicitEulerB, "FEM").c_str());
		multiply_fem = Program(kPassVertex, WithDefine(gpu_shaders::kImplicitEulerMultiply, "FEM").c_str());
	}

	// GPU ESIC's textures and passes
	void CreateEsic() {
		const std::vector<float> zeros(4 * std::size_t(width) * std::size_t(height), 0.0f);
		for (Target* t : { &xp[0], &xp[1], &g, &zero }) t->Create(width, height, zeros.data());
		predict = Program(kPassVertex, gpu_shaders::kEsicPredict);
		constraints = Program(kPassVertex, gpu_shaders::kEsicConstraints);
		gather = Program(kPassVertex, gpu_shaders::kEsicGather);
		edge_multiply = Program(kPassVertex, gpu_shaders::kEsicMultiply);
		velocity = Program(kPassVertex, gpu_shaders::kEsicVelocity);
	}

	// GPU Corotated FEM on a soft body: the tetrahedra of the twin t (Init
	// from the body), on a GpuCloth's CreateBody(); the velocities from p
	void CreateTets(const opencloth::ListCorotatedFem& t, const opencloth::ParticleData& p) {
		const std::size_t texels = std::size_t(width) * std::size_t(height);
		std::vector<float> v(4 * texels, 0.0f), r(4 * texels, 0.0f);
		for (std::size_t i = 0; i < p.size(); i++) {
			v[4 * i] = float(p.vx[i]); v[4 * i + 1] = float(p.vy[i]); v[4 * i + 2] = float(p.vz[i]);
			r[4 * i] = float(t.Rest(i).x); r[4 * i + 1] = float(t.Rest(i).y); r[4 * i + 2] = float(t.Rest(i).z);
		}
		glBindTexture(GL_TEXTURE_2D, vel.texture);
		glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, width, height, GL_RGBA, GL_FLOAT, v.data());
		rest.Create(width, height, r.data());
		tet_count = int(t.NumTets());
		tet_rows = std::max(1, (tet_count + width - 1) / width);
		const std::size_t tt = std::size_t(width) * std::size_t(tet_rows);
		std::vector<float> c(4 * tt, 0.0f), d[3] = { std::vector<float>(4 * tt, 0.0f), std::vector<float>(4 * tt, 0.0f), std::vector<float>(4 * tt, 0.0f) };
		for (std::size_t k = 0; k < t.NumTets(); k++) {
			const opencloth::Mat3& m = t.DmInverse(k);
			for (int q = 0; q < 4; q++) c[4 * k + std::size_t(q)] = float(t.Corners(k)[q]);
			for (int q = 0; q < 3; q++) {
				d[q][4 * k] = float(m.c[q].x); d[q][4 * k + 1] = float(m.c[q].y); d[q][4 * k + 2] = float(m.c[q].z);
			}
			d[0][4 * k + 3] = float(t.Volume(k));
		}
		tet.Create(width, tet_rows, c.data());
		for (int q = 0; q < 3; q++) {
			dm[q].Create(width, tet_rows, d[q].data());
			trot[q].Create(width, tet_rows, nullptr);
		}
		std::vector<std::vector<std::array<float, 4>>> lists(t.Lists().size());
		for (std::size_t i = 0; i < lists.size(); i++)
			for (const opencloth::ListCorotatedFem::Item& it : t.Lists()[i])
				lists[i].push_back({ float(it.tet), float(it.corner), 0.0f, 0.0f });
		tets.Create(width, height, lists);
		tet_rotation = Program(kPassVertex, gpu_shaders::kFemTetRotation);
		b_tets = Program(kPassVertex, WithDefine(gpu_shaders::kImplicitEulerB, "TETS").c_str());
		multiply_tets = Program(kPassVertex, WithDefine(gpu_shaders::kImplicitEulerMultiply, "TETS").c_str());
	}

	// GPU Meshless Cloth: the twin t's shape functions and stiffness (Init
	// from the cloth, the grid of the GpuCloth's Create()); the velocities from p
	void CreateCells(const opencloth::MeshlessCloth& t, const opencloth::ParticleData& p) {
		const std::size_t texels = std::size_t(width) * std::size_t(height), n = p.size();
		std::vector<float> v(4 * texels, 0.0f), r(4 * texels, 0.0f), f[3], id[3];
		for (int q = 0; q < 3; q++) {
			f[q].assign(4 * texels, 0.0f);
			id[q].assign(4 * texels, 0.0f);
		}
		std::vector<std::vector<std::array<float, 4>>> sup(n), hold(n);
		std::size_t blocks = 0;
		std::vector<std::size_t> base(n);
		for (std::size_t i = 0; i < n; i++) {
			base[i] = blocks;
			blocks += t.Support(i).size() * t.Support(i).size();
		}
		for (std::size_t i = 0; i < n; i++) {
			v[4 * i] = float(p.vx[i]); v[4 * i + 1] = float(p.vy[i]); v[4 * i + 2] = float(p.vz[i]);
			r[4 * i] = float(t.Rest(i).x); r[4 * i + 1] = float(t.Rest(i).y); r[4 * i + 2] = float(t.Rest(i).z);
			const opencloth::Mat3& m = t.RestFrameInverse(i);
			for (int q = 0; q < 3; q++) {
				f[q][4 * i] = float(m.c[q].x); f[q][4 * i + 1] = float(m.c[q].y); f[q][4 * i + 2] = float(m.c[q].z);
				id[q][4 * i + std::size_t(q)] = 1.0f;
			}
			const std::vector<std::uint32_t>& s = t.Support(i);
			for (std::size_t a = 0; a < s.size(); a++)
				sup[i].push_back({ float(s[a]), float(t.Gradients(i)[2 * a]), float(t.Gradients(i)[2 * a + 1]), 0.0f });
			for (const opencloth::MeshlessCloth::Holder& hd : t.Cells(i))
				hold[i].push_back({ float(hd.cell), float(hd.place), float(base[hd.cell] + hd.place * t.Support(hd.cell).size()), 0.0f });
		}
		glBindTexture(GL_TEXTURE_2D, vel.texture);
		glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, width, height, GL_RGBA, GL_FLOAT, v.data());
		rest.Create(width, height, r.data());
		for (int q = 0; q < 3; q++) {
			frame[q].Create(width, height, f[q].data());
			for (auto& c : crot) c[q].Create(width, height, id[q].data());
		}
		crot_k = 0;
		// the cells' K: block b at (b % kBlocksWidth, b / kBlocksWidth), row q of it in krow[q]
		k_rows = int((blocks + kBlocksWidth - 1) / kBlocksWidth);
		std::vector<float> kr[3];
		for (int q = 0; q < 3; q++) kr[q].assign(4 * std::size_t(kBlocksWidth) * std::size_t(std::max(1, k_rows)), 0.0f);
		for (std::size_t i = 0; i < n; i++) {
			const std::vector<opencloth::Mat3>& kc = t.CellStiffness(i);
			for (std::size_t b = 0; b < kc.size(); b++)
				for (int q = 0; q < 3; q++) {
					const std::size_t o = 4 * (base[i] + b);
					auto at = [q](const opencloth::Vec3& col) { return float(q == 0 ? col.x : q == 1 ? col.y : col.z); };		// row q: each column's q-th
					kr[q][o] = at(kc[b].c[0]); kr[q][o + 1] = at(kc[b].c[1]); kr[q][o + 2] = at(kc[b].c[2]);
				}
		}
		for (int q = 0; q < 3; q++) krow[q].Create(kBlocksWidth, std::max(1, k_rows), kr[q].data());
		support.Create(width, height, sup);
		cells.Create(width, height, hold);
		// the assembled matrix's blocks A_JQ (meshless_cloth/assemble.frag): one
		// for each pair of particles sharing a cell, in each particle's pairs
		// list (Q, the block), each block's cells in entry lists (I, K^I_aq's block)
		std::vector<std::vector<std::array<float, 4>>> pair_lists(n), entry_lists;
		std::vector<std::map<std::uint32_t, std::size_t>> entry_of(n);
		for (std::size_t i = 0; i < n; i++) {
			const std::vector<std::uint32_t>& s = t.Support(i);
			for (std::size_t a = 0; a < s.size(); a++)
				for (std::size_t q = 0; q < s.size(); q++) {
					auto at = entry_of[s[a]].emplace(s[q], entry_lists.size());
					if (at.second) {
						pair_lists[s[a]].push_back({ float(s[q]), float(entry_lists.size()), 0.0f, 0.0f });
						entry_lists.emplace_back();
					}
					entry_lists[at.first->second].push_back({ float(i), float(base[i] + a * s.size() + q), 0.0f, 0.0f });
				}
		}
		a_rows = std::max(1, int((entry_lists.size() + kBlocksWidth - 1) / kBlocksWidth));
		pairs.Create(width, height, pair_lists);
		entries.Create(kBlocksWidth, a_rows, entry_lists);
		const std::vector<float> zero_blocks(4 * std::size_t(kBlocksWidth) * std::size_t(a_rows), 0.0f);
		for (Target& a : arow) a.Create(kBlocksWidth, a_rows, zero_blocks.data());
		assemble = Program(kPassVertex, gpu_shaders::kMeshlessClothAssemble);
		cell_rotation = Program(kPassVertex, gpu_shaders::kMeshlessClothRotation);
		b_cells = Program(kPassVertex, WithDefine(gpu_shaders::kImplicitEulerB, "CELLS").c_str());
		multiply_cells = Program(kPassVertex, WithDefine(gpu_shaders::kImplicitEulerMultiply, "CELLS").c_str());
	}

	void Release() {
		std::vector<Target*> all = { &vel, &vel_spare, &b, &u, &norms };
		if (rotation)
			for (Target* t : { &tri[0], &tri[1], &area, &rot[0], &rot[1], &rot[2], &rot[3] }) all.push_back(t);
		if (tet_rotation) {
			for (Target* t : { &tet, &dm[0], &dm[1], &dm[2], &rest, &trot[0], &trot[1], &trot[2] }) all.push_back(t);
			tets.Release();
		}
		if (predict)
			for (Target* t : { &xp[0], &xp[1], &g, &zero }) all.push_back(t);
		if (cell_rotation) {
			for (Target* t : { &rest, &frame[0], &frame[1], &frame[2], &krow[0], &krow[1], &krow[2], &arow[0], &arow[1], &arow[2] }) all.push_back(t);
			for (auto& c : crot)
				for (Target& t : c) all.push_back(&t);
			support.Release();
			cells.Release();
			pairs.Release();
			entries.Release();
		}
		for (auto& set : cg)
			for (Target& t : set)
				all.push_back(&t);
		reduction.Release();
		for (Target* t : all) {
			glDeleteTextures(1, &t->texture);
			glDeleteFramebuffers(1, &t->framebuffer);
		}
		for (GLuint p : { self_b[0], self_b[1], self_b[2], self_multiply[0], self_multiply[1], self_multiply[2] }) glDeleteProgram(p);
		for (GLuint p : { b_pass, multiply, start, update, integrate, strain, rotation, b_fem, multiply_fem, tet_rotation, b_tets, multiply_tets, cell_rotation, b_cells, multiply_cells, assemble,
		                  predict, constraints, gather, edge_multiply, velocity })
			if (p) glDeleteProgram(p);
		glDeleteFramebuffers(2, cg_framebuffer);
		*this = GpuImplicit();
	}

	// what a step's passes take: GridImplicitEuler's or ListCorotatedFem's
	struct Params {
		enum Mode { kSprings, kMembranes, kTetrahedra, kCells } mode = kSprings;
		float rest[3] = { 0, 0, 0 }, ks[3] = { 0, 0, 0 }, kd[3] = { 0, 0, 0 };
		opencloth::MouseSpring mouse;
		opencloth::Vec3 gravity;
		float damping = 0, mass_damping = 0, stiffness_damping = 0, tolerance = 0, max_stretch = 1;
		opencloth::Lame lame = { 0, 0 };
		int iterations = 0, strain_passes = 0;
		bool strain_limit = false;
		// GPU ESIC: the structural edges as constraints (GridImplicitEuler's 'esic')
		bool esic = false;
		float esic_length = 0, projection_tolerance = 0, esic_regularization = 0;
		int newton_iterations = 0, projection_iterations = 0;
	};

	// one step of 'substeps' substeps with opencloth::GridImplicitEuler's parameters
	// ... with the obstacles 'o' (gpu_obstacles.h; the 0.1 demos': Obstacles::Ellipsoid(e, friction))
	void Step(GpuCloth& gpu, const opencloth::GridImplicitEuler& g, int substeps, opencloth::Real dt, int drag,
	          const opencloth::Vec3& target, const gpu_obstacles::Obstacles& o,
	          const SubstepHooks* hooks = nullptr, const SelfInSolver* in_solver = nullptr) {
		Params q;
		q.mode = g.fem && rotation ? Params::kMembranes : Params::kSprings;
		for (int k = 0; k < 3; k++) {
			q.rest[k] = float(g.rest()[k]);
			q.ks[k] = float(g.ks(k));
			q.kd[k] = float(g.kd(k));
		}
		q.mouse = g.mouse;
		q.gravity = g.forces.gravity;
		q.damping = float(g.forces.damping);
		q.mass_damping = float(g.mass_damping);
		q.stiffness_damping = float(g.stiffness_damping);
		q.tolerance = float(g.tolerance);
		q.lame = g.lame();
		q.iterations = g.iterations;
		q.esic = g.esic && predict && q.mode == Params::kSprings;
		q.strain_limit = g.strain_limit && q.mode == Params::kSprings && !q.esic;
		q.strain_passes = g.strain_passes;
		q.max_stretch = float(g.max_stretch);
		q.esic_length = float(g.EsicLength());
		q.newton_iterations = g.newton_iterations;
		q.projection_iterations = g.projection_iterations;
		q.projection_tolerance = float(g.projection_tolerance);
		q.esic_regularization = float(g.esic_regularization);
		Run(gpu, q, substeps, dt, drag, target, o, hooks, in_solver);
	}
	// GPU Corotated FEM on a soft body (after CreateTets()): one step with the
	// twin's material, gravity and mouse spring
	void Step(GpuCloth& gpu, const opencloth::ListCorotatedFem& t, const opencloth::Vec3& gravity, int substeps, opencloth::Real dt,
	          int drag, const opencloth::Vec3& target, const gpu_obstacles::Obstacles& o) {
		Params q;
		q.mode = Params::kTetrahedra;
		q.mouse = t.mouse;
		q.gravity = gravity;
		q.mass_damping = float(t.mass_damping);
		q.stiffness_damping = float(t.stiffness_damping);
		q.tolerance = float(t.tolerance);
		q.lame = opencloth::LameFromYoung(t.young, t.poisson);
		q.iterations = t.iterations;
		gpu_obstacles::Obstacles ob = o;
		if (!ob.coulomb) ob.friction = float(t.friction);
		Run(gpu, q, substeps, dt, drag, target, ob, nullptr);
	}

	// GPU Meshless Cloth (after CreateCells()): one step with the twin's
	// material, gravity and the mouse spring, the self-collision's hooks
	void Step(GpuCloth& gpu, const opencloth::MeshlessCloth& t, const opencloth::Vec3& gravity, const opencloth::MouseSpring& mouse,
	          int substeps, opencloth::Real dt, int drag, const opencloth::Vec3& target, const gpu_obstacles::Obstacles& o,
	          const SubstepHooks* hooks = nullptr, const SelfInSolver* in_solver = nullptr) {
		Params q;
		q.mode = Params::kCells;
		q.mouse = mouse;
		q.gravity = gravity;
		q.mass_damping = float(t.mass_damping);
		q.stiffness_damping = float(t.stiffness_damping);
		q.tolerance = float(t.tolerance);
		q.iterations = t.iterations;
		gpu_obstacles::Obstacles ob = o;
		if (!ob.coulomb) ob.friction = float(t.friction);
		Run(gpu, q, substeps, dt, drag, target, ob, hooks, in_solver);
	}

	void Run(GpuCloth& gpu, const Params& g, int substeps, opencloth::Real dt, int drag,
	         const opencloth::Vec3& target, const gpu_obstacles::Obstacles& o, const SubstepHooks* hooks, const SelfInSolver* in_solver = nullptr) {
		glDisable(GL_DEPTH_TEST);
		gpu.Forget();		// the drawing and the panel used OpenGL since the last step
		const float h = float(dt / substeps);
		const int ti = drag < 0 ? -1 : drag % width, tj = drag < 0 ? -1 : drag / width;
		auto loc = [&gpu](GLuint p, const char* name) { return gpu.Uniform(p, name); };
		const bool fem = g.mode == Params::kMembranes, body = g.mode == Params::kTetrahedra, shell = g.mode == Params::kCells;
		GLuint bp = fem ? b_fem : body ? b_tets : shell ? b_cells : b_pass;
		GLuint mp = fem ? multiply_fem : body ? multiply_tets : shell ? multiply_cells : multiply;
		if (body) in_solver = nullptr;		// no self-collision on a soft body
		if (in_solver) {		// b and A with the self-contacts (SELF_CONTACTS)
			const int k = fem ? 1 : shell ? 2 : 0;
			if (!self_b[k]) {
				const char* const defines[3] = { nullptr, "FEM", "CELLS" };
				std::string b_src = gpu_shaders::kImplicitEulerB, m_src = gpu_shaders::kImplicitEulerMultiply;
				if (defines[k]) { b_src = WithDefine(b_src.c_str(), defines[k]); m_src = WithDefine(m_src.c_str(), defines[k]); }
				self_b[k] = Program(kPassVertex, WithDefine(b_src.c_str(), "SELF_CONTACTS").c_str());
				self_multiply[k] = Program(kPassVertex, WithDefine(m_src.c_str(), "SELF_CONTACTS").c_str());
			}
			bp = self_b[k];
			mp = self_multiply[k];
		}
		// the springs' uniforms of the two passes that use them
		for (GLuint p : { bp, mp }) {
			gpu.Use(p);
			glUniform2i(loc(p, "grid"), width, rows);
			if (!body && !shell) {
				glUniform3f(loc(p, "rest"), g.rest[0], g.rest[1], g.rest[2]);
				glUniform3f(loc(p, "ks"), g.ks[0], g.ks[1], g.ks[2]);
				glUniform3f(loc(p, "kd"), g.kd[0], g.kd[1], g.kd[2]);
			}
			glUniform3f(loc(p, "mouse"), float(g.mouse.ks), float(g.mouse.kd), float(g.mouse.max_force));
			glUniform1f(loc(p, "h"), h);
			glUniform2i(loc(p, "drag_texel"), ti, tj);
			glUniform3f(loc(p, "drag_target"), float(target.x), float(target.y), float(target.z));
			if (fem || body) glUniform2f(loc(p, "lame"), float(g.lame.mu), float(g.lame.lambda));
		}
		gpu.Use(bp);
		glUniform3f(loc(bp, "gravity"), float(g.gravity.x), float(g.gravity.y), float(g.gravity.z));
		glUniform1f(loc(bp, "damping"), g.damping);
		if (fem || body || shell) {
			gpu.Use(mp);
			glUniform2f(loc(mp, "damping"), g.mass_damping, g.stiffness_damping);
		}
		if (fem) {
			gpu.Use(rotation);
			glUniform2i(loc(rotation, "grid"), width, rows);
		}
		if (shell)
			for (GLuint p : { cell_rotation, assemble }) {
				gpu.Use(p);
				glUniform2i(loc(p, "grid"), width, rows);
			}
		if (body) {
			gpu.Use(tet_rotation);
			glUniform2i(loc(tet_rotation, "grid"), width, rows);
			glUniform1i(loc(tet_rotation, "tet_count"), tet_count);
		}
		gpu.Use(update);
		glUniform1f(loc(update, "tol2"), g.tolerance * g.tolerance);
		gpu.Use(integrate);
		glUniform1f(loc(integrate, "h"), h);
		glUniform2i(loc(integrate, "drag_texel"), ti, tj);
		glUniform3f(loc(integrate, "drag_target"), float(target.x), float(target.y), float(target.z));
		o.Set(integrate, loc);
		const GLint held_time = loc(integrate, "held_time");
		if (g.strain_limit) {
			gpu.Use(strain);
			glUniform2i(loc(strain, "grid"), width, rows);
			glUniform3f(loc(strain, "rest"), g.rest[0], g.rest[1], g.rest[2]);
			glUniform1f(loc(strain, "max_stretch"), g.max_stretch);
			glUniform1f(loc(strain, "h"), h);
		}

		if (g.esic) {		// GPU ESIC's passes
			for (GLuint p : { constraints, gather, edge_multiply }) {
				gpu.Use(p);
				glUniform2i(loc(p, "grid"), width, rows);
				glUniform1f(loc(p, "L"), g.esic_length);
			}
			gpu.Use(predict);
			glUniform1f(loc(predict, "h"), h);
			glUniform2i(loc(predict, "drag_texel"), ti, tj);
			glUniform3f(loc(predict, "drag_target"), float(target.x), float(target.y), float(target.z));
			gpu.Use(velocity);
			glUniform1f(loc(velocity, "h"), h);
			gpu.Use(edge_multiply);
			glUniform1f(loc(edge_multiply, "regularization"), g.esic_regularization);
		}
		const GLint gather_apply = g.esic ? loc(gather, "apply") : -1, tol2 = loc(update, "tol2");

		const GLuint pins = gpu.pins.texture;
		for (int s = 0; s < substeps; s++) {
			if (hooks && hooks->begin) hooks->begin(s);
			if (in_solver) in_solver->begin(vel.texture);		// the self-contacts' pairs ahead
			const GLuint x = gpu.cur.texture;
			// GPU Corotated FEM: the triangles' rotations
			if (fem)
				gpu.PassN(rotation, { &rot[0], &rot[1], &rot[2], &rot[3] }, { { "x_tex", x }, { "tri0_tex", tri[0].texture }, { "tri1_tex", tri[1].texture } });
			// ... on a soft body: the tetrahedra's (tet-sized targets)
			if (body)
				gpu.PassN(tet_rotation, { &trot[0], &trot[1], &trot[2] },
				          { { "x_tex", x }, { "tet_tex", tet.texture }, { "dm0_tex", dm[0].texture }, { "dm1_tex", dm[1].texture }, { "dm2_tex", dm[2].texture } },
				          width, tet_rows);
			// GPU Meshless Cloth: each node's rotation, from the last (ping-pong)
			if (shell) {
				const int c0 = crot_k;
				crot_k = 1 - crot_k;
				gpu.PassN(cell_rotation, { &crot[crot_k][0], &crot[crot_k][1], &crot[crot_k][2] },
				          { { "x_tex", x }, { "support_heads_tex", support.heads.texture }, { "support_items_tex", support.items.texture },
				            { "frame0_tex", frame[0].texture }, { "frame1_tex", frame[1].texture }, { "frame2_tex", frame[2].texture },
				            { "rot0_tex", crot[c0][0].texture }, { "rot1_tex", crot[c0][1].texture }, { "rot2_tex", crot[c0][2].texture } });
			}
			const Target* cr = crot[crot_k];
			// ... and the blocks A_JQ = sum R K R^T, for the products of this substep
			if (shell)
				gpu.PassN(assemble, { &arow[0], &arow[1], &arow[2] },
				          { { "entry_heads_tex", entries.heads.texture }, { "entry_items_tex", entries.items.texture },
				            { "k0_tex", krow[0].texture }, { "k1_tex", krow[1].texture }, { "k2_tex", krow[2].texture },
				            { "rot0_tex", cr[0].texture }, { "rot1_tex", cr[1].texture }, { "rot2_tex", cr[2].texture } },
				          kBlocksWidth, a_rows);
			// b with the cells' textures (GPU Meshless Cloth)
			auto cells_pass = [&](GLuint program, const Target& out, const char* second, GLuint w) {
				gpu.Pass(program, out, { { "x_tex", x }, { second, w }, { "pin_tex", pins }, { "rest_tex", rest.texture },
				                         { "cells_heads_tex", cells.heads.texture }, { "cells_items_tex", cells.items.texture },
				                         { "support_heads_tex", support.heads.texture }, { "support_items_tex", support.items.texture },
				                         { "k0_tex", krow[0].texture }, { "k1_tex", krow[1].texture }, { "k2_tex", krow[2].texture },
				                         { "rot0_tex", cr[0].texture }, { "rot1_tex", cr[1].texture }, { "rot2_tex", cr[2].texture } });
			};
			// u = A w from the assembled blocks (GPU Meshless Cloth)
			auto cells_product = [&](GLuint w) {
				gpu.Pass(mp, u, { { "x_tex", x }, { "w_tex", w }, { "pin_tex", pins },
				                  { "pairs_heads_tex", pairs.heads.texture }, { "pairs_items_tex", pairs.items.texture },
				                  { "a0_tex", arow[0].texture }, { "a1_tex", arow[1].texture }, { "a2_tex", arow[2].texture },
				                  { "v_tex", vel.texture } });		// v_tex: the self-contacts' friction
			};
			// the lists on unit 15, past every pass's textures (the cells' 15 with v_tex)
			const int lists_unit = 15;
			// u = A w (with the membranes' textures for GPU Corotated FEM)
			auto product = [&](GLuint w) {
				if (in_solver) { gpu.Use(mp); in_solver->bind(mp, lists_unit); }
				if (shell) { cells_product(w); return; }
				if (fem)
					gpu.Pass(mp, u, { { "x_tex", x }, { "w_tex", w }, { "pin_tex", pins }, { "tri0_tex", tri[0].texture }, { "tri1_tex", tri[1].texture },
					                  { "area_tex", area.texture }, { "rot00_tex", rot[0].texture }, { "rot01_tex", rot[1].texture },
					                  { "rot10_tex", rot[2].texture }, { "rot11_tex", rot[3].texture }, { "v_tex", vel.texture } });
				else if (body)
					gpu.Pass(mp, u, { { "x_tex", x }, { "w_tex", w }, { "pin_tex", pins }, { "rest_tex", rest.texture },
					                  { "tets_heads_tex", tets.heads.texture }, { "tets_items_tex", tets.items.texture }, { "tet_tex", tet.texture },
					                  { "dm0_tex", dm[0].texture }, { "dm1_tex", dm[1].texture }, { "dm2_tex", dm[2].texture },
					                  { "rot0_tex", trot[0].texture }, { "rot1_tex", trot[1].texture }, { "rot2_tex", trot[2].texture } });
				else
					gpu.Pass(mp, u, { { "x_tex", x }, { "w_tex", w }, { "pin_tex", pins }, { "v_tex", vel.texture } });		// v_tex: the self-contacts' friction
			};
			// 1. b; 2. u = A v, then x, r, p
			if (in_solver) { gpu.Use(bp); in_solver->bind(bp, lists_unit); }
			if (shell)
				cells_pass(bp, b, "v_tex", vel.texture);
			else if (fem)
				gpu.Pass(bp, b, { { "x_tex", x }, { "v_tex", vel.texture }, { "pin_tex", pins }, { "tri0_tex", tri[0].texture }, { "tri1_tex", tri[1].texture },
				                  { "area_tex", area.texture }, { "rot00_tex", rot[0].texture }, { "rot01_tex", rot[1].texture },
				                  { "rot10_tex", rot[2].texture }, { "rot11_tex", rot[3].texture } });
			else if (body)
				gpu.Pass(bp, b, { { "x_tex", x }, { "v_tex", vel.texture }, { "pin_tex", pins }, { "rest_tex", rest.texture },
				                  { "tets_heads_tex", tets.heads.texture }, { "tets_items_tex", tets.items.texture }, { "tet_tex", tet.texture },
				                  { "dm0_tex", dm[0].texture }, { "dm1_tex", dm[1].texture }, { "dm2_tex", dm[2].texture },
				                  { "rot0_tex", trot[0].texture }, { "rot1_tex", trot[1].texture }, { "rot2_tex", trot[2].texture } });
			else
				gpu.Pass(bp, b, { { "x_tex", x }, { "v_tex", vel.texture }, { "pin_tex", pins } });
			product(vel.texture);
			int k = 0;
			gpu.PassTo(cg_framebuffer[k], 3, start,
			          { { "b_tex", b.texture }, { "u_tex", u.texture }, { "v_tex", vel.texture }, { "pin_tex", pins } });
			// 3. r.r and b.b
			reduction.Reduce(gpu, 1, cg[k][1].texture, b.texture, 0, &norms);
			// 4. the iterations
			for (int it = 0; it < g.iterations; it++) {
				product(cg[k][2].texture);
				reduction.Reduce(gpu, 0, cg[k][1].texture, cg[k][2].texture, u.texture, nullptr);
				gpu.PassTo(cg_framebuffer[1 - k], 3, update,
				          { { "x_tex", cg[k][0].texture }, { "r_tex", cg[k][1].texture }, { "p_tex", cg[k][2].texture },
				            { "u_tex", u.texture }, { "sums", reduction.result() }, { "norms", norms.texture } });
				k = 1 - k;
			}
			GLuint v_new = cg[k][0].texture;
			// GPU ESIC: x_0 = x + h v~, projected onto the constraints, v = (x_j - x) / h
			if (g.esic) {
				gpu.Pass(predict, xp[0], { { "x_tex", x }, { "v_tex", v_new }, { "pin_tex", pins } });
				xp_k = 0;
				gpu.Use(update);
				glUniform1f(tol2, g.projection_tolerance * g.projection_tolerance);
				for (int it = 0; it < g.newton_iterations; it++) {
					const GLuint xj = xp[xp_k].texture;
					gpu.Pass(constraints, b, { { "x_tex", xj } });
					int e = 0;		// (dC W dC^T) y = C from y = 0: r = C, p = C
					gpu.PassTo(cg_framebuffer[e], 3, start,
					           { { "b_tex", b.texture }, { "u_tex", zero.texture }, { "v_tex", zero.texture }, { "pin_tex", zero.texture } });
					reduction.Reduce(gpu, 1, cg[e][1].texture, b.texture, 0, &norms);
					for (int c = 0; c < g.projection_iterations; c++) {
						gpu.Use(gather);
						glUniform1i(gather_apply, 0);
						gpu.Pass(gather, this->g, { { "x_tex", xj }, { "w_tex", cg[e][2].texture }, { "pin_tex", pins } });
						gpu.Pass(edge_multiply, u, { { "x_tex", xj }, { "g_tex", this->g.texture }, { "w_tex", cg[e][2].texture }, { "pin_tex", pins } });
						reduction.Reduce(gpu, 0, cg[e][1].texture, cg[e][2].texture, u.texture, nullptr);
						gpu.PassTo(cg_framebuffer[1 - e], 3, update,
						           { { "x_tex", cg[e][0].texture }, { "r_tex", cg[e][1].texture }, { "p_tex", cg[e][2].texture },
						             { "u_tex", u.texture }, { "sums", reduction.result() }, { "norms", norms.texture } });
						e = 1 - e;
					}
					gpu.Use(gather);
					glUniform1i(gather_apply, 1);
					gpu.Pass(gather, xp[1 - xp_k], { { "x_tex", xj }, { "w_tex", cg[e][0].texture }, { "pin_tex", pins } });
					xp_k = 1 - xp_k;
				}
				gpu.Use(update);
				glUniform1f(tol2, g.tolerance * g.tolerance);
				gpu.Pass(velocity, b, { { "x_tex", x }, { "xj_tex", xp[xp_k].texture }, { "pin_tex", pins } });
				v_new = b.texture;
			}
			// 5. positions and the obstacles, into the spare position texture and
			// vel_spare; the held particles where they are at the substep's end
			gpu.Use(integrate);
			glUniform1f(held_time, o.time + float(s + 1) * h);
			gpu.PassN(integrate, { &gpu.spare, &vel_spare },
			          { { "x_tex", x }, { "v_tex", v_new }, { "pin_tex", pins }, { "held_tex", gpu.held.texture } });
			std::swap(gpu.cur, gpu.spare);
			std::swap(vel, vel_spare);
			// 6. strain limiting
			for (int pass = 0; g.strain_limit && pass < g.strain_passes; pass++) {
				gpu.PassN(strain, { &gpu.spare, &vel_spare },
				          { { "x_tex", gpu.cur.texture }, { "v_tex", vel.texture }, { "pin_tex", pins } });
				std::swap(gpu.cur, gpu.spare);
				std::swap(vel, vel_spare);
			}
			if (hooks && hooks->end) hooks->end(s);
			if (in_solver) in_solver->end();		// the bounds
		}
		gpu.Normals();
	}
};

}	// namespace gpu_cloth
