// Last modified: 17 December 2026
// opencloth/cloth.h: the cloth data shared by the solvers, with no OpenGL and no
// other dependency than the C++ standard library.
//
//   ParticleData   positions, velocities, masses and inverse masses, one array
//                  per component (structure of arrays), so a solver loop or a
//                  GPU buffer reads one contiguous array per quantity
//   Cloth          the particles plus the mesh: edges (structural and shear
//                  links with their rest lengths), triangles, bending triples,
//                  tetrahedra (a soft body, opencloth/tet_mesh.h) and the list
//                  of pinned particles
//   MakeGrid()     builds a rectangular cloth of nx x ny quads in any plane
//
// The particle, edge, triangle and bending orders are those the demos use, so a
// demo can move to this data without changing its results. See core/README.md.
#pragma once

#include "opencloth/real.h"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace opencloth {

// ---------------------------------------------------------------- arrays
// n 3D vectors as three arrays, for per-particle quantities a solver keeps
// besides the particle data: forces, predicted positions, saved states
struct Vec3Array {
	std::vector<Real> x, y, z;

	std::size_t size() const { return x.size(); }
	// n zero vectors
	void resize(std::size_t n) { x.assign(n, Real(0.0)); y.assign(n, Real(0.0)); z.assign(n, Real(0.0)); }
	void set(std::size_t i, Real vx_, Real vy_, Real vz_) { x[i] = vx_; y[i] = vy_; z[i] = vz_; }
};

// ---------------------------------------------------------------- particles
// Particle i is (x[i], y[i], z[i]) with velocity (vx[i], vy[i], vz[i]).
// inv_mass[i] is 1/mass[i], or 0 for a particle the solver must not move
// (pinned, or moved by the demo itself). Units: m, m/s, kg, 1/kg.
struct ParticleData {
	std::vector<Real> x, y, z;
	std::vector<Real> vx, vy, vz;
	std::vector<Real> mass;
	std::vector<Real> inv_mass;

	std::size_t size() const { return x.size(); }
	// n particles at the origin, at rest, with zero mass
	void resize(std::size_t n);
	void set_position(std::size_t i, Real px, Real py, Real pz) { x[i] = px; y[i] = py; z[i] = pz; }
	void set_velocity(std::size_t i, Real ux, Real uy, Real uz) { vx[i] = ux; vy[i] = uy; vz[i] = uz; }
	// sets the mass and the inverse mass together
	void set_mass(std::size_t i, Real m);
	// distance between particles a and b
	Real distance(std::size_t a, std::size_t b) const;
};

// ---------------------------------------------------------------- mesh
enum class EdgeKind : std::uint8_t {
	Structural,		// between grid neighbours along a row or a column
	Shear			// across a quad, both diagonals
};

struct Cloth {
	ParticleData particles;

	// links kept at their rest length by springs or distance constraints:
	// edge e joins edges[2e] and edges[2e+1]
	std::vector<std::uint32_t> edges;
	std::vector<Real> edge_rest;			// rest length of each edge (m)
	std::vector<EdgeKind> edge_kind;

	// triangles for rendering and collisions: triangle t is
	// triangles[3t], triangles[3t+1], triangles[3t+2]. In a grid from
	// MakeGrid() they all face the same way: (p1-p0) x (p2-p0) points along
	// axis_v x axis_u, as in the demos
	std::vector<std::uint32_t> triangles;

	// bending: particles two apart along a row or a column, with the particle
	// between them. Triple b is (bending[3b], bending[3b+1], bending[3b+2]) =
	// (end a, end b, middle). Mass-spring demos put a bend spring between the
	// two ends, PBD demos a triangle bending constraint on all three.
	std::vector<std::uint32_t> bending;
	std::vector<Real> bending_rest;		// distance between the two ends at rest (m)

	// tetrahedra, for a volumetric (soft) body: tetrahedron t is tets[4t] ..
	// tets[4t+3], with positive volume (x3 on the side of x0 x1 x2 that
	// (x1 - x0) x (x2 - x0) points to). Empty for a cloth. A body made by
	// MakeTetBlock() has its surface in 'triangles' (facing outwards) and the
	// tetrahedra's edges in 'edges', so everything that works on a cloth's
	// particles, edges and triangles (collision, picking, drawing, springs and
	// distance constraints) works on it too.
	std::vector<std::uint32_t> tets;

	// particles held still: inverse mass 0, mass kept for Unpin()
	std::vector<std::uint32_t> pinned;

	std::size_t num_particles() const { return particles.size(); }
	std::size_t num_edges() const { return edge_kind.size(); }
	std::size_t num_triangles() const { return triangles.size() / 3; }
	std::size_t num_bending() const { return bending_rest.size(); }
	std::size_t num_tets() const { return tets.size() / 4; }

	// pins particle i (does nothing if it is already pinned)
	void Pin(std::uint32_t i);
	// releases particle i: its inverse mass is 1/mass again
	void Unpin(std::uint32_t i);
	bool IsPinned(std::uint32_t i) const;

	// recomputes edge_rest and bending_rest from the current positions
	void ComputeRestLengths();

	// adds another cloth's particles, links, triangles, bending triples,
	// tetrahedra and pins after this one's (its indices shifted by num_particles()): several
	// pieces of cloth in one, for scenes where they collide with each other
	void Append(const Cloth& other);
};

// the unique edges of a triangle list, each as (lower index, higher index), in
// order of first appearance: the mesh edges a collision detector tests, which
// unlike Cloth::edges have one diagonal per quad and no shear cross
std::vector<std::uint32_t> UniqueTriangleEdges(const std::vector<std::uint32_t>& triangles);

// ---------------------------------------------------------------- grid
enum class Diagonal {
	Alternating,	// the quads' diagonals alternate like a checkerboard (the demos)
	Uniform			// every quad split along the same diagonal
};

// A rectangular cloth of nx x ny quads. Particle (i, j), 0 <= i <= nx along u
// and 0 <= j <= ny along v, has index j*(nx+1) + i and sits at
//     origin + (i/nx)*size_u*axis_u + (j/ny)*size_v*axis_v
// axis_u and axis_v are normally unit length and at right angles.
struct GridDesc {
	int nx = 20, ny = 20;					// quads along u and v (at least 1 each)
	Real size_u = Real(4.0), size_v = Real(4.0);		// size of the cloth (m)
	Real origin[3] = {-Real(2.0), Real(5.0), Real(0.0)};	// position of particle (0, 0)
	Real axis_u[3] = {Real(1.0), Real(0.0), Real(0.0)};	// direction of increasing i
	Real axis_v[3] = {Real(0.0), Real(0.0), Real(1.0)};	// direction of increasing j
	Real gsm = Real(200.0);						// fabric weight (g/m^2), gives the masses
	Diagonal diagonal = Diagonal::Alternating;
	bool shear = true;						// add the shear edges
	bool bend = true;						// add the bending triples
};

// Builds the cloth: positions, zero velocities, lumped masses (every quad gives
// a quarter of its mass to each corner, so the cloth weighs gsm times its
// area), structural and shear edges, triangles and bending triples, all with
// rest lengths from the flat grid. Nothing is pinned.
Cloth MakeGrid(const GridDesc& desc);

// index of particle (i, j) of a grid with nx quads along u
inline std::uint32_t GridIndex(int nx, int i, int j) { return std::uint32_t(j * (nx + 1) + i); }

}	// namespace opencloth
