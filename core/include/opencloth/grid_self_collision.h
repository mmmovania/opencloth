// Last modified: 23 December 2026
// opencloth/grid_self_collision.h: the self-collision of the GPU methods
// (#76) as a fragment shader computes it (shaders/pbd/self_collision.frag),
// on the CPU, to check the GPU against; web/app/core.js has the same.
//
// The cloth is one or more grids of 'columns' x 'rows' particles one after
// another (contact scene 5's three layers), each quad (i, j) split in two
// triangles along alternating diagonals as MakeGrid's (the quad's first
// corner i + j even: along i0-i3; odd: along i1-i2, i and j counted in its
// own grid). In one Jacobi pass, each free particle p is pushed out of every
// triangle that is not its own and over which it lies, when it is closer
// than 'thickness' to the triangle's plane on its side, or has passed through
// the triangle by at most 'max_depth' (deeper: it was not this triangle it
// passed through). Its side is the one it was on at the substep's start
// ('prev') if it lay over the triangle then; one that came from beside the
// triangle is on the side it is on now (it went round the edge, not
// through). The push is along the
// triangle's normal, to 'thickness' on that side; a particle pushed by
// several triangles moves by the mean of the pushes. Only the particle
// moves, not the triangle's corners: a fragment writes only its own texel,
// and each corner is pushed in its turn as a particle. Its velocity relative to the triangle (Verlet's x - x_prev, less the
// triangle's at the point under it) loses what moves it towards the triangle,
// the mean over the triangles too: the previous positions change with the
// positions, so that the push does not become a velocity; and Coulomb's
// friction ('friction' times what the push and that took) slows it along the
// triangle.
//
// Pass() looks at every triangle (it is the check); the GPU finds them
// through the spatial hash of the positions at the frame's start, with cells
// at least Reach() wide.
#pragma once

#include "opencloth/vec3.h"

#include <cstddef>
#include <vector>

namespace opencloth {

struct GridSelfCollision {
	int columns = 0, rows = 0;			// one grid's
	Real thickness = Real(0.01);		// kept from the other layers (m)
	Real max_depth = Real(0.05);		// deepest a particle is taken to have passed through (m)
	Real friction = Real(0.3);			// Coulomb's, between the layers

	// the corners of the two triangles of the quad whose first corner is
	// particle k; false if k is on its grid's last column or row
	bool QuadTriangles(int k, int tri[2][3]) const;
	// how far, at 'start', a particle can be from the first corner of a
	// triangle it is pushed out of: the quad's diagonal (stretched up to
	// 20 %), the depth, and twice 'motion' (how far the particle and the
	// corner may each have moved since 'start'); the hash's cells at least this
	Real Reach(Real spacing, Real motion) const;
	// one pass: 'out' and 'out_prev' from 'x' and 'prev' (n particles; the
	// positions now and at the substep's start); pinned[k] nonzero: particle
	// k stays
	void Pass(const std::vector<Vec3>& prev, const std::vector<Vec3>& x,
	          const std::vector<unsigned char>& pinned, std::vector<Vec3>& out, std::vector<Vec3>& out_prev) const;
};

}	// namespace opencloth
