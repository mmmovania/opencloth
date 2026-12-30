// Last modified: 30 December 2026
// opencloth/delaunay.h: a square cloth on an irregular triangle mesh (#97,
// SBD's figure 3: "triangle meshes with highly non-regular tessellations").
//
//   points     the square's corners and its sides cut into pieces of about
//              'spacing' (or 'boundary_spacing'), then points thrown at random inside it (a seeded
//              xorshift32, darts kept at least 'spacing' from every point so
//              far: Poisson disk sampling), so the triangles come out about
//              the same size but in no pattern
//   triangles  their Delaunay triangulation (Bowyer and Watson): no point
//              inside any triangle's circumcircle, so no needlessly thin
//              triangles
//   cloth      the mesh as a Cloth: each vertex the mass of a third of its
//              triangles' areas, the triangles' edges as structural edges,
//              and bending triples where a grid has its rows and columns:
//              at each vertex, the pairs of neighbours that lie most nearly
//              on a straight line through it
//
// Everything is in double, in the same order as web/app/core.js's
// makeDelaunaySheet, so the C++ and the web page make the same mesh.
#pragma once

#include "opencloth/cloth.h"

#include <cstdint>
#include <vector>

namespace opencloth {

struct DelaunaySheetDesc {
	double size = 1.0;				// the square's side (m)
	double spacing = 1.0 / 24;		// about the triangles' edge (m): 25 points along a side
	double boundary_spacing = 0;	// the sides' points' spacing, if not 0 (else 'spacing'): fine sides
									// round a coarse inside give long thin triangles (PD's figure 5)
	std::uint32_t seed = 1;			// the random points'
	Real origin[3] = { 0, 0, 0 };	// the corner u = v = 0
	Real axis_u[3] = { 1, 0, 0 };	// the square's sides, unit vectors
	Real axis_v[3] = { 0, 0, 1 };
	Real gsm = 200;					// fabric weight (g/m^2)
};

// the points (u, v pairs in [0, size]^2) of a sheet: the corners and the
// sides first, then the random ones
std::vector<double> DelaunaySheetPoints(const DelaunaySheetDesc& desc);
// the Delaunay triangulation of 2D points (x, y pairs): three indices a
// triangle, each counterclockwise
std::vector<std::uint32_t> DelaunayTriangulate(const std::vector<double>& xy);
// the sheet as a cloth (its triangles facing along axis_v x axis_u, as MakeGrid's)
Cloth MakeDelaunaySheet(const DelaunaySheetDesc& desc);

}	// namespace opencloth
