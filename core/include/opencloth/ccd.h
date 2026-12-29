// Last modified: 29 December 2026
// opencloth/ccd.h: continuous collision detection for self-collision (#28),
// moved from the 0.1 demo OpenCloth_PBD_SelfCollision_CCD.
//
// Within a step every particle moves on a straight line from its start x0 to
// its end x1, x(t) = x0 + t (x1 - x0), t in [0, 1]. A vertex can only pass
// through a triangle, or an edge through another edge, at a time when the four
// points are coplanar: a root of a cubic in t (Provot, "Collision and
// self-collision handling in cloth model dedicated to design garments",
// 1997; Bridson, Fedkiw and Anderson, "Robust Treatment of Collisions,
// Contact and Friction for Cloth Animation", SIGGRAPH 2002). At each root the
// closest points tell whether they really touch. When the motion is tiny and
// the points nearly coplanar, the cubic is all rounding, so a backup compares
// the side of the triangle (or edge) at the start and at the end. The tests
// compute in double, whatever opencloth::Real is.
//
// SelfCollision resolves a step: it moves the end positions until no pair
// crosses or ends closer than the thickness, in a few passes of
// ApplyContactPosition. What still crosses afterwards goes into rigid impact
// zones (#36; Provot 1997, Bridson et al. 2002): the particles of each
// crossing pair are merged into a zone, and each zone moves over the step as
// a rigid body with its particles' momentum (the mass-weighted mean motion
// and the rotation of their angular momentum, from their start positions,
// which are free of intersections, so a zone cannot cross itself); a zone
// still crossing another merges with it, again, until nothing crosses or
// zone_iterations are used. Whatever still crosses then is put back at its
// start position (the last fail-safe; the start is free of intersections,
// so this always ends, at worst with everything involved where it
// started).
#pragma once

#include "opencloth/broad_phase.h"
#include "opencloth/contact.h"
#include "opencloth/ogc.h"
#include "opencloth/vec3.h"

#include <memory>
#include <vector>

namespace opencloth {

// the roots in [0, 1] of c3 t^3 + c2 t^2 + c1 t + c0, in increasing order;
// three samples (0, 0.5, 1) when all coefficients vanish
int CubicRoots(double c3, double c2, double c1, double c0, double roots[3]);

// Vertex p and triangle (a, b, c) moving from x0 to x1: true if the vertex
// passes through the triangle, or ('proximity') ends closer than 'thickness'.
// The contact's weights are those of the closest points then; its normal
// points to the side the vertex started on.
bool VertexTriangleCcd(int p, int a, int b, int c, const Points& x0, const Points& x1, Real thickness, bool proximity,
                       Contact& out);
// Edge (p1, p2) and edge (q1, q2): the same; the normal points from the first
// edge to the second at the start.
bool EdgeEdgeCcd(int p1, int p2, int q1, int q2, const Points& x0, const Points& x1, Real thickness, bool proximity,
                 Contact& out);

// The edge-triangle pairs (sharing no particle) where the edge properly
// crosses the triangle: a cloth without self-intersection has none. A BVH over
// the triangles keeps it fast enough to run after every frame (#48).
std::size_t CountIntersections(const CollisionMesh& mesh, const Points& x);

// The same pairs, each with where the edge crosses: at s along it (from its
// first particle) and on the triangle's side d0 and d1 of its two ends
// (signed distances along the triangle's unit normal n).
struct Intersection {
	int edge = 0, triangle = 0;
	Real s = 0, d0 = 0, d1 = 0;
	Vec3 n;
};
void FindIntersections(const CollisionMesh& mesh, const Points& x, std::vector<Intersection>& out);

// Untangling a cloth that already passes through itself (#37), after the
// global intersection analysis of Baraff, Witkin and Kass ("Untangling
// cloth", SIGGRAPH 2003). The intersection curves cut the cloth along the
// edges that cross a triangle; the particles are flood-filled into regions
// that do not cross a cut edge. A closed curve encloses a region of the
// cloth that has gone through the other layer: every region but the
// largest. Each crossing edge with one end in such a region has that end
// moved back through the triangle to the side its other end is on, the
// thickness beyond it. Where a curve runs off the cloth's border it encloses
// nothing (both ends in the largest region): the end that is less deep
// goes back through instead, the shorter way. One round; the cloth's
// constraints carry the rest of a region along, and the next step's round
// takes what still crosses. Returns how many pairs crossed.
struct UntangleStats {
	std::size_t intersections = 0;	// crossing edge-triangle pairs found
	std::size_t regions = 0;		// regions that went through (every one but the largest)
	std::size_t moved = 0;			// particles moved back
};
// What Untangle() found, for drawing it: the cut edges (mesh edge indices),
// the particles of the regions that went through, and the particles moved.
struct UntangleDebug {
	std::vector<int> cut_edges;
	std::vector<int> through;
	std::vector<int> moved;
	void clear() { cut_edges.clear(); through.clear(); moved.clear(); }
};
UntangleStats Untangle(const CollisionMesh& mesh, Real* x, Real* y, Real* z, const Real* inv_mass, Real thickness,
                       UntangleDebug* debug = nullptr);

struct SelfCollisionStats {
	std::size_t contacts = 0;		// found in the first pass
	int passes = 0;					// resolve passes used
	std::size_t zones = 0;			// rigid impact zones at the end
	std::size_t zone_particles = 0;	// particles in them
	int zone_iterations = 0;		// times the zones were moved (and merged)
	std::size_t frozen = 0;			// particles put back at their start by the fail-safe
};

class SelfCollision {
public:
	Real thickness = Real(0.01);	// the distance kept between pieces of cloth (m)
	int passes = 2;					// resolve passes (detection, then sweeps) before the fail-safe
	int sweeps = 4;					// times a pass applies its contacts (Gauss-Seidel)
	Real max_correction = Real(0.1);	// the furthest a contact moves a particle in one pass (m)
	bool impact_zones = true;		// rigid impact zones before the last fail-safe
	int zone_iterations = 20;		// times the zones are merged and moved before it
	// ApplyGathered() and ApplyGatheredFriction() in Jacobi form, as the GPU
	// computes them (shaders/collision/self_push.frag, self_friction.frag;
	// #76): every pair from the positions before the call, each particle
	// moved by the mean of what its pairs ask; the friction in one sweep, a
	// pair pressed by how far the pushes moved it apart since Gather(); the
	// edges of a pair in the order of their particles
	bool jacobi = false;
	// Gather() through Offset Geometric Contact's sets (opencloth/ogc.h,
	// #96): a vertex in contact only with the one piece of a triangle whose
	// block holds it, a piece shared by triangles once, two edges only by
	// their insides; the responses unchanged (a particle with no weight in a
	// contact is not in it: not counted in Jacobi's means)
	bool ogc = false;
	// with ogc: OgcEdgeEdge's slack (m; #91): the in-solver contacts' search
	// keeps the edge pairs that may become OGC's within the substep
	Real ogc_edge_slack = 0;

	// the cloth's triangles and edges; the broad phase is a refitted BVH
	// unless another is given
	void Init(const Cloth& cloth, std::unique_ptr<BroadPhase> broad = nullptr);

	// x0: the positions at the start of the step, free of intersections; x1:
	// the end, moved in place. frozen (optional, one per particle): 1 for the
	// particles the fail-safe put back at x0, whose velocity the solver may
	// want to reset (an impact zone's particles are not: their motion is the
	// zone's, and a velocity from it is right).
	SelfCollisionStats Resolve(const Points& x0, Real* x1, Real* y1, Real* z1, const Real* inv_mass,
	                           std::vector<char>* frozen = nullptr);

	// For solvers that iterate (PBD): the pairs closer than thickness + margin
	// at x1 (their normals from x0), to keep apart inside the solver's
	// iterations with ApplyGathered(), together with its other constraints, so
	// that stacks of cloth settle; Resolve() afterwards still checks the motion.
	std::size_t Gather(const Points& x0, const Points& x1, Real margin);
	// Offset Geometric Contact's displacement bounds (#95, #96; the GPU's
	// self_bound.frag): each particle's b = gamma max(min(d_v, d_T, d_E) -
	// standoff, 0), d_v its distance to the nearest triangle not its own, d_T
	// its triangles' to the nearest vertex not theirs, d_E its edges' to the
	// nearest edge, each at most 'query' (found through the broad phase within
	// it), the standoff kOgcStandoff times the thickness; a particle that
	// moves at most its bound cannot pass through the cloth, nor come nearer
	// than the standoff. Leaves the gathered contacts as they were.
	void Bounds(const Points& x, Real query, Real gamma, std::vector<Real>& out);
	// (each call runs through the pairs the other way round from the last, so
	// that their order does not push the cloth one way)
	void ApplyGathered(Real* x, Real* y, Real* z, const Real* inv_mass);
	// Coulomb friction between the gathered pairs (once, after the
	// iterations): their sliding since x0 shrinks by up to 'friction' times
	// the deeper of how far inside the thickness they were at x1 and all
	// ApplyGathered()'s pushes on them since Gather() (the weight of the
	// layers above pressing on them; counted up to a thickness, as more is
	// the pair crushed, not pressed); all of it while shorter
	void ApplyGatheredFriction(const Points& x0, Real friction, Real* x, Real* y, Real* z, const Real* inv_mass);
	const std::vector<Contact>& gathered() const { return gathered_; }

	const CollisionMesh& mesh() const { return mesh_; }
	const OgcTopology& ogc_topology() const { return ogc_topology_; }
	// the last Resolve()'s impact zones, for drawing them: per particle its
	// zone (0, 1, ...), or -1 outside every zone of two or more
	const std::vector<int>& zones() const { return zone_ids_; }
	BroadPhase& broad_phase() { return *broad_; }

private:
	CollisionMesh mesh_;
	OgcTopology ogc_topology_;
	std::unique_ptr<BroadPhase> broad_;
	std::vector<Box> boxes_, tight_, tight_triangles_, tight_edges_;
	Candidates candidates_;
	std::vector<Contact> contacts_, gathered_;
	std::vector<Real> pressed_;			// per gathered pair: ApplyGathered()'s pushes on it since Gather()
	std::vector<Real> pushed_, used_;		// per gathered pair: how far inside the thickness it was, and
											// how much of its sliding friction took back
	Vec3Array sum_;							// jacobi: per particle the sum of what its pairs ask
	std::vector<int> hits_;					// jacobi: and how many asked
	void ApplyMean(Real* x, Real* y, Real* z);	// jacobi: each particle moved by the mean
	bool backwards_ = false;
	std::vector<int> zone_;		// impact zones: union-find parents
	std::vector<int> zone_ids_;	// zones()
	int Zone(int i);
	// moves every zone of two or more particles rigidly from x0; how many zones
	std::size_t MoveZones(const Points& x0, Real* x, Real* y, Real* z, const Real* inv_mass, std::size_t& particles);
	// Detect()'s results kept for the next one on the same candidates: per
	// candidate pair its contact in kept_ (-1: none), the positions x1 they
	// were found at, the proximity test's setting
	std::vector<int> found_vt_, found_ee_;
	std::vector<Contact> kept_;
	Vec3Array kept_x1_;
	std::vector<char> moved_;		// per particle: moved since then
	bool kept_proximity_ = false, kept_valid_ = false;
	// the positions x1 the last broad phase (in this Resolve()) ran on, its margin
	Vec3Array candidates_x1_;
	Real candidates_margin_ = 0;
	bool candidates_valid_ = false;
	void KeepCandidates(const Points& x1, Real margin);
	// the fail-safe's candidates, from the last broad phase's and the edges
	// that moved since (see ccd.cpp)
	void FailSafeCandidates(const Points& x0, const Points& x1);
	std::vector<int> vt_, ee_, found_, partners_, vt_start_;
	std::vector<char> edge_moved_;
	// candidates: true to run the broad phase again (boxes grown by 'margin'),
	// false to keep its last pairs
	void Detect(const Points& x0, const Points& x1, bool proximity, bool candidates, Real margin, std::vector<Contact>& out);
};

}	// namespace opencloth
