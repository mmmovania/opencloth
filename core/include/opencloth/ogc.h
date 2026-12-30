// Last modified: 30 December 2026
// opencloth/ogc.h: the contact sets of Offset Geometric Contact (#96; Chen,
// Hsu, Liu, Macklin, Yang and Yuksel, "Offset Geometric Contact", ACM
// Transactions on Graphics 44(4), SIGGRAPH 2025, doi:10.1145/3731205).
//
// The proximity tests (opencloth/proximity.h) take every vertex closer than
// the thickness to a triangle not its own: a vertex over the edge two
// triangles share is two contacts, pushed twice, and one over a vertex as
// many as there are triangles round it. OGC offsets each piece of a triangle,
// its vertices, its edges and its inside, by the contact radius r into a
// block of space (Eqs. 8 to 10), the blocks of a piece and of the pieces in
// it disjoint (local exclusiveness), and takes a vertex in contact with a
// piece only when the vertex is inside the piece's block (Eq. 12):
//   - a vertex u:  |x - x_u| <= r and (x - x_u) . (x_u - x_u') >= 0 for every
//     neighbour u' of u (Eq. 8; empty for a saddle vertex)
//   - an edge (a, b): within r, its foot p strictly inside the edge, and
//     (x - p) . (p - x_o) >= 0 for the far vertex o of each triangle on the
//     edge (Eq. 9)
//   - a triangle's inside: within r, the foot inside it (Eq. 10)
// So a vertex is in contact with at most one piece of a triangle, and a
// piece the triangles round it share is one contact, not one per triangle
// (the paper's Algorithm 1 skips a piece already found from a neighbouring
// triangle; here, so that every particle of a pair can tell on its own, as a
// GPU fragment must, a piece is taken only from its owner: the lowest
// numbered triangle it is in). The force is along x - c, c the closest point
// of the piece: normal to it.
// Two edges are in contact (Eq. 17) when their closest points are inside
// both (the edge blocks of Eq. 14 on both sides); with a closest point at an
// end it is a vertex against an edge or a triangle, which the vertex sets
// above hold, so it is not counted twice.
//
// OgcTopology keeps what the blocks need: each particle's neighbours, each
// edge's far vertices, the owner triangle of every vertex and edge.
// OgcVertexTriangle and OgcEdgeEdge filter the proximity tests' contacts:
// the same weights and normal, or false when OGC has no such contact.
// SelfCollision with 'ogc' gathers through them (opencloth/ccd.h).
//
// OgcContactEnergy is OGC's contact energy for a solver that minimizes one
// (VBD and AVBD, the paper's Algorithm 4): per contact, with d its distance
// and r the contact radius (the thickness),
//   g(d) = k/2 (r - d)^2             for tau <= d < r
//   g(d) = -k' log d + b             for 0 < d < tau        (Eqs. 18 to 20)
// tau = r/2 and k' = tau k (r - tau), so that g and g' are continuous. A
// particle with weight w in the contact (1 the vertex, minus its barycentric
// weight on the piece) gets the force -g'(d) w n and the Hessian block
// g''(d) w^2 n n^T (along the normal; the curvature of d left out, so it
// stays positive semidefinite). The pairs: those the proximity tests found
// within a reach where the particles may go (SelfCollision::Gather without
// 'ogc'); each, wherever the solver has the particles, is a contact if OGC
// has it there within r; one that has crossed since the step's start (a
// solver whose moves nothing bounds) has its normal to the side it started
// on and a negative distance (the barrier's strongest push back). The friction is lagged as IPC's [Li et al. 2020]
// (the paper's): the normal force lambda = -g'(d) of the positions as they
// are, on the pair's sliding u since the step's start (the weighted sum of
// its particles' moves, without its normal part), smoothed below eps:
//   f = -mu lambda f1(|u|)/|u| w u,  H += mu lambda f1(|u|)/|u| w^2 (I - n n^T)
// with f1(|u|)/|u| = 1/|u| sliding, 2/eps - |u|/eps^2 below eps (VBD's own
// contacts' friction, VbdSolver).
//
// For a position-based solver (XPBD's iterations, #96) the same contacts are
// hard constraints C = d - r >= 0 instead (OgcContactEnergy::Correct): a
// contact within r asks for dlambda = -C / S, S = sum_k w_k^2 m_k^-1 (zero
// compliance: XPBD's alpha = 0, PBD's hard constraint, so no multiplier is
// kept), and particle k's share m_k^-1 w_k dlambda n, which
// puts the pair at r; with friction the pair's sliding u since the step's
// start is taken back up to mu times the normal correction (position-based
// friction, Macklin, Mueller, Chentanez and Kim, "Unified Particle Physics
// for Real-Time Applications", SIGGRAPH 2014, Eqs. 24 and 25, one mu for
// static and kinetic): - m_k^-1 w_k min(|u| / S, mu dlambda) u / |u|. A particle takes the mean of its contacts' (Jacobi, as the GPU's
// fragments must), and the solver keeps it within OGC's displacement bounds
// after each iteration, so no pair crosses between the contacts' checks.
//
// For projective dynamics (#96) each contact is a projective term [Bouaziz
// et al. 2014, whose collisions are such temporary terms]: on the pair's
// z = sum_k w_k x_k, the energy 1/2 (z - p)^T M (z - p) with the projection
// p = r n + (z_start)_t (the normal part at r, the tangential part where the
// pair started: no sliding), M = k n n^T + k_f (I - n n^T), k OGC's
// stiffness and k_f = mu lambda f1(|u|)/|u| the lagged friction's (lambda =
// k (r - d), as the energy's). Its rows of the global step (for x - y):
// A_kl += w_k w_l M, b_k += w_k M (p - sum_l w_l y_l). OgcContactEnergy::
// Projections gives each contact's (PdSolver adds them to its matrix and
// solves it by conjugate gradients, the matrix no longer the one it
// factored); AddProjection gives one particle's row, as a Jacobi sweep
// takes it (GPU PD).
//
// For an implicit (backward Euler) step of the velocities, (M - h D - h^2 K)
// v' = M v + h f - h D v linearised at the positions x (#96: implicit Euler,
// corotated FEM, meshless cloth), each contact OGC has at x within r adds to
// b its push h f_c, f_c = -g'(d) w_k n on particle k, and to A the blocks
// h^2 w_k w_l M with M = g''(d) n n^T + c (I - n n^T): the energy's normal
// stiffness, and the lagged friction's c = mu (-g'(d)) f1(|u|)/|u| on the
// pair's sliding u = h (sum_k w_k v_k)_t that the velocities predict. The
// friction force is then -c h w (sum w v')_t: linear in v', so it is all in
// A. OgcContactEnergy::ImplicitTerms gives each contact's (OgcAddForces,
// OgcAddProduct and OgcAddDiagonal apply them); AddImplicit one particle's,
// as a fragment takes it (the GPU's). IMEX's filter is fixed, so there the
// contacts take each particle's own block, the coupling with the pair's
// other particles explicit (AddLocalImplicit): the particle solves
// (m I + h^2 D) v'' = m v' + h f_c - h^2 off, D = sum w^2 M and off =
// sum w M sum_{l != p} w_l v_l at the velocities before the step.
//
// The explicit methods (#96: explicit and semi-implicit Euler, midpoint,
// RK4, Verlet) take each contact OGC has at x within r as a force,
// AddExplicit: on particle p, with its weight w in the contact, w lambda n,
// lambda = -g'(d), and the lagged friction -w mu lambda f1(|u|) u/|u| on the
// sliding u = h (sum_l w_l v_l)_t. An explicit step is stable only while
// h^2 k / m stays small, and OGC's energy is stiff (k = 10^4 N/m, the
// barrier far stiffer below r/2), so each is capped for p's mass m:
// lambda <= kappa m / (h^2 w^2) (r - d), a spring's force that the step can
// take, and the friction at kappa m |rel_t| / (h w^2), what stops p's part
// of the sliding in one step, kappa = kOgcExplicitCap. The normal push is
// damped, max(lambda - c v_n, 0) with v_n = (sum_l w_l v_l) . n and c =
// zeta 2 sqrt(kappa) m / (h w^2), zeta = kOgcExplicitDamping of the capped
// spring's critical damping: undamped, the push is a stiff spring that
// switches on and off as the pair enters and leaves r, and the explicit
// step gained energy at each switch (a dropped vertex bounced ever higher).
// The bounds, not the force, keep the cloth from passing through itself;
// the force keeps the layers apart.

#pragma once

#include "opencloth/block_sparse.h"
#include "opencloth/broad_phase.h"
#include "opencloth/contact.h"

#include <cstdint>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

namespace opencloth {

struct OgcTopology {
	// particle i's neighbours (those an edge joins it to): neighbours[first[i]
	// .. first[i + 1])
	std::vector<int> first, neighbours;
	// per edge (CollisionMesh::edges' order) the far vertex of its triangles,
	// -1 for none (a border edge has one)
	std::vector<int> far0, far1;
	// the lowest numbered triangle each particle and each edge is in (-1: none)
	std::vector<int> vertex_owner, edge_owner;
	// an edge's number from its particles (the lower first)
	std::map<std::pair<int, int>, int> edge_of;
	std::map<std::tuple<int, int, int>, int> triangle_of;		// a triangle's number from its particles (sorted)
	void Build(const CollisionMesh& mesh);
	int Edge(int a, int b) const;
	int Triangle(int a, int b, int c) const;
};

// the block tests (Eqs. 8 and 9), for a point x: in vertex u's block, in
// edge (a, b)'s (e its number), its foot p given
bool InVertexBlock(const OgcTopology& topology, int u, const Points& x, const Vec3& point);
bool InEdgeBlock(const OgcTopology& topology, int e, const Points& x, const Vec3& point, const Vec3& foot);

// Vertex p against triangle t (its particles a, b, c), within 'reach': true
// with VertexTriangleProximity's contact if p is in the block of the piece
// of t closest to it and t is that piece's owner. 'start' as
// VertexTriangleProximity's (the normal's side when they touch).
bool OgcVertexTriangle(const OgcTopology& topology, int p, int t, int a, int b, int c, const Points& x, Real reach,
                       Contact& out, const Points* start = nullptr);
// Edge (p1, p2) against edge (q1, q2): true with EdgeEdgeProximity's contact
// if both closest points are inside their edges. With 'slack' > 0 (m; #91,
// the in-solver contacts' search: pairs that may become OGC's within the
// substep) also when the closest points of the two lines lie within slack of
// both edges (along each), or the edges are nearly parallel.
bool OgcEdgeEdge(int p1, int p2, int q1, int q2, const Points& x, Real reach, Contact& out, const Points* start = nullptr, Real slack = 0);
// the in-solver contacts' edge slack, times the thickness (#91): on scene 5's
// layers the lists it gives miss 0 to 5 of the ~2,430 OGC contacts a substep
// later (12 without it) and no particle has more pairs than they hold
constexpr double kOgcEdgeSlack = 0.05;
// the displacement bounds' standoff, times the thickness (#96;
// SelfCollision::Bounds, self_bound.frag): b = gamma max(d - standoff, 0),
// so two pieces never come nearer than the standoff, well above what single
// precision tells apart on the GPU (without it, touching layers close in to
// ~1e-9 m and rounding passes them through)
constexpr double kOgcStandoff = 1e-3;
// the explicit methods' cap on a contact's stiffness and friction, kappa
// (#96; AddExplicit, collision/ogc_implicit.glsl's OGC_FORCE)
constexpr double kOgcExplicitCap = 0.5;
// their contacts' damping, of the capped spring's critical damping (#96)
constexpr double kOgcExplicitDamping = 0.5;

// The contact 'c' (gathered by the above) where it is now, on the same
// piece: the vertex against the piece's closest point (a vertex, a segment
// or the triangle: the particles with a weight in c), or the two edges
// again; the normal along the closest points, from 'start' when they touch.
void OgcEvaluate(const Contact& gathered, const Points& x, Contact& out, const Points* start = nullptr);

// g's first and second derivatives at distance d (k the stiffness, r the
// radius; d at least r / 1000, a touching pair's)
void OgcEnergyDerivatives(Real d, Real k, Real r, Real& g1, Real& g2);

// a contact as a projective term (above): its particles and weights, M and p
struct OgcProjection {
	int i[4];
	Real w[4];
	Mat3 m;
	Vec3 target;
};

// a contact's terms in an implicit step (above): its particles and
// weights, its push f_c = -g'(d) n (particle k's: w_k f_c) and M
struct OgcImplicitTerm {
	int i[4];
	Real w[4];
	Vec3 force;
	Mat3 m;
};
// b += scale w_k f_c; y += scale w_k M sum_l w_l x_l; diag += scale w_k^2 M,
// on the free particles (inv_mass > 0)
void OgcAddForces(const std::vector<OgcImplicitTerm>& terms, Real scale, const Real* inv_mass, std::vector<Vec3>& b);
void OgcAddProduct(const std::vector<OgcImplicitTerm>& terms, Real scale, const Real* inv_mass, const std::vector<Vec3>& x, std::vector<Vec3>& y);
void OgcAddDiagonal(const std::vector<OgcImplicitTerm>& terms, Real scale, const Real* inv_mass, std::vector<Mat3>& diag);
// the terms' h^2 blocks for BlockJacobiPcg (the solvers whose block pattern
// does not join the pairs: CorotatedFem, MeshlessCloth); 'terms' must outlive it
void OgcImplicitExtra(const std::vector<OgcImplicitTerm>& terms, Real h, const Real* inv_mass, std::size_t n, BlockExtra& extra);

class OgcContactEnergy {
public:
	Real stiffness = Real(1e4);		// k (N/m)
	Real radius = Real(0.01);		// r: the contact radius
	Real friction = 0;				// mu
	Real friction_epsilon = Real(1e-4);	// eps (m): eps_v h, a step's sliding below which it is (smoothly) static
	// the pairs to watch: 'pairs' (contacts of the proximity tests, as
	// SelfCollision::Gather gives them) on mesh/topology, each particle's
	void Build(const CollisionMesh& mesh, const OgcTopology& topology, const std::vector<Contact>& pairs);
	// particle v's contacts' forces and Hessian blocks at x added to f and H
	// (start: the normal's side for a touching pair); how many contacts
	int Add(int v, const Points& x, const Points& start, Vec3& f, Mat3& H) const;
	// OGC's contacts as hard constraints (above): particle v's correction at
	// x, the mean of its contacts', into dx (0 for none); how many contacts
	int Correct(int v, const Points& x, const Points& start, const Real* inv_mass, Vec3& dx) const;
	// every particle's correction at x, for a Jacobi iteration (x += dx after)
	void Project(const Points& x, const Points& start, const Real* inv_mass, std::vector<Vec3>& dx) const;
	// OGC's contacts at x as projective terms (above), each once
	void Projections(const Points& x, const Points& start, std::vector<OgcProjection>& out) const;
	// particle v's row of them (a Jacobi sweep's, for x - y): A += w^2 M,
	// b += w M (p - sum_l w_l y_l), off += sum over the others l (free:
	// inv_mass > 0) of w w_l M (x_l - y_l); how many contacts
	int AddProjection(int v, const Points& x, const Points& start, const Points& y, const Real* inv_mass, Mat3& a, Vec3& b, Vec3& off) const;
	// OGC's contacts at x as terms of an implicit step for the velocities
	// (above; v: the velocities now, h the step), each once
	void ImplicitTerms(const Points& x, const Points& v, Real h, std::vector<OgcImplicitTerm>& out) const;
	// particle p's part of them, as a fragment takes it: with w null its push
	// sum w_p f_c into out, else sum w_p M sum_l w_l w(l) (A's contact part
	// times the vector w, before h^2); how many contacts
	int AddImplicit(int p, const Points& x, const Points& v, Real h, const Points* w, Vec3& out) const;
	// particle p's own block of them (IMEX's, above): its push f, D and off
	// added (v: the velocities before the step); how many contacts
	int AddLocalImplicit(int p, const Points& x, const Points& v, Real h, Vec3& f, Mat3& d, Vec3& off) const;
	// particle p's contact forces at x for an explicit step of h (above; v
	// the velocities there, 'mass' p's) added to f; how many contacts
	int AddExplicit(int p, const Points& x, const Points& v, Real h, Real mass, Vec3& f) const;
	// the contacts OGC has at x within r (start: where the substep began),
	// for drawing and counting (the ogc demos, the apps' contacts view):
	// each with its kind, kOgcVertexFace, kOgcVertexEdge, kOgcVertexVertex
	// (the piece of the triangle the vertex meets) or kOgcEdgeEdge
	enum { kOgcVertexFace = 0, kOgcVertexEdge = 1, kOgcVertexVertex = 2, kOgcEdgeEdge = 3 };
	void Contacts(const Points& x, const Points& start, std::vector<Contact>& out, std::vector<int>& kinds) const;
	std::size_t size() const { return pairs_.size(); }
	const int* PairParticles(std::size_t k) const { return pairs_[k].i; }		// pair k's four particles
private:
	const OgcTopology* topology_ = nullptr;
	struct Pair { int i[4]; int triangle; };		// a vertex and a triangle (its number), or (triangle -1) two edges
	std::vector<Pair> pairs_;
	std::vector<int> first_, list_;		// particle v's pairs: list_[first_[v] .. first_[v + 1])
	// pair q at x: true with its contact if OGC has it within r, the normal
	// and distance turned to the side it started on; v's weight in it
	bool Evaluate(const Pair& q, int v, const Points& x, const Points& start, Contact& c, Real& w) const;
	bool Evaluate(const Pair& q, const Points& x, const Points& start, Contact& c) const;		// the same, for the pair
	// contact c's projective term: M and p
	void Projection(const Contact& c, const Points& x, const Points& start, Mat3& m, Vec3& target) const;
	// contact c's implicit terms: f_c and M
	void Implicit(const Contact& c, const Points& v, Real h, Vec3& force, Mat3& m) const;
};

}	// namespace opencloth
