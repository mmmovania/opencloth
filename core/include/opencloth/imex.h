// Last modified: 31 December 2026
// opencloth/imex.h: implicit-explicit (IMEX) integration of a mass-spring
// cloth, after Desbrun, Schröder and Barr, "Interactive Animation of
// Structured Deformable Objects", Graphics Interface 1999, as in the 0.1 demo
// OpenCloth_IMEX.
//
// Implicit Euler solves (M - h^2 df/dx) dv = h f every step, with df/dx
// changing as the springs turn. IMEX splits a spring's force into a linear
// part, -ks (x_a - x_b), whose derivative never changes, and the rest, which
// is treated explicitly. The linear part makes one constant matrix,
//
//     A = M + h^2 L,     L = the springs' ks-weighted Laplacian
//                            (L(a, a) += ks, L(a, b) -= ks per spring),
//
// the same for x, y and z, so it is factored once (BandedCholesky) and each
// step only filters the forces:
//
//     predictor   dv = h A^-1 f              (spreads each force over the cloth)
//     corrector   v += dv - w x (x - x_g)    (w: the spurious rotation, below)
//                 x += h v
//
// The filter treats every spring as if its rest length were zero, so it does
// not know which way a spring points; on a cloth that turns, it adds angular
// momentum that the forces never had. The corrector measures that angular
// momentum about the centre of mass x_g, dL = sum (x_i - x_g) x h (f'_i - f_i)
// with f' = M A^-1 f the filtered forces, and removes it as a rigid rotation,
// w = I^-1 dL with I the cloth's inertia tensor. The cloth's angular momentum
// then changes exactly as the true forces say.
//
// That is for a free cloth. A held one (rotation_about_held, on) also turns
// by its holds' forces, which are not in f, so the angular momentum about the
// centre of mass is no measure of the filter's error (with it a cloth hanging
// by one corner gained energy every step, and at 1,000 N/m blew up: #97, the
// paper's figure 7). The holds have no moment about themselves, though
// (HeldPivot), so the corrector measures there instead:
//     one held point (or all at one place): dL and I about it, w = I^-1 dL
//     held points in a line: about the line only, w = a (a.dL) / (a.I a)
//     held points not in a line: they take any rotation, w = 0
// false: always about the centre of mass, as the 0.1 demo (test_solvers).
//
// Fixed particles (inverse mass 0) neither move nor count in the corrector's
// inertia, and are fixed in the filter: their springs hold the free particles
// in full and none of the filtered force goes to them.
//
// The springs' damping (implicit_damping, on): the 0.1 demo takes it in f,
// explicitly, which blows up once a light particle's kd h / m passes 2 (the
// twisted ribbon's 0.1 g particles, kd 2). Imex then takes it out of f and,
// after the filtered step, applies it to each spring exactly: the two ends'
// relative velocity along the spring decays by exp(-kd h (1/m_a + 1/m_b)),
// one spring after another. Each such change slows only the stretching of
// its spring, keeps the momentum and the angular momentum (it acts along the
// line between the two), and cannot add energy, so it is stable for any kd,
// h and mass. (Putting kd in the filter instead, A = M + h^2 L + h D, was
// stable too, but the filter is the same in every direction: it damped the
// cloth's sliding and folding as well, and a light cloth no longer slid
// through the funnel of the contact benchmarks.)
// With self_contacts (#96, OGC's contact model) the cloth's contacts with
// itself are in the step too: the filter is fixed, so each particle takes
// them on its own block after the filtered step (OgcContactEnergy::
// AddLocalImplicit: (m I + h^2 D) v'' = m v' + h f_c - h^2 off, the pair's
// other particles at the velocities before the step), before x += h v.
// A step of the 0.1 demo (8 substeps): ComputeForces, Imex::Step,
// CollideGround, CollideEllipsoid (v = 0), LimitStrain.
#pragma once

#include "opencloth/banded_cholesky.h"
#include "opencloth/cloth.h"
#include "opencloth/mass_spring.h"
#include "opencloth/ogc.h"

#include <vector>

namespace opencloth {

// where the corrector measures the angular momentum the filter added: mode
// kFree about the centre of mass (nothing held), kPoint about 'point', kAxis
// about the line through 'point' along 'axis' (a unit vector), kNone not at
// all (the held points take any rotation)
struct HeldPivot {
	enum Mode { kFree, kPoint, kAxis, kNone } mode = kFree;
	Vec3 point, axis;
};
// the pivot of p's held particles (inverse mass 0): none, one place (within
// 1e-9 m), in a line (within 1e-6 of their spread), or not
HeldPivot FindHeldPivot(const ParticleData& p);
// the rotation that removes dL, I the inertia tensor about the pivot (0 when
// singular, or for kNone)
Vec3 CorrectorRotation(const HeldPivot& pivot, const Mat3& inertia, const Vec3& dl);

class Imex {
public:
	bool correct_rotation = true;	// the corrector; off shows the rotation the filter adds
	bool rotation_about_held = true;	// the corrector about the held particles (above); false: the centre of mass, as 0.1
	// The springs' damping applied exactly per spring after the filtered
	// step, stable for any kd h / m (above); false: explicitly in f, as the
	// 0.1 demo (and Desbrun et al.) did
	bool implicit_damping = true;
	// The pinned particles in the filter as free ones, as the 0.1 demo had
	// them (test_solvers compares with it); false: a pinned particle's springs
	// hold the free one in full and nothing reaches the pinned one (the
	// twisted ribbon's held ends blew up otherwise). Call Init after a change.
	bool pins_in_filter = false;
	const OgcContactEnergy* self_contacts = nullptr;		// the self-contacts (#96), or none

	// the filter A = M + h^2 L for these particles' masses and springs, at step h
	void Init(const ParticleData& p, const std::vector<Spring>& springs, Real h);
	// One step: f must hold the forces of the current state (ComputeForces).
	// Builds the filter again if h or the number of particles changed since
	// Init (after a change of the springs' ks, call Init).
	void Step(ParticleData& p, const Vec3Array& f, Real h);

	// the filter's size, bandwidth and step, for display
	std::size_t FilterSize() const { return filter_.size(); }
	std::size_t FilterBandwidth() const { return filter_.bandwidth(); }
	Real FilterStep() const { return h_; }
	// the angular velocity the corrector removed in the last step (rad/s)
	Vec3 LastCorrection() const { return last_w_; }

private:
	struct Link { int a, b; Real ks, kd; };
	std::vector<Link> links_;
	std::vector<Real> mass_;
	std::vector<char> fixed_;		// pinned particles (inv_mass 0) when the filter was built
	Real h_ = 0;
	bool ready_ = false;
	BandedCholesky filter_;
	std::vector<Real> bx_, by_, bz_;	// the filtered forces per kg, then as forces
	Vec3Array force_;				// f without the springs' damping (implicit_damping)
	// per link, for the exact damping: its direction this step (on: kd and
	// the length not 0) and exp(-kd h w) - 1 for the h and w it was computed at
	struct Damp { bool on = false; Vec3 u; Real h = 0, w = -1, decay = 0; };
	std::vector<Damp> damp_;
	Vec3 last_w_;
	std::vector<Real> v0x_, v0y_, v0z_;	// the velocities before the step (the self-contacts')
	void Build();
};

}	// namespace opencloth
