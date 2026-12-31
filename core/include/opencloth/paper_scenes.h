// Last modified: 31 December 2026
// opencloth/paper_scenes.h: scenes after figures of the methods' papers (#97),
// each the comparison the paper makes, side by side, on the core's solvers.
// One paper at a time; so far:
//
//   kEsicPatches     Goldenthal, Harmon, Fattal, Bercovier and Grinspun,
//                    "Efficient Simulation of Inextensible Cloth", SIGGRAPH
//                    2007, figure 1: "a 1m^2 patch, pinned at two corners 1m
//                    apart, is allowed to relax under gravity", at
//                    progressively smaller permissible strain, 10 %, 1 % and
//                    0.1 %. Fast projection (FastProjectionSolver) with
//                    strain_limit, so that each patch sits at its strain; set
//                    up as the OpenCloth fast projection page (17 x 17
//                    particles, 0.25 kg, soft explicit shear and bending
//                    springs, two steps of 1/120 s a frame)
//
//   kProvotSheets    Provot, "Deformation Constraints in a Mass-Spring Model to
//                    Describe Rigid Cloth Behavior", Graphics Interface 1995,
//                    figures 2 and 4: a sheet of 17 x 17 particles hanging by
//                    two adjacent corners. The elastic model stretches its
//                    corner springs by more than 100 % (the "super-elastic"
//                    effect); the critical deformation rate of 10 % on the
//                    structural springs (figure 4a), then on the structural
//                    and shear springs (4b), removes it (LimitStrain)
//   kProvotFlags     Provot's figure 6: an elastic flag and a "semi-rigid"
//                    one (5 % on the structural and shear springs) in gusty
//                    wind (wind.h), on poles
//   kXpbdIterations  Macklin, Mueller and Chentanez, "XPBD: Position-Based
//                    Simulation of Compliant Constrained Dynamics", MIG 2016,
//                    figure 6: a hanging cloth (21 x 21 particles, or 32 or
//                    64: N in the demos) with 20, 40, 80 and 160
//                    iterations a step, PBD above (a fixed stiffness per
//                    iteration), XPBD below, on the same springs: PBD's cloth
//                    hangs higher the more iterations, XPBD's hangs the same.
//                    Its Status() gives how far each hangs below its rod;
//                    drawn as the figure (panel_columns, rods, cloth_color).
//   kBaraffTable     Baraff and Witkin, "Large Steps in Cloth Simulation",
//                    SIGGRAPH 1998, figure 1 ("Cloth draping on cylinder"):
//                    a square cloth of 51 x 51 particles (the paper's 2,602
//                    vertices) falls onto a round table and drapes over it,
//                    one implicit Euler step of 1/60 s a frame (ImplicitEuler;
//                    the paper's steps 16.5 to 33 ms), in the figure's tiles
//   kBaraffCylinder  their figure 2 ("Sheet with two fixed particles"): a
//                    sheet held by two fixed particles (its far corners)
//                    swings down onto a cylinder with a rounded edge
//                    standing on the floor, which catches it, in the
//                    figure's speckled fabric
// Both are drawn as the figure: navy behind, the figure's camera, its fabric.
//   kImexPostures    Desbrun, Schroeder and Barr, "Interactive Animation of
//                    Structured Deformable Objects", Graphics Interface 1999,
//                    figure 7 ("Different hanging postures of a cloth-like
//                    material"): four square cloths of 11 x 11 particles
//                    hanging by one corner, from soft to stiff springs (ks
//                    10, 30, 100 and 1,000 N/m), one IMEX step of 1/60 s a
//                    frame (Imex), the springs then held to 10 % (their
//                    inverse dynamics); the soft ones fold, the stiffest
//                    hangs as a flat diamond. Drawn as the figure
//                    (panel_wireframe): white panels
//                    framed in black, the springs as black lines.
//   kSbdStrains      Mueller, Chentanez, Kim and Macklin, "Strain Based
//                    Dynamics", SCA 2014, figure 3 ("Varying the cloth
//                    stiffness parameters of different strain components"):
//                    three 1 m cloths on an irregular Delaunay mesh
//                    (opencloth/delaunay.h), each held by its top corners,
//                    its bottom left corner pulled out to the left by a
//                    handle (the red line); x-stretch, y-stretch and shear
//                    (high, high, high), (high, high, low), (low, high,
//                    high), one SBD step a frame (SbdSolver). Drawn as the
//                    figure: red, the triangles' edges dark, on white.
//   kPdIterations    Bouaziz, Martin, Liu, Kavan and Pauly, "Projective
//                    Dynamics: Fusing Constraint Projections for Fast
//                    Simulation", SIGGRAPH 2014, figure 4: a cloth hanging by
//                    its top corners (41 x 41 particles, the paper's 81 x 81),
//                    its triangles' edges as constraints, PBD above and PD
//                    below with 4, 20, 40 and 80 iterations a step (the
//                    paper's 12 to 240 ms a frame, 1 : 5 : 10 : 20): PBD's
//                    hangs higher the more iterations, PD's the same. Drawn
//                    as the figure (panel_look "sky").
//   kPdMeshes        their figure 5: a sheet held by two opposite sides,
//                    sagging into a U, on four irregular Delaunay meshes from
//                    fine to coarse (the last fine at the sides, coarse
//                    inside), PD's triangle constraints: they sag alike.
//                    Drawn as the figure (panel_look "studio").
//   kVbdRibbons      Chen, Liu, Yang and Yuksel, "Vertex Block Descent",
//                    SIGGRAPH 2024, figure 2 ("Twisting two beams
//                    together"), with two ribbons for the beams: a pink and a
//                    blue ribbon, 1 m by 15 cm (61 x 11 particles each), one
//                    in front of the other, crossed in an X at 20 degrees;
//                    clamps hold both ends of both and turn about the long
//                    axis, the left ones one way and the right ones the
//                    other, three turns between them in 6 s while moving 10
//                    cm in each, then stop. VBD (VbdSolver) with the
//                    ribbons' contacts as Offset Geometric Contact's energy
//                    in each vertex's step (opencloth/ogc.h) with friction,
//                    and each particle within its displacement bound, so no
//                    crossings; no gravity. The ribbons wrap round each other
//                    and buckle into a coiled rope. Drawn as the figure:
//                    pink and blue on white.
//   kAvbdFlag        Giles, Diaz and Yuksel, "Augmented Vertex Block
//                    Descent", SIGGRAPH 2025, figure 5: a flag (50 x 30
//                    particles, the mass-spring springs) blown by gusts,
//                    held at its top and bottom left corners to two points
//                    on a pole (drawn, not simulated: the paper's pole of
//                    rigid segments is left out); VBD with 20 iterations
//                    (the attachments very stiff springs), AVBD with 5 and
//                    with 20 (hard equality constraints, VbdSpring::
//                    equality). Drawn as the figure (panel_look "flag": a
//                    light blue sky over a checkered floor, the flag white
//                    with an emblem, fabric "emblem", the pole a dark rod).
//   kMeshlessSleeve  Yuan, Chen and Gagalowicz, "Meshless Virtual Cloth",
//                    MIRAGE 2009, figure (b) ("Results of cylindrical
//                    sleeves with twisting forces"): a sleeve, an open
//                    cylinder of cloth 0.72 m long and 0.2 m in radius (40 x
//                    24 particles, MeshlessCloth with wrap_columns: no seam),
//                    its axis level, its two rims held and turned opposite
//                    ways, half a turn each in 4 s, then still. Drawn as the
//                    figure: two panels, from the side and down the axis
//                    (the same sleeve, its copy turned 90 degrees), in a
//                    tartan (fabric "tartan"), panel_look "studio".
//   kOgcLayers       Chen, Hsu, Liu, Macklin, Yang and Yuksel, "Offset
//                    Geometric Contact", SIGGRAPH 2025, figure 10 ("Fifty
//                    layers of cloth are dropped onto a cylinder, then slide
//                    to the ground"): 10 layers by default (or 20, of 17 x
//                    17 particles, or 50 of 11 x 11: resolutions, N in the
//                    demos), 1 m squares 1.2 cm apart over a cylinder lying
//                    on the floor (0.3 m in radius), in the figure's
//                    colours; they drape over it and slide off to the floor.
//                    VBD with the cloth's contacts with itself as OGC's
//                    energy in each vertex's step, each particle within its
//                    displacement bound (no crossings), the cylinder and the
//                    floor as contacts with friction. Drawn as the figure:
//                    the backdrop with a grey checkered floor.
//   kIpcTwist        Li, Ferguson, Schneider, Langlois, Zorin, Panozzo,
//                    Jiang and Kaufman, "Incremental Potential Contact",
//                    SIGGRAPH 2020, figure 14 (a volumetric mat twisted at
//                    both ends, 2 rounds at 10 s and 8 at 40 s), as cloth:
//                    a 1 x 0.6 m mat (31 x 19 particles) in the air, its left
//                    and right edges clamped and turned opposite ways, 8
//                    turns between them in 16 s (or 40 s: resolutions, N in
//                    the demos), moved 0.3 m in each; IpcSolver with its
//                    self-contact (no crossings) coils it into a rope. Drawn
//                    as the figure: two panels, the mat at 2 turns (kept)
//                    and as it twists on to 8, flat blue, panel_look "studio".
//   kMeshlessPoisson Mueller, Keiser, Nealen, Pauly, Gross and Alexa, "Point
//                    Based Animation of Elastic, Plastic and Melting
//                    Objects", SCA 2004, figure 6 (the effect of Poisson's
//                    ratio: a model undeformed, then stretched with 0 and
//                    with 0.49): two bars of 4 x 13 x 4 phyxels (0.3 x 1.2 x
//                    0.3 m, MeshlessFem with 20 neighbours, Young's modulus
//                    0.1 MPa, no volume
//                    term), their ends held and pulled apart to 1.2 times
//                    their length over 2 s, in the air; with 0.49 the middle
//                    narrows (85 %) and the volume nearly stays (93 %), with
//                    0 neither (100 %, 119 %)
//                    (the Green strain's linear stress loses volume when
//                    stretched further: 55 % at 1.5 times). Three panels:
//                    the block at rest and the two bars.
// The Provot scenes take the integrator of the demo that shows them
// (explicit Euler, as in the paper, semi-implicit Euler or Verlet).
//
// A scene has its pieces of cloth (each drawn on its own, textured as in the
// paper's figure or coloured by its stretch), a label and texture
// coordinates for each, a camera, and Step() for one step of the demos'
// 1/60 s.
#pragma once

#include "opencloth/cloth.h"
#include "opencloth/vec3.h"

#include <array>
#include <memory>
#include <string>
#include <vector>

namespace opencloth {

enum PaperSceneId { kEsicPatches = 0, kProvotSheets, kProvotFlags, kXpbdIterations, kBaraffTable, kBaraffCylinder, kImexPostures, kSbdStrains, kPdIterations, kPdMeshes, kVbdRibbons, kAvbdFlag, kMeshlessSleeve, kOgcLayers, kIpcTwist, kMeshlessPoisson, kNumPaperScenes };

// the integrator of the Provot scenes (the others have their own solvers)
enum class PaperIntegrator { kExplicitEuler, kSemiImplicitEuler, kVerlet };

// "ESIC figure 1: ..." and the paper it is from
const char* PaperSceneName(int id);
const char* PaperSceneReference(int id);

// a level square sheet of quads x quads, 'size' m across, its held edge
// along +x from 'corner' and the rest along +z; the two corners of the held
// edge pinned
Cloth MakeHangingSheet(const Vec3& corner, Real size, int quads, Real gsm);
// an upright square curtain of quads x quads, 'size' m across, hanging from
// the two corners of its top edge: from 'corner' along +x and down; the two
// top corners pinned (XPBD's figure 6)
Cloth MakeHangingCurtain(const Vec3& corner, Real size, int quads, Real gsm);
// an upright flag, 'width' along +x and 'height' down from 'top' (the top
// of its pole), nu x nv quads; the column at the pole pinned
Cloth MakeFlag(const Vec3& top, Real width, Real height, int nu, int nv, Real gsm);
// ESIC's figure 1 patch: a 1 m square of quads x quads, upright, hanging
// from the two corners of its top edge, 'gap' m apart, about 'top' (the
// middle of the gap). It starts with every structural edge at about
// l (1 + strain): its top row bowed out of the plane to span the gap with a
// length of 1 + strain, the columns 1 + strain long.
Cloth MakeEsicPatch(const Vec3& top, int quads, Real gsm, Real strain, Real gap);
// the stretch (len - rest) / rest of edge e, 0 when shorter
Real EdgeStretch(const Cloth& cloth, std::size_t e);
// the largest stretch of the structural edges, leaving out edges between two
// pinned particles
Real MaxStructuralStretch(const Cloth& cloth);
// per particle, the largest stretch of its structural edges (for colours)
void ParticleStretch(const Cloth& cloth, std::vector<float>& out);
// a flat cloth's mean strain over its triangles, from its rest shape 'rest'
// (the same particles, flat in x and y) to 'now': the stretch along x and
// along y (|f_x|, |f_y|, 1 unstretched) and the shear (|cos| of the angle
// between the stretched x and y axes, 0 unsheared); SBD's figure 3
struct SheetStrain { Real stretch_x, stretch_y, shear; };
SheetStrain MeanSheetStrain(const Cloth& rest, const Cloth& now);
// how far a piece hangs below the middle height of its held particles (PD's figures)
Real SagBelowHeld(const Cloth& cloth);

class PaperScene {
public:
	virtual ~PaperScene() = default;
	virtual void Step(Real dt) = 0;

	std::vector<Cloth> pieces;
	std::vector<std::string> labels;
	// per piece, texture coordinates (u, v per particle; v = 0 at the top),
	// for drawing it textured as in the paper's figure (each label on its piece)
	std::vector<std::vector<float>> uvs;
	// lines to draw with the scene, two points each (the flags' poles, SBD's
	// handles), in line_color
	std::vector<Vec3> lines;
	float line_color[3] = { 0.55f, 0.55f, 0.58f };
	// rods to draw, a cylinder each (the bars XPBD's figure 6 hangs its
	// cloths from)
	struct Rod {
		Vec3 a, b;
		Real radius;
		int panel = -1;		// the panel it is drawn in (panel_columns > 0); -1: its own index's
	};
	std::vector<Rod> rods;
	// how the figure draws its pieces: their colour, and whether with their
	// warp and weft (Provot's meshes) or smooth (XPBD's figure)
	float cloth_color[3] = { 0.82f, 0.82f, 0.85f };
	// a colour per piece in place of cloth_color (VBD's pink and blue ribbons)
	std::vector<std::array<float, 3>> piece_colors;
	const float* PieceColor(std::size_t k) const { return k < piece_colors.size() ? piece_colors[k].data() : cloth_color; }
	bool warp_and_weft = true;
	// solids to draw (and that the scene collides with): upright cylinders
	// with rounded edges, of 'radius' and 'height' standing on 'base'
	struct Solid {
		Vec3 base;
		Real radius, height, rounding;
		float color[3];
		bool lying = false;		// its axis along +z from 'base' (OGC's figure 10's cylinder), not up
	};
	std::vector<Solid> solids;
	// the figure's backdrop (backdrop): one picture filling the window in
	// backdrop_color, from the scene's camera, no floor or labels (pieces
	// without uvs in cloth_color, with their edges if warp_and_weft); and the
	// pieces' fabric by name ("esic": ESIC's, the label printed on it;
	// "tiles": Baraff and Witkin's figure 1's; "speckle": their figure 2's)
	bool backdrop = false;
	float backdrop_color[3] = { 0.11f, 0.12f, 0.27f };
	std::string fabric = "esic";
	// panel_columns > 0: as XPBD's figure 6, each piece in a panel of its own
	// (panel_columns to a row, panel_aspect wide to 1 high), on a checkered
	// floor under a spotlight, with its shadow; each panel's camera looks at
	// its piece's panel_target (from the middle of its held particles) from
	// the scene's distance, yaw and pitch
	// panel_wireframe (with panel_columns): as Desbrun et al.'s figure 7
	// instead, white panels framed in black, each piece's springs as black
	// lines, no floor, light or rods; the label: the piece and its stretch
	bool panel_wireframe = false;
	// the panels' look otherwise: "spotlight" (XPBD's figure 6, above),
	// "sky" (PD's figure 4: a light blue sky over a white floor, grey cloth,
	// its shadow), "studio" (PD's figure 5: a pale grey room, the cloth
	// light grey with its triangles' edges, its shadow) or "flag" (AVBD's
	// figure 5: a light blue sky over a blue checkered floor, the pieces in
	// their fabric); the label: the piece and its status
	std::string panel_look = "spotlight";
	int panel_columns = 0;
	// per panel, where its camera looks (from panel_target) and its label,
	// when the scene gives them (AVBD's figure 5: each panel's pole foot, and
	// its pole's stretch); empty: the middle of the piece's held particles,
	// and the piece's label with how far it hangs below them
	std::vector<Vec3> panel_centres;
	std::vector<std::string> panel_labels;
	// the particles along a side the scene offers (XPBD's figure: 21, 32 and
	// 64, by default 21), and the one it has; empty and 0: no choice. With
	// resolution_unit, the number is of that ("layers": OGC's figure 10's)
	std::vector<int> resolutions;
	int resolution = 0;
	std::string resolution_unit;
	// the backdrop with a floor of grey squares (OGC's figure 10)
	bool backdrop_floor = false;
	float panel_aspect = 1.1f;
	Vec3 panel_target = Vec3(0, Real(-0.5), 0);
	Vec3 look_at = Vec3(0, 2, 0);
	float distance = 7.0f, yaw = 0.0f, pitch = 10.0f;		// degrees, as Viewer::SetView
	Real color_scale = Real(0.1);		// the stretch drawn in full red
	Real time = 0;

	// "largest stretch 10 %: 9.8 %, 1 %: 1.0 %, ...": each label and its piece's largest
	// stretch (XPBD's figure 6: how far each cloth hangs below its corners)
	virtual std::string Status() const;

	// The mouse: Grab() makes particle 'index' of piece 'piece'
	// grab_mass_scale times heavier and sets it moving towards 'target' at up
	// to max_grab_speed, so that a solver never sees a big jump (explicit
	// springs would not take a stiff mouse spring) and where the cloth cannot
	// reach the target the constraints hold the particle back rather than
	// stretch (a pinned particle is moved there); call it every frame while
	// the button is down, and Release() when it goes up.
	void Grab(int piece, int index, const Vec3& target);
	void Release();
	int GrabbedPiece() const { return grab_piece_; }
	int GrabbedIndex() const { return grab_index_; }
	Real max_grab_speed = Real(1.5);		// m/s
	Real grab_mass_scale = Real(1000);

protected:
	// moves the grabbed particle of piece k on by a step of h (subclasses call
	// it before each step of that piece)
	void MoveGrabbed(std::size_t k, Real h);

private:
	int grab_piece_ = -1, grab_index_ = -1;
	Real grab_inv_mass_ = 0;
	Vec3 grab_target_ = Vec3(0, 0, 0);
};

// resolution: the particles along a side, for a scene that offers a choice
// (PaperScene::resolutions; 0 or one not offered: its default)
std::unique_ptr<PaperScene> MakePaperScene(int id, PaperIntegrator integrator = PaperIntegrator::kExplicitEuler, int resolution = 0);

}	// namespace opencloth
