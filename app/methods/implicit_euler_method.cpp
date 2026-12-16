// Last modified: 16 December 2026
// app/methods/implicit_euler_method.cpp: the mass-spring cloth with implicit
// (backward) Euler after Baraff and Witkin, as in the OpenCloth_ImplicitEuler
// demo: one linear solve (conjugate gradients) per step, stable at the full
// 1/60 s step.
//
// It can also show the force derivatives the solver builds its matrix from,
// df/dx and df/dv: the springs coloured by the size of their 3x3 blocks, and
// both 3n x 3n matrices as heatmaps, particle by particle. And its stability:
// the circle test of Witkin and Baraff's course notes, where the exact
// solution goes round a circle, explicit Euler spirals out and implicit Euler
// spirals in.
#include "methods.h"
#include "mass_spring_ui.h"
#include "../cloth_method.h"

#include "opencloth/mass_spring.h"

#include <imgui.h>
#include <implot.h>
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <vector>

namespace {

// the size of a 3x3 block: its Frobenius norm
float Norm(const opencloth::Mat3& m) {
	opencloth::Real s = 0;
	for (int c = 0; c < 3; c++)
		s += opencloth::Dot(m.c[c], m.c[c]);
	return float(std::sqrt(s));
}

// a colour bar of the viridis map from lo to hi, across the panel
void ColorScale(float lo, float hi, const char* unit) {
	ImDrawList* draw = ImGui::GetWindowDrawList();
	const ImVec2 p = ImGui::GetCursorScreenPos();
	const float w = ImGui::GetContentRegionAvail().x, h = 12.0f;
	const int n = 64;
	for (int k = 0; k < n; k++) {
		const ImU32 c = ImGui::ColorConvertFloat4ToU32(ImPlot::SampleColormap((k + 0.5f) / n, ImPlotColormap_Viridis));
		draw->AddRectFilled(ImVec2(p.x + w * k / n, p.y), ImVec2(p.x + w * (k + 1) / n + 1, p.y + h), c);
	}
	ImGui::Dummy(ImVec2(w, h));
	ImGui::Text("%.4g", lo);
	char text[64];
	std::snprintf(text, sizeof(text), "%.4g %s", hi, unit);
	ImGui::SameLine(std::max(0.0f, w - ImGui::CalcTextSize(text).x));
	ImGui::TextUnformatted(text);
}

// a 3n x 3n matrix of 3x3 blocks, as one cell per particle pair holding the
// block's size; above 512 particles, cells hold bins of particles (the
// largest block in the bin)
struct Heatmap {
	int n = 0;					// particles
	int bin = 1;				// particles per cell
	int m = 0;					// cells per side
	std::vector<float> cells;	// m x m, row by row
	float max = 0;

	void Build(const std::vector<opencloth::Spring>& springs, const std::vector<opencloth::Mat3>& blocks, int particles) {
		n = particles;
		bin = (n + 511) / 512;
		m = (n + bin - 1) / bin;
		cells.assign(std::size_t(m) * m, 0.0f);
		diagonal_.assign(n, opencloth::Mat3());
		for (std::size_t s = 0; s < springs.size(); s++) {
			const int a = springs[s].a, b = springs[s].b;
			const float v = Norm(blocks[s]);	// the off-diagonal blocks are -blocks[s]
			Max(a, b, v);
			Max(b, a, v);
			diagonal_[a] += blocks[s];
			diagonal_[b] += blocks[s];
		}
		for (int i = 0; i < n; i++)
			Max(i, i, Norm(diagonal_[i]));
		max = 0;
		for (float v : cells)
			max = std::max(max, v);
	}

	// draws it in the current plot cell; hovering shows the block under the mouse
	void Plot(const char* title, const char* unit, float size) const {
		ImGui::BeginGroup();
		if (ImPlot::BeginPlot(title, ImVec2(size, size), ImPlotFlags_Equal | ImPlotFlags_NoLegend | ImPlotFlags_NoMouseText)) {
			ImPlot::SetupAxes(nullptr, nullptr, ImPlotAxisFlags_NoDecorations, ImPlotAxisFlags_NoDecorations);
			ImPlot::SetupAxesLimits(0, m, 0, m, ImPlotCond_Once);
			ImPlot::PushColormap(ImPlotColormap_Viridis);
			ImPlot::PlotHeatmap("##blocks", cells.data(), m, m, 0.0, max > 0 ? max : 1.0, nullptr,
			                    ImPlotPoint(0, 0), ImPlotPoint(m, m));
			ImPlot::PopColormap();
			if (ImPlot::IsPlotHovered()) {
				// row 0 is at the top
				const ImPlotPoint mouse = ImPlot::GetPlotMousePos();
				const int col = int(std::floor(mouse.x)), row = m - 1 - int(std::floor(mouse.y));
				if (row >= 0 && row < m && col >= 0 && col < m) {
					ImGui::BeginTooltip();
					if (bin == 1)
						ImGui::Text("particles %d, %d", row, col);
					else
						ImGui::Text("particles %d-%d, %d-%d", row * bin, std::min(n, (row + 1) * bin) - 1,
						            col * bin, std::min(n, (col + 1) * bin) - 1);
					ImGui::Text("|block| = %.4g %s", cells[std::size_t(row) * m + col], unit);
					ImGui::EndTooltip();
				}
			}
			ImPlot::EndPlot();
		}
		ImGui::EndGroup();
		ImGui::SameLine();
		ImPlot::ColormapScale("##scale", 0.0, max > 0 ? max : 1.0, ImVec2(80, size), "%.4g", 0, ImPlotColormap_Viridis);
	}

private:
	std::vector<opencloth::Mat3> diagonal_;
	void Max(int i, int j, float v) {
		float& c = cells[std::size_t(i / bin) * m + j / bin];
		c = std::max(c, v);
	}
};

// ---------------------------------------------------------------- the circle test
// x' = w (-y, x): the exact solution goes round a circle of constant radius.
// Written as a complex number z' = i w z, one step of each method multiplies
// z by its amplification factor R(i h w); |R| > 1 spirals out (unstable),
// |R| < 1 spirals in (stable, but losing energy), |R| = 1 is a circle.
struct Integrator {
	const char* name;
	ImVec4 color;
	std::complex<double> (*R)(std::complex<double> z);
};
const Integrator kIntegrators[] = {
	{ "explicit Euler", ImVec4(0.9f, 0.2f, 0.15f, 1), [](std::complex<double> z) { return 1.0 + z; } },
	{ "implicit Euler", ImVec4(0.3f, 0.75f, 1.0f, 1), [](std::complex<double> z) { return 1.0 / (1.0 - z); } },
	{ "midpoint (RK2)", ImVec4(0.95f, 0.6f, 0.2f, 1), [](std::complex<double> z) { return 1.0 + z + z * z / 2.0; } },
	{ "Runge-Kutta (RK4)", ImVec4(0.5f, 0.85f, 0.45f, 1),
	  [](std::complex<double> z) { return 1.0 + z + z * z / 2.0 + z * z * z / 6.0 + z * z * z * z / 24.0; } },
};

class ImplicitEulerMethod : public ClothMethod {
public:
	const char* Name() const override { return "Implicit Euler"; }
	const char* Description() const override {
		return "Mass-spring cloth, backward Euler (Baraff & Witkin), conjugate gradients; stable at large steps.";
	}

	void Step(opencloth::Real dt) override {
		opencloth::ParticleData& p = cloth_.particles;
		opencloth::MouseDrag mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.spring = mouse_spring_;
		const opencloth::Real h = dt / opencloth::Real(substeps_);
		for (int s = 0; s < substeps_; s++) {
			opencloth::ComputeForces(p, springs_, forces_, mouse, f_);
			solver_.Step(p, springs_, f_, mouse, h);
			CollideScene(p.x.data(), p.y.data(), p.z.data(), [&](std::size_t i) { Contact(i); });
			if (strain_limit_)
				opencloth::LimitStrain(p, springs_, h, max_stretch_);
		}
	}

	void DrawWindows() override {
		if (!show_plots_)
			return;
		// top right, above the timing window
		const ImVec2 display = ImGui::GetIO().DisplaySize;
		ImGui::SetNextWindowPos(ImVec2(std::max(420.0f, display.x - 730.0f), 10), ImGuiCond_FirstUseEver);
		ImGui::SetNextWindowSize(ImVec2(720, 520), ImGuiCond_FirstUseEver);
		if (ImGui::Begin("Implicit Euler", &show_plots_) && ImGui::BeginTabBar("plots")) {
			if (ImGui::BeginTabItem("df/dx and df/dv")) {
				DrawMatrices();
				ImGui::EndTabItem();
			}
			if (ImGui::BeginTabItem("Stability")) {
				DrawStability();
				ImGui::EndTabItem();
			}
			ImGui::EndTabBar();
		}
		ImGui::End();
	}

protected:
	void InitSolver() override {
		springs_ = opencloth::MakeSprings(cloth_, stiffness_);
		f_.resize(cloth_.particles.size());
		// a new solver: no derivatives until the first step; the settings stay
		opencloth::ImplicitEuler solver;
		solver.tolerance = solver_.tolerance;
		solver.max_iterations = solver_.max_iterations;
		solver_ = solver;
	}

	void DrawSolverUI() override {
		ImGui::SliderInt("substeps", &substeps_, 1, 20);
		ImGui::SliderInt("CG iterations (max)", &solver_.max_iterations, 1, 200);
		SliderReal("CG tolerance", &solver_.tolerance, 1e-5f, 0.1f, "%.5f", ImGuiSliderFlags_Logarithmic);
		if (SpringSliders(stiffness_))
			springs_ = opencloth::MakeSprings(cloth_, stiffness_);
		ForceSliders(forces_);
		StrainSliders(strain_limit_, max_stretch_);
		MouseSliders(mouse_spring_);
		DrawDerivativesUI();
	}

	// the springs in the colours of their df/dx or df/dv blocks' sizes
	bool ColorSprings(const std::vector<float>& xyz, std::vector<float>& line_xyz,
	                  std::vector<float>& line_rgb) override {
		if (color_by_ == 0 || !Ready())
			return false;
		const std::vector<opencloth::Mat3>& blocks = color_by_ == 1 ? solver_.SpringDfdx() : solver_.SpringDfdv();
		const std::size_t edges = cloth_.num_edges();
		values_.resize(springs_.size());
		sorted_.clear();
		for (std::size_t s = 0; s < springs_.size(); s++) {
			if (!Shown(s, edges))
				continue;
			values_[s] = Norm(blocks[s]);
			sorted_.push_back(values_[s]);
		}
		if (sorted_.empty())
			return false;
		// the auto range spans the 5th to the 95th percentile, so that a few
		// springs pulled hard (at a pinned corner, by the mouse) do not squeeze
		// the colours of all the others together; they get the end colours
		std::sort(sorted_.begin(), sorted_.end());
		float lo = sorted_[sorted_.size() * 5 / 100], hi = sorted_[sorted_.size() * 95 / 100];
		if (!auto_range_) {
			lo = range_[0];
			hi = range_[1];
		}
		shown_range_[0] = lo;
		shown_range_[1] = hi;

		line_xyz.clear();
		line_rgb.clear();
		for (std::size_t s = 0; s < springs_.size(); s++) {
			if (!Shown(s, edges))
				continue;
			const float t = hi > lo ? std::min(1.0f, std::max(0.0f, (values_[s] - lo) / (hi - lo))) : 0.5f;
			const ImVec4 c = ImPlot::SampleColormap(t, ImPlotColormap_Viridis);
			for (int end : { springs_[s].a, springs_[s].b }) {
				line_xyz.insert(line_xyz.end(), { xyz[3 * end], xyz[3 * end + 1], xyz[3 * end + 2] });
				line_rgb.insert(line_rgb.end(), { c.x, c.y, c.z });
			}
		}
		return true;
	}

private:
	// the defaults of OpenCloth_ImplicitEuler: no air drag, the springs' damping
	// does the work. Except: 2 substeps, not one step a frame, which lets the
	// falling cloth land 0.15 m deep in the ellipsoid and gain energy when it is
	// pushed out (test_stability)
	int substeps_ = 2;
	opencloth::SpringStiffness stiffness_ = [] {
		opencloth::SpringStiffness k;
		k.kd_struct = k.kd_shear = k.kd_bend = -2.0f;
		return k;
	}();
	opencloth::ForceParams forces_;
	opencloth::MouseSpring mouse_spring_;
	bool strain_limit_ = true;
	float max_stretch_ = 1.1f;

	opencloth::ImplicitEuler solver_;
	std::vector<opencloth::Spring> springs_;
	opencloth::Vec3Array f_;

	// the derivatives view
	int color_by_ = 0;				// 0 off, 1 df/dx, 2 df/dv
	int which_ = 0;					// 0 structural + shear, 1 bending, 2 all
	bool auto_range_ = true;		// the colours span most of the shown springs' sizes
	float range_[2] = { 0.0f, 1000.0f };
	float shown_range_[2] = { 0.0f, 0.0f };
	bool show_plots_ = false;		// the window with the matrices and the circle test
	float hw_ = 0.3f;				// circle test: h w, the angle of one step (rad)
	int circle_steps_ = 40;
	bool circle_shown_[4] = { true, true, false, false };
	std::vector<float> values_, sorted_;
	Heatmap dfdx_, dfdv_;

	// the solver has derivatives for the current springs
	bool Ready() const { return !springs_.empty() && solver_.SpringDfdx().size() == springs_.size(); }
	bool Shown(std::size_t s, std::size_t edges) const {
		return which_ == 2 || (which_ == 0) == (s < edges);
	}

	void DrawDerivativesUI() {
		ImGui::SeparatorText("Derivatives");
		const char* by[] = { "off", "df/dx (N/m)", "df/dv (N s/m)" };
		ImGui::Combo("color springs by", &color_by_, by, 3);
		if (color_by_ != 0) {
			const char* which[] = { "structural + shear", "bending", "all" };
			ImGui::Combo("springs", &which_, which, 3);
			ImGui::Checkbox("auto range (5 to 95 %)", &auto_range_);
			if (!auto_range_)
				ImGui::DragFloatRange2("range", &range_[0], &range_[1], 1.0f, 0.0f, 1e6f, "%.4g");
			if (Ready())
				ColorScale(shown_range_[0], shown_range_[1], color_by_ == 1 ? "N/m" : "N s/m");
			ImGui::TextDisabled("Size (Frobenius norm) of each spring's 3x3 block.");
			ImGui::TextDisabled("df/dx = -ks (n n^T + (1 - L/l)(I - n n^T)): grows as");
			ImGui::TextDisabled("a spring stretches (along it only when compressed).");
			ImGui::TextDisabled("df/dv = kd n n^T: the same size |kd| for every spring;");
			ImGui::TextDisabled("only its direction n turns.");
		}
		ImGui::Checkbox("plots: df/dx, df/dv and stability", &show_plots_);
	}

	void DrawMatrices() {
		const int n = (int)cloth_.particles.size();
		if (!Ready()) {
			ImGui::TextUnformatted("Run or step the simulation to see the matrices.");
			return;
		}
		dfdx_.Build(springs_, solver_.SpringDfdx(), n);
		dfdv_.Build(springs_, solver_.SpringDfdv(), n);
		ImGui::TextWrapped("The 3n x 3n matrices of the last substep, one cell per particle pair: the size "
		                   "(Frobenius norm) of its 3x3 block. Springs only; the mouse spring adds to its "
		                   "particle's diagonal block.");
		if (dfdx_.bin > 1)
			ImGui::Text("%d particles, %d to a cell", n, dfdx_.bin);
		const float size = std::max(120.0f, std::min(ImGui::GetContentRegionAvail().x * 0.5f - 100.0f,
		                                              ImGui::GetContentRegionAvail().y - 10.0f));
		dfdx_.Plot("df/dx (N/m)", "N/m", size);
		ImGui::SameLine();
		dfdv_.Plot("df/dv (N s/m)", "N s/m", size);
	}

	// h w of the cloth: a structural spring between two particles of mass m
	// oscillates at w = sqrt(2 ks / m); h is one substep
	float ClothHw() const {
		const opencloth::ParticleData& p = cloth_.particles;
		const opencloth::Real m = p.mass[p.size() / 2];		// a particle inside the cloth
		const opencloth::Real h = opencloth::Real(1) / 60 / substeps_;
		return float(h * std::sqrt(2 * stiffness_.ks_struct / m));
	}

	void DrawStability() {
		ImGui::TextWrapped("x' = w (-y, x): the exact solution (yellow) goes round a circle. A step multiplies "
		                   "x by the method's amplification factor R(i h w): |R| > 1 spirals out (unstable), "
		                   "|R| < 1 spirals in (stable, but damped).");
		ImGui::SetNextItemWidth(220);
		ImGui::SliderFloat("h w (rad per step)", &hw_, 0.01f, 4.0f, "%.3f", ImGuiSliderFlags_Logarithmic);
		ImGui::SameLine();
		const float cloth_hw = ClothHw();
		if (ImGui::Button("the cloth's"))
			hw_ = cloth_hw;
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("A structural spring of this cloth, one substep: h w = %.3f", cloth_hw);
		ImGui::SetNextItemWidth(220);
		ImGui::SliderInt("steps", &circle_steps_, 1, 200);
		const std::complex<double> z(0.0, hw_);
		for (int k = 0; k < 4; k++) {
			if (k % 2)
				ImGui::SameLine(260);
			ImGui::Checkbox(kIntegrators[k].name, &circle_shown_[k]);
			ImGui::SameLine();
			ImGui::TextDisabled("|R| = %.4f", std::abs(kIntegrators[k].R(z)));
		}

		const ImVec2 avail = ImGui::GetContentRegionAvail();
		const float size = std::max(150.0f, std::min(avail.x - 150.0f, avail.y));	// room for the legend
		if (ImPlot::BeginPlot("##circle", ImVec2(size + 150.0f, size), ImPlotFlags_Equal)) {
			ImPlot::SetupAxesLimits(-2.2, 2.2, -2.2, 2.2, ImPlotCond_Once);
			ImPlot::SetupLegend(ImPlotLocation_NorthEast, ImPlotLegendFlags_Outside);
			// the exact solutions: circles round the origin
			std::vector<double> cx(65), cy(65);
			ImPlotSpec circle;
			circle.LineColor = ImVec4(1.0f, 0.95f, 0.2f, 0.6f);
			circle.Flags = ImPlotItemFlags_NoLegend;
			for (int r = 1; r <= 10; r++) {
				for (int k = 0; k <= 64; k++) {
					cx[k] = 0.2 * r * std::cos(2 * 3.14159265358979 * k / 64);
					cy[k] = 0.2 * r * std::sin(2 * 3.14159265358979 * k / 64);
				}
				ImPlot::PlotLine("##exact", cx.data(), cy.data(), 65, circle);
			}
			// each method from (1, 0); a point that leaves the plot far behind
			// (an unstable method) ends the line
			std::vector<double> x, y;
			for (int k = 0; k < 4; k++) {
				if (!circle_shown_[k])
					continue;
				const std::complex<double> R = kIntegrators[k].R(z);
				std::complex<double> c(1.0, 0.0);
				x.assign(1, 1.0);
				y.assign(1, 0.0);
				for (int i = 0; i < circle_steps_ && std::abs(c) < 1e6; i++) {
					c *= R;
					x.push_back(c.real());
					y.push_back(c.imag());
				}
				ImPlotSpec spec;
				spec.LineColor = kIntegrators[k].color;
				spec.LineWeight = 2.0f;
				spec.Marker = ImPlotMarker_Circle;
				spec.MarkerSize = 2.5f;
				ImPlot::PlotLine(kIntegrators[k].name, x.data(), y.data(), (int)x.size(), spec);
			}
			ImPlot::EndPlot();
		}
	}
};

}	// namespace

std::unique_ptr<Method> MakeImplicitEuler() { return std::unique_ptr<Method>(new ImplicitEulerMethod()); }
