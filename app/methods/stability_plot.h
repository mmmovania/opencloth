// Last modified: 17 December 2026
// app/methods/stability_plot.h: the Stability tab of explicit, semi-implicit
// and implicit Euler. Two plots of the test equation z' = lambda z, whose step
// multiplies z by the method's amplification factor R(h lambda):
//   - the circle test of Witkin and Baraff's course notes: lambda = i w, the
//     exact solution goes round a circle, explicit Euler spirals out and
//     implicit Euler spirals in;
//   - the regions of stability in the plane of h lambda: inside the curve
//     |R| = 1 a mode does not grow (for implicit Euler: outside its circle).
//     The cloth's stiffest mode at the method's step is marked on it: when it
//     leaves explicit Euler's disk, the cloth blows up.
// Semi-implicit Euler has no R(h lambda): it steps the position and the
// velocity one after the other, so it acts on the pair (x, v) of a mode
// x'' = -d x' - w^2 x, not on one complex z. In the circle test it steps y
// with the old x, then x with the new y, and stays on a closed ellipse
// while h w <= 2. Its region is that of a mode pair a +- ib (a = -h d / 2,
// a^2 + b^2 = h^2 w^2): inside the circle (a - 2)^2 + b^2 = 8, left of the
// imaginary axis (opencloth::SemiImplicitStableStep).
#pragma once

#include <imgui.h>
#include <implot.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

namespace stability {

typedef std::complex<double> Complex;

struct Integrator {
	const char* name;
	ImVec4 color;
	Complex (*R)(Complex z);		// the amplification factor of one step (none for semi-implicit Euler)
};
const int kSemiImplicit = 4;
const Integrator kIntegrators[] = {
	{ "explicit Euler", ImVec4(0.9f, 0.2f, 0.15f, 1), [](Complex z) { return 1.0 + z; } },
	{ "implicit Euler", ImVec4(0.3f, 0.75f, 1.0f, 1), [](Complex z) { return 1.0 / (1.0 - z); } },
	{ "midpoint (RK2)", ImVec4(0.95f, 0.6f, 0.2f, 1), [](Complex z) { return 1.0 + z + z * z / 2.0; } },
	{ "Runge-Kutta (RK4)", ImVec4(0.5f, 0.85f, 0.45f, 1),
	  [](Complex z) { return 1.0 + z + z * z / 2.0 + z * z * z / 6.0 + z * z * z * z / 24.0; } },
	{ "semi-implicit Euler", ImVec4(0.78f, 0.57f, 0.92f, 1), nullptr },
};
const int kNumIntegrators = 5;

// semi-implicit Euler on x' = -w y, y' = w x: y with the old x, then x with
// the new y. One step is a matrix of trace 2 - (h w)^2 and determinant 1: its
// eigenvalues have |mu| = 1 while h w <= 2, else the larger grows.
inline void SemiImplicitCircleStep(double hw, double& x, double& y) {
	y += hw * x;
	x -= hw * y;
}
inline double SemiImplicitGrowth(double hw) {
	const double t = 2 - hw * hw;
	if (std::fabs(t) <= 2) return 1.0;
	return (std::fabs(t) + std::sqrt(t * t - 4)) / 2;
}
// the size of one step's growth on the circle test, |R(i h w)| or |mu|
inline double Growth(int k, double hw) {
	return kIntegrators[k].R ? std::abs(kIntegrators[k].R(Complex(0.0, hw))) : SemiImplicitGrowth(hw);
}

// The curve |R(z)| = 1 of integrator k: the z with R(z) = e^(i phi) for phi
// all round. Explicit Euler, implicit Euler and the midpoint method solve it
// in closed form, RK4 (a quartic) with Durand-Kerner iterations.
inline void Boundary(int k, std::vector<double>& x, std::vector<double>& y) {
	x.clear(); y.clear();
	const int n = 360;
	if (k == kSemiImplicit) {
		// the arc of (a - 2)^2 + b^2 = 8 left of the imaginary axis, and the axis from -2i to 2i
		const double r = std::sqrt(8.0), phi0 = std::acos(-2.0 / r);		// where the circle meets a = 0
		for (int s = 0; s <= n; s++) {
			const double phi = phi0 + (2 * (3.14159265358979 - phi0)) * s / n;
			x.push_back(2 + r * std::cos(phi));
			y.push_back(r * std::sin(phi));
		}
		for (int s = 0; s <= 60; s++) { x.push_back(0.0); y.push_back(-2.0 + 4.0 * s / 60); }
		return;
	}
	Complex roots[4] = { Complex(0.4, 0.9), Complex(-0.65, 0.72), Complex(-2.2, 0.3), Complex(-1.0, -2.8) };
	for (int s = 0; s < n; s++) {
		const Complex e = std::polar(1.0, 2 * 3.14159265358979 * s / n);
		std::vector<Complex> z;
		if (k == 0) z.push_back(e - 1.0);
		else if (k == 1) z.push_back(1.0 - 1.0 / e);
		else if (k == 2) {
			const Complex r = std::sqrt(2.0 * e - 1.0);
			z.push_back(-1.0 + r);
			z.push_back(-1.0 - r);
		} else {
			// z^4 + 4 z^3 + 12 z^2 + 24 z + 24 (1 - e) = 0, the roots carried over from the last phi
			auto p = [&](Complex v) { return (((v + 4.0) * v + 12.0) * v + 24.0) * v + 24.0 * (1.0 - e); };
			for (int it = 0; it < 50; it++)
				for (int a = 0; a < 4; a++) {
					Complex d = 1.0;
					for (int b = 0; b < 4; b++)
						if (b != a) d *= roots[a] - roots[b];
					roots[a] -= p(roots[a]) / d;
				}
			for (const Complex& r : roots) z.push_back(r);
		}
		for (const Complex& v : z) { x.push_back(v.real()); y.push_back(v.imag()); }
	}
}

// the state of the tab and its drawing
struct StabilityPlot {
	float hw = 0.3f;		// the circle test's h w, the angle of one step (rad)
	int steps = 40;
	bool shown[kNumIntegrators] = { true, true, false, false, false };

	// cloth_hw: h w of a structural spring of the cloth (for the button);
	// modes: the cloth's stiffest mode at the method's step, h lambda (one or
	// two points), and a label for them
	void Draw(float cloth_hw, const std::vector<Complex>& modes, const char* modes_label) {
		ImGui::TextWrapped("z' = lambda z: one step multiplies z by the method's amplification factor R(h lambda). "
		                   "|R| > 1 grows (unstable), |R| < 1 shrinks (stable, but damped).");
		ImGui::SetNextItemWidth(200);
		ImGui::SliderFloat("h w (circle test, rad per step)", &hw, 0.01f, 4.0f, "%.3f", ImGuiSliderFlags_Logarithmic);
		ImGui::SameLine();
		if (ImGui::Button("the cloth's"))
			hw = cloth_hw;
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("A structural spring of this cloth, one substep: h w = %.3f", cloth_hw);
		ImGui::SetNextItemWidth(200);
		ImGui::SliderInt("steps", &steps, 1, 200);
		const Complex z(0.0, hw);
		for (int k = 0; k < kNumIntegrators; k++) {
			if (k % 2)
				ImGui::SameLine(260);
			ImGui::Checkbox(kIntegrators[k].name, &shown[k]);
			ImGui::SameLine();
			ImGui::TextDisabled(kIntegrators[k].R ? "|R(i h w)| = %.4f" : "|mu| = %.4f", Growth(k, hw));
		}

		const ImVec2 avail = ImGui::GetContentRegionAvail();
		// two square plots, the legend beside the second, two lines of text below
		const float size = std::max(150.0f, std::min((avail.x - 170) * 0.5f,
		                                             avail.y - 2 * ImGui::GetTextLineHeightWithSpacing() - 8));
		DrawCircleTest(z, size);
		ImGui::SameLine();
		DrawRegions(z, modes, modes_label, size);
	}

	// x' = w (-y, x), from (1, 0): the exact circles and each method's points
	void DrawCircleTest(Complex z, float size) {
		if (!ImPlot::BeginPlot("circle test: lambda = i w", ImVec2(size, size), ImPlotFlags_Equal | ImPlotFlags_NoLegend))
			return;
		ImPlot::SetupAxesLimits(-2.2, 2.2, -2.2, 2.2, ImPlotCond_Once);
		std::vector<double> cx(65), cy(65);
		ImPlotSpec circle;
		circle.LineColor = ImVec4(1.0f, 0.95f, 0.2f, 0.6f);
		for (int r = 1; r <= 10; r++) {
			for (int k = 0; k <= 64; k++) {
				cx[k] = 0.2 * r * std::cos(2 * 3.14159265358979 * k / 64);
				cy[k] = 0.2 * r * std::sin(2 * 3.14159265358979 * k / 64);
			}
			ImPlot::PlotLine("##exact", cx.data(), cy.data(), 65, circle);
		}
		std::vector<double> x, y;
		for (int k = 0; k < kNumIntegrators; k++) {
			if (!shown[k])
				continue;
			Complex c(1.0, 0.0);
			x.assign(1, 1.0);
			y.assign(1, 0.0);
			for (int i = 0; i < steps && std::abs(c) < 1e6; i++) {		// an unstable method leaves the plot
				if (kIntegrators[k].R) {
					c *= kIntegrators[k].R(z);
				} else {
					double cx = c.real(), cy = c.imag();
					SemiImplicitCircleStep(z.imag(), cx, cy);
					c = Complex(cx, cy);
				}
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

	// the plane of h lambda: each method's curve |R| = 1, the circle test's
	// point i h w, and the cloth's stiffest mode
	void DrawRegions(Complex z, const std::vector<Complex>& modes, const char* modes_label, float size) {
		if (!ImPlot::BeginPlot("regions of stability: h lambda", ImVec2(size + 150, size), ImPlotFlags_Equal))
			return;
		// the view: the regions and every marked point
		double left = -3.2, right = 1.2, half = 2.2;
		for (const Complex& m : modes) {
			left = std::min(left, m.real() * 1.15 - 0.2);
			half = std::max(half, std::fabs(m.imag()) * 1.15);
		}
		half = std::max(half, std::fabs(z.imag()) * 1.15);
		ImPlot::SetupAxes("Re", "Im");
		ImPlot::SetupAxesLimits(left, right, -half, half, ImPlotCond_Always);
		ImPlot::SetupLegend(ImPlotLocation_NorthEast, ImPlotLegendFlags_Outside);
		std::vector<double> x, y;
		for (int k = 0; k < kNumIntegrators; k++) {
			if (!shown[k])
				continue;
			Boundary(k, x, y);
			ImPlotSpec spec;
			spec.Marker = ImPlotMarker_Circle;
			spec.MarkerSize = 1.2f;
			spec.MarkerFillColor = spec.MarkerLineColor = kIntegrators[k].color;
			ImPlot::PlotScatter(kIntegrators[k].name, x.data(), y.data(), (int)x.size(), spec);
		}
		const double zx = z.real(), zy = z.imag();
		ImPlotSpec point;
		point.Marker = ImPlotMarker_Diamond;
		point.MarkerSize = 6.0f;
		point.MarkerFillColor = point.MarkerLineColor = ImVec4(1.0f, 0.95f, 0.2f, 1);
		ImPlot::PlotScatter("circle test", &zx, &zy, 1, point);
		if (!modes.empty()) {
			std::vector<double> mx, my;
			for (const Complex& m : modes) { mx.push_back(m.real()); my.push_back(m.imag()); }
			ImPlotSpec spec;
			spec.Marker = ImPlotMarker_Square;
			spec.MarkerSize = 6.0f;
			spec.MarkerFillColor = spec.MarkerLineColor = ImVec4(1, 1, 1, 1);
			ImPlot::PlotScatter(modes_label, mx.data(), my.data(), (int)mx.size(), spec);
		}
		ImPlot::EndPlot();
	}
};

// the cloth's stiffest mode at step h, as points h lambda
inline std::vector<Complex> ModePoints(double h, double re0, double im0, double re1, double im1) {
	return { Complex(h * re0, h * im0), Complex(h * re1, h * im1) };
}

}	// namespace stability
