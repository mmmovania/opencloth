// Last modified: 29 December 2026
// app/methods/corotated_fem_method.cpp: corotated linear finite elements
// (opencloth/corotated_fem.h, #57). With the scene's soft body it simulates
// the beam's tetrahedra as an elastic solid (the 0.1 demo
// OpenCloth_CoRotated_Linear_FEM); with the cloth, its triangles as
// membranes (Etzmuss et al. 2003) with bending springs. One implicit step a
// frame, solved with conjugate gradients. With OGC's contact model (#96) the
// cloth's contacts with itself are OGC's energy in that step (SubstepStart,
// CollideSelf: the displacement bounds).
//
// "stiffness warping" off shows what corotation is for: plain linear
// elasticity treats a rotated element as deformed, so the beam grows and
// the cloth balloons as soon as they turn.
//
// "Elements", under Display, is a debug view of the finite elements: each coloured by its
// strain, stress, volume change, plastic strain or rotation (with a colour
// bar), shrunk towards its centre so that the tetrahedra inside the beam show,
// and its rotation frame drawn at its centre.
#include "methods.h"
#include "mass_spring_ui.h"
#include "../cloth_method.h"
#include "../renderer.h"

#include <imgui.h>
#include <implot.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <array>

#include "opencloth/corotated_fem.h"

namespace {

class CorotatedFem : public ClothMethod {
public:
	const char* Name() const override { return "Corotated FEM"; }
	const char* Description() const override {
		return "Corotated linear finite elements: tetrahedra for the soft body (as the 0.1 demo), triangles "
		       "for the cloth (Etzmuss et al. 2003); implicit Euler with conjugate gradients.";
	}

	void Step(opencloth::Real dt) override {
		opencloth::MouseDrag mouse;
		mouse.index = MouseIndex();
		mouse.target = MouseTarget();
		mouse.spring = mouse_spring_;
		const int substeps = SoftBody() ? body_.substeps : cloth_material_.substeps;
		const opencloth::Real h = dt / opencloth::Real(substeps);
		Settings();
		AdvanceWind(dt);
		for (int s = 0; s < substeps; s++) {
			fem_.self_contacts = SubstepStart(h);		// with OGC's contact model, the self-contacts in the solve (#96)
			fem_.Step(cloth_.particles, opencloth::Vec3(0, gravity_, 0), mouse, h, WindForces());
			CollideScene(opencloth::Real(s + 1) * h, h);
			CollideSelf(h);
		}
	}

protected:
	int SelfContactsInSolver() const override { return kAsImplicit; }		// OGC's energy in the implicit step (#96)
	void InitSolver() override {
		if (!SoftBody())		// sixteen substeps in the contact scenes (its contacts are outside its solve)
			SceneSubsteps(cloth_material_.substeps, scene_substeps_, 16, 4);
		Settings();
		if (SoftBody())
			fem_.InitTets(cloth_, body_.young, body_.poisson);
		else
			fem_.InitTriangles(cloth_, cloth_material_.young, cloth_material_.poisson, SceneBending(ks_bend_), SceneBending(kd_bend_));
		// the tetrahedron each surface triangle belongs to, to colour the surface
		surface_owner_.clear();
		if (SoftBody()) {
			std::map<std::array<std::uint32_t, 3>, int> face_owner;
			for (std::size_t t = 0; t < cloth_.num_tets(); t++)
				for (int skip = 0; skip < 4; skip++) {
					std::array<std::uint32_t, 3> f;
					int k = 0;
					for (int c = 0; c < 4; c++)
						if (c != skip) f[k++] = cloth_.tets[4 * t + c];
					std::sort(f.begin(), f.end());
					face_owner[f] = int(t);
				}
			for (std::size_t t = 0; t < cloth_.num_triangles(); t++) {
				std::array<std::uint32_t, 3> f = { cloth_.triangles[3 * t], cloth_.triangles[3 * t + 1], cloth_.triangles[3 * t + 2] };
				std::sort(f.begin(), f.end());
				surface_owner_.push_back(face_owner[f]);
			}
		}
	}

	// the debug view of the elements, instead of the surface
	bool DrawElements(Renderer& renderer, const std::vector<float>& xyz) override {
		if (color_by_ == 0 && shrink_ <= 0 && !frames_)
			return false;
		fem_.ElementStates(cloth_.particles, states_);
		const std::size_t ne = states_.size();
		// the values and their range
		values_.resize(ne);
		for (std::size_t k = 0; k < ne; k++)
			values_[k] = float(Value(states_[k]));
		if (color_by_ != 0 && ne > 0) {
			if (auto_range_) {
				std::vector<float> sorted = values_;
				std::sort(sorted.begin(), sorted.end());
				lo_ = sorted[ne * 2 / 100];
				hi_ = sorted[std::min(ne - 1, ne * 98 / 100)];
				if (hi_ <= lo_) hi_ = lo_ + 1e-6f;
			}
		}
		auto color = [&](std::size_t k, float* rgb) {
			if (color_by_ == 0) { rgb[0] = 0.85f; rgb[1] = 0.45f; rgb[2] = 0.25f; return; }
			if (states_[k].volume_ratio <= 0 && states_[k].corners == 4) { rgb[0] = 1; rgb[1] = 0; rgb[2] = 1; return; }	// inside out
			const float t = std::min(1.0f, std::max(0.0f, (values_[k] - lo_) / (hi_ - lo_)));
			const ImVec4 c = ImPlot::SampleColormap(t, ImPlotColormap_Viridis);
			rgb[0] = c.x; rgb[1] = c.y; rgb[2] = c.z;
		};
		auto at = [&](std::uint32_t i) { return glm::vec3(xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]); };
		tri_xyz_.clear(); tri_nrm_.clear(); tri_rgb_.clear(); edge_xyz_.clear();
		auto triangle = [&](glm::vec3 a, glm::vec3 b, glm::vec3 c, const float* rgb) {
			const glm::vec3 nrm = glm::cross(b - a, c - a);
			for (const glm::vec3& v : { a, b, c }) {
				tri_xyz_.insert(tri_xyz_.end(), { v.x, v.y, v.z });
				tri_nrm_.insert(tri_nrm_.end(), { nrm.x, nrm.y, nrm.z });
				tri_rgb_.insert(tri_rgb_.end(), { rgb[0], rgb[1], rgb[2] });
			}
		};
		auto edge = [&](glm::vec3 a, glm::vec3 b) { edge_xyz_.insert(edge_xyz_.end(), { a.x, a.y, a.z, b.x, b.y, b.z }); };
		const float keep = 1.0f - shrink_;
		if (shrink_ <= 0 && SoftBody()) {
			// the surface, each triangle in its tetrahedron's colour
			for (std::size_t t = 0; t < cloth_.num_triangles(); t++) {
				float rgb[3];
				color(std::size_t(surface_owner_[t]), rgb);
				const std::uint32_t* v = &cloth_.triangles[3 * t];
				triangle(at(v[0]), at(v[1]), at(v[2]), rgb);
				edge(at(v[0]), at(v[1])); edge(at(v[1]), at(v[2])); edge(at(v[2]), at(v[0]));
			}
		} else {
			for (std::size_t k = 0; k < ne; k++) {
				const auto& st = states_[k];
				glm::vec3 x[4], centre(0.0f);
				for (int c = 0; c < st.corners; c++) { x[c] = at(st.v[c]); centre += x[c]; }
				centre /= float(st.corners);
				for (int c = 0; c < st.corners; c++) x[c] = centre + keep * (x[c] - centre);
				float rgb[3];
				color(k, rgb);
				if (st.corners == 4) {
					triangle(x[0], x[2], x[1], rgb); triangle(x[0], x[1], x[3], rgb);
					triangle(x[0], x[3], x[2], rgb); triangle(x[1], x[2], x[3], rgb);
					for (int a = 0; a < 4; a++) for (int b = a + 1; b < 4; b++) edge(x[a], x[b]);
				} else {
					triangle(x[0], x[1], x[2], rgb);
					edge(x[0], x[1]); edge(x[1], x[2]); edge(x[2], x[0]);
				}
			}
		}
		glEnable(GL_POLYGON_OFFSET_FILL);
		glPolygonOffset(1.0f, 1.0f);
		renderer.ColoredTriangles(tri_xyz_.data(), tri_nrm_.data(), tri_rgb_.data(), tri_xyz_.size() / 3);
		glDisable(GL_POLYGON_OFFSET_FILL);
		if (display.wireframe)
			renderer.Lines(edge_xyz_.data(), edge_xyz_.size() / 3, glm::vec4(0.12f, 0.12f, 0.16f, 1));
		if (frames_) {
			// each element's rotation: its axes at its centre, x red, y green, z blue
			frame_xyz_.clear(); frame_rgb_.clear();
			const float len = 0.3f * Spacing();
			for (const auto& st : states_) {
				glm::vec3 centre(0.0f);
				for (int c = 0; c < st.corners; c++) centre += at(st.v[c]);
				centre /= float(st.corners);
				const opencloth::Vec3 axes[3] = { st.rotation.c[0], st.rotation.c[1],
				                                  st.corners == 4 ? st.rotation.c[2] : opencloth::Cross(st.rotation.c[0], st.rotation.c[1]) };
				for (int a = 0; a < 3; a++) {
					const glm::vec3 tip = centre + len * glm::vec3(float(axes[a].x), float(axes[a].y), float(axes[a].z));
					frame_xyz_.insert(frame_xyz_.end(), { centre.x, centre.y, centre.z, tip.x, tip.y, tip.z });
					const float r = a == 0 ? 1.0f : 0.2f, g = a == 1 ? 1.0f : 0.2f, b = a == 2 ? 1.0f : 0.2f;
					frame_rgb_.insert(frame_rgb_.end(), { r, g, b, r, g, b });
				}
			}
			renderer.ColoredLines(frame_xyz_.data(), frame_rgb_.data(), frame_xyz_.size() / 3);
		}
		return true;
	}

	void DrawSolverUI() override {
		Material& m = SoftBody() ? body_ : cloth_material_;
		ImGui::SliderInt("substeps", &m.substeps, 1, 20);
		bool rebuild = false;
		if (SoftBody())
			rebuild |= ImGui::SliderFloat("Young's modulus (Pa)", &m.young, 1e3f, 1e7f, "%.3g", ImGuiSliderFlags_Logarithmic);
		else
			rebuild |= ImGui::SliderFloat("Young's modulus x thickness (N/m)", &m.young, 10.0f, 1e5f, "%.3g", ImGuiSliderFlags_Logarithmic);
		rebuild |= ImGui::SliderFloat("Poisson's ratio", &m.poisson, 0.0f, 0.49f, "%.2f");
		if (!SoftBody()) {
			rebuild |= ImGui::SliderFloat("ks bend (N/m)", &ks_bend_, 0.0f, 5000.0f, "%.0f");
			rebuild |= ImGui::SliderFloat("kd bend (N s/m)", &kd_bend_, -5.0f, 0.0f, "%.2f");
		}
		if (rebuild)
			InitSolver();		// K depends on them; keeps the positions as they are
		ImGui::SliderFloat("mass damping (1/s)", &m.mass_damping, 0.0f, 10.0f, "%.2f");
		ImGui::SliderFloat("stiffness damping (s)", &m.stiffness_damping, 0.0f, 0.1f, "%.4f");
		ImGui::Checkbox("stiffness warping", &warping_);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Each element's rotation taken out first. Off: plain linear elasticity, which treats a rotation as a deformation.");
		if (SoftBody()) {
			ImGui::Checkbox("plasticity", &plasticity_);
			if (plasticity_) {
				ImGui::SliderFloat("yield (strain)", &yield_, 0.001f, 0.2f, "%.3f");
				ImGui::SliderFloat("creep (1/s)", &creep_, 0.0f, 5.0f, "%.2f");
				ImGui::SliderFloat("max plastic strain", &max_plastic_, 0.0f, 1.0f, "%.2f");
			}
		}
		ImGui::SliderInt("CG iterations (max)", &max_iterations_, 1, 500);
		ImGui::SliderFloat("CG tolerance", &tolerance_, 1e-6f, 1e-1f, "%.6f", ImGuiSliderFlags_Logarithmic);
		ImGui::TextDisabled("%d elements; %d CG iterations last step", int(fem_.NumElements()), fem_.LastIterations());
		ImGui::SliderFloat("gravity (m/s^2)", &gravity_, -20.0f, 0.0f, "%.2f");
		MouseSliders(mouse_spring_);
	}

	// the elements' debug view, under Display
	void DrawDisplayUI() override {
		ImGui::SeparatorText("Elements (corotated FEM)");
		const char* modes[] = { "off", "strain", "stress (von Mises)", "volume change", "plastic strain", "rotation" };
		ImGui::Combo("colour by", &color_by_, modes, 6);
		ImGui::SliderFloat("shrink", &shrink_, 0.0f, 0.9f, "%.2f");
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Each element drawn on its own, shrunk towards its centre: the tetrahedra inside the beam show.");
		ImGui::Checkbox("rotation frames", &frames_);
		if (ImGui::IsItemHovered())
			ImGui::SetTooltip("Each element's rotation R at its centre: x red, y green, z blue (a triangle's normal).");
		if (color_by_ == 0)
			return;
		ImGui::Checkbox("auto range (2nd to 98th percentile)", &auto_range_);
		if (!auto_range_) {
			ImGui::InputFloat("from", &lo_, 0, 0, "%.4g");
			ImGui::InputFloat("to", &hi_, 0, 0, "%.4g");
		}
		// the colour bar
		ImDrawList* draw = ImGui::GetWindowDrawList();
		const ImVec2 p = ImGui::GetCursorScreenPos();
		const float w = ImGui::GetContentRegionAvail().x, h = 12.0f;
		for (int k = 0; k < 64; k++) {
			const ImU32 c = ImGui::ColorConvertFloat4ToU32(ImPlot::SampleColormap((k + 0.5f) / 64, ImPlotColormap_Viridis));
			draw->AddRectFilled(ImVec2(p.x + w * k / 64, p.y), ImVec2(p.x + w * (k + 1) / 64 + 1, p.y + h), c);
		}
		ImGui::Dummy(ImVec2(w, h));
		const char* units[] = { "", "", SoftBody() ? "Pa" : "N/m", "V/V0", "", "deg" };
		ImGui::Text("%.4g", double(lo_));
		char text[64];
		std::snprintf(text, sizeof(text), "%.4g %s", double(hi_), units[color_by_]);
		ImGui::SameLine(std::max(0.0f, w - ImGui::CalcTextSize(text).x));
		ImGui::TextUnformatted(text);
		if (color_by_ == 3 && SoftBody())
			ImGui::TextDisabled("Magenta: inside out (V < 0).");
	}

	// the value an element is coloured by
	double Value(const opencloth::CorotatedFem::ElementState& st) const {
		switch (color_by_) {
		case 1: return double(st.strain);
		case 2: return double(st.stress);
		case 3: return double(st.volume_ratio);
		case 4: return double(st.plastic);
		case 5: return double(st.angle) * 180.0 / 3.14159265358979;
		default: return 0.0;
		}
	}

private:
	struct Material {
		float young, poisson, mass_damping, stiffness_damping;
		int substeps;
	};
	// a soft foam beam: it sags about 30 cm under its own weight
	Material body_ = { 3e4f, 0.33f, 1.0f, 0.0f, 1 };
	// cloth: a membrane of 1000 N/m, about as stiff as the mass-spring cloth's
	// springs; 4 substeps, or it lands deep in the ellipsoid and the contact's
	// push puts energy in (there is no strain limiting to take it up)
	Material cloth_material_ = { 1000.0f, 0.3f, 0.5f, 0.0f, 4 };
	bool scene_substeps_ = false;
	float ks_bend_ = 600.0f, kd_bend_ = -2.0f;
	bool warping_ = true, plasticity_ = false;
	float yield_ = 0.04f, creep_ = 0.2f, max_plastic_ = 0.2f;
	int max_iterations_ = 100;
	float tolerance_ = 0.001f;
	float gravity_ = -9.81f;
	opencloth::MouseSpring mouse_spring_;
	opencloth::CorotatedFem fem_;

	// the elements' debug view
	int color_by_ = 0;
	float shrink_ = 0.0f;
	bool frames_ = false, auto_range_ = true;
	float lo_ = 0.0f, hi_ = 1.0f;
	std::vector<int> surface_owner_;
	std::vector<opencloth::CorotatedFem::ElementState> states_;
	std::vector<float> values_, tri_xyz_, tri_nrm_, tri_rgb_, edge_xyz_, frame_xyz_, frame_rgb_;

	void Settings() {
		const Material& m = SoftBody() ? body_ : cloth_material_;
		fem_.mass_damping = m.mass_damping;
		fem_.stiffness_damping = m.stiffness_damping;
		fem_.stiffness_warping = warping_;
		fem_.plasticity = plasticity_;
		fem_.yield = yield_;
		fem_.creep = creep_;
		fem_.max_plastic = max_plastic_;
		fem_.max_iterations = max_iterations_;
		fem_.tolerance = tolerance_;
	}
};

}	// namespace

std::unique_ptr<Method> MakeCorotatedFem() { return std::unique_ptr<Method>(new CorotatedFem()); }
