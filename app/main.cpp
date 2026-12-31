// Last modified: 31 December 2026
// app/main.cpp: the OpenCloth showcase app. One window with every method:
// pick one, change its parameters, pause, step or reset it, and compare how
// long the methods take. The methods themselves are in methods/, behind the
// Method interface (method.h).
//
// Controls: left drag on the cloth pulls a particle (a pinned corner follows
// the mouse), left drag elsewhere turns the camera, right or middle drag moves
// it, the wheel zooms. Space pauses, S steps when paused, R resets.
//
// Command line (also for testing without a person at the screen):
//   --method N           start with method N (0 = the first)
//   --frames N           quit after N frames, stepping exactly 1/60 s per frame
//   --screenshot FILE    save the last frame as a PPM image
//   --shape N            the still shape: 0 none, 1 the table (a mesh), 2 the torus (a distance field)
//   --body N             what is simulated: 0 the cloth, 1 the soft body (tetrahedra)
//   --gpu-textures       open the GPU methods' textures window
//   --gpu-bench          run the start method through contact scene --scene N for
//                        the scene's duration and print bench_solvers --part E's row
//                        for it (app/contact_bench.h): the GPU methods' benchmark
//   --gpu-broad-phase hash the GPU self-collision's broad phase: the box hash
//                        instead of the linear BVH (#40; the default)
//   --contact-model proximity  the self-collision's contacts by the
//                        proximity tests instead of Offset Geometric Contact's
//                        sets (#96; the default, 'ogc')
//   --show-ogc contacts|bounds|both  OGC's views: its contacts, the displacement bounds
//   --gpu-bounds off     the GPU self-collision without the displacement
//                        bounds (#95; every particle at most 10 m/s)
#include <GL/glew.h>
#include <GLFW/glfw3.h>

#include <imgui.h>
#include <imgui_impl_glfw.h>
#include <imgui_impl_opengl3.h>
#include <implot.h>

#include "camera.h"
#include "cloth_method.h"
#include "contact_bench.h"
#include "method.h"
#include "methods/methods.h"
#include "renderer.h"
#include "timing.h"
#include "../demos/common/gpu_stages.h"

#include "opencloth/profile.h"
#include "opencloth/ccd.h"
#include "opencloth/stepping.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

namespace {

// a colour per method, in the timing plots (the web app's colours)
ImU32 MethodColor(std::size_t i) {
	const ImU32 colors[] = { IM_COL32(76, 194, 255, 255), IM_COL32(255, 179, 71, 255), IM_COL32(123, 216, 143, 255),
	                         IM_COL32(255, 107, 154, 255), IM_COL32(199, 146, 234, 255), IM_COL32(247, 140, 108, 255),
	                         IM_COL32(240, 220, 90, 255), IM_COL32(120, 220, 230, 255) };
	return colors[i % (sizeof(colors) / sizeof(colors[0]))];
}

std::vector<std::unique_ptr<Method>> MakeMethods() {
	std::vector<std::unique_ptr<Method>> m;
	m.push_back(MakeExplicitEuler());
	m.push_back(MakeSemiImplicitEuler());
	m.push_back(MakeVerlet());
	m.push_back(MakeImplicitEuler());
	m.push_back(MakeImex());
	m.push_back(MakeCorotatedFem());
	m.push_back(MakeMeshlessFem());
	m.push_back(MakePbd());
	m.push_back(MakeXpbd());
	m.push_back(MakeSbd());
	m.push_back(MakeVbd());
	m.push_back(MakeAvbd());
	m.push_back(MakePd());
	m.push_back(MakeEsic());
	m.push_back(MakeIpc());
	m.push_back(MakeMeshlessCloth());
	m.push_back(MakeGpuPbd());
	m.push_back(MakeGpuMassSpring());
	m.push_back(MakeGpuImplicit());
	m.push_back(MakeGpuExplicitEuler());
	m.push_back(MakeGpuSemiImplicitEuler());
	m.push_back(MakeGpuMidpoint());
	m.push_back(MakeGpuRK4());
	m.push_back(MakeGpuImex());
	m.push_back(MakeGpuXpbd());
	m.push_back(MakeGpuSbd());
	m.push_back(MakeGpuPd());
	m.push_back(MakeGpuVbd());
	m.push_back(MakeGpuAvbd());
	m.push_back(MakeGpuCorotatedFem());
	m.push_back(MakeGpuMeshlessFem());
	m.push_back(MakeGpuMeshlessCloth());
	m.push_back(MakeGpuEsic());		// last: the methods' numbers (--method N) stay as they were
	return m;
}

struct App {
	std::vector<std::unique_ptr<Method>> methods = MakeMethods();
	std::vector<Timing> timing = std::vector<Timing>(methods.size());
	int current = 0;
	Camera camera;
	opencloth::FixedTimeStep stepper = opencloth::FixedTimeStep(opencloth::Real(1) / 60, 5);
	bool paused = false;
	bool step_once = false;
	long steps = 0;					// since the last reset, for the simulated time
	// the Statistics tab's: frames drawn and steps taken since the start,
	// the last frame's steps and their time on the CPU
	long render_frames = 0, physics_frames = 0;
	int frame_steps = 0;
	double frame_cpu_ms = 0;
	double total_mean_ms = 0;		// the Statistics table's Total, its mean over about 60 frames
	bool show_kernels = true;		// the Solver timing table open: the solvers' stages timed
	bool dragging_particle = false;	// the method took the mouse
	bool turning_camera = false;

	// a method switch or reset asked for from the panel or a key, done at the
	// next frame's start, after a frame that says "compiling shaders" when a
	// GPU method's shaders may not be ready (NeedsNotice())
	int requested = -1;
	bool reset_requested = false;
	std::vector<bool> started = std::vector<bool>(methods.size(), false);	// each method's Init() done once
	int shaders_left = 0;				// StepGpuPrecompile()'s, for the panel
	bool time_first_step = false;		// the console line after a GPU method's Init()
	double init_ms = 0;

	// the cloth's crossings of itself, live: the edge-triangle pairs that cross
	// (opencloth::CountIntersections, as --gpu-bench and bench_solvers count
	// them), every 'crossings_every' frames while self-collision is on (a GPU
	// method's positions read back for it), and the most since the reset
	opencloth::CollisionMesh crossings_mesh;
	int crossings = -1, most_crossings = 0, crossings_every = 10;
	long crossings_frame = 0;
	void CountCrossings() {
		ClothMethod* m = dynamic_cast<ClothMethod*>(&method());
		if (!m || !ClothMethod::collision.self || ++crossings_frame % crossings_every != 0) {
			if (!m || !ClothMethod::collision.self) crossings = -1;
			return;
		}
		const opencloth::Cloth& cloth = m->Current();
		const opencloth::ParticleData& q = cloth.particles;
		if (cloth.triangles.empty() || q.size() == 0) { crossings = -1; return; }
		if (crossings_mesh.num_particles != q.size()) crossings_mesh = opencloth::MakeCollisionMesh(cloth);
		crossings = int(opencloth::CountIntersections(crossings_mesh, opencloth::Points{ q.x.data(), q.y.data(), q.z.data() }));
		most_crossings = std::max(most_crossings, crossings);
	}

	Method& method() { return *methods[current]; }
	bool IsGpu(int i) const { return methods[std::size_t(i)]->GpuStepMs() >= 0; }
	bool NeedsNotice(int i) const { return IsGpu(i) && (shaders_left > 0 || !started[std::size_t(i)]); }

	void Reset() {
		const auto start = std::chrono::steady_clock::now();
		method().Init();
		if (IsGpu(current)) {		// its shaders compiled now (drawn once), timed to the console with its first step
			WarmUpGpuPrograms();
			glFinish();
			init_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
			time_first_step = true;
		}
		started[std::size_t(current)] = true;
		stepper.Reset();
		steps = 0;
		dragging_particle = false;
		crossings = -1;
		most_crossings = 0;
		crossings_mesh = opencloth::CollisionMesh();		// another method's cloth may differ
	}
	void Select(int i) {
		if (i == current)
			return;
		current = i;
		total_mean_ms = 0;
		Reset();
	}

	MouseEvent Event(MouseEvent::Type type, const ImVec2& mouse) const {
		MouseEvent e;
		e.type = type;
		camera.Ray(mouse.x, mouse.y, e.origin, e.direction);
		return e;
	}

	// mouse and keys, when the user interface does not use them
	void HandleInput(float pixel_scale) {
		ImGuiIO& io = ImGui::GetIO();
		const ImVec2 mouse(io.MousePos.x * pixel_scale, io.MousePos.y * pixel_scale);
		if (!io.WantCaptureMouse) {
			if (ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
				dragging_particle = method().OnMouse(Event(MouseEvent::Press, mouse));
				turning_camera = !dragging_particle;
			}
			if (io.MouseWheel != 0)
				camera.Zoom(io.MouseWheel);
			if (ImGui::IsMouseDragging(ImGuiMouseButton_Right) || ImGui::IsMouseDragging(ImGuiMouseButton_Middle))
				camera.Pan(io.MouseDelta.x, io.MouseDelta.y);
		}
		if (ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
			if (dragging_particle && (io.MouseDelta.x != 0 || io.MouseDelta.y != 0))
				method().OnMouse(Event(MouseEvent::Move, mouse));
			else if (turning_camera)
				camera.Orbit(io.MouseDelta.x, io.MouseDelta.y);
		}
		if (ImGui::IsMouseReleased(ImGuiMouseButton_Left)) {
			if (dragging_particle)
				method().OnMouse(Event(MouseEvent::Release, mouse));
			dragging_particle = turning_camera = false;
		}
		if (!io.WantCaptureKeyboard) {
			if (ImGui::IsKeyPressed(ImGuiKey_Space, false)) paused = !paused;
			if (ImGui::IsKeyPressed(ImGuiKey_S) && paused) step_once = true;
			if (ImGui::IsKeyPressed(ImGuiKey_R, false)) reset_requested = true;
		}
	}

	// runs the fixed steps for a frame of frame_seconds and times them
	void Simulate(double frame_seconds) {
		if (!paused)
			stepper.AddTime(frame_seconds);
		const auto start = std::chrono::steady_clock::now();
		int n = 0;
		while (stepper.TakeStep()) {
			method().BeforeStep(stepper.step);
			method().Step(stepper.step);
			method().AfterStep(stepper.step);
			n++;
		}
		if (step_once) {
			method().BeforeStep(stepper.step);
			method().Step(stepper.step);
			method().AfterStep(stepper.step);
			n++;
			step_once = false;
		}
		if (time_first_step && n > 0) {		// a GPU method's set-up and first steps, waited for
			glFinish();
			const std::chrono::duration<double, std::milli> first = std::chrono::steady_clock::now() - start;
			std::printf("%s: set up in %.1f ms (shaders compiled), first %d step%s in %.1f ms\n", method().Name(), init_ms, n,
			            n > 1 ? "s" : "", first.count());
			std::fflush(stdout);
			time_first_step = false;
		}
		physics_frames += n;
		if (n > 0) {		// a frame without steps (drawn faster than 60 Hz) keeps the last one's
			frame_steps = n;
			frame_cpu_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
		}
		GpuProfileFrameEnd();		// the GPU passes' times, into the profile (gpu_verlet_method.cpp)
		opencloth::profile::FrameEnd();
		if (n > 0) {
			const double gpu = method().GpuStepMs(), total = gpu >= 0 ? gpu * n : frame_cpu_ms;
			total_mean_ms = total_mean_ms > 0 ? total_mean_ms + (total - total_mean_ms) / 60 : total;
		}
		if (n > 0) {
			const std::chrono::duration<double, std::milli> ms = std::chrono::steady_clock::now() - start;
			const double gpu = method().GpuStepMs();
			const double stretch = method().Stretch();
			if (gpu < 0)
				timing[current].Add(float(ms.count()), n, stretch < 0 ? -1.0f : float(stretch * 100.0));
			else if (gpu > 0)		// the GPU's own time (see Method::GpuStepMs)
				timing[current].Add(float(gpu * n), n);
			steps += n;
		}
	}

	void DrawPanel() {
		ImGui::SetNextWindowPos(ImVec2(10, 10), ImGuiCond_FirstUseEver);
		ImGui::SetNextWindowSize(ImVec2(400, 700), ImGuiCond_FirstUseEver);
		ImGui::Begin("OpenCloth");

		// the methods in two groups, the CPU ones and then the GPU ones (a GPU
		// method reports its own GPU time: GpuStepMs() >= 0)
		if (ImGui::BeginCombo("method", method().Name())) {
			for (int gpu = 0; gpu < 2; gpu++) {
				ImGui::SeparatorText(gpu ? "GPU (GLSL)" : "CPU");
				for (std::size_t i = 0; i < methods.size(); i++) {
					if ((methods[i]->GpuStepMs() >= 0) != (gpu == 1))
						continue;
					const bool is_current = int(i) == current;
					if (ImGui::Selectable(methods[i]->Name(), is_current) && !is_current)
						requested = int(i);
					if (is_current)
						ImGui::SetItemDefaultFocus();
				}
			}
			ImGui::EndCombo();
		}
		ImGui::TextWrapped("%s", method().Description());

		if (ImGui::Button(paused ? "Run" : "Pause", ImVec2(70, 0)))
			paused = !paused;
		ImGui::SameLine();
		ImGui::BeginDisabled(!paused);
		if (ImGui::Button("Step"))
			step_once = true;
		ImGui::EndDisabled();
		ImGui::SameLine();
		if (ImGui::Button("Reset"))
			reset_requested = true;
		ImGui::Text("%d particles, %.2f s simulated", method().NumParticles(), steps * stepper.step);
		if (shaders_left > 0)
			ImGui::TextDisabled("Compiling the GPU methods' shaders in the background: %d left", shaders_left);
		if (crossings >= 0) {
			const ImVec4 colour = crossings > 0 ? ImVec4(1.0f, 0.4f, 0.3f, 1.0f) : most_crossings > 0 ? ImVec4(1.0f, 0.8f, 0.3f, 1.0f)
			                                                              : ImVec4(0.5f, 0.9f, 0.5f, 1.0f);
			ImGui::TextColored(colour, "Self-crossings: %d now, %d at most since the reset", crossings, most_crossings);
			if (ImGui::IsItemHovered())
				ImGui::SetTooltip("Edge-triangle pairs of the cloth that cross (CountIntersections), every %d frames:\n"
				                  "0 for a cloth that never passes through itself.", crossings_every);
		}
		ImGui::Separator();

		method().DrawUI();
		// a new scene says where to look from
		if (method().TakeView(camera.target, camera.distance, camera.yaw, camera.pitch)) {
			stepper.Reset();		// the method has restarted
			steps = 0;
		}

		if (ImGui::CollapsingHeader("Help")) {
			ImGui::TextWrapped(
				"Left drag on the cloth: pull a particle (a pinned corner follows the mouse).\n"
				"Left drag elsewhere: turn the camera. Right or middle drag: move it. Wheel: zoom.\n"
				"Space: pause or run. S: one step when paused. R: reset.\n"
				"The simulation advances in fixed steps of 1/60 s; a slow frame catches up by at most 5 steps.");
		}
		ImGui::End();
	}

	void DrawTiming(float window_width, float window_height) {
		ImGui::SetNextWindowPos(ImVec2(window_width - 590, window_height - 580), ImGuiCond_FirstUseEver);
		ImGui::SetNextWindowSize(ImVec2(580, 570), ImGuiCond_FirstUseEver);
		ImGui::Begin("Timing");
		const Timing& t = timing[current];
		bool timing_stages = false;
		if (ImGui::BeginTabBar("measures")) {
			if (ImGui::BeginTabItem("Time")) {
				ImGui::Text("%s: %.2f ms per 1/60 s step (mean%s)", method().Name(), t.MeanPerStep(),
				            method().GpuStepMs() >= 0 ? ", GPU time" : "");
				ImGui::Text("last frame: %.2f ms", t.Last());
				std::vector<double> means;
				for (const Timing& tm : timing) means.push_back(tm.MeanPerStep());
				DrawMeasure("Simulation time per frame", "ms", t.frame_ms, t, "Mean time per step", means, "%.2f");
				ImGui::EndTabItem();
			}
			// the largest stretch of a warp or weft edge after each frame (#60):
			// how far each method lets the cloth stretch, next to what it costs
			if (ImGui::BeginTabItem("Stretch")) {
				if (method().Stretch() < 0)
					ImGui::TextDisabled("%s keeps its particles on the GPU: no stretch measured.", method().Name());
				else
					ImGui::Text("%s: largest warp or weft stretch %.2f %% (mean %.2f %%, most %.2f %%)", method().Name(), t.LastStretch(),
					            t.MeanStretch(), t.most_stretch);
				ImGui::TextDisabled("(length - rest) / rest of the most stretched structural edge, after each frame");
				std::vector<double> means;
				for (const Timing& tm : timing) means.push_back(tm.MeanStretch());
				DrawMeasure("Largest stretch per frame", "%", t.stretch, t, "Mean largest stretch (%)", means, "%.2f %%");
				ImGui::EndTabItem();
			}
			if (ImGui::BeginTabItem("Statistics")) {
				timing_stages = DrawStatistics();
				ImGui::EndTabItem();
			}
			ImGui::EndTabBar();
		}
		// the stages timed only while the Statistics tab's table shows them
		if (opencloth::profile::Enabled() != timing_stages) opencloth::profile::Enable(timing_stages);
		GpuProfileEnable(timing_stages);
		if (ImGui::Button("Clear timings"))
			for (Timing& tm : timing)
				tm.Clear();
		ImGui::SameLine();
		ImGui::TextDisabled("(switch methods to compare them)");
		ImGui::End();
	}

	// The statistics, as other cloth simulators show them: the device, the
	// frames drawn and simulated, the frame rate, the CPU and GPU time of the
	// last frame's steps, the particles; the solver's time a step frame by
	// frame; and the solver's stages (opencloth/profile.h: a CPU method's
	// marked stages, a GPU method's passes by shader, gpu_cloth::GpuProfiler)
	// with their time this frame, their mean and their share, the two
	// longest in orange (the Timing window's Statistics tab). True while that
	// table shows: the stages are timed only then.
	bool DrawStatistics() {
		bool timing_stages = false;
		{
			const Timing& t = timing[current];
			const double gpu = method().GpuStepMs();
			const char* device = reinterpret_cast<const char*>(glGetString(GL_RENDERER));
			if (ImGui::BeginTable("stats", 2)) {
				auto row = [](const char* name, const char* format, double value, const char* text = nullptr) {
					ImGui::TableNextRow();
					ImGui::TableNextColumn();
					ImGui::TextUnformatted(name);
					ImGui::TableNextColumn();
					if (text) ImGui::TextUnformatted(text);
					else ImGui::Text(format, value);
				};
				row("Device:", "", 0, device ? device : "?");
				row("Render Frame:", "%.0f", double(render_frames));
				row("Physics Frame:", "%.0f", double(physics_frames));
				row("Render FrameRate:", "%.0f FPS", double(ImGui::GetIO().Framerate));
				row("CPU time:", "%.2f ms", frame_cpu_ms);
				if (gpu >= 0) row("GPU time:", "%.2f ms", gpu * frame_steps);
				else row("GPU time:", "", 0, "- (a CPU method)");
				row("Num Particles:", "%.0f", double(method().NumParticles()));
				ImGui::EndTable();
			}
			char title[96];
			const double per_step = t.MeanPerStep();
			std::snprintf(title, sizeof(title), "Solver: %.2f ms (%.2f FPS)##solver", per_step, per_step > 0 ? 1000.0 / per_step : 0.0);
			if (ImPlot::BeginPlot(title, ImVec2(-1, 110), ImPlotFlags_NoLegend | ImPlotFlags_NoMenus)) {
				ImPlot::SetupAxes(nullptr, "ms", ImPlotAxisFlags_AutoFit | ImPlotAxisFlags_NoTickLabels, ImPlotAxisFlags_AutoFit);
				ImPlotSpec spec;
				spec.Offset = (t.frames == Timing::kHistory) ? t.head : 0;
				spec.LineColor = ImVec4(0.85f, 0.85f, 0.85f, 1.0f);
				ImPlot::PlotLine("solver", t.frame_ms.data(), t.frames, 1.0, 0.0, spec);
				ImPlot::EndPlot();
			}
			show_kernels = ImGui::CollapsingHeader("Solver timing", show_kernels ? ImGuiTreeNodeFlags_DefaultOpen : 0);
			ImGui::SameLine();
			ImGui::TextDisabled("(?)");
			if (ImGui::IsItemHovered())
				ImGui::SetTooltip("Each stage's time in the last frame's steps, its mean, and its share of the total.\n"
				                  "CPU methods: the solvers' marked stages (opencloth/profile.h), nested ones indented.\n"
				                  "GPU methods: each pass's GPU time by its shader (timestamp queries).\n"
				                  "Timing them costs a little: only while this table is open.");
			if (show_kernels) {
				timing_stages = true;
				const std::vector<opencloth::profile::Stage>& stages = opencloth::profile::LastFrame();
				const double total = gpu >= 0 ? gpu * frame_steps : frame_cpu_ms;
				double sum = 0, sum_mean = 0, first = -1, second = -1;
				for (const opencloth::profile::Stage& st : stages)
					if (st.depth == 0) {
						sum += st.ms;
						sum_mean += st.mean_ms;
						if (st.ms > first) { second = first; first = st.ms; }
						else if (st.ms > second) second = st.ms;
					}
				if (stages.empty())
					ImGui::TextDisabled(paused ? "Paused: run or step to time the stages." : "Timing the stages from the next frame.");
				else if (ImGui::BeginTable("kernels", 4, ImGuiTableFlags_RowBg)) {
					const float number = ImGui::CalcTextSize("000.00 ms").x;
					ImGui::TableSetupColumn("Kernel", ImGuiTableColumnFlags_WidthStretch);
					ImGui::TableSetupColumn("Time (ms)", ImGuiTableColumnFlags_WidthFixed, number);
					ImGui::TableSetupColumn("Avg (ms)", ImGuiTableColumnFlags_WidthFixed, number);
					ImGui::TableSetupColumn("%", ImGuiTableColumnFlags_WidthFixed, ImGui::CalcTextSize("100.00 %").x);
					ImGui::TableHeadersRow();
					auto line = [total](const std::string& name, double ms, double mean, bool hot) {
						const ImVec4 orange(1.0f, 0.65f, 0.1f, 1.0f), plain = ImGui::GetStyleColorVec4(ImGuiCol_Text);
						ImGui::TableNextRow();
						ImGui::TableNextColumn();
						ImGui::TextColored(hot ? orange : plain, "%s", name.c_str());
						ImGui::TableNextColumn();
						ImGui::TextColored(hot ? orange : plain, "%.2f ms", ms);
						ImGui::TableNextColumn();
						ImGui::TextColored(hot ? orange : plain, "%.2f ms", mean);
						ImGui::TableNextColumn();
						ImGui::TextColored(hot ? orange : plain, "%.2f %%", total > 0 ? 100.0 * ms / total : 0.0);
					};
					for (const opencloth::profile::Stage& st : stages)
						line(std::string(std::size_t(2 * st.depth), ' ') + st.name, st.ms, st.mean_ms,
						     st.depth == 0 && st.ms > 0 && (st.ms == first || st.ms == second));
					line("KernelSum", sum, sum_mean, false);
					line("Total", total, total_mean_ms, false);
					ImGui::EndTable();
				}
			}
		}
		return timing_stages;
	}

	// one measure: the current method frame by frame, and every method side
	// by side, a horizontal bar each with its value (none for those that have
	// not run yet); the names without "(...)"
	void DrawMeasure(const char* title, const char* unit, const std::vector<float>& history, const Timing& t, const char* bars_title,
	                 const std::vector<double>& values, const char* format) {
		if (ImPlot::BeginPlot(title, ImVec2(-1, 170), ImPlotFlags_NoLegend)) {
			ImPlot::SetupAxes("frame", unit, ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);
			ImPlotSpec spec;
			spec.Offset = (t.frames == Timing::kHistory) ? t.head : 0;
			spec.LineColor = ImGui::ColorConvertU32ToFloat4(MethodColor(current));
			spec.Flags = ImPlotLineFlags_Shaded;
			spec.FillAlpha = 0.25f;
			ImPlot::PlotLine(method().Name(), history.data(), t.frames, 1.0, 0.0, spec);
			ImPlot::EndPlot();
		}
		std::vector<double> positions;
		std::vector<std::string> names;
		std::vector<const char*> labels;
		for (std::size_t i = 0; i < methods.size(); i++) {
			positions.push_back(double(i));
			std::string name = methods[i]->Name();
			const std::size_t bracket = name.find(" (");
			if (bracket != std::string::npos) name.resize(bracket);
			names.push_back(name);
		}
		for (const std::string& n : names)
			labels.push_back(n.c_str());
		const float row = ImGui::GetTextLineHeight() + 2;
		if (ImPlot::BeginPlot(bars_title, ImVec2(-1, row * float(methods.size()) + 60), ImPlotFlags_NoLegend | ImPlotFlags_NoMenus)) {
			// room right of the longest bar for its value; each method in its colour
			double top = 0;
			for (double v : values) top = std::max(top, v);
			std::vector<ImU32> colors;
			for (std::size_t i = 0; i < methods.size(); i++) colors.push_back(MethodColor(i));
			ImPlot::SetupAxes(unit, nullptr, 0, ImPlotAxisFlags_NoGridLines | ImPlotAxisFlags_Invert);
			ImPlot::SetupAxisLimits(ImAxis_X1, 0, top > 0 ? top * 1.3 : 1.0, ImPlotCond_Always);
			ImPlot::SetupAxisLimits(ImAxis_Y1, -0.5, double(methods.size()) - 0.5, ImPlotCond_Always);
			ImPlot::SetupAxisTicks(ImAxis_Y1, positions.data(), (int)positions.size(), labels.data());
			ImPlotSpec bars;
			bars.FillColors = colors.data();
			bars.LineColors = colors.data();
			bars.Flags = ImPlotBarsFlags_Horizontal;
			ImPlot::PlotBars("mean", values.data(), positions.data(), (int)values.size(), 0.7, bars);
			for (std::size_t i = 0; i < methods.size(); i++)
				if (values[i] > 0) {
					char text[32];
					std::snprintf(text, sizeof(text), format, values[i]);
					ImPlot::PlotText(text, values[i], double(i), ImVec2(4 + 0.5f * ImGui::CalcTextSize(text).x, 0));
				}
			ImPlot::EndPlot();
		}
	}
};

bool SavePPM(const char* path, int w, int h) {
	std::vector<unsigned char> pixels(std::size_t(w) * std::size_t(h) * 3);
	glPixelStorei(GL_PACK_ALIGNMENT, 1);
	glReadPixels(0, 0, w, h, GL_RGB, GL_UNSIGNED_BYTE, pixels.data());
	FILE* f = std::fopen(path, "wb");
	if (!f)
		return false;
	std::fprintf(f, "P6\n%d %d\n255\n", w, h);
	for (int y = h - 1; y >= 0; y--)		// OpenGL's rows go bottom up
		std::fwrite(&pixels[std::size_t(y) * std::size_t(w) * 3], 1, std::size_t(w) * 3, f);
	std::fclose(f);
	return true;
}

void GlfwError(int code, const char* message) { std::fprintf(stderr, "GLFW error %d: %s\n", code, message); }

}	// namespace

int main(int argc, char** argv) {
	int start_method = 0, max_frames = 0, compare_frames = 0;
	bool bench = false;
	int debug_steps = 0;		// #98: --debug-steps, --debug-at
	float debug_at = 0;
	std::string screenshot;
	for (int i = 1; i < argc; i++) {
		if (!std::strcmp(argv[i], "--method") && i + 1 < argc) start_method = std::atoi(argv[++i]);
		else if (!std::strcmp(argv[i], "--frames") && i + 1 < argc) max_frames = std::atoi(argv[++i]);
		else if (!std::strcmp(argv[i], "--screenshot") && i + 1 < argc) screenshot = argv[++i];
		else if (!std::strcmp(argv[i], "--scene") && i + 1 < argc) ClothMethod::scene.setup = std::atoi(argv[++i]);
		else if (!std::strcmp(argv[i], "--gpu-textures")) ClothMethod::display.gpu_textures = true;
		else if (!std::strcmp(argv[i], "--gpu-bench")) bench = true;
		else if (!std::strcmp(argv[i], "--debug-steps") && i + 1 < argc) debug_steps = std::atoi(argv[++i]);		// #98
		else if (!std::strcmp(argv[i], "--debug-at") && i + 1 < argc) debug_at = float(std::atof(argv[++i]));
		else if (!std::strcmp(argv[i], "--gpu-broad-phase") && i + 1 < argc) ClothMethod::collision.gpu_broad_phase = std::strcmp(argv[++i], "hash") == 0 ? 0 : 1;
		else if (!std::strcmp(argv[i], "--contact-model") && i + 1 < argc) ClothMethod::collision.ogc = std::strcmp(argv[++i], "ogc") == 0;
		else if (!std::strcmp(argv[i], "--show-ogc") && i + 1 < argc) {		// OGC's views: contacts, bounds or both
			const char* v = argv[++i];
			ClothMethod::collision.show_ogc_contacts = !std::strcmp(v, "contacts") || !std::strcmp(v, "both");
			ClothMethod::collision.show_ogc_bounds = !std::strcmp(v, "bounds") || !std::strcmp(v, "both");
		}
		else if (!std::strcmp(argv[i], "--gpu-bounds") && i + 1 < argc) ClothMethod::collision.gpu_bounds = std::strcmp(argv[++i], "off") != 0;
		else if (!std::strcmp(argv[i], "--collision")) ClothMethod::collision.self = ClothMethod::collision.ccd = true;
		else if (!std::strcmp(argv[i], "--shape") && i + 1 < argc) ClothMethod::scene.shape = std::atoi(argv[++i]);
		else if (!std::strcmp(argv[i], "--body") && i + 1 < argc) ClothMethod::scene.body = std::atoi(argv[++i]);
		else if (!std::strcmp(argv[i], "--compare") && i + 1 < argc) compare_frames = std::atoi(argv[++i]);
		else if (!std::strcmp(argv[i], "--wind") && i + 1 < argc) { ClothMethod::wind.on = true; ClothMethod::wind.speed = float(std::atof(argv[++i])); }
		else {
			std::fprintf(stderr, "usage: %s [--method N] [--frames N] [--screenshot file.ppm] [--scene N] [--collision] [--shape N] [--body N] [--wind m/s] [--compare N] [--gpu-textures] [--gpu-bench] [--gpu-broad-phase bvh|hash] [--gpu-bounds off] [--contact-model ogc|proximity] [--show-ogc contacts|bounds|both] [--debug-steps N] [--debug-at s]\n", argv[0]);
			return 1;
		}
	}
	if (debug_steps > 0) GpuDebugSteps(debug_steps, debug_at);

	glfwSetErrorCallback(GlfwError);
	if (!glfwInit())
		return 1;
	glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
	glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
	glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
	glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_TRUE);	// needed on macOS
	glfwWindowHint(GLFW_SAMPLES, 4);
	GLFWwindow* window = glfwCreateWindow(1280, 800, "OpenCloth", nullptr, nullptr);
	if (!window) {
		std::fprintf(stderr, "Could not create an OpenGL 3.3 window.\n");
		glfwTerminate();
		return 1;
	}
	glfwMakeContextCurrent(window);
	glfwSwapInterval(1);

	glewExperimental = GL_TRUE;		// GLEW needs this for a core profile
	if (glewInit() != GLEW_OK) {
		std::fprintf(stderr, "Could not initialise GLEW.\n");
		return 1;
	}
	glGetError();	// glewInit can leave GL_INVALID_ENUM behind in a core profile

	IMGUI_CHECKVERSION();
	ImGui::CreateContext();
	ImPlot::CreateContext();
	ImGui::GetIO().IniFilename = nullptr;	// no imgui.ini next to the executable
	ImGui::StyleColorsDark();
	ImGui_ImplGlfw_InitForOpenGL(window, true);
	ImGui_ImplOpenGL3_Init("#version 330 core");

	// "Compiling shaders" over a cleared window for one frame: at the start
	// (the window is otherwise blank until the first frame), and before a GPU
	// method's Init() compiles its shaders (App::NeedsNotice())
	auto notice_frame = [&](const char* name) {
		int w = 0, h = 0;
		glfwGetFramebufferSize(window, &w, &h);
		ImGui_ImplOpenGL3_NewFrame();
		ImGui_ImplGlfw_NewFrame();
		ImGui::NewFrame();
		// drawn straight into the foreground (a new ImGui window is hidden for its first frame)
		const std::string text = name ? std::string("Compiling shaders for ") + name + "..." : std::string("Compiling shaders...");
		const ImGuiViewport* vp = ImGui::GetMainViewport();
		const ImVec2 size = ImGui::CalcTextSize(text.c_str());
		const ImVec2 at(vp->WorkPos.x + 0.5f * (vp->WorkSize.x - size.x), vp->WorkPos.y + 0.5f * (vp->WorkSize.y - size.y));
		ImDrawList* draw = ImGui::GetForegroundDrawList();
		draw->AddRectFilled(ImVec2(at.x - 14, at.y - 10), ImVec2(at.x + size.x + 14, at.y + size.y + 10), IM_COL32(20, 22, 28, 220), 6.0f);
		draw->AddText(at, IM_COL32(221, 221, 221, 255), text.c_str());
		ImGui::Render();
		glViewport(0, 0, w, h);
		glClearColor(0.18f, 0.2f, 0.24f, 1.0f);
		glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
		ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
		glfwSwapBuffers(window);
	};
	notice_frame(nullptr);

	Renderer renderer;
	if (!renderer.Init())
		return 1;

	App app;
	if (start_method < 0 || start_method >= (int)app.methods.size())
		start_method = 0;
	// --compare N: every method runs N frames in turn (filling the timing
	// plots), then the start method; the frames count from there
	int compare_total = compare_frames > 0 ? compare_frames * int(app.methods.size()) : 0;
	app.current = compare_total ? 0 : start_method;
	if (!compare_total && !bench && app.NeedsNotice(app.current))
		notice_frame(app.method().Name());
	app.Reset();
	// then every GPU method's shaders, a few each frame (not while testing)
	if (!compare_total && !bench && !max_frames)
		StartGpuPrecompile();
	// --gpu-bench: the scene's frames, measured after each
	ContactBench contact_bench;
	ClothMethod* benched = bench ? dynamic_cast<ClothMethod*>(&app.method()) : nullptr;
	double bench_ms = 0;
	if (bench) {
		if (!benched || !benched->RunsContactScene()) {
			std::fprintf(stderr, "--gpu-bench: method %d cannot run contact scene %d\n", start_method, ClothMethod::scene.setup);
			return 1;
		}
		benched->CountContacts();
		gpu_stages::Get().on = true;		// the GPU time by stage (#91)
		max_frames = contact_bench.Start(ClothMethod::scene.setup, ClothMethod::scene.quads, opencloth::Real(ClothMethod::scene.gsm));
		compare_total = 0;
	}

	double last = glfwGetTime();
	for (int frame = 0; !glfwWindowShouldClose(window); frame++) {
		glfwPollEvents();
		if (max_frames) {		// testing or benchmarking: the panel's Pause, Reset and method menu do nothing either
			app.paused = false;
			app.requested = -1;
			app.reset_requested = false;
		}
		// a switch or reset from the panel, after a "compiling shaders" frame if needed
		if (app.requested >= 0 || app.reset_requested) {
			const int next = app.requested >= 0 ? app.requested : app.current;
			if (app.NeedsNotice(next))
				notice_frame(app.methods[std::size_t(next)]->Name());
			if (app.requested >= 0 && app.requested != app.current) app.Select(app.requested);
			else app.Reset();
			app.requested = -1;
			app.reset_requested = false;
			last = glfwGetTime();		// the compile is not simulated time
		}
		app.shaders_left = StepGpuPrecompile(3.0);
		int fb_w = 0, fb_h = 0, win_w = 0, win_h = 0;
		glfwGetFramebufferSize(window, &fb_w, &fb_h);
		glfwGetWindowSize(window, &win_w, &win_h);
		app.camera.width = fb_w > 0 ? fb_w : 1;
		app.camera.height = fb_h > 0 ? fb_h : 1;
		const float pixel_scale = win_w > 0 ? float(fb_w) / float(win_w) : 1.0f;	// high-DPI screens

		const double now = glfwGetTime();
		const double frame_seconds = max_frames ? 1.0 / 60.0 : now - last;	// exact steps when testing
		last = now;

		ImGui_ImplOpenGL3_NewFrame();
		ImGui_ImplGlfw_NewFrame();
		ImGui::NewFrame();

		if (compare_total && frame <= compare_total && frame % compare_frames == 0)
			app.Select(frame < compare_total ? frame / compare_frames : start_method);
		// no keys or mouse while testing or benchmarking: a space typed into
		// another window that the app's window had taken focus from paused a
		// --gpu-bench run, an R reset it, and the numbers came out wrong
		if (!max_frames) app.HandleInput(pixel_scale);
		const auto sim_start = std::chrono::steady_clock::now();
		app.Simulate(frame_seconds);
		if (!benched) app.CountCrossings();		// --gpu-bench counts its own, every frame
		if (benched) {
			const double gpu = app.method().GpuStepMs();
			bench_ms += gpu >= 0 ? gpu : std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - sim_start).count();
			contact_bench.Frame(benched->Current());
		}
		app.DrawPanel();
		app.DrawTiming(float(win_w), float(win_h));
		app.method().DrawWindows();
		app.render_frames++;

		glViewport(0, 0, fb_w, fb_h);
		glClearColor(0.18f, 0.2f, 0.24f, 1.0f);
		glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
		glEnable(GL_DEPTH_TEST);
		renderer.SetCamera(app.camera.Projection() * app.camera.View());
		app.method().Render(renderer, app.camera);

		ImGui::Render();
		ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());

		const bool last_frame = max_frames && frame + 1 >= max_frames + compare_total;
		if (last_frame && !screenshot.empty() && !SavePPM(screenshot.c_str(), fb_w, fb_h))
			std::fprintf(stderr, "Could not write %s\n", screenshot.c_str());
		glfwSwapBuffers(window);
		if (last_frame)
			break;
	}
	if (benched) {
		contact_bench.Print(app.method().Name(), bench_ms / max_frames, benched->Current(), benched->SceneTime());
		std::printf("  broad phase: %s; displacement bounds (#95) %s; contact model: %s\n", ClothMethod::collision.gpu_broad_phase ? "linear BVH (#40)" : "box hash",
		            ClothMethod::collision.gpu_bounds ? "on" : "off", ClothMethod::collision.ogc ? "Offset Geometric Contact (#96)" : "proximity");
		const std::string stages = gpu_stages::Get().Line();
		if (!stages.empty())
			std::printf("  GPU time a frame by stage: %s\n", stages.c_str());
		// a GPU method's self-collision that never searched: off where it should be on (as #96's regression was)
		if (ClothMethod::collision.self && benched->SelfSearches() == 0)
			std::printf("  self-collision: NOT RUN (on in the settings, but no search in the whole run)\n");
		int most = 0, over = 0, capacity = 0;
		bool in_solver = false;
		if (benched->ContactCounts(most, over, capacity, in_solver) && (most || over))
			std::printf("  self-collision lists: at most %d pairs on a particle (they hold %d), at most %d particles over (%s)\n", most, capacity, over,
			            in_solver ? "the contacts in the solver: those keep their first pairs, the others DROPPED" : "searched again");
	}

	renderer.Shutdown();
	ImGui_ImplOpenGL3_Shutdown();
	ImGui_ImplGlfw_Shutdown();
	ImPlot::DestroyContext();
	ImGui::DestroyContext();
	glfwDestroyWindow(window);
	glfwTerminate();
	return 0;
}
