// Last modified: 17 December 2026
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
#include <GL/glew.h>
#include <GLFW/glfw3.h>

#include <imgui.h>
#include <imgui_impl_glfw.h>
#include <imgui_impl_opengl3.h>
#include <implot.h>

#include "camera.h"
#include "cloth_method.h"
#include "method.h"
#include "methods/methods.h"
#include "renderer.h"
#include "timing.h"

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
	m.push_back(MakePbdSelfCollision());
	m.push_back(MakeXpbd());
	m.push_back(MakeGpuPbd());
	m.push_back(MakeGpuMassSpring());
	m.push_back(MakeGpuImplicit());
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
	bool dragging_particle = false;	// the method took the mouse
	bool turning_camera = false;

	Method& method() { return *methods[current]; }

	void Reset() {
		method().Init();
		stepper.Reset();
		steps = 0;
		dragging_particle = false;
	}
	void Select(int i) {
		if (i == current)
			return;
		current = i;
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
			if (ImGui::IsKeyPressed(ImGuiKey_R, false)) Reset();
		}
	}

	// runs the fixed steps for a frame of frame_seconds and times them
	void Simulate(double frame_seconds) {
		if (!paused)
			stepper.AddTime(frame_seconds);
		const auto start = std::chrono::steady_clock::now();
		int n = 0;
		while (stepper.TakeStep()) {
			method().Step(stepper.step);
			n++;
		}
		if (step_once) {
			method().Step(stepper.step);
			n++;
			step_once = false;
		}
		if (n > 0) {
			const std::chrono::duration<double, std::milli> ms = std::chrono::steady_clock::now() - start;
			const double gpu = method().GpuStepMs();
			if (gpu < 0)
				timing[current].Add(float(ms.count()), n);
			else if (gpu > 0)		// the GPU's own time (see Method::GpuStepMs)
				timing[current].Add(float(gpu * n), n);
			steps += n;
		}
	}

	void DrawPanel() {
		ImGui::SetNextWindowPos(ImVec2(10, 10), ImGuiCond_FirstUseEver);
		ImGui::SetNextWindowSize(ImVec2(400, 700), ImGuiCond_FirstUseEver);
		ImGui::Begin("OpenCloth");

		std::vector<const char*> names;
		for (const auto& m : methods)
			names.push_back(m->Name());
		int selected = current;
		if (ImGui::Combo("method", &selected, names.data(), (int)names.size()))
			Select(selected);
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
			Reset();
		ImGui::Text("%d particles, %.2f s simulated", method().NumParticles(), steps * stepper.step);
		ImGui::Separator();

		method().DrawUI();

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
		ImGui::SetNextWindowPos(ImVec2(window_width - 590, window_height - 430), ImGuiCond_FirstUseEver);
		ImGui::SetNextWindowSize(ImVec2(580, 420), ImGuiCond_FirstUseEver);
		ImGui::Begin("Timing");
		const Timing& t = timing[current];
		ImGui::Text("%s: %.2f ms per 1/60 s step (mean%s)", method().Name(), t.MeanPerStep(),
		            method().GpuStepMs() >= 0 ? ", GPU time" : "");
		ImGui::Text("last frame: %.2f ms", t.Last());

		// the simulation time of the current method, frame by frame
		if (ImPlot::BeginPlot("Simulation time per frame", ImVec2(-1, 170), ImPlotFlags_NoLegend)) {
			ImPlot::SetupAxes("frame", "ms", ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);
			ImPlotSpec spec;
			spec.Offset = (t.frames == Timing::kHistory) ? t.head : 0;
			spec.LineColor = ImGui::ColorConvertU32ToFloat4(MethodColor(current));
			spec.Flags = ImPlotLineFlags_Shaded;
			spec.FillAlpha = 0.25f;
			ImPlot::PlotLine(method().Name(), t.frame_ms.data(), t.frames, 1.0, 0.0, spec);
			ImPlot::EndPlot();
		}

		// every method side by side (0 for those that have not run yet)
		// the names as labels, short: without "(...)", wrapped
		std::vector<double> means, positions;
		std::vector<std::string> names;
		std::vector<const char*> labels;
		for (std::size_t i = 0; i < methods.size(); i++) {
			positions.push_back(double(i));
			std::string name = methods[i]->Name();
			const std::size_t bracket = name.find(" (");
			if (bracket != std::string::npos) name.resize(bracket);
			// words joined on a line up to 8 characters ("GPU Mass\nSpring\nVerlet")
			std::size_t line = 0;
			for (std::size_t c = 0; c < name.size(); c++) {
				if (name[c] != ' ')
					continue;
				const std::size_t next = name.find(' ', c + 1);
				if ((next == std::string::npos ? name.size() : next) - line > 8) {
					name[c] = '\n';
					line = c + 1;
				}
			}
			// a line still too long breaks after a hyphen ("self-\ncollision")
			for (std::size_t start = 0; start < name.size();) {
				std::size_t end = name.find('\n', start);
				if (end == std::string::npos) end = name.size();
				const std::size_t hyphen = name.find('-', start);
				if (end - start > 8 && hyphen != std::string::npos && hyphen + 1 < end) {
					name.insert(hyphen + 1, "\n");
					end = hyphen + 1;
				}
				start = end + 1;
			}
			names.push_back(name);
			means.push_back(timing[i].MeanPerStep());
		}
		for (const std::string& n : names)
			labels.push_back(n.c_str());
		if (ImPlot::BeginPlot("Mean time per step", ImVec2(-1, 165), ImPlotFlags_NoLegend | ImPlotFlags_NoMenus)) {
			// room above the highest bar; each method in its colour
			double top = 0;
			for (double m : means) top = std::max(top, m);
			std::vector<ImU32> colors;
			for (std::size_t i = 0; i < methods.size(); i++) colors.push_back(MethodColor(i));
			ImPlot::SetupAxes(nullptr, "ms", ImPlotAxisFlags_NoGridLines, 0);
			ImPlot::SetupAxisLimits(ImAxis_X1, -0.5, double(methods.size()) - 0.5, ImPlotCond_Always);
			ImPlot::SetupAxisLimits(ImAxis_Y1, 0, top > 0 ? top * 1.15 : 1.0, ImPlotCond_Always);
			ImPlot::SetupAxisTicks(ImAxis_X1, positions.data(), (int)positions.size(), labels.data());
			ImPlotSpec bars;
			bars.FillColors = colors.data();
			bars.LineColors = colors.data();
			ImPlot::PlotBars("mean", positions.data(), means.data(), (int)means.size(), 0.6, bars);
			ImPlot::EndPlot();
		}
		if (ImGui::Button("Clear timings"))
			for (Timing& tm : timing)
				tm.Clear();
		ImGui::SameLine();
		ImGui::TextDisabled("(switch methods to compare them)");
		ImGui::End();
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
	int start_method = 0, max_frames = 0;
	std::string screenshot;
	for (int i = 1; i < argc; i++) {
		if (!std::strcmp(argv[i], "--method") && i + 1 < argc) start_method = std::atoi(argv[++i]);
		else if (!std::strcmp(argv[i], "--frames") && i + 1 < argc) max_frames = std::atoi(argv[++i]);
		else if (!std::strcmp(argv[i], "--screenshot") && i + 1 < argc) screenshot = argv[++i];
		else if (!std::strcmp(argv[i], "--shape") && i + 1 < argc) ClothMethod::scene.shape = std::atoi(argv[++i]);
		else if (!std::strcmp(argv[i], "--body") && i + 1 < argc) ClothMethod::scene.body = std::atoi(argv[++i]);
		else if (!std::strcmp(argv[i], "--wind") && i + 1 < argc) { ClothMethod::wind.on = true; ClothMethod::wind.speed = float(std::atof(argv[++i])); }
		else {
			std::fprintf(stderr, "usage: %s [--method N] [--frames N] [--screenshot file.ppm] [--shape N] [--body N] [--wind m/s]\n", argv[0]);
			return 1;
		}
	}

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

	Renderer renderer;
	if (!renderer.Init())
		return 1;

	App app;
	if (start_method >= 0 && start_method < (int)app.methods.size())
		app.current = start_method;
	app.method().Init();

	double last = glfwGetTime();
	for (int frame = 0; !glfwWindowShouldClose(window); frame++) {
		glfwPollEvents();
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

		app.HandleInput(pixel_scale);
		app.Simulate(frame_seconds);
		app.DrawPanel();
		app.DrawTiming(float(win_w), float(win_h));
		app.method().DrawWindows();

		glViewport(0, 0, fb_w, fb_h);
		glClearColor(0.18f, 0.2f, 0.24f, 1.0f);
		glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
		glEnable(GL_DEPTH_TEST);
		renderer.SetCamera(app.camera.Projection() * app.camera.View());
		app.method().Render(renderer, app.camera);

		ImGui::Render();
		ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());

		const bool last_frame = max_frames && frame + 1 >= max_frames;
		if (last_frame && !screenshot.empty() && !SavePPM(screenshot.c_str(), fb_w, fb_h))
			std::fprintf(stderr, "Could not write %s\n", screenshot.c_str());
		glfwSwapBuffers(window);
		if (last_frame)
			break;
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
