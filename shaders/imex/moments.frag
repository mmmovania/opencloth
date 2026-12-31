// Last modified: 31 December 2026
// shaders/imex/moments.frag: GPU IMEX, 4. each free particle's part of the
// corrector's sums about the centre of mass x_g = (sum m x) / (sum m)
// (mass_tex, the reduced forces.frag output 1): r = x - x_g and the impulse
// the filter changed, g = h (m y - f),
//   output 0: r x g                       (the angular momentum added, dL)
//   output 1: m (r.r - rx^2, r.r - ry^2, r.r - rz^2)    (the inertia tensor's diagonal)
//   output 2: -m (rx ry, rx rz, ry rz)                  (and the rest of it)
// 0 for a pinned particle; the reductions (linear_algebra/, mode 2) sum them.
// pivot_mode above 0 (opencloth::HeldPivot, the held particles): about
// 'pivot' instead of x_g
uniform sampler2D x_tex, y_tex, b_tex, pin_tex, mass_tex;
uniform float h;
uniform int pivot_mode;
uniform vec3 pivot;
layout(location = 0) out vec4 l_out;
layout(location = 1) out vec4 diag_out;
layout(location = 2) out vec4 off_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec2 pin = texelFetch(pin_tex, c, 0).rg;
	if (pin.r > 0.5) { l_out = diag_out = off_out = vec4(0.0); return; }
	vec4 mass = texelFetch(mass_tex, ivec2(0), 0);
	vec3 r = texelFetch(x_tex, c, 0).xyz - (pivot_mode > 0 ? pivot : mass.xyz / mass.w);
	float m = pin.g, rr = dot(r, r);
	vec3 g = h * (m * texelFetch(y_tex, c, 0).xyz - texelFetch(b_tex, c, 0).xyz);
	l_out = vec4(cross(r, g), 0.0);
	diag_out = vec4(m * vec3(rr - r.x * r.x, rr - r.y * r.y, rr - r.z * r.z), 0.0);
	off_out = vec4(m * vec3(-r.x * r.y, -r.x * r.z, -r.y * r.z), 0.0);
}
