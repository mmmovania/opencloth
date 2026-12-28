// Last modified: 28 December 2026
// shaders/collision/self_ahead.frag: where the force-based methods'
// self-collision gathers its pairs (#76), as the apps' ClothMethod does it
// for opencloth::CollisionPass::GatherAhead (BeforeStep, SubstepStart): the
// positions now (output 0, where the pairs start) and where the velocities
// and gravity take them over 'span' seconds, x + span v - (0, 9.81 span^2 / 2,
// 0) (output 1). The velocity: v_tex, or Verlet's (x - prev) / h. The path
// at most max_speed span long: the hash's cell allows no more (the sweeps
// keep the particles to max_speed, self_velocity.frag).
uniform sampler2D x_tex, v_tex, prev_tex;
uniform float span, h, max_speed;
uniform int verlet;
layout(location = 0) out vec4 start_out;
layout(location = 1) out vec4 ahead_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	vec3 v = verlet != 0 ? (x - texelFetch(prev_tex, c, 0).xyz) / h : texelFetch(v_tex, c, 0).xyz;
	start_out = vec4(x, 1.0);
	vec3 path = span * v - vec3(0.0, 0.5 * 9.81 * span * span, 0.0);
	float l = length(path), most = max_speed * span;
	ahead_out = vec4(x + (l > most ? most / l : 1.0) * path, 1.0);
}
