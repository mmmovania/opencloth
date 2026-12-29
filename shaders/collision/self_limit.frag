// Last modified: 29 December 2026
// shaders/collision/self_limit.frag: the position-based GPU methods'
// displacement limit (#76), before their self-collision's search in each
// substep (gpu_self_collision.h's Substep): a particle that can move ends at
// most max_move (max_speed h) from where it started the substep (prev_tex),
// so the box of its path, from there to here, fits the box hash's cell and
// the search sees all of it. In place of CCD; above any speed of the scenes,
// so it changes nothing else. The force-based methods' limit is in their
// last sweep (self_velocity.frag).
// With 'bounded' each particle's own bound instead (bound_tex's r: OGC's
// conservative bound, self_bound.frag, found where prev_tex has it; #95), at
// most max_move still.
uniform sampler2D x_tex, prev_tex, pin_tex, bound_tex;	// pin_tex: r 1 pinned
uniform float max_move;
uniform int bounded;
out vec4 x_out;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 here = texelFetch(x_tex, c, 0);
	vec3 x = here.xyz;
	if (texelFetch(pin_tex, c, 0).r < 0.5) {
		vec3 from = texelFetch(prev_tex, c, 0).xyz, d = x - from;
		float l = length(d), most = bounded != 0 ? min(max_move, texelFetch(bound_tex, c, 0).r) : max_move;
		if (l > most) x = from + (most / l) * d;
	}
	x_out = vec4(x, here.w);
}
