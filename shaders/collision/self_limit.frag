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
// Compiled with VELOCITY (#96: the implicit methods with OGC's contacts in
// their solve, after their substep): also the velocities (v_tex, output 1),
// a particle cut back moving at the velocity of the move it is left,
// (x - from) / h. With 'verlet' (GPU Mass Spring Verlet, its velocity in
// x - prev: v_tex its previous positions) output 1 is the previous
// positions instead, from for one cut back: the same velocity.
uniform sampler2D x_tex, prev_tex, pin_tex, bound_tex;	// pin_tex: r 1 pinned
uniform float max_move;
uniform int bounded;
layout(location = 0) out vec4 x_out;
#ifdef VELOCITY
uniform sampler2D v_tex;
uniform float h;
uniform int verlet;
layout(location = 1) out vec4 v_out;
#endif
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 here = texelFetch(x_tex, c, 0);
	vec3 x = here.xyz;
#ifdef VELOCITY
	vec4 v = texelFetch(v_tex, c, 0);
#endif
	if (texelFetch(pin_tex, c, 0).r < 0.5) {
		vec3 from = texelFetch(prev_tex, c, 0).xyz, d = x - from;
		float l = length(d), most = bounded != 0 ? min(max_move, texelFetch(bound_tex, c, 0).r) : max_move;
		if (l > most) {
			x = from + (most / l) * d;
#ifdef VELOCITY
			v.xyz = verlet != 0 ? from : (x - from) / h;
#endif
		}
	}
	x_out = vec4(x, here.w);
#ifdef VELOCITY
	v_out = v;
#endif
}
