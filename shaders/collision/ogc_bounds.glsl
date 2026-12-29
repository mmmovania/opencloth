// Last modified: 29 December 2026
// shaders/collision/ogc_bounds.glsl: a position kept within the particle's
// OGC displacement bound from the substep's start (#95, #96), for the solvers
// that take OGC's contacts inside their iterations (XPBD's constraints,
// collision/ogc_constraint.glsl; PD's projective terms, collision/
// ogc_projection.glsl): bound_tex's r (collision/self_bound.frag), at most
// max_move, as collision/self_limit.frag. The includer declares start_tex.
uniform sampler2D bound_tex;
uniform float max_move;
uniform int bounded;
// x kept within texel c's bound from the substep's start
vec3 ogc_bounded(ivec2 c, vec3 x) {
	vec3 from = texelFetch(start_tex, c, 0).xyz, d = x - from;
	float l = length(d), most = bounded != 0 ? min(max_move, texelFetch(bound_tex, c, 0).r) : max_move;
	return l > most ? from + (most / l) * d : x;
}
