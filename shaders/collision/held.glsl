// Last modified: 23 December 2026
// shaders/collision/held.glsl: the held particles of a contact scene (the
// twisted ribbon's ends, #76), moved on the GPU as
// opencloth::ContactScene::HeldPosition moves them: about the axis through
// held_axis_point along held_axis, the particles on its negative side one way
// and the others the other way, at held_twist rad/s, coming closer along it
// at held_squeeze m/s. held_tex: where each held particle started (w 1;
// w 0: not held); held_time: the scene's time.
uniform sampler2D held_tex;
uniform vec3 held_axis_point, held_axis;
uniform float held_twist, held_squeeze, held_time;
vec3 turn(vec3 v, vec3 a, float angle) {
	float c = cos(angle), s = sin(angle);
	return c * v + s * cross(a, v) + (1.0 - c) * dot(a, v) * a;
}
// if particle c is held: true, and x where it is at held_time; otherwise
// false, and x as it was
bool held_at(ivec2 c, inout vec3 x) {
	vec4 start = texelFetch(held_tex, c, 0);
	if (start.w < 0.5)
		return false;
	vec3 r = start.xyz - held_axis_point;
	float d = dot(r, held_axis), side = d < 0.0 ? -1.0 : 1.0;
	x = held_axis_point + (d - side * held_squeeze * held_time) * held_axis + turn(r - d * held_axis, held_axis, side * held_twist * held_time);
	return true;
}
