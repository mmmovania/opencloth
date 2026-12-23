// Last modified: 23 December 2026
// shaders/collision/field3d.glsl: a distance field in a 3D texture (#74), interpolated by hand (WebGL2 does not
// filter float textures): field(p) and field_gradient(p)
// a grid of samples in a 3D texture, read by field(p) and gradient(p); 'dims'
// the samples along x, y, z, 'origin' the corner of sample (0, 0, 0)
uniform sampler3D field_tex;
uniform vec3 field_origin;
uniform float field_cell;
uniform ivec3 field_dims;
float field_at(ivec3 i) { return texelFetch(field_tex, i, 0).r; }
// trilinear between the samples; outside the grid, the distance to the grid
// plus its nearest sample (as opencloth::SdfCollider::Distance)
float field(vec3 p) {
	vec3 g = (p - field_origin) / field_cell;
	vec3 hi = vec3(field_dims - 1);
	vec3 c = clamp(g, vec3(0.0), hi);
	float away = field_cell * length(g - c);
	ivec3 i = min(ivec3(c), field_dims - 2);
	vec3 f = c - vec3(i);
	float c00 = mix(field_at(i), field_at(i + ivec3(1, 0, 0)), f.x);
	float c10 = mix(field_at(i + ivec3(0, 1, 0)), field_at(i + ivec3(1, 1, 0)), f.x);
	float c01 = mix(field_at(i + ivec3(0, 0, 1)), field_at(i + ivec3(1, 0, 1)), f.x);
	float c11 = mix(field_at(i + ivec3(0, 1, 1)), field_at(i + ivec3(1, 1, 1)), f.x);
	return mix(mix(c00, c10, f.y), mix(c01, c11, f.y), f.z) + away;
}
// unit, by central differences half a cell apart
vec3 field_gradient(vec3 p) {
	float h = 0.5 * field_cell;
	vec3 g = vec3(field(p + vec3(h, 0, 0)) - field(p - vec3(h, 0, 0)),
	              field(p + vec3(0, h, 0)) - field(p - vec3(0, h, 0)),
	              field(p + vec3(0, 0, h)) - field(p - vec3(0, 0, h)));
	float l = length(g);
	return l > 1e-12 ? g / l : vec3(0.0, 1.0, 0.0);
}
