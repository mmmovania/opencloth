// Last modified: 1 January 2027
// shaders/collision/zone_failsafe.frag: the last fail-safe (#93), as
// opencloth::SelfCollision::Resolve step 3: a free particle of a pair that
// still passes through another on its way (the lists of self_gather.frag
// compiled with CCD, ccd_proximity 0, tested again here) goes back to its
// start, which is free of intersections. That can make new crossings with
// moving neighbours, so the caller runs the search and this a few times.
// With VELOCITY the second output is the velocity with the move added (as
// collision/zone_move.frag's).
uniform sampler2D pin_tex;
#ifdef VELOCITY
uniform sampler2D v_tex;
uniform float h;
uniform int verlet;
#endif
#include "collision/self_contacts.glsl"
layout(location = 0) out vec4 frag;
#ifdef VELOCITY
layout(location = 1) out vec4 frag_v;
#endif

bool crossing = false;
void use(ivec4 i, vec4 w, vec3 n, float distance, float share) { crossing = true; }

void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int p = c.y * textureSize(gather_tex, 0).x + c.x;
	vec4 here = texelFetch(gather_tex, c, 0);
	vec2 pm = texelFetch(pin_tex, c, 0).rg;
	vec3 x = here.xyz;
	if (!(pm.r > 0.5 || pm.g <= 0.0)) {
		gathered_contacts(p);
		if (crossing) x = texelFetch(start_tex, c, 0).xyz;
	}
	frag = vec4(x, here.w);
#ifdef VELOCITY
	vec4 v = texelFetch(v_tex, c, 0);
	frag_v = verlet != 0 ? v : vec4(v.xyz + (x - here.xyz) / h, v.w);
#endif
}
