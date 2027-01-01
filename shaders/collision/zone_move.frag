// Last modified: 1 January 2027
// shaders/collision/zone_move.frag: each rigid impact zone moved rigidly
// (#93), as opencloth::SelfCollision::MoveZones: from its zone's sums
// (collision/zone_sum.vert, at the texel of the particle's label) the centre
// c at the start, the mean motion d, the angular momentum L of the motion
// about c and the inertia I (regularised by 1e-6 of its trace: a zone on a
// line has none about it); the rotation over the substep is I^-1 L (axis
// times angle), and the particle goes to c + d + R (x0 - c). A zone of one
// particle is no zone (left as it is); a zone holding a pinned particle stays
// at its start, but for the pinned particles, which go where they are put.
// With VELOCITY (the force-based methods) the second output is the velocity
// with the move added (v + dx / h; with 'verlet', the web app's Verlet whose
// second texture is the previous positions, kept).
uniform sampler2D x_tex, start_tex, pin_tex, label_tex;
uniform sampler2D sum0_tex, sum1_tex, sum2_tex, sum3_tex, sum4_tex;
#ifdef VELOCITY
uniform sampler2D v_tex;
uniform float h;
uniform int verlet;
#endif
layout(location = 0) out vec4 frag;
#ifdef VELOCITY
layout(location = 1) out vec4 frag_v;
#endif

void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int w = textureSize(x_tex, 0).x, l = int(texelFetch(label_tex, c, 0).r);
	ivec2 z = ivec2(l % w, l / w);
	vec4 here = texelFetch(x_tex, c, 0), s0 = texelFetch(sum0_tex, z, 0), s1 = texelFetch(sum1_tex, z, 0), s2 = texelFetch(sum2_tex, z, 0);
	vec3 x0 = texelFetch(start_tex, c, 0).xyz, x = here.xyz;
	vec2 pm = texelFetch(pin_tex, c, 0).rg;
	bool pinned = pm.r > 0.5 || pm.g <= 0.0;
	if (s2.w > 1.5 && !pinned) {
		float mass = s0.x;
		if (s1.w > 0.5 || mass <= 0.0) {
			x = x0;		// a zone holding a fixed particle stays where it started
		} else {
			vec4 s3 = texelFetch(sum3_tex, z, 0), s4 = texelFetch(sum4_tex, z, 0);
			vec3 root = texelFetch(start_tex, z, 0).xyz;
			vec3 centre = s0.yzw / mass, d = s1.xyz / mass;		// (relative to the root's start)
			vec3 l_about = s2.xyz - mass * cross(centre, d);
			// sum m r r^T about the centre, the inertia trace(S) 1 - S, regularised
			mat3 s = mat3(s3.x, s3.w, s4.x, s3.w, s3.y, s4.y, s4.x, s4.y, s3.z) - mass * outerProduct(centre, centre);
			float trace = s[0][0] + s[1][1] + s[2][2];
			mat3 inertia = mat3(trace) - s + mat3(1e-6 * trace + 1e-12);
			vec3 omega = inverse(inertia) * l_about;
			float angle = length(omega);
			vec3 k = angle > 1e-12 ? omega / angle : vec3(0.0);
			float co = cos(angle), si = sin(angle);
			vec3 r = x0 - root - centre;
			vec3 turned = r * co + cross(k, r) * si + k * (dot(k, r) * (1.0 - co));
			x = root + centre + d + turned;
		}
	}
	frag = vec4(x, here.w);
#ifdef VELOCITY
	vec4 v = texelFetch(v_tex, c, 0);
	frag_v = verlet != 0 ? v : vec4(v.xyz + (x - here.xyz) / h, v.w);
#endif
}
