// Last modified: 24 December 2026
// shaders/collision/self_gather.frag: the self-collision's search, once a
// substep (#76): every contact the particle is in (self_contacts.glsl,
// through the box hash), kept as codes for the passes after it, as
// opencloth::SelfCollision::Gather keeps its pairs: four outputs, the
// number of contacts first, then the first 15 codes in the order found
// (a particle with more searches again in those passes).
#include "collision/self_contacts.glsl"
layout(location = 0) out vec4 out0;
layout(location = 1) out vec4 out1;
layout(location = 2) out vec4 out2;
layout(location = 3) out vec4 out3;
float codes[16] = float[16](0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
int found = 0;
void use(ivec4 i, vec4 w, vec3 n, float distance, float share) {
	if (found < 15) codes[found + 1] = float(contact_code);
	found++;
}
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	contacts(c.y * textureSize(gather_tex, 0).x + c.x);
	codes[0] = float(found);
	out0 = vec4(codes[0], codes[1], codes[2], codes[3]);
	out1 = vec4(codes[4], codes[5], codes[6], codes[7]);
	out2 = vec4(codes[8], codes[9], codes[10], codes[11]);
	out3 = vec4(codes[12], codes[13], codes[14], codes[15]);
}
