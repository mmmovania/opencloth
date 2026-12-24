// Last modified: 24 December 2026
// shaders/collision/self_gather.frag: the self-collision's search, once a
// substep (#76): every contact the particle is in (self_contacts.glsl,
// through the box hash), kept as codes for the passes after it, as
// opencloth::SelfCollision::Gather keeps its pairs: LIST_LAYERS outputs
// (the layers of a texture array), the number of contacts first, then the
// first 4 LIST_LAYERS - 1 codes in the order found (a particle with more
// searches again in those passes). 8 outputs (31 codes); 4 (15) in the
// web app (LIST_TEXTURES: four textures).
#include "collision/self_contacts.glsl"
layout(location = 0) out vec4 out0;
layout(location = 1) out vec4 out1;
layout(location = 2) out vec4 out2;
layout(location = 3) out vec4 out3;
#if LIST_LAYERS > 4
layout(location = 4) out vec4 out4;
layout(location = 5) out vec4 out5;
layout(location = 6) out vec4 out6;
layout(location = 7) out vec4 out7;
#endif
float codes[32];
int found = 0;
void use(ivec4 i, vec4 w, vec3 n, float distance, float share) {
	if (found < kListCodes) codes[found + 1] = float(contact_code);
	found++;
}
void main() {
	for (int k = 0; k < 32; k++) codes[k] = 0.0;
	ivec2 c = ivec2(gl_FragCoord.xy);
	contacts(c.y * textureSize(gather_tex, 0).x + c.x);
	codes[0] = float(found);
	out0 = vec4(codes[0], codes[1], codes[2], codes[3]);
	out1 = vec4(codes[4], codes[5], codes[6], codes[7]);
	out2 = vec4(codes[8], codes[9], codes[10], codes[11]);
	out3 = vec4(codes[12], codes[13], codes[14], codes[15]);
#if LIST_LAYERS > 4
	out4 = vec4(codes[16], codes[17], codes[18], codes[19]);
	out5 = vec4(codes[20], codes[21], codes[22], codes[23]);
	out6 = vec4(codes[24], codes[25], codes[26], codes[27]);
	out7 = vec4(codes[28], codes[29], codes[30], codes[31]);
#endif
}
