// Last modified: 1 January 2027
// shaders/collision/zone_sum.frag: collision/zone_sum.vert's contributions
// into the zone's texel of each output (added by blending)
flat in vec4 v0, v1, v2;
layout(location = 0) out vec4 out0;
layout(location = 1) out vec4 out1;
layout(location = 2) out vec4 out2;
void main() { out0 = v0; out1 = v1; out2 = v2; }
