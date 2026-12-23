// Last modified: 23 December 2026
// shaders/blocks/scatter.frag: scatter-add (#74), the fragment shader: the contribution, added by blending
in vec4 value;
layout(location = 0) out vec4 frag;
void main() { frag = value; }
