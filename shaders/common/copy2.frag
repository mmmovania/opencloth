// Last modified: 23 December 2026
// shaders/common/copy2.frag: a texture copied into two (the web app's GPU Mass Spring
// Verlet: the positions and the previous positions start the same)
uniform sampler2D src;
layout(location = 0) out vec4 frag;
layout(location = 1) out vec4 frag_prev;
void main() { frag = frag_prev = texelFetch(src, ivec2(gl_FragCoord.xy), 0); }
