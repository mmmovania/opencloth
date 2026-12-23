// Last modified: 23 December 2026
// shaders/common/copy.frag: a texture copied (the web app's GPU methods start their
// textures from a data texture this way)
uniform sampler2D src;
layout(location = 0) out vec4 frag;
void main() { frag = texelFetch(src, ivec2(gl_FragCoord.xy), 0); }
