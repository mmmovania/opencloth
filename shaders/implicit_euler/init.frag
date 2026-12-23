// Last modified: 23 December 2026
// shaders/implicit_euler/init.frag: the web app's GPU Implicit Euler starts: the positions
// copied, the velocities 0
uniform sampler2D src;
layout(location = 0) out vec4 x_out;
layout(location = 1) out vec4 v_out;
void main() { x_out = texelFetch(src, ivec2(gl_FragCoord.xy), 0); v_out = vec4(0.0); }
