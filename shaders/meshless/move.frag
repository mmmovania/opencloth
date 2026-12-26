// Last modified: 26 December 2026
// shaders/meshless/move.frag: GPU Meshless FEM (#81), leapfrog's position
// x' = x + h v + h^2/2 a0 (a0 from meshless/forces.frag); pinned particles
// stay, as opencloth::ListMeshlessFem.
uniform sampler2D x_tex, v_tex, a_tex, pin_tex;
uniform float h;
out vec4 frag;
void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec3 x = texelFetch(x_tex, c, 0).xyz;
	if (texelFetch(pin_tex, c, 0).r < 0.5)
		x = x + h * texelFetch(v_tex, c, 0).xyz + texelFetch(a_tex, c, 0).xyz * (h * h * 0.5);
	frag = vec4(x, 0.0);
}
