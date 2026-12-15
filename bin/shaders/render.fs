#version 130		//same version as render.vs, so the two link together
// Last modified: 15 December 2026
varying vec4 out_color;
void main(){   
   gl_FragColor = out_color;
}