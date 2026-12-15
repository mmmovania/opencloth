#version 130		//same version as render.vs, so the two link together
varying vec4 out_color;
void main(){   
   gl_FragColor = out_color;
}