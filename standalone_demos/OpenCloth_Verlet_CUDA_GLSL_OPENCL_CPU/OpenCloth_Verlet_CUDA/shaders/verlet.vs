// Last modified: 15 December 2026
void main() {
	gl_Position = gl_ModelViewProjectionMatrix * gl_Vertex;
	gl_TexCoord[0].st = gl_Vertex.xy; 
}