// Last modified: 2 January 2027
// shaders/collision/untangle.frag: one pass of the GPU's untangling (#94):
// each particle finds the edge-triangle crossings it is in (self_contacts.glsl
// with UNTANGLE: its edges against the triangles, its triangles against the
// edges, through the broad phase of where the particles are now; the test
// CountIntersections uses) and each asks for a relative move of 'step' along
// intersection contour minimization's direction (collision/icm.glsl): the
// edge's particles along G, the triangle's against it, shared between the two
// sides by their inverse masses. The particle takes the mean of what its
// crossings ask (Jacobi); a pinned one stays. Output: the position, and in w
// the number of crossings the particle is in (the caller reads them back to
// know whether the cloth is tangled). With COUNT the positions are kept (the
// check alone). With VELOCITY (the force-based methods) the second output is
// the velocity with the move added (v + dx / h; 'verlet': kept).
uniform sampler2D pin_tex;
uniform float step;
#ifdef VELOCITY
uniform sampler2D v_tex;
uniform float h;
uniform int verlet;
#endif
#include "collision/self_contacts.glsl"
#include "collision/icm.glsl"
layout(location = 0) out vec4 frag;
#ifdef VELOCITY
layout(location = 1) out vec4 frag_v;
#endif

float inv_mass(int k) {
	int w = textureSize(pin_tex, 0).x;
	vec2 pm = texelFetch(pin_tex, ivec2(k % w, k / w), 0).rg;
	return pm.r > 0.5 || pm.g <= 0.0 ? 0.0 : 1.0 / pm.g;
}
// the third corners of edge e's one or two faces (the triangles holding both
// its particles, in the quads round its first)
int edge_faces(ivec2 e, out int o0, out int o1) {
	int faces = 0;
	o0 = o1 = e.x;
	ivec2 g = ivec2(e.x % grid.x, e.x / grid.x);
	for (int dj = -1; dj <= 0; dj++)
		for (int di = -1; di <= 0; di++) {
			ivec2 c = g + ivec2(di, dj);
			if (c.x < 0 || c.y < 0 || c.y / grid.y != g.y / grid.y) continue;
			ivec3 t[2];
			if (!quad(c.y * grid.x + c.x, t[0], t[1])) continue;
			for (int k = 0; k < 2; k++) {
				if (!in3(t[k], e.x) || !in3(t[k], e.y)) continue;
				int o = t[k].x != e.x && t[k].x != e.y ? t[k].x : t[k].y != e.x && t[k].y != e.y ? t[k].y : t[k].z;
				if (faces == 0) o0 = o; else o1 = o;
				faces++;
			}
		}
	return min(faces, 2);
}

void use(ivec4 i, vec4 w, vec3 n, float distance, float share) {}		// (the proximity contacts: not used here)
vec3 sum = vec3(0.0);
float count = 0.0;
void crossing(ivec2 e, ivec3 tri, int p) {
	vec3 x0 = particle(gather_tex, e.x), x1 = particle(gather_tex, e.y);
	vec3 a = particle(gather_tex, tri.x), b = particle(gather_tex, tri.y), c = particle(gather_tex, tri.z);
	float t;
	if (!segment_triangle(x0, x1, a, b, c, t)) return;
	count += 1.0;
	int o0, o1, faces = edge_faces(e, o0, o1);
	vec3 g = icm_direction(x0, x1, faces, particle(gather_tex, o0), particle(gather_tex, o1), a, b, c, t);
	float len = length(g);
	if (len < 1e-12) return;
	float me = mix(inv_mass(e.x), inv_mass(e.y), t), mt = (inv_mass(tri.x) + inv_mass(tri.y) + inv_mass(tri.z)) / 3.0;
	if (me + mt <= 0.0) return;
	bool on_edge = p == e.x || p == e.y;
	sum += (on_edge ? me : -mt) / (me + mt) * step * g / len;
}

void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	vec4 here = texelFetch(gather_tex, c, 0);
	int p = c.y * textureSize(gather_tex, 0).x + c.x;
	contacts(p);
	vec3 x = here.xyz;
#ifndef COUNT
	if (count > 0.0 && inv_mass(p) > 0.0) x += sum / count;
#endif
	frag = vec4(x, count);
#ifdef VELOCITY
	vec4 v = texelFetch(v_tex, c, 0);
	frag_v = verlet != 0 ? v : vec4(v.xyz + (x - here.xyz) / h, v.w);
#endif
}
