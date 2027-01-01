// Last modified: 1 January 2027
// shaders/collision/zone_label.frag: the rigid impact zones' labels (#93),
// as opencloth::SelfCollision::Resolve step 2 joins the particles of each
// pair still passing through each other into one zone (union-find on the
// CPU): each particle's label is the least particle number of its zone. With
// 'init' every particle its own label; otherwise each takes the least label
// of itself and the particles of the crossing pairs it is in (the lists of
// self_gather.frag compiled with CCD, ccd_proximity 0: tested again here as
// the search did), then the label of that label (pointer jumping: the
// labels climb towards the root twice as fast). The caller runs it a fixed
// number of times a round; the labels carry over to the next round, so a
// zone only grows, as the CPU's.
uniform sampler2D label_tex;
uniform int init;
#include "collision/self_contacts.glsl"
layout(location = 0) out vec4 frag;

float label_of(int k) { int w = textureSize(label_tex, 0).x; return texelFetch(label_tex, ivec2(k % w, k / w), 0).r; }
float least = 0.0;
void use(ivec4 i, vec4 w, vec3 n, float distance, float share) {
	least = min(least, min(min(label_of(i.x), label_of(i.y)), min(label_of(i.z), label_of(i.w))));
}

void main() {
	ivec2 c = ivec2(gl_FragCoord.xy);
	int p = c.y * textureSize(label_tex, 0).x + c.x;
	if (init != 0) { frag = vec4(float(p), 0.0, 0.0, 0.0); return; }
	least = label_of(p);
	gathered_contacts(p);
	least = min(least, label_of(int(least)));
	frag = vec4(least, 0.0, 0.0, 0.0);
}
