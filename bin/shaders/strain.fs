// Last modified: 15 December 2026
// strain.fs - Provot strain limiting on the GPU (one Jacobi pass).
// Runs after each Verlet pass. Every particle looks at its structural and
// shear neighbours; for each spring that is longer than its rest length it
// moves towards that neighbour by half the excess (the whole excess if the
// neighbour is pinned). The corrections are averaged over the stretched
// springs and scaled by relax: summed, up to eight corrections pull a
// particle too far, and the next pass pulls it back, so the cloth shook.
// x_last moves with x, so the correction changes the position but not the
// velocity (x - x_last)/dt. Moving only x turned every correction into a kick
// of correction/dt, which made the cloth vibrate wherever it stayed stretched,
// as when a point or a pinned corner is dragged.
uniform sampler2D X;			//positions after the Verlet pass
uniform sampler2D X_last;		//previous positions, passed through unchanged
uniform float texsize_x;		//size of position texture
uniform float texsize_y;
uniform vec2  inv_cloth_size;	//rest spacing between neighbouring particles
uniform vec2  step;				//delta texture size
uniform float relax;			//relaxation of the averaged correction (1: the full average)

vec2 getNeighbor(int n) {
	//structural springs
	if (n == 0) return vec2( 1,  0);
	if (n == 1) return vec2( 0, -1);
	if (n == 2) return vec2(-1,  0);
	if (n == 3) return vec2( 0,  1);
	//shear springs
	if (n == 4) return vec2( 1, -1);
	if (n == 5) return vec2(-1, -1);
	if (n == 6) return vec2(-1,  1);
	return vec2( 1,  1);
}

bool isPinned(float x, float y) {
	return y == 0.0 && (x == 0.0 || x == texsize_x - 1.0);
}

void main() {
	vec3 x_i    = texture2D(X, gl_TexCoord[0].st).xyz;
	vec3 x_last = texture2D(X_last, gl_TexCoord[0].st).xyz;
	float ix = floor(gl_TexCoord[0].s * texsize_x);
	float iy = floor(gl_TexCoord[0].t * texsize_y);

	if (!isPinned(ix, iy)) {
		vec3 correction = vec3(0.0);
		float stretched = 0.0;	//number of stretched springs
		for (int k = 0; k < 8; k++) {
			vec2 coord = getNeighbor(k);
			float nx = ix + coord.x;
			float ny = iy + coord.y;
			if (ny < 0.0 || ny > texsize_y - 1.0 || nx < 0.0 || nx > texsize_x - 1.0)
				continue;

			vec3 p2 = texture2D(X, vec2(nx, ny) * step).xyz;
			vec3 d = p2 - x_i;
			float len = length(d);
			float rest_length = length(coord * inv_cloth_size);
			if (len > rest_length) {
				float share = isPinned(nx, ny) ? 1.0 : 0.5;
				correction += share * (len - rest_length) * d / len;
				stretched += 1.0;
			}
		}
		if (stretched > 0.0) {
			vec3 moved = x_i;
			x_i += relax * correction / stretched;
			if (x_i.y < 0.0)
				x_i.y = 0.0;
			x_last += x_i - moved;	//keep the velocity
		}
	}

	gl_FragData[0] = vec4(x_i, 1.0);
	gl_FragData[1] = vec4(x_last, 0.0);
}