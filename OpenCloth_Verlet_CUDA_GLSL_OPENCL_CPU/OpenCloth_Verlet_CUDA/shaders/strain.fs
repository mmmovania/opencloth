// strain.fs - Provot strain limiting on the GPU (one Jacobi pass).
// Runs after each Verlet pass. Every particle looks at its structural and
// shear neighbours; for each spring that is longer than its rest length it
// moves towards that neighbour by half the excess (the whole excess if the
// neighbour is pinned). The corrections are summed and scaled by relax.
// Only the position changes: with Verlet the velocity is (x - x_last)/dt,
// so moving x also corrects the velocity.
uniform sampler2D X;			//positions after the Verlet pass
uniform sampler2D X_last;		//previous positions, passed through unchanged
uniform float texsize_x;		//size of position texture
uniform float texsize_y;
uniform vec2  inv_cloth_size;	//rest spacing between neighbouring particles
uniform vec2  step;				//delta texture size
uniform float relax;			//under-relaxation of the summed correction (0.5)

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
			}
		}
		x_i += relax * correction;
		if (x_i.y < 0.0)
			x_i.y = 0.0;
	}

	gl_FragData[0] = vec4(x_i, 1.0);
	gl_FragData[1] = vec4(x_last, 0.0);
}