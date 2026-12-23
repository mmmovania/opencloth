// Last modified: 23 December 2026
// web/app/gpu_obstacles.js: what the GPU methods collide with (#75), the
// JavaScript side of shaders/collision/obstacles.glsl (which every pass that
// pushes the cloth out includes), as demos/common/gpu_obstacles.h in C++: the
// ground, the ellipsoid of the 0.1 scene, the spinning sphere of the contact
// scenes (its surface's velocity for the friction) and a distance field in a
// 3D texture (the funnel: the unsigned distance to its open surface, both
// sides solid), and the held particles' motion (collision/held.glsl). A pass
// that includes them adds obstacleUniforms() to its own;
// setObstacles(U, o) fills them; funnelField(scene) builds the funnel's field.
import * as THREE from 'three';
import { SdfCollider, closestPointOnTriangle } from './collision.js';


// a 1 x 1 x 1 field for passes without one (a 3D sampler needs a texture)
let noField = null;
function emptyField() {
	if (!noField) noField = fieldTexture({ nx: 1, ny: 1, nz: 1, values: [1e30] });
	return noField;
}
function fieldTexture(sdf) {
	const t = new THREE.Data3DTexture(Float32Array.from(sdf.values), sdf.nx, sdf.ny, sdf.nz);
	t.format = THREE.RedFormat;
	t.type = THREE.FloatType;
	t.minFilter = t.magFilter = THREE.NearestFilter;
	t.unpackAlignment = 1;
	t.needsUpdate = true;
	return t;
}

export function obstacleUniforms() {
	const u = (value) => ({ value });
	return {
		ground_on: u(1), ellipsoid_on: u(0), sphere_on: u(0), field_on: u(0), coulomb: u(0),
		ground_y: u(0), offset: u(0), friction: u(0), ground_friction: u(0),
		ellipsoid: u(new THREE.Matrix4()), ellipsoid_inverse: u(new THREE.Matrix4()), radius: u(1),
		sphere_centre: u(new THREE.Vector3()), sphere_radius: u(0), sphere_spin: u(0),
		field_tex: u(null), field_origin: u(new THREE.Vector3()), field_cell: u(1), field_dims: u([1, 1, 1]),
		held_axis_point: u(new THREE.Vector3()), held_axis: u(new THREE.Vector3(1, 0, 0)), held_twist: u(0), held_squeeze: u(0), held_time: u(0),
	};
}

// o: { ground, groundY, offset, ellipsoid: { transform, inverse } or null,
// radius, sphere: { centre, radius, spin } or null, field: { texture, sdf } or
// null, coulomb, friction, groundFriction (-1: friction), held: { axisPoint,
// axis, twist, squeeze } or null (collision/held.glsl), time: the scene's
// time at the step's start }
export function setObstacles(U, o) {
	U.ground_on.value = o.ground ? 1 : 0;
	U.ground_y.value = o.groundY || 0;
	U.offset.value = o.offset || 0;
	U.ellipsoid_on.value = o.ellipsoid ? 1 : 0;
	if (o.ellipsoid) {
		U.ellipsoid.value.fromArray(o.ellipsoid.transform);
		U.ellipsoid_inverse.value.fromArray(o.ellipsoid.inverse);
		U.radius.value = o.radius;
	}
	U.sphere_on.value = o.sphere ? 1 : 0;
	if (o.sphere) {
		U.sphere_centre.value.fromArray(o.sphere.centre);
		U.sphere_radius.value = o.sphere.radius;
		U.sphere_spin.value = o.sphere.spin;
	}
	U.field_on.value = o.field ? 1 : 0;
	if (o.field) {
		const s = o.field.sdf;
		U.field_tex.value = o.field.texture;
		U.field_origin.value.fromArray(s.origin);
		U.field_cell.value = s.cell;
		U.field_dims.value = [s.nx, s.ny, s.nz];
	} else U.field_tex.value = emptyField();
	if (o.held) {
		U.held_axis_point.value.fromArray(o.held.axisPoint);
		U.held_axis.value.fromArray(o.held.axis);
		U.held_twist.value = o.held.twist;
		U.held_squeeze.value = o.held.squeeze;
	}
	U.held_time.value = o.time || 0;
	U.coulomb.value = o.coulomb ? 1 : 0;
	U.friction.value = o.friction || 0;
	U.ground_friction.value = o.groundFriction >= 0 ? o.groundFriction : o.friction || 0;
}

// the funnel of a contact scene as a distance field (the unsigned distance to
// its open surface, 2 cm cells as the C++ app's), built once
let funnel = null;
export function funnelField(scene) {
	if (funnel) return funnel;
	const mesh = scene.funnel, collider = scene.funnelCollider;
	const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
	for (const v of mesh.vertices) for (let k = 0; k < 3; k++) { lo[k] = Math.min(lo[k], v[k] - 0.1); hi[k] = Math.max(hi[k], v[k] + 0.1); }
	const sdf = new SdfCollider();
	sdf.build((p) => collider.tree.nearest(p, (t) => {
		const [a, b, c] = collider.corners(t), q = closestPointOnTriangle(p, a, b, c);
		return Math.hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]);
	}).distance, { lo, hi }, 0.02);
	funnel = { sdf, texture: fieldTexture(sdf) };
	return funnel;
}
