// Last modified: 15 December 2026
// app.js: scene, rendering and interaction for the OpenCloth WebGL demos
// (three.js r187). The physics lives in cloth.js and knows nothing about
// three.js objects. Each demo page calls run() with its options:
//   run()                                  plain cloth, wireframe
//   run({ texture: 'opencloth.png' })      textured, lit cloth
import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";
import Stats from "three/addons/libs/stats.module.js";
import GUI from "three/addons/libs/lil-gui.module.min.js";
import { Cloth } from "./cloth.js";

export function run({ texture = null } = {}) {
  const numX = 20,
    numY = 20;
  const size = 4; // 4 m x 4 m cloth
  const STEP = 1 / 60; // fixed simulation step (s)

  // ---------------------------------------------------------------- scene, camera, renderer
  const scene = new THREE.Scene();
  scene.background = new THREE.Color(0xf0f0f0);

  const camera = new THREE.PerspectiveCamera(
    60,
    window.innerWidth / window.innerHeight,
    0.1,
    100,
  );
  camera.position.set(0, 3, 10);

  const renderer = new THREE.WebGLRenderer({ antialias: true });
  renderer.setPixelRatio(window.devicePixelRatio);
  renderer.setSize(window.innerWidth, window.innerHeight);
  document.body.appendChild(renderer.domElement);

  const controls = new OrbitControls(camera, renderer.domElement);
  controls.target.set(0, 3, 2);
  controls.update();

  scene.add(new THREE.HemisphereLight(0xffffff, 0x444444, 1.5));
  const sun = new THREE.DirectionalLight(0xffffff, 2);
  sun.position.set(5, 10, 7);
  scene.add(sun);

  scene.add(new THREE.GridHelper(20, 20));
  scene.add(new THREE.AxesHelper(1));

  // ---------------------------------------------------------------- the cloth mesh
  // PlaneGeometry lies in the XY plane, centred at the origin, vertex i = row iy,
  // column ix -> iy * (numX + 1) + ix. Bake the placement into the vertex data
  // (instead of setting mesh.position/rotation), so the vertex positions are
  // world coordinates: the physics, the ground at y = 0 and the mouse picking
  // then all work in the same space.
  const geometry = new THREE.PlaneGeometry(size, size, numX, numY);
  geometry.rotateX(-Math.PI / 2); // horizontal
  geometry.translate(0, size, size / 2); // 5 m above the ground
  const position = geometry.attributes.position;
  position.setUsage(THREE.DynamicDrawUsage); // rewritten every frame

  const cloth = new Cloth(position.array, numX, numY, size);

  const material = new THREE.MeshStandardMaterial({
    color: 0xd04040,
    side: THREE.DoubleSide,
    wireframe: !texture,
  });
  if (texture) {
    material.color.set(0xffffff);
    material.map = new THREE.TextureLoader().load(texture); // PlaneGeometry already has the UVs
    material.map.colorSpace = THREE.SRGBColorSpace;
  }
  const mesh = new THREE.Mesh(geometry, material);
  scene.add(mesh);

  // line from the dragged particle to the mouse
  const mouseLine = new THREE.Line(
    new THREE.BufferGeometry().setFromPoints([
      new THREE.Vector3(),
      new THREE.Vector3(),
    ]),
    new THREE.LineBasicMaterial({ color: 0x00aaaa }),
  );
  mouseLine.frustumCulled = false;
  mouseLine.visible = false;
  scene.add(mouseLine);

  // after the physics moved the vertices: upload them, and refresh what three.js
  // derives from them (normals for lighting, bounding sphere for culling and picking)
  function updateMesh() {
    position.needsUpdate = true;
    geometry.computeVertexNormals();
    geometry.computeBoundingSphere();
    if (cloth.mouse.index >= 0) {
      const p = 3 * cloth.mouse.index;
      const line = mouseLine.geometry.attributes.position;
      line.setXYZ(0, cloth.x[p], cloth.x[p + 1], cloth.x[p + 2]);
      line.setXYZ(1, ...cloth.mouse.target);
      line.needsUpdate = true;
    }
    mouseLine.visible = cloth.mouse.index >= 0;
  }

  // ---------------------------------------------------------------- dragging with the mouse
  // Click a cloth vertex and drag: the mouse spring pulls it towards the mouse,
  // which moves in the plane facing the camera through the picked point.
  const raycaster = new THREE.Raycaster();
  const pointer = new THREE.Vector2();
  const dragPlane = new THREE.Plane();
  const hit = new THREE.Vector3();

  function setPointer(event) {
    const r = renderer.domElement.getBoundingClientRect();
    pointer.set(
      ((event.clientX - r.left) / r.width) * 2 - 1,
      -((event.clientY - r.top) / r.height) * 2 + 1,
    );
    raycaster.setFromCamera(pointer, camera);
  }

  renderer.domElement.addEventListener(
    "pointerdown",
    (event) => {
      if (event.button !== 0) return;
      setPointer(event);
      const hits = raycaster.intersectObject(mesh);
      if (hits.length === 0) return; // empty space: let OrbitControls rotate
      // the nearest corner of the triangle that was hit
      const { face, point } = hits[0];
      let best = -1,
        bestDist = Infinity;
      for (const i of [face.a, face.b, face.c]) {
        const d = point.distanceToSquared(
          new THREE.Vector3().fromBufferAttribute(position, i),
        );
        if (d < bestDist) {
          bestDist = d;
          best = i;
        }
      }
      if (cloth.pinned[best]) return;
      cloth.mouse.index = best;
      cloth.mouse.target = [point.x, point.y, point.z];
      dragPlane.setFromNormalAndCoplanarPoint(
        camera.getWorldDirection(new THREE.Vector3()),
        point,
      );
      controls.enabled = false; // this drag belongs to the cloth, not the camera
      renderer.domElement.setPointerCapture(event.pointerId);
    },
    { capture: true },
  ); // runs before OrbitControls' own handler

  renderer.domElement.addEventListener("pointermove", (event) => {
    if (cloth.mouse.index < 0) return;
    setPointer(event);
    if (raycaster.ray.intersectPlane(dragPlane, hit))
      cloth.mouse.target = [hit.x, Math.max(0, hit.y), hit.z]; // not into the ground
  });

  renderer.domElement.addEventListener("pointerup", () => {
    cloth.mouse.index = -1;
    controls.enabled = true;
  });

  // ---------------------------------------------------------------- controls panel
  const params = {
    paused: false,
    wireframe: material.wireframe,
    reset: () => cloth.reset(),
  };
  const gui = new GUI();
  gui
    .add(cloth, "gsm", 50, 500, 10)
    .name("fabric weight (gsm)")
    .onChange(() => cloth.computeMasses());
  gui.add(params, "wireframe").onChange((on) => {
    material.wireframe = on;
  });
  gui.add(params, "paused");
  gui.add(params, "reset");

  const stats = new Stats();
  document.body.appendChild(stats.dom);

  // ---------------------------------------------------------------- fixed time step loop
  // The simulation always advances in 1/60 s steps, whatever the frame rate. A
  // slow frame (or a hidden tab) catches up by at most 5 steps.
  const timer = new THREE.Timer();
  timer.connect(document); // pauses the clock while the tab is hidden
  let accumulator = 0;

  function animate(timestamp) {
    timer.update(timestamp);
    if (!params.paused) {
      accumulator = Math.min(accumulator + timer.getDelta(), 5 * STEP);
      while (accumulator >= STEP) {
        cloth.step(STEP);
        accumulator -= STEP;
      }
    }
    updateMesh();
    controls.update();
    renderer.render(scene, camera);
    stats.update();
  }
  renderer.setAnimationLoop(animate);

  window.addEventListener("resize", () => {
    camera.aspect = window.innerWidth / window.innerHeight;
    camera.updateProjectionMatrix();
    renderer.setSize(window.innerWidth, window.innerHeight);
  });

  return { cloth, scene, camera, renderer, controls, mesh };
}
