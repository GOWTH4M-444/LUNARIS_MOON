// www/hero3d.js
// Display-only full-width interactive 3D Sun-Earth-Moon orbital & lunar-south-pole grazing diorama
// on the Overview landing page. Zero scientific calculations in JS.

(function () {
  let scene, camera, renderer, controls;
  let moonMesh, poleRing, poleBeacon, earthGroup, earthMesh, sunMesh, sunCorona;
  let sunRayLine, earthLinkLine, orbitTrackSun, orbitTrackEarth;
  let camAnim = null;
  let heroRaf = null;
  let heroInit = false;
  let phase = 0.0;

  function isOverviewVisible() {
    const el = document.getElementById("view_overview");
    return !el || el.classList.contains("active");
  }

  function makeEarthProceduralTexture() {
    const c = document.createElement("canvas");
    c.width = 256;
    c.height = 128;
    const ctx = c.getContext("2d");
    const g = ctx.createLinearGradient(0, 0, 0, 128);
    g.addColorStop(0, "#e2e8f0");
    g.addColorStop(0.18, "#0e7490");
    g.addColorStop(0.50, "#0284c7");
    g.addColorStop(0.82, "#0f766e");
    g.addColorStop(1, "#e2e8f0");
    ctx.fillStyle = g;
    ctx.fillRect(0, 0, 256, 128);

    ctx.fillStyle = "rgba(187, 247, 208, 0.58)";
    [[55, 42, 34, 18], [118, 34, 46, 22], [182, 54, 30, 24], [75, 76, 20, 26]].forEach(function (b) {
      ctx.beginPath();
      ctx.ellipse(b[0], b[1], b[2], b[3], 0.25, 0, Math.PI * 2);
      ctx.fill();
    });
    ctx.fillStyle = "rgba(255, 255, 255, 0.38)";
    [[35, 30, 48, 5], [140, 62, 58, 6], [90, 96, 62, 5]].forEach(function (b) {
      ctx.beginPath();
      ctx.ellipse(b[0], b[1], b[2], b[3], -0.1, 0, Math.PI * 2);
      ctx.fill();
    });

    const tex = new THREE.Texture(c);
    tex.needsUpdate = true;
    return tex;
  }

  function animateHeroCamera(endPos, endTgt) {
    if (!camera) return;
    camAnim = {
      startPos: camera.position.clone(),
      endPos: endPos,
      startTarget: controls ? controls.target.clone() : new THREE.Vector3(0, -0.15, 0),
      endTarget: endTgt,
      t: 0
    };
  }

  function initHeroOrrery() {
    const container = document.getElementById("hero-orrery-3d");
    if (!container || heroInit || typeof THREE === "undefined") return;

    const w = container.clientWidth || 1200;
    const h = container.clientHeight || 440;

    scene = new THREE.Scene();

    camera = new THREE.PerspectiveCamera(32, w / h, 0.1, 60);
    camera.position.set(0.15, -1.10, 4.95);

    try {
      renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true, powerPreference: "high-performance" });
    } catch (e) {
      return;
    }
    renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    renderer.setSize(w, h);
    renderer.setClearColor(0x000000, 0);
    container.innerHTML = "";
    container.appendChild(renderer.domElement);

    if (typeof THREE.OrbitControls !== "undefined") {
      controls = new THREE.OrbitControls(camera, renderer.domElement);
      controls.enableDamping = true;
      controls.dampingFactor = 0.06;
      controls.enableZoom = false;
      controls.enablePan = false;
      controls.target.set(0.0, -0.22, 0.0);
    }

    // Subtle background starfield inside panoramic cosmic viewport
    const starPositions = [];
    for (let k = 0; k < 260; k++) {
      starPositions.push((Math.random() - 0.5) * 18, (Math.random() - 0.5) * 9, -4 - Math.random() * 8);
    }
    const starGeo = new THREE.BufferGeometry();
    starGeo.setAttribute("position", new THREE.Float32BufferAttribute(starPositions, 3));
    scene.add(new THREE.Points(starGeo, new THREE.PointsMaterial({ color: 0xfde68a, size: 0.032, transparent: true, opacity: 0.55 })));

    scene.add(new THREE.HemisphereLight(0xfef7ed, 0x292524, 0.42));
    const sunPoint = new THREE.PointLight(0xffedd5, 2.45, 22);
    scene.add(sunPoint);
    scene.userData.sunPoint = sunPoint;

    // 1. Center-Stage Prominent LROC Moon with South Polar Cap
    const texLoader = new THREE.TextureLoader();
    const moonTex = texLoader.load("moon_texture.jpg");
    moonMesh = new THREE.Mesh(
      new THREE.SphereGeometry(0.92, 84, 60),
      new THREE.MeshStandardMaterial({
        map: moonTex,
        bumpMap: moonTex,
        bumpScale: 0.025,
        roughness: 0.90,
        metalness: 0.02
      })
    );
    scene.add(moonMesh);

    poleRing = new THREE.Mesh(
      new THREE.RingGeometry(0.16, 0.185, 56),
      new THREE.MeshBasicMaterial({ color: 0xf97316, transparent: true, opacity: 0.94, side: THREE.DoubleSide })
    );
    poleRing.position.set(0, -0.916, 0);
    poleRing.rotation.x = Math.PI / 2;
    scene.add(poleRing);

    poleBeacon = new THREE.Mesh(
      new THREE.RingGeometry(0.032, 0.055, 36),
      new THREE.MeshBasicMaterial({ color: 0xfef3c7, transparent: true, opacity: 0.96, side: THREE.DoubleSide })
    );
    poleBeacon.position.set(0.04, -0.928, 0.03);
    poleBeacon.rotation.x = Math.PI / 2;
    scene.add(poleBeacon);

    // 2. Luminous Grazing Sun arcing wide on the left-to-front ecliptic
    sunMesh = new THREE.Mesh(
      new THREE.SphereGeometry(0.24, 36, 36),
      new THREE.MeshBasicMaterial({ color: 0xfb923c })
    );
    sunCorona = new THREE.Mesh(
      new THREE.SphereGeometry(0.40, 36, 36),
      new THREE.MeshBasicMaterial({ color: 0xf97316, transparent: true, opacity: 0.22 })
    );
    sunMesh.add(sunCorona);
    scene.add(sunMesh);

    const sunPts = [];
    for (let i = 0; i <= 112; i++) {
      const a = (i / 112) * Math.PI * 2;
      sunPts.push(new THREE.Vector3(Math.cos(a) * 2.95, -0.82 + Math.sin(a) * 0.08, Math.sin(a) * 1.10));
    }
    orbitTrackSun = new THREE.Line(
      new THREE.BufferGeometry().setFromPoints(sunPts),
      new THREE.LineBasicMaterial({ color: 0xf97316, transparent: true, opacity: 0.28 })
    );
    scene.add(orbitTrackSun);

    // 3. Textured Earth suspended clearly right with libration orbit + teal RF link
    earthGroup = new THREE.Group();
    earthMesh = new THREE.Mesh(
      new THREE.SphereGeometry(0.28, 40, 40),
      new THREE.MeshStandardMaterial({
        map: makeEarthProceduralTexture(),
        roughness: 0.52,
        metalness: 0.06
      })
    );
    const earthAtmos = new THREE.Mesh(
      new THREE.SphereGeometry(0.31, 32, 32),
      new THREE.MeshBasicMaterial({ color: 0x38bdf8, transparent: true, opacity: 0.18, side: THREE.BackSide })
    );
    earthGroup.add(earthMesh);
    earthGroup.add(earthAtmos);
    scene.add(earthGroup);

    const earthPts = [];
    for (let j = 0; j <= 64; j++) {
      const u = (j / 64) * Math.PI * 2;
      earthPts.push(new THREE.Vector3(2.25 + Math.cos(u) * 0.28, 0.20 + Math.sin(u) * 0.18, 0.45 + Math.sin(u * 2) * 0.12));
    }
    orbitTrackEarth = new THREE.Line(
      new THREE.BufferGeometry().setFromPoints(earthPts),
      new THREE.LineBasicMaterial({ color: 0x2dd4bf, transparent: true, opacity: 0.36 })
    );
    scene.add(orbitTrackEarth);

    sunRayLine = new THREE.Line(
      new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(-2.5, -0.8, 0), new THREE.Vector3(0, -0.92, 0)]),
      new THREE.LineBasicMaterial({ color: 0xfbbf24, transparent: true, opacity: 0.72 })
    );
    scene.add(sunRayLine);

    earthLinkLine = new THREE.Line(
      new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(2.2, 0.2, 0.4), new THREE.Vector3(0, -0.92, 0)]),
      new THREE.LineBasicMaterial({ color: 0x2dd4bf, transparent: true, opacity: 0.78 })
    );
    scene.add(earthLinkLine);

    const ro = new ResizeObserver(function () {
      if (!renderer || !camera || !container) return;
      const cw = container.clientWidth || 1200;
      const ch = container.clientHeight || 440;
      camera.aspect = cw / ch;
      camera.updateProjectionMatrix();
      renderer.setSize(cw, ch);
    });
    ro.observe(container);

    const vo = document.getElementById("view_overview");
    if (vo && typeof MutationObserver !== "undefined") {
      const mo = new MutationObserver(function () {
        if (isOverviewVisible()) {
          const cw = container.clientWidth || 1200;
          const ch = container.clientHeight || 440;
          if (cw > 0 && ch > 0) {
            camera.aspect = cw / ch;
            camera.updateProjectionMatrix();
            renderer.setSize(cw, ch);
          }
          if (heroRaf === null) animateHero();
        }
      });
      mo.observe(vo, { attributes: true, attributeFilter: ["class"] });
    }

    window.lunarisHeroCamera = function (preset) {
      if (preset === "wide") {
        animateHeroCamera(new THREE.Vector3(0.15, -1.10, 4.95), new THREE.Vector3(0.0, -0.22, 0.0));
      } else if (preset === "pole") {
        animateHeroCamera(new THREE.Vector3(-0.35, -2.05, 1.35), new THREE.Vector3(0.0, -0.85, 0.0));
      } else if (preset === "rf") {
        animateHeroCamera(new THREE.Vector3(1.95, -0.75, 3.65), new THREE.Vector3(0.75, -0.35, 0.15));
      }
    };

    heroInit = true;
    animateHero();
  }

  function animateHero() {
    if (!isOverviewVisible() || !heroInit) {
      heroRaf = null;
      return;
    }
    heroRaf = requestAnimationFrame(animateHero);
    phase += 0.010;

    if (camAnim) {
      camAnim.t += 0.055;
      const a = Math.min(camAnim.t, 1.0);
      const ease = 1 - Math.pow(1 - a, 3);
      camera.position.lerpVectors(camAnim.startPos, camAnim.endPos, ease);
      if (controls && camAnim.startTarget && camAnim.endTarget) {
        controls.target.lerpVectors(camAnim.startTarget, camAnim.endTarget, ease);
      }
      if (a >= 1.0) camAnim = null;
    }

    if (moonMesh) moonMesh.rotation.y += 0.0022;
    if (earthMesh) earthMesh.rotation.y += 0.005;

    const sx = Math.cos(phase * 0.62 + 2.85) * 2.95;
    const sy = -0.82 + Math.sin(phase * 0.62 + 2.85) * 0.08;
    const sz = Math.sin(phase * 0.62 + 2.85) * 1.10;
    if (sunMesh) sunMesh.position.set(sx, sy, sz);
    if (scene.userData.sunPoint) scene.userData.sunPoint.position.set(sx, sy, sz);
    if (sunCorona) {
      const cScale = 1.0 + 0.09 * Math.sin(phase * 3.0);
      sunCorona.scale.set(cScale, cScale, cScale);
    }

    const ex = 2.25 + Math.cos(phase * 1.1) * 0.28;
    const ey = 0.20 + Math.sin(phase * 1.1) * 0.18;
    const ez = 0.45 + Math.sin(phase * 2.2) * 0.12;
    if (earthGroup) earthGroup.position.set(ex, ey, ez);

    const poleTarget = new THREE.Vector3(0.04, -0.928, 0.03);
    if (sunRayLine) sunRayLine.geometry.setFromPoints([new THREE.Vector3(sx, sy, sz), poleTarget]);
    if (earthLinkLine) earthLinkLine.geometry.setFromPoints([new THREE.Vector3(ex, ey, ez), poleTarget]);

    if (poleBeacon) {
      const b = (phase * 0.85) % 1.0;
      const bs = 0.7 + b * 2.4;
      poleBeacon.scale.set(bs, bs, 1);
      poleBeacon.material.opacity = (1.0 - b) * 0.94;
    }

    if (controls) controls.update();
    if (renderer && scene && camera) renderer.render(scene, camera);
  }

  document.addEventListener("DOMContentLoaded", function () {
    setTimeout(initHeroOrrery, 180);
  });
})();
